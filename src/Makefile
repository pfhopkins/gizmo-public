
#-----------------------------------------------------------------
#
# You might be looking for the compile-time Makefile options of the code...
#
# They have moved to a separate file.
#
# To build the code, do the following:
#
#  (1) Copy the file "Template-Config.sh"  to  "Config.sh"
#
#        cp Template-Config.sh Config.sh 
#
#  (2) Edit "Config.sh" as needed for your application
#
#  (3) Run "make"
#
#
#  New compile-time options should be added to the 
#  file "Template-Config.sh" only. Usually, the should be added
#  there in the disabled/default version.
#
#  "Config.sh" should *not* be checked in to the repository
#
#  Note: It is possible to override the default name of the 
#  Config.sh file, if desired, as well as the name of the
#  executable. For example:
#
#   make  CONFIG=MyNewConf.sh  EXEC=GIZMO
# 
#-----------------------------------------------------------------
#
# You might also be looking for the target system SYSTYPE option
#
# It has also moved to a separate file.
#
# To build the code, do the following:
#
# (A) set the SYSTYPE variable in your .bashrc (or similar file):
#
#        e.g. export SYSTYPE=Magny
# or
#
# (B) set SYSTYPE in Makefile.systype 
#     This file has priority over your shell variable.:
#
#     Uncomment your system in  "Makefile.systype".
#
# If you add an ifeq for a new system below, also add that systype to
# Template-Makefile.systype
#
###########
#
# This file was originally part of the GADGET3 code developed by
#   Volker Springel. The code has been modified
#   substantially by Phil Hopkins (phopkins@caltech.edu) for GIZMO
#   (dealing with new files and filename conventions, libraries, parser, logic)
#
#############

CONFIG   =  Config.sh
PERL     =  /usr/bin/perl

RESULT     := $(shell CONFIG=$(CONFIG) PERL=$(PERL) make -f config-makefile)
CONFIGVARS := $(shell cat GIZMO_config.h)
# the MG solve (MHD_MODIFIED_GRADIENT) needs HYPRE unless the built-in CG or the PARDISO backend is chosen
MG_USES_HYPRE := $(if $(findstring MHD_MODIFIED_GRADIENT,$(CONFIGVARS)),$(if $(findstring MHD_MODIFIED_GRADIENT_CG_ONLY,$(CONFIGVARS))$(findstring MHD_MODIFIED_GRADIENT_USE_PARDISO,$(CONFIGVARS)),,yes),)
CONFIGVARS += OPENMP

HG_COMMIT := $(shell git rev-parse --short HEAD 2>/dev/null)
HG_REPO := $(shell git config --get remote.origin.url)
HG_BRANCH := $(shell git rev-parse --abbrev-ref HEAD 2>/dev/null)
# tracked source files under src/ that differ from the commit (untracked files are not detected)
HG_DIRTY := $(if $(HG_COMMIT),$(shell git diff --quiet HEAD -- . 2>/dev/null || echo "-tracked-dirty"),)
BUILD_HOST := $(or $(HOSTNAME),$(shell hostname 2>/dev/null),unknown-host)
BUILDINFO = "Build on $(BUILD_HOST) by $(USER) from $(HG_BRANCH):$(HG_COMMIT)$(HG_DIRTY) at $(HG_REPO)"
OPT += -DBUILDINFO='$(BUILDINFO)'
OPT += -DGIZMO_SOURCE_DIR='"$(CURDIR)/"'


# initialize some default flags -- these will all get re-written below
CC	= mpicc		# sets the C-compiler (default, will be set for machine below)
CXX	= mpiCC		# sets the C++-compiler (default, will be set for machine below)
OPTIMIZE = -Wall  -g   # optimization and warning flags (default)
MPICHLIB = -lmpich	# mpi library (arbitrary default, set for machine below)
GPU_CFLAGS = # GPU offload compiler flags (set for GPU systypes below)
GPU_LDFLAGS = # GPU offload linker flags (set for GPU systypes below)
KOKKOS_PATH = # path to Kokkos installation (set for GPU systypes below)
KOKKOS_CPPFLAGS = # populated by Kokkos Makefile.kokkos include below
KOKKOS_CXXFLAGS = #
KOKKOS_LDFLAGS  = #
KOKKOS_LIBS     = #
# CHIMES SUNDIALS/CVODE requirement (READ BEFORE ENABLING CHIMES):
#   The bundled CHIMES network uses the SUNDIALS >= 6 API (every solver object
#   takes a SUNContext; the floating type is 'sunrealtype'), so it needs SUNDIALS
#   6.0 or newer. Point CHIMESINCL at the directory holding cvode/, nvector/,
#   sundials/ and CHIMESLIBS at its libraries; SUNDIALS 7.x also needs
#   -lsundials_core beside -lsundials_cvode -lsundials_nvecserial.
CHIMESINCL = # default to empty, will only be used below if called
CHIMESLIBS = # default to empty, will only be used below if called
HYPRE_INCL = # hypre library for AMG-preconditioned solver in MG gradient correction
HYPRE_LIBS = # hypre library for AMG-preconditioned solver in MG gradient correction



## read the systype information to use the blocks below for different machines
## precedence: environment SYSTYPE overrides; otherwise ~/.gizmo is checked before Makefile.systype
HOME_GIZMO := $(wildcard $(HOME)/.gizmo)
ifdef SYSTYPE
SYSTYPE := "$(patsubst "%",%,$(SYSTYPE))"
else ifneq ($(HOME_GIZMO),)
include $(HOME_GIZMO)
SYSTYPE := "$(patsubst "%",%,$(SYSTYPE))"
else
include Makefile.systype
## a selected line with a trailing comment (SYSTYPE="X"     # ...) keeps the spaces before '#'; strip them or no block matches
SYSTYPE := $(strip $(SYSTYPE))
endif

ifneq ($(HOME_GIZMO),)
INCL = $(HOME_GIZMO)
else ifeq ($(wildcard Makefile.systype), Makefile.systype)
INCL = Makefile.systype
else
INCL =
endif



#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Frontera")
CC       =  mpicc
CXX      =  mpicxx -std=c++17
OPTIMIZE = -ggdb -O2 -xCORE-AVX2 -Wno-unknown-pragmas -Wall -Wno-format-security -qopenmp
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
CHIMESINCL = -I$(TACC_SUNDIALS_INC)
CHIMESLIBS = -L$(TACC_SUNDIALS_LIB) -lsundials_cvode -lsundials_nvecserial
endif
ifeq (yes,$(MG_USES_HYPRE))
HYPRE_VERSION := $(shell ls /opt/homebrew/Cellar/hypre/ 2>/dev/null | sort -V | tail -n 1)
HYPRE_INCL = -I/opt/homebrew/Cellar/hypre/$(HYPRE_VERSION)/include/
HYPRE_LIBS = -L/opt/homebrew/Cellar/hypre/$(HYPRE_VERSION)/lib/ -lHYPRE
endif
MKL_INCL = -I$(TACC_MKL_INC)
MKL_LIBS = -L$(TACC_MKL_LIB) -mkl=sequential
FFTW_INCL= -I$(TACC_FFTW3_INC)
FFTW_LIBS= -L$(TACC_FFTW3_LIB)
HDF5INCL = -I$(TACC_HDF5_INC) -DH5_USE_16_API
HDF5LIB  = -L$(TACC_HDF5_LIB) -lhdf5 -lz
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
## compiles with module set: intel/19 impi hdf5 fftw3 valgrind python3
endif


#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Vista")
## Vista (TACC), "gh" / "gh-dev" queues: one Grace CPU (72 Arm Neoverse-V2 cores, aarch64) + one GH200 GPU (Hopper, sm_90,
## NVLink-C2C coherent with the CPU memory) per node, Kokkos CUDA backend. Device TUs (GPU_OBJS) are compiled by nvcc_wrapper
## with nvc++ (the NVIDIA HPC compiler that mpicxx wraps) as host compiler; host TUs and the link use mpicxx.
## The same module set as "Horizon_GPU". Load modules ONE AT A TIME, in this order:
##   nvidia/26.9 cuda/13.3 openmpi/5.0.11 ucc hdf5/1.14.6     (+ cmake/3.31.5 to build Kokkos)
## (In a non-interactive shell -- a script, a batch job -- the `module` function can print the swaps and change nothing;
##  `eval "$($LMOD_CMD bash load <module>)"` always works.)
## Not the older default stack: openmpi/5.0.8's mpicxx runs nvc++ 25.5, whose front end hangs (> 1 h at 100% CPU, measured)
## on gravity/gpu_morton.cc and gravity/gpu_topology_build.cc with Kokkos 4.7. And not TACC's kokkos/4.5.01-cuda module: it
## has no OpenMP host backend (Serial + CUDA only), so every Kokkos host-space loop -- tree-build initialisation, the host
## route of the spatial index, ... -- runs on one core per rank.
## So each user builds Kokkos 4.7.01 once, into $WORK (login node, ~10 min; VISTA_KOKKOS_CUDA_DIR below is its install prefix),
## with the modules above:
##   KV=4.7.01; mkdir -p $WORK/apps/src && cd $WORK/apps/src
##   git clone --branch $KV --depth 1 https://github.com/kokkos/kokkos.git kokkos-$KV
##   export NVCC_WRAPPER_DEFAULT_COMPILER=nvc++
##   cmake -S kokkos-$KV -B kokkos-$KV/build-cuda-omp-gh200 -DCMAKE_BUILD_TYPE=Release \
##     -DCMAKE_INSTALL_PREFIX=$WORK/apps/kokkos/$KV-cuda-omp-gh200 \
##     -DCMAKE_CXX_COMPILER=$WORK/apps/src/kokkos-$KV/bin/nvcc_wrapper -DCMAKE_CXX_STANDARD=17 \
##     -DCMAKE_CXX_FLAGS=-arch=sm_90 -DKokkos_ENABLE_SERIAL=ON -DKokkos_ENABLE_OPENMP=ON -DKokkos_ENABLE_CUDA=ON \
##     -DKokkos_ARCH_HOPPER90=ON -DKokkos_ARCH_ARMV9_GRACE=ON
##   cmake --build kokkos-$KV/build-cuda-omp-gh200 -j 8 && cmake --install kokkos-$KV/build-cuda-omp-gh200
## (-DCMAKE_CXX_FLAGS=-arch=sm_90 is needed because nvcc_wrapper's default sm_70 is rejected by CUDA 13.)
## There is no fftw3 module for nvidia/26.9, so FFTW 3.3.10 (MPI + single precision, which PMGRID needs) is built once into
## $WORK (login node, a few minutes; nvc cannot compile its planner.c, so gcc compiles it and mpicc supplies the MPI headers --
## OMPI_CC must stay exported through make, not only configure, or the mpi/ objects go to nvc):
##   cd $WORK/apps/src && curl -O https://www.fftw.org/fftw-3.3.10.tar.gz && tar xzf fftw-3.3.10.tar.gz && cd fftw-3.3.10
##   export OMPI_CC=gcc
##   for prec in "" "--enable-float"; do mkdir -p build$prec && (cd build$prec && CC=gcc MPICC=mpicc ../configure \
##     --prefix=$WORK/apps/fftw3/3.3.10 --enable-shared --enable-mpi --enable-openmp --enable-threads $prec && make -j8 && make install); done
## Login nodes have no GPU driver, so libcuda is linked from the toolkit's stub directory, which is deliberately not on the
## run-time path: the compute nodes supply the real driver (CUDA 13 needs an R580+ driver there).
## The "gb" queue (Grace-Blackwell GB200 nodes) is the hardware of "Horizon_GPU": build with that SYSTYPE and point
## HORIZON_KOKKOS_CUDA_DIR / HORIZON_FFTW_DIR at a Kokkos built as above with -arch=sm_100 -DKokkos_ARCH_BLACKWELL100=ON and
## at this FFTW (an exported SYSTYPE in the environment overrides Makefile.systype).
## Submit with idev/sbatch to gh-dev or gh and launch with ibrun. Set UCX_TLS=^xpmem in the job environment (the same UCX
## runtime as Horizon, where xpmem corrupted same-node MPI messages beyond ~16 KiB). One GPU per node: with several ranks per
## node, leave KOKKOS_MAP_DEVICE_ID_BY unset so they share it, and give each rank its own block of cores.
CC       =  mpicc
CXX      =  mpicxx -std=c++17
FC       =  mpif90
OPTIMIZE = -O2 -tp neoverse-v2 -Wall
ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -fopenmp
endif
VISTA_KOKKOS_CUDA_DIR ?= $(WORK)/apps/kokkos/4.7.01-cuda-omp-gh200
VISTA_FFTW_DIR ?= $(WORK)/apps/fftw3/3.3.10
KOKKOS_PATH     = $(VISTA_KOKKOS_CUDA_DIR)
KOKKOS_CPPFLAGS = -I$(VISTA_KOKKOS_CUDA_DIR)/include
KOKKOS_CXXFLAGS = --expt-relaxed-constexpr --expt-extended-lambda -arch=sm_90
KOKKOS_LDFLAGS  = -L$(VISTA_KOKKOS_CUDA_DIR)/lib64 -Wl,-rpath,$(VISTA_KOKKOS_CUDA_DIR)/lib64 -L$(TACC_CUDA_LIB) -Wl,-rpath,$(TACC_CUDA_LIB) -L$(TACC_CUDA_LIB)/stubs
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers -lcudart -lcuda
## nvcc_wrapper reads NVCC_WRAPPER_DEFAULT_COMPILER as its host compiler: mpicxx, so device TUs see the MPI headers.
export NVCC_WRAPPER_DEFAULT_COMPILER = mpicxx
GPU_CXX    = $(VISTA_KOKKOS_CUDA_DIR)/bin/nvcc_wrapper --std=c++17
GPU_CFLAGS = $(KOKKOS_CPPFLAGS) $(KOKKOS_CXXFLAGS)
GPU_LDFLAGS = $(KOKKOS_LDFLAGS)
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
CHIMESINCL = -I$(TACC_SUNDIALS_INC)
CHIMESLIBS = -L$(TACC_SUNDIALS_LIB) -Wl,-rpath,$(TACC_SUNDIALS_LIB) -lsundials_cvode -lsundials_nvecserial -lsundials_core
endif
ifeq (yes,$(MG_USES_HYPRE))
## Vista: `module load hypre` provides TACC_HYPRE_INC + TACC_HYPRE_LIB.
## TACC_HYPRE_GPU_DIR honored if set (future CUDA-Hypre build).
ifdef TACC_HYPRE_GPU_DIR
HYPRE_INCL = -I$(TACC_HYPRE_GPU_DIR)/include
HYPRE_LIBS = -L$(TACC_HYPRE_GPU_DIR)/lib -lHYPRE
else ifdef TACC_HYPRE_INC
HYPRE_INCL = -I$(TACC_HYPRE_INC)
HYPRE_LIBS = -L$(TACC_HYPRE_LIB) -lHYPRE
else ifdef TACC_HYPRE_DIR
HYPRE_INCL = -I$(TACC_HYPRE_DIR)/include
HYPRE_LIBS = -L$(TACC_HYPRE_DIR)/lib -lHYPRE
endif
endif
MKL_INCL = #-I$(TACC_MKL_INC)
MKL_LIBS = #-L$(TACC_MKL_LIB) -lmkl_rt
FFTW_INCL= -I$(VISTA_FFTW_DIR)/include
FFTW_LIBS= -L$(VISTA_FFTW_DIR)/lib -Wl,-rpath,$(VISTA_FFTW_DIR)/lib
HDF5INCL = -I$(TACC_HDF5_INC) -DH5_USE_16_API
HDF5LIB  = -L$(TACC_HDF5_LIB) -lhdf5 -lz
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
## Grace-Hopper NVLink-C2C ATS + device tree defaults (matching Horizon_GPU): on Vista GH200
## (single matched test/fire PMGRID=64 1N 2x36 A/B, 540 sync-points, plus PMGRID=512 smoke),
## the original placement and execution defaults together cut evolving step wall by 3.44x (48.09 -> 13.98 s) and total
## cpu.txt wall by 2.52x (59.68 -> 23.71 s) vs UVM defaults; a Config setting any token overrides it.
ifeq (,$(findstring GPU_COOLING_IN_PLACE_BATCH_CELLS,$(CONFIGVARS)))
OPT     += -DGPU_COOLING_IN_PLACE_BATCH_CELLS=1048576
endif
ifeq (,$(findstring GPU_NUCLEAR_IN_PLACE_BATCH_CELLS,$(CONFIGVARS)))
OPT     += -DGPU_NUCLEAR_IN_PLACE_BATCH_CELLS=1048576
endif
ifeq (,$(findstring GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY,$(CONFIGVARS)))
OPT     += -DGPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY=1
endif
ifeq (,$(findstring GPU_TREE_PASSES_ON_DEVICE,$(CONFIGVARS)))
OPT     += -DGPU_TREE_PASSES_ON_DEVICE=1
endif
ifeq (,$(findstring GPU_TREE_NODE_ARRAYS_PLACEMENT,$(CONFIGVARS)))
OPT     += -DGPU_TREE_NODE_ARRAYS_PLACEMENT=2
endif
ifeq (,$(findstring GPU_TREE_STORAGE_PLACEMENT,$(CONFIGVARS)))
OPT     += -DGPU_TREE_STORAGE_PLACEMENT=2
endif
endif


#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Frontier")
## Frontier (OLCF), AMD MI250X (gfx90a) via the Kokkos HIP backend. Device TUs (GPU_OBJS) are compiled
## by hipcc (defines __HIPCC__ => GIZMO_GPU_COMPILER, like nvcc_wrapper on Vista); host TUs + the final link
## use the Cray CC wrapper (amd PE), which auto-adds GPU-aware MPI (GTL, -lmpi_gtl_hsa), -lamdhip64, and
## cray-hdf5/fftw/gsl paths for the host objects. Kokkos must be a HIP build (Kokkos_ENABLE_HIP,
## ARCH_VEGA90A+ZEN3, shared libs, RDC off) made with the same ROCm as the run; OLCF_KOKKOS_ROOT names it.
## A binary runs only under the module set it was built with. Two module sets:
## * Current (the OLCF programming-environment default since 2026-11; validated for GPU runs):
##     module load PrgEnv-amd amd/7.0.2 rocm/7.0.2 cray-mpich/9.1.0 craype-accel-amd-gfx90a cray-hdf5 cray-fftw gsl
##   There is no Kokkos module for ROCm 7: build Kokkos 4.6.02 with the options above into a project
##   directory and export OLCF_KOKKOS_ROOT=<that install> (and put its lib64 on LD_LIBRARY_PATH). GPU hypre
##   (MHD_MODIFIED_GRADIENT) is the HIP build in the HYPRE block below, made under this module set
##   (HYPRE_ROOT); CHIMES uses sundials/7.6.0-mpi. Not yet validated on ROCm 7: MHD_MODIFIED_GRADIENT
##   with GPU hypre, CHIMES, and the Frontier_CPU build.
## * Legacy: module load amd/6.4.2 rocm/6.4.2 cray-mpich/9.0.1 craype-accel-amd-gfx90a kokkos/4.6.02-gpu
##           cray-hdf5 cray-fftw gsl hypre/3.0.0-mpi       (kokkos/4.6.02-gpu is the module built with rocm-6.4.2)
##   The default GTL library (/opt/cray/pe/lib64/libmpi_gtl_hsa.so.0) now belongs to cray-mpich 9.1.0 and needs
##   ROCm 7's libamdhip64.so.7. A legacy binary linked with the run path below finds the 9.0.1 GTL by itself; one
##   linked before it fails at load unless the job script sets
##     export LD_LIBRARY_PATH=/opt/cray/pe/mpich/9.0.1/gtl/lib:$LD_LIBRARY_PATH
##   Never set that line for a ROCm 7 binary: it would pull ROCm 6 libraries into the run.
## Before submitting either: `ldd ./GIZMO | grep 'not found'` must print nothing in the job's environment.
## Run path: the Cray modules publish their library directories in CRAY_LD_LIBRARY_PATH, not LD_LIBRARY_PATH, so a
## binary without a run path loads whatever /opt/cray/pe/lib64 holds at run time (the PE defaults: cray-mpich 9.1.0
## and hdf5 1.14.3.9 for amd 7.0 since 2026-11), not the versions it was built against. A legacy-set binary on the
## 9.1.0 libraries corrupts the heap at start-up ("double free or corruption" on a few ranks). GPU_LDFLAGS below
## records the build's CRAY_LD_LIBRARY_PATH as the run path (DT_RPATH, which LD_LIBRARY_PATH does not override), so
## the binary loads the libraries it was built with in any job environment; check with `ldd ./GIZMO | grep libmpi`.
CC       =  cc
CXX      =  CC -std=c++17
FC       =  ftn
OPTIMIZE = -O2 -g   # -g does not change codegen at -O2; without it a Frontier core file has no line numbers
ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -fopenmp
endif
KOKKOS_PATH     = $(OLCF_KOKKOS_ROOT)
KOKKOS_CPPFLAGS = -I$(OLCF_KOKKOS_ROOT)/include
## hipcc device flags: target gfx90a + cray-mpich headers (device TUs are -c only; CC links).
## <mpi.h> is included directly by device TUs but hipcc lacks the Cray wrapper's auto include.
## gfx90a:xnack+ (not bare gfx90a): the code uses HIP managed/unified memory
## (static __managed__ mirrors + Kokkos SharedSpace=HIPManagedSpace), which is
## only host-accessible on MI250X with XNACK. Requires HSA_XNACK=1 at runtime too.
KOKKOS_CXXFLAGS = --offload-arch=gfx90a:xnack+ -march=znver3 -I$(CRAY_MPICH_DIR)/include
KOKKOS_LDFLAGS  = -L$(OLCF_KOKKOS_ROOT)/lib64 -Wl,-rpath,$(OLCF_KOKKOS_ROOT)/lib64
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers
GPU_CXX     = hipcc --std=c++17
GPU_CFLAGS  = $(KOKKOS_CPPFLAGS) $(KOKKOS_CXXFLAGS)
## AMD Clang 20 (ROCm 7.0.2, gfx90a) RegAllocGreedy/SplitKit can spill a VGPR
## pointer to an AGPR inside a divergent branch and reload it after reconvergence
## in cooling.cc (HSA_STATUS_ERROR_MEMORY_APERTURE_VIOLATION 0x29). Disabling
## cross-block copy coalescing for this TU prevents the live-range merge that
## triggers the bad split while keeping RegAllocGreedy and full 2-wave occupancy.
COOLING_GPU_CFLAGS = -mllvm -join-globalcopies=false
GPU_LDFLAGS = $(KOKKOS_LDFLAGS) -Wl,-rpath,$(CRAY_LD_LIBRARY_PATH)   # run path: see the note above
MKL_INCL =
MKL_LIBS =
## cray-hdf5 include set explicitly so hipcc finds <hdf5.h> (allvars.h includes it
## unconditionally); the Cray CC wrapper auto-adds it for host TUs, but hipcc does not.
HDF5INCL = -I$(HDF5_ROOT)/include -DH5_USE_16_API
HDF5LIB  = -lhdf5 -lz
FFTW_INCL=
FFTW_LIBS=
GSL_INCL = -I$(OLCF_GSL_ROOT)/include
GSL_LIBS = -L$(OLCF_GSL_ROOT)/lib
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
## Wave 0 MI250X stiff-cell batching: run up to 2M in-place active cells per cooling launch
## instead of serializing across 40+ barriers; a Config setting this token keeps its own value.
ifeq (,$(findstring GPU_COOLING_IN_PLACE_BATCH_CELLS,$(CONFIGVARS)))
OPT     += -DGPU_COOLING_IN_PLACE_BATCH_CELLS=2097152
endif
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
## CHIMES: `module load sundials/7.4.0-mpi` (legacy set: amd/6.4.2 + cray-mpich/9.0.1) or sundials/7.6.0-mpi (current ROCm 7 set) sets OLCF_SUNDIALS_ROOT
CHIMESINCL = -I$(OLCF_SUNDIALS_ROOT)/include
CHIMESLIBS = -L$(OLCF_SUNDIALS_ROOT)/lib64 -Wl,-rpath,$(OLCF_SUNDIALS_ROOT)/lib64 -lsundials_cvode -lsundials_nvecserial -lsundials_core
endif
ifeq (yes,$(MG_USES_HYPRE))
## Frontier: `module load hypre/3.0.0-mpi` sets OLCF_HYPRE_ROOT (the OLCF module
## convention, as for gsl/kokkos above); its libraries are under lib64. That version
## builds against the legacy amd/6.4.2 + cray-mpich/9.0.1 set, as the kokkos/4.6.02-gpu module
## requires. HYPRE_ROOT/HYPRE_DIR are honored as fallbacks for a hand-built install; both lib and
## lib64 are searched. Every hypre module is a CPU build (with the current ROCm 7 set: `module unload hypre`).
## To run the MG solve on the GPUs, build hypre 3.1.0 with HIP once (login node, ~15 minutes) into a project
## directory, e.g. APPS=/lustre/orion/proj-shared/<project>/apps (Umpire, its memory pool, is built with it),
## under the module set the run uses -- the legacy one as below, or the current ROCm 7 line above, into a
## separate install directory:
##   module load amd/6.4.2 rocm/6.4.2 cray-mpich/9.0.1 craype-accel-amd-gfx90a cmake; module unload hypre
##   HV=3.1.0; mkdir -p $APPS/src && cd $APPS/src
##   git clone --branch v$HV --depth 1 https://github.com/hypre-space/hypre.git hypre-$HV
##   cmake -S hypre-$HV/src -B hypre-$HV/build-hip-gfx90a -DCMAKE_BUILD_TYPE=Release \
##     -DCMAKE_INSTALL_PREFIX=$APPS/hypre/$HV-hip-gfx90a -DCMAKE_C_COMPILER=cc -DCMAKE_CXX_COMPILER=CC \
##     -DHYPRE_ENABLE_MPI=ON -DHYPRE_ENABLE_HIP=ON -DCMAKE_HIP_ARCHITECTURES=gfx90a \
##     -DHYPRE_ENABLE_ROCSPARSE=ON -DHYPRE_ENABLE_ROCRAND=ON -DHYPRE_ENABLE_UMPIRE=ON -DHYPRE_BUILD_UMPIRE=ON \
##     -DHYPRE_ENABLE_UNIFIED_MEMORY=OFF -DHYPRE_ENABLE_GPU_AWARE_MPI=OFF -DHYPRE_ENABLE_OPENMP=OFF \
##     -DBUILD_SHARED_LIBS=ON
##   cmake --build hypre-$HV/build-hip-gfx90a -j 16 && cmake --install hypre-$HV/build-hip-gfx90a
## Then, for both the build and the run: `module unload hypre`, export
## HYPRE_ROOT=$APPS/hypre/3.1.0-hip-gfx90a, and put $HYPRE_ROOT/lib64:$HYPRE_ROOT/lib on
## LD_LIBRARY_PATH (the link line carries no run path). Nothing in Config.sh changes: the code
## sees the GPU build through hypre's own HYPRE_USING_HIP and hands it the system in device memory.
ifdef OLCF_HYPRE_ROOT
HYPRE_INCL = -I$(OLCF_HYPRE_ROOT)/include
HYPRE_LIBS = -L$(OLCF_HYPRE_ROOT)/lib -L$(OLCF_HYPRE_ROOT)/lib64 -lHYPRE
else ifdef HYPRE_ROOT
HYPRE_INCL = -I$(HYPRE_ROOT)/include
HYPRE_LIBS = -L$(HYPRE_ROOT)/lib -L$(HYPRE_ROOT)/lib64 -lHYPRE
else ifdef HYPRE_DIR
HYPRE_INCL = -I$(HYPRE_DIR)/include
HYPRE_LIBS = -L$(HYPRE_DIR)/lib -L$(HYPRE_DIR)/lib64 -lHYPRE
endif
endif
## submit to Frontier batch (AMD MI250X, 8x GCD per node, gfx90a)
endif

#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Frontier_CPU")
## Frontier (OLCF) with the Kokkos OpenMP backend: the same Kokkos source path as
## "Frontier", dispatched to CPU threads instead of the MI250X. Host compiler, host
## libraries and host flags are IDENTICAL to the "Frontier" block, so a Frontier vs
## Frontier_CPU pair differs only in the Kokkos backend and in which compiler builds
## GPU_OBJS -- that is the point of this systype, and it is why OPTIMIZE deliberately
## does NOT add -march=znver3 even though this is a host-only build.
## hipcc is not used, so __HIPCC__ (and therefore GIZMO_GPU_COMPILER) is undefined:
## the per-TU AllDeviceMirror blocks are skipped and All stays the normal extern,
## exactly as in Vista_CPU and Frontera_Kokkos.
## Modules:
##   module reset
##   module load amd/6.4.2
##   module load cray-mpich/9.0.1
##   module load kokkos/4.6.01-omp
##   module load cray-hdf5 cray-fftw
##   module load hypre/3.0.0-mpi
## i.e. the "Frontier" module set MINUS rocm and craype-accel-amd-gfx90a, with the
## OpenMP-backend Kokkos module in place of kokkos/4.6.02-gpu. (hypre is only needed
## for MHD_MODIFIED_GRADIENT; no gsl module -- nothing here consumes GSL_INCL/GSL_LIBS.)
## Do NOT export HSA_XNACK=1 for this build; it has no device allocations.
## To compare against the "Frontier" GPU build, run at the same rank and thread counts.
## The link records the build's CRAY_LD_LIBRARY_PATH as the run path, as in the "Frontier" block (see its note): without it
## this build (cray-mpich 9.0.1) loads the default cray-mpich 9.1.0 at run time and corrupts the heap at start-up.
CC       =  cc
CXX      =  CC -std=c++17
FC       =  ftn
OPTIMIZE = -O2 -g   # matches the "Frontier" block exactly; see the note above
## OpenMP is required by the Kokkos OpenMP backend itself, so it is unconditional here
## rather than gated on the OPENMP config flag (same reasoning as Frontera_Kokkos).
OPTIMIZE += -fopenmp
KOKKOS_PATH     = $(OLCF_KOKKOS_ROOT)
KOKKOS_CPPFLAGS = -I$(OLCF_KOKKOS_ROOT)/include
KOKKOS_LDFLAGS  = -L$(OLCF_KOKKOS_ROOT)/lib64 -Wl,-rpath,$(OLCF_KOKKOS_ROOT)/lib64
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers
## GPU-ported TUs: the host compiler, plus the Kokkos includes. No offload arch.
GPU_CXX     = CC -std=c++17
GPU_CFLAGS  = $(KOKKOS_CPPFLAGS)
GPU_LDFLAGS = $(KOKKOS_LDFLAGS) -Wl,-rpath,$(CRAY_LD_LIBRARY_PATH)   # run path: see the note above
MKL_INCL =
MKL_LIBS =
HDF5INCL = -I$(HDF5_ROOT)/include -DH5_USE_16_API
HDF5LIB  = -lhdf5 -lz
FFTW_INCL=
FFTW_LIBS=
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
## CHIMES: `module load sundials/7.4.0-mpi` (built for amd/6.4.2 + cray-mpich/9.0.1, as this block) sets OLCF_SUNDIALS_ROOT
CHIMESINCL = -I$(OLCF_SUNDIALS_ROOT)/include
CHIMESLIBS = -L$(OLCF_SUNDIALS_ROOT)/lib64 -Wl,-rpath,$(OLCF_SUNDIALS_ROOT)/lib64 -lsundials_cvode -lsundials_nvecserial -lsundials_core
endif
ifeq (yes,$(MG_USES_HYPRE))
ifdef OLCF_HYPRE_ROOT
HYPRE_INCL = -I$(OLCF_HYPRE_ROOT)/include
HYPRE_LIBS = -L$(OLCF_HYPRE_ROOT)/lib -L$(OLCF_HYPRE_ROOT)/lib64 -lHYPRE
else ifdef HYPRE_ROOT
HYPRE_INCL = -I$(HYPRE_ROOT)/include
HYPRE_LIBS = -L$(HYPRE_ROOT)/lib -L$(HYPRE_ROOT)/lib64 -lHYPRE
else ifdef HYPRE_DIR
HYPRE_INCL = -I$(HYPRE_DIR)/include
HYPRE_LIBS = -L$(HYPRE_DIR)/lib -L$(HYPRE_DIR)/lib64 -lHYPRE
endif
endif
endif

#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Viper_GPU")
## Viper-GPU (MPCDF), AMD MI300A APU (gfx942) via the Kokkos HIP backend; modelled on "Frontier".
## Device TUs (GPU_OBJS) are compiled by hipcc (defines __HIPCC__ => GIZMO_GPU_COMPILER); host TUs
## and the final link use the Open MPI wrappers pointed at ROCm's amdclang (OMPI_CC/OMPI_CXX below),
## as Frontier uses the AMD PE: -fopenmp is always on (CONFIGVARS += OPENMP above), and gcc host
## objects would bring libgomp next to the libomp that hipcc objects need.
## Load: gcc/14 rocm/7.1 openmpi_gpu/5.0 hdf5-serial/1.14.1 fftw-mpi/3.3.10 gsl/2.7
## ROCm 7.1, not 7.2: with ROCm 7.2.4 (clang 22) at -O2 the Mode D packet walk in mesh/neighbor_loop_runner.cc does not
## end at about 2e6 cells, so start-up hangs (#166); 6.4.3, 7.0.2 and 7.1.0 at -O2 run, as does 7.2 with that file at -O1.
## There is no Kokkos module on Viper; build Kokkos 5.0.0 once with the same ROCm (login node, ~1 minute):
##   module load gcc/14 rocm/7.1 openmpi_gpu/5.0 cmake/4.0
##   cmake -S kokkos-5.0.0 -B build -DCMAKE_INSTALL_PREFIX=<prefix> -DCMAKE_BUILD_TYPE=Release
##     -DCMAKE_CXX_COMPILER=hipcc -DCMAKE_CXX_STANDARD=20 -DBUILD_SHARED_LIBS=ON
##     -DKokkos_ENABLE_HIP=ON -DKokkos_ENABLE_SERIAL=ON -DKokkos_ARCH_AMD_GFX942_APU=ON -DKokkos_ARCH_ZEN4=ON
##     -DKokkos_ENABLE_IMPL_HIP_MALLOC_ASYNC=OFF
##   cmake --build build -j 32 && cmake --install build
## IMPL_HIP_MALLOC_ASYNC=OFF is required: with AMD_GFX942_APU Kokkos treats HIPSpace as host-accessible and writes each
## allocation's header from the host, which hipMallocAsync memory (Kokkos 5's default) does not allow -- the first
## kokkos_malloc<HIPSpace> segfaults (SEGV_ACCERR in fill_host_accessible_header_info). Plain hipMalloc memory is.
## KOKKOS_PATH: make command line > environment > $(HOME)/opt/kokkos-5.0.0-hip-gfx942apu.
## gfx942:xnack+ as on Frontier: the code uses HIP managed memory (static __managed__ mirrors +
## SharedSpace=HIPManagedSpace). Requires HSA_XNACK=1 at run time. Submit to partition apu (or apudev).
export OMPI_CC  = $(ROCM_PATH)/llvm/bin/amdclang
export OMPI_CXX = $(ROCM_PATH)/llvm/bin/amdclang++
CC       =  mpicc
CXX      =  mpicxx -std=c++20
FC       =  mpifort
OPTIMIZE = -O2 -march=znver4 -g -Wall
ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -fopenmp
endif
ifeq ($(strip $(KOKKOS_PATH)),)
KOKKOS_PATH := $(shell echo $$KOKKOS_PATH)
endif
ifeq ($(strip $(KOKKOS_PATH)),)
KOKKOS_PATH := $(HOME)/opt/kokkos-5.0.0-hip-gfx942apu
endif
KOKKOS_CPPFLAGS = -I$(KOKKOS_PATH)/include
KOKKOS_CXXFLAGS = --offload-arch=gfx942:xnack+ -march=znver4 -I$(OPENMPI_HOME)/include
KOKKOS_LDFLAGS  = -L$(KOKKOS_PATH)/lib64 -Wl,-rpath,$(KOKKOS_PATH)/lib64 -L$(ROCM_PATH)/lib -Wl,-rpath,$(ROCM_PATH)/lib -Wl,-rpath,$(ROCM_PATH)/llvm/lib
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers -lamdhip64
GPU_CXX     = hipcc -std=c++20
GPU_CFLAGS  = $(KOKKOS_CPPFLAGS) $(KOKKOS_CXXFLAGS)
GPU_LDFLAGS = $(KOKKOS_LDFLAGS)
MKL_INCL =
MKL_LIBS =
HDF5INCL = -I$(HDF5_HOME)/include -DH5_USE_16_API
HDF5LIB  = -L$(HDF5_HOME)/lib -Wl,-rpath,$(HDF5_HOME)/lib -lhdf5 -lz
FFTW_INCL= -I$(FFTW_HOME)/include
FFTW_LIBS= -L$(FFTW_HOME)/lib -Wl,-rpath,$(FFTW_HOME)/lib
GSL_INCL = -I$(GSL_HOME)/include
GSL_LIBS = -L$(GSL_HOME)/lib -Wl,-rpath,$(GSL_HOME)/lib -lgsl -lgslcblas
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
ifeq (yes,$(MG_USES_HYPRE))
## MHD_MODIFIED_GRADIENT: no HYPRE module on Viper; build HYPRE 3.1.0 (CPU, MPI, shared) with this block's MPI and
## export HYPRE_ROOT=<prefix> (lib or lib64 searched; run path set).
ifdef HYPRE_ROOT
HYPRE_INCL = -I$(HYPRE_ROOT)/include
HYPRE_LIBS = -L$(HYPRE_ROOT)/lib -L$(HYPRE_ROOT)/lib64 -Wl,-rpath,$(HYPRE_ROOT)/lib -Wl,-rpath,$(HYPRE_ROOT)/lib64 -lHYPRE
endif
endif
endif

#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Viper_CPU")
## Viper (MPCDF) CPU nodes (AMD Genoa, Zen4) with the Kokkos OpenMP backend: the OpenMP reference
## for "Viper_GPU" (same source, kernels on CPU threads). No -ffast-math (position->key contract
## in declarations/typedefs.h).
## Load: gcc/14 openmpi/5.0 hdf5-serial/1.14.1 fftw-mpi/3.3.10 gsl/2.7
## No Kokkos module on Viper; build Kokkos 5.0.0 once with g++ (-DCMAKE_CXX_STANDARD=20
##   -DBUILD_SHARED_LIBS=ON -DKokkos_ENABLE_OPENMP=ON -DKokkos_ENABLE_SERIAL=ON -DKokkos_ARCH_ZEN4=ON).
## KOKKOS_PATH: make command line > environment > $(HOME)/opt/kokkos-5.0.0-openmp-zen4.
CC       =  mpicc
CXX      =  mpicxx -std=c++20
FC       =  mpifort
OPTIMIZE = -O3 -march=znver4 -g -Wall
OPTIMIZE += -fopenmp   # the Kokkos OpenMP backend needs it whether or not OPENMP is set
ifeq ($(strip $(KOKKOS_PATH)),)
KOKKOS_PATH := $(shell echo $$KOKKOS_PATH)
endif
ifeq ($(strip $(KOKKOS_PATH)),)
KOKKOS_PATH := $(HOME)/opt/kokkos-5.0.0-openmp-zen4
endif
KOKKOS_CPPFLAGS = -I$(KOKKOS_PATH)/include
KOKKOS_LIBS_PATH = -L$(KOKKOS_PATH)/lib64 -Wl,-rpath,$(KOKKOS_PATH)/lib64
KOKKOS_LIBS = -lkokkoscore -lkokkoscontainers
GPU_CXX    = mpicxx -std=c++20
GPU_CFLAGS = $(KOKKOS_CPPFLAGS) -fopenmp
GPU_LDFLAGS = $(KOKKOS_LIBS_PATH)
MKL_INCL =
MKL_LIBS =
HDF5INCL = -I$(HDF5_HOME)/include -DH5_USE_16_API
HDF5LIB  = -L$(HDF5_HOME)/lib -Wl,-rpath,$(HDF5_HOME)/lib -lhdf5 -lz
FFTW_INCL= -I$(FFTW_HOME)/include
FFTW_LIBS= -L$(FFTW_HOME)/lib -Wl,-rpath,$(FFTW_HOME)/lib
GSL_INCL = -I$(GSL_HOME)/include
GSL_LIBS = -L$(GSL_HOME)/lib -Wl,-rpath,$(GSL_HOME)/lib -lgsl -lgslcblas
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
ifeq (yes,$(MG_USES_HYPRE))
## MHD_MODIFIED_GRADIENT: no HYPRE module on Viper; build HYPRE 3.1.0 (CPU, MPI, shared) with this block's MPI and
## export HYPRE_ROOT=<prefix> (lib or lib64 searched; run path set).
ifdef HYPRE_ROOT
HYPRE_INCL = -I$(HYPRE_ROOT)/include
HYPRE_LIBS = -L$(HYPRE_ROOT)/lib -L$(HYPRE_ROOT)/lib64 -Wl,-rpath,$(HYPRE_ROOT)/lib -Wl,-rpath,$(HYPRE_ROOT)/lib64 -lHYPRE
endif
endif
endif

#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Orion_Kokkos")
## MPCDF Orion CPU nodes (Xeon Platinum 8480+, Sapphire Rapids on both login and compute nodes) with the Kokkos OpenMP
## backend. Fixed -march=sapphirerapids (no -ffast-math, keeping the position->key contract in declarations/typedefs.h).
## Kokkos 5.0.0 with the OpenMP backend, built by each user
## (no module): KOKKOS_HOME_ORION is its prefix (environment, Makefile.systype or make line).
## Load the MPCDF gcc, Open MPI, hdf5-serial, fftw-mpi and gsl modules (they set HDF5_HOME, FFTW_HOME, GSL_HOME); the run
## paths below mean LD_LIBRARY_PATH need not be set at run time.
CC       =  mpicc
CXX      =  mpicxx -std=c++20
FC       =  mpifort
OPTIMIZE = -O2 -march=sapphirerapids -funroll-loops -g -Wall
OPTIMIZE += -fopenmp   # the Kokkos OpenMP backend needs it whether or not OPENMP is set
KOKKOS_CPPFLAGS = -I$(KOKKOS_HOME_ORION)/include
KOKKOS_LIBS_PATH = -L$(KOKKOS_HOME_ORION)/lib64
KOKKOS_LIBS = -lkokkoscore -lkokkoscontainers -ldl
GPU_CXX    = mpicxx -std=c++20
GPU_CFLAGS = -I$(KOKKOS_HOME_ORION)/include
GPU_LDFLAGS = -L$(KOKKOS_HOME_ORION)/lib64 -Wl,-rpath,$(KOKKOS_HOME_ORION)/lib64
MKL_INCL = #
MKL_LIBS = #
FFTW_INCL= -I$(FFTW_HOME)/include
FFTW_LIBS= -L$(FFTW_HOME)/lib -Wl,-rpath,$(FFTW_HOME)/lib
GSL_INCL = -I$(GSL_HOME)/include
GSL_LIBS = -L$(GSL_HOME)/lib -Wl,-rpath,$(GSL_HOME)/lib
HDF5INCL = -I$(HDF5_HOME)/include -DH5_USE_16_API
HDF5LIB  = -L$(HDF5_HOME)/lib -Wl,-rpath,$(HDF5_HOME)/lib -lhdf5 -lz
MPICHLIB = #
endif

#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Vista_CPU")
## Vista Grace ARM with Kokkos OpenMP backend (debug oracle for the GPU build).
## Same source code path as Vista (Kokkos kernels), just dispatched to OpenMP
## CPU threads instead of CUDA. GIZMO_GPU_COMPILER is NOT defined (no nvcc),
## so the per-TU AllDeviceMirror blocks are skipped and All remains the normal extern.
## Load modules: nvidia openmpi hdf5/2.0.0 fftw3 gsl kokkos/4.5.01-omp
##   (+ sundials/7.5.0 for CHIMES; Grackle has no module: build it once and point GRACKLE_PATH at its install)
## (i.e. kokkos/4.5.01-omp NOT kokkos/4.5.01-cuda; the rest matches the CUDA build).
## mpicxx on Vista wraps nvc++ (NVIDIA HPC SDK), not gcc — no -foffload needed.
CC       =  mpicc
CXX      =  mpicxx -std=c++17
FC       =  mpif90
OPTIMIZE = -O2 -Wall
OPTIMIZE += -fopenmp
GSL_INCL = -I$(TACC_GSL_INC)
GSL_LIBS = -L$(TACC_GSL_LIB)
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
CHIMESINCL = -I$(TACC_SUNDIALS_INC)
CHIMESLIBS = -L$(TACC_SUNDIALS_LIB) -Wl,-rpath,$(TACC_SUNDIALS_LIB) -lsundials_cvode -lsundials_nvecserial -lsundials_core
endif
## Kokkos paths (TACC module sets TACC_KOKKOS_INC/LIB)
KOKKOS_INCL     = -I$(TACC_KOKKOS_INC)
KOKKOS_CPPFLAGS = -I$(TACC_KOKKOS_INC)
KOKKOS_LIBS_PATH= -L$(TACC_KOKKOS_LIB) -Wl,-rpath,$(TACC_KOKKOS_LIB)
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers
## GPU TU files: same compiler (mpicxx → gcc), just add Kokkos includes
GPU_CXX    = mpicxx -std=c++17
GPU_CFLAGS = $(KOKKOS_INCL)
GPU_LDFLAGS= $(KOKKOS_LIBS_PATH)
FFTW_INCL= -I$(TACC_FFTW3_INC)
FFTW_LIBS= -L$(TACC_FFTW3_LIB)
HDF5INCL = -I$(TACC_HDF5_INC) -DH5_USE_16_API
HDF5LIB  = -L$(TACC_HDF5_LIB) -lhdf5 -lz
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
endif


#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Lonestar6")
## Lonestar6 (TACC), NVIDIA A100 GPU nodes (sm_80; 3 per node on 2x AMD EPYC 7763 "Milan"), Kokkos
## CUDA backend. Device TUs (GPU_OBJS) are compiled by nvcc_wrapper with gcc as host compiler,
## reached through mpicxx so the MPI headers come with it; host TUs and the link use mpicxx.
## Load modules: gcc/13.2.0 impi/21.12 cuda/12.8 hdf5/1.14.6 fftw3/3.3.10
##               (+ hypre/2.31.0 for MHD_MODIFIED_GRADIENT, sundials/7.3.0 for CHIMES)
## TACC's only CUDA Kokkos module (kokkos/4.1.00-cuda) predates sort_by_key with a comparator
## (Kokkos 4.3), so each user builds Kokkos 4.6.01 for this machine once, into $WORK (login node,
## ~10 minutes); LS6_KOKKOS_CUDA_DIR below is its install prefix:
##   module purge; module load TACC gcc/13.2.0 cuda/12.8 cmake
##   KV=4.6.01; mkdir -p $WORK/src && cd $WORK/src
##   git clone --branch $KV --depth 1 https://github.com/kokkos/kokkos.git kokkos-$KV
##   cmake -S kokkos-$KV -B kokkos-$KV/build-cuda-a100 -DCMAKE_BUILD_TYPE=Release \
##     -DCMAKE_INSTALL_PREFIX=$WORK/apps/kokkos/$KV-cuda-a100 \
##     -DCMAKE_CXX_COMPILER=$WORK/src/kokkos-$KV/bin/nvcc_wrapper -DCMAKE_CXX_STANDARD=17 \
##     -DKokkos_ENABLE_SERIAL=ON -DKokkos_ENABLE_CUDA=ON -DKokkos_ARCH_AMPERE80=ON
##   cmake --build kokkos-$KV/build-cuda-a100 -j 8 && cmake --install kokkos-$KV/build-cuda-a100
## Login nodes have no GPU driver, so libcuda is linked from the toolkit's stub directory, which is
## deliberately not on the run-time path: the compute nodes supply the real driver.
## The H100 nodes (sm_90) need a Kokkos built for HOPPER90 and are not covered by this block.
## submit to gpu-a100, gpu-a100-dev or gpu-a100-small
CC       =  mpicc
CXX      =  mpicxx -std=c++17
FC       =  mpif90
OPTIMIZE = -O2 -g -march=znver3 -Wall
ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -fopenmp
endif
LS6_KOKKOS_CUDA_DIR ?= $(WORK)/apps/kokkos/4.6.01-cuda-a100
KOKKOS_PATH     = $(LS6_KOKKOS_CUDA_DIR)
KOKKOS_CPPFLAGS = -I$(LS6_KOKKOS_CUDA_DIR)/include
KOKKOS_CXXFLAGS = --expt-relaxed-constexpr --expt-extended-lambda -arch=sm_80
KOKKOS_LDFLAGS  = -L$(LS6_KOKKOS_CUDA_DIR)/lib64 -L$(TACC_CUDA_LIB) -Wl,-rpath,$(TACC_CUDA_LIB) -L$(TACC_CUDA_LIB)/stubs
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers -lcudart -lcuda
export NVCC_WRAPPER_DEFAULT_COMPILER = mpicxx
GPU_CXX     = $(LS6_KOKKOS_CUDA_DIR)/bin/nvcc_wrapper --std=c++17
GPU_CFLAGS  = $(KOKKOS_CPPFLAGS) $(KOKKOS_CXXFLAGS)
GPU_LDFLAGS = $(KOKKOS_LDFLAGS)
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
CHIMESINCL = -I$(TACC_SUNDIALS_INC)
CHIMESLIBS = -L$(TACC_SUNDIALS_LIB) -lsundials_cvode -lsundials_nvecserial -lsundials_core
endif
ifeq (yes,$(MG_USES_HYPRE))
HYPRE_INCL = -I$(TACC_HYPRE_INC)
HYPRE_LIBS = -L$(TACC_HYPRE_LIB) -lHYPRE
endif
MKL_INCL =
MKL_LIBS =
FFTW_INCL= -I$(TACC_FFTW3_INC)
FFTW_LIBS= -L$(TACC_FFTW3_LIB)
HDF5INCL = -I$(TACC_HDF5_INC) -DH5_USE_16_API
HDF5LIB  = -L$(TACC_HDF5_LIB) -lhdf5 -lz
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
endif

#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Lonestar6_CPU")
## Lonestar6 with the Kokkos OpenMP backend: the same Kokkos source path as "Lonestar6", dispatched
## to CPU threads. Host compiler, MPI, libraries and flags are identical to "Lonestar6" and the Kokkos
## version is the same (4.6.01), so the pair differs only in the Kokkos backend (as Frontier and
## Frontier_CPU do). Runs on the CPU nodes (normal, development) or on the GPU nodes as a CPU control.
## No nvcc, so GIZMO_GPU_COMPILER is undefined and the per-TU AllDeviceMirror blocks are skipped.
## Load modules: gcc/13.2.0 impi/21.12 kokkos/4.6.01-omp hdf5/1.14.6 fftw3/3.3.10
##               (+ hypre/2.31.0 for MHD_MODIFIED_GRADIENT, sundials/7.3.0 for CHIMES)
## i.e. the "Lonestar6" set with kokkos/4.6.01-omp in place of cuda and the self-built CUDA Kokkos.
CC       =  mpicc
CXX      =  mpicxx -std=c++17
FC       =  mpif90
OPTIMIZE = -O2 -g -march=znver3 -Wall
## the Kokkos OpenMP backend needs OpenMP whatever the Config says
OPTIMIZE += -fopenmp
KOKKOS_PATH     = $(TACC_KOKKOS_DIR)
KOKKOS_CPPFLAGS = -I$(TACC_KOKKOS_INC)
KOKKOS_LDFLAGS  = -L$(TACC_KOKKOS_LIB) -Wl,-rpath,$(TACC_KOKKOS_LIB)
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers
GPU_CXX     = mpicxx -std=c++17
GPU_CFLAGS  = $(KOKKOS_CPPFLAGS)
GPU_LDFLAGS = $(KOKKOS_LDFLAGS)
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
CHIMESINCL = -I$(TACC_SUNDIALS_INC)
CHIMESLIBS = -L$(TACC_SUNDIALS_LIB) -lsundials_cvode -lsundials_nvecserial -lsundials_core
endif
ifeq (yes,$(MG_USES_HYPRE))
HYPRE_INCL = -I$(TACC_HYPRE_INC)
HYPRE_LIBS = -L$(TACC_HYPRE_LIB) -lHYPRE
endif
MKL_INCL =
MKL_LIBS =
FFTW_INCL= -I$(TACC_FFTW3_INC)
FFTW_LIBS= -L$(TACC_FFTW3_LIB)
HDF5INCL = -I$(TACC_HDF5_INC) -DH5_USE_16_API
HDF5LIB  = -L$(TACC_HDF5_LIB) -lhdf5 -lz
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
endif


#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Horizon_GPU")
## Horizon (TACC), "GB" nodes: 2 Grace CPUs (144 Arm Neoverse-V2 cores, aarch64) + 4 GB200 GPUs (Blackwell, sm_100,
## NVLink-coherent with the CPU memory), Kokkos CUDA backend. Device TUs (GPU_OBJS) are compiled by nvcc_wrapper with
## nvc++ (the NVIDIA HPC compiler that mpicxx wraps) as host compiler; host TUs and the link use mpicxx.
## Load modules, ONE AT A TIME in this order (a single multi-module "module load" silently loads nothing):
##   nvidia/26.9 cuda/13.3 openmpi/5.0.11 ucc hdf5/1.14.6     (+ cmake to build Kokkos)
## gcc is not usable as the host compiler here: nvcc 13.x rejects gcc 16, and hdf5/fftw3 are not offered for gcc 15.
## There is no CUDA Kokkos module, and Kokkos 4.6 does not compile against CUDA 13, so each user builds Kokkos 4.7.01
## once, into $HOME (login node, a few minutes; HORIZON_KOKKOS_CUDA_DIR below is its install prefix), with the modules above:
##   KV=4.7.01; mkdir -p $HOME/apps/src && cd $HOME/apps/src
##   git clone --branch $KV --depth 1 https://github.com/kokkos/kokkos.git kokkos-$KV
##   export NVCC_WRAPPER_DEFAULT_COMPILER=nvc++
##   cmake -S kokkos-$KV -B kokkos-$KV/build-cuda-omp -DCMAKE_BUILD_TYPE=Release \
##     -DCMAKE_INSTALL_PREFIX=$HOME/apps/kokkos/$KV-cuda-omp-gb200 \
##     -DCMAKE_CXX_COMPILER=$HOME/apps/src/kokkos-$KV/bin/nvcc_wrapper -DCMAKE_CXX_STANDARD=17 \
##     -DCMAKE_CXX_FLAGS=-arch=sm_100 -DKokkos_ENABLE_SERIAL=ON -DKokkos_ENABLE_OPENMP=ON -DKokkos_ENABLE_CUDA=ON \
##     -DKokkos_ARCH_BLACKWELL100=ON
##   cmake --build kokkos-$KV/build-cuda-omp -j 8 && cmake --install kokkos-$KV/build-cuda-omp
## (OpenMP must be the host backend: with Serial alone every Kokkos host-space loop -- tree-build initialisation, the host
## route of the spatial index, ... -- runs on one core per rank.)
## (-DCMAKE_CXX_FLAGS=-arch=sm_100 is needed because nvcc_wrapper's default sm_70 is rejected by CUDA 13.)
## Login nodes have no GPU driver, so libcuda is linked from the toolkit's stub directory, which is deliberately not
## on the run-time path: the compute nodes supply the real driver.
## The TACC fftw3 module has no MPI interface or single-precision library, which PMGRID needs, so FFTW 3.3.10 is built once
## into $HOME (login node, a few minutes; nvc cannot compile its planner.c, so gcc compiles it and mpicc supplies the MPI headers):
##   curl -O https://www.fftw.org/fftw-3.3.10.tar.gz && tar xzf fftw-3.3.10.tar.gz && cd fftw-3.3.10
##   for prec in "" "--enable-float"; do mkdir -p build$prec && (cd build$prec && OMPI_CC=gcc CC=gcc MPICC=mpicc ../configure \
##     --prefix=$HOME/apps/fftw3/3.3.10 --enable-shared --enable-mpi --enable-openmp --enable-threads $prec && make -j8 && make install); done
## submit with idev/sbatch to the GPU queues (gpu-dev, gpu, ...; "debug" while the early-user system is being set up) and launch
## with ibrun. Set UCX_TLS=^xpmem in the job environment: with UCX's xpmem transport, MPI messages between ranks on the same node
## arrived with wrong contents beyond their first ~16 KiB (measured with these modules; the sender's buffer was verified intact).
## One rank per GPU: KOKKOS_MAP_DEVICE_ID_BY=mpi_rank. Two per GPU: unset it and give each rank
## CUDA_VISIBLE_DEVICES=$((OMPI_COMM_WORLD_LOCAL_RANK / 2)), so a rank uses the GPU on its own socket (cores 0-71 hold GPUs 0-1).
CC       =  mpicc
CXX      =  mpicxx -std=c++17
FC       =  mpif90
OPTIMIZE = -O2 -tp neoverse-v2 -Wall   # no -g: with it nvc++ takes ~455 s instead of ~86 s on gpu_neighbor_list.cc alone (measured)
ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -fopenmp
OPT     += -DGIZMO_FFTW_THREADS
FFTW_THREADS_LIB = yes
endif
HORIZON_KOKKOS_CUDA_DIR ?= $(HOME)/apps/kokkos/4.7.01-cuda-omp-gb200
KOKKOS_PATH     = $(HORIZON_KOKKOS_CUDA_DIR)
KOKKOS_CPPFLAGS = -I$(HORIZON_KOKKOS_CUDA_DIR)/include
KOKKOS_CXXFLAGS = --expt-relaxed-constexpr --expt-extended-lambda -arch=sm_100
KOKKOS_LDFLAGS  = -L$(HORIZON_KOKKOS_CUDA_DIR)/lib64 -Wl,-rpath,$(HORIZON_KOKKOS_CUDA_DIR)/lib64 -L$(TACC_CUDA_LIB) -Wl,-rpath,$(TACC_CUDA_LIB) -L$(TACC_CUDA_LIB)/stubs
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers -lcudart -lcuda
export NVCC_WRAPPER_DEFAULT_COMPILER = mpicxx
GPU_CXX     = $(HORIZON_KOKKOS_CUDA_DIR)/bin/nvcc_wrapper --std=c++17
GPU_CFLAGS  = $(KOKKOS_CPPFLAGS) $(KOKKOS_CXXFLAGS)
GPU_LDFLAGS = $(KOKKOS_LDFLAGS)
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
CHIMESINCL = -I$(TACC_SUNDIALS_INC)
CHIMESLIBS = -L$(TACC_SUNDIALS_LIB) -lsundials_cvode -lsundials_nvecserial -lsundials_core
endif
ifeq (yes,$(MG_USES_HYPRE))
HYPRE_INCL = -I$(TACC_HYPRE_INC)
HYPRE_LIBS = -L$(TACC_HYPRE_LIB) -lHYPRE
endif
MKL_INCL =
MKL_LIBS =
HORIZON_FFTW_DIR ?= $(HOME)/apps/fftw3/3.3.10
FFTW_INCL= -I$(HORIZON_FFTW_DIR)/include
FFTW_LIBS= -L$(HORIZON_FFTW_DIR)/lib -Wl,-rpath,$(HORIZON_FFTW_DIR)/lib
HDF5INCL = -I$(TACC_HDF5_INC) -DH5_USE_16_API
HDF5LIB  = -L$(TACC_HDF5_LIB) -lhdf5 -lz
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
## device cooling reads the particle storage in place here (coherent memory): 1048576 cells per launch instead of the generic
## 32768 cuts cooling by ~37% on a 36M-cell zoom with one or two ranks per GPU (measured); a Config that sets it keeps its own value
ifeq (,$(findstring GPU_COOLING_IN_PLACE_BATCH_CELLS,$(CONFIGVARS)))
OPT     += -DGPU_COOLING_IN_PLACE_BATCH_CELLS=1048576
endif
ifeq (,$(findstring GPU_NUCLEAR_IN_PLACE_BATCH_CELLS,$(CONFIGVARS)))
OPT     += -DGPU_NUCLEAR_IN_PLACE_BATCH_CELLS=1048576
endif
## default to coherent managed particle storage (=0) with runtime-adaptive host/device placement on Grace-Blackwell:
## GPU-dominated workloads keep full HBM3e bandwidth while host-dominated multi-rank tiny-N steps switch dynamically
## to Grace LPDDR5X inside one single binary; explicit GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY=1 or
## GPU_PARTICLE_STORAGE_PLACEMENT overrides in Config.sh remain honoured.
ifeq (,$(findstring GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY,$(CONFIGVARS)))
OPT     += -DGPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY=0
endif
## the tree build's bookkeeping passes and the import install on the device, the tree's node arrays device-preferred: fire2ics 8x18
## on 4 nodes 1.3-6.6% faster than the same tree code with host passes and host-preferred node arrays (measured, three jobs); a
## Config that sets either token keeps its own value
ifeq (,$(findstring GPU_TREE_PASSES_ON_DEVICE,$(CONFIGVARS)))
OPT     += -DGPU_TREE_PASSES_ON_DEVICE=1
endif
ifeq (,$(findstring GPU_TREE_NODE_ARRAYS_PLACEMENT,$(CONFIGVARS)))
OPT     += -DGPU_TREE_NODE_ARRAYS_PLACEMENT=2
endif
ifeq (,$(findstring GPU_TREE_STORAGE_PLACEMENT,$(CONFIGVARS)))
OPT     += -DGPU_TREE_STORAGE_PLACEMENT=2
endif
endif


#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Horizon_CPU")
## Horizon with the Kokkos OpenMP backend: the same Kokkos source path as "Horizon_GPU", dispatched to CPU threads.
## Host compiler, MPI, libraries and Kokkos version are identical to "Horizon_GPU", so the pair differs only in the Kokkos
## backend (as Frontier and Frontier_CPU do). Runs on the CPU nodes ("VV", Vera) or on the GB nodes' Grace cores as a
## CPU control. No nvcc, so GIZMO_GPU_COMPILER is undefined and the per-TU AllDeviceMirror blocks are skipped.
## Load modules, ONE AT A TIME, the same set as "Horizon_GPU": nvidia/26.9 cuda/13.3 openmpi/5.0.11 ucc hdf5/1.14.6
## (this openmpi, ucc and hdf5 are only offered inside the nvidia + cuda chain; nothing here compiles with nvcc)
## Kokkos is built once into $HOME (login node, a few minutes; HORIZON_KOKKOS_OMP_DIR below is its install prefix):
##   KV=4.7.01; mkdir -p $HOME/apps/src && cd $HOME/apps/src      (kokkos-$KV cloned as for "Horizon_GPU")
##   cmake -S kokkos-$KV -B kokkos-$KV/build-omp -DCMAKE_BUILD_TYPE=Release \
##     -DCMAKE_INSTALL_PREFIX=$HOME/apps/kokkos/$KV-omp -DCMAKE_CXX_COMPILER=nvc++ -DCMAKE_CXX_STANDARD=17 \
##     -DKokkos_ENABLE_SERIAL=ON -DKokkos_ENABLE_OPENMP=ON
##   cmake --build kokkos-$KV/build-omp -j 8 && cmake --install kokkos-$KV/build-omp
## FFTW: as for "Horizon_GPU" (same install, HORIZON_FFTW_DIR).
## -tp neoverse-v2 is the Grace core; the Vera cores (Armv9.2) run it unchanged, and a Vera-specific flag is not yet measured.
## Launch with ibrun and UCX_TLS=^xpmem, as for "Horizon_GPU" (the same-node message corruption is in MPI, not the GPU).
CC       =  mpicc
CXX      =  mpicxx -std=c++17
FC       =  mpif90
OPTIMIZE = -O2 -tp neoverse-v2 -Wall   # no -g: with it nvc++ takes ~455 s instead of ~86 s on gpu_neighbor_list.cc alone (measured)
## the Kokkos OpenMP backend needs OpenMP whatever the Config says
OPTIMIZE += -fopenmp
OPT     += -DGIZMO_FFTW_THREADS
FFTW_THREADS_LIB = yes
HORIZON_KOKKOS_OMP_DIR ?= $(HOME)/apps/kokkos/4.7.01-omp
KOKKOS_PATH     = $(HORIZON_KOKKOS_OMP_DIR)
KOKKOS_CPPFLAGS = -I$(HORIZON_KOKKOS_OMP_DIR)/include
KOKKOS_LDFLAGS  = -L$(HORIZON_KOKKOS_OMP_DIR)/lib64 -Wl,-rpath,$(HORIZON_KOKKOS_OMP_DIR)/lib64
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers
GPU_CXX     = mpicxx -std=c++17
GPU_CFLAGS  = $(KOKKOS_CPPFLAGS)
GPU_LDFLAGS = $(KOKKOS_LDFLAGS)
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
CHIMESINCL = -I$(TACC_SUNDIALS_INC)
CHIMESLIBS = -L$(TACC_SUNDIALS_LIB) -lsundials_cvode -lsundials_nvecserial -lsundials_core
endif
ifeq (yes,$(MG_USES_HYPRE))
HYPRE_INCL = -I$(TACC_HYPRE_INC)
HYPRE_LIBS = -L$(TACC_HYPRE_LIB) -lHYPRE
endif
MKL_INCL =
MKL_LIBS =
HORIZON_FFTW_DIR ?= $(HOME)/apps/fftw3/3.3.10
FFTW_INCL= -I$(HORIZON_FFTW_DIR)/include
FFTW_LIBS= -L$(HORIZON_FFTW_DIR)/lib -Wl,-rpath,$(HORIZON_FFTW_DIR)/lib
HDF5INCL = -I$(TACC_HDF5_INC) -DH5_USE_16_API
HDF5LIB  = -L$(TACC_HDF5_LIB) -lhdf5 -lz
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
endif


#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Frontera_Kokkos")
## Frontera (CPU-only, Cascade Lake) with Kokkos OpenMP backend.
## Same Kokkos source path as Vista_CPU (CPU dispatch), Intel compiler + TACC libs.
## GIZMO_GPU_COMPILER is NOT defined (no nvcc) -> device-mirror blocks skipped,
## GPU-ported TUs build with mpicxx + Kokkos includes, dispatch to OpenMP threads.
## Load modules: intel/23.1.0 impi/21.9.0 kokkos/4.6.01-omp fftw3/3.3.10 hdf5/1.14.6 hypre/2.31.0
## (kokkos/4.6.01-omp sets TACC_KOKKOS_DIR/INC/LIB/BIN)
CC       =  mpicc
CXX      =  mpicxx -std=c++17
OPTIMIZE = -ggdb -O2 -xCORE-AVX2 -Wno-unknown-pragmas -Wall -Wno-format-security
## The Intel compilers default to a FAST floating-point model, unlike gcc and clang.
## That default alone breaks the position->key contract in declarations/typedefs.h, which is
## why no -ffast-math appears above and the build still refused to compile: the contract needs
## reciprocal substitution AND fused multiply-add both held off, and the two are separate
## switches.  Correctness before speed here -- a key that disagrees between the domain
## exchange and the tree build detaches a particle from every rank's tree, silently.
OPTIMIZE += -fp-model=precise -no-fma
## OpenMP required for the Kokkos OpenMP backend (unconditional, not gated on OPENMP config)
OPTIMIZE += -qopenmp
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
CHIMESINCL = -I$(TACC_SUNDIALS_INC)
CHIMESLIBS = -L$(TACC_SUNDIALS_LIB) -lsundials_cvode -lsundials_nvecserial
endif
ifeq (yes,$(MG_USES_HYPRE))
## hypre module sets TACC_HYPRE_INC + TACC_HYPRE_LIB
ifdef TACC_HYPRE_INC
HYPRE_INCL = -I$(TACC_HYPRE_INC)
HYPRE_LIBS = -L$(TACC_HYPRE_LIB) -lHYPRE
else ifdef TACC_HYPRE_DIR
HYPRE_INCL = -I$(TACC_HYPRE_DIR)/include
HYPRE_LIBS = -L$(TACC_HYPRE_DIR)/lib -lHYPRE
endif
endif
## Kokkos OpenMP backend (TACC module sets TACC_KOKKOS_INC/LIB)
KOKKOS_INCL     = -I$(TACC_KOKKOS_INC)
KOKKOS_CPPFLAGS = -I$(TACC_KOKKOS_INC)
KOKKOS_LIBS_PATH= -L$(TACC_KOKKOS_LIB) -Wl,-rpath,$(TACC_KOKKOS_LIB)
KOKKOS_LIBS     = -lkokkoscore -lkokkoscontainers
## GPU-ported TUs: same compiler (mpicxx), just add Kokkos includes
GPU_CXX    = mpicxx -std=c++17
GPU_CFLAGS = $(KOKKOS_INCL)
GPU_LDFLAGS= $(KOKKOS_LIBS_PATH)
## MKL only for the PARDISO backend of the MG solve (TACC's intel module sets TACC_MKL_INC/LIB)
ifeq (MHD_MODIFIED_GRADIENT_USE_PARDISO,$(findstring MHD_MODIFIED_GRADIENT_USE_PARDISO,$(CONFIGVARS)))
MKL_INCL = -I$(TACC_MKL_INC)
MKL_LIBS = -L$(TACC_MKL_LIB) -Wl,-rpath,$(TACC_MKL_LIB) -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread -ldl
endif
FFTW_INCL= -I$(TACC_FFTW3_INC)
FFTW_LIBS= -L$(TACC_FFTW3_LIB)
HDF5INCL = -I$(TACC_HDF5_INC) -DH5_USE_16_API
HDF5LIB  = -L$(TACC_HDF5_LIB) -lhdf5 -lz
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
endif


#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"CaltechHPC")
CC       =  mpicc
CXX      =  mpic++
OPTIMIZE = -O2 -xCORE-AVX2
ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -qopenmp
endif
ifeq (yes,$(MG_USES_HYPRE))
HYPRE_VERSION := $(shell ls /opt/homebrew/Cellar/hypre/ 2>/dev/null | sort -V | tail -n 1)
HYPRE_INCL = -I/opt/homebrew/Cellar/hypre/$(HYPRE_VERSION)/include/
HYPRE_LIBS = -L/opt/homebrew/Cellar/hypre/$(HYPRE_VERSION)/lib/ -lHYPRE
endif
MKL_INCL = -I$(CPATH)
MKL_LIBS = -L$(LIBRARY_PATH) -mkl=sequential
FFTW_INCL= -I$(CPATH)
FFTW_LIBS= -L$(LIBRARY_PATH)
HDF5INCL = -I$(CPATH) -DH5_USE_16_API
HDF5LIB  = -L$(LIBRARY_PATH) -lhdf5 -lz
MPICHLIB = #
OPT     += -DHDF5_DISABLE_VERSION_CHECK
# Compiles with following modules:   1) intel/20.1    2) hdf5/1.10.1   3) fftw/3.3.7
endif

#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"BigRed200")
CC       =  cc # For Cray use this instead of mpicc
CXX      =  CC # mpic++
OPTIMIZE =  -O2

# Extra compile time warning flags
# OPTIMIZE += -Wall -Wextra -Wuninitialized -Wno-unused-parameter -Wno-unused-function -Wno-sign-conversion -Wno-unused-variable -Wno-unused-but-set-variable

ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -qopenmp
endif
# All the library paths are already setup
MKL_INCL =
MKL_LIBS = -mkl=sequential
FFTW_INCL=
FFTW_LIBS=
HDF5INCL =
HDF5LIB  = -lhdf5 -lz
MPICHLIB =

# For mpi intel compilers and HDF5
OPT += -DUSE_MPI_IN_PLACE -DH5_USE_16_API -DNO_ISEND_IRECV_IN_DOMAIN -DHDF5_DISABLE_VERSION_CHECK
## modules to load: (August 2025)
## module swap PrgEnv-gnu PrgEnv-intel
## module swap cray-mpich-ucx/9.0.0 cray-mpich-ucx/8.1.32  # currently defaults to a pre-release mpi version
## module load cray-fftw cray-hdf5
## srun --cpus-per-task=$SLURM_CPUS_PER_TASK --ntasks-per-node=$SLURM_NTASKS_PER_NODE --nodes=$SLURM_JOB_NUM_NODES ./GIZMO ./gizmo_parameters.txt
endif

#----------------------------------------------------------------------------------------------
ifeq ($(SYSTYPE),"Expanse")
CC       = mpicc
CXX      = mpicxx
OPTIMIZE = -O3   # not -Ofast: that implies -ffast-math, see the position->key contract in declarations/typedefs.h
ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -qopenmp
endif
FFTW_INCL= -I$(FFTWHOME)/include
FFTW_LIBS= -L$(FFTWHOME)/lib
HDF5INCL = -I$(HDF5HOME)/include -DH5_USE_16_API
HDF5LIB  = -L$(HDF5HOME)/lib -lhdf5 -lz
MPICHLIB = #
OPT     += #
## modules to load
## module load slurm intel openmpi_ib fftw/2.1.5 hdf5
## run job with
## mpirun -v -x LD_LIBRARY_PATH ./GIZMO params.txt
endif

## MacBookCellar with Kokkos (OpenMP backend) — for testing GPU code paths without a GPU.
## Kokkos::parallel_for dispatches to OpenMP threads, SharedSpace = HostSpace.
## GPU TU files (cooling.cc, density_gpu.cc, etc.) are compiled with the same mpicxx
## compiler but with Kokkos include flags. GIZMO_GPU_COMPILER is NOT defined (no nvcc),
## so the per-TU AllDeviceMirror blocks are skipped and All remains the normal extern global.
## Install: brew install kokkos (needs libomp: brew install libomp)
ifeq ($(SYSTYPE),"MacBookCellar_Kokkos")
CC       =  mpicc
CXX      =  mpicxx -std=c++20
OPTIMIZE = -O3 -funroll-loops -march=native   # no -ffast-math: see the position->key contract in declarations/typedefs.h
OPTIMIZE += -Wno-unused-command-line-argument
## OpenMP is required for Kokkos OpenMP backend
OPTIMIZE += -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include
OPTIMIZE += -L/opt/homebrew/opt/libomp/lib -lomp
## Kokkos paths (homebrew)
KOKKOS_INCL = -I/opt/homebrew/opt/kokkos/include
KOKKOS_CPPFLAGS = -I/opt/homebrew/opt/kokkos/include
KOKKOS_LIBS_PATH = -L/opt/homebrew/opt/kokkos/lib
KOKKOS_LIBS = -lkokkoscore -lkokkoscontainers
## GPU TU files: same compiler, just add Kokkos includes
GPU_CXX    = mpicxx -std=c++20
GPU_CFLAGS = $(KOKKOS_INCL)
GPU_LDFLAGS = $(KOKKOS_LIBS_PATH)
ifeq (yes,$(MG_USES_HYPRE))
HYPRE_VERSION := $(shell ls /opt/homebrew/Cellar/hypre/ 2>/dev/null | sort -V | tail -n 1)
HYPRE_INCL = -I/opt/homebrew/Cellar/hypre/$(HYPRE_VERSION)/include/
HYPRE_LIBS = -L/opt/homebrew/Cellar/hypre/$(HYPRE_VERSION)/lib/ -lHYPRE
endif
## SkyNet (NUCLEAR_NETWORK_SOLVER=1 only)
SKYNET_PATH ?= $(HOME)/.local
SKYNET_EXTRA_INCL ?= -I/opt/homebrew/include
SKYNET_EXTRA_LIBS ?= -L/opt/homebrew/lib -L/opt/homebrew/opt/gcc/lib/gcc/current -lhdf5_cpp -lhdf5 -lboost_filesystem -lboost_serialization -lgsl -lgslcblas -framework Accelerate -lgfortran
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
# Homebrew's SUNDIALS (`brew install sundials`, 7.x; see the note at the CHIMESINCL/CHIMESLIBS defaults above)
CHIMESINCL = -I/opt/homebrew/opt/sundials/include
CHIMESLIBS = -L/opt/homebrew/opt/sundials/lib -lsundials_cvode -lsundials_nvecserial -lsundials_core
endif
MKL_INCL = #
MKL_LIBS = #
FFTW_INCL= -I/opt/homebrew/Cellar/fftw/3.3.10_3/include
FFTW_LIBS= -L/opt/homebrew/Cellar/fftw/3.3.10_3/lib
HDF5_VERSION := $(shell ls /opt/homebrew/Cellar/hdf5/ 2>/dev/null | sort -V | tail -n 1)
HDF5INCL = -I/opt/homebrew/Cellar/hdf5/$(HDF5_VERSION)/include -DH5_USE_16_API
HDF5LIB  = -L/opt/homebrew/Cellar/hdf5/$(HDF5_VERSION)/lib -lhdf5 -lz
MPICHLIB = #
OPT     += -DCHIMES_USE_DOUBLE_PRECISION -DGIZMO_GPU_ARENA_DEBUG
endif

#----------------------------
ifeq ($(SYSTYPE),"github-ubuntu")
CC       =  mpicc
CXX      =  mpicxx
OPTIMIZE = -g -fcommon -O1 -funroll-loops -finline-functions -funswitch-loops -fpredictive-commoning -fgcse-after-reload -fipa-cp-clone  ## optimizations for gcc compilers (1/2)
OPTIMIZE += -ftree-loop-distribute-patterns -fvect-cost-model -ftree-partial-pre   ## optimizations for gcc compilers (2/2)
OPTIMIZE += -g -Wall # compiler warnings
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
CXX     = mpic++
CHIMESINCL = -I/usr/include/sundials
CHIMESLIBS = -L/usr/lib -lsundials_cvode -lsundials_nvecserial
endif
ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -fopenmp # openmp required compiler flags
endif
MKL_INCL = #
MKL_LIBS = #
FFTW_INCL= -I/usr/include
FFTW_LIBS= -L/usr/lib
HDF5INCL = -I/usr/include/hdf5/openmpi -DH5_USE_16_API
HDF5LIB  = -L/usr/lib/x86_64-linux-gnu/hdf5/openmpi/ -lhdf5 -lz
MPICHLIB = #
OPT     += -DCHIMES_USE_DOUBLE_PRECISION
## to get required packages: sudo apt install libhdf5-openmpi-dev libopenmpi-dev
endif

#----------------------------
# Should work on any Flatiron institute linux cluster environment: rusty, popeye and linux workstations
ifeq ($(SYSTYPE),"RUSTY")
CC       =   mpicc
ifeq (SOFTDOUBLEDOUBLE,$(findstring SOFTDOUBLEDOUBLE,$(OPT)))
CC       =   mpicxx
endif
OPTIMIZE =  -O3 -funroll-loops -march=native -g -Wall   # no -ffast-math: see the position->key contract in declarations/typedefs.h
ifeq (OPENMP,$(findstring OPENMP,$(CONFIGVARS)))
OPTIMIZE += -fopenmp
endif
FFTW3_BASE= /mnt/sw/nix/store/bjzkf3pwcw0gy54db19kd4rl0xdiq98s-fftw-3.3.10/.
FFTW_INCL= -I$(FFTW3_BASE)/include
FFTW_LIBS= -L$(FFTW3_BASE)/lib -Xlinker -R -Xlinker $(FFTW3_BASE)/lib
MPICHLIB =
HDF5INCL = -I$(HDF5_BASE)/include -DH5_USE_16_API
HDF5LIB  = -L$(HDF5_BASE)/lib -Xlinker -R -Xlinker $(HDF5_BASE)/lib -lhdf5 -lz
endif

#----------------------------
# Rusty AMD Genoa nodes (--constraint=genoa), Kokkos OpenMP backend. Select with
# `export SYSTYPE=RUSTY_GENOA` or a ~/.gizmo file. Unlike "RUSTY" above, this sets CXX/FC and the
# Kokkos and GSL paths, which the Kokkos translation units need even in a CPU-only build.
ifeq ($(SYSTYPE),"RUSTY_GENOA")
CC       =   mpicc
CXX      =   mpicxx -std=c++20
ifeq (SOFTDOUBLEDOUBLE,$(findstring SOFTDOUBLEDOUBLE,$(OPT)))
CC       =   mpicxx
endif
FC       =   mpifort
## plain -O2 like the other Kokkos CPU systypes; no -ffast-math or -march (see the position->key
## contract in declarations/typedefs.h). OPT_EXTRA adds flags without editing this file.
OPTIMIZE =  -O2 -funroll-loops -g -Wall $(OPT_EXTRA)
OPTIMIZE += -fopenmp   # the Kokkos OpenMP backend needs it whether or not OPENMP is set
## There is no Kokkos module on Rusty, so each user builds one once (OpenMP backend, here 4.4.01):
##   module load modules/2.4-20250724 gcc openmpi cmake
##   cmake -S <kokkos source> -B <build dir> -DCMAKE_INSTALL_PREFIX=$HOME/opt/kokkos-openmp -DCMAKE_BUILD_TYPE=Release
##     -DCMAKE_CXX_STANDARD=20 -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DBUILD_SHARED_LIBS=ON
##     -DKokkos_ENABLE_OPENMP=ON -DKokkos_ENABLE_SERIAL=ON -DKokkos_ARCH_ZEN4=ON
##   cmake --build <build dir> -j 16 && cmake --install <build dir>
## Installed into the default below. KOKKOS_PATH resolves make command line > environment > $(HOME)/opt/kokkos-openmp. A plain
## "?=" cannot do this: the unconditional "KOKKOS_PATH =" near the top of this file overrides the
## environment and leaves the variable defined but empty, and the test harness runs a bare `make`.
ifeq ($(strip $(KOKKOS_PATH)),)
KOKKOS_PATH := $(shell echo $$KOKKOS_PATH)
endif
ifeq ($(strip $(KOKKOS_PATH)),)
KOKKOS_PATH := $(HOME)/opt/kokkos-openmp
endif
KOKKOS_INCL = -I$(KOKKOS_PATH)/include
KOKKOS_CPPFLAGS = -I$(KOKKOS_PATH)/include
KOKKOS_LIBS_PATH = -L$(KOKKOS_PATH)/lib64 -L$(KOKKOS_PATH)/lib -Xlinker -R -Xlinker $(KOKKOS_PATH)/lib64 -Xlinker -R -Xlinker $(KOKKOS_PATH)/lib
KOKKOS_LIBS = -lkokkoscore -lkokkoscontainers
GPU_CXX    = mpicxx -std=c++20
GPU_CFLAGS = $(KOKKOS_INCL) -fopenmp
GPU_LDFLAGS = $(KOKKOS_LIBS_PATH)
GSL_INCL = -I$(GSL_BASE)/include
GSL_LIBS = -L$(GSL_BASE)/lib -Xlinker -R -Xlinker $(GSL_BASE)/lib -lgsl -lgslcblas
FFTW3_BASE= /mnt/sw/nix/store/bjzkf3pwcw0gy54db19kd4rl0xdiq98s-fftw-3.3.10/.
FFTW_INCL= -I$(FFTW3_BASE)/include
FFTW_LIBS= -L$(FFTW3_BASE)/lib -Xlinker -R -Xlinker $(FFTW3_BASE)/lib
MPICHLIB =
HDF5INCL = -I$(HDF5_BASE)/include -DH5_USE_16_API
HDF5LIB  = -L$(HDF5_BASE)/lib -Xlinker -R -Xlinker $(HDF5_BASE)/lib -lhdf5 -lz
endif


#----------------------------------------------------------------------------------------------
#----------------------------------------------------------------------------------------------
#----------------------------------------------------------------------------------------------


#
# different code groups that need to be compiled. the groupings below are
# arbitrary (they will all be added to OBJS and compiled, and if they are
# un-used it should be through use of macro flags in the source code). But
# they are grouped below for the sake of clarity when adding/removing code
# blocks in the future
#
CORE_OBJS =	core/main.o core/accel.o core/timestep.o core/init.o file_io/restart.o file_io/io.o \
			core/predict.o declarations/global.o core/begrun.o core/run.o core/gizmo_fatal.o declarations/allvars.o \
			declarations/lifecycle_counters.o \
			file_io/read_ic.o file_io/hdf5_deflate_filter.o domain/domain.o core/driftfac.o core/kicks.o \
			mesh/ghost_exchange.o mesh/ghost_writeback.o mesh/neighbor_list.o mesh/sfc_tiles.o mesh/gpu_dirty_tracker.o mesh/source_reach_map.o mesh/mode_b_p2p_transport.o compile_time_info.o mesh/merge_split.o \
			core/transport_subcycle.o

SYSTEM_OBJS =   system/system.o \
				system/allocate.o \
				system/mymalloc.o \
				system/parallel_sort.o \
                system/peano.o \
                system/parallel_sort_special.o \
                system/mpi_util.o \
                system/memory_ledger.o \
                system/pinning.o

GRAVITY_OBJS  = gravity/forcetree.o \
                gravity/forcetree_update.o \
                gravity/gravtree.o \
				gravity/cosmology.o \
				gravity/pm_periodic.o \
                gravity/pm_nonperiodic.o \
                gravity/longrange.o \
                gravity/ags_rkern.o \
                gravity/let_pack.o

HYDRO_OBJS = 	hydro/hydro_toplevel.o \
				hydro/density.o \
				hydro/gradients.o \
				hydro/hydro_corridor.o \
				hydro/cr_shock_finder.o \
				turb/dynamic_diffusion.o \
				turb/dynamic_diffusion_velocities.o \
				turb/turb_powerspectra.o
## turb/turb_driving.o is in GPU_OBJS (compiled by nvcc_wrapper for Kokkos offload)

## GPU_OBJS: files compiled by nvcc_wrapper (Kokkos CUDA backend) with GPU_CFLAGS.
## Must NOT also appear in OBJS/EOSCOOL_OBJS or the pattern rule will create duplicate symbols.
## eos/eos.o is here because it contains yhelium/Get_Gas_Mean_Molecular_Weight_mu/
## Get_Gas_Molecular_Mass_Fraction which are called from device cooling functions.
GPU_OBJS = mesh/mode_b_local_walker.o core/gpu_drift.o cooling/cooling.o eos/eos.o hydro/density_gpu.o hydro/density_loop.o hydro/cellcorrections_loop.o hydro/gradients_loop.o hydro/hydro_force_loop.o hydro/mg_gradient_correction.o mesh/gpu_neighbor_list.o mesh/neighbor_loop_runner.o radiation/rt_chem.o turb/turb_driving.o turb/difffilter_loop.o solids/grain_drag.o galaxy_sf/dm_dispersion.o galaxy_sf/dm_dispersion_loop.o gravity/ags_density_loop.o gravity/ags_force_loop.o gravity/star_direct_gravity.o sidm/dm_fuzzy_loop.o sidm/cbe_integrator_gpu.o sidm/cbe_integrator_gradients.o sidm/cbe_collisions.o radiation/rt_source_injection_loop.o radiation/cbe_rad_packet_loop.o galaxy_sf/thermal_fb.o galaxy_sf/thermal_fb_loop.o sinks/sink_feed.o sinks/sink_feed_loop.o sinks/sink_environment.o sinks/sink_env1_loop.o sinks/sink_env2_loop.o galaxy_sf/mechfb_loop.o solids/grain_physics_loop.o sinks/sink_swallow_and_kick.o sinks/sink_swk_loop.o galaxy_sf/radfb_rp_loop.o system/gpu_particles_arena.o system/kokkos_mem_telemetry.o gravity/gpu_gravity_tree.o gravity/gpu_gravtree.o gravity/gpu_moment_refresh.o gravity/gpu_nextnode_thread.o gravity/gpu_morton.o gravity/gpu_peano_walk.o domain/gpu_domain.o gravity/gpu_topology_build.o gravity/gpu_topology_finalize.o gravity/gpu_pseudo_update.o gravity/gpu_let_pack.o gravity/gpu_force_drift.o gravity/gpu_force_update.o
## Nuclear network files are added to GPU_OBJS below (conditional on NUCLEAR_NETWORK)
EOSCOOL_OBJS =  \
				cooling/grackle.o \
				cooling/simple_chemistry.o \
				eos/hydrogen_molecule.o \
				eos/cosmic_ray_fluid/cosmic_ray_utilities.o \
				solids/elastic_physics.o \
				solids/grain_physics.o \
				solids/grain_promotion.o \
				solids/ism_dust_chemistry.o

STARFORM_OBJS = galaxy_sf/sfr_eff.o \
                galaxy_sf/stellar_evolution.o \
                galaxy_sf/mechanical_fb.o \
                galaxy_sf/radfb_local.o \
                galaxy_sf/dm_heating.o
# galaxy_sf/thermal_fb.o is in GPU_OBJS (3e.2): the runner-template caller
# transitively includes thermal_fb_loop.h → Kokkos_Core.hpp, so the TU must
# build with $(GPU_CC) (nvcc_wrapper on Vista) like sinks/sink_feed.o.
# galaxy_sf/radfb_local.o stays in STARFORM_OBJS (host-only): radfb_local.cc
# contains only HII_heating_singledomain + do_the_local_ionization (legacy
# host code with many bare All.* reads). The RP runner-template caller
# `radiation_pressure_winds_consolidated` lives in radfb_rp_loop.cc (a GPU
# TU). The macro-poisoning rationale for the split is gone under the
# per-TU AllDeviceMirror scheme (device-pass-only macro), but keeping
# radfb_local.cc out of GPU_OBJS still saves compile time + avoids
# pulling Kokkos headers into the unrelated host code.
# galaxy_sf/dm_dispersion.o and galaxy_sf/dm_dispersion_loop.o are in GPU_OBJS
# (3d.D): dm_dispersion.cc includes dm_dispersion_loop.h → Kokkos_Core.hpp.

SINK_OBJS = sinks/sink.o \
            sinks/sink_util.o
## sinks/sink_swallow_and_kick.o moved to GPU_OBJS (3d.3) — the .cc now
## includes sink_swk_loop.h which pulls in Kokkos_Core.hpp via the inline
## pair body's atomics, so CUDA backend requires nvcc_wrapper compilation.
## sinks/sink_swk_loop.o is in GPU_OBJS for the same reason.
## sinks/sink_env2_loop.o is in GPU_OBJS (3d.2): the .cc uses
## Kokkos::kokkos_malloc / kokkos_free in populate/cleanup_device_context
## (per-active Jgas/Jstar UVM staging), so the CUDA backend requires
## nvcc_wrapper compilation. The header is Kokkos-free (pure i-side
## pair body) so consumers (sink_environment.cc) stay host-pattern.
## sinks/sink_feed.o and sinks/sink_feed_loop.o are in GPU_OBJS (3d.1) —
## both pull in Kokkos_Core.hpp via sink_feed_loop.h's atomics, so the
## CUDA backend requires nvcc_wrapper compilation. On Mac OpenMP backend
## GPU_CC falls back to CXX so the same rule still works.
## sinks/sink_environment.o and sinks/sink_env1_loop.o moved to GPU_OBJS
## (descope-fix audit, 2026-05-21) — sink_env1_loop.h now includes
## Kokkos_Core.hpp unconditionally (Plan #1's Kokkos::atomic_min on
## P[j].SwallowTime under SINGLE_STAR_SINK_DYNAMICS+SINK_GRAVCAPTURE_GAS).
## sink_environment.cc transitively pulls in the header, so it also requires
## nvcc_wrapper to avoid the catastrophic KOKKOS_ENABLE_CUDA / __CUDACC__
## diagnostic that mpicxx triggers on Kokkos_Setup_Cuda.hpp.

RHD_OBJS =  radiation/rt_utilities.o \
			radiation/rt_source_injection.o \
			radiation/rt_dust_opacity.o
## radiation/rt_chem.o is in GPU_OBJS (compiled by nvcc_wrapper for Kokkos offload)

FOF_OBJS =	structure/fof.o \
			structure/group_search.o \
			structure/subfind/subfind.o \
			structure/subfind/subfind_vars.o \
			structure/subfind/subfind_collective.o \
			structure/subfind/subfind_serial.o \
			structure/subfind/subfind_so.o \
			structure/subfind/subfind_cont.o \
			structure/subfind/subfind_distribute.o \
			structure/subfind/subfind_findlinkngb.o \
			structure/subfind/subfind_nearesttwo.o \
			structure/subfind/subfind_modern_search.o \
			structure/subfind/subfind_loctree.o \
			structure/subfind/subfind_potential.o \
			structure/subfind/subfind_density.o \
			structure/twopoint.o

MISC_OBJS = sidm/cbe_integrator.o \
			sidm/dm_fuzzy.o \
			sidm/sidm_core.o

## name of executable and optimizations
EXEC   = GIZMO
OPTIONS = $(OPTIMIZE) $(OPT)

## combine all the objects above
GR_OBJS = gr/gr_utils.o

OBJS  = $(CORE_OBJS) $(SYSTEM_OBJS) $(GRAVITY_OBJS) $(HYDRO_OBJS) $(GR_OBJS) \
		$(EOSCOOL_OBJS) $(STARFORM_OBJS) $(SINK_OBJS) $(RHD_OBJS) \
		$(FOF_OBJS) $(MISC_OBJS)
## GPU_OBJS are kept separate so the pattern rule does not override their specific compile rules


## include files needed at compile time for the above objects
INCL    += gr/gr.h gr/gr_functions.h gr/gr_con2prim_functions.h gr/gr_riemann_functions.h gr/gr_kick_functions.h gr/gr_source_functions.h
INCL    += 	declarations/allvars.h \
			core/proto.h \
			gravity/forcetree.h \
			gravity/myfftw3.h \
			domain/domain.h \
			domain/domain_key_functions.h \
			domain/domain_cost_functions.h \
			system/myqsort.h \
			mesh/kernel.h \
			eos/eos.h \
			sinks/sink.h \
			structure/fof.h \
			structure/subfind/subfind.h \
			cooling/cooling.h \
			Makefile


## now we add special cases dependent on compiler flags. normally we would
##  include the files always, and simply use the in-file compiler variables
##  to determine whether certain code is compiled [this allows us to take
##  advantage of compiler logic, and makes it easier for the user to
##  always specify what they want]. However special cases can arise, if e.g.
##  there are certain special libraries needed, or external compilers, for
##  certain features

# helmholtz eos — now pure C++ (ported from Fortran), no Fortran compiler needed
ifeq (EOS_HELMHOLTZ,$(findstring EOS_HELMHOLTZ,$(CONFIGVARS)))
OBJS    += eos/eos_interface.o eos/helmholtz/helmholtz.o
INCL    += eos/helmholtz/helmholtz.h
endif

ifeq (EOS_ANEOS,$(findstring EOS_ANEOS,$(CONFIGVARS)))
OBJS    += eos/aneos.o
INCL    += eos/aneos.h
endif

ifeq (OUTPUT_MASS_METAL_ENERGY_LEDGER,$(findstring OUTPUT_MASS_METAL_ENERGY_LEDGER,$(CONFIGVARS)))
OBJS    += system/ledger.o
endif
ifeq (OUTPUT_ENERGY_STEP_TRACE,$(findstring OUTPUT_ENERGY_STEP_TRACE,$(CONFIGVARS)))
GPU_OBJS += system/energy_step_trace.o
endif

# cpu.txt timing breakdown (OUTPUT_TIMING_BREAKDOWN): Kokkos Tools callbacks and device events; empty without the flag
GPU_OBJS += system/timing_breakdown.o

# history-based subhalo finder (SUBFIND_HBT): host driver, Kokkos kernels of the unbinding in a device object
ifeq (SUBFIND_HBT,$(findstring SUBFIND_HBT,$(CONFIGVARS)))
INCL     += structure/hbt/hbt_key.h
GPU_OBJS += structure/hbt/hbt_kokkos.o
INCL     += structure/hbt/hbt_unbind_core.h structure/hbt/hbt_kernel_gizmo.h structure/hbt/hbt_tree_potential.h structure/hbt/hbt_kokkos.h structure/hbt/hbt_kokkos_kernels.h
OBJS     += structure/hbt/hbt_subfind.o
INCL     += structure/hbt/hbt_catalogue.h structure/hbt/hbt_history_core.h structure/hbt/hbt_group_core.h structure/hbt/hbt_unbind_dist.h \
            structure/hbt/hbt_collective_mpi.h structure/hbt/hbt_so_core.h
endif

# single-star records (GALSF_RESOLVEDISM): per-star slots that follow the particle through exchange, restart and snapshots
ifeq (GALSF_RESOLVEDISM,$(findstring GALSF_RESOLVEDISM,$(CONFIGVARS)))
OBJS     += galaxy_sf/single_star_record.o
INCL     += galaxy_sf/single_star_record.h galaxy_sf/single_star_imf.h galaxy_sf/single_star_sf_event.h
endif
# single stars sampled from the IMF (GALSF_RESOLVEDISM_SAMPLE_IMF): the gas collection runs as neighbour loops
ifeq (GALSF_RESOLVEDISM_SAMPLE_IMF,$(findstring GALSF_RESOLVEDISM_SAMPLE_IMF,$(CONFIGVARS)))
GPU_OBJS += galaxy_sf/sfr_collect_gas.o
INCL     += galaxy_sf/sfr_collect_gas_loop.h
endif

# single-star stellar evolution tables (stella-tables, installed with scripts/get_stella_tables.sh); the lookups are
# header-only (stellar_evolution_tables.h), the load and the device copy are GPU-compiled
ifeq (GALSF_RESOLVEDISM_STELLAR_TABLES,$(findstring GALSF_RESOLVEDISM_STELLAR_TABLES,$(CONFIGVARS)))
GPU_OBJS += galaxy_sf/stellar_evolution_tables.o
OBJS     += galaxy_sf/stellar_tables_check.o
INCL     += galaxy_sf/stellar_evolution_tables.h galaxy_sf/stellar_tables_view.h galaxy_sf/stella_tables_check.h
ifneq (,$(filter GALSF_FB_MECHANICAL,$(CONFIGVARS)))
OBJS     += galaxy_sf/single_star_feedback.o
endif
endif
ifeq (GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION,$(findstring GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION,$(CONFIGVARS)))
GPU_OBJS += galaxy_sf/photoion_per_direction.o
INCL     += galaxy_sf/photoion_per_direction.h
endif
ifeq (GALSF_RESOLVEDISM_RADPRESSURE,$(findstring GALSF_RESOLVEDISM_RADPRESSURE,$(CONFIGVARS)))
GPU_OBJS += galaxy_sf/stella_radpressure.o
INCL     += galaxy_sf/stella_radpressure_loop.h
endif

# nuclear reaction network — nuclear.o is GPU-compiled; physics functions are header-only
# (nuclear_physics_functions.h, included by nuclear.cc) so no separate physics .o is needed.
ifeq (NUCLEAR_NETWORK,$(findstring NUCLEAR_NETWORK,$(CONFIGVARS)))
GPU_OBJS += nuclear/nuclear.o
INCL     += nuclear/nuclear.h nuclear/nuclear_physics_functions.h
endif
ifeq (NUCLEAR_NETWORK_SOLVER 1,$(findstring NUCLEAR_NETWORK_SOLVER 1,$(CONFIGVARS)))
OBJS    += nuclear/nuclear_skynet.o
# SKYNET_PATH = SkyNet's install prefix, set in your SYSTYPE block, the environment or on the make line.
# SKYNET_EXTRA_LIBS and SKYNET_EXTRA_INCL = the libraries SkyNet itself needs and any include directories for them, which depend on the machine: override them in your SYSTYPE block.
SKYNET_EXTRA_LIBS ?= -lhdf5_cpp -lhdf5 -lboost_filesystem -lboost_serialization -lgsl -lgslcblas -llapack -lgfortran
SKYNETINCL = $(if $(SKYNET_PATH),-I$(SKYNET_PATH)/include/SkyNet -I$(SKYNET_PATH)/include) $(SKYNET_EXTRA_INCL)
SKYNETLIBS = $(if $(SKYNET_PATH),-L$(SKYNET_PATH)/lib -Wl$(comma)-rpath$(comma)$(SKYNET_PATH)/lib) -lskynet $(SKYNET_EXTRA_LIBS)
else
SKYNETINCL =
SKYNETLIBS =
endif
ifeq (NUCLEAR_NETWORK_SOLVER 2,$(findstring NUCLEAR_NETWORK_SOLVER 2,$(CONFIGVARS)))
OBJS    += nuclear/nuclear_torch.o
TORCHLIBS = # the solver 2 stub links nothing; a real library is named here
else
TORCHLIBS =
endif

# chimes files are treated as special for now because they require special external libraries (e.g. sundials) that are otherwise not
#   used anywhere else in the code, and have not had their macro logic cleaned up to allow appropriate compilation without chimes flags enabled
ifeq (CHIMES,$(findstring CHIMES,$(CONFIGVARS)))
OBJS    += cooling/chimes/chimes.o cooling/chimes/chimes_cooling.o cooling/chimes/init_chimes.o cooling/chimes/rate_equations.o cooling/chimes/update_rates.o 
INCL    += cooling/chimes/chimes_interpol.h cooling/chimes/chimes_proto.h cooling/chimes/chimes_vars.h 
endif

# SGChem chemistry: no external library
ifneq (,$(filter SGCHEM,$(CONFIGVARS)))
OBJS    += cooling/sgchem/sgchem.o cooling/sgchem/rates_gen.o cooling/sgchem/chem_tables_build.o
INCL    += cooling/sgchem/sgchem_consts.h cooling/sgchem/chem_types.h cooling/sgchem/sgchem_network.h cooling/sgchem/rates_gen.h cooling/sgchem/rates_registry.inc cooling/sgchem/chem_tables.h cooling/sgchem/chem_tables_data.h cooling/sgchem/chem_spline.h cooling/sgchem/chem_thermal.h cooling/sgchem/chem_photo.h cooling/sgchem/chem_cooling.h
endif

comma := ,
# Grackle (>= 3), built with Grackle's CMake build, which installs a grackle.pc file: pkg-config then gives the compile and link
#   flags, including the Fortran/HDF5 dependencies of a static libgrackle.a. grackle.pc is looked up as
#   $(GRACKLE_PATH)/lib{,64}/pkgconfig/grackle.pc, GRACKLE_PATH = Grackle's CMAKE_INSTALL_PREFIX set in your SYSTYPE block, the
#   environment or on the make line; otherwise on PKG_CONFIG_PATH. Without a grackle.pc it falls back to -lgrackle from GRACKLE_PATH.
#   The include and library directories under GRACKLE_PATH (lib or lib64) are added either way, the library with an rpath: Grackle
#   3.4's grackle.pc names ${prefix}/lib even where its build installed into lib64 and gives no rpath, and pkg-config gives nothing
#   at all when it cannot resolve the hdf5 package grackle.pc requires (e.g. Cray's HDF5 module ships no matching hdf5.pc).
ifeq (COOL_GRACKLE,$(findstring COOL_GRACKLE,$(CONFIGVARS)))
GRACKLE_PC := $(if $(GRACKLE_PATH),$(firstword $(wildcard $(GRACKLE_PATH)/lib/pkgconfig/grackle.pc $(GRACKLE_PATH)/lib64/pkgconfig/grackle.pc)))
GRACKLE_LIBDIR := $(if $(GRACKLE_PATH),$(patsubst %/,%,$(dir $(firstword $(wildcard $(GRACKLE_PATH)/lib/libgrackle.* $(GRACKLE_PATH)/lib64/libgrackle.*)))))
ifeq ($(GRACKLE_PC),)
GRACKLE_PC := $(shell pkg-config --exists grackle 2>/dev/null && echo grackle)
endif
GRACKLE_PC_CFLAGS := $(if $(GRACKLE_PC),$(shell pkg-config --cflags $(GRACKLE_PC) 2>/dev/null))
GRACKLE_PC_LIBS := $(if $(GRACKLE_PC),$(shell pkg-config --libs $(GRACKLE_PC) 2>/dev/null))
GRACKLEINCL = $(if $(GRACKLE_PATH),-I$(GRACKLE_PATH)/include) $(GRACKLE_PC_CFLAGS)
GRACKLELIBS = $(if $(GRACKLE_LIBDIR),-L$(GRACKLE_LIBDIR) -Wl$(comma)-rpath$(comma)$(GRACKLE_LIBDIR)) $(if $(GRACKLE_PC_LIBS),$(GRACKLE_PC_LIBS),-lgrackle)
else
GRACKLEINCL =
GRACKLELIBS =
endif


# linking libraries (includes machine-dependent options above)
CFLAGS = $(OPTIONS) $(FFTW_INCL) $(HDF5INCL) \
         $(GRACKLEINCL) $(CHIMESINCL) $(SKYNETINCL) $(HYPRE_INCL) $(MKL_INCL) $(KOKKOS_CPPFLAGS)



# one annoying thing here is the FFTW libraries, since they are named differently depending on
#  whether they are compiled in different precision levels, or with different parallelization options, so we
#  have to have a big block here 'sorting them out'.
#
fftw_on_key = # default to 'off'
ifeq (PMGRID,$(findstring PMGRID, $(CONFIGVARS)))
  fftw_on_key = yes # needed for this module
endif
ifeq (TURB_DRIVING_SPECTRUMGRID,$(findstring TURB_DRIVING_SPECTRUMGRID, $(CONFIGVARS)))
  fftw_on_key = yes  # needed for this module
endif
FFTW_LIBNAMES = # default to 'off'
ifdef fftw_on_key
ifeq (DOUBLEPRECISION_FFTW,$(findstring DOUBLEPRECISION_FFTW,$(CONFIGVARS)))  # test for double precision libraries
ifdef FFTW_THREADS_LIB
  FFTW_LIBNAMES = -lfftw3_mpi -lfftw3_threads -lfftw3 # double-precision threaded MPI libraries
else
  FFTW_LIBNAMES = -lfftw3_mpi -lfftw3 # double-precision libraries
endif
else
ifdef FFTW_THREADS_LIB
  FFTW_LIBNAMES = -lfftw3f_mpi -lfftw3f_threads -lfftw3f # single-precision threaded MPI libraries
else
  FFTW_LIBNAMES = -lfftw3f_mpi -lfftw3f # single-precision libraries
endif
endif
endif


LIBS = $(HDF5LIB) -g $(MPICHLIB) \
	   $(FFTW_LIBS) $(FFTW_LIBNAMES) -lm $(GRACKLELIBS) $(CHIMESLIBS) $(SKYNETLIBS) $(TORCHLIBS) $(HYPRE_LIBS) $(MKL_LIBS)


# `make` first checks that every active Config.sh option is read by some source file, then builds;
# `make build` builds without the check. check and build run one after the other, also under -j.
PYTHON = python3
all:
	@$(MAKE) --no-print-directory check
	@$(MAKE) --no-print-directory build

check:
	@if command -v $(PYTHON) >/dev/null 2>&1; then $(PYTHON) buildsystem/check_config_flags.py . $(CONFIG); \
	else echo "warning: $(PYTHON) not found, skipping the Config.sh option check"; fi

build: $(EXEC)

.PHONY: all check build clean

# KETJU: the MSTAR library (installed with scripts/get_ketju.sh) and its interface
ifneq ($(filter KETJU_REGULARIZATION,$(CONFIGVARS)),)
include gravity/ketju/Makefile.ketju
endif

$(EXEC): $(OBJS) $(GPU_OBJS)
	$(CXX) $(OPTIMIZE) $(GPU_LDFLAGS) $(OBJS) $(GPU_OBJS) $(KOKKOS_LIBS) $(LIBS) -o $(EXEC)

## GPU-offloaded files: compiled via nvcc_wrapper so nvcc handles device code.
## GPU_CXX = $(KOKKOS_PATH)/bin/nvcc_wrapper on GPU systypes; falls back to $(CXX) otherwise.
## GPU_CFLAGS carries the Kokkos include/feature flags populated by Makefile.kokkos.
GPU_CC = $(if $(GPU_CXX),$(GPU_CXX),$(CXX))
cooling/cooling.o: cooling/cooling.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) $(COOLING_GPU_CFLAGS) -c $< -o $@
eos/eos.o: eos/eos.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
nuclear/nuclear.o: nuclear/nuclear.cc nuclear/nuclear_physics_functions.h $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
galaxy_sf/stellar_evolution_tables.o: galaxy_sf/stellar_evolution_tables.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
galaxy_sf/photoion_per_direction.o: galaxy_sf/photoion_per_direction.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
galaxy_sf/stella_radpressure.o: galaxy_sf/stella_radpressure.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
galaxy_sf/sfr_collect_gas.o: galaxy_sf/sfr_collect_gas.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
hydro/density_gpu.o: hydro/density_gpu.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
hydro/mg_gradient_correction.o: hydro/mg_gradient_correction.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
mesh/gpu_neighbor_list.o: mesh/gpu_neighbor_list.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
mesh/neighbor_loop_runner.o: mesh/neighbor_loop_runner.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
radiation/rt_chem.o: radiation/rt_chem.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
turb/turb_driving.o: turb/turb_driving.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
turb/difffilter_loop.o: turb/difffilter_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
solids/grain_drag.o: solids/grain_drag.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
## galaxy_sf/dm_dispersion_gpu.o retired by DMDispersionSpec.
galaxy_sf/dm_dispersion.o: galaxy_sf/dm_dispersion.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
galaxy_sf/dm_dispersion_loop.o: galaxy_sf/dm_dispersion_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/ags_density_loop.o: gravity/ags_density_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
hydro/density_loop.o: hydro/density_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
hydro/cellcorrections_loop.o: hydro/cellcorrections_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
hydro/gradients_loop.o: hydro/gradients_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
hydro/hydro_force_loop.o: hydro/hydro_force_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/ags_force_loop.o: gravity/ags_force_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/star_direct_gravity.o: gravity/star_direct_gravity.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
## sidm/dm_fuzzy_gpu.o retired by DMGradSpec (dm_fuzzy port). dm_fuzzy.o stays
## host-only (do_dm_fuzzy_drift_kick / _initialization); DMGrad loop lives in
## dm_fuzzy_loop.o.
sidm/dm_fuzzy_loop.o: sidm/dm_fuzzy_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
## sinks/sink_environment_gpu.o retired; legacy
## sink_environment_second_evaluate_gpu absorbed by SinkEnv2Spec runner port.
sidm/cbe_integrator_gpu.o: sidm/cbe_integrator_gpu.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
sidm/cbe_integrator_gradients.o: sidm/cbe_integrator_gradients.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
sidm/cbe_collisions.o: sidm/cbe_collisions.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
radiation/rt_source_injection_loop.o: radiation/rt_source_injection_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
radiation/cbe_rad_packet_loop.o: radiation/cbe_rad_packet_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
galaxy_sf/thermal_fb.o: galaxy_sf/thermal_fb.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
galaxy_sf/thermal_fb_loop.o: galaxy_sf/thermal_fb_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
## sinks/sink_feed_gpu.o retired; legacy `sink_feed_gpu.cc` out of build,
## file deletion deferred to cleanup commit.
sinks/sink_feed.o: sinks/sink_feed.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
sinks/sink_feed_loop.o: sinks/sink_feed_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
sinks/sink_env2_loop.o: sinks/sink_env2_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
## sinks/sink_environment.o + sink_env1_loop.o promoted to nvcc_wrapper after
## the descope-fix audit: sink_env1_loop.h now includes
## Kokkos_Core.hpp unconditionally for Kokkos::atomic_min on P[j].SwallowTime
## under SINGLE_STAR_SINK_DYNAMICS + SINK_GRAVCAPTURE_GAS. mpicxx compilation
## would trip the catastrophic KOKKOS_ENABLE_CUDA / __CUDACC__ diagnostic.
sinks/sink_environment.o: sinks/sink_environment.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
sinks/sink_env1_loop.o: sinks/sink_env1_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
galaxy_sf/mechfb_loop.o: galaxy_sf/mechfb_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
## grain_physics_loop.o: runner-template Spec host hooks + toplevels for
## GrainBackrxSpec + GrainRTGasSpec + GrainRTGrainSpec. Replaced the bespoke
## GPU evaluators formerly in grain_physics_gpu.cc (retired).
solids/grain_physics_loop.o: solids/grain_physics_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
## sinks/sink_swallow_and_kick_gpu.cc + sinks/sink_swallow_and_kick_functions.h
## deleted (port + cleanup folded into one commit per SSOT).
## New build rules for 3d.3:
sinks/sink_swk_loop.o: sinks/sink_swk_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
sinks/sink_swallow_and_kick.o: sinks/sink_swallow_and_kick.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
## radfb_local_gpu.o retired in radfb_local cleanup commit
## (legacy radiation_pressure_winds_gpu replaced by runner-template port).
galaxy_sf/radfb_rp_loop.o: galaxy_sf/radfb_rp_loop.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
system/gpu_particles_arena.o: system/gpu_particles_arena.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
system/kokkos_mem_telemetry.o: system/kokkos_mem_telemetry.cc $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
system/timing_breakdown.o: system/timing_breakdown.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
system/energy_step_trace.o: system/energy_step_trace.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
structure/hbt/hbt_kokkos.o: structure/hbt/hbt_kokkos.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_gravity_tree.o: gravity/gpu_gravity_tree.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_gravtree.o: gravity/gpu_gravtree.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_moment_refresh.o: gravity/gpu_moment_refresh.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_nextnode_thread.o: gravity/gpu_nextnode_thread.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_morton.o: gravity/gpu_morton.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_peano_walk.o: gravity/gpu_peano_walk.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
domain/gpu_domain.o: domain/gpu_domain.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_topology_build.o: gravity/gpu_topology_build.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_topology_finalize.o: gravity/gpu_topology_finalize.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_pseudo_update.o: gravity/gpu_pseudo_update.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_let_pack.o: gravity/gpu_let_pack.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_force_drift.o: gravity/gpu_force_drift.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
mesh/mode_b_local_walker.o: mesh/mode_b_local_walker.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
core/gpu_drift.o: core/gpu_drift.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
gravity/gpu_force_update.o: gravity/gpu_force_update.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@
## gravity/let_pack.o is CPU-only (no Kokkos): the $(OBJS) static-pattern rule
## builds it with $(CXX). It must NOT have its own $(GPU_CC) rule (a duplicate
## explicit recipe make would warn about and override anyway).
declarations/allvars_gpu.o: declarations/allvars_gpu.cu declarations/global_data_all_struct.h $(CONFIG) compile_time_info.cc
	$(GPU_CC) $(CFLAGS) $(GPU_CFLAGS) -c $< -o $@

$(OBJS): %.o: %.cc $(INCL) $(CONFIG) compile_time_info.cc
	$(CXX) $(CFLAGS) -c $< -o $@

# Vista NVC++ 25.5 ICE workaround: gen_llvm_expr() unknown opcode at -O2 inside
# addFB_evaluate in mechanical_fb.cc. Compile this one CPU-only object at -O1 on
# Vista via a target-specific CFLAGS override (NOT a second explicit recipe, which
# collides with the $(OBJS) static-pattern rule and warns). The static-pattern
# recipe then builds it with the -O1 CFLAGS. GPU path lives in mechfb_loop.cc;
# negligible performance impact.
ifeq ($(SYSTYPE),"Vista")
galaxy_sf/mechanical_fb.o: CFLAGS := $(subst -O2,-O1,$(CFLAGS))
endif

compile_time_info.cc: $(CONFIG) declarations/precompiler_logic.h Template_Config.sh file_io/prepare-config.perl
	$(PERL) file_io/prepare-config.perl $(CONFIG)

clean:
	find . -name '*.o' -type f -delete
	rm -f $(EXEC) *.oo *.c~ compile_time_info.cc GIZMO_config.h gravity/ketju/ketju_install_used.txt
## NOTE: nuke ALL object files generically (not just $(OBJS)/$(GPU_OBJS)/$(FOBJS)
## for the active Config). The OBJS lists depend on the current Config.sh, so a
## Config-scoped clean leaves stale .o behind when switching between Configs
## (the Makefile has no header-dependency tracking) -- those then silently link
## into a mixed/broken binary. A full .o sweep is always the intended policy.
