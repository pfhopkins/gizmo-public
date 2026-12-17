/* Energy step trace (OUTPUT_ENERGY_STEP_TRACE): at every full sync (every particle kicked to the same time) the ledger's rows
   are collected (state rows summed over the particles, the ledger's one MPI_Reduce) and rank 0 writes a line of
   energy_step_trace.txt: the change of the total energy since the previous line, the energy the flux rows booked in the same
   interval, and residual = dE_tot - booked, the part no row accounts for (time integration and every source or sink not
   booked yet). E_tot = the state rows named *_erg; booked = the flux rows named *_erg (energy added). Other steps: one comparison. */
#include <mpi.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <Kokkos_Core.hpp>
#include "../declarations/gpu_all_mirror.h"  /* before allvars.h */
#include "../declarations/allvars.h"
#include "../core/proto.h"

#ifdef OUTPUT_ENERGY_STEP_TRACE
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP) || defined(KOKKOS_ENABLE_SYCL)
#error "OUTPUT_ENERGY_STEP_TRACE: the cooling row is booked on the host only; device builds are not supported yet"
#endif

#define ESTEP_ROW_NAME(id, name, unit, state) name,
#define ESTEP_ROW_STATE(id, name, unit, state) state,

static int estep_is_energy(const char *s) {size_t n = strlen(s); return n > 4 && strcmp(s + n - 4, "_erg") == 0;}

void energy_step_trace(void) /* from compute_statistics, at the top of every loop pass, i.e. after the step's last change */
{
    static int first = 1;
    const int sync = (first && RestartFlag != 1) || (All.HighestActiveTimeBin == All.HighestOccupiedTimeBin); /* global: same on every rank */
    first = 0;
    if(!sync) {return;}
    double val[LEDGER_NROWS];
    if(!ledger_collect(val)) {return;} /* collective; rank 0 continues */
    static const char *name[LEDGER_NROWS] = {LEDGER_ROWS(ESTEP_ROW_NAME)};
    static const int state[LEDGER_NROWS] = {LEDGER_ROWS(ESTEP_ROW_STATE)};
    static FILE *fd = NULL;
    static int segment = 0;
    static double E0, B0, E_prev, B_prev, E_scale;
    if(!fd)
    {
        char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
        snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%senergy_step_trace.txt", All.OutputDir);
        if(!(fd = fopen(buf, (RestartFlag == 0) ? "w" : "a"))) {printf("energy step trace: cannot open '%s'\n", buf); endrun(78210); return;}
        fseek(fd, 0, SEEK_END);
        if(ftell(fd) == 0)
        {
            fprintf(fd, "# one line per full sync [erg]; residual = dE_tot - booked since the previous line; residual_cum since the segment start\n# step time E_tot_erg dE_tot_erg booked_erg residual_erg residual_cum_erg E_scale_erg");
            for(int r = 0; r < LEDGER_NROWS; r++) {if(estep_is_energy(name[r])) {fprintf(fd, " %s", name[r]);}}
            fprintf(fd, "\n");
        }
        else {fprintf(fd, "# restart at t=%.17g: a new segment starts with the next line\n", All.Time);}
    }
    double E = 0, B = 0, E_abs = 0;
    for(int r = 0; r < LEDGER_NROWS; r++)
    {
        if(!estep_is_energy(name[r])) {continue;}
        if(state[r]) {E += val[r]; E_abs += fabs(val[r]);} else {B += val[r];}
    }
    if(!segment) {segment = 1; E0 = E_prev = E; B0 = B_prev = B; E_scale = E_abs;}
    fprintf(fd, "%lld %.17g %.17g %.17g %.17g %.17g %.17g %.17g", (long long) All.NumCurrentTiStep, All.Time, E, E - E_prev, B - B_prev,
            (E - E_prev) - (B - B_prev), (E - E0) - (B - B0), E_scale);
    for(int r = 0; r < LEDGER_NROWS; r++) {if(estep_is_energy(name[r])) {fprintf(fd, " %.17g", val[r]);}}
    fprintf(fd, "\n"); fflush(fd);
    E_prev = E; B_prev = B;
}

#endif /* OUTPUT_ENERGY_STEP_TRACE */
