/* Mass/metal/energy ledger (OUTPUT_MASS_METAL_ENERGY_LEDGER): rows are exact sums (integer limbs, per thread), so a row does
   not depend on the order of its additions, i.e. not on threads or rank count. Folded and reduced only when a snapshot is
   written (one MPI_Reduce), written to ledger.txt, carried in the restart files; with OUTPUT_ENERGY_STEP_TRACE also at full syncs. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <mpi.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../mesh/ghost_writeback.h"

#ifdef OUTPUT_MASS_METAL_ENERGY_LEDGER

#define LEDGER_NLIMB 72          /* 32-bit limbs from 2^LEDGER_EXP0 up: every finite double fits */
#define LEDGER_EXP0  (-1152)
#define LEDGER_ROW_NAME(id, name, unit, state) name,
#define LEDGER_ROW_STATE(id, name, unit, state) state,
#define LEDGER_ROW_UNIT(id, name, unit, state) (double) (unit),
static const char *ledger_row_names[LEDGER_NROWS] = {LEDGER_ROWS(LEDGER_ROW_NAME)};
static const int ledger_row_is_state[LEDGER_NROWS] = {LEDGER_ROWS(LEDGER_ROW_STATE)};

struct ledger_sum {int64_t limb[LEDGER_NLIMB]; int64_t n_add;};
static struct ledger_sum *ledger_thread = NULL;      /* [thread][row]: since the last fold */
static struct ledger_sum ledger_total[LEDGER_NROWS]; /* this rank, cumulative: carried in the restart files */
static int ledger_nthreads = 0;

static void ledger_normalize(struct ledger_sum *s)  /* carries: limbs 0..N-2 in [0, 2^32), the sign in the top limb */
{
    for(int i = 0; i < LEDGER_NLIMB - 1; i++) {int64_t c = s->limb[i] >> 32; s->limb[i] -= c * ((int64_t) 1 << 32); s->limb[i+1] += c;}
    s->n_add = 0;
}

static void ledger_add_exact(struct ledger_sum *s, double x) /* |x| = M 2^(e-53) exactly, as three signed 32-bit pieces */
{
    if(x == 0) {return;} /* non-finite x is stopped in ledger_add */
    int e; double m = frexp(fabs(x), &e);
    uint64_t M = (uint64_t) ldexp(m, 53);
    int pos = e - 53 - LEDGER_EXP0, sh = pos % 32, k = pos / 32; int64_t sg = (x < 0) ? -1 : 1;
    uint64_t lo = M << sh, hi = sh ? (M >> (64 - sh)) : 0;
    s->limb[k] += sg * (int64_t) (lo & 0xffffffffu); s->limb[k+1] += sg * (int64_t) (lo >> 32); s->limb[k+2] += sg * (int64_t) hi;
    if(++s->n_add >= ((int64_t) 1 << 30)) {ledger_normalize(s);} /* each limb gains < 2^32 per addition */
}

static void ledger_merge(struct ledger_sum *into, struct ledger_sum *from)
{
    ledger_normalize(into); ledger_normalize(from);
    for(int i = 0; i < LEDGER_NLIMB; i++) {into->limb[i] += from->limb[i]; from->limb[i] = 0;}
    ledger_normalize(into);
}

static double ledger_value(const struct ledger_sum *s) /* a function of the (normalized) limbs only */
{
    struct ledger_sum c = *s; int neg = (c.limb[LEDGER_NLIMB-1] < 0); /* the top limb holds the sign: sum the magnitude */
    if(neg) {for(int i = 0; i < LEDGER_NLIMB; i++) {c.limb[i] = -c.limb[i];} ledger_normalize(&c);}
    double v = 0;
    for(int i = LEDGER_NLIMB - 1; i >= 0; i--) {v += ldexp((double) c.limb[i], 32*i + LEDGER_EXP0);}
    return neg ? -v : v;
}

void ledger_init(void)
{
    if(ledger_thread) {return;}
#ifdef _OPENMP
    ledger_nthreads = omp_get_max_threads();
#else
    ledger_nthreads = 1;
#endif
    ledger_thread = (struct ledger_sum *) calloc((size_t) ledger_nthreads * LEDGER_NROWS, sizeof(struct ledger_sum));
    if(!ledger_thread) {printf("ledger: no memory for the rows on task %d\n", ThisTask); endrun(78201);} /* begrun polls for the stop: no task goes on without its rows */
}

void ledger_add(int row, double x, MyIDType id) /* from inside a module's (threaded) loop; no communication. id: the particle the term comes from */
{
    if(!isfinite(x)) /* a non-finite term stops the run: the row would hide it */
    {
        printf("ledger: non-finite term %g in row '%s' from particle ID %llu on task %d\n", x, ledger_row_names[row], (unsigned long long) id, ThisTask);
        endrun(78203); return;
    }
    int t = 0;
#ifdef _OPENMP
    t = omp_get_thread_num();
#endif
    if(!ledger_thread || t >= ledger_nthreads) {endrun(78201);}
    ledger_add_exact(&ledger_thread[(size_t) t * LEDGER_NROWS + row], x);
}

static void ledger_fold(void) /* the threads' sums into this rank's rows */
{
    for(int t = 0; t < ledger_nthreads; t++) {for(int r = 0; r < LEDGER_NROWS; r++) {ledger_merge(&ledger_total[r], &ledger_thread[(size_t) t * LEDGER_NROWS + r]);}}
}

static void ledger_state_rows(void) /* the state rows: this rank's particles now, the kicked (conserved) variables */
{
    for(int r = 0; r < LEDGER_NROWS; r++) {if(ledger_row_is_state[r]) {memset(&ledger_total[r], 0, sizeof(ledger_total[r]));}}
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, ghost_get_num_local()))
#endif
    for(int i = 0; i < ghost_get_num_local(); i++) /* a live ghost pool sits above the local particles */
    {
        const double m = P[i].Mass, ekin = 0.5 * m * P[i].Vel.norm_sq() * All.cf_a2inv;
        ledger_add((P[i].Type == 0) ? LEDGER_M_GAS : ((P[i].Type == 4) ? LEDGER_M_STARS : LEDGER_M_OTHER), m, P[i].ID);
        ledger_add((P[i].Type == 0) ? LEDGER_E_KIN : LEDGER_E_KIN_NONGAS, ekin, P[i].ID);
        if(P[i].Type == 0) {ledger_add(LEDGER_E_TH, m * CellP[i].InternalEnergy, P[i].ID);}
#ifdef METALS
        if(P[i].Type == 0) {ledger_add(LEDGER_MZ_GAS, m * P[i].Metallicity[0], P[i].ID);}
        if(P[i].Type == 4) {ledger_add(LEDGER_MZ_STARS, m * P[i].Metallicity[0], P[i].ID);}
#endif
#ifdef EVALPOTENTIAL
        ledger_add(LEDGER_E_POT, 0.5 * m * P[i].Potential / All.cf_atime, P[i].ID);
#endif
    }
}

static int ledger_collect_rows(double *val) /* state rows, fold the threads, one MPI_Reduce; rank 0 gets the rows in output units */
{
    if(!ledger_thread) {return 0;}
    ledger_state_rows(); ledger_fold();
    static int64_t glob[LEDGER_NROWS][LEDGER_NLIMB];
    int64_t loc[LEDGER_NROWS][LEDGER_NLIMB];
    for(int r = 0; r < LEDGER_NROWS; r++) {memcpy(loc[r], ledger_total[r].limb, sizeof(loc[r]));}
    MPI_Reduce(loc, glob, LEDGER_NROWS * LEDGER_NLIMB, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
    gizmo_exit_bad_stop_if_requested("ledger: non-finite term"); /* collective: no row with a term left out */
    if(ThisTask != 0) {return 0;}
    const double ledger_row_unit[LEDGER_NROWS] = {LEDGER_ROWS(LEDGER_ROW_UNIT)}; /* booked in code units */
    for(int r = 0; r < LEDGER_NROWS; r++)
    {
        struct ledger_sum s; memcpy(s.limb, glob[r], sizeof(s.limb)); ledger_normalize(&s);
        val[r] = ledger_value(&s) * ledger_row_unit[r];
    }
    return 1;
}

#ifdef OUTPUT_ENERGY_STEP_TRACE
int ledger_collect(double *val) {return ledger_collect_rows(val);} /* the energy step trace, at full syncs */
#endif

void ledger_output(void) /* at every snapshot: rank 0 writes a line */
{
    double val[LEDGER_NROWS];
    if(!ledger_collect_rows(val)) {return;}
    static FILE *fd = NULL;
    if(!fd)
    {
        char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
        snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%sledger.txt", All.OutputDir);
        if(!(fd = fopen(buf, (RestartFlag == 0) ? "w" : "a"))) {printf("ledger: cannot open '%s'\n", buf); endrun(78202); return;}
        fseek(fd, 0, SEEK_END);
        if(ftell(fd) == 0) {fprintf(fd, "# time"); for(int r = 0; r < LEDGER_NROWS; r++) {fprintf(fd, " %s", ledger_row_names[r]);} fprintf(fd, "\n");}
    }
    fprintf(fd, "%.17g", All.Time);
    for(int r = 0; r < LEDGER_NROWS; r++) {fprintf(fd, " %.17g", val[r]);}
    fprintf(fd, "\n"); fflush(fd);
}

/* modus 0 write, 1 read. Without io: a hash of the row names and the limb count, for the layout header of the restart files */
unsigned long long ledger_restart_io(void (*io)(void *, size_t, int), int modus)
{
    unsigned long long h = 1469598103934665603ULL + LEDGER_NLIMB;
    for(int r = 0; r < LEDGER_NROWS; r++) {for(const char *c = ledger_row_names[r]; ; c++) {h = (h ^ (unsigned char) *c) * 1099511628211ULL; if(!*c) {break;}}}
    if(!io) {return h;}
    if(modus == 0) {ledger_fold();}
    io(ledger_total, sizeof(ledger_total), modus);
    return h;
}

#endif /* OUTPUT_MASS_METAL_ENERGY_LEDGER */
