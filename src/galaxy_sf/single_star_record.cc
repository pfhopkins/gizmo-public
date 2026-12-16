/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <new>
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "single_star_record.h"

/* compact per-star record of IMF-sampled single stars; see single_star_record.h */
#ifdef GALSF_RESOLVEDISM_RECORDS

struct single_star_records SingleStars;
static int *single_star_free_slots = NULL, single_star_n_free = 0; /* stack of unused slots */
static unsigned long long single_star_version = 1; /* counts the records of massive stars given out and returned */
unsigned long long single_star_records_version(void) {return single_star_version;}
static int single_star_no_memory = 0; /* an enlargement failed and the stop is pending: not tried again for every further star */

/* bytes per slot: every field, the used flag and the free-list entry */
static size_t ssr_slot_bytes(void)
{
    size_t b = sizeof(uint8_t) + sizeof(int);
#define SSR_SIZE(type, name, comment) b += sizeof(type);
    GALSF_RESOLVEDISM_RECORD_FIELDS(SSR_SIZE)
#undef SSR_SIZE
    return b;
}

/* a larger copy of one array; NULL if there is no memory for it (the old array stays) */
static void *ssr_enlarged(const void *p, size_t elem, int n_old, int n_new)
{
    void *q = gizmo_gpu_alloc_shared((size_t)n_new * elem, "single_star_records"); /* Kokkos shared space: device kernels read it as they read the particles */
    if(!q) {return NULL;}
    if(p && n_old > 0) {memcpy(q, p, (size_t)n_old * elem);}
    memset((char *)q + (size_t)n_old * elem, 0, (size_t)(n_new - n_old) * elem);
    return q;
}

/* the columns kernels read, where they find them (All is mirrored to the device) */
static void ssr_publish(void)
{
#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
    All.SingleStarRecDev.M_drawn = SingleStars.M_drawn; All.SingleStarRecDev.Z_birth = SingleStars.Z_birth;
#endif
}

static void ssr_free_arrays(struct single_star_records *t, int *slots)
{
#define SSR_FREE(type, name, comment) gizmo_gpu_free_shared(t->name);
    GALSF_RESOLVEDISM_RECORD_FIELDS(SSR_FREE)
#undef SSR_FREE
    gizmo_gpu_free_shared(t->used); gizmo_gpu_free_shared(slots);
}

/* all arrays or none: without the memory the old slots stay as they are and a controlled stop is requested (endrun returns on the host;
   the caller goes on through the collectives of its phase, the stop follows at the next poll of all ranks) */
int single_star_record_resize(int capacity)
{
    const int n_old = SingleStars.capacity;
    if(capacity <= n_old) {return 1;}
    if(single_star_no_memory) {return 0;}
    struct single_star_records t = SingleStars; int ok = 1;
#define SSR_GROW(type, name, comment) t.name = (type *) ssr_enlarged(SingleStars.name, sizeof(type), n_old, capacity); if(!t.name) {ok = 0;}
    GALSF_RESOLVEDISM_RECORD_FIELDS(SSR_GROW)
#undef SSR_GROW
    t.used = (uint8_t *) ssr_enlarged(SingleStars.used, sizeof(uint8_t), n_old, capacity);
    int *slots = (int *) ssr_enlarged(single_star_free_slots, sizeof(int), n_old, capacity);
    if(!ok || !t.used || !slots) {
        ssr_free_arrays(&t, slots);
        printf("GALSF_RESOLVEDISM: rank %d has no memory for %d star records\n", ThisTask, capacity); fflush(stdout);
        single_star_no_memory = 1; endrun(7821); return 0;
    }
    ssr_free_arrays(&SingleStars, single_star_free_slots);
    SingleStars = t; SingleStars.capacity = capacity; single_star_free_slots = slots; ssr_publish();
    for(int s = capacity - 1; s >= n_old; s--) {single_star_free_slots[single_star_n_free++] = s;}
    gizmo_mem_account_add(GIZMO_MEM_SINGLE_STARS, (long long)(capacity - n_old) * (long long)ssr_slot_bytes());
    return 1;
}

void single_star_records_free_all(void)
{
    ssr_free_arrays(&SingleStars, single_star_free_slots);
    gizmo_mem_account_add(GIZMO_MEM_SINGLE_STARS, -(long long)SingleStars.capacity * (long long)ssr_slot_bytes());
    single_star_version++; memset(&SingleStars, 0, sizeof(SingleStars)); single_star_free_slots = NULL; single_star_n_free = 0; ssr_publish();
}

int single_star_record_reset(int capacity)
{
    single_star_records_free_all();
    return single_star_record_resize(capacity);
}

void single_star_record_rebuild_free_list(void)
{
    single_star_n_free = 0; SingleStars.n_used = 0; single_star_version++;
    for(int s = SingleStars.capacity - 1; s >= 0; s--) {if(SingleStars.used[s]) {SingleStars.n_used++;} else {single_star_free_slots[single_star_n_free++] = s;}}
}

int single_star_record_new(const struct single_star_record *r)
{
    if(single_star_n_free == 0) {
        const int next_cap = (SingleStars.capacity > 0) ? ((SingleStars.capacity <= INT_MAX / 2) ? 2 * SingleStars.capacity : INT_MAX) : 64;
        if(next_cap <= SingleStars.capacity) {endrun(7821); return 0;}
        if(!single_star_record_resize(next_cap)) {return 0;}
    }
    int s = single_star_free_slots[--single_star_n_free];
    SingleStars.used[s] = 1; SingleStars.n_used++; if(!(r->M_drawn < SINGLE_STAR_MASSIVE)) {single_star_version++;}
#define SSR_SET(type, name, comment) SingleStars.name[s] = r->name;
    GALSF_RESOLVEDISM_RECORD_FIELDS(SSR_SET)
#undef SSR_SET
    return s + 1;
}

void single_star_record_free(int star_idx)
{
    int s = single_star_slot(star_idx);
    if(star_idx <= 0 || s >= SingleStars.capacity || !SingleStars.used[s]) {return;}
    SingleStars.used[s] = 0; SingleStars.n_used--; if(!(SingleStars.M_drawn[s] < SINGLE_STAR_MASSIVE)) {single_star_version++;}
    single_star_free_slots[single_star_n_free++] = s;
}

void single_star_record_get(int star_idx, struct single_star_record *r)
{
    int s = single_star_slot(star_idx);
    memset(r, 0, sizeof(*r));
    if(star_idx <= 0 || s >= SingleStars.capacity || !SingleStars.used[s]) {return;}
#define SSR_GET(type, name, comment) r->name = SingleStars.name[s];
    GALSF_RESOLVEDISM_RECORD_FIELDS(SSR_GET)
#undef SSR_GET
}

void single_star_xfer_init(struct single_star_xfer &x, int ntask)
{
    x.failed = 0;
    try {x.send.assign(ntask, std::vector<struct single_star_record>()); x.recv.assign(ntask, std::vector<struct single_star_record>());} catch(const std::bad_alloc&) {x.failed = 1;}
}

void single_star_xfer_detach(struct single_star_xfer &x, const struct particle_data &p, int target)
{
    if(p.StarIdx <= 0) {return;}
    struct single_star_record r; single_star_record_get(p.StarIdx, &r); single_star_record_free(p.StarIdx);
    if(x.failed) {return;}
    try {x.send[target].push_back(r);} catch(const std::bad_alloc&) {x.failed = 1;}
}

template <typename I>
void single_star_xfer_finish(struct single_star_xfer &x, struct particle_data *base, const I *offset_recv, const I *count_recv)
{
    /* the receiver counts the stars with records it just received; every rank has its buffers before any record moves */
    for(int t = 0; t < NTask && !x.failed; t++) {
        size_t n = 0; for(I q = 0; q < count_recv[t]; q++) {if(base[offset_recv[t] + q].StarIdx > 0) {n++;}}
        try {x.recv[t].resize(n);} catch(const std::bad_alloc&) {x.failed = 1;}
    }
    int any_failed = 0;
    MPI_Allreduce(&x.failed, &any_failed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(any_failed) { /* the stars arrive without records; the controlled stop follows at the next poll */
        if(x.failed) {printf("GALSF_RESOLVEDISM: rank %d has no memory to exchange star records\n", ThisTask); fflush(stdout); endrun(7823);}
        for(int t = 0; t < NTask; t++) {for(I q = 0; q < count_recv[t]; q++) {base[offset_recv[t] + q].StarIdx = 0;}}
        return;
    }
    for(int ngrp = 1; ngrp < (1 << PTask); ngrp++) {
        const int t = ThisTask ^ ngrp;
        if(t >= NTask || (x.send[t].empty() && x.recv[t].empty())) {continue;}
        MPI_Sizelimited_Sendrecv(x.send[t].data(), x.send[t].size() * sizeof(struct single_star_record), MPI_BYTE, t, TAG_SINGLESTAR_DATA,
                                 x.recv[t].data(), x.recv[t].size() * sizeof(struct single_star_record), MPI_BYTE, t, TAG_SINGLESTAR_DATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }
    for(int t = 0; t < NTask; t++) { /* new local slots, in send order */
        size_t k = 0; struct particle_data *p = base + offset_recv[t];
        for(I q = 0; q < count_recv[t]; q++) {if(p[q].StarIdx > 0) {p[q].StarIdx = single_star_record_new(&x.recv[t][k]); k++;}}
    }
}
template void single_star_xfer_finish<int>(struct single_star_xfer &, struct particle_data *, const int *, const int *);    /* SUBFIND */
template void single_star_xfer_finish<long>(struct single_star_xfer &, struct particle_data *, const long *, const long *); /* domain_exchange */

#endif
