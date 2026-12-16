/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* Compact record of an IMF-sampled single star (GALSF_RESOLVEDISM): the few quantities only such stars carry,
   in rank-local struct-of-arrays slots, reached through P[i].StarIdx (slot + 1; 0 = no record). It follows its particle
   through domain exchange and restart files and is written to snapshots. */
#ifndef GALSF_RESOLVEDISM_RECORD_H
#define GALSF_RESOLVEDISM_RECORD_H
#include <stdint.h>
#include <vector>
#ifdef GALSF_RESOLVEDISM_RECORDS

/* the fields: X(type, name, comment); a field is added together with its first user */
#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
#define GALSF_RESOLVEDISM_RECORD_TABLE_FIELDS(X) \
    X(float, rho_birth, "physical gas density of the parent cell at birth [code]; 0 = unknown")
#else
#define GALSF_RESOLVEDISM_RECORD_TABLE_FIELDS(X)
#endif
#if defined(GALSF_RESOLVEDISM_STELLAR_TABLES) && defined(GALSF_FB_MECHANICAL)
#define GALSF_RESOLVEDISM_RECORD_FEEDBACK_FIELDS(X) \
    X(uint8_t, event_bits, "single_star_event_state; 0 = alive") \
    X(double, M_at_SN_trigger, "particle mass before the loop of a death whose ejecta have not left yet [code]; 0 = none") \
    X(uint16_t, no_deposit_count, "steps on which that death deposited nothing")
enum single_star_event_state {SINGLE_STAR_EVENT_SN_DONE = 1, SINGLE_STAR_EVENT_AGB_DONE = 2, SINGLE_STAR_EVENT_PAST_DEATH_AT_START = 3}; /* also the kind of the row in single_star_events.txt (4 = death pending, 5 = Type Ia, state 1 afterwards) */
#else
#define GALSF_RESOLVEDISM_RECORD_FEEDBACK_FIELDS(X)
#endif
#ifdef GALSF_RESOLVEDISM_WINDS
#define GALSF_RESOLVEDISM_RECORD_WIND_FIELDS(X) \
    X(double, last_wind_log_age, "table age (log10 yr) up to which the winds have left; 0 = none yet") \
    X(double, M_birth, "mass the star was born with, after its gas collection [Msun]: the winds returned so far are M_birth less its mass")
#else
#define GALSF_RESOLVEDISM_RECORD_WIND_FIELDS(X)
#endif
#define GALSF_RESOLVEDISM_RECORD_FIELDS(X) \
    X(double, M_drawn, "drawn IMF mass [Msun]: the evolution mass for the tables") \
    X(double, Z_birth, "total metallicity at birth (mass fraction)") \
    GALSF_RESOLVEDISM_RECORD_TABLE_FIELDS(X) \
    GALSF_RESOLVEDISM_RECORD_FEEDBACK_FIELDS(X) \
    GALSF_RESOLVEDISM_RECORD_WIND_FIELDS(X)

/* one record, as it travels between ranks */
struct single_star_record {
#define SSR_MEMBER(type, name, comment) type name;
    GALSF_RESOLVEDISM_RECORD_FIELDS(SSR_MEMBER)
#undef SSR_MEMBER
};

/* the slots: one array per field, plus the used flag */
struct single_star_records {
#define SSR_ARRAY(type, name, comment) type *name;
    GALSF_RESOLVEDISM_RECORD_FIELDS(SSR_ARRAY)
#undef SSR_ARRAY
    uint8_t *used;
    int capacity, n_used;
};
extern struct single_star_records SingleStars;

#define SINGLE_STAR_MASSIVE 8.0 /* drawn mass [Msun] from which a star ionises */
unsigned long long single_star_records_version(void); /* changes whenever the record of a massive star is given out or returned */
int  single_star_record_new(const struct single_star_record *r); /* returns slot + 1; 0 without memory for it (a controlled stop is requested) */
void single_star_record_free(int star_idx);
void single_star_record_get(int star_idx, struct single_star_record *r);
int  single_star_record_resize(int capacity);  /* 1, or 0 without the memory: the old slots stay and a controlled stop is requested */
int  single_star_record_reset(int capacity);   /* restart read: empty arrays of this capacity, then read them; returns as resize */
void single_star_records_free_all(void);       /* before Kokkos is finalised */
void single_star_record_rebuild_free_list(void); /* restart read: after the arrays are read */
static inline int single_star_slot(int star_idx) {return star_idx - 1;}

/* records travelling with their stars through a raw particle exchange (domain_exchange, SUBFIND redistribution): detach each outgoing
   star's record in send order; once the particles have arrived, finish swaps the records and gives the received stars their new slots */
struct single_star_xfer {std::vector<std::vector<struct single_star_record> > send, recv; int failed;};
void single_star_xfer_init(struct single_star_xfer &x, int ntask);
void single_star_xfer_detach(struct single_star_xfer &x, const struct particle_data &p, int target); /* frees the local slot; p keeps StarIdx > 0 as the marker */
template <typename I> /* int or long */
void single_star_xfer_finish(struct single_star_xfer &x, struct particle_data *base, const I *offset_recv, const I *count_recv); /* collective; the particles from rank t start at base + offset_recv[t] */

#endif
#endif
