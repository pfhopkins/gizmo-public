#ifndef HBT_KEY_H
#define HBT_KEY_H
/* Stable particle key for SUBFIND-HBT: (ID, child number) is constant over a particle's life (the generation is a
   counter and is not part of it). A split or spawn gives the newborn child = c + 2^g, where c < 2^g is the parent's
   child number and g its generation before the increment (mesh/merge_split.cc, galaxy_sf/sfr_eff.cc), so clearing
   the newborn's highest child bit gives the parent's key. Not covered: SINK_WIND_SPAWN cells (sinks/sink_swallow_and_kick.cc
   gives them a shared ID and child = c + generation), generation rollover after 31 splits;
   the check of unique keys at every FOF call (fof.cc) detects the resulting duplicates.
   Device-safe: plain functions over flat arrays, no STL, no recursion, no MPI; loops have independent iterations
   (Kokkos::parallel_for / parallel_reduce). */
#include <stdint.h>
#include "../../declarations/gpu_rng.h" /* gizmo_child_identity_parent */

#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif

typedef struct {uint64_t id; uint64_t child;} hbt_key_t;

KOKKOS_INLINE_FUNCTION hbt_key_t hbt_key_make(uint64_t id, uint64_t child) {hbt_key_t k; k.id = id; k.child = child; return k;}

KOKKOS_INLINE_FUNCTION int hbt_key_cmp(hbt_key_t a, hbt_key_t b)
{
    if(a.id != b.id) {return (a.id < b.id) ? -1 : 1;}
    if(a.child != b.child) {return (a.child < b.child) ? -1 : 1;}
    return 0;
}

KOKKOS_INLINE_FUNCTION int hbt_key_equal(hbt_key_t a, hbt_key_t b) {return (a.id == b.id) && (a.child == b.child);}


/* parent key of a split or spawned particle; returns 0 for an original particle (child 0) and for a top-bit child number */
KOKKOS_INLINE_FUNCTION int hbt_key_parent(hbt_key_t k, hbt_key_t *parent)
{
    uint64_t parent_child = 0, parent_generation = 0;
    if(!gizmo_child_identity_parent(k.child, &parent_child, &parent_generation)) {return 0;}
    *parent = hbt_key_make(k.id, parent_child);
    return 1;
}

/* index of k in a table sorted by hbt_key_cmp, -1 if absent */
KOKKOS_INLINE_FUNCTION long hbt_key_find(const hbt_key_t *table, long n, hbt_key_t k)
{
    long lo = 0, hi = n - 1;
    while(lo <= hi)
    {
        long mid = lo + (hi - lo) / 2; int c = hbt_key_cmp(table[mid], k);
        if(c == 0) {return mid;}
        if(c < 0) {lo = mid + 1;} else {hi = mid - 1;}
    }
    return -1;
}

/* table index of k, else of its parent's key (one step: a particle split off or spawned since the table's catalogue is matched
   through its parent); -1 if neither is in the table. The walk does not go further: an absent parent was outside the table's groups
   or was itself born since, and its own parent's subhalo is not evidence for this particle */
KOKKOS_INLINE_FUNCTION long hbt_key_find_lineage(const hbt_key_t *table, long n, hbt_key_t k)
{
    const long j = hbt_key_find(table, n, k);
    if(j >= 0) {return j;}
    hbt_key_t p;
    if(!hbt_key_parent(k, &p)) {return -1;}
    return hbt_key_find(table, n, p);
}

/* number of keys equal to their predecessor in a sorted array (parallel_reduce over i) */
static inline long hbt_count_adjacent_duplicates(const hbt_key_t *sorted, long n)
{
    long ndup = 0;
    for(long i = 1; i < n; i++) {ndup += hbt_key_equal(sorted[i - 1], sorted[i]);}
    return ndup;
}

#endif
