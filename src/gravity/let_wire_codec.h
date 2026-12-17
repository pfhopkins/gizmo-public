/* let_wire_codec.h -- the encoding of one shipped LET node record (struct LETNodeWire), shared by the pack (let_pack.cc), the
 * host install (let_pack.cc) and the device install (gpu_pseudo_update.cc): one field list, one decoder, one link rule.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */
#ifndef LET_WIRE_CODEC_H
#define LET_WIRE_CODEC_H

#include <string.h>
#include "../declarations/allvars.h"
#include "let_data.h"
#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif

#define LET_WIRE_EXIT  (-2)
#ifndef LET_WIRE_UNIT_BYTES
#define LET_WIRE_UNIT_BYTES 64
#endif

/* What a single-particle leaf's own values determine.  The constants are written here by the pack for
 * every synthesized leaf; the full list is what a compact LEAF record leaves out and its receiver restores,
 * and what the sender checks before sending a leaf compact.  apply(field, value) assigns (the pack, the
 * decoder) or compares (the sender's check); the one list serves all three, so they cannot drift apart. */
template <class V, class R>
KOKKOS_INLINE_FUNCTION void let_leaf_constant_fields(V &v, R &w, integertime ti_build)
{
    v.apply(w.leaf_tag, (int) LET_LEAF_TAG_REAL_LEAF);
    v.apply(w.node.len, (MyFloat) 0);   /* zero size -- never opens, always treated as multipole */
    v.apply(w.node.u.d.bitflags, (unsigned int)(1u << BITFLAG_MULTIPLEPARTICLES));
    v.apply(w.node.N_part, (long) 1);
    v.apply(w.node.Ti_current, ti_build);
}
template <class V, class R>
KOKKOS_INLINE_FUNCTION void let_leaf_derived_fields(V &v, R &w, integertime ti_build)
{
    let_leaf_constant_fields(v, w, ti_build);
    /* the centre of mass, as the moment computes it for one particle at the leaf's position */
    const MyFloat m = w.node.u.d.mass;
    const Vec3<MyFloat> c = w.node.center;
    v.apply(w.node.u.d.s, (m > 0) ? (Vec3<MyFloat>)((m * c) / m) : c);
    /* the sink fields of a particle that carries no sink, as the moment leaves them */
#ifdef SINK_PHOTONMOMENTUM
    v.apply(w.node.sink_lum, (MyFloat) 0);
    v.apply(w.node.sink_lum_grad, Vec3<MyFloat>{0, 0, 1});
#endif
#ifdef SINK_CALC_DISTANCES
    v.apply(w.node.sink_mass, (MyFloat) 0);
    v.apply(w.node.sink_pos, Vec3<MyFloat>{0, 0, 0});
#if defined(SINK_NODE_MOTION_TRACKED)
    v.apply(w.node.sink_vel, Vec3<MyFloat>{0, 0, 0});
#endif
#if defined(SPECIAL_POINT_MOTION)
    v.apply(w.node.sink_acc, Vec3<MyFloat>{0, 0, 0});
#endif
#if defined(SINK_NODE_MOTION_TRACKED)
    v.apply(w.node.N_SINK, (int) 0);
#endif
#endif
}
/* Additional fields derived from a single-particle leaf's already-transmitted fields when it carries
 * no RT/CHIMES/CR/feedback payload and has canonical softening/nextnode/DM/gas defaults.  Applied after
 * let_leaf_derived_fields() so w.node.u.d.s is already populated before DM_SCALARFIELD_SCREENING reads it.
 * Keeping leaf_ags_zeta on the wire when adaptive gas/all softening is compiled lets every gas cell with
 * nonzero AGS_zeta qualify for LET_WIRE_KIND_LEAF_PLAIN instead of falling back to LET_WIRE_KIND_LEAF. */
template <class V, class R>
KOKKOS_INLINE_FUNCTION void let_leaf_plain_extra_fields(V &v, R &w)
{
    v.apply(w.node.u.d.nextnode, (int) LET_WIRE_EXIT);
    v.apply(w.node.maxsoft, w.leaf_force_softening);
#if !defined(ADAPTIVE_GRAVSOFT_FORGAS) && !defined(ADAPTIVE_GRAVSOFT_FORALL)
    v.apply(w.leaf_ags_zeta, (MyFloat) 0);
#endif
#if defined(GRAVTREE_CALCULATE_GAS_MASS_IN_NODE)
    v.apply(w.node.gasmass, (w.leaf_type == 0) ? w.node.u.d.mass : (MyFloat) 0);
#endif
#ifdef RT_USE_GRAVTREE
    for(int b = 0; b < N_RT_FREQ_BINS; b++) {v.apply(w.node.stellar_lum[b], (MyFloat) 0);}
#ifdef CHIMES_STELLAR_FLUXES
    for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++)
    {
        v.apply(w.node.chimes_stellar_lum_G0[b],  (double) 0.0);
        v.apply(w.node.chimes_stellar_lum_ion[b], (double) 0.0);
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    v.apply(w.node.rt_source_lum_s, w.node.center);
    v.apply(w.extnode.rt_source_lum_vs, Vec3<MyFloat>{(MyFloat) 0, (MyFloat) 0, (MyFloat) 0});
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    v.apply(w.node.cr_injection, (MyFloat) 0);
#endif
#if defined(SINK_CALC_DISTANCES) && defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    v.apply(w.node.MaxFeedbackVel, (MyFloat) 0);
#endif
#ifdef DM_SCALARFIELD_SCREENING
    v.apply(w.node.mass_dm, (w.leaf_type != 0) ? w.node.u.d.mass : (MyFloat) 0);
    v.apply(w.node.s_dm,    (w.leaf_type != 0) ? w.node.u.d.s    : w.node.center);
    v.apply(w.extnode.vs_dm, (w.leaf_type != 0) ? w.extnode.vs   : Vec3<MyFloat>{(MyFloat) 0, (MyFloat) 0, (MyFloat) 0});
#endif
}
/* Additional fields derived for an emitting RT single-particle leaf (LET_WIRE_KIND_LEAF_RT): carries
 * stellar_lum (+ CHIMES if enabled) and transmits raw particle velocity `raw_v` in the extnode.vs wire
 * slot so both rt_source_lum_vs = (l_tot * raw_v) / l_tot and extnode.vs = (m * raw_v) / m reconstruct
 * bit-for-bit identically to moment_finalize(). Applied after let_leaf_derived_fields() so w.node.u.d.s
 * is already populated before DM_SCALARFIELD_SCREENING reads it. */
template <class V, class R>
KOKKOS_INLINE_FUNCTION void let_leaf_rt_derived_fields(V &v, R &w, const Vec3<MyFloat> &raw_v)
{
    v.apply(w.node.u.d.nextnode, (int) LET_WIRE_EXIT);
    v.apply(w.node.maxsoft, w.leaf_force_softening);
#if !defined(ADAPTIVE_GRAVSOFT_FORGAS) && !defined(ADAPTIVE_GRAVSOFT_FORALL)
    v.apply(w.leaf_ags_zeta, (MyFloat) 0);
#endif
#if defined(GRAVTREE_CALCULATE_GAS_MASS_IN_NODE)
    v.apply(w.node.gasmass, (w.leaf_type == 0) ? w.node.u.d.mass : (MyFloat) 0);
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    {
        double l_tot = 0.0;
        for(int b = 0; b < N_RT_FREQ_BINS; b++) {l_tot += (double) w.node.stellar_lum[b];}
        Vec3<MyFloat> rt_s_val  = w.node.center;
        Vec3<MyFloat> rt_vs_val = {(MyFloat) 0, (MyFloat) 0, (MyFloat) 0};
        if(l_tot > 0.0)
        {
            const MyFloat l_acc = (MyFloat) l_tot;
            rt_s_val  = Vec3<MyFloat>{(MyFloat)(l_tot * (double) w.node.center[0]),
                                      (MyFloat)(l_tot * (double) w.node.center[1]),
                                      (MyFloat)(l_tot * (double) w.node.center[2])} / l_acc;
            rt_vs_val = Vec3<MyFloat>{(MyFloat)(l_tot * (double) raw_v[0]),
                                      (MyFloat)(l_tot * (double) raw_v[1]),
                                      (MyFloat)(l_tot * (double) raw_v[2])} / l_acc;
        }
        v.apply(w.node.rt_source_lum_s, rt_s_val);
        v.apply(w.extnode.rt_source_lum_vs, rt_vs_val);
    }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    v.apply(w.node.cr_injection, (MyFloat) 0);
#endif
#if defined(SINK_CALC_DISTANCES) && defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    v.apply(w.node.MaxFeedbackVel, (MyFloat) 0);
#endif
    const MyFloat m = w.node.u.d.mass;
    const Vec3<MyFloat> vs_val = (m > 0)
        ? (Vec3<MyFloat>{(MyFloat)((double) m * (double) raw_v[0]),
                         (MyFloat)((double) m * (double) raw_v[1]),
                         (MyFloat)((double) m * (double) raw_v[2])} / m)
        : Vec3<MyFloat>{(MyFloat) 0, (MyFloat) 0, (MyFloat) 0};
    v.apply(w.extnode.vs, vs_val);
#ifdef DM_SCALARFIELD_SCREENING
    v.apply(w.node.mass_dm,  (w.leaf_type != 0) ? m : (MyFloat) 0);
    v.apply(w.node.s_dm,     (w.leaf_type != 0) ? w.node.u.d.s : w.node.center);
    v.apply(w.extnode.vs_dm, (w.leaf_type != 0) ? vs_val : Vec3<MyFloat>{(MyFloat) 0, (MyFloat) 0, (MyFloat) 0});
#endif
}
/* Device-safe byte equality helper (replaces host-only memcmp so let_leaf_matches
 * and let_wire_classify_leaf_ex compile cleanly on HIP and CUDA with zero warnings). */
KOKKOS_INLINE_FUNCTION int let_bytes_equal(const void *a, const void *b, size_t n)
{
    const unsigned char *pa = (const unsigned char *) a;
    const unsigned char *pb = (const unsigned char *) b;
    for(size_t i = 0; i < n; i++) {if(pa[i] != pb[i]) {return 0;}}
    return 1;
}
struct let_leaf_assign {
    template <class T> KOKKOS_INLINE_FUNCTION void apply(T &field, const T &value) {field = value;}
};
struct let_leaf_matches {
    int ok;
    template <class T> KOKKOS_INLINE_FUNCTION void apply(const T &field, const T &value) {if(!let_bytes_equal(&field, &value, sizeof(T))) {ok = 0;}}
};

enum {LET_WIRE_KIND_FULL = 1, LET_WIRE_KIND_LEAF = 2, LET_WIRE_KIND_LEAF_PLAIN = 3, LET_WIRE_KIND_LEAF_RT = 4, LET_WIRE_KIND_COUNT = 5};

struct let_wire_kind_sizes {
    int bytes[LET_WIRE_KIND_COUNT];
};

struct let_wire_writer {
    unsigned char *p;
    template <class T> KOKKOS_INLINE_FUNCTION void field(const T &x) {memcpy(p, &x, sizeof(T)); p += sizeof(T);}
};
struct let_wire_sizer {
    size_t n;
    template <class T> KOKKOS_INLINE_FUNCTION void field(const T &) {n += sizeof(T);}
};
struct let_wire_reader {
    const unsigned char *p, *end;
    int bad;
    template <class T> KOKKOS_INLINE_FUNCTION void field(T &x)
    {
        if(bad || (size_t)(end - p) < sizeof(T)) {bad = 1; return;}
        memcpy(&x, p, sizeof(T)); p += sizeof(T);
    }
};

/* The fields a record of this kind carries, in wire order. */
template <class C, class R>
KOKKOS_INLINE_FUNCTION void let_wire_fields(C &c, R &w, int kind)
{
    const int full    = (kind == LET_WIRE_KIND_FULL);
    const int plain   = (kind == LET_WIRE_KIND_LEAF_PLAIN);
    const int compact = (kind == LET_WIRE_KIND_LEAF_PLAIN || kind == LET_WIRE_KIND_LEAF_RT);
    c.field(w.node.center);
    if(full) {c.field(w.node.len); c.field(w.node.u.d.s);}
    c.field(w.node.u.d.mass);
    if(full) {c.field(w.node.u.d.bitflags);}
    c.field(w.node.u.d.sibling);
    if(!compact) {c.field(w.node.u.d.nextnode);}
    if(full) {c.field(w.node.Ti_current); c.field(w.node.N_part);}
    if(!compact) {c.field(w.node.maxsoft);}
#if defined(GRAVTREE_CALCULATE_GAS_MASS_IN_NODE)
    if(!compact) {c.field(w.node.gasmass);}
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    c.field(w.node.dustmass);
#endif
#ifdef RT_USE_GRAVTREE
    if(!plain) {c.field(w.node.stellar_lum);}
#ifdef CHIMES_STELLAR_FLUXES
    if(!plain)
    {
        c.field(w.node.chimes_stellar_lum_G0);
        c.field(w.node.chimes_stellar_lum_ion);
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    if(!compact)
    {
        c.field(w.node.rt_source_lum_s);
        c.field(w.extnode.rt_source_lum_vs);
    }
#endif
#ifdef SINK_PHOTONMOMENTUM
    if(full) {c.field(w.node.sink_lum); c.field(w.node.sink_lum_grad);}
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    if(!compact) {c.field(w.node.cr_injection);}
#endif
#ifdef SINK_CALC_DISTANCES
    if(full) {c.field(w.node.sink_mass); c.field(w.node.sink_pos);}
#if defined(SINK_NODE_MOTION_TRACKED)
    if(full) {c.field(w.node.sink_vel);}
#endif
#if defined(SPECIAL_POINT_MOTION)
    if(full) {c.field(w.node.sink_acc);}
#endif
#if defined(SINK_NODE_MOTION_TRACKED)
    if(full) {c.field(w.node.N_SINK);}
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    if(!compact) {c.field(w.node.MaxFeedbackVel);}
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    c.field(w.node.tidal_tensorps_prevstep);
#endif
#ifdef DM_SCALARFIELD_SCREENING
    if(!compact)
    {
        c.field(w.node.s_dm);
        c.field(w.node.mass_dm);
        c.field(w.extnode.vs_dm);
    }
#endif
    c.field(w.extnode.vs);
    c.field(w.extnode.vmax);
    if(full) {c.field(w.leaf_tag); c.field(w.remote_id);}
    c.field(w.leaf_type);
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || defined(ADAPTIVE_GRAVSOFT_FORALL)
    c.field(w.leaf_ags_zeta);
#else
    if(!compact) {c.field(w.leaf_ags_zeta);}
#endif
    c.field(w.leaf_force_softening);
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    c.field(w.leaf_id);
#endif
}

struct let_wire_link_offset_finder {
    const void *sib_ptr, *next_ptr;
    size_t n, sib_off, next_off;
    template <class T> KOKKOS_INLINE_FUNCTION void field(const T &x)
    {
        if((const void *) &x == sib_ptr)  {sib_off  = n;}
        if((const void *) &x == next_ptr) {next_off = n;}
        n += sizeof(T);
    }
};

KOKKOS_INLINE_FUNCTION size_t let_wire_record_bytes(int kind)
{
    struct LETNodeWire dummy;
    memset(&dummy, 0, sizeof(dummy));
    let_wire_sizer s = {0};
    let_wire_fields(s, dummy, kind);
    return s.n;
}

/* Exact byte offsets of node.u.d.sibling and node.u.d.nextnode inside any wire record kind,
 * derived from let_wire_fields() so all #ifdef payload layouts stay single-source-of-truth.
 * Kinds that omit nextnode (LEAF_PLAIN, LEAF_RT) return next_off = (size_t)-1. */
KOKKOS_INLINE_FUNCTION void let_wire_kind_link_offsets(int kind, size_t *sib_off, size_t *next_off)
{
    struct LETNodeWire dummy;
    memset(&dummy, 0, sizeof(dummy));
    let_wire_link_offset_finder f = {&dummy.node.u.d.sibling, &dummy.node.u.d.nextnode, 0, (size_t) -1, (size_t) -1};
    let_wire_fields(f, dummy, kind);
    *sib_off  = f.sib_off;
    *next_off = f.next_off;
}

struct let_wire_full_patch_offset_finder {
    const void *sib_ptr, *next_ptr, *tag_ptr;
    size_t n, sib_off, next_off, tag_off;
    template <class T> KOKKOS_INLINE_FUNCTION void field(const T &x)
    {
        if((const void *) &x == sib_ptr)  {sib_off  = n;}
        if((const void *) &x == next_ptr) {next_off = n;}
        if((const void *) &x == tag_ptr)  {tag_off  = n;}
        n += sizeof(T);
    }
};

/* Exact byte offsets of sibling, nextnode, and leaf_tag inside a LET_WIRE_KIND_FULL wire
 * record, derived from let_wire_fields() for closed-form non-recursive pop patching on GPU. */
KOKKOS_INLINE_FUNCTION void let_wire_full_patch_offsets(size_t *sib_off, size_t *next_off, size_t *tag_off)
{
    struct LETNodeWire dummy;
    memset(&dummy, 0, sizeof(dummy));
    let_wire_full_patch_offset_finder f = {&dummy.node.u.d.sibling, &dummy.node.u.d.nextnode, &dummy.leaf_tag,
                                           0, (size_t) -1, (size_t) -1, (size_t) -1};
    let_wire_fields(f, dummy, LET_WIRE_KIND_FULL);
    *sib_off  = f.sib_off;
    *next_off = f.next_off;
    *tag_off  = f.tag_off;
}

/* Classify a leaf record into its most compact exact wire kind (shared SSOT across host
 * let_pack.cc and device gpu_let_pack.cc).  `has_raw_v` is nonzero iff `raw_v` holds the
 * source particle's raw velocity (true for synthesized particle leaves with remote_id < 0,
 * false for single-particle internal tree nodes with remote_id >= 0). */
KOKKOS_INLINE_FUNCTION int let_wire_classify_leaf_ex(const struct LETNodeWire *w, integertime ti_build,
                                                     const Vec3<MyFloat> &raw_v, int has_raw_v)
{
    (void) raw_v; (void) has_raw_v;
    if(w->leaf_tag != LET_LEAF_TAG_REAL_LEAF) {return LET_WIRE_KIND_FULL;}
    {
        let_leaf_matches same = {1};
        let_leaf_derived_fields(same, *w, ti_build);
        if(!same.ok) {return LET_WIRE_KIND_FULL;}
    }
    {
        let_leaf_matches same = {1};
        let_leaf_plain_extra_fields(same, *w);
        if(same.ok) {return LET_WIRE_KIND_LEAF_PLAIN;}
    }
#ifdef RT_USE_GRAVTREE
    if(has_raw_v)
    {
        let_leaf_matches same = {1};
        let_leaf_rt_derived_fields(same, *w, raw_v);
        if(same.ok) {return LET_WIRE_KIND_LEAF_RT;}
    }
#endif
    return LET_WIRE_KIND_LEAF;
}

/* Decode one record into the form it is installed in: the whole record zeroed, padding included,
 * then the sent fields read back, then the values that are not sent (a leaf's build time is ti_build, the
 * receiver's current time).  Returns 0 on an unknown kind or a record that runs past the end of its stream. */
KOKKOS_INLINE_FUNCTION int let_wire_decode(int kind, let_wire_reader &rd, struct LETNodeWire *w, integertime ti_build)
{
    memset(w, 0, sizeof(*w));
    if(kind != LET_WIRE_KIND_FULL && kind != LET_WIRE_KIND_LEAF &&
       kind != LET_WIRE_KIND_LEAF_PLAIN && kind != LET_WIRE_KIND_LEAF_RT) {return 0;}
    let_wire_fields(rd, *w, kind);
    if(rd.bad) {return 0;}
    /* Not sent, because no reader of an imported node uses them: father (an imported node has no
     * father here); the momentum gathered since a kick and the kick time (read only behind the
     * kicked bit, which no shipped record carries); the kernel-length and divergence bounds (drifted,
     * read by nothing); Flag.  FULL records carry the sender's remote_id so targeted shortfall
     * patching can request missing children in place; compact leaf kinds leave remote_id = -1
     * and restore derived leaf fields here. */
    w->node.u.d.father = -1;
    if(kind == LET_WIRE_KIND_LEAF || kind == LET_WIRE_KIND_LEAF_PLAIN || kind == LET_WIRE_KIND_LEAF_RT)
    {
        w->remote_id = -1;
        let_leaf_assign set;
        let_leaf_derived_fields(set, *w, ti_build);
        if(kind == LET_WIRE_KIND_LEAF_PLAIN) {let_leaf_plain_extra_fields(set, *w);}
        else if(kind == LET_WIRE_KIND_LEAF_RT)
        {
            const Vec3<MyFloat> raw_v = w->extnode.vs;
            let_leaf_rt_derived_fields(set, *w, raw_v);
        }
    }
    return 1;
}

/* Turn a decoded record's wire links into node slots: a link inside its subtree's records [lo, hi) becomes slot_base + link, and
 * LET_WIRE_EXIT becomes exit_to (the subtree's local topleaf continuation).  Returns 0, leaving the record as decoded, when a link
 * is neither. */
KOKKOS_INLINE_FUNCTION int let_wire_link_record(struct LETNodeWire &rec, int lo, int hi, int exit_to, int slot_base)
{
    int &sib = rec.node.u.d.sibling, &next = rec.node.u.d.nextnode;
    const int sib_ok  = (sib == LET_WIRE_EXIT)  || (sib >= lo && sib < hi);
    const int next_ok = (next == LET_WIRE_EXIT) || (next >= lo && next < hi);
    if(!sib_ok || !next_ok) {return 0;}
    sib  = (sib == LET_WIRE_EXIT)  ? exit_to : slot_base + sib;
    next = (next == LET_WIRE_EXIT) ? exit_to : slot_base + next;
    return 1;
}

/* One planned block of a received stream, as offsets into the receive buffer (the form the device install takes):
 * kinds_off is the sender's kind-array base (indexed as kinds[j0 + q]), payload_off is this block's first record,
 * and end_off is the exclusive end of this block's payload; records [j0, j1) of the sender's rcount; their slots
 * start at slot_base; their links stay in [lo, hi) and an exit becomes exit_to. */
struct let_install_block {
    long long kinds_off, payload_off, end_off;
    int sender, rcount, j0, j1, slot_base, lo, hi, exit_to;
};

#endif /* LET_WIRE_CODEC_H */
