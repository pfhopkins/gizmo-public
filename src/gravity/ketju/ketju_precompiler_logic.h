/* KETJU option logic; included at the end of declarations/precompiler_logic.h */
#ifndef KETJU_PRECOMPILER_LOGIC_H
#define KETJU_PRECOMPILER_LOGIC_H
#if defined(FORCE_EQUAL_TIMESTEPS)
#error "KETJU_REGULARIZATION puts the members of a chain on their own timebin: not compatible with FORCE_EQUAL_TIMESTEPS"
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORALL) && ((ADAPTIVE_GRAVSOFT_FORALL) & 16)
#error "KETJU_REGULARIZATION needs a fixed softening of the stars: use ADAPTIVE_GRAVSOFT_FORALL without bit 16 (Type 4)"
#endif
#endif
