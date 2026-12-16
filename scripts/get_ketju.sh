#!/bin/bash
# Copyright (c) 2026 Ulrich Steinwandel
# Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de)
# Install MSTAR, the regularised few-body integrator behind KETJU_REGULARIZATION (ketju-integrator, C++/Kokkos, GPLv3), where
# make looks for it. It builds the newest commit of KETJU_BRANCH (default main) of KETJU_REPO with the compiler and against the
# Kokkos of your SYSTYPE, and writes the commit into ketju.stamp, which the run log prints at start-up. Run it where you build,
# with the same modules; needs git and cmake. GIZMO itself never fetches or builds it.
#   get_ketju.sh [--update]
#   (no option)    install if there is nothing yet; an existing install is only reported, with whether the branch, the Kokkos,
#                  the compiler or the MPI have changed since it was built
#   --update       rebuild if any of these changed (the old install is kept as KETJU_PATH.prev)
#   environment    KETJU_PREFIX (directory of the installs, default ~/.ketju), KETJU_REPO (e.g. a local clone for nodes without
#                  network), KETJU_BRANCH, KETJU_PATH; what you set here, set for make too
# Only directories this script made are ever replaced or removed (their ketju.stamp says so).
set -euo pipefail
GIZMO="$(cd "$(dirname "$0")/.." && pwd)"
die() { echo "get_ketju: $*" >&2; exit 1; }
UPDATE=0
case "$*" in "") ;; --update) UPDATE=1;; *) echo "usage: get_ketju.sh [--update]" >&2; exit 2;; esac
ask() {   # sets KETJU_PATH, KETJU_REPO, KETJU_BRANCH, KETJU_KOKKOS, KETJU_CXX, KETJU_OK as make sees them
    local out; out="$(make -s --no-print-directory -C "$GIZMO/src" CONFIGVARS=KETJU_REGULARIZATION ketju-path 2>&1)" || die "make does not report the install path:"$'\n'"$out"
    out="$(grep "^KETJU_[A-Z_]*='" <<< "$out")" || die "make does not report the install path"
    eval "$out"
}
ask
[ -n "$KETJU_KOKKOS" ] && [ -d "$KETJU_KOKKOS/include" ] || die "no Kokkos install at '$KETJU_KOKKOS' (KOKKOS_PATH of your SYSTYPE)"
ours() { grep -qs "^installer: get_ketju.sh$" "$1/ketju.stamp"; }
stamp() { sed -n "s/^$1: //p" "$KETJU_PATH/ketju.stamp" 2> /dev/null | head -1; }
free() { [ ! -e "$1" ] && [ ! -L "$1" ]; }
empty() { [ -d "$1" ] && [ -z "$(ls -A "$1")" ]; }
free "$KETJU_PATH" || empty "$KETJU_PATH" || ours "$KETJU_PATH" || die "$KETJU_PATH exists and was not installed by this script: not touched"
# what the library depends on: the Kokkos library itself (it can be rebuilt in place), the compiler (for nvcc_wrapper both nvcc and the
# host compiler) and the MPI (its path, and the versions in mpi.h); the last number is the checksum of all they say about themselves
said() { LC_ALL=C "$@" 2> /dev/null || true; }
crc() { cksum | cut -d' ' -f1; }
TOOLS="$(cat "$KETJU_KOKKOS"/lib*/libkokkoscore.* "$KETJU_KOKKOS/include/KokkosCore_config.h" 2> /dev/null | crc); $KETJU_CXX; $(said "$KETJU_CXX" --version | head -1); $(said mpicxx -show | head -1)"
TOOLS="$TOOLS; $({ said "$KETJU_CXX" --version; said "$KETJU_CXX" --host-version; said "$KETJU_CXX" -show; said mpicxx -E -dM -include mpi.h -x c++ /dev/null; } | crc)"
HAVE="$(stamp commit || true)"
NEWEST="$(GIT_TERMINAL_PROMPT=0 git ls-remote "$KETJU_REPO" "refs/heads/$KETJU_BRANCH" 2> /dev/null | cut -f1 || true)"
if [ "$KETJU_OK" = 1 ]; then
    WHY=""
    if [ -n "$NEWEST" ] && [ "$NEWEST" != "$HAVE" ]; then WHY="$KETJU_BRANCH is now at $NEWEST"; fi
    if [ "$(stamp tools)" != "$TOOLS" ]; then WHY="${WHY:+$WHY; }it was built with another Kokkos, compiler or MPI ($(stamp tools))"; fi
    if [ -z "$WHY" ] && [ -z "$NEWEST" ]; then echo "get_ketju: $KETJU_PATH holds MSTAR $HAVE; $KETJU_REPO could not be asked for its newest commit"; exit 0; fi
    if [ -z "$WHY" ]; then echo "get_ketju: $KETJU_PATH holds MSTAR $HAVE, the newest commit of $KETJU_BRANCH"; exit 0; fi
    echo "get_ketju: $KETJU_PATH holds MSTAR $HAVE; $WHY"
    if [ $UPDATE = 0 ]; then echo "get_ketju: rerun with --update to rebuild it"; exit 0; fi
fi
[ -n "$NEWEST" ] || die "cannot ask $KETJU_REPO for the newest commit of $KETJU_BRANCH (no network? set KETJU_REPO to a local clone)"
PREV="$KETJU_PATH.prev"
free "$PREV" || ours "$PREV" || die "$PREV is in the way and was not made by this script: not touched"
mkdir -p "$(dirname "$KETJU_PATH")"; WORK="$(mktemp -d "$KETJU_PATH.work.XXXXXX")"
git clone -q --depth 1 --branch "$KETJU_BRANCH" "$KETJU_REPO" "$WORK/src" > "$WORK/clone.log" 2>&1 || die "cannot clone $KETJU_REPO, see $WORK/clone.log"
COMMIT="$(git -C "$WORK/src" rev-parse HEAD)"
echo "get_ketju: building MSTAR $COMMIT with $KETJU_CXX against Kokkos $KETJU_KOKKOS"
{ cmake -S "$WORK/src" -B "$WORK/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$KETJU_CXX" -DKokkos_ROOT="$KETJU_KOKKOS" \
      -DMSTAR_ENABLE_MPI=ON -DMSTAR_TESTS=OFF -DCMAKE_INSTALL_PREFIX="$WORK/new" -DCMAKE_INSTALL_LIBDIR=lib \
  && cmake --build "$WORK/build" -j 8 && cmake --install "$WORK/build"; } > "$WORK/build.log" 2>&1 || die "MSTAR build failed, see $WORK/build.log"
{ echo "commit: $COMMIT"; echo "branch: $KETJU_BRANCH"; echo "repository: $KETJU_REPO"; echo "kokkos: $KETJU_KOKKOS"; echo "tools: $TOOLS"
  echo "installer: get_ketju.sh"; } > "$WORK/new/ketju.stamp"
# the new install is complete before it takes the name, so an interrupted run never leaves a partial one there
if empty "$KETJU_PATH"; then rmdir "$KETJU_PATH"; fi
if ! free "$KETJU_PATH"; then
    if ! free "$PREV"; then rm -rf "$PREV"; fi
    mv "$KETJU_PATH" "$PREV"
fi
mv "$WORK/new" "$KETJU_PATH"; rm -rf "$WORK"
ask; [ "$KETJU_OK" = 1 ] || die "make does not find the install at $KETJU_PATH"
echo "get_ketju: $KETJU_PATH: MSTAR $COMMIT installed"
