"""treecol_dust_columns: the dust column per HEALPix direction (GALSF_RESOLVEDISM_TREECOL_PIXELS) seen from the centre of a known gas layout.

A gas cell sits at the centre of 8 thin shells (r = 0.5..1.9). Each shell holds gas only in 12 narrow cones about the 12 HEALPix
base-pixel centres, cone k with its own metallicity (the last none), so the column of dust-weighted gas the centre cell sees in
pixel k is the thin-shell sum (12 / 4 pi) sum_s m_k,s (Z_k / Z_sun) / r_s^2 (make_treecol_dust_columns_ics.expected_columns).
Nothing moves during the run. The first gravity walk opens nodes by Barnes-Hut (ErrTolTheta 0.11), so a node counts at its mass
centre and the column is approximate; every later walk uses the relative criterion, which ErrTolForceAcc 1e-12 opens down to the
cells, so the column must match to output precision. Two MPI ranks, so half of the gas reaches the centre cell as imported nodes.
Runs: the host walk, the device walk (the Kokkos walk, also on CPU builds), and the device walk with TreeColShieldingLength 1.
Those three end in walks that open every node, so they read no node's dust mass. The runs nodes_host and nodes_device set
ErrTolForceAcc 0.009, so the centre cell keeps nodes of several cells and their dust mass makes part of the column.
"""
import re
from os import chdir
from pathlib import Path

import h5py
import numpy as np
import pytest

from gizmo.test import build_gizmo_for_test, default_mpi_ranks, run_test

TEST_NAME = "treecol_dust_columns"
TEST_DIR = Path(__file__).parent
LENGTH = 1.0
RUNS = {  # parameter overrides and shielding length of each run
    "host": ({"GravityHostWalkBelowActive": 1000000000, "GravityHostWalkMaxWork": 0}, 0.0),  # MaxWork 0: no heavy target goes back to the device
    "device": ({"GravityHostWalkBelowActive": 0}, 0.0),
    "length": ({"GravityHostWalkBelowActive": 0, "TreeColShieldingLength": LENGTH}, LENGTH),
    "nodes_host": ({"GravityHostWalkBelowActive": 1000000000, "GravityHostWalkMaxWork": 0, "ErrTolForceAcc": 0.009}, 0.0),
    "nodes_device": ({"GravityHostWalkBelowActive": 0, "ErrTolForceAcc": 0.009}, 0.0),
}
TIGHT = 1e-5  # relative error per pixel once every node is opened (single-precision field)
FIRST_WALK = 3e-2  # relative error per pixel in the Barnes-Hut walk at the start
# Relative error per pixel with nodes at their mass centre. The acceleration at the centre is about 14 G m (scatter of the cells in the cones), so a
# node of n cells is kept for len / r < r sqrt(0.13 / n): at most 0.5 (2 cells, outer shell), about 0.25 typically. Its error is of order (len / r)^2 / 12 to / 4.
NODES = 1e-2


@pytest.fixture(scope="module")
def built():
    ic = TEST_DIR / f"{TEST_NAME}_ics.hdf5"
    if not ic.exists():
        from make_treecol_dust_columns_ics import make_treecol_dust_columns_ics
        make_treecol_dust_columns_ics(str(ic))
    build_gizmo_for_test(TEST_NAME)


def walks_used(timings):
    """Per gravity call, the number of ranks whose device walk ran (timings.txt)."""
    calls = re.findall(r"packet-modes: ranks flat=(\d+) packet=(\d+) cooperative=(\d+)", open(timings).read())
    return [sum(map(int, c)) for c in calls]


def centre_columns(snapshot):
    with h5py.File(snapshot, "r") as f:
        g = f["PartType0"]
        i = int(np.flatnonzero(g["ParticleIDs"][:] == 1)[0])
        return g["TreeColDustColumn"][i].astype(float)


@pytest.mark.parametrize("run", list(RUNS))
def test_treecol_dust_columns(built, run):
    from make_treecol_dust_columns_ics import expected_columns
    overrides, length = RUNS[run]
    outdir = f"output_{run}"
    chdir(f"test/{TEST_NAME}/")
    try:
        run_test(TEST_NAME, default_mpi_ranks(), 1, param_overrides=dict(overrides, OutputDir=outdir), log_suffix=f"_{run}")
    finally:
        chdir("../../")
    out = TEST_DIR / outdir
    n = walks_used(out / "timings.txt")
    assert n, "no gravity call in timings.txt"
    assert (max(n) == 0) if run.endswith("host") else (min(n) > 0), f"WRONG WALK: device walk ranks per call {n}"
    ref = expected_columns(length)
    dusty = ref > 0
    snaps = sorted(out.glob("snapshot_*.hdf5"))
    assert len(snaps) >= 3, f"only {len(snaps)} snapshots"
    for k, snap in enumerate(snaps):
        col = centre_columns(snap)
        nodes = run.startswith("nodes")
        bar = NODES if nodes else FIRST_WALK if k == 0 else TIGHT
        err = np.abs(col[dusty] / ref[dusty] - 1).max()
        empty = col[~dusty].max() / ref[dusty].min()
        print(f"RESULT {run} {snap.name}: largest relative error {err:.2e} (bar {bar:g}), metal-free pixel / smallest column {empty:.2e}")
        assert err <= bar, f"COLUMN DIFFERS in {snap.name}: relative error {err:.3e} > {bar:g}"
        assert not nodes or err > TIGHT, f"NO NODE USED in {snap.name}: relative error {err:.3e}, as if every node were opened"
        assert (empty <= bar) if nodes or k == 0 else (empty == 0), f"COLUMN DIFFERS in {snap.name}: metal-free pixel holds {empty:.3e}"
