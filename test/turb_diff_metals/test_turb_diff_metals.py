"""turb_diff_metals: turbulent metal diffusion (TURB_DIFF_METALS) with METALS_EXACT_PAIRWISE_EXCHANGE, MFM, individual timesteps.

test_exchange_rate: a cold | warm box (sound speeds 1:8) puts neighbouring cells in different time bins. With the flag the
metal mass of every species is conserved to round-off and no fraction goes negative. The amount exchanged is checked against
a reference with a known answer: the default scheme (flag off) with every cell on one short common step, where each cell's
half of a pair exchange makes the whole exchange exact. Per cell and per layer the flag must give the same amount, and a
species in bands along y must diffuse into the empty bands by the reference's amount.

test_debit_bound: light cells rich in one species next to heavy cells with none of it, in a fast hot flow, so that a pair can
ask for more than a light cell holds: the bound on each debit must keep every fraction non-negative, without the floor,
while metal mass stays conserved and the light cells still give up their metals.

Four MPI ranks with neighbours on other ranks imported as ghosts (Mode A forced in the params); no comparison between rank counts.
"""
import math
import os
import re
from glob import glob

import h5py
import numpy as np
import pytest

from gizmo.test import (build_and_run_test, assert_final_time, default_omp_threads, variant_output_dir, variant_suffix)

TEST_NAME = "turb_diff_metals"
TEST_DIR = f"test/{TEST_NAME}"
RANKS = 4
EXACT = "METALS_EXACT_PAIRWISE_EXCHANGE"
LOWORDER = "TURB_DIFF_METALS_LOWORDER"
BOX = 0.5
DT_MAX = 0.003125  # MaxSizeTimestep of the params file

MAX_DRIFT = 1e-12  # relative change of each species' total metal mass, any snapshot
MAX_LAYER_DEV = 0.05  # per x-layer slope of the exchange against the reference
MAX_CELL_DEV = 0.10  # cell-by-cell sum|d - ref| / sum|ref|
MAX_STEP_DEV = 0.10  # species-2 gain of the empty bands against the reference
MIN_EXCHANGED = 0.01  # power: exchanged fraction of species 0 in the reference
MIN_STEP_GAIN = 1e-3  # power: species-2 gain of the empty bands / species-2 total
MIN_TWO_BIN_STEPS = 0.25  # power: fraction of steps with two time bins of >= 1000 cells each
MIN_LIGHT_LOSS = 0.10  # power: fraction of species 0 that has left the light cells


def generate_ics():
    from make_turb_diff_metals_ics import make_ics
    for case, name in (("rate", "turb_diff_metals_ics"), ("bound", "turb_diff_metals_bound_ics")):
        if not os.path.exists(f"{TEST_DIR}/{name}.hdf5"):
            make_ics(f"{TEST_DIR}/{name}.hdf5", case)


def read_cells(filename):
    """mass, metallicity and position of the gas cells, sorted by ID"""
    with h5py.File(filename, "r") as f:
        g = f["PartType0"]
        o = np.argsort(g["ParticleIDs"][:])
        return g["Masses"][:][o].astype(np.float64), g["Metallicity"][:][o].astype(np.float64), g["Coordinates"][:][o]


def metal_masses(filename):
    m, Z, _ = read_cells(filename)
    return np.array([math.fsum(m * Z[:, k]) for k in range(Z.shape[1])]), Z.min()


def run(flags, overrides=None):
    """build and run one variant; returns its snapshots and its stdout"""
    build_and_run_test(TEST_NAME, RANKS, default_omp_threads(), flags, param_overrides=overrides)
    snaps = sorted(glob(f"{variant_output_dir(TEST_NAME, flags)}/snapshot_*.hdf5"))
    with open(f"{TEST_DIR}/test_{TEST_NAME}{variant_suffix(flags)}.out") as f:
        log = f.read()
    assert len(snaps) >= 2, "too few snapshots"
    return snaps, log


def bins_by_step(log):
    """cells per occupied time bin, one dict per step"""
    out, cur = [], None
    for line in log.splitlines():
        if line.startswith("Occupied timebins"):
            cur = {}
            out.append(cur)
        elif cur is not None and " bin=" in line:
            v = line.split("bin=")[1].split()
            if int(v[2]) > 0:
                cur[int(v[0])] = int(v[2])
        else:
            cur = None
    return out


def check_closure(tag, snaps, log):
    """metal mass of each species, non-negative fractions, floor never used"""
    M0 = metal_masses(snaps[0])[0]
    drift, zmin = 0.0, np.inf
    for s in snaps:
        M, z = metal_masses(s)
        drift, zmin = max(drift, (np.abs(M - M0) / M0).max()), min(zmin, z)
    floored = len(re.findall(r"floored \d+ cells", log))
    print(f"RESULT {tag}: largest relative change of a species' metal mass {drift:.3e}, smallest fraction {zmin:.3e}, floor reports {floored}")
    assert zmin >= 0, f"NEGATIVE metal fraction {zmin:.3e}"
    assert floored == 0, "FLOOR at zero was needed"
    assert drift <= MAX_DRIFT, f"CONSERVATION: metal mass changed by {drift:.3e} (bar {MAX_DRIFT})"


def exchanged(snaps):
    """change of each cell's metal mass over the run, cells by ID"""
    m0, Z0, _ = read_cells(snaps[0])
    m1, Z1, _ = read_cells(snaps[-1])
    assert len(m0) == len(m1), "cells were created or removed"
    return m1[:, None] * Z1 - m0[:, None] * Z0


@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
def test_exchange_rate(num_omp_threads):
    generate_ics()
    ref_snaps, ref_log = run((), {"MaxSizeTimestep": DT_MAX / 64})
    snaps, log = run((EXACT,))
    assert_final_time(snaps[-1], TEST_NAME)

    b_ref, b = bins_by_step(ref_log), bins_by_step(log)
    two_bins = np.mean([sum(c >= 1000 for c in x.values()) >= 2 for x in b])
    print(f"RESULT rate: {len(b)} steps, two bins of >= 1000 cells in {two_bins:.2f} of them; reference: {len(b_ref)} steps, "
          f"most occupied bins at once {max(len(x) for x in b_ref)}")
    assert max(len(x) for x in b_ref) == 1, "TIMEBINS: the reference is not on one common step"
    assert two_bins >= MIN_TWO_BIN_STEPS, "TIMEBINS: the cells share one step"

    check_closure("rate", snaps, log)

    ref, d = exchanged(ref_snaps), exchanged(snaps)
    m0, Z0, x0 = read_cells(f"{TEST_DIR}/{TEST_NAME}_ics.hdf5")
    layer = np.minimum((x0[:, 0] / (BOX / 20)).astype(int), 19)
    slope = np.array([(d[layer == l, 0] * ref[layer == l, 0]).sum() / (ref[layer == l, 0] ** 2).sum() for l in range(20)])
    cell = np.abs(d - ref)[:, :2].sum(0) / np.abs(ref)[:, :2].sum(0)
    moved = np.abs(ref[:, 0]).sum() / math.fsum(m0 * Z0[:, 0])
    empty = Z0[:, 2] == 0
    gain, gain_ref = d[empty, 2].sum(), ref[empty, 2].sum()
    total2 = math.fsum(m0 * Z0[:, 2])
    print(f"RESULT rate: exchange / reference per layer in x {np.round(slope, 3)}, cell by cell {np.round(cell, 4)}, "
          f"exchanged fraction of species 0 {moved:.3f}; species 2 gain of the empty bands {gain / total2:.3e} of its total, "
          f"reference {gain_ref / total2:.3e}")
    assert moved >= MIN_EXCHANGED, "NO TRANSFER: hardly any metal moved in the reference"
    assert np.abs(slope - 1).max() <= MAX_LAYER_DEV and np.all(cell <= MAX_CELL_DEV), \
        f"RATE: layers {slope.min():.3f} to {slope.max():.3f}, cell by cell {cell}"
    assert gain > 0 and gain / total2 >= MIN_STEP_GAIN, f"DIRECTION: species 2 gain of the empty bands {gain / total2:.3e}"
    assert abs(gain / gain_ref - 1) <= MAX_STEP_DEV, f"DIRECTION: species 2 gain {gain / gain_ref:.3f} of the reference's"


@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
def test_debit_bound(num_omp_threads):
    generate_ics()
    time_max = DT_MAX
    snaps, log = run((EXACT, LOWORDER), {"InitCondFile": "turb_diff_metals_bound_ics", "TurbDiffusionCoefficient": "1e3",
                                         "TimeMax": time_max})
    assert_final_time(snaps[-1], TEST_NAME, time_max=time_max)
    nbins = max(len(x) for x in bins_by_step(log))
    m0, Z0, _ = read_cells(snaps[0])
    m1, Z1, _ = read_cells(snaps[-1])
    light = m0 < 0.5 * m0.max()
    loss = 1 - math.fsum(m1[light] * Z1[light, 0]) / math.fsum(m0[light] * Z0[light, 0])
    print(f"RESULT bound: {light.sum()} light cells, fraction of species 0 that left them {loss:.3f}, most occupied bins at once {nbins}")
    assert nbins >= 2, "TIMEBINS: one occupied time bin only"
    check_closure("bound", snaps, log)
    assert loss >= MIN_LIGHT_LOSS, f"NO TRANSFER: only {loss:.3e} of species 0 left the light cells"
