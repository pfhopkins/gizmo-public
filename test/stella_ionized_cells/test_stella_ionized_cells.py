"""stella_ionized_cells: the cells ionised by single stars (GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION) are marked, released and kept on short steps.

A periodic 0.1 kpc box of 40^3 gas cells of 1 Msun (n_H ~ 2 cm^-3, 100 K, no gravity) holds a 25 Msun star that moves at 400 km/s and
two 20 Msun stars 2 pc apart, whose regions overlap almost fully. Unmarked cells and the stars step by 8e-6, marked cells by at most
PhotoionMaxTimestep (1500 yr = 1.5e-6, so 1e-6): the stars are inactive on seven of eight steps, and still solve on every one.
DomainBuild_ActiveFraction 0.5 keeps the short steps (a fifth of the box active) free of decompositions, which would drift the stars. Checked:
- marked mass of the moving star and of the pair: within 3 % of the Stromgren mass Q m_p^2 / (alpha_B X_H^2 rho) of their photon rates;
- every cell against a cell-by-cell solve in Python (no radial bins; the pair in the order of the IDs; stars where they were at the last
  solve): cells marked differently lie within one radial bin of the code (2 x front / 64) of the front;
- cells the moving star has left behind are unmarked;
- time steps of marked and unmarked cells in the snapshot;
- HIIheating.txt: a row for every step, three stars, recombinations / photon rate of each star, the marked cells of the snapshot.
Second run, same binary: a 20 Msun star at 2500 km/s enters a cube of 2 pc with n_H ~ 3e4 (20^3 more cells of 1 Msun) while inactive, so its search
starts from the thin gas, about 20 pc wide. One cell there uses up a direction: the nearest cell of each of the 12 directions is marked, nothing
else, in at most four search passes (the sphere shrinks from the crossing bin onto the nearest cells).
Third run, same binary: a 20 Msun star in a ball of 0.2 pc that uses about three quarters of the photons of every direction, in an empty hole of 22 pc.
The search starts at 0.2 pc and grows by 1.25 per pass: it has to go on, for more than 20 passes, until the gas outside the hole has taken the rest.
Fourth and fifth run, same binary: one and two 20 Msun stars (0.4 pc apart) on the face of a cold slab of n_H 1000 in the thin gas. The fronts lie at about
0.3 pc in the slab and at about 20 pc above it, where one radial bin of the sphere is wider than the fronts in the slab. Every direction has to use its photons,
not less and not more, and the marked cells are those of the cell-by-cell solve.
Tables: STELLA_TABLES_FILE, or the install of scripts/get_stella_tables.sh, which the test runs when none is found."""
import os
import re
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

from gizmo.test import build_and_run_test, default_omp_threads, run_test

TEST_NAME = "stella_ionized_cells"
TEST_DIR = Path(__file__).resolve().parent
UL, UM, UV = 3.085678e21, 1.989e43, 1.0e5        # units of the parameter file (HubbleParam 1)
UT, YR = UL / UV, 3.155e7
ALPHA_B, X_H, M_P = 2.6e-13, 0.76, 1.6726e-24
BOX, Z, T_END = 0.1, 0.01, 6.4e-5
DT_LONG, DT_SHORT, DT_MAX = 8.0e-6, 1.0e-6, 1500 * YR / UT
STARS = [dict(id=1001, M=25.0, pos=(0.025, 0.030, 0.030), vel=(400.0, 0, 0)), dict(id=1002, M=20.0, pos=(0.070, 0.075, 0.075), vel=(0, 0, 0)),
         dict(id=1003, M=20.0, pos=(0.072, 0.075, 0.075), vel=(0, 0, 0))]
CLUMP = ((0.05, 0.05, 0.05), 0.002)              # centre and width of the dense cube; the star is at its centre at 1.2e-5, the snapshot follows
RUNAWAY = [dict(id=1001, M=20.0, pos=(0.020, 0.050, 0.050), vel=(2500.0, 0, 0))]
CLUMP_RUN = dict(clump=CLUMP, TimeMax=1.6e-5, TimeBetSnapshot=1.25e-5)
LEAK = ((0.05, 0.05, 0.05), 0.0002, 0.022, 2.2)  # centre, radius of the ball and of the hole, mass of the ball [Msun]

SLAB = ((0.05, 0.05, 0.05), 0.0018, 0.0009, 0.005, 34)  # centre of the face, width, depth, mass of a cell [Msun], cells per width


class Table:
    """the main stellar table: lookups linear in log Z, log M and log age, corners marked dead (-99) left out"""
    def __init__(self, path):
        with h5py.File(path, "r") as F:
            self.ax = [F[k][:].astype(float) for k in ("log_Z", "log_M_init", "log_age_yr")]
            self.life, self.tpms, self.logQ = F["lifetime_yr"][:].astype(float), F["t_PMS"][:].astype(float), F["log_Q_ion"][:].astype(np.float32)

    def look(self, arr, *x):
        corners = [(0, 1.0)]
        idx = [()]
        for g, v in zip(self.ax, x):
            i = min(max(int(np.searchsorted(g, v, side="right")) - 1, 0), len(g) - 2)
            f = min(max((v - g[i]) / (g[i + 1] - g[i]), 0.0), 1.0)
            idx, corners = [t + (i + d,) for t in idx for d in (0, 1)], [(0, w * (f if d else 1 - f)) for _, w in corners for d in (0, 1)]
        val, w = np.array([float(arr[t]) for t in idx]), np.array([c[1] for c in corners])
        ok = val > -90.0
        return (val * w)[ok].sum() / w[ok].sum()

    def star(self, M):
        """end of the pre-main sequence and lifetime after it [yr]"""
        return self.look(self.tpms, np.log10(Z), np.log10(M)), self.look(self.life, np.log10(Z), np.log10(M))

    def q_ion(self, M, age):
        return 10.0 ** self.look(self.logQ, np.log10(Z), np.log10(M), np.log10(max(age - self.star(M)[0], 100.0)))


def tables_file():
    if os.environ.get("STELLA_TABLES_FILE"):
        return Path(os.environ["STELLA_TABLES_FILE"])
    script = Path("scripts/get_stella_tables.sh")
    pin = re.search(r"^PIN=([0-9a-f]{40})", script.read_text(), re.M).group(1)
    prefix = Path(os.environ.get("STELLA_TABLES_PREFIX", Path.home() / ".stella-tables" / pin[:7]))
    if not (prefix / "stellar_tables_unified.hdf5").exists():
        subprocess.run(["bash", str(script), str(prefix)], check=True)
    return prefix / "stellar_tables_unified.hdf5"


def run_box(name, stars, clump=None, ball=None, slab=None, build=True, **params):
    """builds (or not) and runs test/name with these stars (age at t = 0 in yr: a0, default 1 Myr); a stopped run is returned, not raised"""
    tab_file = tables_file().resolve()
    tab, d = Table(tab_file), TEST_DIR.parent / name
    stars = [dict(dict(a0=1.0e6, Z=Z), **s) for s in stars]
    for s in stars:
        s["tform"] = -s["a0"] * YR / UT
    sys.path.insert(0, str(TEST_DIR))
    from make_stella_ionized_cells_ics import make_stella_ionized_cells_ics
    make_stella_ionized_cells_ics(str(d / f"{name}_ics.hdf5"), stars, clump=clump, ball=ball, slab=slab)
    cwd, err = os.getcwd(), None
    try:
        params["StellarTablesFile"] = str(tab_file)
        if build:
            build_and_run_test(name, 4, default_omp_threads(), param_overrides=params)
        else:
            os.chdir(d)
            run_test(name, 4, default_omp_threads(), param_overrides=params, log_suffix="_" + params["OutputDir"])
    except Exception as e:
        err = f"{type(e).__name__}: {e}"
    finally:
        os.chdir(cwd)
    r = dict(err=err, tab=tab, stars=stars, snaps=[], rows=np.zeros((0, 10)))
    out = d / params.get("OutputDir", "output")
    for f in sorted(out.glob("snapshot_*.hdf5")):
        with h5py.File(f, "r") as F:
            g, order = F["PartType0"], np.argsort(F["PartType0/ParticleIDs"][:])
            r["snaps"].append(dict(t=float(F["Header"].attrs["Time"]), **{k: g[k][:].astype(float)[order] for k in
                                   ("Coordinates", "Masses", "Density", "Photoionized", "TimeStep") if k in g}))
    log = out / "HIIheating.txt"
    if log.exists():
        r["rows"] = np.array([[float(x) for x in ln.split()] for ln in log.read_text().splitlines() if ln and ln.lstrip()[0].isdigit()]).reshape(-1, 10)
    return r


def finished(r):
    assert r["err"] is None, f"RUN STOPPED: {r['err'][-3000:]}"
    assert len(r["snaps"]) == 9, f"RUN STOPPED: {len(r['snaps'])} snapshots"


def direction(d):
    """HEALPix base pixel (NSIDE 1): diamonds 0-3 north, 4-7 on the equator, 8-11 south"""
    z, phi = d[:, 2] / np.linalg.norm(d, axis=1), np.mod(np.arctan2(d[:, 1], d[:, 0]), 2 * np.pi)
    q = np.minimum((phi / (0.5 * np.pi)).astype(int), 3)
    t = np.abs(phi - q * 0.5 * np.pi - 0.25 * np.pi) / (0.25 * np.pi)
    eq = 4 + np.mod(np.floor((phi + 0.25 * np.pi) / (0.5 * np.pi)).astype(int), 4)
    return np.where(z > 2.0 / 3.0 * t, q, np.where(z < -2.0 / 3.0 * t, 8 + q, eq))


def last_solve(r):
    """row of the last solve before the last snapshot, and the stars at that time: position, photon rate"""
    s = r["snaps"][-1]
    row = r["rows"][r["rows"][:, 0] < s["t"] * (1 - 1e-6)][-1]
    return row, [(np.array(x["pos"]) + np.array(x["vel"], dtype=float) * row[0], r["tab"].q_ion(x["M"], x["a0"] + row[0] * UT / YR)) for x in r["stars"]]


def offsets(s, pos):
    d = s["Coordinates"] - pos
    return d - BOX * np.round(d / BOX)


def independent_solve(s, stars):
    """per star: cells inside its fronts, distance to the star, radius of the front in the cell's direction; cells of earlier stars cost nothing"""
    bill = ALPHA_B * X_H**2 / M_P**2 * s["Density"] * s["Masses"] * UM**2 / UL**3
    taken, out = np.zeros(len(bill), dtype=bool), []
    for pos, Q in stars:
        d = offsets(s, pos); rad = np.linalg.norm(d, axis=1); pix = direction(d); front = np.zeros(12)
        for k in range(12):
            c = np.flatnonzero((pix == k) & ~taken)
            c = c[np.argsort(rad[c])]
            front[k] = rad[c[np.searchsorted(np.cumsum(bill[c]), Q / 12)]]
        inside = rad <= front[pix]
        out.append((inside, rad, front[pix])); taken |= inside
    return out


def check_marked_mass(r):
    s, (_, stars) = r["snaps"][-1], last_solve(r)
    on = s["Photoionized"] > 0.5
    near_a = np.linalg.norm(offsets(s, stars[0][0]), axis=1) < np.linalg.norm(offsets(s, 0.5 * (stars[1][0] + stars[2][0])), axis=1)
    for name, sel, Q in (("moving star", on & near_a, stars[0][1]), ("pair", on & ~near_a, stars[1][1] + stars[2][1])):
        assert sel.sum() > 100, f"MARKED MASS: {sel.sum()} marked cells ({name})"
        m = s["Masses"][sel].sum() * UM
        rho = (s["Masses"] * s["Density"])[sel].sum() / s["Masses"][sel].sum() * UM / UL**3
        ratio = m / (Q * M_P**2 / (ALPHA_B * X_H**2 * rho))
        print(f"RESULT marked mass, {name}: {sel.sum()} cells, {ratio:.4f} of the Stromgren mass")
        assert abs(ratio - 1) < 0.03, f"MARKED MASS of the {name}: {ratio:.4f} of the Stromgren mass"


def check_log(r, nstar):
    rows, s = r["rows"], r["snaps"][-1]
    on = s["Photoionized"] > 0.5
    assert len(rows) > 2, f"LOG: {len(rows)} rows"
    print(f"RESULT log: {len(rows)} rows from {rows[0, 0]:.3e} to {rows[-1, 0]:.3e}, step {np.diff(rows[:, 0]).min():.3e} to {np.diff(rows[:, 0]).max():.3e}, "
          f"recombinations / Q of a star {rows[:, 7].min():.4f} to {rows[:, 8].max():.4f}, passes {rows[:, 9].min():.0f} to {rows[:, 9].max():.0f}")
    assert np.allclose(np.diff(rows[:, 0]), DT_SHORT, rtol=1e-3) and abs(rows[-1, 0] / T_END - 1) < 1e-6 and rows[0, 0] < 1.01 * DT_LONG, "LOG: not one row per step"
    assert (rows[:, 1] == nstar).all(), f"LOG: {set(rows[:, 1])} stars"
    assert rows[:, 7].min() > 0.95 and rows[:, 8].max() < 1.03, "LOG: recombinations of a star against its photon rate"
    row, _ = last_solve(r)
    assert row[3] == on.sum() and abs(row[4] / (s["Masses"][on].sum() * 1.0e10) - 1) < 1e-5, f"LOG: {row[3]:.0f} cells, snapshot {on.sum()}"


def check_clump(r):
    assert r["err"] is None, f"RUN STOPPED: {r['err'][-3000:]}"
    s = next(x for x in r["snaps"] if x["t"] > 1.0e-5)
    row, ((pos, Q),) = last_solve(dict(r, snaps=[s]))
    d = offsets(s, pos); rad = np.linalg.norm(d, axis=1); pix = direction(d)
    first = np.array([c[np.argmin(rad[c])] for c in (np.flatnonzero(pix == k) for k in range(12))])
    bill = ALPHA_B * X_H**2 / M_P**2 * (s["Density"] * s["Masses"])[first] * UM**2 / UL**3
    assert np.linalg.norm(pos - CLUMP[0]) < 1.0e-4 and bill.min() > Q / 12, f"SET-UP: star at {pos}, a cell uses {bill.min() * 12 / Q:.2g} of a direction"
    on = np.flatnonzero(s["Photoionized"] > 0.5)
    print(f"RESULT clump: {len(on)} cells marked, {len(np.setxor1d(on, first))} not as expected, {row[9]:.0f} passes; a cell uses {bill.min() * 12 / Q:.0f} times the photons of a direction")
    assert np.array_equal(on, np.sort(first)), f"CLUMP: {len(on)} cells marked, {len(np.setdiff1d(first, on))} of the 12 nearest are not"
    assert row[9] <= 4, f"CLUMP: {row[9]:.0f} search passes, expected at most 4"


def check_leak(r):
    assert r["err"] is None, f"RUN STOPPED: {r['err'][-3000:]}"
    row, s = r["rows"][0], r["snaps"][0]
    Q = r["tab"].q_ion(20.0, 1.0e6)
    near = np.linalg.norm(s["Coordinates"] - LEAK[0], axis=1) < 2 * LEAK[1]
    spent = (ALPHA_B * X_H**2 / M_P**2 * s["Density"] * s["Masses"])[near].sum() * UM**2 / UL**3 / Q
    print(f"RESULT leak: the ball uses {spent:.2f} of the photons, recombinations / photon rate {row[7]:.4f}, {row[9]:.0f} passes")
    assert 0.55 < spent < 0.9, f"SET-UP: the ball uses {spent:.2f} of the photons"
    assert 0.97 < row[7] < 1.03 and row[9] > 20, f"LEAK: recombinations / photon rate {row[7]:.4f} after {row[9]:.0f} passes"


def check_dense_side(r):
    assert r["err"] is None, f"RUN STOPPED: {r['err'][-3000:]}"
    s = r["snaps"][-1]
    row, stars = last_solve(r)
    sol, on = independent_solve(s, stars), s["Photoionized"] > 0.5
    bill = ALPHA_B * X_H**2 / M_P**2 * s["Density"] * s["Masses"] * UM**2 / UL**3
    d = offsets(s, stars[0][0]); pix = direction(d)
    used, cells = np.bincount(pix[on], bill[on], 12) * 12 / stars[0][1], np.bincount(pix[on], minlength=12)   # of one star per direction
    fronts = [np.array([f[pix_ == k][0] for k in range(12)]) for _, _, f, pix_ in ((*x, direction(offsets(s, p))) for x, (p, _) in zip(sol, stars))]
    diff = (on != np.any([x[0] for x in sol], axis=0)).sum()
    print(f"RESULT dense side, {len(stars)} star(s): fronts of the solve in Python {fronts[0].min() * 1e3:.2f} to {fronts[0].max() * 1e3:.1f} pc, at least {cells.min()} cells per direction, "
          f"recombinations / photon rate of a star {row[7]:.4f} to {row[8]:.4f}" + (f", of a direction {used.min():.4f} to {used.max():.4f}" if len(stars) == 1 else "") +
          f"; {diff} of {on.sum()} cells differ; {row[9]:.0f} passes")
    assert fronts[0].min() < 0.001 and fronts[0].max() > 0.015, "SET-UP: no dense and open side"
    assert 0.97 < row[7] and row[8] < 1.03, f"DENSE SIDE: recombinations / photon rate of a star {row[7]:.4f} to {row[8]:.4f}"
    if len(stars) == 1:
        assert 0.95 < used.min() and used.max() < 1.05, f"DENSE SIDE: a direction uses {used.min():.4f} to {used.max():.4f} of its photons"
    assert diff < 0.02 * on.sum(), f"DENSE SIDE: {diff} of {on.sum()} cells differ from the solve in Python"


@pytest.fixture(scope="module")
def run():
    return run_box(TEST_NAME, STARS)


def test_run_finished(run):
    finished(run)


def test_marked_mass(run):
    finished(run)
    check_marked_mass(run)


def test_independent_solve(run):
    finished(run)
    s, (_, stars) = run["snaps"][-1], last_solve(run)
    sol = independent_solve(s, stars)
    diff = (s["Photoionized"] > 0.5) != np.any([x[0] for x in sol], axis=0)
    off = np.min([np.abs(rad - front) / (2 * front.max() / 64) / w for (_, rad, front), w in zip(sol, (1, 1, 2))], axis=0)  # the third star's
    # budget also feels the second one's boundary cells: two bins
    worst = off[diff].max() if diff.any() else 0.0
    print(f"RESULT independent solve: {diff.sum()} of {(s['Photoionized'] > 0.5).sum()} cells differ, worst {worst:.3f} of the allowed distance from the front")
    assert worst <= 1.0, f"INDEPENDENT SOLVE: {(off[diff] > 1).sum()} cells marked wrongly, {worst:.2f} allowed distances from the front"


def test_expiry(run):
    finished(run)
    first, s, (_, stars) = run["snaps"][2], run["snaps"][-1], last_solve(run)
    sol = independent_solve(s, stars)
    far = np.all([rad > front + 4 * front.max() / 64 for _, rad, front in sol], axis=0)
    left = (first["Photoionized"] > 0.5) & far
    still = (left & (s["Photoionized"] > 0.5)).sum()
    print(f"RESULT expiry: {left.sum()} cells left behind, {still} still marked")
    assert left.sum() >= 500, f"SET-UP: only {left.sum()} cells left behind"
    assert still == 0, f"EXPIRY: {still} of {left.sum()} cells left behind are still marked"


def test_time_step(run):
    finished(run)
    a, s = run["snaps"][-2], run["snaps"][-1]
    on, off = (a["Photoionized"] > 0.5) & (s["Photoionized"] > 0.5), (a["Photoionized"] < 0.5) & (s["Photoionized"] < 0.5)
    fon, foff = (s["TimeStep"][on] <= DT_MAX).mean(), (np.abs(s["TimeStep"][off] / DT_LONG - 1) < 0.01).mean()
    print(f"RESULT time step: {on.sum()} marked cells, {fon:.4f} at or below {DT_MAX:.3e}, largest {s['TimeStep'][on].max():.3e}; {off.sum()} unmarked, {foff:.4f} at {DT_LONG:.1e}")
    assert foff > 0.99, f"SET-UP: {foff:.4f} of the unmarked cells on the long step"
    assert fon > 0.99, f"TIME STEP: {fon:.4f} of the marked cells at or below PhotoionMaxTimestep"


def test_log(run):
    finished(run)
    check_log(run, 3)


def test_clump(run):
    finished(run)   # its binary is used again
    check_clump(run_box(TEST_NAME, RUNAWAY, build=False, OutputDir="output_clump", **CLUMP_RUN))


def test_leak(run):
    finished(run)   # its binary is used again
    star = dict(id=1001, M=20.0, pos=LEAK[0], vel=(0, 0, 0))
    check_leak(run_box(TEST_NAME, [star], ball=LEAK, build=False, OutputDir="output_leak", TimeMax=1.6e-5))


@pytest.mark.parametrize("nstar", (1, 2))
def test_dense_side(run, nstar):
    finished(run)   # its binary is used again
    c = np.array(SLAB[0])
    stars = [dict(id=1001 + k, M=20.0, pos=tuple(c + np.array(x)), vel=(0, 0, 0)) for k, x in enumerate([(1e-5, 2e-5, -1e-5)] if nstar == 1 else [(-2.0e-4, 1e-5, -1e-5), (2.0e-4, 2e-5, -1e-5)])]
    check_dense_side(run_box(TEST_NAME, stars, slab=SLAB, build=False, OutputDir=f"output_dense_side_{nstar}", TimeMax=1.6e-5))
