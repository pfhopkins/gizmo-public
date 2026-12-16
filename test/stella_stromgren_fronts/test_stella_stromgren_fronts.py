"""stella_stromgren_fronts: per-direction Stromgren fronts of single stars (GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION).

A periodic 0.075 kpc box of 30^3 gas cells of 1 Msun (n_H ~ 2 cm^-3, hydro frozen, no gravity) holds two massive main-sequence stars
(25 and 40 Msun), one star below 8 Msun, one before its main sequence, one after its death and one Type-4 particle without a single-star
record. PhotoionMaxSearchRadius is 0.035 kpc: above the Stromgren radius of the 25 Msun star (0.030 kpc), below that of the 40 Msun star
(0.048 kpc). Checked in every report line of the run:
- exactly the two massive main-sequence stars are sources (drawn mass at least 8 Msun, between the end of the pre-main sequence and death);
- the 25 Msun star closes all 12 directions, each within 6 % of the Stromgren radius (3 Q m_p^2 / (4 pi alpha_B X_H^2 rho_c rho_bar))^(1/3),
  with Q the tables' ionising photon rate, alpha_B = 2.6e-13 cm^3/s, X_H = 0.76, rho_bar the gas mass per volume and rho_c the cells' own
  mass-weighted density (the bill of a cell is alpha_B X_H^2 rho m / m_p^2);
- the 40 Msun star has all 12 directions open at the search limit; no direction is empty or out of passes.
The 6 % allows for the discreteness of the cells at this resolution (about 6900 cells inside the front, 570 per direction; worst
direction about 2 % in a convergence run at this cell spacing). A second run on one rank with PhotoionMaxSearchRadius 0 must stop at
start-up with exit status 1 and the message once, without a snapshot.
Tables: STELLA_TABLES_FILE, or the install of scripts/get_stella_tables.sh (pinned commit), which the test runs when none is found."""
import math
import os
import re
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pytest

from gizmo.test import build_and_run_test, default_mpi_ranks, default_omp_threads, mpi_launch_command

TEST_NAME = "stella_stromgren_fronts"
TEST_DIR = Path(__file__).resolve().parent
OUT = TEST_DIR / "output"
UL, UM, UV = 3.085678e21, 1.989e43, 1.0e5        # units of the parameter file (HubbleParam 1)
UT, YR = UL / UV, 3.155e7                         # s per code time; seconds per year as in GIZMO's constants.h
ALPHA_B, X_H, M_P = 2.6e-13, 0.76, 1.6726e-24
LIMIT = 0.035                                     # PhotoionMaxSearchRadius in the parameter file [kpc]
TOL = 0.06
BOX = 0.075
Z = 0.01
# (id, drawn mass [Msun], class, age since formation at t = 0 [yr] or the rule for it, position / box)
STARS = [(1001, 25.0, "closed", 1.0e6, (0.30, 0.45, 0.60)), (1002, 40.0, "limit", 1.0e6, (0.75, 0.20, 0.25)),
         (1003, 5.0, "low", 1.0e6, (0.50, 0.80, 0.10)), (1004, 20.0, "pre", "half of t_PMS", (0.10, 0.10, 0.90)),
         (1005, 30.0, "dead", "500 yr after its lifetime", (0.60, 0.60, 0.40)), (999, 0.0, "none", None, (0.90, 0.85, 0.75))]
REPORT = (r"per-direction photoionisation: (\d+) single stars, (\d+) passes; pixels closed (\d+), empty (\d+), open at the search limit (\d+), "
          r"out of passes (\d+); closed fronts (\S+) to (\S+) kpc")


def bracket(grid, v):
    if v <= grid[0]:
        return 0, 0.0
    if v >= grid[-1]:
        return len(grid) - 2, 1.0
    i = int(np.searchsorted(grid, v, side="right")) - 1
    return i, float((v - grid[i]) / (grid[i + 1] - grid[i]))


class Table:
    """the main stellar table: lookups linear in log Z, log M and log age, corners marked dead (-99) left out"""
    def __init__(self, path):
        with h5py.File(path, "r") as F:
            self.logZ, self.logM, self.logA = (F[k][:].astype(float) for k in ("log_Z", "log_M_init", "log_age_yr"))
            self.life, self.tpms = F["lifetime_yr"][:].astype(float), F["t_PMS"][:].astype(float)
            self.logQ = F["log_Q_ion"][:].astype(np.float32)   # GIZMO holds the columns in single precision

    def two_d(self, arr, M):
        iz, fz = bracket(self.logZ, math.log10(Z)); im, fm = bracket(self.logM, math.log10(M))
        return float((1 - fz) * (1 - fm) * arr[iz, im] + (1 - fz) * fm * arr[iz, im + 1] + fz * (1 - fm) * arr[iz + 1, im] + fz * fm * arr[iz + 1, im + 1])

    def q_ion(self, M, t_ms):
        """ionising photon rate [1/s] at table age t_ms [yr] since the start of the main sequence"""
        iz, fz = bracket(self.logZ, math.log10(Z)); im, fm = bracket(self.logM, math.log10(M)); ia, fa = bracket(self.logA, math.log10(max(t_ms, 100.0)))
        vs = ws = 0.0
        for dz, wz in ((0, 1 - fz), (1, fz)):
            for dm, wm in ((0, 1 - fm), (1, fm)):
                for da, wa in ((0, 1 - fa), (1, fa)):
                    v = float(self.logQ[iz + dz, im + dm, ia + da])
                    if v > -90.0:
                        vs += wz * wm * wa * v; ws += wz * wm * wa
        return 10.0 ** (vs / ws) if ws > 0 else 0.0


def tables_file():
    f = os.environ.get("STELLA_TABLES_FILE")
    if f:
        return Path(f)
    script = Path("scripts/get_stella_tables.sh")
    pin = re.search(r"^PIN=([0-9a-f]{40})", script.read_text(), re.M).group(1)
    prefix = Path(os.environ.get("STELLA_TABLES_PREFIX", Path.home() / ".stella-tables" / pin[:7]))
    if not (prefix / "stellar_tables_unified.hdf5").exists():
        subprocess.run(["bash", str(script), str(prefix)], check=True)
    return prefix / "stellar_tables_unified.hdf5"


@pytest.fixture(scope="module")
def run():
    """builds, writes the ICs, runs; returns the run's status instead of raising, so a stopped run fails test_run_finished"""
    tab_file = tables_file().resolve()
    tab = Table(tab_file)
    stars = []
    for sid, M, cls, a0, pos in STARS:
        s = dict(id=sid, M=M, Z=Z, cls=cls, pos=tuple(BOX * x for x in pos))
        if M > 0:
            s["tp"], s["life"] = tab.two_d(tab.tpms, M), tab.two_d(tab.life, M)
            s["a0"] = {"pre": 0.5 * s["tp"], "dead": s["tp"] + s["life"] + 500.0}.get(cls, a0)
            s["tform"] = -s["a0"] / (UT / YR)
        else:
            s["Z"], s["tform"] = 0.0, -1.0e-3
        stars.append(s)
    from make_stella_stromgren_fronts_ics import make_stella_stromgren_fronts_ics
    make_stella_stromgren_fronts_ics(str(TEST_DIR / f"{TEST_NAME}_ics.hdf5"), stars)
    cwd = os.getcwd()
    try:
        build_and_run_test(TEST_NAME, default_mpi_ranks(), default_omp_threads(), param_overrides={"StellarTablesFile": str(tab_file)})
        err = None
    except Exception as e:   # a failed build or a stopped run
        err = f"{type(e).__name__}: {e}"
    finally:
        os.chdir(cwd)
    log = TEST_DIR / f"test_{TEST_NAME}.out"
    return dict(err=err, tab=tab, stars=stars, tab_file=tab_file, log=log.read_text(errors="replace") if log.exists() else "",
                snaps=sorted(OUT.glob("snapshot_*.hdf5")))


def test_run_finished(run):
    assert run["err"] is None, f"RUN STOPPED: {run['err'][-3000:]}"
    assert len(run["snaps"]) == 2, f"RUN STOPPED: {len(run['snaps'])} snapshots"


def test_fronts(run):
    test_run_finished(run)
    tab, by = run["tab"], {s["cls"]: s for s in run["stars"]}
    for s in run["stars"]:   # the set-up: classes as intended at every time of the run
        if s["M"] > 0:
            t_ms0 = s["a0"] - s["tp"]
            ok = {"closed": 0 < t_ms0 < 0.9 * s["life"], "limit": 0 < t_ms0 < 0.9 * s["life"], "low": s["M"] < 8.0, "pre": t_ms0 < -1.0e3,
                  "dead": t_ms0 > s["life"] + 100.0}[s["cls"]]
            assert ok, f"SET-UP: star {s['id']} ({s['cls']}) not as intended: table age {t_ms0:.4g} yr, lifetime {s['life']:.4g} yr"
    with h5py.File(run["snaps"][-1], "r") as F:
        t = float(F["Header"].attrs["Time"])
        m, rho = F["PartType0/Masses"][:].astype(float), F["PartType0/Density"][:].astype(float)
    rho_bar = m.sum() / BOX**3 * UM / UL**3
    rho_c = (m * rho).sum() / m.sum() * UM / UL**3

    def r_s(s):   # Stromgren radius [kpc] at the end of the run
        q = tab.q_ion(s["M"], s["a0"] + t * UT / YR - s["tp"])
        return (3.0 * q * M_P**2 / (4.0 * math.pi * ALPHA_B * X_H**2 * rho_c * rho_bar)) ** (1.0 / 3.0) / UL

    ra, rb = r_s(by["closed"]), r_s(by["limit"])
    lines = [tuple(int(x) for x in g.groups()[:6]) + (float(g.group(7)), float(g.group(8))) for g in re.finditer(REPORT, run["log"])]
    print(f"RESULT n_H {X_H * rho_bar / M_P:.4f} cm^-3, rho_c / rho_bar {rho_c / rho_bar:.5f}; R_S 25 Msun {ra:.5f} kpc, 40 Msun {rb:.5f} kpc, limit {LIMIT} kpc")
    for ln in lines:
        print(f"RESULT report: {ln[0]} sources, {ln[1]} passes, closed {ln[2]}, empty {ln[3]}, open at the limit {ln[4]}, out of passes {ln[5]}; "
              f"closed fronts {ln[6]:.6g} to {ln[7]:.6g} kpc = {ln[6] / ra - 1:+.4f} to {ln[7] / ra - 1:+.4f} of R_S")
    assert ra < LIMIT / (1 + 2 * TOL) and rb > 1.25 * LIMIT and ra < 0.45 * BOX, f"SET-UP: R_S {ra}, {rb} against the limit {LIMIT}"
    assert lines, "NO REPORT in the log"
    bad = [ln for ln in lines if ln[0] != 2]
    assert not bad, f"SOURCES: {[ln[0] for ln in bad]} instead of 2 (the two massive main-sequence stars)"
    bad = [ln for ln in lines if ln[2:6] != (12, 0, 12, 0)]
    assert not bad, f"DIRECTIONS: (closed, empty, open at the limit, out of passes) {[ln[2:6] for ln in bad]} instead of (12, 0, 12, 0)"
    bad = [ln[6:] for ln in lines if not (abs(ln[6] / ra - 1) <= TOL and abs(ln[7] / ra - 1) <= TOL)]
    assert not bad, f"FRONTS AGAINST THE STROMGREN RADIUS {ra:.5f} kpc: {bad}"


def test_limit_refused(run):
    """PhotoionMaxSearchRadius 0, one rank: exit status 1, the message once, no snapshot"""
    (TEST_DIR / "output_refused").mkdir(exist_ok=True)
    pfile = TEST_DIR / "output_refused" / "refused.params"
    par = (TEST_DIR / f"{TEST_NAME}.params").read_text()
    par = re.sub(r"(?m)^PhotoionMaxSearchRadius .*$", "PhotoionMaxSearchRadius            0", par)
    par = re.sub(r"(?m)^OutputDir .*$", "OutputDir                          output_refused", par)
    par = re.sub(r"(?m)^StellarTablesFile .*$", f"StellarTablesFile                  {run['tab_file']}", par)
    pfile.write_text(par)
    assert (TEST_DIR / "GIZMO").exists(), "RUN STOPPED: no binary"
    env = dict(os.environ, OMP_NUM_THREADS="1")
    r = subprocess.run(mpi_launch_command(1, 1) + ["./GIZMO", "output_refused/refused.params", "0"], cwd=TEST_DIR, env=env, capture_output=True, text=True, timeout=600)
    said = (r.stdout + r.stderr).count("PhotoionMaxSearchRadius must be positive")
    snaps = list((TEST_DIR / "output_refused").glob("snapshot_*"))
    print(f"RESULT refused: exit status {r.returncode}, message {said} time(s), snapshots {len(snaps)}")
    assert r.returncode == 1 and said == 1 and not snaps, f"NOT REFUSED: exit status {r.returncode}, message {said} time(s), snapshots {len(snaps)}"
