"""stella_star_light: single stars (GALSF_RESOLVEDISM) shine with the band luminosities of the stellar tables (GALSF_RESOLVEDISM_STELLAR_TABLES).

Four main-sequence stars (1.2 to 61 Msun, metallicities and ages between the table's grid points), one star before its main sequence, one
after its death and one Type-4 particle without a single-star record sit in a periodic box of 8^3 gas cells at n_H ~ 1e-9 cm^-3, metal free,
hydro frozen, M1 radiation with eight bins (four ionising bins, photoelectric, Lyman-Werner, NUV, optical/NIR). At that density the gas
absorbs a fraction < 1e-6 of the photons in the run, so the photon energy in the box grows by what the stars emit. Checked, between the
snapshots at 49 and 98 yr (an interval in which a constant lag of the injection by whole steps cancels):
- every non-ionising bin gains (c_red / c) x the time integral of the summed table luminosity of that band (log_L_OPT_NIR, log_L_NUV,
  log_L_FUV_M1, log_L_LW), from the stars that are on their main sequence only;
- the ionising bins carry the table's photon rates: H0 photons (energy / the bin's mean photon energy) = (c_red / c) x integral of
  log_Q_ion_H0, He0 = log_Q_ion_He0, He1 + He2 = log_Q_He1, split between He1 and He2 as their band energies over their mean photon energies.
The reference reads the HDF5 tables here (linear in log mass, log metallicity and log age, dead corners left out); the mean photon energies
are the number-weighted means of a 4e4 K blackbody over 13.6-24.6, 24.6-54.4, 54.4-70 and 70-500 eV. Tolerance 1e-4 per bin: field
stored in single precision over ~500 steps (<= 3e-5), absorption (< 1e-6), table values held in single precision (~1e-6).
Tables: STELLA_TABLES_FILE, or the install of scripts/get_stella_tables.sh (pinned commit), which the test runs when none is found."""
import math
import os
import re
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pytest

from gizmo.test import build_and_run_test, default_mpi_ranks, default_omp_threads

TEST_NAME = "stella_star_light"
TEST_DIR = Path(__file__).parent
OUT = TEST_DIR / "output"
TOL = 1.0e-4
RSOL = 0.01                                                    # RT_SPEEDOFLIGHT_REDUCTION in Config.sh
UL, UM, UV = 3.085678e21, 1.989e43, 1.0e5                      # units of the parameter file (HubbleParam 1)
UT = UL / UV; UE = UM * UV * UV; YR = 3.155e7                  # s, erg; seconds per year as in GIZMO's constants.h
EV, KB = 1.60217733e-12, 1.38066e-16
BINS = ["H0", "He0", "He1", "He2", "PHOTOELECTRIC", "LYMAN_WERNER", "NUV", "OPTICAL_NIR"]   # order of the bins in PhotonEnergy for this Config
BANDS = {"PHOTOELECTRIC": "log_L_FUV_M1", "LYMAN_WERNER": "log_L_LW", "NUV": "log_L_NUV", "OPTICAL_NIR": "log_L_OPT_NIR"}
ION_EDGES = {"H0": (13.6, 24.6), "He0": (24.6, 54.4), "He1": (54.4, 70.0), "He2": (70.0, 500.0)}
COLS = list(BANDS.values()) + ["log_Q_ion_H0", "log_Q_ion_He0", "log_Q_He1", "log_L_ion_He1", "log_L_ion_He2"]
# (id, drawn mass [Msun], birth metallicity, class, table age at t = 0 [yr] or the rule for it)
STARS = [(1001, 61.0, 0.0185, "on", 6.0e5), (1002, 28.9, 0.0123, "on", 1.3e6), (1003, 13.7, 0.0071, "on", 3.1e6), (1004, 1.2, 0.014, "on", 1.0e9),
         (1005, 40.0, 0.01, "pre", "half of t_PMS before"), (1006, 35.0, 0.01, "dead", "1e5 yr after its lifetime"), (999, 0.0, 0.0, "none", None)]


def mean_photon_energy_eV(e0, e1, t_eff=4.0e4, n=10000):
    e = e0 + np.arange(n) * (e1 - e0) / (n - 1)
    i_nu = e ** 3 / np.expm1(e * EV / (KB * t_eff))
    return float(np.sum(i_nu) / np.sum(i_nu / e))


def bracket(grid, v):
    if v <= grid[0]:
        return 0, 0.0
    if v >= grid[-1]:
        return len(grid) - 2, 1.0
    i = int(np.searchsorted(grid, v, side="right")) - 1
    return i, float((v - grid[i]) / (grid[i + 1] - grid[i]))


class Table:
    def __init__(self, path):
        with h5py.File(path, "r") as F:
            self.logZ, self.logM, self.logA = (F[k][:].astype(float) for k in ("log_Z", "log_M_init", "log_age_yr"))
            self.life, self.tpms = F["lifetime_yr"][:].astype(float), F["t_PMS"][:].astype(float)
            self.col = {k: F[k][:].astype(np.float32) for k in COLS}   # GIZMO holds these columns in single precision

    def two_d(self, arr, M, Z):
        iz, fz = bracket(self.logZ, math.log10(Z)); im, fm = bracket(self.logM, math.log10(M))
        return float((1 - fz) * (1 - fm) * arr[iz, im] + (1 - fz) * fm * arr[iz, im + 1] + fz * (1 - fm) * arr[iz + 1, im] + fz * fm * arr[iz + 1, im + 1])

    def value(self, name, M, Z, age):
        """10^(column) at table age `age` [yr] (since the start of the main sequence); corners marked dead (-99) are left out; 0 if all are"""
        iz, fz = bracket(self.logZ, math.log10(Z)); im, fm = bracket(self.logM, math.log10(M)); ia, fa = bracket(self.logA, math.log10(age))
        vs = ws = 0.0
        for dz, wz in ((0, 1 - fz), (1, fz)):
            for dm, wm in ((0, 1 - fm), (1, fm)):
                for da, wa in ((0, 1 - fa), (1, fa)):
                    v = float(self.col[name][iz + dz, im + dm, ia + da])
                    if v > -90.0:
                        vs += wz * wm * wa * v; ws += wz * wm * wa
        return 10.0 ** (vs / ws) if ws > 0 and vs / ws > -90.0 else 0.0


def bin_rates(tab, nu, M, Z, age):
    """what each bin should receive from one star [erg/s], before the reduced speed of light"""
    v = {c: tab.value(c, M, Z, age) for c in COLS}
    r = {b: v[c] for b, c in BANDS.items()}
    r["H0"] = v["log_Q_ion_H0"] * nu["H0"] * EV
    r["He0"] = v["log_Q_ion_He0"] * nu["He0"] * EV
    n1, n2 = v["log_L_ion_He1"] / nu["He1"], v["log_L_ion_He2"] / nu["He2"]
    f1 = n1 / (n1 + n2) if n1 + n2 > 0 else 1.0
    r["He1"], r["He2"] = v["log_Q_He1"] * f1 * nu["He1"] * EV, v["log_Q_He1"] * (1 - f1) * nu["He2"] * EV
    return r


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
    tab_file = tables_file()
    tab = Table(tab_file)
    stars = []
    for sid, M, Z, cls, a0 in STARS:
        s = dict(id=sid, M=M, Z=Z, cls=cls)
        if M > 0:
            s["tp"], s["life"] = tab.two_d(tab.tpms, M, Z), tab.two_d(tab.life, M, Z)
            s["a0"] = {"pre": -0.5 * s["tp"], "dead": s["life"] + 1.0e5}.get(cls, a0)
            assert cls != "on" or 0 < s["a0"] < 0.9 * s["life"], f"SET-UP: star {sid} not well inside its main sequence"
            s["tform"] = -(s["tp"] + s["a0"]) / (UT / YR)
        else:
            s["tform"] = -1.0e-3
        stars.append(s)
    from make_stella_star_light_ics import make_stella_star_light_ics
    make_stella_star_light_ics(str(TEST_DIR / f"{TEST_NAME}_ics.hdf5"), stars)
    try:
        build_and_run_test(TEST_NAME, default_mpi_ranks(), default_omp_threads(), param_overrides={"StellarTablesFile": str(tab_file.resolve())})
        err = None
    except Exception as e:   # a failed build or a stopped run
        err = f"{type(e).__name__}: {e}"
    return dict(err=err, tab=tab, stars=stars, snaps=sorted(OUT.glob("snapshot_*.hdf5")))


def test_run_finished(run):
    assert run["err"] is None, f"RUN STOPPED: {run['err'][-3000:]}"
    assert len(run["snaps"]) == 3, f"RUN STOPPED: {len(run['snaps'])} snapshots"


def field(snap):
    """time and the photon energy of each bin summed over the box [erg]"""
    with h5py.File(snap, "r") as F:
        e = F["PartType0/PhotonEnergy"][:]
        assert e.shape[1] == len(BINS), f"SET-UP: {e.shape[1]} bins in the snapshot"
        return float(F["Header"].attrs["Time"]), [math.fsum(e[:, k]) * UE for k in range(len(BINS))]


def test_bands_from_tables(run):
    test_run_finished(run)
    tab, nu = run["tab"], {b: mean_photon_energy_eV(*ION_EDGES[b]) for b in ION_EDGES}
    (t0, e0), (t1, e1), (t2, e2) = (field(s) for s in run["snaps"])
    ages = np.linspace(t1, t2, 9)
    ref, dark = np.zeros(len(BINS)), np.zeros(len(BINS))
    for s in run["stars"]:
        if s["M"] <= 0:
            continue
        if s["cls"] == "on":   # Simpson's rule over the interval, at each star's table age
            r = [bin_rates(tab, nu, s["M"], s["Z"], (t - s["tform"]) * UT / YR - s["tp"]) for t in ages]
            w = np.array([1, 4, 2, 4, 2, 4, 2, 4, 1]) * (t2 - t1) * UT / 24.0
            ref += RSOL * np.array([sum(wi * ri[b] for wi, ri in zip(w, r)) for b in BINS])
        else:                  # what it would add if it shone at the nearest main-sequence age
            age = 10.0 ** tab.logA[0] if s["cls"] == "pre" else 0.99 * s["life"]
            r = bin_rates(tab, nu, s["M"], s["Z"], age)
            dark += RSOL * np.array([r[b] for b in BINS]) * (t2 - t1) * UT
    got = np.array(e2) - np.array(e1)
    first = np.array(e1) - np.array(e0)
    rel = got / ref - 1
    for k, b in enumerate(BINS):
        unit = f"photons {got[k] / (nu[b] * EV):.6e} vs {ref[k] / (nu[b] * EV):.6e}" if b in nu else f"erg {got[k]:.6e} vs {ref[k]:.6e}"
        print(f"RESULT {b}: {unit}, relative difference {rel[k]:+.2e}; first half {first[k] / ref[k] - 1:+.2e}; dark stars would add {dark[k] / ref[k]:.2e}")
    assert np.all(ref > 0), f"SET-UP: a bin with no reference light: {dict(zip(BINS, ref))}"
    assert np.all(dark > 100 * TOL * ref), "SET-UP: the dark stars would not change the result measurably"
    bad = [b for k, b in enumerate(BINS) if not abs(rel[k]) <= TOL]
    assert not bad, "BAND MISMATCH in bins " + " ".join(f"{b} ({rel[BINS.index(b)]:+.3g})" for b in bad)
