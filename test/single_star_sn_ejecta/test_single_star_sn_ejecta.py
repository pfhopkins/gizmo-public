"""single_star_sn_ejecta: the supernova of one single star (GALSF_RESOLVEDISM_STELLAR_TABLES with GALSF_FB_MECHANICAL).

One core-collapse star at a grid point of the stellar tables flies through a lattice of 8^3 gas cells of 1 Msun at rest, off
its centre. In the event run it dies half a step before the last step, so its supernova is the last step's; in the twin run it
dies three steps after the end. The final snapshots differ by the supernova alone (TimeBetSnapshot is 15 steps: an output
scheduled at TimeMax would be written before the last step's feedback and replace the one at the end of the run). Checked against the table file, read
here with h5py (ejecta of element k = the supernova table's plus the lifetime wind total, as a fraction of their sum plus
the remnant mass, times the star's mass at death; the rule of the table reader, src/galaxy_sf/stellar_evolution_tables.h):
the gas gains the ejecta mass and their metal mass (C to Zn), the star keeps the remnant mass, the total mass is
conserved, each cell gains the share m W(r/h) / sum of the ejecta mass (cubic spline, one kernel radius h fitted for all cells)
and with it the momentum of that mass at the star's velocity and no other (the default supernova is thermal), the gas gains
as heat 1e51 erg plus the kinetic energy lost in the mixing, 1/2 m dm/(m + dm) V^2 per cell, and
single_star_events.txt has one supernova row with these numbers.
Two more runs, in which nothing but MaxStellarTimestep limits the step below the length of the run: a star that dies after 5.5
steps of 15 yr must explode at the sixth, and a star past its death at the start must leave the run its two longest steps (a step is at most
half the run). The tables are installed with
scripts/get_stella_tables.sh; set STELLA_TABLES_PREFIX if they are not in its default place."""
from os import chdir, environ, getcwd
from pathlib import Path
import re
import sys

import h5py
import numpy as np
import pytest

from gizmo.test import (build_and_run_test, run_test, default_mpi_ranks, default_omp_threads, assert_final_time,
                        problem_output_dir)

TEST_NAME = "single_star_sn_ejecta"
TEST_DIR = Path(__file__).parent
REPO = TEST_DIR.parent.parent
REM_CCSN, E_SN = 2, 1.0e51
UNIT_ENERGY = 1.989e33 * 1.0e10                          # erg per code energy (Msun, km/s)
YR_PER_CODE_TIME = (3.085678e18 / 1.0e5) / 3.155e7       # SECONDS_PER_YEAR of src/declarations/constants.h
STEP = 2.5e-4 / 16                                       # MaxSizeTimestep 1.6e-5 on the power-of-two timeline of TimeMax 2.5e-4
ELEM_C = 2                                               # H, He, C, ... Zn: C to Zn are the metals
V_STAR = np.array([300.0, -200.0, 100.0])                # km/s: the mixing loss is then some 2 per cent of 1e51 erg


def tables_file():
    pin = re.search(r"^PIN=([0-9a-f]{40})", (REPO / "scripts" / "get_stella_tables.sh").read_text(), re.M).group(1)
    f = Path(environ.get("STELLA_TABLES_PREFIX", Path.home() / ".stella-tables" / pin[:7])) / "stellar_tables_unified.hdf5"
    if not f.is_file():
        pytest.fail(f"no stellar tables at {f}: install them with scripts/get_stella_tables.sh or set STELLA_TABLES_PREFIX")
    return f


def ccsn_star(tab):
    """a core-collapse grid star near 15 Msun at Z = 0.002: drawn mass, metallicity, death age [yr], element ejecta for its mass"""
    with h5py.File(tab, "r") as f:
        logZ, logM, rem = f["log_Z"][:], f["log_M_init"][:], f["remnant_type"][:]
        iz = int(np.argmin(np.abs(logZ - np.log10(0.002))))
        ok = np.nonzero(rem[iz] == REM_CCSN)[0]
        im = int(ok[np.argmin(np.abs(logM[ok] - np.log10(15.0)))])
        age = float(f["t_PMS"][iz, im]) + float(f["lifetime_yr"][iz, im])
        ej = np.maximum(f["elem_ej_SN_mass"][iz, im].astype(float), 0.0)
        mrem = max(float(f["remnant_mass"][iz, im]), 0.0)
    with h5py.File(tab.parent / "stellar_wind_cumulative.hdf5", "r") as f:
        ej = ej + np.maximum(f["elem_ej_wind_total"][iz, im].astype(float), 0.0)
    m = float(10.0 ** logM[im])
    return m, float(10.0 ** logZ[iz]), age, ej / (ej.sum() + mrem) * m


def final_gas_and_star(outdir):
    snap = sorted(Path(outdir).glob("snapshot_*.hdf5"))[-1]
    assert_final_time(str(snap), TEST_NAME)
    with h5py.File(snap, "r") as f:
        g, s = f["PartType0"], f["PartType4"]
        o = np.argsort(g["ParticleIDs"][:])
        gas = {k: g[k][:][o] for k in ("Coordinates", "Masses", "Velocities", "InternalEnergy", "Metallicity")}
        star = {k: s[k][:] for k in ("Coordinates", "Velocities", "Masses", "SingleStarEventBits")}
    if gas["Metallicity"].ndim > 1: gas["Metallicity"] = gas["Metallicity"][:, 0]
    return gas, star


def kernel_share_error(dm, m, r):
    """largest difference of a cell's share dm / sum(dm) from m W(r/h) / sum, for the one kernel radius h that fits best"""
    def err(h):
        u = r / h; w = m * np.where(u < 0.5, 1 + 6 * (u - 1) * u * u, np.where(u < 1, 2 * (1 - u) ** 3, 0.0))
        return float(np.abs(dm / dm.sum() - w / w.sum()).max())
    a, b = float(r[dm > 0].max()), float(r[dm == 0].min())            # the kernel edge lies between the last cell that gained mass and the next
    for _ in range(12):
        hs = np.linspace(a, b, 41); i = int(np.argmin([err(h) for h in hs])); a, b = hs[max(i - 1, 0)], hs[min(i + 1, 40)]
    return err(0.5 * (a + b)), 0.5 * (a + b)


def test_single_star_sn_ejecta():
    tab = tables_file()
    sys.path.insert(0, str(TEST_DIR))
    from make_single_star_sn_ejecta_ics import make_single_star_sn_ejecta_ics
    m, z, age, y = ccsn_star(tab)
    t_end = 16 * STEP
    make_single_star_sn_ejecta_ics(str(TEST_DIR / f"{TEST_NAME}_ics.hdf5"), m, z, t_end - 0.5 * STEP - age / YR_PER_CODE_TIME, V_STAR)
    make_single_star_sn_ejecta_ics(str(TEST_DIR / f"{TEST_NAME}_twin_ics.hdf5"), m, z, t_end + 3 * STEP - age / YR_PER_CODE_TIME, V_STAR)
    for tag, t_death in (("_cap", 5.5 * STEP), ("_dead", -1.0e3 / YR_PER_CODE_TIME)):
        make_single_star_sn_ejecta_ics(str(TEST_DIR / f"{TEST_NAME}{tag}_ics.hdf5"), m, z, t_death - age / YR_PER_CODE_TIME, V_STAR)
    over = {"StellarTablesFile": str(tab)}
    ranks, threads = default_mpi_ranks(), default_omp_threads()
    build_and_run_test(TEST_NAME, ranks, threads, params_name=f"{TEST_NAME}_twin", param_overrides=over)
    cwd = getcwd(); chdir(TEST_DIR)
    try:
        run_test(TEST_NAME, ranks, threads, param_overrides=over)   # the same build, the event run
        for tag in ("_cap", "_dead"):
            run_test(TEST_NAME, ranks, threads, param_overrides={**over, "InitCondFile": f"{TEST_NAME}{tag}_ics", "OutputDir": f"output_{TEST_NAME}{tag}", "MaxSizeTimestep": 1.1 * t_end,
                                                                 "MaxStellarTimestep": 1.05 * STEP * YR_PER_CODE_TIME}, log_suffix=tag)
    finally:
        chdir(cwd)
    ev, sev = final_gas_and_star(problem_output_dir(TEST_NAME))
    tw, stw = final_gas_and_star(problem_output_dir(TEST_NAME, f"{TEST_NAME}_twin"))
    assert np.array_equal(ev["Coordinates"], tw["Coordinates"]), "the gas moved differently in the two runs before the supernova"

    mej, mz = float(y.sum()), float(y[ELEM_C:].sum())
    dm = float((ev["Masses"] - tw["Masses"]).sum())
    dmz = float((ev["Masses"] * ev["Metallicity"] - tw["Masses"] * tw["Metallicity"]).sum())
    heat = float((ev["Masses"] * ev["InternalEnergy"] - tw["Masses"] * tw["InternalEnergy"]).sum()) * UNIT_ENERGY
    gain = ev["Masses"] - tw["Masses"]
    dp = ev["Masses"][:, None] * ev["Velocities"] - tw["Masses"][:, None] * tw["Velocities"]
    mix = 0.5 * float((tw["Masses"] * gain / ev["Masses"] * ((stw["Velocities"][0] - tw["Velocities"]) ** 2).sum(1)).sum()) * UNIT_ENERGY
    share, h = kernel_share_error(gain, tw["Masses"], np.sqrt(((tw["Coordinates"] - stw["Coordinates"][0]) ** 2).sum(1)))
    extra = float(np.abs(dp - gain[:, None] * stw["Velocities"][0]).max()) / (mej * float(np.sqrt((V_STAR ** 2).sum())))
    print(f"star {m:.4g} Msun, Z {z:.4g}: table ejecta {mej:.10g} Msun (metals {mz:.6g}), remnant {m - mej:.10g}; gas gained {dm:.10g} Msun "
          f"(metals {dmz:.6g}), star after {float(sev['Masses'][0]):.10g} (twin {float(stw['Masses'][0]):.10g}); heat {heat:.10e} erg, of it mixing loss {mix:.4e}; "
          f"{int((gain > 0).sum())} cells, largest difference of a share from the kernel's {share:.1e} (h = {h:.4f} pc), of a cell's momentum from dm V {extra:.1e} of M_ej V")
    # mass: the ejecta leave the star and arrive in the gas; wrong if the ejecta were not the table's for the mass at death
    assert abs(dm - mej) <= 1e-10 * mej, f"gas gained {dm} Msun, table ejecta {mej}"
    assert abs(float(sev["Masses"][0]) - (m - mej)) <= 1e-10 * m, f"star after the supernova {float(sev['Masses'][0])} Msun, table remnant {m - mej}"
    assert float(stw["Masses"][0]) == m, "the twin's star lost mass"
    assert abs(dm + float(sev["Masses"][0]) - m) <= 1e-12 * m, "gas plus star mass is not conserved"
    assert abs(dmz - mz) <= 1e-8 * mz, f"gas gained {dmz} Msun of metals, table ejecta carry {mz}"
    # shares: cell mass times the star's own kernel
    assert share <= 1e-7, f"a cell's share of the ejecta differs from m W(r/h) / sum by {share}"
    # momentum: a cell gains that of its ejecta at the star's velocity, no radial momentum; the star keeps its velocity
    assert extra <= 1e-10, f"a cell's momentum differs from dm V by {extra} of M_ej V"
    assert np.abs(sev["Velocities"][0] - stw["Velocities"][0]).max() <= 1e-10 * np.abs(V_STAR).max(), "the supernova changed the star's velocity"
    # energy: 1e51 erg and the mixing loss, all of it heat
    assert mix > 1e-4 * E_SN and abs(heat - E_SN - mix) <= 1e-8 * E_SN, f"heat given to the gas {heat:.10e} erg, not 1e51 plus the mixing loss {mix:.6e}"
    # the star's state and its row
    assert int(sev["SingleStarEventBits"][0]) == 1 and int(stw["SingleStarEventBits"][0]) == 0, "SingleStarEventBits: supernova done 1, twin alive 0"
    rows = [ln.split() for ln in (Path(problem_output_dir(TEST_NAME)) / "single_star_events.txt").read_text().split("\n") if ln.strip() and not ln.startswith("#")]
    assert len(rows) == 1, f"single_star_events.txt: {len(rows)} rows, one supernova expected"
    r = rows[0]
    assert abs(float(r[0]) - t_end) <= 1e-12 and int(r[1]) == 1001 and int(r[4]) == 1 and int(r[5]) == REM_CCSN, f"row {r}"
    assert abs(float(r[8]) - mej) <= 1e-10 * mej and abs(float(r[9]) - (m - mej)) <= 1e-10 * m and float(r[10]) == E_SN, f"row {r}"
    twin_rows = [ln for ln in (Path(problem_output_dir(TEST_NAME, f"{TEST_NAME}_twin")) / "single_star_events.txt").read_text().split("\n") if ln.strip() and not ln.startswith("#")]
    assert not twin_rows, f"the twin's star has rows: {twin_rows}"

    # MaxStellarTimestep: caps the step of a living star and not that of a dead one
    cap, dead = ([ln.split() for ln in (Path(problem_output_dir(TEST_NAME, f"{TEST_NAME}{tag}")) / "single_star_events.txt").read_text().split("\n") if ln.strip() and not ln.startswith("#")] for tag in ("_cap", "_dead"))
    times = [float(t) for t in re.findall(r"^Sync-Point \d+, Time: ([^,\s]+),", (TEST_DIR / f"test_{TEST_NAME}_dead.out").read_text(), re.M)]
    print(f"MaxStellarTimestep {1.05 * STEP * YR_PER_CODE_TIME:.4g} yr: death after 5.5 steps, supernova at step {float(cap[0][0]) / STEP if cap else None}; run with the dead star: sync points at steps {[t / STEP for t in times]}")
    assert len(cap) == 1 and int(cap[0][4]) == 1 and abs(float(cap[0][0]) - 6 * STEP) <= 1e-12, f"a capped star that dies after 5.5 steps explodes at step 6, rows {cap}"
    assert len(dead) == 1 and int(dead[0][4]) == 3 and len(times) == 3 and abs(times[1] - 0.5 * t_end) <= 1e-12 and abs(times[2] - t_end) <= 1e-12, f"a dead star must not limit the step: rows {dead}, sync points {times}"
