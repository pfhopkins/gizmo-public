"""single_star_winds: stellar winds of one single star (GALSF_RESOLVEDISM_WINDS).

A star between two masses of the stellar tables sits at rest off the centre of a lattice of 8^3 gas cells of 1 Msun at rest. The
expected wind is computed here from the table files with h5py: the two grid stars of the neighbouring masses are read at the same
fraction of their lifetime as the star, linearly in log age between the grid ages and up to the table's total wind at the end of
life, and interpolated linearly in log mass.
One delivery: the star is in mid-life and its initial mass is its birth mass less its wind up to the last step but one, so it owes
wind in the last step alone; in a twin run the same star is marked dead (SingleStarEventBits 1), so it has no wind, and the final
snapshots differ by one delivery. The gas gains the wind mass of the step; its metal share is that of the wind since the star's last
delivery (SingleStarLastWindLogAge of the initial conditions); the kicks add up to dM x the wind speed in length and, with the star,
to zero as vectors; kinetic energy plus heat of the gas grow by 1/2 dM v^2.
Death: a star on its track ends its life half-way through the run. Its last wind leaves first and its supernova follows one step
later: the mass at death is the birth mass less the table's whole wind, and neither ejecta nor remnant hold any wind.
The tables are installed with scripts/get_stella_tables.sh; set STELLA_TABLES_PREFIX if they are not in its default place."""
from os import chdir, environ, getcwd
from pathlib import Path
import re
import sys

import h5py
import numpy as np
import pytest

from gizmo.test import (build_and_run_test, run_test, default_mpi_ranks, default_omp_threads, assert_final_time,
                        problem_output_dir)

TEST_NAME = "single_star_winds"
TEST_DIR = Path(__file__).parent
REPO = TEST_DIR.parent.parent
YR_PER_CODE_TIME = (3.085678e18 / 1.0e5) / 3.155e7       # SECONDS_PER_YEAR of src/declarations/constants.h
STEP = 2.5e-4 / 16                                       # MaxSizeTimestep 1.6e-5 on the power-of-two timeline of TimeMax 2.5e-4: 15 yr
STEP_YR = STEP * YR_PER_CODE_TIME
T_END = 16 * STEP
ELEM_C = 2                                               # H, He, C, ... Zn: C to Zn are the metals
REM_CCSN = 2


def tables_file():
    pin = re.search(r"^PIN=([0-9a-f]{40})", (REPO / "scripts" / "get_stella_tables.sh").read_text(), re.M).group(1)
    f = Path(environ.get("STELLA_TABLES_PREFIX", Path.home() / ".stella-tables" / pin[:7])) / "stellar_tables_unified.hdf5"
    if not f.is_file():
        pytest.fail(f"no stellar tables at {f}: install them with scripts/get_stella_tables.sh or set STELLA_TABLES_PREFIX")
    return f


class Star:
    """a star at log M = 0.6 of the grid mass nearest to m_near + 0.4 of the next, at the grid metallicity nearest to 0.006"""
    W = (0.6, 0.4)

    def __init__(self, tab, m_near):
        with h5py.File(tab, "r") as f, h5py.File(tab.parent / "stellar_wind_cumulative.hdf5", "r") as w:
            self.la = f["log_age_yr"][:]; logM = f["log_M_init"][:]
            iz, im = int(np.argmin(np.abs(f["log_Z"][:] - np.log10(0.006)))), int(np.argmin(np.abs(logM - np.log10(m_near))))
            g = [(iz, im), (iz, im + 1)]
            get = lambda h, key: [np.asarray(h[key][a, b], dtype=float) for a, b in g]
            life, tpms, self.rem, self.mrem = get(f, "lifetime_yr"), get(f, "t_PMS"), get(f, "remnant_type"), get(f, "remnant_mass")
            self.v, self.sn, self.cum, self.tot = get(f, "v_wind"), get(f, "elem_ej_SN_mass"), get(w, "elem_ej_wind_cumulative"), get(w, "elem_ej_wind_total")
            self.z = float(10.0 ** f["log_Z"][iz])
        self.m = float(10.0 ** self.mix(logM[im], logM[im + 1])); self.grid_life = life
        self.life, self.tpms = float(self.mix(*life)), float(self.mix(*tpms))

    def mix(self, a, b): return self.W[0] * a + self.W[1] * b

    def wind(self, t):
        """element masses [Msun] returned t [yr] after the pre-main sequence"""
        out = []
        for life, cum, tot in zip(self.grid_life, self.cum, self.tot):
            alive = self.la < np.log10(life); x, y = np.append(self.la[alive], np.log10(life)), np.vstack([cum[alive], tot])
            out.append(np.array([np.interp(np.log10(t * life / self.life), x, y[:, k]) for k in range(y.shape[1])]))
        return self.mix(*out)

    def speed(self, t): return float(self.mix(*[np.interp(np.log10(t * life / self.life), self.la, v) for life, v in zip(self.grid_life, self.v)]))

    def death_ejecta(self, m_death):
        """supernova ejecta [Msun] of a star that has returned its winds: the supernova table's as a fraction of their sum plus the remnant"""
        return m_death * self.mix(*[np.maximum(e, 0.0) / (np.maximum(e, 0.0).sum() + r) for e, r in zip(self.sn, self.mrem)])


def final_gas_and_star(outdir):
    snap = sorted(Path(outdir).glob("snapshot_*.hdf5"))[-1]
    assert_final_time(str(snap), TEST_NAME)
    with h5py.File(snap, "r") as f:
        g, s = f["PartType0"], f["PartType4"]
        o = np.argsort(g["ParticleIDs"][:])
        gas = {k: g[k][:][o] for k in ("Coordinates", "Masses", "Velocities", "InternalEnergy", "Metallicity")}
        star = {k: s[k][:] for k in ("Masses", "Velocities", "SingleStarBirthMass", "SingleStarLastWindLogAge", "SingleStarEventBits")}
    if gas["Metallicity"].ndim > 1: gas["Metallicity"] = gas["Metallicity"][:, 0]
    return gas, star


def check_delivery(star, t, t_last, before, mej, ev, sev, tw, stw):
    """the final snapshots of the event run and its twin differ by the wind of the last step"""
    assert np.array_equal(ev["Coordinates"], tw["Coordinates"]), "the gas moved differently in the two runs before the delivery"
    y, v_w = star.wind(t) - star.wind(t_last), star.speed(t)
    assert y.min() >= 0 and y.sum() > mej > 1e-6, f"set-up: wind of the interval {y.sum()}, of the step {mej} Msun"
    mz = float(y[ELEM_C:].sum() / y.sum()) * mej
    dm = float((ev["Masses"] - tw["Masses"]).sum())
    dmz = float((ev["Masses"] * ev["Metallicity"] - tw["Masses"] * tw["Metallicity"]).sum())
    dp = ev["Masses"][:, None] * ev["Velocities"] - tw["Masses"][:, None] * tw["Velocities"]
    kick = dp - (ev["Masses"] - tw["Masses"])[:, None] * stw["Velocities"][0]     # less the momentum the mass brings from the star's own motion
    p_ej = mej * v_w
    p_abs = float(np.sqrt((kick ** 2).sum(1)).sum())
    p_net = float(np.abs(dp.sum(0) + sev["Masses"][0] * sev["Velocities"][0] - stw["Masses"][0] * stw["Velocities"][0]).max())
    heat = float((ev["Masses"] * ev["InternalEnergy"] - tw["Masses"] * tw["InternalEnergy"]).sum())
    kin = 0.5 * float((ev["Masses"] * (ev["Velocities"] ** 2).sum(1) - tw["Masses"] * (tw["Velocities"] ** 2).sum(1)).sum())
    e_ej = 0.5 * mej * v_w ** 2
    print(f"star {star.m:.4g} Msun, Z {star.z:.4g}, {before:.6g} Msun of wind returned before: wind of the step {mej:.8g} Msun (metals {mz:.6g}) at {v_w:.6g} km/s; gas gained {dm:.8g} Msun "
          f"(metals {dmz:.6g}), star after {float(sev['Masses'][0]):.12g}; sum of the kicks {p_abs:.8g} of {p_ej:.8g} Msun km/s, net with the star {p_net:.2e}; "
          f"kinetic {kin:.8g} + heat {heat:.8g} of {e_ej:.8g} Msun (km/s)^2")
    # mass: the table's wind of the step leaves the star and arrives in the gas
    assert float(stw["Masses"][0]) == star.m - before, "the twin's star lost mass"
    assert abs(dm - mej) <= 1e-6 * mej, f"gas gained {dm} Msun, table wind {mej}"
    assert abs(dm + float(sev["Masses"][0]) - float(stw["Masses"][0])) <= 1e-12 * star.m, "gas plus star mass is not conserved"
    assert abs(dmz - mz) <= 1e-6 * mz, f"gas gained {dmz} Msun of metals, the table's wind carries {mz}"
    # momentum: all of dM v reaches the gas, balanced over the directions
    assert abs(p_abs - p_ej) <= 1e-6 * p_ej, f"the kicks of the cells add up to {p_abs} Msun km/s, the wind carries {p_ej}"
    assert p_net <= 1e-6 * p_ej, f"net momentum of gas and star changed by {p_net} Msun km/s"
    # energy: what the cells do not gain as kinetic energy is heat
    assert kin > 0 and heat > 0 and abs(kin + heat - e_ej) <= 1e-6 * e_ej, f"kinetic {kin} + heat {heat}, the wind carries {e_ej} Msun (km/s)^2"
    # the star's record: the wind is returned up to now
    assert float(sev["SingleStarBirthMass"][0]) == star.m and abs(10.0 ** (float(sev["SingleStarLastWindLogAge"][0]) - np.log10(t)) - 1) <= 1e-9, "wind age of the star after the delivery"


def check_death(star, t0, gas, s, m0, z0, outdir):
    """the end of life half a step before step 9: the last wind leaves at step 9, the supernova follows at step 10; m0, z0: the mass
    and the metals of the gas at the start [Msun] (not the number of cells at the end: a cell that gained more than twice its mass is split)"""
    total, since = float(star.wind(star.life).sum()), star.wind(star.life) - star.wind(t0)
    m_death = star.m - total; y = star.death_ejecta(m_death); mej = float(y.sum())
    last = total - float(star.wind(star.life - 0.5 * STEP_YR).sum())
    assert star.rem[0] == star.rem[1] == REM_CCSN and last > 2e-6 and total > 0.1, f"set-up: remnant types {star.rem}, last wind {last}, lifetime wind {total} Msun"
    rows = [ln.split() for ln in (Path(outdir) / "single_star_events.txt").read_text().split("\n") if ln.strip() and not ln.startswith("#")]
    gained = float(gas["Masses"].sum()) - m0
    gained_z = float((gas["Masses"] * gas["Metallicity"]).sum())
    print(f"death of {star.m:.4g} Msun: lifetime wind {total:.10g} Msun, of it {last:.3g} in the last half step; rows {rows}; expected mass at death {m_death:.12g}, ejecta {mej:.12g}; gas gained {gained:.12g} Msun")
    assert len(rows) == 1 and int(rows[0][4]) == 1, f"one supernova expected, rows {rows}"
    r = [float(x) for x in rows[0]]
    assert abs(r[7] - m_death) <= 1e-9, f"mass at death {r[7]} Msun, birth mass less the table's lifetime wind {m_death}"
    assert abs(r[0] - 10 * STEP) <= 1e-12, f"supernova at step {r[0] / STEP}, expected at step 10, after the last wind"
    assert abs(r[8] - mej) <= 1e-9 and abs(r[9] - (m_death - mej)) <= 1e-9, f"ejecta {r[8]} and remnant {r[9]} Msun, tables without wind {mej} and {m_death - mej}"
    assert abs(gained - float(since.sum()) - mej) <= 1e-9 and abs(float(s["Masses"][0]) - (m_death - mej)) <= 1e-9, f"gas gained {gained} Msun, wind {since.sum()} plus ejecta {mej}"
    mz = float((since + y)[ELEM_C:].sum())
    assert abs(gained_z - z0 - mz) <= 1e-7 * mz, f"gas gained {gained_z - z0} Msun of metals, wind and ejecta carry {mz}"
    assert int(s["SingleStarEventBits"][0]) == 1 and float(s["SingleStarBirthMass"][0]) == star.m, "state of the star after its death"


def test_single_star_winds():
    tab = tables_file()
    sys.path.insert(0, str(TEST_DIR))
    from make_single_star_winds_ics import make_single_star_winds_ics
    mid, old = Star(tab, 40.0), Star(tab, 18.0)
    t, t_last = 0.5 * mid.life, 0.3 * mid.life                                    # [yr] after the pre-main sequence: now, and the last delivery of the initial conditions
    before = float(mid.wind(t - STEP_YR).sum()); t_form = T_END - (mid.tpms + t) / YR_PER_CODE_TIME
    t0 = old.life - 8.5 * STEP_YR                                                 # the second star at the start of its run
    for tag, args in (("", (mid.m, mid.z, t_form, mid.m - before, np.log10(t_last), 0)), ("_twin", (mid.m, mid.z, t_form, mid.m - before, np.log10(t_last), 1)),
                      ("_death", (old.m, old.z, -(old.tpms + t0) / YR_PER_CODE_TIME, old.m - float(old.wind(t0).sum()), np.log10(t0), 0))):
        make_single_star_winds_ics(str(TEST_DIR / f"{TEST_NAME}{tag}_ics.hdf5"), *args)
    over = {"StellarTablesFile": str(tab)}
    ranks, threads = default_mpi_ranks(), default_omp_threads()
    build_and_run_test(TEST_NAME, ranks, threads, params_name=f"{TEST_NAME}_twin", param_overrides=over)
    cwd = getcwd(); chdir(TEST_DIR)
    try:                                                                          # the same build, the event run and the death
        run_test(TEST_NAME, ranks, threads, param_overrides=over)
        run_test(TEST_NAME, ranks, threads, param_overrides={**over, "InitCondFile": f"{TEST_NAME}_death_ics", "OutputDir": f"output_{TEST_NAME}_death"})
    finally:
        chdir(cwd)
    out, twin, death = (problem_output_dir(TEST_NAME, *a) for a in ((), (f"{TEST_NAME}_twin",), (f"{TEST_NAME}_death",)))
    quiet = final_gas_and_star(twin)
    m0, z0 = float(quiet[0]["Masses"].sum()), float((quiet[0]["Masses"] * quiet[0]["Metallicity"]).sum())   # the twin's gas gains nothing
    check_death(old, t0, *final_gas_and_star(death), m0, z0, death)
    check_delivery(mid, t, t_last, before, float(mid.wind(t).sum()) - before, *final_gas_and_star(out), *quiet)
