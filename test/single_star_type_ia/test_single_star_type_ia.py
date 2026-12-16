"""single_star_type_ia: Type Ia supernovae of single white dwarfs (GALSF_RESOLVEDISM_TYPE_IA).

96000 white dwarfs of 0.6 Msun sit in a lattice of 8^3 gas cells at rest and make two steps of 17.6 Myr. They are 37 Myr old after
the first and 55 Myr after the second, so every event falls in the last step (the delay-time distribution begins at 40 Myr). In the
twin run they are 18 Myr younger, 37 Myr at the end, and none may explode. Checked against the table file, read here with h5py: the number of events is the
sum of the probabilities N / ln(13.7 Gyr / 40 Myr) dt / t M_drawn / f_dead(t, Z), with f_dead from an integral over the IMF made here; the
gas gains the dwarfs' mass, the metals of the table's ejecta (the dwarf, plus gas that turns into ejecta in place) and 1e51 erg per event.
Then the first dwarf that exploded is run alone, in cells of 1 Msun and in cells so light that some turn into ejecta as a whole: it must
explode again at the same time, and every cell must hold the metals of its share. Last, a longer run of four steps with dwarfs and stars of
7 Msun that die as AGB stars during it: no star explodes twice, stars that became dwarfs in the run explode too, and the dwarfs of the
initial conditions explode at the rate of each step. The tables are installed with
scripts/get_stella_tables.sh; set STELLA_TABLES_PREFIX if they are not in its default place."""
from os import chdir, environ, getcwd
from pathlib import Path
from shutil import rmtree
import re
import sys

import h5py
import numpy as np
import pytest

from gizmo.test import build_and_run_test, run_test, default_mpi_ranks, default_omp_threads, assert_final_time

TEST_NAME = "single_star_type_ia"
TEST_DIR = Path(__file__).parent
REPO = TEST_DIR.parent.parent
REM_WD, N_IA, T_MIN, T_MAX, E_IA = 0, 1.664e-3, 0.04e9, 13.7e9, 1.0e51   # per Msun formed, yr, yr, erg
UNIT_ENERGY = 1.989e33 * 1.0e10                          # erg per code energy (Msun, km/s)
YR_PER_CODE_TIME = (3.085678e21 / 1.0e5) / 3.155e7       # SECONDS_PER_YEAR of src/declarations/constants.h
T_END, STEP = 0.036, 0.018                               # MaxSizeTimestep 0.02 on the power-of-two timeline of TimeMax
AGE_END, YOUNGER = 55.0e6, 18.0e6                        # yr
N_DWARFS, M_DWARF, ID0 = 96000, 0.6, 1001
N_LONG_DWARFS, N_LONG_STARS, ID_LONG_DWARFS, ID_LONG_STARS = 4000, 2000, 500001, 600001   # the long run
IMF_MIN, IMF_MAX = 0.08, 350.0


def tables_file():
    pin = re.search(r"^PIN=([0-9a-f]{40})", (REPO / "scripts" / "get_stella_tables.sh").read_text(), re.M).group(1)
    f = Path(environ.get("STELLA_TABLES_PREFIX", Path.home() / ".stella-tables" / pin[:7])) / "stellar_tables_unified.hdf5"
    if not f.is_file():
        pytest.fail(f"no stellar tables at {f}: install them with scripts/get_stella_tables.sh or set STELLA_TABLES_PREFIX")
    return f


def table_values(tab, t):
    """at the grid metallicity next to 0.002: Z, the two heaviest white-dwarf progenitors of the grid, the Type Ia ejecta [Msun], f_dead(t)"""
    with h5py.File(tab, "r") as f:
        iz = int(np.argmin(np.abs(f["log_Z"][:] - np.log10(0.002))))
        z, logm, rem = 10.0 ** float(f["log_Z"][iz]), f["log_M_init"][:], f["remnant_type"][iz]
        death, y = f["t_PMS"][iz] + f["lifetime_yr"][iz], np.maximum(f["type_ia_yields"][iz], 0.0)
    assert y[:2].sum() == 0, "the table's Type Ia ejecta hold H or He: the metals below are not all of them"
    edge = np.linspace(np.log10(IMF_MIN), np.log10(IMF_MAX), 400001)
    lm = 0.5 * (edge[1:] + edge[:-1]); m = 10.0 ** lm
    w = np.where(m < 0.5, 2.0 * m ** -0.3, m ** -1.3) * m    # mass per log m of the Kroupa IMF
    i = np.clip(np.searchsorted(logm, lm, side="right") - 1, 0, len(logm) - 2)
    x = np.clip((lm - logm[i]) / (logm[i + 1] - logm[i]), 0.0, 1.0)
    dwarf = rem[np.where(x > 0.5, i + 1, i)] == REM_WD
    dead = (1 - x) * death[i] + x * death[i + 1] <= t
    return z, 10.0 ** logm[np.nonzero(rem == REM_WD)[0][-2:]], float(y.sum()), float(w[np.logical_and(dwarf, dead)].sum() / w.sum())


def snapshot(outdir, which):
    snap = sorted(Path(outdir).glob("snapshot_*.hdf5"))[which]
    if which == -1: assert_final_time(str(snap), TEST_NAME)
    with h5py.File(snap, "r") as f:
        g = f["PartType0"]
        o = np.argsort(g["ParticleIDs"][:])
        r = {k: g[k][:][o] for k in ("Masses", "InternalEnergy", "Metallicity")}
        r["stars"] = float(f["PartType4/Masses"][:].sum()) if "PartType4" in f else 0.0
    if r["Metallicity"].ndim > 1: r["Metallicity"] = r["Metallicity"][:, 0]
    return r


def event_rows(outdir):
    return [ln.split() for ln in (Path(outdir) / "single_star_events.txt").read_text().split("\n") if ln.strip() and not ln.startswith("#")]


def test_single_star_type_ia():
    tab = tables_file()
    sys.path.insert(0, str(TEST_DIR))
    from make_single_star_type_ia_ics import make_single_star_type_ia_ics, dwarf_positions
    z, nodes, m_tab, f_dead = table_values(tab, AGE_END)
    ids, pos, drawn = np.arange(ID0, ID0 + N_DWARFS), dwarf_positions(N_DWARFS), nodes[np.arange(N_DWARFS) % 2]
    t_form = T_END - AGE_END / YR_PER_CODE_TIME
    ranks, threads = default_mpi_ranks(), default_omp_threads()

    def ics(tag, m_cell, sel, t):
        make_single_star_type_ia_ics(str(TEST_DIR / f"{TEST_NAME}{tag}_ics.hdf5"), m_cell, ids[sel], pos[sel], M_DWARF, drawn[sel], z, t)

    def run(tag, more=()):   # the same build
        if environ.get("GIZMO_TEST_SKIP_BUILD_RUN"): return
        rmtree(TEST_DIR / f"output{tag}", ignore_errors=True)
        cwd = getcwd(); chdir(TEST_DIR)
        try:
            run_test(TEST_NAME, ranks, threads, log_suffix=tag,
                     param_overrides=dict({"StellarTablesFile": str(tab), "InitCondFile": f"{TEST_NAME}{tag}_ics", "OutputDir": f"output{tag}"}, **dict(more)))
        finally:
            chdir(cwd)

    ics("", 100.0, slice(None), t_form)
    ics("_twin", 100.0, slice(None), t_form + YOUNGER / YR_PER_CODE_TIME)
    build_and_run_test(TEST_NAME, ranks, threads, param_overrides={"StellarTablesFile": str(tab)})
    run("_twin")
    rows, young = event_rows(TEST_DIR / "output"), event_rows(TEST_DIR / "output_twin")
    assert not young, f"{len(young)} dwarfs exploded before 40 Myr"

    # number of events: wrong if the rate, the drawn mass, f_dead or the step were taken wrongly
    p = N_IA / np.log(T_MAX / T_MIN) * STEP * YR_PER_CODE_TIME / AGE_END * drawn / f_dead
    n = len(rows); hit = np.array([int(r[1]) for r in rows], dtype=int) - ID0
    for name, s in (("all", slice(None)), ("lighter progenitors", slice(0, None, 2)), ("heavier progenitors", slice(1, None, 2))):
        got, want, sig = int(np.isin(np.arange(N_DWARFS), hit)[s].sum()), float(p[s].sum()), float(np.sqrt((p[s] * (1 - p[s])).sum()))
        print(f"events, {name}: {got}, expected {want:.1f} +- {sig:.1f} (f_dead {f_dead:.5f})")
        assert abs(got - want) <= 4 * sig, f"{got} events ({name}), expected {want:.1f} +- {sig:.1f}"
    assert p.sum() >= 600, f"only {p.sum():.0f} events expected: too few for this test"
    assert 4 * np.sqrt((p * (1 - p)).sum()) <= 0.1 * p.sum(), "the window of 4 sigma is wider than 10 per cent of the events: a rate 20 per cent off could pass"

    # budgets against the start (mass, metals) and the twin (heat)
    a, b, tw = snapshot(TEST_DIR / "output", 0), snapshot(TEST_DIR / "output", -1), snapshot(TEST_DIR / "output_twin", -1)
    z_gas, conv = float(a["Metallicity"][0]), m_tab - M_DWARF
    dm = float(b["Masses"].sum() - a["Masses"].sum()); total = float(a["Masses"].sum()) + a["stars"]
    dmz = float((b["Masses"] * b["Metallicity"] - a["Masses"] * a["Metallicity"]).sum())
    heat = float((b["Masses"] * b["InternalEnergy"]).sum() - (tw["Masses"] * tw["InternalEnergy"]).sum()) * UNIT_ENERGY
    want_z = n * (M_DWARF + conv * (1 - z_gas))
    print(f"{n} events: gas gained {dm:.10g} Msun, metals {dmz:.10g} of {want_z:.10g}, heat {heat / E_IA:.10g}e51 erg; table ejecta {m_tab:.6g} Msun")
    assert abs(dm - n * M_DWARF) <= 1e-10 * n * M_DWARF, f"gas gained {dm} Msun, {n} dwarfs of {M_DWARF} exploded"
    assert abs(float(b["Masses"].sum()) + b["stars"] - total) <= 1e-12 * total, "gas plus star mass is not conserved"
    assert abs(dmz - want_z) <= 1e-8 * want_z, f"gas gained {dmz} Msun of metals, expected {want_z}"
    assert abs(heat - n * E_IA) <= 1e-8 * n * E_IA, f"heat {heat} erg for {n} events"
    assert len(set(hit)) == n, "a dwarf exploded twice"
    for r in rows:
        v = [float(x) for x in r]
        assert abs(v[0] - T_END) <= 1e-12 and int(r[4]) == 5 and int(r[5]) == REM_WD, f"row {r}"
        assert max(abs(v[7] - M_DWARF), abs(v[8] - M_DWARF), abs(v[9]), abs(v[11] - M_DWARF), abs(v[10] / E_IA - 1)) <= 1e-10, f"row {r}"

    # one of these dwarfs alone: the draw belongs to the star and the time; then the shares of the cells
    first = int(hit.min())
    for tag, m_cell in (("_one", 1.0), ("_light", 0.005)):
        ics(tag, m_cell, slice(first, first + 1), t_form)
        run(tag)
        r1 = event_rows(TEST_DIR / f"output{tag}")
        assert len(r1) == 1 and int(r1[0][1]) == ID0 + first and float(r1[0][0]) == float(rows[0][0]), f"the dwarf that exploded among {N_DWARFS} explodes again when alone: rows {r1}"
        a, b = snapshot(TEST_DIR / f"output{tag}", 0), snapshot(TEST_DIR / f"output{tag}", -1)
        d = b["Masses"] - a["Masses"]
        c = np.minimum(d * conv / M_DWARF, a["Masses"])
        err = np.abs(b["Masses"] * b["Metallicity"] - a["Masses"] * a["Metallicity"] - d - c * (1 - a["Metallicity"])) / M_DWARF
        whole = int((d * conv / M_DWARF > a["Masses"]).sum())
        print(f"run {tag[1:]}: {int((d > 0).sum())} cells, {whole} turned as a whole, largest metallicity {b['Metallicity'].max():.6f}, largest error {err.max():.2e}")
        assert abs(d.sum() - M_DWARF) <= 1e-10 * M_DWARF, f"the cells of the {tag[1:]} run gained {d.sum()} Msun"
        assert err.max() <= 1e-8 and b["Metallicity"].max() <= 1 + 1e-12, f"a cell of the {tag[1:]} run holds other metals than its share: {err.max():.2e} of the event's, largest metallicity {b['Metallicity'].max()}"
        assert (whole > 0) == (tag == "_light"), f"{whole} cells of the {tag[1:]} run turned as a whole"

    # four steps: dwarfs of the ICs and stars of 7 Msun that die as AGB stars at 45.7 Myr; heavy cells keep the gas in the box
    nd, ns = N_LONG_DWARFS, N_LONG_STARS
    p_long = dwarf_positions(nd + ns); m7 = float(nodes[-1])
    make_single_star_type_ia_ics(str(TEST_DIR / f"{TEST_NAME}_long_ics.hdf5"), 1.0e4, np.r_[np.arange(ID_LONG_DWARFS, ID_LONG_DWARFS + nd), np.arange(ID_LONG_STARS, ID_LONG_STARS + ns)],
                                 p_long, np.r_[np.full(nd, M_DWARF), np.full(ns, m7)], np.r_[drawn[:nd], np.full(ns, m7)], z, t_form, np.r_[np.full(nd, 2), np.zeros(ns)])
    run("_long", {"TimeMax": 2 * T_END, "TimeBetStatistics": 2 * T_END})
    lr = event_rows(TEST_DIR / "output_long")
    agb = {int(r[1]): float(r[0]) for r in lr if int(r[4]) == 2}
    ia = [(int(r[1]), float(r[0])) for r in lr if int(r[4]) == 5]
    assert len(agb) == ns and set(agb) == set(range(ID_LONG_STARS, ID_LONG_STARS + ns)), f"set-up: {len(agb)} of the {ns} stars of 7 Msun died as AGB stars"
    last = {}
    for r in lr: last[int(r[1])] = max(last.get(int(r[1]), -1.0), float(r[0]))
    ids_ia = [i for i, _ in ia]
    assert len(set(ids_ia)) == len(ids_ia), f"a star exploded twice as a Type Ia: {[i for i in set(ids_ia) if ids_ia.count(i) > 1][:5]}"
    for i, t in ia:
        assert last[i] == t and (i < ID_LONG_DWARFS + nd or agb.get(i, np.inf) < t), f"star {i}: a row after its Type Ia at {t}, or a Type Ia without being a dwarf"
    new = [i for i, _ in ia if i >= ID_LONG_STARS]
    print(f"run long: {len(agb)} AGB deaths, {len(ia)} Type Ia, {len(new)} of them of stars that became dwarfs in the run")
    assert new, "no star that became a white dwarf in the run exploded as a Type Ia"
    t_ic = {i - ID_LONG_DWARFS: t for i, t in ia if i < ID_LONG_DWARFS + nd}
    left, got, want, var = np.ones(nd, bool), 0, 0.0, 0.0
    for k in range(1, 5):
        age = (k * STEP - t_form) * YR_PER_CODE_TIME
        q = N_IA / np.log(T_MAX / T_MIN) * STEP * YR_PER_CODE_TIME / age * drawn[:nd] / table_values(tab, age)[3] if age >= T_MIN else np.zeros(nd)
        fired = np.array([j for j, t in t_ic.items() if abs(t - k * STEP) <= 1e-12 * T_END], dtype=int)
        if k > 1: got += len(fired); want += float(q[left].sum()); var += float((q[left] * (1 - q[left])).sum())
        else: assert not len(fired), f"{len(fired)} dwarfs of the long run exploded at 37 Myr"
        left[fired] = False
    print(f"run long: dwarfs of the ICs, steps 2 to 4: {got} events, expected {want:.1f} +- {np.sqrt(var):.1f}")
    assert len(t_ic) == got, f"{len(t_ic) - got} Type Ia of dwarfs of the ICs at times other than the step ends"
    assert abs(got - want) <= 4 * np.sqrt(var), f"long run: {got} events of the dwarfs of the ICs, expected {want:.1f} +- {np.sqrt(var):.1f}"
