"""KETJU with the installed MSTAR library, on a 1.0 + 0.3 Msun binary (a = 1000 AU, e = 0.9) with a far light star.
The tests are skipped where MSTAR is not installed (scripts/get_ketju.sh)."""
import re
import subprocess
from fractions import Fraction
from os import path

import h5py
import numpy as np
import pytest

from gizmo.test import build_and_run_test, parse_params, variant_suffix
from make_ketju_binary_ics import ECCENTRICITY, G, KPC_UNITS, MASS, MEAN_ANOMALY, SEMI_MAJOR_AXIS, V_COM, pair_cgs, write_ics

TEST_NAME = "ketju_binary"
TEST_DIR = path.dirname(path.abspath(__file__))


@pytest.fixture(scope="module")
def mstar_commit():
    """the commit of the MSTAR install the build uses, from its ketju.stamp ("unknown" for an install without one)"""
    asked = subprocess.run(["make", "-s", "--no-print-directory", "-C", "src", "CONFIGVARS=KETJU_REGULARIZATION", "ketju-path"], capture_output=True, text=True)
    ketju = dict(re.findall(r"^(KETJU_\w+)='(.*)'$", asked.stdout, re.M))
    assert "KETJU_OK" in ketju, asked.stdout + asked.stderr
    if ketju["KETJU_OK"] != "1":
        pytest.skip(f"no MSTAR install at {ketju['KETJU_PATH']}: run scripts/get_ketju.sh")
    stamp = path.join(ketju["KETJU_PATH"], "ketju.stamp")
    if not path.exists(stamp):
        return "unknown"
    with open(stamp) as f:
        return re.search(r"^commit: (\w+)$", f.read(), re.M)[1]


def run(flags=(), params=None, units=KPC_UNITS):
    write_ics(path.join(TEST_DIR, "ketju_binary_ics.hdf5"), units)
    build_and_run_test(TEST_NAME, 2, 1, extra_config_flags=flags, param_overrides=params)
    with open(path.join(TEST_DIR, f"test_{TEST_NAME}{variant_suffix(flags)}.out")) as f:
        return f.read()


def test_startup_reports_mstar(mstar_commit):
    """the run log names the installed MSTAR commit once, before the first step"""
    start, steps, _ = run().partition("Sync-Point 0,")
    assert steps, "no first step in the run log"
    assert re.findall(r"^KETJU: MSTAR commit (\w+) ", start, re.M) == [mstar_commit]


def test_parameter_defaults(mstar_commit):
    """only the region radius is required; the log gives the value every other parameter has got"""
    log = run()
    defaults = dict(re.findall(r"^Tag (Ketju\w+) not set in parameter file: defaulting to (\S+)", log, re.M))
    assert {k: float(v) for k, v in defaults.items()} == {"KetjuMinStarMass": 0, "KetjuUseStarStarSoftening": 0, "KetjuIntegrationTolerance": 1e-9, "KetjuMaxStepCount": 1e5}


def test_parameters_are_read(mstar_commit):
    given = {"KetjuRegionRadius": 4e-6, "KetjuMinStarMass": 5e-12, "KetjuUseStarStarSoftening": 1, "KetjuIntegrationTolerance": 1e-10, "KetjuMaxStepCount": 2000}
    log = run(params=given)
    used = parse_params(path.join(TEST_DIR, "output", "parameters-usedvalues"))
    assert {k: float(used[k]) for k in given} == given
    assert not re.search(r"Tag '?Ketju\w+'? (was specified, but|not set)", log)


@pytest.mark.parametrize("bad", [{"KetjuRegionRadius": 0}, {"KetjuUseStarStarSoftening": 2}], ids=["radius", "softening"])
def test_value_out_of_range_is_refused(mstar_commit, bad):
    with pytest.raises(RuntimeError, match="exited with status 1 "):
        run(params=bad)
    with open(path.join(TEST_DIR, f"test_{TEST_NAME}.out")) as f:
        log = f.read()
    assert "KETJU requires KetjuRegionRadius > 0," in log and "Sync-Point" not in log


def orbit(x, v):
    """energy per reduced mass, angular momentum vector, eccentricity vector and mean anomaly of the pair (cgs)"""
    r, w, mu = x[0] - x[1], v[0] - v[1], G * MASS.sum()
    d = np.linalg.norm(r); energy = 0.5 * w @ w - mu / d; a = -mu / (2 * energy)
    spin = np.cross(r, w); ecc = np.cross(w, spin) / mu - r / d
    esin, ecos = r @ w / np.sqrt(mu * a), 1 - d / a
    return energy, spin, ecc, np.arctan2(esin, ecos) - esin


def conversion_errors(units, time_max, constants, to_mstar, from_mstar, final):
    """largest relative errors of the unit conversions, against exact rational arithmetic: the state of the IC file as MSTAR got it, what MSTAR
    returned as the code holds it, and G, c and the times. This is what the interface is responsible for. The centre of mass is not: MSTAR keeps
    the total momentum to round-off only, and on its own drifts by 1.6e-12 a (rms of 64 orbits) over the 7.37 orbits of this test."""
    unit = {k: Fraction(v) for k, v in units.items()}; h = unit["HubbleParam"]
    length, mass, velocity = unit["UnitLength_in_cm"] / h / Fraction(3.085678e18), unit["UnitMass_in_g"] / h / Fraction(1.989e33), unit["UnitVelocity_in_cm_per_s"] / 10**5
    factor = [mass] + 3 * [length] + 3 * [velocity]
    with h5py.File(path.join(TEST_DIR, "ketju_binary_ics.hdf5"), "r") as f:
        g = f["PartType4"]; initial = [float(q) for i in range(2) for q in (g["Masses"][i], *g["Coordinates"][i], *g["Velocities"][i])]

    def worst(code, mstar): return float(max(abs(Fraction(c) * f / Fraction(m) - 1) for c, f, m in zip(code, factor * 2, mstar)))
    G_exact, c_exact = Fraction(G) * Fraction(1.989e33) / Fraction(3.085678e18) / 10**10, Fraction(29979 * 10**6, 10**5)
    times = [(constants[2], Fraction(time_max) * length / velocity), (from_mstar[0], Fraction(final[0]) * length / velocity)]
    return dict(converted_in=worst(initial, to_mstar[1:]), converted_back=worst(final[1:], from_mstar[1:]),
                constants=float(max(abs(Fraction(x) / y - 1) for x, y in [(constants[0], G_exact), (constants[1], c_exact)] + times)))


# the same physical orbit and time in kpc, 1e10 Msun, km/s (h = 1) and in unrelated units that also carry 1/h
@pytest.mark.parametrize("units", [KPC_UNITS, dict(UnitLength_in_cm=1.5e13, UnitMass_in_g=1e33, UnitVelocity_in_cm_per_s=2e5, HubbleParam=0.7)], ids=["kpc", "odd"])
def test_kepler_orbit(mstar_commit, units):
    """the pair integrated through the MSTAR interface against the Kepler orbit, converted to cgs here and not in the code"""
    params = parse_params(path.join(TEST_DIR, f"{TEST_NAME}.params"))
    length, mass, velocity = units["UnitLength_in_cm"] / units["HubbleParam"], units["UnitMass_in_g"] / units["HubbleParam"], units["UnitVelocity_in_cm_per_s"]
    to_length = KPC_UNITS["UnitLength_in_cm"] / length; to_time = to_length * velocity / KPC_UNITS["UnitVelocity_in_cm_per_s"]
    override = {k: repr(v) for k, v in units.items()}
    override.update({k: repr(float(v) * to_time) for k, v in params.items() if k in ("TimeMax", "TimeBetSnapshot", "TimeBetStatistics", "MaxSizeTimestep")})
    override.update({k: repr(float(v) * to_length) for k, v in params.items() if k.startswith("Softening") or k in ("BoxSize", "KetjuRegionRadius")})
    log = run(("TEST_KETJU_MSTAR_PAIR",), {**override, "KetjuIntegrationTolerance": 1e-12}, units)

    def printed(what):
        return [[float(x) for x in line.split()] for line in re.findall(rf"^KETJU_MSTAR_PAIR {what} \d+ (.*)$", log, re.M)]
    tasks = np.array(printed("task"))
    assert tasks.shape == (2, 15) and np.array_equal(tasks[0], tasks[1]), "the tasks hold different final states"
    rounding = conversion_errors(units, float(override["TimeMax"]), printed("set")[0], printed("to")[0], printed("from")[0], tasks[0])
    t = tasks[0][0] * length / velocity; request = float(override["TimeMax"]) * length / velocity
    body = tasks[0][1:].reshape(2, 7); m, x, v = body[:, 0] * mass, body[:, 1:4] * length, body[:, 4:] * velocity
    x0, v0 = pair_cgs(); e0, l0, ecc0, _ = orbit(x0, v0); e1, l1, ecc1, phase = orbit(x, v)
    f = MASS / MASS.sum(); mean_motion = np.sqrt(G * MASS.sum() / SEMI_MAJOR_AXIS**3)
    err = dict(time=abs(t / request - 1), mass=np.abs(m / MASS - 1).max(), energy=abs(e1 / e0 - 1), momentum=np.linalg.norm(l1 - l0) / np.linalg.norm(l0),
               eccentricity=np.linalg.norm(ecc1 - ecc0), phase=abs((phase - MEAN_ANOMALY - mean_motion * t + np.pi) % (2 * np.pi) - np.pi),
               com=max(np.linalg.norm(f @ x - f @ x0 - V_COM * t) / SEMI_MAJOR_AXIS, np.linalg.norm(f @ v - V_COM) / np.linalg.norm(v0[0] - v0[1])))
    com = err.pop("com")  # not asserted: the same drift to the last bit as MSTAR without GIZMO (see conversion_errors)
    print(f"RESULT ketju_binary: {mean_motion * t / (2 * np.pi):.4f} orbits, e = {ECCENTRICITY}, " + ", ".join(f"{k} {x:.2e}" for k, x in {**err, **rounding, "com": com}.items()))
    bars = dict(time=1e-6, mass=1e-12, energy=1e-9, momentum=1e-9, eccentricity=1e-8, phase=1e-7)
    assert {k: x for k, x in rounding.items() if not x < dict(converted_in=8 * 2**-53, converted_back=8 * 2**-53, constants=4e-15)[k]} == {}
    assert {k: x for k, x in err.items() if not x < bars[k]} == {}
