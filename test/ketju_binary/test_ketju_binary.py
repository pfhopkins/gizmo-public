"""KETJU with the installed MSTAR library, on a 1.0 + 0.3 Msun binary (a = 1000 AU, e = 0.9) with a far light star.
The tests are skipped where MSTAR is not installed (scripts/get_ketju.sh)."""
import re
import subprocess
from os import path

import pytest

from gizmo.test import build_and_run_test, parse_params, variant_suffix
from make_ketju_binary_ics import KPC_UNITS, write_ics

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
