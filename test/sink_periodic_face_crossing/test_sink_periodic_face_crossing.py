"""sink_periodic_face_crossing: an accreting sink that drifts through a face of a periodic box, with periodic gravity.

A periodic box is translation invariant, so the collapse must not care where the faces are. The same drifting
shu1977 collapse is run twice, once placed so that the sink crosses the x = BoxSize face at t = 0.008 and once
moved by half a box length so that nothing reaches a face, and the mass collapsed onto the sink is compared.
"""
import os
import shutil
import sys
from glob import glob
from pathlib import Path

import h5py
import numpy as np

from gizmo.test import build_gizmo_for_test, default_mpi_ranks, default_omp_threads, parse_params, run_test

TEST_NAME = "sink_periodic_face_crossing"
TEST_DIR = Path(__file__).parent
T_CROSS = 0.008  # when the sink of the "cross" run reaches the face (make_sink_periodic_face_crossing_ics.py)
# The compared quantity is the sink mass plus the gas mass within ENCLOSED_RADII sink radii (Sink_Radius) of the sink.
# The sink mass alone is bimodal: round-off decides whether a disk forms around the sink and holds back 5 to 7% of its
# mass (README). The enclosed mass counts the disk either way: cross / shift within 0.25% over 30 healthy run pairs,
# 5 to 20% low when the sink's tree state is inconsistent across the wrap.
ENCLOSED_RADII = 30
MAX_MASS_DIFFERENCE = 0.025


def sink_history(output_dir):
    """Time, number of sinks, total sink mass and enclosed mass (sink + gas within ENCLOSED_RADII sink radii of the
    sink, periodic distances) at each snapshot."""
    rows = []
    for snap in sorted(glob(f"{output_dir}/snapshot_*.hdf5")):
        with h5py.File(snap, "r") as F:
            if "PartType5" not in F:
                rows.append((float(F["Header"].attrs["Time"]), 0, 0.0, 0.0))
                continue
            box = F["Header"].attrs["BoxSize"]
            m_sink = F["PartType5/Masses"][:]
            x_sink, r_sink = F["PartType5/Coordinates"][0], F["PartType5/Sink_Radius"][0]
            x, m = F["PartType0/Coordinates"][:], F["PartType0/Masses"][:]
            t = float(F["Header"].attrs["Time"])
        d = np.linalg.norm((x - x_sink + box / 2) % box - box / 2, axis=1)
        rows.append((t, len(m_sink), float(m_sink.sum()), float(m_sink.sum() + m[d < ENCLOSED_RADII * r_sink].sum())))
    return np.array(rows)


def test_sink_periodic_face_crossing():
    sys.path.insert(0, str(TEST_DIR))
    from make_sink_periodic_face_crossing_ics import make_ics

    make_ics(str(TEST_DIR))
    ranks, threads = default_mpi_ranks(max_ranks=8), default_omp_threads()
    build_gizmo_for_test(TEST_NAME, threads)
    time_max = float(parse_params(str(TEST_DIR / f"{TEST_NAME}.params"))["TimeMax"])
    cwd = os.getcwd()
    os.chdir(TEST_DIR)
    try:
        for tag in ("cross", "shift"):
            shutil.rmtree(f"output_{tag}", ignore_errors=True)
            run_test(TEST_NAME, ranks, threads,
                     param_overrides={"InitCondFile": f"{TEST_NAME}_ics_{tag}", "OutputDir": f"output_{tag}"})
    finally:
        os.chdir(cwd)

    cross, shift = sink_history(TEST_DIR / "output_cross"), sink_history(TEST_DIR / "output_shift")
    assert len(cross) == len(shift) and len(cross) > 5
    for name, h in (("cross", cross), ("shift", shift)):
        assert abs(h[-1, 0] - time_max) < 1e-6 * time_max, f"{name} run stopped at t = {h[-1, 0]}"
        assert h[-1, 1] == 1, f"{name} run ended with {int(h[-1, 1])} sinks, expected 1"

    both = (cross[:, 2] > 0) & (shift[:, 2] > 0)
    ratio_sink, ratio = cross[both, 2] / shift[both, 2], cross[both, 3] / shift[both, 3]
    for t, rs, r in zip(cross[both, 0], ratio_sink, ratio):
        print(f"t = {t:.3f}{' (after the crossing)' if t > T_CROSS else ''}: cross / shift enclosed mass = {r:.4f}, "
              f"sink mass = {rs:.4f} (not checked)")
    assert abs(ratio[-1] - 1) < MAX_MASS_DIFFERENCE, (
        f"the sink that crossed the face ended with {ratio[-1]:.4f} of the enclosed mass (sink + gas within "
        f"{ENCLOSED_RADII} sink radii) of the one that did not ({cross[-1, 3]:.5f} vs {shift[-1, 3]:.5f} Msun); "
        "a periodic box must not depend on where its faces are"
    )
