"""Shu (1977) singular isothermal sphere collapse: checks that exactly one sink forms, compares
spurious COM drift with and without RANDOMIZE_GRAVTREE, and runs the collapse once under
TREE_INTEGRITY_AUDITS.

The sphere is symmetric and at rest, so its net momentum should stay zero by symmetry and any
drift is spurious. Non-periodic setup, so this exercises the move/enlarge-root-node path.

The momentum accounting must include the sink (PartType5), not just the gas: this run accretes
gas into a sink, and gas alone would report that physical transfer as a huge false drift.
"""

import os
import sys

import glob
import pytest
import numpy as np
from matplotlib import pyplot as plt
import h5py
from meshoid import Meshoid
from gizmo.test import (build_and_run_test, flush_colorbar, assert_final_time,
                        get_final_snapshot, default_omp_threads, default_mpi_ranks, clean_test_outputs,
                        variant_output_dir)

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from momentum_drift_common import (  # noqa: E402
    DRIFT_SANITY_CEILING, assert_randomized_drift, mass_bookkeeping_error, measure_and_record,
    plot_momentum_drift, report_momentum_drift,
)

# gas + sink: both carry momentum, and mass moves between them during the run
MOMENTUM_PARTTYPES = ("PartType0", "PartType5")


def plot_shu1977_density_slice(coords, rho, boxsize, output_dir="."):
    """Plot a density slice through the Shu 1977 collapse center."""
    center = np.average(coords, axis=0)
    size = boxsize * 0.1
    M = Meshoid(coords)
    rho_slice = M.Slice(np.log10(rho), res=1024, plane="z", center=center, size=size, order=0)
    fig, ax = plt.subplots(figsize=(6, 6))
    half = size / 2
    im = ax.imshow(rho_slice.T, origin="lower", cmap="inferno", extent=[-half, half, -half, half])
    flush_colorbar(im, ax=ax, label="log10(Density)")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title("Shu 1977 Collapse - Density Slice")
    fig.savefig(output_dir + "/Density_2D.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


@pytest.mark.parametrize("num_mpi_ranks", (default_mpi_ranks(max_ranks=8),))  # ranks x threads must fit the machine
@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
@pytest.mark.parametrize(
    "extra_config_flags",
    # tree_audits: fatal tree audits through sink formation and accretion. Every swallow rearranges
    # the particle list under Hermite sinks with no spawning, the case MAINTAIN_TREE_IN_REARRANGE
    # must cover; without it the first post-swallow moments refresh aborts the run.
    [(), ("RANDOMIZE_GRAVTREE",), ("TREE_INTEGRITY_AUDITS",)],
    ids=["baseline", "randomize", "tree_audits"],
)
def test_shu1977(num_mpi_ranks, num_omp_threads, extra_config_flags, request):
    test_name = "shu1977"
    test_dir = f"test/{test_name}"
    variant_id = request.node.callspec.id.split("-")[0]

    clean_test_outputs(test_name, extra_config_flags)
    build_and_run_test(test_name, num_mpi_ranks, num_omp_threads, extra_config_flags)

    final_snap = get_final_snapshot(test_name, extra_config_flags)
    assert_final_time(final_snap, test_name)

    with h5py.File(final_snap, "r") as f:
        num_sinks = f["Header"].attrs["NumPart_ThisFile"][5]

    assert num_sinks == 1, f"[{variant_id}] Expected exactly 1 PartType5 particle, got {num_sinks}"

    # --- spurious COM drift from correlated tree-force errors (RANDOMIZE_GRAVTREE) ---
    traj = measure_and_record(test_dir, variant_id,
                              variant_output_dir(test_name, extra_config_flags),
                              parttype=MOMENTUM_PARTTYPES)
    if traj is not None:
        # If mass is not conserved across the types we summed, the drift is measuring
        # bookkeeping rather than force error and the comparison below is meaningless.
        mass_err = mass_bookkeeping_error(traj)
        assert mass_err < 1e-6, (
            f"[{variant_id}] total mass over {MOMENTUM_PARTTYPES} varies by {mass_err:.3e} -- "
            f"some momentum-carrying particles are unaccounted for, so the COM drift is not a "
            f"clean measure of force error"
        )
        final_drift = report_momentum_drift(test_dir, test_name, variant_id, traj)
        plot_momentum_drift(test_dir, test_name)
        assert final_drift < DRIFT_SANITY_CEILING, (
            f"[{variant_id}] spurious COM velocity reached {final_drift:.3e} of the internal "
            f"velocity dispersion (sanity ceiling {DRIFT_SANITY_CEILING})"
        )
        assert_randomized_drift(test_name, variant_id, final_drift)

    with h5py.File(final_snap, "r") as F:
        coords = F["PartType0/Coordinates"][:]
        rho = F["PartType0/Density"][:]
        boxsize = F["Header"].attrs["BoxSize"]
    plot_shu1977_density_slice(coords, rho, boxsize, output_dir=test_dir)


def _make_sinkveto_ics(src, dst, sink_pos, sink_mass):
    """shu1977 ICs plus one sink particle (PartType5) at sink_pos."""
    with h5py.File(src, "r") as fi, h5py.File(dst, "w") as fo:
        fi.copy("PartType0", fo)
        hdr = fo.create_group("Header")
        for k, v in fi["Header"].attrs.items():
            hdr.attrs[k] = v
        npf = np.array(fi["Header"].attrs["NumPart_ThisFile"]); npf[5] = 1; hdr.attrs["NumPart_ThisFile"] = npf
        npt = np.array(fi["Header"].attrs["NumPart_Total"]); npt[5] = 1; hdr.attrs["NumPart_Total"] = npt
        g = fo.create_group("PartType5")
        g.create_dataset("Coordinates", data=np.array([sink_pos], dtype=np.float64))
        g.create_dataset("Velocities", data=np.zeros((1, 3)))
        g.create_dataset("Masses", data=np.array([sink_mass]))
        g.create_dataset("ParticleIDs", data=np.array([fi["PartType0/ParticleIDs"][:].max() + 1], dtype=fi["PartType0/ParticleIDs"].dtype))


@pytest.mark.parametrize("num_mpi_ranks", (8,))
@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
def test_shu1977_sink_veto_inactive_sink(num_mpi_ranks, num_omp_threads):
    """No sink may form within an existing sink's softening (sfr_eff.cc, SINGLE_STAR_SINK_FORMATION & 8), whether or
    not that sink is active on the step: the neighbour flag is set only by an active sink, so the veto also checks the
    gravity-walk distance against max(h, sink softening). A seed sink sits 1e-4 from the collapse centre: outside the
    core cell's kernel and the sink's capture radius (= SofteningBndry), inside its softening kernel (2.8 SofteningBndry).
    The core then cannot form a sink and keeps collapsing, so the run is capped by TimeLimitCPU; the check is on the
    formation log."""
    from gizmo.test import download_test_files

    soft, d = 5e-5, 1e-4
    cwd = os.getcwd()
    os.chdir("test/shu1977")
    try:
        download_test_files("shu1977")  # the seeded ICs are made from this test's own
    finally:
        os.chdir(cwd)
    _make_sinkveto_ics("test/shu1977/shu1977_ics.hdf5", "test/shu1977/shu1977_sinkveto_ics.hdf5", [d, 0.0, 0.0], 7.8125e-07)
    try:
        build_and_run_test("shu1977", num_mpi_ranks, num_omp_threads,
                           param_overrides={"InitCondFile": "shu1977_sinkveto_ics", "SofteningBndry": soft,
                                            "OutputDir": "output_sinkveto", "TimeLimitCPU": 600,
                                            # with formation vetoed the isothermal core collapses unchecked: let it
                                            # crawl to the CPU cap instead of stopping at the timestep floor
                                            "MinSizeTimestep": 0,
                                            # the unit system and time axis this setup is defined in (some
                                            # parameter files carry km/s units, which make the gas far too hot to collapse)
                                            "UnitVelocity_in_cm_per_s": 1.0e2, "TimeMax": 2e-5, "MaxSizeTimestep": 5e-6,
                                            "TimeBetSnapshot": 1e-6, "TimeBetStatistics": 1e-6})
    except RuntimeError as e:  # the TimeLimitCPU cap is the intended end of this run
        if "never reported reaching TimeMax" not in str(e):
            raise
    ledger = "test/shu1977/output_sinkveto/sink_events/formation.npy"   # sink event ledger, where written
    if os.path.isfile(ledger):
        dist = [float(x) for x in np.load(ledger)["min_dist_to_sink"]]
    else:
        rows = [l.split() for f in glob.glob("test/shu1977/output_sinkveto/sink_details/sink_formation_*.txt")
                for l in open(f) if l.strip() and not l.startswith("#")]
        dist = [float(r[18]) for r in rows]
    assert all(x >= 2.8 * soft * (1 - 1e-6) for x in dist), f"sinks formed within the softening of a sink: {dist}"


@pytest.mark.parametrize("num_mpi_ranks", (2,))
@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
def test_shu1977_capture_ignores_cell_size(num_mpi_ranks, num_omp_threads):
    """A bound gas cell inside the sink radius is captured however large the cell is compared with the sink.

    A requirement that the captured cell be smaller than the sink makes the capture density proportional to the cell mass,
    so accretion depends on resolution by construction. A 0.1 Msun sink with capture radius (SofteningBndry) 5e-4 pc is
    put 0.25 capture radii from a cell at r ~ 0.02 pc from the collapse centre, where cells are ~2.2e-3 pc across (4x the
    capture radius). That cell starts at rest, well inside the sink's escape speed (0.9 km/s against c_s ~ 0.2 km/s), and
    no other cell centre is within the capture radius: it alone must be captured within the first few sink steps."""
    from gizmo.test import download_test_files

    r_capture, sink_mass = 5e-4, 0.1
    cwd = os.getcwd()
    os.chdir("test/shu1977")
    try:
        download_test_files("shu1977")
    finally:
        os.chdir(cwd)
    with h5py.File("test/shu1977/shu1977_ics.hdf5", "r") as f:
        x = f["PartType0/Coordinates"][:]
        m = f["PartType0/Masses"][:]
        rho = f["PartType0/Density"][:]
        ids = f["PartType0/ParticleIDs"][:]
    centre = np.average(x, weights=m, axis=0)
    k = int(np.argmin(np.linalg.norm(x - (centre + [0.02, 0.0, 0.0]), axis=1)))
    cell_size = (m[k] / rho[k]) ** (1. / 3.)
    assert cell_size > 3 * r_capture, f"target cell is {cell_size:.3g} pc, not much larger than the capture radius"
    sink_pos = x[k] + [0.25 * r_capture, 0.0, 0.0]
    others = np.delete(np.linalg.norm(x - sink_pos, axis=1), k)
    assert others.min() > r_capture, "another cell centre lies inside the capture radius: the setup no longer isolates one cell"
    _make_sinkveto_ics("test/shu1977/shu1977_ics.hdf5", "test/shu1977/shu1977_capture_ics.hdf5", sink_pos, sink_mass)
    build_and_run_test("shu1977", num_mpi_ranks, num_omp_threads,
                       param_overrides={"InitCondFile": "shu1977_capture_ics", "SofteningBndry": r_capture,
                                        "OutputDir": "output_capture", "TimeMax": 2e-5, "TimeBetSnapshot": 1e-5,
                                        "TimeBetStatistics": 1e-5})
    captured = set(int(i) for i in np.load("test/shu1977/output_capture/sink_events/accretion.npy")["gas_id"])
    assert int(ids[k]) in captured, (
        f"the bound cell {int(ids[k])} ({cell_size:.3g} pc across, 0.25 capture radii from the sink) was not captured "
        f"by t = 2e-5; captured: {sorted(captured)[:10]}")


def test_shu1977_capture_rank_invariance():
    """The same collapse on 2 and on 4 MPI ranks must capture the same gas cells at the same times.

    A domain decomposition, hence a fresh tree, is forced on every step (TreeDomainUpdateFrequency 0), so the two runs
    differ by round-off only until chaos amplifies it, which takes far longer than the stretch compared here (sink
    formation at t = 7.5e-4 and the first ~140 captures). A capture made at one rank count and not at the other is
    then a decision that went differently, not noise. Pure MPI, as in production."""
    import subprocess
    import time
    from gizmo.test import build_gizmo_for_test, download_test_files, mpi_launch_command, write_params_with_overrides

    test_name = "shu1977"
    test_dir = os.path.dirname(os.path.abspath(__file__))
    t_snap, k_end = 1.4e-4, 10         # compare up to t = 1.4e-3
    build_gizmo_for_test(test_name, 0, ("OUTPUT_SINK_ACCRETION_HIST",))
    cwd = os.getcwd()
    os.chdir(test_dir)
    try:
        download_test_files(test_name)
        events = {}
        for ranks in (2, 4):
            outdir = f"output_ranks{ranks}"
            params = write_params_with_overrides(f"{test_name}.params", {
                "OutputDir": outdir, "TreeDomainUpdateFrequency": 0, "TimeBetSnapshot": t_snap})
            os.replace(params, f"{test_name}_ranks{ranks}.params")
            os.makedirs(outdir, exist_ok=True)
            for f in [os.path.join(outdir, x) for x in os.listdir(outdir) if x.endswith(".hdf5") or x == "stop"]:
                os.remove(f)
            env = dict(os.environ, OMP_NUM_THREADS="1", GIZMO_STOPFILE_INTERVAL_SEC="0")
            with open(f"ranks{ranks}.log", "w") as fh:
                proc = subprocess.Popen(mpi_launch_command(ranks, 0) + ["./GIZMO", f"{test_name}_ranks{ranks}.params", "0"],
                                        stdout=fh, stderr=subprocess.STDOUT, env=env)
                while proc.poll() is None:  # end the run with the stop file once the last snapshot needed exists
                    if os.path.exists(os.path.join(outdir, f"snapshot_{k_end:03d}.hdf5")):
                        open(os.path.join(outdir, "stop"), "w").close()
                        proc.wait()
                        break
                    time.sleep(0.2)
            assert proc.returncode == 0, f"GIZMO exited with {proc.returncode} on {ranks} ranks"
            acc = np.load(os.path.join(outdir, "sink_events", "accretion.npy"))
            acc = acc[acc["time"] <= t_snap * k_end]
            events[ranks] = sorted((float(t), int(g)) for t, g in zip(acc["time"], acc["gas_id"]))
    finally:
        os.chdir(cwd)
    assert len(events[2]) >= 10, f"only {len(events[2])} captures by t = {t_snap * k_end}: too few to test"
    only2 = sorted(set(events[2]) - set(events[4]))
    only4 = sorted(set(events[4]) - set(events[2]))
    assert not only2 and not only4, (
        f"captures differ between 2 and 4 ranks ({len(events[2])} vs {len(events[4])} by t = {t_snap * k_end}); "
        f"first only on 2 ranks: {only2[:3]}, first only on 4 ranks: {only4[:3]} (time, gas ID)")


def test_shu1977_capture_thread_invariance():
    """The same collapse on one MPI rank with 1 and with N OpenMP threads must capture the same gas cells at the same times
    and reach the same state bit for bit. Every threaded loop this configuration runs works per particle with a fixed
    neighbour order, so the thread count must not change a bit; a loop that reads what another thread is still writing
    does. The sink forms at t = 7.5e-4 and a sink-side race shows within a few hundred steps, so the runs stop at 1.12e-3."""
    import shutil
    import subprocess
    import time
    from gizmo.test import build_gizmo_for_test, download_test_files, mpi_launch_command, write_params_with_overrides

    nthreads = min(4, len(os.sched_getaffinity(0)))
    if nthreads < 2:
        pytest.skip("needs at least 2 cores")
    test_name = "shu1977"
    test_dir = os.path.dirname(os.path.abspath(__file__))
    t_snap, k_end = 1.4e-4, 8
    build_gizmo_for_test(test_name, nthreads, ("OUTPUT_SINK_ACCRETION_HIST",))
    cwd = os.getcwd()
    os.chdir(test_dir)
    try:
        download_test_files(test_name)
        events, snaps = {}, {}
        for nt in (1, nthreads):
            outdir = f"output_threads{nt}"
            params = write_params_with_overrides(f"{test_name}.params", {"OutputDir": outdir, "TimeBetSnapshot": t_snap})
            os.replace(params, f"{test_name}_threads{nt}.params")
            shutil.rmtree(outdir, ignore_errors=True)
            os.makedirs(outdir)
            snaps[nt] = os.path.join(test_dir, outdir, f"snapshot_{k_end:03d}.hdf5")
            env = dict(os.environ, OMP_NUM_THREADS=str(nt), GIZMO_STOPFILE_INTERVAL_SEC="0")
            with open(f"threads{nt}.log", "w") as fh:
                proc = subprocess.Popen(mpi_launch_command(1, nt) + ["./GIZMO", f"{test_name}_threads{nt}.params", "0"],
                                        stdout=fh, stderr=subprocess.STDOUT, env=env)
                while proc.poll() is None:  # end the run with the stop file once the last snapshot needed exists
                    if os.path.exists(snaps[nt]):
                        open(os.path.join(outdir, "stop"), "w").close()
                        proc.wait()
                        break
                    time.sleep(0.2)
            assert proc.returncode == 0, f"GIZMO exited with {proc.returncode} on {nt} thread(s)"
            acc = np.load(os.path.join(outdir, "sink_events", "accretion.npy"))
            acc = acc[acc["time"] <= t_snap * k_end]
            events[nt] = sorted((float(t), int(g)) for t, g in zip(acc["time"], acc["gas_id"]))
    finally:
        os.chdir(cwd)
    assert len(events[1]) >= 10, f"only {len(events[1])} captures by t = {t_snap * k_end}: too few to test"
    first = next((k for k, (a, b) in enumerate(zip(events[1], events[nthreads])) if a != b), None)
    assert events[1] == events[nthreads], (
        f"captures differ between 1 and {nthreads} threads ({len(events[1])} vs {len(events[nthreads])} by t = "
        f"{t_snap * k_end}); first difference at capture {first}: "
        f"{events[1][first] if first is not None else None} vs {events[nthreads][first] if first is not None else None} (time, gas ID)")
    with h5py.File(snaps[1], "r") as A, h5py.File(snaps[nthreads], "r") as B:
        for ptype in ("PartType0", "PartType5"):
            ia, ib = np.argsort(A[ptype]["ParticleIDs"][:]), np.argsort(B[ptype]["ParticleIDs"][:])
            assert len(ia) == len(ib), f"{ptype}: {len(ia)} vs {len(ib)} particles with 1 and {nthreads} threads"
            differ = [k for k in ("Coordinates", "Velocities", "Masses") if not np.array_equal(A[ptype][k][:][ia], B[ptype][k][:][ib])]
            assert not differ, f"{ptype} {differ} differ between 1 and {nthreads} threads at t = {t_snap * k_end}"
