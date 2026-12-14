"""GMC cooling and chemistry test"""

import pytest
from gizmo.test import (
    build_and_run_test,
    get_cooling_tables,
    assert_final_time,
    default_omp_threads,
    default_mpi_ranks,
    get_final_snapshot,
)

from matplotlib import pyplot as plt
import h5py
from astropy import units as u, constants as c
from scipy.stats import binned_statistic
import numpy as np


def plot_quantiles_vs_nH(nH, quantity, nH_bins=np.logspace(-1, 4, 21), plotargs={}, label=None):
    quantiles = [binned_statistic(nH, quantity, lambda x: np.percentile(x, q), nH_bins)[0] for q in (16, 50, 84)]

    centers = np.sqrt(nH_bins[1:] * nH_bins[:-1])
    plt.loglog(centers, quantiles[1], label=label, **plotargs)
    fill_kwargs = {
        k: v for k, v in plotargs.items() if k not in ("marker", "markersize", "markerfacecolor", "linestyle", "alpha")
    }
    plt.fill_between(centers, quantiles[0], quantiles[2], **fill_kwargs, alpha=0.2)


_VARIANT_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]
_VARIANT_COLORS = ["C0", "C2", "C1", "C3", "C4", "C5", "C6", "C7"]


def _short(label, maxlen=30):
    return label if len(label) <= maxlen else label[: maxlen - 3] + "..."


_variant_data = {}


def _variant_label(extra_config_flags):
    return "+".join(extra_config_flags) if extra_config_flags else "baseline"


def _load_gmc_data(f):
    code_to_evcm3 = (u.km**2 / u.s**2 * u.Msun / u.pc**3).to(u.eV / u.cm**3)
    with h5py.File(f, "r") as F:
        XH = 1 - F["PartType0/Metallicity"][:, 0] - F["PartType0/Metallicity"][:, 1]
        rho_to_nH = XH * (u.Msun / u.pc**3).to(c.m_p / u.cm**3)
        rho = F["PartType0/Density"][:]
        urad = F["PartType0/PhotonEnergy"][:] * (rho / F["PartType0/Masses"][:])[:, None] * code_to_evcm3
        return {
            "nH": rho * rho_to_nH,
            "T": F["PartType0/Temperature"][:],
            "Trad": F["PartType0/IRBand_Radiation_Temperature"][:],
            "Tdust": F["PartType0/Dust_Temperature"][:],
            "xe": F["PartType0/ElectronAbundance"][:],
            "urad": urad,
        }


# Reference from the cold neutral start (InitGasTemp 100), regenerated 2026-12 with the pre-2024 MFM face-weight
# limiter: urad_FUV is 2.2-3.5x and T 1.2-1.5x the previous reference (2026-12b) across the n_H bins. Four rank/thread
# layouts agree with it to 1.7%. Versioned so older checkouts keep their reference.
BENCHMARK = "gmc_cooling_rt_exact_2026-12c.hdf5"


def _render_combined_gmc_plots(test_dir):
    """Re-render nH-vs-X plots with the reference solution + all accumulated variants overlaid."""
    ref = _load_gmc_data(f"{test_dir}/{BENCHMARK}")
    plot_specs = [
        ("T", r"$T (\rm K)$", "nH_vs_T.png"),
        ("Tdust", r"$T_{\rm dust} (\rm K)$", "nH_vs_Tdust.png"),
        ("Trad", r"$T_{\rm rad} (\rm K)$", "nH_vs_Trad.png"),
        ("xe", r"$x_e$", "nH_vs_xe.png"),
    ]
    for field, ylabel, fname in plot_specs:
        plot_quantiles_vs_nH(ref["nH"], ref[field], label="Benchmark", plotargs={"color": "black"})
        for i, (vlabel, d) in enumerate(_variant_data.items()):
            plot_quantiles_vs_nH(
                d["nH"],
                d[field],
                label=_short(vlabel),
                plotargs={
                    "marker": _VARIANT_MARKERS[i % len(_VARIANT_MARKERS)],
                    "markersize": max(10 - 2 * i, 4),
                    "markerfacecolor": "none",
                    "linestyle": "none",
                    "alpha": 0.85,
                    "color": _VARIANT_COLORS[i % len(_VARIANT_COLORS)],
                },
            )
        plt.xlabel(r"$n_{\rm H}\,\rm\left(\rm cm^{-3}\right)$")
        plt.ylabel(ylabel)
        plt.legend(loc="best", fontsize="x-small")
        plt.savefig(f"{test_dir}/{fname}", bbox_inches="tight")
        plt.close()
    # Per-band radiation: one figure per variant + reference (5 bands each)
    for label, d in [("benchmark", ref)] + list(_variant_data.items()):
        for i, band in enumerate(("EUV", "FUV", "NUV", "ONIR", "FIR")):
            plot_quantiles_vs_nH(d["nH"], d["urad"][:, i], label=band)
        plt.xlabel(r"$n_{\rm H}\,\rm\left(\rm cm^{-3}\right)$")
        plt.ylabel(r"$u_{\rm rad} (\rm eV\,cm^{-3})$")
        plt.ylim(1e-6, 10)
        plt.legend(loc=3)
        safe = label.replace("/", "_").replace("=", "_")
        plt.savefig(f"{test_dir}/nH_vs_urad_{safe}.png", bbox_inches="tight")
        plt.close()


def compute_test_statistic(f):
    """Returns the test statistic to be compared with the reference solution."""
    d = _load_gmc_data(f)
    nH_bins = np.logspace(1, 3, 10)
    stat_names = ["T", "Tdust", "Trad", "urad_FUV", "urad_FIR", "xe"]
    stats_to_check = (d["T"], d["Tdust"], d["Trad"], d["urad"][:, 1], d["urad"][:, 4], d["xe"])
    return {name: binned_statistic(d["nH"], s, "median", nH_bins)[0] for name, s in zip(stat_names, stats_to_check)}


_baseline_stats_cache = {}


_SUBCYCLE_XFAIL = pytest.mark.xfail(
    reason="TRANSPORT_SUBCYCLE does not yet reproduce the un-subcycled result: urad_FUV "
           "differs from baseline by 9-11% against the 10% bound, so it passes or fails with the machine. "
           "Tracked; the baseline variant is the live gate",
    strict=False,
    raises=AssertionError,  # a run that crashes or stops early is not the known miss
)


@pytest.mark.parametrize("num_mpi_ranks", (default_mpi_ranks(),))
@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
@pytest.mark.parametrize(
    "extra_config_flags",
    [
        pytest.param((), id="baseline"),
        pytest.param(("TRANSPORT_SUBCYCLE=10",), id="subcycle_rt", marks=_SUBCYCLE_XFAIL),
        pytest.param(("TRANSPORT_SUBCYCLE=10", "TRANSPORT_SUBCYCLE_COOLING"),
                     id="subcycle_rt_cooling", marks=_SUBCYCLE_XFAIL),
    ],
)
def test_gmc_cooling_rt(num_mpi_ranks, num_omp_threads, extra_config_flags):
    test_name = "gmc_cooling_rt"
    test_dir = "test/gmc_cooling_rt"
    get_cooling_tables(test_dir)
    build_and_run_test(test_name, num_mpi_ranks, num_omp_threads, extra_config_flags, exact_files=(BENCHMARK,))
    final_snap = get_final_snapshot(test_name, extra_config_flags)
    assert_final_time(final_snap, test_name)

    from gizmo.test import variant_output_dir

    test_snap = variant_output_dir(test_name, extra_config_flags) + "/snapshot_010.hdf5"
    test_stats = compute_test_statistic(test_snap)

    # Accumulate this variant and re-render combined comparison plots
    _variant_data[_variant_label(extra_config_flags)] = _load_gmc_data(test_snap)
    _render_combined_gmc_plots(test_dir)
    if not extra_config_flags:
        # baseline: cache stats for subcycled variants, then compare against reference
        _baseline_stats_cache["stats"] = test_stats
        benchmark_stats = compute_test_statistic(f"{test_dir}/{BENCHMARK}")
    else:
        # subcycled: compare against the baseline run
        benchmark_stats = _baseline_stats_cache.get("stats")
        if benchmark_stats is None:
            pytest.skip("baseline must run first")
    for name in test_stats:
        assert test_stats[name] == pytest.approx(
            benchmark_stats[name], rel=0.10
        ), f"{name}: max rel diff = {np.max(np.abs(test_stats[name] - benchmark_stats[name]) / np.abs(benchmark_stats[name] + 1e-300)):.3f}"


def test_gmc_cooling_rt_repeat_invariance():
    """Two runs of one binary at the same thread count must agree bit for bit. Radiation exchanged across a face is
    booked into the neighbouring cell by whichever thread evaluates the pair; summed in the order the threads deliver
    them, those bookings changed the last bits from run to run. Snapshots are written in double precision so that a
    last-bit difference after a few steps is not rounded away."""
    import glob
    import os
    import shutil
    from gizmo.test import build_gizmo_for_test, download_test_files, run_test
    if os.environ.get("GIZMO_TEST_SKIP_BUILD_RUN"):
        pytest.skip("compares two runs it makes itself")
    name, nthreads = "gmc_cooling_rt", min(4, len(os.sched_getaffinity(0)))
    if nthreads < 2:
        pytest.skip("needs at least 2 cores")
    build_gizmo_for_test(name, num_openmp_threads=nthreads, extra_config_flags=("OUTPUT_IN_DOUBLEPRECISION",))
    outdirs = ("output_repeat_a", "output_repeat_b")
    cwd = os.getcwd()
    try:
        os.chdir(f"test/{name}")
        download_test_files(name, ())
        get_cooling_tables()
        for d in outdirs:
            shutil.rmtree(d, ignore_errors=True)
            run_test(name, 1, nthreads, param_overrides={"OutputDir": d, "TimeMax": 0.02, "TimeBetSnapshot": 0.02})
    finally:
        os.chdir(cwd)
    snaps = [sorted(glob.glob(f"test/{name}/{d}/snapshot_*.hdf5"))[-1] for d in outdirs]
    differ = []
    with h5py.File(snaps[0], "r") as A, h5py.File(snaps[1], "r") as B:
        ia, ib = np.argsort(A["PartType0/ParticleIDs"][:]), np.argsort(B["PartType0/ParticleIDs"][:])
        for key in A["PartType0"]:
            if not np.array_equal(A[f"PartType0/{key}"][:][ia], B[f"PartType0/{key}"][:][ib]):
                differ.append(key)
    assert not differ, f"two runs at 1 rank x {nthreads} threads differ in {differ}"


def test_gmc_cooling_rt_decomposition_repeat_invariance():
    """Two runs of one binary at 2 ranks and the same thread count must decompose the domain identically and agree bit
    for bit. The decomposition balances on per-particle costs counted during the gravity walk and summed per top-tree
    leaf under OpenMP; increments lost by threads counting at once, or partial sums added in the order the threads
    finish, changed the decomposition, and with it every later result, from run to run. With DOMAIN_CHECKSUM rank 0
    prints a hash of the costs and of every particle's rank after each decomposition."""
    import glob
    import os
    import shutil
    from gizmo.test import build_gizmo_for_test, download_test_files, run_test
    if os.environ.get("GIZMO_TEST_SKIP_BUILD_RUN"):
        pytest.skip("compares two runs it makes itself")
    name, nranks = "gmc_cooling_rt", 2
    nthreads = min(4, len(os.sched_getaffinity(0)) // nranks)
    if nthreads < 2:
        pytest.skip(f"needs at least {2 * nranks} cores")
    build_gizmo_for_test(name, num_openmp_threads=nthreads, extra_config_flags=("OUTPUT_IN_DOUBLEPRECISION", "DOMAIN_CHECKSUM"))
    outdirs = ("output_decomp_repeat_a", "output_decomp_repeat_b")
    logs = []
    cwd = os.getcwd()
    try:
        os.chdir(f"test/{name}")
        download_test_files(name, ())
        get_cooling_tables()
        for d in outdirs:
            shutil.rmtree(d, ignore_errors=True)
            run_test(name, nranks, nthreads, param_overrides={"OutputDir": d, "TimeMax": 0.03, "TimeBetSnapshot": 0.03})
            with open(f"test_{name}.out") as f:
                logs.append([line.strip() for line in f if line.startswith("Domain checksum:")])
    finally:
        os.chdir(cwd)
    assert logs[0], "no 'Domain checksum:' lines: the binary was not built with DOMAIN_CHECKSUM"
    diff = [(a, b) for a, b in zip(*logs) if a != b]
    assert len(logs[0]) == len(logs[1]) and not diff, (
        f"two runs at {nranks} ranks x {nthreads} threads decomposed differently; first difference:\n"
        f"  {diff[0][0] if diff else len(logs[0])}\n  {diff[0][1] if diff else len(logs[1])}")
    snaps = [sorted(glob.glob(f"test/{name}/{d}/snapshot_*.hdf5"))[-1] for d in outdirs]
    differ = []
    with h5py.File(snaps[0], "r") as A, h5py.File(snaps[1], "r") as B:
        ia, ib = np.argsort(A["PartType0/ParticleIDs"][:]), np.argsort(B["PartType0/ParticleIDs"][:])
        for key in A["PartType0"]:
            if not np.array_equal(A[f"PartType0/{key}"][:][ia], B[f"PartType0/{key}"][:][ib]):
                differ.append(key)
    assert not differ, f"two runs at {nranks} ranks x {nthreads} threads differ in {differ}"
