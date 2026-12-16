"""Shared procedure for the HII_region test family.

This module is the single source of truth for the HII-region test *procedure*:
loading snapshots, computing radial profiles, the physical temperature check, the
plots, and the build+run+check driver. The concrete tests

  - HII_region            (baseline: full RT band set)
  - HII_region_subcycle   (TRANSPORT_SUBCYCLE variants vs baseline)
  - HII_region_simple     (ionizing band only, radiation pressure off)

each supply their own Config.sh / params and call into here, so the analysis and
assertions stay identical across variants. It is a plain (non-test_*) module so it
can be imported from sibling test directories without pytest collection clashes.
"""

import numpy as np
import h5py
from glob import glob
from matplotlib import pyplot as plt
from scipy.stats import binned_statistic
from scipy.optimize import curve_fit
from pathlib import Path
from gizmo.test import (
    build_and_run_test,
    get_cooling_tables,
    get_final_snapshot,
    assert_final_time,
    variant_output_dir,
)

# Directory of the canonical HII_region test (this file lives there); it owns the ICs
# and cooling tables that the derived tests share.
HII_REGION_DIR = Path(__file__).parent
HII_REGION_NAME = "HII_region"

# Mass-weighted temperature of the photoionized gas (HII fraction above T_HII_ION_MIN) at TimeMax, measured with the
# references below, +-10%. Cloudy with the same blackbody gives 7100-7200 K at n_H = 1e3 where GIZMO gives 6730 K: the
# band-averaged photoheating is 3.0 eV per recombination against Cloudy's 4.5 eV, partly offset by weaker metal cooling.
T_HII_REFERENCE = {"HII_region": 6570.0, "HII_region_subcycle": 6570.0, "HII_region_simple": 6210.0}
T_HII_WINDOW = 0.10
T_HII_ION_MIN = 0.9

# Share of the hydrogen recombinations that must happen in gas warmer than T_WARM_REC. Cold, partly ionized front cells
# recombining at the high cold-gas rate wall off the ionizing photons: without the HII-front defaults these tests had
# 4-13% warm, with them 94-100%.
T_WARM_REC = 5000.0
WARM_REC_MIN = 0.9

# Median dust temperature of the neutral gas must stay below this. That dust sits near radiative equilibrium with the
# background and the star's attenuated light (tens of K), well below both the ~310 K gas and the gas floor MinGasTemp
# (500 K), which does not apply to dust. Builds without RT_INFRARED write no dust temperature and skip the check.
T_DUST_NEUTRAL_MAX = 100.0

# Size, ionized mass and radial momentum of the HII region at TimeMax, measured with the STARFORGE HII-front defaults
# (case-B interpolation, front line masking, H2 photoionization, no per-kick optical-depth cap) and the Mach-5 ambient
# (MinGasTemp 500, which floors the gas only). Repeat runs agree bit for bit; 2 and 4 ranks x 2 threads agree to 0.25%
# (HII_region), 4 and 48 ranks x 2 threads to 0.2% (HII_region_simple). r_IF ~ Q^(1/3), so 4% in r_IF is 12% in the
# ionizing photon rate. Against a 1D spherical calculation with the same physics and reduced speed of light,
# HII_region_simple has 0.97 of its shell radius, 0.80 of its ionized mass and 0.87 of its radial momentum.
# HII_region_subcycle's baseline is the HII_region build and parameter file.
HII_REGION_REFERENCE = {
    #                     r_IF (pc), ionized mass (Msun), radial momentum (Msun km/s)
    "HII_region":        (6.79, 766.0, 2.15e4),
    "HII_region_subcycle": (6.79, 766.0, 2.15e4),
    "HII_region_simple": (6.49, 720.0, 1.74e4),
}
HII_REGION_WINDOW = (0.04, 0.10, 0.10)  # relative half-widths, same order

# Radial bins for profile statistics
R_BINS = np.logspace(-0.5, 0.9, 20)  # ~0.3 to ~8 pc
R_BIN_CENTERS = np.sqrt(R_BINS[:-1] * R_BINS[1:])

_VARIANT_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]
_VARIANT_COLORS = ["C0", "C2", "C1", "C3", "C4", "C5", "C6", "C7"]


# --------------------------------------------------------------------------------------
# Input setup (ICs + cooling tables)
# --------------------------------------------------------------------------------------
def generate_ics():
    """Generate the canonical HII_region ICs in HII_REGION_DIR.

    Regenerates whenever the IC is absent OR older than its generator
    (make_HII_region_ics.py), so an edit to the generator (e.g. changing the stellar
    mass) always takes effect instead of silently reusing a stale IC left over from a
    previous checkout or run. A fresh clone has no IC (it is gitignored) and so always
    regenerates from the committed generator."""
    import sys
    ic_file = HII_REGION_DIR / f"{HII_REGION_NAME}_ics.hdf5"
    generator = HII_REGION_DIR / "make_HII_region_ics.py"
    stale = (not ic_file.exists()) or (ic_file.stat().st_mtime < generator.stat().st_mtime)
    if stale:
        if str(HII_REGION_DIR) not in sys.path:
            sys.path.insert(0, str(HII_REGION_DIR))
        from make_HII_region_ics import make_HII_region_ics
        make_HII_region_ics(str(ic_file))


def prepare_inputs(test_dir, test_name):
    """Ensure the ICs and cooling tables needed to run <test_name> exist in test_dir.

    For the canonical HII_region this generates them in place. For a derived test
    (different directory) it symlinks the ICs and cooling tables back to HII_region,
    so every variant runs on byte-identical inputs without duplicating large files."""
    test_dir = Path(test_dir)
    generate_ics()                        # make sure the shared source IC exists
    get_cooling_tables(str(HII_REGION_DIR))
    if test_dir.resolve() == HII_REGION_DIR.resolve():
        get_cooling_tables(str(test_dir))
        return
    # derived test: symlink shared inputs from HII_region
    links = {
        f"{test_name}_ics.hdf5": HII_REGION_DIR / f"{HII_REGION_NAME}_ics.hdf5",
        "spcool_tables": HII_REGION_DIR / "spcool_tables",
        "TREECOOL": HII_REGION_DIR / "TREECOOL",
    }
    for name, target in links.items():
        link = test_dir / name
        if not target.exists():
            continue
        if link.is_symlink() or link.exists():
            continue
        link.symlink_to(Path("..") / HII_REGION_NAME / target.name)


# --------------------------------------------------------------------------------------
# Profiles
# --------------------------------------------------------------------------------------
def compute_profiles(snap_file):
    """Load a snapshot and compute radial (binned-median) profiles of xe, urad_NUV,
    urad_ONIR, and T. Robust to the reduced band set of the 'simple' config: if the
    non-ionizing bands are absent (PhotonEnergy is 1-D / single band), the urad_NUV and
    urad_ONIR profiles come back as NaN rather than raising."""
    from astropy import units as u
    code_to_evcm3 = (u.km**2 / u.s**2 * u.Msun / u.pc**3).to(u.eV / u.cm**3)

    with h5py.File(snap_file, "r") as F:
        pos = F["PartType0/Coordinates"][:]
        star_pos = F["PartType5/Coordinates"][0]
        r = np.linalg.norm(pos - star_pos, axis=1)
        xe = F["PartType0/ElectronAbundance"][:]
        T_gas = F["PartType0/Temperature"][:]
        rho = F["PartType0/Density"][:]
        mass = F["PartType0/Masses"][:]
        x_hii = F["PartType0/HII"][:]
        photon_energy = F["PartType0/PhotonEnergy"][:]

    # Band indices (full config): 0=EUV, 1=FUV, 2=NUV, 3=ONIR, 4=FIR. The 'simple'
    # config keeps only the ionizing band, so PhotonEnergy may be 1-D.
    n_bands = photon_energy.shape[1] if photon_energy.ndim > 1 else 1
    if photon_energy.ndim > 1:
        urad_eV_cm3 = photon_energy * (rho / mass)[:, None] * code_to_evcm3
    else:
        urad_eV_cm3 = None

    def _band(idx):
        if urad_eV_cm3 is None or idx >= n_bands:
            return np.full(r.shape, np.nan)
        return urad_eV_cm3[:, idx]

    urad_NUV, urad_ONIR = _band(2), _band(3)
    stat_names = ["xe", "urad_NUV", "urad_ONIR", "T"]
    stat_data = [xe, urad_NUV, urad_ONIR, T_gas]
    profiles = {
        name: binned_statistic(r, data, "median", R_BINS)[0]
        for name, data in zip(stat_names, stat_data)
    }
    profiles["_r"] = r
    profiles["_xe"] = xe
    profiles["_urad_NUV"] = urad_NUV
    profiles["_urad_ONIR"] = urad_ONIR
    profiles["_T"] = T_gas
    profiles["_m"] = mass
    profiles["_hii"] = x_hii
    profiles["_rho"] = rho
    return profiles


def hii_ionized_temperature(profiles, x_min=T_HII_ION_MIN):
    """Mass-weighted temperature of the cells with HII fraction above x_min."""
    sel = profiles["_hii"] > x_min
    if not sel.any():
        return np.nan
    m = profiles["_m"][sel].astype(np.float64)
    return float(np.sum(m * profiles["_T"][sel]) / np.sum(m))


def assert_hii_temperature(profiles, test_name):
    """The mass-weighted temperature of the photoionized gas must sit within T_HII_WINDOW of
    the test's reference: catches the too-hot regime (missing nebular cooling and/or an
    over-hard ionizing band -> tens of kK) as well as over-cooling and changes to the
    photoheating. The peak of the binned-median T(r) profile is printed only: the
    innermost bins hold a few cells left in the evacuated cavity, whose equilibrium
    temperature rises as their density falls (dust photoelectric heating), so the peak
    follows how far the cavity has emptied rather than the thermal balance."""
    T_ion = hii_ionized_temperature(profiles)
    ref = T_HII_REFERENCE[test_name]
    print(f"HII-region temperature: mass-weighted over HII > {T_HII_ION_MIN:g} {T_ion:.0f} K "
          f"(peak of the binned-median profile {np.nanmax(profiles['T']):.0f} K)")
    assert abs(T_ion / ref - 1) <= T_HII_WINDOW, \
        f"mass-weighted temperature of the photoionized gas {T_ion:.0f} K against {ref:.0f} K (allowed +-{T_HII_WINDOW:.0%})"
    return T_ion


def warm_recombination_share(profiles, T_warm=T_WARM_REC):
    """Share of the case-B recombinations (alpha_B(T) n_e n_HII V per cell) in gas warmer than T_warm."""
    T = profiles["_T"].astype(np.float64)
    lam = 315614.0 / T
    alpha_B = lam**1.5 / (1 + (lam / 2.740)**0.407)**2.242  # Hui & Gnedin 1997, up to a constant factor
    rec = alpha_B * profiles["_xe"].astype(np.float64) * profiles["_hii"].astype(np.float64) \
        * profiles["_rho"].astype(np.float64) * profiles["_m"].astype(np.float64)
    return float(rec[T > T_warm].sum() / rec.sum())


def assert_warm_recombination(profiles):
    share = warm_recombination_share(profiles)
    print(f"recombinations in gas above {T_WARM_REC:.0f} K: {share:.3f}")
    assert share >= WARM_REC_MIN, \
        f"only {share:.1%} of the recombinations are in gas above {T_WARM_REC:.0f} K (need {WARM_REC_MIN:.0%})"
    return share


def assert_neutral_dust_temperature(snap_file):
    with h5py.File(snap_file, "r") as F:
        g = F["PartType0"]
        if "Dust_Temperature" not in g:
            return None
        neutral = g["HII"][:] < 0.05
        Td = np.median(g["Dust_Temperature"][:][neutral])
        T_gas = np.median(g["Temperature"][:][neutral])
    print(f"neutral gas: median dust temperature {Td:.4g} K, median gas temperature {T_gas:.4g} K")
    assert Td < T_DUST_NEUTRAL_MAX, \
        f"median dust temperature of the neutral gas {Td:.4g} K (gas {T_gas:.4g} K), need < {T_DUST_NEUTRAL_MAX:g} K"
    return Td


def hii_region_size_mass_momentum(snap_file):
    """(r_IF in pc, ionized hydrogen mass in Msun, radial momentum of the gas about the star in Msun km/s)."""
    _, r_if = compute_ifront_radius(snap_file)
    with h5py.File(snap_file, "r") as F:
        g = F["PartType0"]
        m, v = g["Masses"][:].astype(np.float64), g["Velocities"][:].astype(np.float64)
        x = g["Coordinates"][:].astype(np.float64) - F["PartType5/Coordinates"][0]
        x_hii = g["HII"][:].astype(np.float64)
    r = np.linalg.norm(x, axis=1)
    return r_if, float(np.sum(m * x_hii)), float(np.sum(m * np.sum(v * x, axis=1) / r))


def assert_hii_region_size_mass_momentum(test_name, snap_file):
    measured = hii_region_size_mass_momentum(snap_file)
    names = ("ionization-front radius", "ionized mass", "radial momentum")
    print(f"{test_name}: r_IF {measured[0]:.3f} pc, ionized mass {measured[1]:.1f} Msun, radial momentum {measured[2]:.4g} Msun km/s")
    bad = [f"{n} {x:.4g} against {ref:.4g} (allowed +-{w:.0%})" for n, x, ref, w in
           zip(names, measured, HII_REGION_REFERENCE[test_name], HII_REGION_WINDOW) if not abs(x / ref - 1) <= w]
    assert not bad, f"{test_name}: " + "; ".join(bad)
    return measured


def assert_subcycle_matches_baseline(base, var, base_rif, var_rif, rel=0.1, rif_rel=0.1, min_bins=3):
    """A subcycled variant must reproduce the non-subcycled baseline.

    Compares xe only on radial bins that are finite AND ionized (xe > 0.5) in BOTH runs,
    and checks the ionization-front position separately via its radius. This is robust to
    two features of the (30 Msun) setup that a naive per-bin comparison chokes on:
      - the evacuated interior leaves the innermost bins empty -> binned_statistic returns
        NaN there, which is neither a match nor a meaningful mismatch;
      - the single ionization-front bin has xe swinging 1->0, so a sub-bin difference in
        front position blows up the per-bin relative diff even when the front *position*
        (r_IF) agrees to a few percent.
    The interior xe and r_IF together pin down "does subcycling change the answer?" without
    the binning artifacts. (Cross-variant urad/T are still shown in the comparison plots.)"""
    interior = (np.isfinite(base["xe"]) & (base["xe"] > 0.5)
                & np.isfinite(var["xe"]) & (var["xe"] > 0.5))
    n = int(interior.sum())
    assert n >= min_bins, \
        f"only {n} ionized-interior bins common to baseline & variant (need >= {min_bins})"
    b, v = base["xe"][interior], var["xe"][interior]
    assert np.allclose(v, b, rtol=rel), \
        f"interior xe max rel diff = {np.max(np.abs(v - b) / np.abs(b)):.3f} > {rel}"
    assert np.isfinite(base_rif) and np.isfinite(var_rif), \
        f"ionization-front radius not found (baseline={base_rif}, variant={var_rif})"
    assert abs(var_rif - base_rif) <= rif_rel * base_rif, \
        f"ionization-front radius {var_rif:.2f} pc vs baseline {base_rif:.2f} pc (> {rif_rel:.0%} apart)"


# --------------------------------------------------------------------------------------
# Plots
# --------------------------------------------------------------------------------------
def _short(label, maxlen=30):
    return label if len(label) <= maxlen else label[: maxlen - 3] + "..."


def plot_quantiles_vs_r(r, quantity, r_bins=R_BINS, label=None, marker=None, markersize=6, **plotargs):
    quantiles = [binned_statistic(r, quantity, lambda x: np.percentile(x, q), r_bins)[0] for q in (16, 50, 84)]
    centers = np.sqrt(r_bins[1:] * r_bins[:-1])
    if marker is not None:
        plt.loglog(centers, quantiles[1], marker=marker, markersize=markersize, markerfacecolor="none",
                   linestyle="none", label=label, alpha=0.8, **plotargs)
    else:
        plt.loglog(centers, quantiles[1], label=label, **plotargs)
    plt.fill_between(centers, quantiles[0], quantiles[2], alpha=0.15, **plotargs)


def make_temperature_snapshot_plot(label, output_dir, test_dir):
    """Plot T vs r for every snapshot in output_dir, colored by simulation time."""
    snaps = sorted(glob(f"{output_dir}/snapshot_*.hdf5"))
    if not snaps:
        return
    times = []
    for s in snaps:
        with h5py.File(s, "r") as F:
            times.append(float(F["Header"].attrs["Time"]))
    tmin, tmax = min(times), max(times)
    fig, ax = plt.subplots()
    cmap = plt.cm.viridis
    for s, t in zip(snaps, times):
        with h5py.File(s, "r") as F:
            if "PartType5" not in F:
                continue
            pos = F["PartType0/Coordinates"][:]
            star_pos = F["PartType5/Coordinates"][0]
            r = np.linalg.norm(pos - star_pos, axis=1)
            T_gas = F["PartType0/Temperature"][:]
        color = cmap((t - tmin) / max(tmax - tmin, 1e-30))
        T_med = binned_statistic(r, T_gas, "median", R_BINS)[0]
        valid = np.isfinite(T_med) & (T_med > 0)
        if valid.any():
            ax.loglog(R_BIN_CENTERS[valid], T_med[valid], color=color, alpha=0.8)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(tmin, tmax))
    plt.colorbar(sm, ax=ax, label=r"$t$ (code units)")
    ax.set_xlabel(r"$r\;(\rm pc)$")
    ax.set_ylabel(r"$T\;(\rm K)$")
    ax.set_title(label)
    fig.savefig(str(Path(test_dir) / f"T_vs_r_snapshots_{label.replace('+','_')}.png"), bbox_inches="tight")
    plt.close(fig)


def make_comparison_plots(all_profiles, test_dir):
    """Generate comparison plots across all variants (xe, urad, T vs r)."""
    plot_configs = [
        ("xe", r"$x_e$", "xe"),
        ("urad_NUV", r"$u_{\rm rad,\,NUV}\;(\rm eV\,cm^{-3})$", "urad_NUV"),
        ("urad_ONIR", r"$u_{\rm rad,\,ONIR}\;(\rm eV\,cm^{-3})$", "urad_ONIR"),
        ("T", r"$T\;(\rm K)$", "T"),
    ]
    for field, ylabel, fname in plot_configs:
        for i, (label, profiles) in enumerate(all_profiles.items()):
            ms = 10 - 2 * i
            plot_quantiles_vs_r(
                profiles["_r"], profiles[f"_{field}"], label=_short(label),
                marker=_VARIANT_MARKERS[i % len(_VARIANT_MARKERS)], markersize=max(ms, 4),
                color=_VARIANT_COLORS[i % len(_VARIANT_COLORS)],
            )
        plt.xlabel(r"$r\;(\rm pc)$")
        plt.ylabel(ylabel)
        plt.legend(loc="best", fontsize="x-small")
        plt.savefig(str(Path(test_dir) / f"r_vs_{fname}.png"), bbox_inches="tight")
        plt.close()


def _ionization_sigmoid(r, r_if, w):
    """Ionization fraction vs radius: ~1 (ionized) inside, ~0 (neutral) outside, crossing
    0.5 at the I-front radius r_if with transition width w. The argument is clipped so the
    exp can't overflow on cells far from the front."""
    return 1.0 / (1.0 + np.exp(np.clip((r - r_if) / w, -50.0, 50.0)))


def _ifront_bin_guess(r, hii):
    """Bin-interpolated radius where the binned-mean ionization fraction crosses 0.5
    (log-linear interpolation between bin centers). NaN if there is no clean crossing.
    Used to seed the sigmoid fit in compute_ifront_radius."""
    mean_hii, _, _ = binned_statistic(r, hii, "mean", R_BINS)
    valid = np.isfinite(mean_hii)
    if valid.sum() < 2:
        return np.nan
    mh, cc = mean_hii[valid], R_BIN_CENTERS[valid]
    above = mh >= 0.5
    if not above.any() or above.all():
        return np.nan
    idx = np.where(above[:-1] & ~above[1:])[0]
    if len(idx) == 0:
        return np.nan
    i = idx[-1]
    x0, x1 = np.log(cc[i]), np.log(cc[i + 1])
    y0, y1 = mh[i], mh[i + 1]
    return np.exp(x0 + (0.5 - y0) * (x1 - x0) / (y1 - y0))


def compute_ifront_radius(snap_file):
    """Return (time, r_ifront) for a snapshot. r_ifront is the ionization-front radius from
    a sigmoid fit of the ionization fraction (PartType0/HII) vs radius, seeded at the
    bin-interpolated 50% crossing. Falls back to the bin guess if the fit fails, and returns
    NaN if there is no usable front (no clean 0.5 crossing)."""
    with h5py.File(snap_file, "r") as F:
        time = float(F["Header"].attrs["Time"])
        if "PartType5" not in F or "PartType0/HII" not in F:
            return time, np.nan
        pos = F["PartType0/Coordinates"][:]
        star_pos = F["PartType5/Coordinates"][0]
        r = np.linalg.norm(pos - star_pos, axis=1)
        hii = F["PartType0/HII"][:]
    guess = _ifront_bin_guess(r, hii)
    if not np.isfinite(guess):
        return time, np.nan
    # Fit a sigmoid to the (unbinned) ionization fraction vs radius, seeded at the bin guess.
    try:
        popt, _ = curve_fit(
            _ionization_sigmoid, r, hii,
            p0=[guess, 0.1 * guess],
            bounds=([R_BINS[0], 1e-3], [R_BINS[-1], R_BINS[-1]]),
            maxfev=10000,
        )
        r_if = float(popt[0])
    except (RuntimeError, ValueError):
        r_if = guess
    return time, r_if


def compute_ifront_evolution(test_name, extra_config_flags=()):
    """Compute (times, r_ifront) over all snapshots in the variant output directory."""
    snaps = sorted(glob(f"{variant_output_dir(test_name, extra_config_flags)}/snapshot_*.hdf5"))
    times, radii = [], []
    for s in snaps:
        t, r = compute_ifront_radius(s)
        times.append(t)
        radii.append(r)
    return np.array(times), np.array(radii)


def make_ifront_evolution_plot(all_evo, test_dir):
    """Plot ionization-front radius vs time for each flag combination."""
    plt.figure()
    for label, (times, radii) in all_evo.items():
        plt.plot(times, radii, marker="o", label=label)
    plt.xlabel(r"$t$ (code units)")
    plt.ylabel(r"$r_{\rm IF}$ (pc)")
    plt.legend()
    plt.savefig(str(Path(test_dir) / "ifront_evolution.png"), bbox_inches="tight")
    plt.close()


# --------------------------------------------------------------------------------------
# Build + run + check driver
# --------------------------------------------------------------------------------------
def run_variant(test_name, test_dir, num_mpi_ranks, num_omp_threads, extra_config_flags=()):
    """Build+run one variant, validate the final snapshot, compute profiles, assert the neutral gas's dust temperature,
    the HII-region temperature and warm recombination, and emit the per-snapshot T(r) plot plus the I-front-position-
    vs-time plot for this variant. Returns (profiles, label, ifront_evolution), where
    ifront_evolution is the (times, radii) tuple from compute_ifront_evolution."""
    prepare_inputs(test_dir, test_name)
    build_and_run_test(test_name, num_mpi_ranks, num_omp_threads, extra_config_flags)
    final_snap = get_final_snapshot(test_name, extra_config_flags)
    assert_final_time(final_snap, test_name)
    with h5py.File(final_snap, "r") as F:
        assert "PartType5" in F, "Star particle missing from final snapshot"
    assert_neutral_dust_temperature(final_snap)

    profiles = compute_profiles(final_snap)
    assert_hii_temperature(profiles, test_name)
    assert_warm_recombination(profiles)
    if not extra_config_flags and test_name in HII_REGION_REFERENCE:
        assert_hii_region_size_mass_momentum(test_name, final_snap)

    label = "+".join(extra_config_flags) if extra_config_flags else "baseline"
    make_temperature_snapshot_plot(label, variant_output_dir(test_name, extra_config_flags), test_dir)
    # I-front position vs time for this variant (every HII test gets this plot; a multi-variant
    # test like the subcycle one overwrites it with a combined plot using the returned evolutions).
    ifront_evolution = compute_ifront_evolution(test_name, extra_config_flags)
    make_ifront_evolution_plot({label: ifront_evolution}, test_dir)
    return profiles, label, ifront_evolution
