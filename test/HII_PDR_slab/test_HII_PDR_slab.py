"""HII_PDR_slab: a plane-parallel HII region and PDR relaxing to equilibrium in frozen gas, with the STARFORGE default
HII-region thermochemistry (SINGLE_STAR_RT_DEFAULTS with RT_CHEM_PHOTOION): the unresolved-front line masking
RT_PHOTOION_FRONT_LINE_MASKING, case A/B recombination RT_PHOTOION_RECOMB_CASEB (case B where the transported radiation
does the ionizing), H2 photoionization RT_CHEM_PHOTOION_H2, and the refractory depletion of the cooling tables.

Setup (make_HII_PDR_slab_ics.py): the HII_region test's 30 Msun ZAMS star at the centre of a 2 pc periodic 1D line of
neutral solar-metallicity gas at n_H = 1e3, frozen (FREEZE_HYDRO_FULL), full STARFORGE band set,
reduced speed of light 300 km/s, radiation leaving and the background entering at the ends of the line
(RT_OPEN_BOX_BOUNDARY: in 1D every cell has y = z = 0, so the default edge-layer reset to the background would hit every
cell). Each side sees a flux Phi = Q / (2 pc^2). The run lasts 10 kyr: the ionization front settles within ~5 kyr (the
recombination time in the HII region is ~150 yr); the H2 fraction of the PDR, with a formation time of ~1 Myr, does not.
MinGasTemp stays 2.73 here, unlike the HII_region tests' 500: the gas is frozen, so there is no shell to set a Mach
number for.

The cell size sets where the front masking sits: tau_cell = sigma n_H dx = 31 (dx = 0.003 pc), so the weight
f_mixed = min(1, 17.7 / tau_cell) = 0.57 is in its interior and both the masked and the unmasked parts of the cooling
are exercised.

Q is the star's ionizing photon rate as the code injects it (ionizing_photon_rate below).

Checks, all on the second half of the run:
  ionization balance: recombinations per side balance Phi, less what dust absorbs;
  Stromgren depth and equilibrium: at every snapshot the front (x_HII = 0.5) sits at Phi / (alpha_B(T_HII) n_e n_H). The
    front does not settle to a point: in every front treatment, trunk included, it jitters by about +-2% of its depth
    without drifting, so the check is per snapshot rather than on the motion;
  PDR: the ionizing band stops at the front, the photoelectric band passes it (dust optical depth below 3 over 0.2 pc;
    measured 1.8).
Plots: temperature, band energy densities and chemistry against depth (HII_PDR_slab_profiles.png)."""

import sys
from glob import glob
from pathlib import Path

import h5py
import numpy as np
import pytest
from gizmo.test import build_and_run_test, get_final_snapshot, assert_final_time, default_mpi_ranks, get_cooling_tables

TEST_NAME = "HII_PDR_slab"
TEST_DIR = Path(__file__).parent
sys.path.insert(0, str(TEST_DIR))
from make_HII_PDR_slab_ics import make_HII_PDR_slab_ics, X_H, PC_CM, MSUN_G, PROTONMASS_CGS  # noqa: E402

N_H, DX = 1e3, 0.003
SIGMA_HI = 3.368e-18                      # ionizing band's cross-section for this star (printed in gizmo.out)
EV_ERG, EGY_UNIT = 1.602177e-12, MSUN_G * 1e10
BANDS = ("ionizing", "photoelectric", "NUV", "optical-NIR", "IR")
TOL_BALANCE = 0.05     # recombinations / Phi
TOL_STROMGREN = 0.05   # front depth / Stromgren depth, every snapshot of the second half (worst measured 0.025)
MIN_FUV_PAST = 0.05    # photoelectric band 0.2 pc past the front / at the front (measured 0.16-0.18)


def alpha_B(T):
    """case-B H recombination coefficient (Hui & Gnedin 1997), as RT_PHOTOION_RECOMB_CASEB uses"""
    lam = 315614.0 / T
    return 2.753e-14 * lam**1.5 / (1 + (lam / 2.740) ** 0.407) ** 2.242


def load(snap):
    with h5py.File(snap, "r") as F:
        g, s = F["PartType0"], F["PartType5"]
        d = {k: g[k][:].astype(float) for k in ("Temperature", "ElectronAbundance", "HII", "Masses", "Density", "MolecularMassFraction")}
        d["E"] = g["PhotonEnergy"][:].astype(float)
        d["x"] = g["Coordinates"][:, 0] - s["Coordinates"][0, 0]
        d["t"] = float(F["Header"].attrs["Time"])
    d["nH"] = X_H * d["Density"] * MSUN_G / PC_CM**3 / PROTONMASS_CGS
    d["dx"] = d["Masses"] / d["Density"] * PC_CM                                    # cm
    d["u"] = d["E"] / (d["Masses"] / d["Density"])[:, None] * EGY_UNIT / PC_CM**3 / EV_ERG   # eV/cm^3 per band
    d["rec"] = alpha_B(d["Temperature"]) * d["ElectronAbundance"] * d["HII"] * d["nH"]**2 * d["dx"]   # per cm^2 per s
    return d


def side(d, sgn=1):
    k = np.sign(d["x"]) == sgn
    o = np.argsort(np.abs(d["x"][k]))
    return {key: (v[k][o] if isinstance(v, np.ndarray) and len(v) == len(k) else v) for key, v in d.items()} | {"depth": np.abs(d["x"][k][o])}


def front_depth(d):
    """depth [pc] of x_HII = 0.5, averaged over the two sides"""
    return np.mean([np.interp(0.5, side(d, s)["HII"][::-1], side(d, s)["depth"][::-1]) for s in (-1, 1)])


def planck_cumulative(x):
    """blackbody_lum_frac's fit to the Planck integral from 0 to x = E / k T (radiation/rt_utilities.cc)"""
    if x < 3.40309:
        return 131.4045728599595 * x**3 / (2560. + x * (960. + x * (232. + 39. * x)))
    return 1 - 0.15398973382026504 * (6. + x * (6. + x * (3. + x))) * np.exp(-min(x, 40.))


def ionizing_photon_rate(snap, e_lo=13.6, e_hi=500., t_band=4.0e4):
    """Q [1/s] as the code injects it: the star's blackbody luminosity in the 13.6-500 eV band (stellar_lum_in_band, with
    T_eff from StarLuminosity_Solar and ProtoStellarRadius_inSolar), over the band's photon energy rt_nu_eff_eV, the
    number-weighted mean of a 4e4 K blackbody over the band as rt_get_sigma computes it (radiation/rt_chem.cc)"""
    ev, l_sun, k_ev = 1.60217733e-12, 3.826e33, 8.617e-5            # declarations/constants.h, blackbody_lum_frac
    with h5py.File(snap, "r") as F:
        l_sol, r_sol = float(F["PartType5/StarLuminosity_Solar"][0]), float(F["PartType5/ProtoStellarRadius_inSolar"][0])
    t_eff = 5780. * (l_sol / r_sol**2) ** 0.25
    frac = max(planck_cumulative(e_hi / (k_ev * t_eff)) - planck_cumulative(e_lo / (k_ev * t_eff)), 0.)
    e = e_lo + np.arange(10000) * (e_hi - e_lo) / 9999.
    i_nu = e**3 / np.expm1(e * ev / (1.38066e-16 * t_band))
    nu_eff = np.sum(i_nu) / np.sum(i_nu / e)
    return frac * l_sol * l_sun / (nu_eff * ev)


def plot_profiles(snaps, d_stromgren, fname):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"text.usetex": False, "font.size": 9})
    fig, ax = plt.subplots(3, 1, figsize=(6, 7.5), sharex=True, constrained_layout=True)
    for snap, lw, a in zip(snaps, (0.8, 1.4), (0.4, 1.0)):
        p = side(load(snap))
        ax[0].plot(p["depth"], p["Temperature"], "k", lw=lw, alpha=a, label=f"t = {p['t'] * 977.8:.1f} kyr")
        for k, c in enumerate(("C3", "C4", "C0", "C2", "C1")):
            ax[1].plot(p["depth"], p["u"][:, k], color=c, lw=lw, alpha=a, label=BANDS[k] if lw > 1 else None)
        for key, c, lab in (("HII", "C3", r"$x_{\rm HII}$"), ("ElectronAbundance", "k", r"$x_e = n_e / n_{\rm H}$"),
                            ("MolecularMassFraction", "C0", r"$f_{\rm H_2}$")):
            ax[2].plot(p["depth"], p[key], color=c, lw=lw, alpha=a, label=lab if lw > 1 else None)
    for a_ in ax:
        a_.axvline(d_stromgren, color="0.5", lw=0.8, ls=":")
    ax[0].set(yscale="log", ylabel="T [K]"); ax[0].legend(frameon=False)
    ax[1].set(yscale="log", ylabel=r"band energy density [eV cm$^{-3}$]", ylim=(1e-6, None)); ax[1].legend(frameon=False, ncol=2, fontsize=8)
    ax[2].set(yscale="log", ylabel="abundance", ylim=(1e-8, 2), xlabel="depth from the star [pc]", xlim=(0, None))
    ax[2].legend(frameon=False, fontsize=8)
    fig.savefig(fname, dpi=150)
    plt.close(fig)


@pytest.mark.parametrize("num_mpi_ranks", (default_mpi_ranks(max_ranks=4),))
def test_HII_PDR_slab(num_mpi_ranks):
    get_cooling_tables(str(TEST_DIR))
    ic = TEST_DIR / f"{TEST_NAME}_ics.hdf5"
    if not ic.exists():
        make_HII_PDR_slab_ics(str(ic), dx=DX, n_h=N_H)
    build_and_run_test(TEST_NAME, num_mpi_ranks, 1)
    final = get_final_snapshot(TEST_NAME)
    assert_final_time(final, TEST_NAME)
    out = str(Path(final).parent)
    snaps = sorted(glob(f"{out}/snapshot_*.hdf5"))
    time = lambda f: float(h5py.File(f, "r")["Header"].attrs["Time"])
    late = [s for s in snaps if time(s) >= 0.5 * time(final)]
    tau_cell = SIGMA_HI * N_H * DX * PC_CM
    print(f"tau_cell {tau_cell:.1f}, f_mixed {min(1, 17.7 / tau_cell):.2f}")

    q = np.mean([ionizing_photon_rate(s) for s in late])
    phi = q / (2 * PC_CM**2)
    st = []
    for s in late:
        d = load(s); ion = d["HII"] > 0.9
        t_ion = np.sum(d["Temperature"][ion] * d["rec"][ion]) / d["rec"][ion].sum()
        xe_ion = np.sum(d["ElectronAbundance"][ion] * d["rec"][ion]) / d["rec"][ion].sum()
        st.append((front_depth(d), d["rec"].sum() / 2 / phi, phi / (alpha_B(t_ion) * xe_ion * N_H**2) / PC_CM, t_ion))
    d_if, balance, d_s, t_ion = np.array(st).T
    print(f"Q {q:.4e}/s, rec/Phi {balance.mean():.4f}, d_IF {d_if.mean():.4f} pc, "
          f"Stromgren {d_s.mean():.4f} pc, T_HII {t_ion.mean():.0f} K, front jitter (max - min) {d_if.max() - d_if.min():.2e} pc")
    plot_profiles([late[0], final], d_s.mean(), TEST_DIR / f"{TEST_NAME}_profiles.png")

    assert abs(balance.mean() - 1) < TOL_BALANCE, f"recombinations / Phi = {balance.mean():.3f}"
    worst = np.max(np.abs(d_if / d_s - 1))
    assert worst < TOL_STROMGREN, f"front depth off the Stromgren depth by {worst:.3f} (fronts {d_if}, Stromgren {d_s})"
    p = side(load(final)); dif = front_depth(load(final))
    before, past = np.interp(dif - 0.05, p["depth"], p["u"][:, 0]), np.interp(dif + 0.05, p["depth"], p["u"][:, 0])
    fuv_front, fuv_past = np.interp(dif, p["depth"], p["u"][:, 1]), np.interp(dif + 0.2, p["depth"], p["u"][:, 1])
    assert past < 1e-3 * before, f"ionizing band past the front: {past / before:.2e} of its value inside"
    assert fuv_past > MIN_FUV_PAST * fuv_front, f"photoelectric band 0.2 pc past the front: {fuv_past / fuv_front:.3f} of its value at the front"
