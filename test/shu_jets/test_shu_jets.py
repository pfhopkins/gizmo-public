"""Rotating Shu (1977) collapse with protostellar jets.

Config.sh is the jets-free baseline (STARFORGE defaults, no COOLING); each variant appends
SINGLE_STAR_FB_JETS + JET_DIRECTION_FIXED_Z, one merge treatment, and one eos_flags choice
(COOLING, or COOLING + SINGLE_STAR_FB_RAD for the star's own radiative feedback) via
extra_config_flags. Every run must form exactly one sink, launch a collimated outflow along
the fixed +/-z axis, and produce the accreted-angular-momentum plot.
"""

import os
import shutil
import sys
from glob import glob
from pathlib import Path

import h5py
import numpy as np
import pytest
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator
from meshoid import Meshoid

from gizmo.test import (
    build_and_run_test,
    run_test,
    flush_colorbar,
    assert_final_time,
    get_final_snapshot,
    default_omp_threads,
    default_mpi_ranks,
    parse_params,
    variant_output_dir,
    variant_suffix,
)

TEST_NAME = "shu_jets"
TEST_DIR = Path(__file__).parent
JETS = ("SINGLE_STAR_FB_JETS", "JET_DIRECTION_FIXED_Z")
JETS_NOMERGE = JETS + ("SINK_SPAWN_NO_MERGE",)
JETS_NOMERGE_ALL = JETS + ("PREVENT_PARTICLE_MERGE",)
# Intended production behaviour: a spawned cell persists while still resolving the outflow and
# retires only once it has joined the ambient medium. jets_merge / jets_nomerge bracket it from
# the over- and under-merging sides.
JETS_AMBIENT = JETS + ("SINK_SPAWN_MERGE_WHEN_AMBIENT", "MERGE_SPLIT_LIMIT_KINETIC_DISSIPATION")

# Thermodynamics is a parametrized axis rather than a base-Config choice, so the two regimes are
# directly comparable. ISOTHERMAL is the setup the README documents and matches the shu1977 parent;
# COOLING is the alternative. Base Config.sh sets neither.
# The pre-auto-enable behaviour: retire a spawned cell as soon as it is subsonic wrt whichever
# neighbour the search picks, and permit merges that thermalize most of the energy involved. Keeps
# the merge/wakeup ENERGY fixes on, so this isolates merge permissiveness rather than confounding it
# with the ~23% COM-frame discard and the kick-reversal injection those fixes remove.
JETS_PERMISSIVE = JETS + ("SINK_SPAWN_MERGE_ANY_NEIGHBOR", "MERGE_SPLIT_ALLOW_KINETIC_DISSIPATION")

ISOTHERMAL = ("EOS_GAMMA=1.001", "EOS_ENFORCE_ADIABAT=0.04")
COOLING = ("COOLING", "OUTPUT_COOLRATE_DETAIL")
# Radiative feedback from the protostar itself, on top of COOLING (RAD needs it to mean anything).
RAD = COOLING + ("SINGLE_STAR_FB_RAD",)
# Nominal only: Config.sh sets no EOS_GAMMA, and with COOLING the STARFORGE defaults
# enable EOS_SUBSTELLAR_ISM, so gamma actually varies with the H2 state. Used solely to
# put the angular-momentum plot in units of R_sink*c_s.
GAMMA = 5.0 / 3.0


def generate_ics():
    """Generate the rotating ICs if they aren't already present."""
    ic_file = TEST_DIR / f"{TEST_NAME}_ics.hdf5"
    if not ic_file.exists():
        sys.path.insert(0, str(TEST_DIR))
        from make_shu_jets_ics import make_shu_jets_ics

        make_shu_jets_ics(str(ic_file))
    return ic_file


def ambient_cell_mass():
    """The nominal gas mass resolution, read from the ICs where every cell is identical.

    Not taken from a snapshot: with jets on, the spawned cells sit at 0.1x this mass
    and would drag a median or mean off the ambient value.
    """
    with h5py.File(generate_ics(), "r") as f:
        return float(np.median(f["PartType0/Masses"][:]))


def get_jet_cells(f, m_gas):
    """Mask of gas cells spawned by the jet, identified by their spawn mass.

    Spawned cells all start at exactly Sink_outflow_particlemass (0.1 * m_gas) and can
    then only grow by merging, so anything well under the ambient resolution came from
    the sink.
    """
    return f["PartType0/Masses"][:] < 0.5 * m_gas


def plot_angmom_vs_mass(extra_config_flags=()):
    """Sink specific angular momentum in units of R_sink * c_s, vs sink mass.

    The top axis restates the bottom one as the number of accreted gas cells; z is the
    rotation axis of the initial core, so j_z carries the ordered rotation and j_x, j_y
    are the sampling noise floor.
    """
    m_gas = ambient_cell_mass()
    msink, jvec, m_seed = [], [], None
    for snap in sorted(glob(f"{variant_output_dir(TEST_NAME, extra_config_flags)}/snapshot_*.hdf5")):
        with h5py.File(snap, "r") as f:
            if "PartType5" not in f:
                continue
            c_s = np.sqrt(GAMMA * (GAMMA - 1.0) * np.median(f["PartType0/InternalEnergy"][:]))
            r_sink = float(f["PartType5/Sink_Radius"][:][0])
            m_seed = float(f["PartType5/Sink_InitialMass"][:][0])
            msink.append(float(f["PartType5/Sink_Mass"][:][0]))
            jvec.append(f["PartType5/Sink_Specific_AngMom"][:][0] / (r_sink * c_s))
    msink, jvec = np.array(msink), np.array(jvec)

    ink, muted = "#1c1c1c", "#8a8a8a"
    # validated categorical slots 1-4; magnitude first, then the dominant axis
    series = [
        (r"$|j|$", np.linalg.norm(jvec, axis=1), "#2a78d6"),
        (r"$j_z$", jvec[:, 2], "#eb6834"),
        (r"$j_x$", jvec[:, 0], "#1baf7a"),
        (r"$j_y$", jvec[:, 1], "#eda100"),
    ]

    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    ax.axhline(0.0, color=muted, lw=1.0, zorder=1)
    ax.axhline(1.0, color=muted, lw=1.0, ls=(0, (4, 3)), zorder=1)
    ax.text(
        msink[0], 1.02, "centrifugal radius = sink radius",
        color=muted, fontsize=8, va="bottom", ha="left",
    )
    for label, y, color in series:
        ax.plot(msink, y, color=color, lw=2.0, marker="o", ms=4.0, mew=0, label=label, zorder=3)
        ax.annotate(
            label, xy=(msink[-1], y[-1]), xytext=(6, 0), textcoords="offset points",
            color=color, fontsize=9, va="center", ha="left",
        )

    ax.set_xlabel(r"$M_{\rm sink}\ (M_\odot)$")
    ax.set_ylabel(r"$j_{\rm sink} \,/\, (R_{\rm sink}\, c_s)$")
    ax.grid(True, axis="y", color=muted, alpha=0.25, lw=0.6)
    # matplotlibrc boxes the axes with ticks on all four sides; hand the top edge to
    # the secondary axis so the two don't draw over each other
    ax.tick_params(which="both", top=False)
    ax.set_xlim(0, msink[-1] * 1.09)

    secax = ax.secondary_xaxis(
        "top",
        functions=(lambda m: (m - m_seed) / m_gas, lambda n: n * m_gas + m_seed),
    )
    secax.set_xlabel("Accreted particles", labelpad=8)
    secax.xaxis.set_major_locator(MultipleLocator(500))
    secax.xaxis.set_minor_locator(MultipleLocator(100))

    run_label = "with jets" if extra_config_flags else "no jets"
    ax.set_title(
        f"Accreted specific angular momentum, rotating Shu core ({run_label})\n"
        "z is the initial rotation axis",
        fontsize=10, pad=34,
    )
    leg = ax.legend(fontsize=9, loc="upper left", ncol=4, columnspacing=1.2, handlelength=1.6)
    for txt in leg.get_texts():
        txt.set_color(ink)

    out = f"test/{TEST_NAME}/sink_angmom_components_vs_mass{variant_suffix(extra_config_flags)}.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def plot_jet_density_slice(snap_file, extra_config_flags=()):
    """Density slice in the x-z plane (the rotation axis is z), so the jet is edge-on."""
    with h5py.File(snap_file, "r") as f:
        coords = f["PartType0/Coordinates"][:]
        rho = f["PartType0/Density"][:]
        sink = f["PartType5/Coordinates"][:][0] if "PartType5" in f else coords.mean(axis=0)
        time = float(f["Header"].attrs["Time"])

    size = 0.02
    rho_slice = Meshoid(coords).Slice(np.log10(rho), res=800, plane="y", center=sink, size=size, order=0)
    fig, ax = plt.subplots(figsize=(6, 6))
    half = size / 2
    im = ax.imshow(rho_slice.T, origin="lower", cmap="inferno", extent=[-half, half, -half, half])
    flush_colorbar(im, ax=ax, label="log10(Density)")
    ax.set_xlabel("x (pc)")
    ax.set_ylabel("z (pc)")
    ax.set_title(f"Rotating Shu 1977 + jets, t = {time:.3g}")
    fig.savefig(
        f"test/{TEST_NAME}/Density_jet_xz{variant_suffix(extra_config_flags)}.png",
        dpi=150, bbox_inches="tight",
    )
    plt.close(fig)


def assert_collimated_outflow(final_snap, m_gas, axis_ratio_floor=50.0):
    """The jet run must spawn cells at the requested resolution and blow them out along z."""
    with h5py.File(final_snap, "r") as f:
        sink_pos = f["PartType5/Coordinates"][:][0]
        sink_vel = f["PartType5/Velocities"][:][0]
        coords = f["PartType0/Coordinates"][:]
        vel = f["PartType0/Velocities"][:]
        masses = f["PartType0/Masses"][:]
        jet = get_jet_cells(f, m_gas)

    assert jet.sum() > 0, "No jet cells were spawned"
    m_jet_cell = 0.1 * m_gas  # Sink_outflow_particlemass in shu_jets.params
    assert np.allclose(masses[jet], m_jet_cell, rtol=0.5), (
        f"Jet cell masses {np.unique(masses[jet])[:5]} are not near the requested "
        f"spawn mass {m_jet_cell:.4g}"
    )

    dx = coords[jet] - sink_pos
    dv = vel[jet] - sink_vel
    r = np.linalg.norm(dx, axis=1)
    moving = r > 0

    # the outflow must actually be an outflow
    v_radial = np.sum(dx[moving] * dv[moving], axis=1) / r[moving]
    assert np.median(v_radial) > 0, f"Jet cells are not moving outward (median v_r = {np.median(v_radial):.3g})"

    # ...and it must be collimated along the rotation axis rather than isotropic.
    # <cos^2(theta)> = 1/3 for an isotropic distribution; a bipolar jet is well above that.
    # Positional collimation: where the jet material has GOT to. Measured at TimeMax over 7 rank layouts: 0.899-0.915
    # with SINK_SPAWN_NO_MERGE (the layout sets the value; repeats are identical), 0.950-0.958 with merging,
    # 0.944-0.972 with radiation. Since JET_DIRECTION_FIXED_Z pins the axis this is a launch-geometry check with a
    # known answer; 0.85 stays clear of the layout scatter and far above isotropic.
    cos2_theta = (dx[moving, 2] / r[moving]) ** 2
    assert np.mean(cos2_theta) > 0.85, (
        f"Outflow is not collimated along the z axis: <cos^2(theta)> = {np.mean(cos2_theta):.4g}, "
        "expected > 0.85 (isotropic would give 1/3; healthy runs give 0.90-0.97)"
    )

    # Kinematic collimation, from the principal axes of the kinetic-energy tensor
    # T_ij = sum_k m_k dv_ki dv_kj (trace = 2*KE). Weighting by kinetic energy rather than counting
    # cells is what makes this usable: a cell-averaged <(dvz/|dv|)^2> REWARDS aggressive retirement,
    # because discarding the slow deflected cells leaves a fresher, more axial sample -- measured
    # 0.965 for permissive merging against 0.885 for no merging, i.e. exactly backwards. The tensor
    # ranks them correctly (111 vs 213) since the discarded cells carried little energy.
    T = np.einsum("k,ki,kj->ij", masses[jet][moving], dv[moving], dv[moving])
    evals, evecs = np.linalg.eigh(T)
    evals, evecs = evals[::-1], evecs[:, ::-1]
    axis_ratio = evals[0] / max(evals[1], 1e-30)
    # Loose floor by design. Measured 111-272, but nomerge and nomerge_all -- which differ only in
    # whether AMBIENT gas merges -- came out 213 vs 155, so the intrinsic scatter is tens of percent
    # and comparable to the spread between merging regimes. This catches a collapse of collimation,
    # it does not discriminate between regimes; use the energetics comparison for that.
    # The radiation variants scatter far more from run to run (37-230 in nine runs of unchanged
    # physics), so they pass a lower floor.
    assert axis_ratio > axis_ratio_floor, (
        f"Kinetic energy is not collimated: principal-axis ratio L1/L2 = {axis_ratio:.1f}, "
        f"expected > {axis_ratio_floor:g} (healthy runs give 110-270 without radiation, 37-230 with; "
        "isotropic would give ~1)"
    )

    # ...and the principal axis must BE the launch axis. Unlike <cos^2(theta)> above this does not
    # assume z, so it is the check that would survive in a setup where the axis is not pinned.
    axis_dot_z = abs(evecs[2, 0])
    assert axis_dot_z > 0.99, (
        f"Principal axis of the outflow is not z: |axis.z| = {axis_dot_z:.4f}, expected > 0.99 "
        "(healthy runs give > 0.997)"
    )


G_CODE = 4.30091e-3            # pc (km/s)^2 / Msun
RSUN_IN_PC = 2.2546e-8
JET_LAUNCH_VEL_SCALING = 0.3   # Sink_outflow_jetlaunchvelscaling: not in shu_jets.params, so the code default


def assert_jet_launch_speed(final_snap, m_gas):
    """The fastest jet cells must move at the launch speed, Sink_outflow_jetlaunchvelscaling times the Kepler
    speed at the protostellar radius (single_star_jet_velocity).

    Cells only decelerate after launch and the sink grows slowly over the time the fastest ones have been
    out, so the maximum speed relative to the sink tracks the launch speed of the final snapshot's own
    Sink_Mass and ProtoStellarRadius_inSolar: measured 0.95-0.97 of it. 30% either way catches a wrong
    prefactor or a wrong radius or mass in the formula; it says nothing about whether that radius is right.
    """
    with h5py.File(final_snap, "r") as f:
        jet = get_jet_cells(f, m_gas)
        dv = f["PartType0/Velocities"][:][jet] - f["PartType5/Velocities"][:][0]
        m_sink = float(f["PartType5/Sink_Mass"][:][0])
        r_star = float(f["PartType5/ProtoStellarRadius_inSolar"][:][0])
    assert jet.sum() > 0, "No jet cells were spawned"
    v_launch = JET_LAUNCH_VEL_SCALING * np.sqrt(G_CODE * m_sink / (r_star * RSUN_IN_PC))
    v_max = np.linalg.norm(dv, axis=1).max()
    print(f"jet cells: max speed {v_max:.2f} km/s, launch speed {v_launch:.2f} km/s "
          f"(M_sink {m_sink:.4f} Msun, R {r_star:.3f} Rsun), ratio {v_max / v_launch:.3f}")
    assert 0.7 < v_max / v_launch < 1.3, (
        f"fastest jet cell moves at {v_max:.2f} km/s, {v_max / v_launch:.2f}x the launch speed "
        f"{v_launch:.2f} km/s for M_sink = {m_sink:.4f} Msun, R = {r_star:.3f} Rsun"
    )


# Two variants of the non-RT jets setup, differing only in whether spawned jet cells may
# merge. JET_DIRECTION_FIXED_Z pins the launch axis to +/-z in both, so
# assert_collimated_outflow's <cos^2(theta)> test measures the launch geometry against a
# known axis rather than the sink's emergent angular momentum.
# Three merging regimes, to separate numerical diffusion from the physics:
#   jets_merge       - default: spawned cells may merge into their surroundings
#   jets_nomerge     - SINK_SPAWN_NO_MERGE: spawned cells protected, ambient gas still merges
#   jets_nomerge_all - PREVENT_PARTICLE_MERGE: no merging anywhere (diffusion-free reference)
# Disabling inter-jet merging visibly enlarges the jet structure, since merging both
# diffuses the outflow and coarsens the cells resolving it.
def assert_sink_mass(extra_config_flags):
    """Sink mass: exact against mass conservation, loose against the collapse itself.

    Gas + sink is a closed budget here -- the sink can only take mass from the gas, and the fraction
    it relaunches as jets goes straight back into the gas -- so M_gas + M_sink must equal its initial
    value. Measured drift is 0 to 3e-8 and dM_gas/M_sink = -1.00000 exactly, so this is a real
    conservation law and is bounded tightly.

    The sink mass itself is bounded loosely and deliberately. How much of a rotating collapse ends up
    in the star by a fixed time is a physics outcome, not a fixed number: it moves with domain
    decomposition (the retirement block fraction moved 7.9% -> 17.4% between 8 and 48 ranks on
    identical physics) and with the merge treatment (permissive merging cost 46% of the sink mass by
    dumping jet momentum into the accretion flow). The window below catches a sink that failed to
    accrete or ran away, nothing finer. It also grows steadily with the run: measured 0.629% of the
    10 Msun total at TimeMax = 0.01 and 1.194% at t = 0.02, so the window is set wide enough to
    survive a change of end time. The merge-vs-nomerge agreement is checked separately in
    test_shu_jets_merging_energetics.
    """
    snaps = sorted(glob(f"{variant_output_dir(TEST_NAME, extra_config_flags)}/snapshot_*.hdf5"))
    assert len(snaps) > 1, "need the first and last snapshot to check mass conservation"

    def gas_and_sink(path):
        with h5py.File(path, "r") as f:
            m_gas = float(f["PartType0/Masses"][:].sum())
            m_sink = float(f["PartType5/Masses"][:].sum()) if "PartType5" in f else 0.0
        return m_gas, m_sink

    g0, s0 = gas_and_sink(snaps[0])
    g1, s1 = gas_and_sink(snaps[-1])
    drift = abs((g1 + s1) - (g0 + s0)) / (g0 + s0)
    assert drift < 1e-6, (
        f"gas + sink mass is not conserved: {g0 + s0:.8f} -> {g1 + s1:.8f} "
        f"(relative drift {drift:.3e}, expected < 1e-6). The sink can only take mass from the gas "
        "and returns the relaunched fraction to it, so this budget must close."
    )

    frac = s1 / (g0 + s0)
    assert 0.002 < frac < 0.02, (
        f"final sink mass {s1:.5f} is {100 * frac:.3f}% of the {g0 + s0:.3f} total, expected "
        "0.2-2%. Below that the sink barely accreted; above it the jets are not regulating."
    )


# Two runs, both with cooling: the default merge criteria against no spawned-cell merging at all.
# SINK_SPAWN_MERGE_WHEN_AMBIENT and MERGE_SPLIT_LIMIT_KINETIC_DISSIPATION are auto-enabled with
# SINGLE_STAR_FB_JETS, so jets_merge IS the default-criteria case. Cooling rather than isothermal
# because EOS_ENFORCE_ADIABAT pins u, which makes the thermal half of the retirement criterion inert
# (measured: 0 of 474 cells blocked, every one in the lowest |dln u| bin); with cooling it
# discriminates (207 of 1190 blocked). The permissive and no-merging-anywhere variants were dropped
# once they had served their purpose -- permissive retires jet cells ~6x closer in, which dumps the
# outflow momentum into the accretion flow and costs 46% of the sink mass.
@pytest.mark.parametrize(
    "merge_flags",
    [JETS, JETS_NOMERGE],
    ids=["jets_merge", "jets_nomerge"],
)
@pytest.mark.parametrize("eos_flags", [COOLING, RAD], ids=["cooling", "rad"])
@pytest.mark.parametrize("num_mpi_ranks", (default_mpi_ranks(),))
@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
def test_shu_jets(num_mpi_ranks, num_omp_threads, eos_flags, merge_flags):
    extra_config_flags = merge_flags + eos_flags
    generate_ics()
    build_and_run_test(TEST_NAME, num_mpi_ranks, num_omp_threads, extra_config_flags=extra_config_flags)

    final_snap = get_final_snapshot(TEST_NAME, extra_config_flags)
    assert_final_time(final_snap, TEST_NAME)

    with h5py.File(final_snap, "r") as f:
        num_sinks = f["Header"].attrs["NumPart_ThisFile"][5]
    assert num_sinks == 1, f"Expected exactly 1 PartType5 particle, got {num_sinks}"

    assert_sink_mass(extra_config_flags)

    assert_collimated_outflow(final_snap, ambient_cell_mass(), axis_ratio_floor=10.0 if eos_flags == RAD else 50.0)
    assert_jet_launch_speed(final_snap, ambient_cell_mass())
    plot_jet_density_slice(final_snap, extra_config_flags)

    plot_angmom_vs_mass(extra_config_flags)


MHD_RAD_JETS = JETS + RAD + ("MAGNETIC",)


@pytest.mark.parametrize("num_mpi_ranks", (default_mpi_ranks(),))
@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
def test_shu_jets_mhd_from_zero_field(num_mpi_ranks, num_omp_threads):
    """MHD with jets, started with B = 0: the magnetic energy must stay negligible.

    The ICs carry no field, so the only seed is the floor field spawned jet cells are born with, and nothing in this
    problem can amplify it by orders of magnitude within a few kyr. Spawned cells are launched supersonically, so their
    faces with the envelope are mostly vacuum-trapped (no fluxes). A face-normal field kept on those faces is then the
    only coupling across them, and it did amplify the field: E_mag/E_th of the gas rose from ~1e-11 to 3e-7 at t = 2e-3
    and 1e-5 by 2.25e-3, against ~1e-11 throughout with B_n = 0 on faces touching a spawned cell (3 ranks; jets start at
    t = 1.25e-3). Radiative feedback is on so the sink forms early (t ~ 5e-4)."""
    time_max = 3e-3
    generate_ics()
    build_and_run_test(TEST_NAME, num_mpi_ranks, num_omp_threads, extra_config_flags=MHD_RAD_JETS,
                       param_overrides={"TimeMax": time_max, "TimeBetSnapshot": 2.5e-4})
    final_snap = get_final_snapshot(TEST_NAME, MHD_RAD_JETS)
    assert_final_time(final_snap, TEST_NAME, time_max=time_max)
    units = parse_params(str(TEST_DIR / f"{TEST_NAME}.params"))
    l_cm, m_g, v_cms = (float(units[k]) for k in ("UnitLength_in_cm", "UnitMass_in_g", "UnitVelocity_in_cm_per_s"))
    b_gauss = float(units.get("UnitMagneticField_in_gauss", 1.0))
    ratios = []
    for snap in sorted(glob(f"{variant_output_dir(TEST_NAME, MHD_RAD_JETS)}/snapshot_*.hdf5")):
        with h5py.File(snap, "r") as f:
            g = f["PartType0"]
            m = g["Masses"][:].astype(float)
            vol_cm3 = m / g["Density"][:].astype(float) * l_cm**3
            e_mag = np.sum(np.sum((g["MagneticField"][:].astype(float) * b_gauss) ** 2, axis=1) / (8 * np.pi) * vol_cm3)
            e_th = np.sum(m * g["InternalEnergy"][:].astype(float)) * m_g * v_cms**2
            n_spawned = int(np.sum(g["ParticleIDs"][:] >= 1913298393))  # SpawnedWindCellID and SpawnedWindCellID + 1
            ratios.append((float(f["Header"].attrs["Time"]), e_mag / e_th, n_spawned))
    assert ratios[-1][2] > 0, "no jet cells were spawned, so the faces this test is about were never exercised"
    t_worst, worst, _ = max(ratios, key=lambda r: r[1])
    assert worst < 1e-8, (
        f"an unmagnetized run magnetized itself: gas E_mag/E_th reached {worst:.3g} at t = {t_worst:.4g} "
        f"(by snapshot: {', '.join(f'{t:.4g}: {r:.2g}' for t, r, _ in ratios)})")


def _final_energetics(merge_flags):
    """Total gas energy, outward momentum and sink mass from a variant's last snapshot.

    Also returns the snapshot's time, which the caller MUST check: these are cumulative
    quantities in a collapse that is still running at TimeMax, so comparing two variants
    at different times is meaningless. See test_shu_jets_merging_energetics.
    """
    snaps = sorted(glob(f"{variant_output_dir(TEST_NAME, merge_flags + COOLING)}/snapshot_*.hdf5"))
    if not snaps:
        return None
    with h5py.File(snaps[-1], "r") as f:
        m = f["PartType0/Masses"][:].astype(float)
        v = f["PartType0/Velocities"][:].astype(float)
        u = f["PartType0/InternalEnergy"][:].astype(float)
        x = f["PartType0/Coordinates"][:].astype(float)
        m_sink = float(f["PartType5/Masses"][:].sum())
        ctr = f["PartType5/Coordinates"][:][0]
        v_sink = f["PartType5/Velocities"][:][0]
        time = float(f["Header"].attrs["Time"])
    d = x - ctr
    r = np.linalg.norm(d, axis=1)
    vr = np.sum((v - v_sink) * d, axis=1) / (r + 1e-30)
    out = vr > 0
    return {
        "E_tot": 0.5 * np.sum(m * np.sum(v**2, axis=1)) + np.sum(m * u),
        "p_out": float(np.sum(m[out] * vr[out])),
        "M_sink": m_sink,
        "N_gas": float(len(m)),  # whether retirement happened at all, when the energy check fails
        "time": time,
        "snap": snaps[-1],
    }


def test_shu_jets_merging_energetics():
    """The default merge criteria must not destroy the outflow relative to not merging at all.

    SINK_SPAWN_MERGE_WHEN_AMBIENT retires spawned cells that have genuinely joined the ISM while
    protecting those that have not, so its energetics should land near the no-merging case while
    still retiring cells.

    Deliberately a floor and not a two-sided bound. This collapse is chaotic and the quantities
    below are not reproducible run to run: repeating jets_nomerge at a FIXED 48 ranks, same
    binary and same parameters, moved E_tot by 12% and KE by 16% (4.851 vs 5.473 and 3.445 vs
    4.063), with only the MPI reduction order and the work-based domain decomposition differing.
    Any bound tighter than that scatter measures the decomposition rather than the merge criteria,
    and a two-sided one would fail on a pair of identical runs. What is left worth asserting is
    that merging does not cost most of the outflow, so this catches a retirement rule that eats
    the jet and nothing subtler. The floor has roughly 4x the headroom of the scatter it has to
    tolerate: the same null pair sat at 88.6% on E_tot, 92.8% on p_out and 95.2% on M_sink.
    """
    a = _final_energetics(JETS)
    b = _final_energetics(JETS_NOMERGE)
    if a is None or b is None:
        pytest.skip("needs both jets_merge and jets_nomerge to have run")

    # Both variants must have reached TimeMax, or there is nothing to compare. E_tot, p_out and
    # M_sink all grow monotonically through the collapse, so a variant that stopped early loses to
    # one that did not by a margin that has nothing to do with merging -- this test would report a
    # merge regression that does not exist.
    #
    # This is not hypothetical, and the failure is silent by construction: run_test kills GIZMO at
    # GIZMO_TEST_TIMEOUT and raises pytest.skip, but Skipped is a BaseException, so
    # build_and_run_test's finally still runs finalize_variant_output and renames the TRUNCATED
    # output/ into the variant directory exactly as if the run had completed. The run's own
    # test_shu_jets reports SKIPPED (so its assert_final_time never fires) and this test, which
    # only globs directories and has no dependency on that one, is left holding the mismatch.
    # Selecting a single variant with -k does the same thing via a stale sibling directory from a
    # previous session. Skip rather than fail: a run that did not finish is the upstream test's
    # business to report, not a merge-criteria result.
    time_max = float(parse_params(str(TEST_DIR / f"{TEST_NAME}.params"))["TimeMax"])
    for name, run in (("jets_merge", a), ("jets_nomerge", b)):
        if abs(run["time"] - time_max) > 1e-6 * abs(time_max):
            pytest.skip(
                f"{name} ended at t = {run['time']:.6g}, not TimeMax = {time_max:.6g} "
                f"({run['snap']}). Its run was truncated (timeout?) or the directory is stale from "
                "an earlier session; comparing cumulative energetics across different times would "
                "report a merge regression that is not there. Rerun both variants to completion."
            )

    for key in ("E_tot", "p_out", "M_sink"):
        frac = a[key] / b[key]
        assert frac > 0.50, (
            f"the default merge criteria retain only {100 * frac:.1f}% of the no-merging run's "
            f"{key} ({a[key]:.5g} vs {b[key]:.5g}), expected more than 50%. Retirement is "
            "destroying the outflow rather than retiring cells that have joined the ambient "
            f"medium (the two runs ended with {a['N_gas']:.0f} and {b['N_gas']:.0f} cells)."
        )


# Feedback without jets. Winds (or SNe) with protostellar evolution still compile in the spawning
# machinery (SINK_WIND_SPAWN), which used to divert (1 - Sink_accreted_fraction) of every accretion
# into isotropic spawned cells at Sink_outflow_velocity. Only jets tie an outflow to accretion, so
# here nothing may be spawned before the star reaches the main sequence (it does not by TimeMax).
NOJETS_WINDS = ("SINGLE_STAR_FB_WINDS=2",) + COOLING


@pytest.mark.parametrize("num_mpi_ranks", (default_mpi_ranks(),))
@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
def test_shu_no_jets_no_accretion_outflow(num_mpi_ranks, num_omp_threads):
    generate_ics()
    build_and_run_test(TEST_NAME, num_mpi_ranks, num_omp_threads, extra_config_flags=NOJETS_WINDS)

    final_snap = get_final_snapshot(TEST_NAME, NOJETS_WINDS)
    assert_final_time(final_snap, TEST_NAME)
    with h5py.File(final_snap, "r") as f:
        assert f["Header"].attrs["NumPart_ThisFile"][5] == 1, "expected exactly one sink"
        n_spawned = int(get_jet_cells(f, ambient_cell_mass()).sum())
        stage = f["PartType5/ProtoStellarStage"][:] if "ProtoStellarStage" in f["PartType5"] else None
    assert stage is None or stage.max() < 5, f"star reached stage {stage.max()}; winds may legitimately spawn"
    assert n_spawned == 0, (
        f"{n_spawned} cells were spawned around a pre-main-sequence star without jets: accretion is "
        "being re-ejected as an outflow that no feedback channel asked for"
    )

    snaps = sorted(glob(f"{variant_output_dir(TEST_NAME, NOJETS_WINDS)}/snapshot_*.hdf5"))
    with h5py.File(snaps[0], "r") as f0, h5py.File(snaps[-1], "r") as f1:
        m0 = f0["PartType0/Masses"][:].sum() + (f0["PartType5/Masses"][:].sum() if "PartType5" in f0 else 0.0)
        m1 = f1["PartType0/Masses"][:].sum() + f1["PartType5/Masses"][:].sum()
    assert abs(m1 - m0) / m0 < 1e-6, f"gas + sink mass not conserved: {m0:.8f} -> {m1:.8f}"


# Sinks are identified by P.ID alone, and a sink formed from a cell takes its ID, but some cells share theirs
# (every SN ejecta cell gets one ID; split daughters keep their parent's). Two collapsing cores whose central
# cells carry the ejecta ID must still give two sinks with different IDs.
SPAWNED_CELL_ID = 1913298393  # All.SpawnedWindCellID; ejecta cells get this + 1
TWO_CORES = JETS + ISOTHERMAL + ("SHU_JETS_TWO_CORES",)


def make_two_core_ics(ic_file, subsample=1, offset=0.6, r_shared=0.005):
    """Two copies of the rotating core, every `subsample`-th cell at `subsample` times the mass, at +/- offset
    pc along x. Cells within r_shared pc of either centre get the ejecta ID; all others are numbered 1..N."""
    with h5py.File(generate_ics(), "r") as f:
        g = f["PartType0"]
        sel = np.arange(0, g["Masses"].shape[0], subsample)
        fields = {k: g[k][:][sel] for k in g.keys()}
        box = float(f["Header"].attrs["BoxSize"])
    fields["Masses"] = fields["Masses"] * subsample
    x = fields["Coordinates"].astype(np.float64)
    centre = np.average(x, weights=fields["Masses"], axis=0)
    parts, shared = [], []
    for sign in (-1, 1):
        shift = np.array([sign * offset, 0.0, 0.0])
        parts.append({k: (v + shift if k == "Coordinates" else v) for k, v in fields.items()})
        shared.append(np.linalg.norm(x - centre, axis=1) < r_shared)
    out = {k: np.concatenate([p[k] for p in parts]) for k in fields}
    n = len(out["Masses"])
    ids = np.arange(1, n + 1, dtype=np.uint32)
    ids[np.concatenate(shared)] = SPAWNED_CELL_ID + 1
    out["ParticleIDs"] = ids
    with h5py.File(ic_file, "w") as F:
        h = F.create_group("Header").attrs
        h["NumPart_ThisFile"] = [n, 0, 0, 0, 0, 0]
        h["NumPart_Total"] = [n, 0, 0, 0, 0, 0]
        h["NumPart_Total_HighWord"] = [0, 0, 0, 0, 0, 0]
        h["MassTable"] = [0, 0, 0, 0, 0, 0]
        h["BoxSize"] = box
        h["Time"] = 0.0
        h["Redshift"] = 0.0
        h["NumFilesPerSnapshot"] = 1
        g = F.create_group("PartType0")
        for k, v in out.items():
            g.create_dataset(k, data=v)
    return int(np.concatenate(shared).sum())


@pytest.mark.parametrize("num_mpi_ranks", (default_mpi_ranks(),))
@pytest.mark.parametrize("num_omp_threads", (default_omp_threads(),))
def test_shu_jets_two_cores_sink_ids(num_mpi_ranks, num_omp_threads):
    n_shared = make_two_core_ics(TEST_DIR / "shu_jets_two_cores_ics.hdf5")
    build_and_run_test(TEST_NAME, num_mpi_ranks, num_omp_threads, extra_config_flags=TWO_CORES,
                       param_overrides={"InitCondFile": "shu_jets_two_cores_ics", "TimeMax": 1.5e-3,
                                        "TimeBetSnapshot": 5e-4, "TimeBetStatistics": 5e-4})
    with h5py.File(get_final_snapshot(TEST_NAME, TWO_CORES), "r") as f:
        ids = np.array(f["PartType5/ParticleIDs"]) if "PartType5" in f else np.array([])
        pos = np.array(f["PartType5/Coordinates"]) if "PartType5" in f else np.zeros((0, 3))
    print(f"\n  {n_shared} cells carry the ejecta ID; sinks: IDs {ids.tolist()}, x {pos[:, 0].round(3).tolist()}")
    assert len(ids) >= 2, f"expected a sink in each core, got {len(ids)}"
    assert len(np.unique(ids)) == len(ids), f"sinks share IDs: {ids.tolist()}"


def test_shu_jets_two_cores_fresh_ids_not_reused():
    """A sink given a fresh ID and then removed must not have that ID handed out again after a snapshot restart, or two
    different sinks share one ID in the event ledger and across snapshots. On one rank fresh IDs are handed out in order:
    run until each core has formed a sink, drop both sinks from the first snapshot that holds them, restart from it, and let
    the cores form new sinks: none may take an ID the first run handed out."""
    # The collapse time of these poorly resolved cores moves with small hydro changes (first sinks at t = 5e-4 to 7.5e-4 on
    # one rank so far), so the first leg runs well past it. A later snapshot would leave too little dense gas for new sinks.
    make_two_core_ics(TEST_DIR / "shu_jets_two_cores_ics.hdf5")
    build_and_run_test(TEST_NAME, 1, 0, extra_config_flags=TWO_CORES,
                       param_overrides={"InitCondFile": "shu_jets_two_cores_ics", "TimeMax": 1.5e-3, "MaxSizeTimestep": 1e-4, "MaxMemSize": 12000,
                                        "TimeBetSnapshot": 1e-4, "TimeBetStatistics": 1e-4})
    out = Path(variant_output_dir(TEST_NAME, TWO_CORES))
    snap = None
    for path in sorted(out.glob("snapshot_*.hdf5")):
        with h5py.File(path, "r") as f:
            if f["Header"].attrs["NumPart_Total"][5] >= 2:
                snap = path
                break
    assert snap is not None, "expected a sink in each core before the restart, but no snapshot holds two sinks"
    with h5py.File(snap, "r") as f:
        hdr = dict(f["Header"].attrs)
        gas = {k: f["PartType0"][k][:] for k in f["PartType0"].keys()}
    t_restart = float(hdr["Time"])
    formed = np.load(out / "sink_events" / "formation.npy")
    first = [int(i) for i in formed["sink_id"][formed["time"] <= t_restart]]  # IDs handed out before the snapshot
    assert len(first) >= 2, f"expected a sink in each core before the restart, got {first}"
    with h5py.File(TEST_DIR / "shu_jets_two_cores_nosinks.hdf5", "w") as f:
        h = f.create_group("Header").attrs
        for k, v in hdr.items():
            h[k] = v
        n = np.array(hdr["NumPart_ThisFile"]); n[5] = 0
        h["NumPart_ThisFile"], h["NumPart_Total"] = n, n
        g = f.create_group("PartType0")
        for k, v in gas.items():
            g.create_dataset(k, data=v)
    restart_out = TEST_DIR / "output_two_cores_restart"  # OutputDir holds at most 99 characters
    shutil.rmtree(restart_out, ignore_errors=True)
    restart_out.mkdir()
    cwd = os.getcwd()
    try:
        os.chdir(TEST_DIR)
        run_test(TEST_NAME, 1, 0, restart_flag=2,
                 param_overrides={"InitCondFile": "shu_jets_two_cores_nosinks", "OutputDir": restart_out.name,
                                  "TimeMax": t_restart + 7.5e-4, "MaxSizeTimestep": 1e-4, "MaxMemSize": 12000, "TimeBetSnapshot": 2.5e-4,
                                  "TimeBetStatistics": 2.5e-4})
    finally:
        os.chdir(cwd)
    later = [int(i) for i in np.load(restart_out / "sink_events" / "formation.npy")["sink_id"]]
    print(f"\n  formation ledger IDs: before the restart {first}, after {later}")
    assert later, "no sink formed after the restart"
    assert not set(later) & set(first), f"a sink ID was handed out twice: {first} before the restart, {later} after"
