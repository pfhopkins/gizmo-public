"""ICs for treecol_dust_columns: a gas cell at the centre of 8 thin shells; each shell holds gas only in 12 cones about the
HEALPix base-pixel centres, with a different metallicity per cone, so the dust column seen from the centre is known per pixel."""
import h5py
import numpy as np

BOX = 10.0
CENTRE = np.full(3, 0.5 * BOX)
RADII = 0.5 + 0.2 * np.arange(8)  # shell radii
N_PER_CONE = 24  # cells per cone and shell
CONE_HALF_ANGLE = 0.25  # rad; the nearest pixel edge is about 0.5 rad from a pixel centre
MASS = 1e-12  # tiny, so gravity moves nothing during the run
Z_SUN = 0.02  # All.SolarAbundances[0] with plain METALS
Z_CONE = np.array([Z_SUN * (k + 1) / 6.0 for k in range(11)] + [0.0])  # the last cone has no metals


def pixel_centres():
    """Unit vectors of the 12 HEALPix nside=1 pixel centres in RING order (Gorski et al. 2005)."""
    z = np.repeat([2 / 3, 0.0, -2 / 3], 4)
    phi = np.concatenate([np.pi / 4 + np.arange(4) * np.pi / 2, np.arange(4) * np.pi / 2, np.pi / 4 + np.arange(4) * np.pi / 2])
    s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(phi), s * np.sin(phi), z], axis=1)


def cone_directions(axis, n, rng):
    """n unit vectors uniform in solid angle within CONE_HALF_ANGLE of axis."""
    cos_t = rng.uniform(np.cos(CONE_HALF_ANGLE), 1.0, n)
    sin_t = np.sqrt(1 - cos_t ** 2)
    psi = rng.uniform(0, 2 * np.pi, n)
    e1 = np.cross(axis, [0.0, 0.0, 1.0] if abs(axis[2]) < 0.9 else [1.0, 0.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    return cos_t[:, None] * axis + sin_t[:, None] * (np.cos(psi)[:, None] * e1 + np.sin(psi)[:, None] * e2)


def expected_columns(length=0.0):
    """Dust column of the centre cell per pixel: (12 / 4 pi) sum over shells of dust mass in the pixel / r^2; length > 0 keeps r < length."""
    r = RADII if length <= 0 else RADII[RADII < length]
    return 12 / (4 * np.pi) * N_PER_CONE * MASS * (Z_CONE / Z_SUN) * np.sum(1 / r ** 2)


def make_treecol_dust_columns_ics(filename, seed=7):
    rng = np.random.default_rng(seed)
    pos, z = [CENTRE[None, :]], [np.array([Z_SUN])]
    for r in RADII:
        for k, axis in enumerate(pixel_centres()):
            pos.append(CENTRE + r * cone_directions(axis, N_PER_CONE, rng))
            z.append(np.full(N_PER_CONE, Z_CONE[k]))
    pos, z = np.concatenate(pos), np.concatenate(z)
    n = len(pos)
    npart = np.array([n, 0, 0, 0, 0, 0])
    with h5py.File(filename, "w") as f:
        h = f.create_group("Header")
        h.attrs["NumPart_ThisFile"] = npart
        h.attrs["NumPart_Total"] = npart
        h.attrs["NumPart_Total_HighWord"] = 0 * npart
        h.attrs["MassTable"] = np.zeros(6)
        h.attrs["Time"] = 0.0
        h.attrs["Redshift"] = 0.0
        h.attrs["BoxSize"] = BOX
        h.attrs["NumFilesPerSnapshot"] = 1
        h.attrs["Flag_Metals"] = 1
        h.attrs["Flag_DoublePrecision"] = 1
        g = f.create_group("PartType0")
        g["Coordinates"] = pos
        g["Velocities"] = np.zeros_like(pos)
        g["ParticleIDs"] = np.arange(1, n + 1, dtype=np.uint32)  # the centre cell has ID 1
        g["Masses"] = np.full(n, MASS)
        g["InternalEnergy"] = np.ones(n)
        g["Metallicity"] = z  # one species (plain METALS)


if __name__ == "__main__":
    make_treecol_dust_columns_ics("treecol_dust_columns_ics.hdf5")
