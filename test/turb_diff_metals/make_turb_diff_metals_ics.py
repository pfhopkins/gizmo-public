"""ICs for turb_diff_metals: a periodic box (0.5 kpc, units kpc - km/s - 1e10 Msun) of 20^3 cells on a jittered lattice.

"rate": cold gas (1e3 K) for x < L/2 and warm gas (6.4e4 K) for x > L/2 at equal density, so the two halves sit in
different time bins, in a slow shear flow that sets the Smagorinsky diffusivity. Species 0 and 1 are random from cell to
cell (r and 1 - r, in solar units), species 2 lies in bands along y (solar where y mod L/2 < L/4, zero elsewhere).

"bound": one cell in 27 has 1/100 of the mass of the others and holds species 0 (0.5) but no species 1; the others hold
species 1 (0.01) but no species 0; species 2 is solar everywhere. Gas at x > L/2 is hot (1e6 K) and fast (random 75 km/s),
so the mass through a face in one step reaches the light cells' own mass and the debit bound of the exchange has to act.
"""
import sys

import h5py
import numpy as np

Z_SOLAR = 0.0142
N_SPECIES = 3
U_PER_K = 206.58684 / 1e4  # (km/s)^2 per K for mu ~ 0.6, gamma = 5/3
BOX = 0.5
N_SIDE = 20
MASS = 1e-10  # 1 Msun


def lattice(rng):
    """Jittered lattice positions and the integer lattice indices of each cell."""
    idx = np.array(np.unravel_index(np.arange(N_SIDE**3), (N_SIDE,) * 3)).T
    x = (idx + 0.5 + rng.uniform(-0.05, 0.05, idx.shape)) * BOX / N_SIDE
    return x % BOX, idx


def make_ics(filename, case="rate", seed=42):
    rng = np.random.default_rng(seed)
    x, idx = lattice(rng)
    n = len(x)
    m = np.full(n, MASS)
    Z = np.zeros((n, N_SPECIES))
    if case == "rate":
        hot = x[:, 0] > 0.5 * BOX
        u = np.where(hot, 6.4e4, 1e3) * U_PER_K
        k = 2 * np.pi / BOX
        v = 2.0 * np.stack([np.sin(k * x[:, 1]), np.sin(k * x[:, 2]), np.sin(k * x[:, 0])], axis=1)
        r = rng.uniform(0, 1, n)
        Z[:, 0], Z[:, 1] = Z_SOLAR * r, Z_SOLAR * (1 - r)
        Z[:, 2] = np.where(x[:, 1] % (0.5 * BOX) < 0.25 * BOX, Z_SOLAR, 0.0)
    elif case == "bound":
        light = (idx % 3 == 1).all(axis=1)
        hot = x[:, 0] > 0.5 * BOX
        m = np.where(light, 0.01 * MASS, MASS)
        u = np.where(hot, 1e6, 1e4) * U_PER_K
        v = rng.uniform(-1, 1, (n, 3)) * np.where(hot, 75.0, 7.5)[:, None]
        Z[:, 0] = np.where(light, 0.5, 0.0)
        Z[:, 1] = np.where(light, 0.0, 0.01)
        Z[:, 2] = Z_SOLAR
    else:
        raise ValueError(case)
    h = (3 * 32 / (4 * np.pi)) ** (1 / 3) * BOX / N_SIDE  # kernel radius guess for 32 neighbours
    with h5py.File(filename, "w") as f:
        hd = f.create_group("Header")
        npart = np.array([n, 0, 0, 0, 0, 0], dtype=np.uint32)
        hd.attrs["NumPart_ThisFile"] = npart
        hd.attrs["NumPart_Total"] = npart
        hd.attrs["NumPart_Total_HighWord"] = np.zeros(6, dtype=np.uint32)
        hd.attrs["MassTable"] = np.zeros(6)
        hd.attrs["Time"] = 0.0
        hd.attrs["Redshift"] = 0.0
        hd.attrs["BoxSize"] = BOX
        hd.attrs["NumFilesPerSnapshot"] = 1
        hd.attrs["Flag_Metals"] = N_SPECIES
        hd.attrs["Flag_DoublePrecision"] = 1
        g = f.create_group("PartType0")
        g["Coordinates"] = x
        g["Velocities"] = v
        g["ParticleIDs"] = np.arange(1, n + 1, dtype=np.uint32)
        g["Masses"] = m
        g["InternalEnergy"] = u
        g["Metallicity"] = Z
        g["KernelMaxRadius"] = np.full(n, h)


if __name__ == "__main__":
    make_ics(sys.argv[1] if len(sys.argv) > 1 else "turb_diff_metals_ics.hdf5", sys.argv[2] if len(sys.argv) > 2 else "rate")
