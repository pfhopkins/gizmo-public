"""Initial conditions of test/single_star_type_ia: a lattice of 8^3 gas cells at rest in a 4 kpc box (units kpc, Msun, km/s) and
white dwarfs at rest at random places within 1 kpc of its centre, given the drawn mass of their progenitors, birth metallicity and
formation time."""
import h5py
import numpy as np

N_SIDE, BOX, R_DWARFS, SEED = 8, 4.0, 1.0, 20261215


def dwarf_positions(n):
    rng = np.random.default_rng(SEED)
    d = rng.normal(size=(n, 3))
    return 0.5 * BOX + R_DWARFS * rng.random((n, 1)) ** (1.0 / 3.0) * d / np.sqrt((d ** 2).sum(1))[:, None]


def make_single_star_type_ia_ics(path, m_cell, ids, pos, m_dwarf, m_drawn, z_birth, t_form, bits=2):
    g = (np.arange(N_SIDE) + 0.5) * BOX / N_SIDE
    gas = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    n, ns = len(gas), len(ids)
    with h5py.File(path, "w") as f:
        npart = np.array([n, 0, 0, 0, ns, 0])
        h = f.create_group("Header")
        h.attrs.update(NumPart_ThisFile=npart, NumPart_Total=npart, NumPart_Total_HighWord=np.zeros(6, dtype=np.uint32),
                       MassTable=np.zeros(6), Time=0.0, Redshift=0.0, BoxSize=BOX, NumFilesPerSnapshot=1, Omega0=0.0,
                       OmegaLambda=0.0, HubbleParam=1.0, Flag_Sfr=1, Flag_Cooling=0, Flag_StellarAge=1, Flag_Metals=0,
                       Flag_Feedback=0, Flag_DoublePrecision=1)
        p = f.create_group("PartType0")
        p["Coordinates"] = gas
        p["Velocities"] = np.zeros((n, 3))
        p["ParticleIDs"] = np.arange(1, n + 1, dtype=np.uint64)
        p["Masses"] = np.full(n, float(m_cell))
        p["InternalEnergy"] = np.full(n, 1.0)
        s = f.create_group("PartType4")
        s["Coordinates"] = pos
        s["Velocities"] = np.zeros((ns, 3))
        s["ParticleIDs"] = np.asarray(ids, dtype=np.uint64)
        s["Masses"] = np.broadcast_to(np.asarray(m_dwarf, dtype=float), (ns,)).copy()
        s["StellarFormationTime"] = np.full(ns, float(t_form))
        s["SingleStarDrawnMass"] = np.asarray(m_drawn, dtype=float)
        s["SingleStarBirthMetallicity"] = np.full(ns, float(z_birth))
        s["SingleStarEventBits"] = np.broadcast_to(np.asarray(bits, dtype=np.int32), (ns,)).copy()   # 2: white dwarf, 0: alive
