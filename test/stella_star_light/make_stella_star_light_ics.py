"""ICs for stella_star_light: a periodic 1 kpc box of 8^3 gas cells at n_H ~ 1e-9 cm^-3 (metal free, at rest), and single stars in
PartType4 given by drawn mass [Msun], birth metallicity and formation time. Units kpc, 1e10 Msun, km/s."""
import h5py
import numpy as np

BOX, NG = 1.0, 8
M_CELL = 6.3e-15   # 1e10 Msun: n_H ~ 1e-9 cm^-3 at X = 0.76
U_GAS = 150.0      # (km/s)^2: ~1e4 K


def make_stella_star_light_ics(path, stars, seed=12):
    """stars: list of dicts with id, M [Msun], Z, tform [code time]; M = 0 is a Type-4 particle without a single-star record"""
    rng = np.random.default_rng(seed)
    g1 = (np.arange(NG) + 0.5) * BOX / NG
    gpos = np.stack(np.meshgrid(g1, g1, g1, indexing="ij"), -1).reshape(-1, 3)
    ngas, n = len(gpos), len(stars)
    M = np.array([s["M"] for s in stars])
    with h5py.File(path, "w") as F:
        npart = np.array([ngas, 0, 0, 0, n, 0])
        h = F.create_group("Header")
        h.attrs.update(NumPart_ThisFile=npart, NumPart_Total=npart, NumPart_Total_HighWord=np.zeros(6, dtype=np.uint32), MassTable=np.zeros(6),
                       Time=0.0, Redshift=0.0, BoxSize=BOX, NumFilesPerSnapshot=1, Omega0=0.0, OmegaLambda=0.0, HubbleParam=1.0,
                       Flag_Sfr=1, Flag_Cooling=0, Flag_StellarAge=1, Flag_Metals=0, Flag_Feedback=0, Flag_DoublePrecision=1)
        p = F.create_group("PartType0")
        p["Coordinates"] = gpos; p["Velocities"] = np.zeros((ngas, 3)); p["ParticleIDs"] = np.arange(1, ngas + 1, dtype=np.uint32)
        p["Masses"] = np.full(ngas, M_CELL); p["InternalEnergy"] = np.full(ngas, U_GAS)
        q = F.create_group("PartType4")
        q["Coordinates"] = rng.uniform(0.05, 0.95, (n, 3)); q["Velocities"] = np.zeros((n, 3))
        q["ParticleIDs"] = np.array([s["id"] for s in stars], dtype=np.uint32)
        q["Masses"] = np.where(M > 0, M, 10.0) / 1.0e10
        q["StellarFormationTime"] = np.array([s["tform"] for s in stars])
        q["SingleStarDrawnMass"] = M
        q["SingleStarBirthMetallicity"] = np.array([s["Z"] for s in stars])
