"""ICs for stella_stromgren_fronts: a periodic 0.075 kpc box of 30^3 gas cells of 1 Msun on a jittered lattice (n_H ~ 2 cm^-3, metal free,
at rest), and single stars in PartType4 given by drawn mass [Msun], birth metallicity and formation time. Units kpc, 1e10 Msun, km/s."""
import h5py
import numpy as np

BOX, NG = 0.075, 30
M_CELL = 1.0e-10   # 1 Msun
U_GAS = 150.0      # (km/s)^2; replaced by InitGasTemp of the parameter file


def make_stella_stromgren_fronts_ics(path, stars, seed=5):
    """stars: list of dicts with id, M [Msun], Z, tform [code time], pos [kpc]; M = 0 is a Type-4 particle without a single-star record"""
    rng = np.random.default_rng(seed)
    a = BOX / NG
    g1 = (np.arange(NG) + 0.5) * a
    gpos = np.stack(np.meshgrid(g1, g1, g1, indexing="ij"), -1).reshape(-1, 3)
    gpos += rng.uniform(-0.2, 0.2, gpos.shape) * a
    ngas, n = len(gpos), len(stars)
    M = np.array([s["M"] for s in stars])
    with h5py.File(path, "w") as F:
        npart = np.array([ngas, 0, 0, 0, n, 0])
        h = F.create_group("Header")
        h.attrs.update(NumPart_ThisFile=npart, NumPart_Total=npart, NumPart_Total_HighWord=np.zeros(6, dtype=np.uint32), MassTable=np.zeros(6),
                       Time=0.0, Redshift=0.0, BoxSize=BOX, NumFilesPerSnapshot=1, Omega0=0.0, OmegaLambda=0.0, HubbleParam=1.0,
                       Flag_Sfr=1, Flag_Cooling=0, Flag_StellarAge=1, Flag_Metals=0, Flag_Feedback=0, Flag_DoublePrecision=1)
        p = F.create_group("PartType0")
        p["Coordinates"] = gpos; p["Velocities"] = np.zeros((ngas, 3)); p["ParticleIDs"] = np.arange(100001, 100001 + ngas, dtype=np.uint32)
        p["Masses"] = np.full(ngas, M_CELL); p["InternalEnergy"] = np.full(ngas, U_GAS)
        q = F.create_group("PartType4")
        q["Coordinates"] = np.array([s["pos"] for s in stars]); q["Velocities"] = np.zeros((n, 3))
        q["ParticleIDs"] = np.array([s["id"] for s in stars], dtype=np.uint32)
        q["Masses"] = np.where(M > 0, M, 10.0) / 1.0e10
        q["StellarFormationTime"] = np.array([s["tform"] for s in stars])
        q["SingleStarDrawnMass"] = M
        q["SingleStarBirthMetallicity"] = np.array([s["Z"] for s in stars])
        q["SingleStarBirthDensity"] = np.zeros(n)   # unknown: no onset delay beyond the pre-main sequence
    return ngas
