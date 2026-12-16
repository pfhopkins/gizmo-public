"""ICs for stella_radpressure: a periodic box of 16^3 gas cells 10 pc apart, at rest; the half x < 80 pc at n = rho / m_p = 7.5 cm^-3,
the other half at 0.3 cm^-3. Single stars in PartType4 given by drawn mass [Msun], birth metallicity, formation time [code] and position
[code]. Units kpc, 1e10 Msun, km/s."""
import h5py
import numpy as np

NG, A = 16, 0.01                     # cells per side, spacing [kpc]
BOX = NG * A
UM, UL, MP = 1.989e43, 3.085678e21, 1.6726e-24
N_THICK, N_THIN = 7.5, 0.3           # rho / m_p [cm^-3]
U_GAS = 1.0                          # (km/s)^2, cold: FREEZE_HYDRO leaves it unused


def cell_mass(n):
    return n * MP * (A * UL) ** 3 / UM


def make_stella_radpressure_ics(path, stars):
    """stars: list of dicts with id, M [Msun] (0: a Type-4 particle without a single-star record), Z, tform, pos"""
    g1 = (np.arange(NG) + 0.5) * A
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
        p["Masses"] = np.where(gpos[:, 0] < 0.5 * BOX, cell_mass(N_THICK), cell_mass(N_THIN)); p["InternalEnergy"] = np.full(ngas, U_GAS)
        q = F.create_group("PartType4")
        q["Coordinates"] = np.array([s["pos"] for s in stars]); q["Velocities"] = np.zeros((n, 3))
        q["ParticleIDs"] = np.array([s["id"] for s in stars], dtype=np.uint32)
        q["Masses"] = np.where(M > 0, M, 10.0) / 1.0e10
        q["StellarFormationTime"] = np.array([s["tform"] for s in stars])
        q["SingleStarDrawnMass"] = M
        q["SingleStarBirthMetallicity"] = np.array([s["Z"] for s in stars])
