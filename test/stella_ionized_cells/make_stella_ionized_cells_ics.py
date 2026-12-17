"""ICs for stella_ionized_cells: a periodic 0.1 kpc box of 40^3 gas cells of 1 Msun on a jittered lattice (n_H ~ 2 cm^-3, metal free, at rest)
and single stars in PartType4. Units kpc, 1e10 Msun, km/s."""
import h5py
import numpy as np

BOX, NG = 0.1, 40


def make_stella_ionized_cells_ics(path, stars, seed=7, clump=None, ball=None, slab=None):
    """stars: list of dicts with id, M [Msun], Z, tform [code time], pos [kpc], vel [km/s]; clump: (centre, width) [kpc] of a dense cube of 20^3 more cells;
    ball: (centre, radius, radius of the hole [kpc], mass [Msun]) of a cold ball of ~1200 cells in an empty hole;
    slab: (centre of its upper face, width, depth [kpc], mass of a cell [Msun], cells per width) of a cold slab"""
    rng = np.random.default_rng(seed)
    a = BOX / NG
    g1 = (np.arange(NG) + 0.5) * a
    gpos = np.stack(np.meshgrid(g1, g1, g1, indexing="ij"), -1).reshape(-1, 3)
    gpos += rng.uniform(-0.2, 0.2, gpos.shape) * a
    if clump:
        b = clump[1] / 20
        g2 = (np.arange(20) - 9.5) * b
        cpos = np.stack(np.meshgrid(g2, g2, g2, indexing="ij"), -1).reshape(-1, 3) + rng.uniform(-0.2, 0.2, (8000, 3)) * b + clump[0]
        gpos = np.concatenate([gpos[np.abs(gpos - clump[0]).max(axis=1) > 0.5 * clump[1]], cpos])
    ncold = 0
    m_cold = 0.0
    if ball:
        c, r, hole, m_ball = ball
        b = (4.0 / 3.0 * np.pi / 1200) ** (1.0 / 3.0) * r
        g2 = (np.arange(16) - 7.5) * b
        bpos = np.stack(np.meshgrid(g2, g2, g2, indexing="ij"), -1).reshape(-1, 3) + rng.uniform(-0.2, 0.2, (4096, 3)) * b
        bpos = bpos[np.linalg.norm(bpos, axis=1) < r] + c
        gpos, ncold = np.concatenate([gpos[np.linalg.norm(gpos - c, axis=1) > hole], bpos]), len(bpos)
        m_cold = m_ball / ncold
    if slab:
        c, w, dep, m_cold, nw = slab
        b = w / nw
        g2, g3 = (np.arange(nw) - 0.5 * (nw - 1)) * b, -(np.arange(int(round(dep / b))) + 0.5) * b
        spos = np.stack(np.meshgrid(g2, g2, g3, indexing="ij"), -1).reshape(-1, 3)
        spos += rng.uniform(-0.2, 0.2, spos.shape) * b
        d = gpos - c
        gpos, ncold = np.concatenate([gpos[(np.abs(d[:, :2]).max(axis=1) > 0.5 * w) | (d[:, 2] > 0) | (d[:, 2] < -dep)], spos + c]), len(spos)
    ngas, n = len(gpos), len(stars)
    with h5py.File(path, "w") as F:
        npart = np.array([ngas, 0, 0, 0, n, 0])
        h = F.create_group("Header")
        h.attrs.update(NumPart_ThisFile=npart, NumPart_Total=npart, NumPart_Total_HighWord=np.zeros(6, dtype=np.uint32), MassTable=np.zeros(6),
                       Time=0.0, Redshift=0.0, BoxSize=BOX, NumFilesPerSnapshot=1, Omega0=0.0, OmegaLambda=0.0, HubbleParam=1.0,
                       Flag_Sfr=1, Flag_Cooling=0, Flag_StellarAge=1, Flag_Metals=0, Flag_Feedback=0, Flag_DoublePrecision=1)
        p = F.create_group("PartType0")
        p["Coordinates"] = gpos; p["Velocities"] = np.zeros((ngas, 3)); p["ParticleIDs"] = np.arange(100001, 100001 + ngas, dtype=np.uint32)
        mass, u = np.full(ngas, 1.0e-10), np.full(ngas, 150.0)
        if ncold:
            mass[-ncold:], u[-ncold:] = m_cold * 1.0e-10, 0.2
        p["Masses"] = mass; p["InternalEnergy"] = u
        q = F.create_group("PartType4")
        q["Coordinates"] = np.array([s["pos"] for s in stars]); q["Velocities"] = np.array([s["vel"] for s in stars], dtype=float)
        q["ParticleIDs"] = np.array([s["id"] for s in stars], dtype=np.uint32)
        q["Masses"] = np.array([s["M"] for s in stars]) / 1.0e10
        q["StellarFormationTime"] = np.array([s["tform"] for s in stars])
        q["SingleStarDrawnMass"] = np.array([float(s["M"]) for s in stars])
        q["SingleStarBirthMetallicity"] = np.array([s["Z"] for s in stars])
        q["SingleStarBirthDensity"] = np.zeros(n)   # unknown: no onset delay beyond the pre-main sequence
