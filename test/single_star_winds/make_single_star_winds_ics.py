"""Initial conditions of test/single_star_winds: a lattice of 8^3 gas cells of 1 Msun at rest in a 20 pc box (units pc,
Msun, km/s) and one single star near its centre, given its drawn mass, birth metallicity, formation time, mass, birth mass, wind
age and state."""
import h5py
import numpy as np

N_SIDE, BOX = 8, 20.0
STAR_POS = (10.9, 10.3, 9.5)   # off the centre, so that the directions to the cells do not cancel by symmetry


def make_single_star_winds_ics(path, m_drawn, z_birth, t_form, m_now, wind_log_age, dead):
    g = (np.arange(N_SIDE) + 0.5) * BOX / N_SIDE
    pos = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    n = len(pos)
    with h5py.File(path, "w") as f:
        npart = np.array([n, 0, 0, 0, 1, 0])
        h = f.create_group("Header")
        h.attrs.update(NumPart_ThisFile=npart, NumPart_Total=npart, NumPart_Total_HighWord=np.zeros(6, dtype=np.uint32),
                       MassTable=np.zeros(6), Time=0.0, Redshift=0.0, BoxSize=BOX, NumFilesPerSnapshot=1, Omega0=0.0,
                       OmegaLambda=0.0, HubbleParam=1.0, Flag_Sfr=1, Flag_Cooling=0, Flag_StellarAge=1, Flag_Metals=0,
                       Flag_Feedback=0, Flag_DoublePrecision=1)
        p = f.create_group("PartType0")
        p["Coordinates"] = pos
        p["Velocities"] = np.zeros((n, 3))
        p["ParticleIDs"] = np.arange(1, n + 1, dtype=np.uint64)
        p["Masses"] = np.ones(n)
        p["InternalEnergy"] = np.full(n, 10.0)   # above MinGasTemp after the dilution by the wind
        s = f.create_group("PartType4")
        s["Coordinates"] = np.array([STAR_POS])
        s["Velocities"] = np.zeros((1, 3))
        s["ParticleIDs"] = np.array([1001], dtype=np.uint64)
        s["Masses"] = np.array([m_now])
        s["StellarFormationTime"] = np.array([t_form])
        s["SingleStarDrawnMass"] = np.array([m_drawn])
        s["SingleStarBirthMetallicity"] = np.array([z_birth])
        s["SingleStarBirthMass"] = np.array([m_drawn])              # the star has returned m_drawn - m_now of wind
        s["SingleStarLastWindLogAge"] = np.array([wind_log_age])    # up to this table age [log10 yr]
        s["SingleStarEventBits"] = np.array([dead], dtype=np.int32)
