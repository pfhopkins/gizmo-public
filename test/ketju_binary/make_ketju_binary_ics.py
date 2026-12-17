"""ICs for test/ketju_binary: a 1.0 + 0.3 Msun Kepler pair (a = 1000 AU, e = 0.9, inclined, between the apsides, with a small
centre-of-mass velocity; IDs 1 and 2) and a far light star (ID 3). The orbit is set up in cgs, with the code's G, and written
in the units asked for; the code's units carry 1/h, as everywhere in GIZMO."""
import h5py
import numpy as np

G = 6.672e-8                                     # cgs, as GRAVITY_G_CGS
MSUN, AU = 1.989e33, 1.496e13
MASS = np.array([1.0, 0.3]) * MSUN
SEMI_MAJOR_AXIS, ECCENTRICITY, MEAN_ANOMALY = 1000 * AU, 0.9, 1.0
V_COM = np.array([3e3, -4e3, 5e3])               # cm/s
KPC_UNITS = dict(UnitLength_in_cm=3.085678e21, UnitMass_in_g=1.989e43, UnitVelocity_in_cm_per_s=1e5, HubbleParam=1.0)


def rotation():
    """orbital plane to box axes: node, inclination and argument of pericentre all different from zero"""
    def rz(t): return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
    def rx(t): return np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])
    return rz(0.7) @ rx(1.1) @ rz(0.4)


def pair_cgs():
    """positions and velocities (cgs) of the two stars"""
    a, e, mu = SEMI_MAJOR_AXIS, ECCENTRICITY, G * MASS.sum()
    E = MEAN_ANOMALY
    for _ in range(100):
        E -= (E - e * np.sin(E) - MEAN_ANOMALY) / (1 - e * np.cos(E))
    b = np.sqrt(1 - e * e)
    Edot = np.sqrt(mu / a**3) / (1 - e * np.cos(E))
    r = rotation() @ np.array([a * (np.cos(E) - e), a * b * np.sin(E), 0])
    v = rotation() @ np.array([-a * np.sin(E) * Edot, a * b * np.cos(E) * Edot, 0])
    f = MASS / MASS.sum()
    return np.array([f[1] * r, -f[0] * r]), np.array([f[1] * v, -f[0] * v]) + V_COM


def write_ics(filename="ketju_binary_ics.hdf5", units=KPC_UNITS):
    h = units["HubbleParam"]
    length, mass, velocity = units["UnitLength_in_cm"] / h, units["UnitMass_in_g"] / h, units["UnitVelocity_in_cm_per_s"]
    x, v = pair_cgs()
    x = np.vstack([x, [1000 * SEMI_MAJOR_AXIS, 0, 0]]); v = np.vstack([v, [0, 0, 0]]); m = np.append(MASS, 0.01 * MSUN)
    with h5py.File(filename, "w") as f:
        n = [0, 0, 0, 0, len(m), 0]
        f.create_group("Header").attrs.update(dict(NumPart_ThisFile=n, NumPart_Total=n, NumPart_Total_HighWord=[0] * 6, MassTable=[0.0] * 6, Time=0.0,
                                                   Redshift=0.0, BoxSize=1.0, NumFilesPerSnapshot=1, Omega0=0.0, OmegaLambda=0.0, HubbleParam=h,
                                                   Flag_Sfr=0, Flag_Cooling=0, Flag_StellarAge=0, Flag_Metals=0, Flag_Feedback=0, Flag_DoublePrecision=1))
        g = f.create_group("PartType4")
        g["Coordinates"], g["Velocities"], g["Masses"] = x / length, v / velocity, m / mass
        g["ParticleIDs"] = np.arange(1, len(m) + 1, dtype=np.uint64)


if __name__ == "__main__":
    write_ics()
