#!/usr/bin/env python3
"""Initial conditions for HII_PDR_slab: a 1D periodic line of uniform, neutral, solar-metallicity gas with the 30 Msun
ZAMS star of the HII_region test at its centre. The gas is frozen (FREEZE_HYDRO_FULL), so the run relaxes to the
equilibrium ionization and thermal structure of a plane-parallel HII region and PDR on either side of the star.

In 1D a particle's mass is its density times its length, with a cross-section of one code length squared, so the star's
ionizing photon rate Q enters each side as a flux Q / (2 pc^2). The cell count is even, so no cell sits on the star
(sources skip a neighbour at zero distance)."""

import h5py
import numpy as np

X_H = 0.76
PC_CM, MSUN_G, PROTONMASS_CGS = 3.09e18, 1.989e33, 1.6726e-24   # the run's units (HII_PDR_slab.params)
RHO_UNIT = MSUN_G / PC_CM**3
# [Z_total, He, C, N, O, Ne, Mg, Si, S, Ca, Fe], as in HII_region
Z_SOLAR = np.array([0.02, 0.28, 2.53e-3, 7.41e-4, 6.13e-3, 1.20e-3, 5.91e-4, 6.83e-4, 4.09e-4, 6.44e-5, 1.17e-3], dtype=np.float32)
M_STAR = 30.0


def make_HII_PDR_slab_ics(output_file="HII_PDR_slab_ics.hdf5", dx=0.003, box=2.0, n_h=1e3):
    n = 2 * int(round(box / (2 * dx)))
    dx = box / n
    rho = n_h * PROTONMASS_CGS / X_H / RHO_UNIT
    pos = np.zeros((n, 3)); pos[:, 0] = (np.arange(n) + 0.5) * dx
    with h5py.File(output_file, "w") as f:
        npart = np.array([n, 0, 0, 0, 0, 1], dtype=np.int32)
        h = f.create_group("Header")
        h.attrs["NumPart_ThisFile"] = npart
        h.attrs["NumPart_Total"] = npart.astype(np.uint32)
        h.attrs["NumPart_Total_HighWord"] = np.zeros(6, dtype=np.uint32)
        h.attrs["MassTable"] = np.zeros(6)
        for k, v in (("Time", 0.0), ("Redshift", 0.0), ("BoxSize", box), ("NumFilesPerSnapshot", 1), ("Omega0", 0.0),
                     ("OmegaLambda", 0.0), ("HubbleParam", 1.0)):
            h.attrs[k] = v
        for flag in ("Flag_Sfr", "Flag_Cooling", "Flag_Feedback", "Flag_DoublePrecision"):
            h.attrs[flag] = 0
        h.attrs["Flag_StellarAge"] = 1
        h.attrs["Flag_Metals"] = len(Z_SOLAR)
        g = f.create_group("PartType0")
        g.create_dataset("Coordinates", data=pos)
        g.create_dataset("Velocities", data=np.zeros((n, 3), dtype=np.float32))
        g.create_dataset("Masses", data=np.full(n, rho * dx, dtype=np.float32))
        g.create_dataset("ParticleIDs", data=np.arange(1, n + 1, dtype=np.int32))
        g.create_dataset("Metallicity", data=np.tile(Z_SOLAR, (n, 1)))
        s = f.create_group("PartType5")
        s.create_dataset("Coordinates", data=np.array([[box / 2, 0.0, 0.0]]))
        s.create_dataset("Velocities", data=np.zeros((1, 3), dtype=np.float32))
        s.create_dataset("Masses", data=np.array([M_STAR], dtype=np.float32))
        s.create_dataset("ParticleIDs", data=np.array([n + 1], dtype=np.int32))
        s.create_dataset("Metallicity", data=Z_SOLAR.reshape(1, -1))
        s.create_dataset("StellarAge", data=np.array([0.0], dtype=np.float32))
        s.create_dataset("ProtoStellarStage", data=np.array([5], dtype=np.int32))  # main sequence
        s.create_dataset("ProtoStellarRadius_inSolar", data=np.array([max(10. * M_STAR, 5.24 * M_STAR**(1. / 3.))], dtype=np.float32))
        s.create_dataset("StarLuminosity_Solar", data=np.array([1.0], dtype=np.float32))
        s.create_dataset("ZAMS_Mass", data=np.array([M_STAR], dtype=np.float32))
        s.create_dataset("ProtoStellarAge", data=np.array([0.0], dtype=np.float32))
        s.create_dataset("Sink_Formation_Mass", data=np.array([M_STAR], dtype=np.float32))
    return output_file


if __name__ == "__main__":
    make_HII_PDR_slab_ics()
