# HII_PDR_slab

A plane-parallel HII region and photodissociation region (PDR) relaxing to equilibrium in frozen gas, to exercise the
STARFORGE default HII-region thermochemistry (`SINGLE_STAR_RT_DEFAULTS` with `RT_CHEM_PHOTOION`): the unresolved-front
line masking `RT_PHOTOION_FRONT_LINE_MASKING` with its resolved-front weight, case A/B recombination
`RT_PHOTOION_RECOMB_CASEB`, H2 photoionization `RT_CHEM_PHOTOION_H2`, and the refractory depletion of the cooling tables
`COOL_TABLE_REFRACTORY_GASFRAC`. None of them is set in the Config: they are defaults.

## Setup

- 1D (`BOX_SPATIAL_DIMENSION=1`), periodic line of 2 pc, uniform neutral gas at n_H = 1e3 cm^-3 with the solar
  abundances of `HII_region`, frozen (`FREEZE_HYDRO_FULL`). Generator: `make_HII_PDR_slab_ics.py` (dx = 0.003 pc, 666 cells;
  the cell count is even so that no cell sits on the star, since source injection skips a neighbour at zero distance).
- The `HII_region` test's 30 Msun ZAMS star at the centre. In 1D a cell's mass is its density times its length with a
  cross-section of one code length squared, so each side sees a flux Phi = Q / (2 pc^2) = 3.1e11 cm^-2 s^-1.
- Full STARFORGE band set (ionizing, photoelectric, NUV, optical-NIR, IR); reduced speed of light 300 km/s; radiation
  pressure off.
- `MinGasTemp 2.73`. The HII_region tests use 500 (a Mach-5 shell in a ~310 K ambient); here the gas is frozen, so
  there is no shell and the floor is left at the CMB temperature.
- Boundary: `RT_OPEN_BOX_BOUNDARY`. Radiation reaching the ends of the line (1 pc from the star on either side, the same
  periodic face) leaves at its outgoing half-range flux, and the `RT_ISRF_BACKGROUND` field
  (`InterstellarRadiationFieldStrength 1`, no ionizing part) enters there at c u / 4. The default edge-layer reset to the
  background cannot be used: in 1D every cell has y = z = 0, so it would reset every cell. The gas is frozen, so only the
  radiation sees the boundary. The column from the star to the end is 3.1e21 cm^-2 (A_V ~ 1.6). The star's field is
  still above the background there in every band (photoelectric 1.7x), so the PDR is truncated well before the H/H2
  transition.
- 10 kyr. The ionization front settles within ~5 kyr (the recombination time in the HII region is ~150 yr); the H2
  fraction does not (formation time ~1 Myr).
- The front masking's weight is f_mixed = min(1, 17.7 / tau_cell), with tau_cell = sigma n_H dx. Here tau_cell = 31, so
  f_mixed = 0.57 and both the masked and the unmasked parts of the cooling act.
- Q, the star's ionizing photon rate, is computed as the code injects it, from the snapshot's `StarLuminosity_Solar` and
  `ProtoStellarRadius_inSolar`: the blackbody fraction of the luminosity in the 13.6-500 eV band
  (`stellar_lum_in_band`) over the band's mean photon energy `rt_nu_eff_eV` (18.6 eV; `rt_get_sigma`).

## Checks (second half of the run)

| Check | Criterion | Measured |
|---|---|---|
| Ionization balance: recombinations per side / Phi | 1 within 5% | 0.998 |
| Front (x_HII = 0.5) against the Stromgren depth Phi / (alpha_B(T_HII) n_e n_H), every snapshot | within 5% | worst 1.4% |
| The ionizing band stops at the front | 0.05 pc past / 0.05 pc inside < 1e-3 | 2e-34 |
| The photoelectric band passes the front | 0.2 pc past / at the front > 0.05 | 0.20 |

The front does not settle to a fixed point. In every front treatment, including none, it jitters by about +-2% of its
depth without drifting. The check is therefore made per snapshot rather than on the motion.

The "Measured" column is from the commit that added this test, on 4 ranks (Q = 5.853e48 /s, T_HII = 7280 K, front at
0.295 pc).

## Output

`HII_PDR_slab_profiles.png`: temperature, the band energy densities and the chemistry (x_HII, x_e, f_H2) against depth,
at the start and the end of the second half of the run, with the Stromgren depth marked.

## Known

This test depends on the round-off guard in `evaluate_NH_from_GradRho` (`core/predict.cc`, on trunk), which treats a
relative density change below 1e-5 across the kernel as zero. Without it, the neutral gas behind the front splits cell
by cell into a cold branch (~35 K, x_e ~ 4e-8) and a warm one (100-1000 K, x_e ~ 1.6e-4, the C+ electrons): on an
exactly uniform line the density gradient is exactly zero in some cells (the column is the kernel's alone) and round-off
in others, where the Sobolev column rho^2/|grad rho| reaches 1e5-1e27 g cm^-2 and shields the carbon-ionizing FUV and the
cosmic rays. The PDR profile is not checked here.

## Future work

The carbon-shielding optical depth tau_C (`cooling/cooling.cc`, `SIMPLE_STEADYSTATE_CHEMISTRY`, the Gong et al. 2017 Eq. 9
form) is computed from the total carbon column, so C+ shields the FUV that ionizes carbon. Only neutral carbon absorbs
there. In a one-zone test at n_H = 1e3 and G0 ~ 530 Habing this cuts the C+ layer, and with it the photoelectric heating,
at modest columns: T = 638 / 419 / 47 K at N_H = 1e21 / 3e21 / 1e22 cm^-2. Using the neutral-carbon column would change
neutral-gas temperatures in STARFORGE generally; this test's PDR (N_H <= 3e21 from the star) is the place to check it.
