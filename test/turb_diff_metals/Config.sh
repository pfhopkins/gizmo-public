########################################
# turb_diff_metals -- turbulent metal diffusion with individual timesteps: periodic MFM box, 20^3 cells, no gravity.
# Three metal species (METALS with GALSF_FB_FIRE_RPROCESS=2 adds two passive ones). The test adds
# METALS_EXACT_PAIRWISE_EXCHANGE (and TURB_DIFF_METALS_LOWORDER for the debit-bound case).
########################################
HYDRO_MESHLESS_FINITE_MASS
BOX_PERIODIC
SELFGRAVITY_OFF
EOS_GAMMA=(5.0/3.0)
METALS
GALSF_FB_FIRE_RPROCESS=2
TURB_DIFF_METALS
INPUT_IN_DOUBLEPRECISION
OUTPUT_IN_DOUBLEPRECISION
STOP_WHEN_BELOW_MINTIMESTEP
