/* KETJU per-particle fields; included in struct particle_data.
   KetjuIntegrated follows the Ketju module of GADGET-4 (Copyright (C) 2022 Matias Mannerkoski and contributors, GPLv3). Changed: its type. */
    MyDouble KetjuTreeMass;      /*!< mass the last gravity call used for this particle; 0: not recorded */
    MyIDType KetjuChainID;       /*!< identifies the chain this particle is a member of, the same on all its members; 0: in no chain */
    float KetjuOpenRadius;       /*!< the tree walk opens nodes within this (comoving) distance of a chain member; 0: none */
    short int KetjuIntegrated;   /*!< 1 while the current step of this particle is integrated by MSTAR */
