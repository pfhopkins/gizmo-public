/* KETJU run parameters; included in struct global_data_all_processes */
  double KetjuRegionRadius;         /*!< physical radius of the regions around their centres [code units] */
  double KetjuMinStarMass;          /*!< smallest mass of a star that is a region centre [code units]; 0: no star is one */
  double KetjuIntegrationTolerance; /*!< relative tolerance of the MSTAR integration */
  int    KetjuUseStarStarSoftening; /*!< 1: the gravitational softening also acts between the stars of a region */
  int    KetjuMaxStepCount;         /*!< largest number of steps of one MSTAR integration; 0: no limit */
