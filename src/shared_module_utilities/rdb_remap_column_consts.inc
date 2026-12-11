! rdb_remap_column_consts.inc -- constants of record of
! `rdb_remap_column_core.inc`.  #include ONCE in the SPECIFICATION part of each
! module that includes the core (a second include is a redeclaration error);
! the consumer supplies `use rdb_constants, only: wp`.

   real(wp), parameter :: H_NEGLECT = 1.0e-30_wp
      !! Tiny thickness floor for the PPM_H4 edge singularity guard; only fires
      !! on degenerate (vanishing-layer) columns. White & Adcroft 2008.
   real(wp), parameter :: H_MIN_FRAC = 1.0e-5_wp
      !! Relative thickness floor in the PPM_H4 edge stencil when a consecutive
      !! thickness pair sums to ~0.
   real(wp), parameter :: H_RATIO_FLOOR = 1.0e-12_wp
      !! Relative thickness-ratio floor in the PQM implicit-h4 edge-value
      !! stencil (White & Adcroft 2008, roundoff-safe).
   real(wp), parameter :: PQM_MIN_FRAC = 1.0e-6_wp
      !! Boundary-closure guard for the PQM 4th-order one-sided end fit
      !! (White & Adcroft 2008).
