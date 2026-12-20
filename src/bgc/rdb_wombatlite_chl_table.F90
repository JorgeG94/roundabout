!! Chlorophyll-dependent attenuation table of the WOMBAT-lite light model (DATA).
module rdb_wombatlite_chl_table
   !! Provenance: adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers,
   !! CC-BY-4.0, see LICENSES/CC-BY-4.0-WOMBAT-lite.txt), translated into this model's GPU kernel
   !! structure; changes are listed in that file.
   !!
   !! Diffuse attenuation coefficient `Kd` (m-1) of pure water plus chlorophyll for the blue, green
   !! and red bands of the WOMBAT-lite light model, on 61 rows spaced 20 per decade in
   !! `log10(chlorophyll)` from 0.01 to 10 mg m-3 (row `n` is chlorophyll `10**((n-41)/20)`).
   !!
   !! Origin: the 61 x 3 attenuation columns of the `zbgr` table in
   !! `generic_tracers/generic_WOMBATlite.F90` of ACCESS-NRI GFDL-generic-tracers at commit 4d926d1
   !! (`zbgr(2:4, 1:61)`), copied verbatim: every value checked equal to that file, digit for digit.
   !! That source comments the table only as "Attenuation coefficients for blue, green and red
   !! light" and cites no paper. It is NOT Table 2 of Morel & Maritorena (2001), which gives
   !! per-wavelength `Kw`, `chi` and `e`, not a three-band `Kd` table. The table very likely is the
   !! three-band (RGB) table of NEMO/PISCES (`zrgb`, Lengaigne et al., 2007, Clim. Dyn. 28,
   !! 503-516, a band average of Morel & Maritorena, 2001): its first row 0.01618 / 0.07464 / 0.378
   !! is, from memory, NEMO's first row. That provenance is UNVERIFIED: nobody has compared the
   !! table with the NEMO source. Whether a table WOMBAT-lite likely took from NEMO (CeCILL licence)
   !! may be carried here is a maintainer decision still open (`NOTICE`). The values must stay
   !! verbatim for parity with the WOMBAT-lite reference configuration.
   !!
   !! Column 1 blue (450 nm class), 2 green (550 nm class), 3 red (650 nm class). The row index is
   !! `nint(41 + 20 log10(chl))` with chl clipped to 0.05..10 mg m-3 (`rdb_wombatlite_light`).
   use rdb_constants, only: wp
   implicit none
   private

   public :: WL_CHL_KD, WL_CHL_NROW

   integer, parameter :: WL_CHL_NROW = 61
      !! Rows of the table.
   real(wp), parameter :: WL_CHL_KD(WL_CHL_NROW, 3) = reshape([real(wp) :: &
                                                           0.01618_wp, 0.01654_wp, 0.01693_wp, 0.01736_wp, 0.01782_wp, 0.01831_wp, &
                                                           0.01885_wp, 0.01943_wp, 0.02005_wp, 0.02073_wp, 0.02146_wp, 0.02224_wp, &
                                                           0.02310_wp, 0.02402_wp, 0.02501_wp, 0.02608_wp, 0.02724_wp, 0.02849_wp, &
                                                           0.02984_wp, 0.03131_wp, 0.03288_wp, 0.03459_wp, 0.03643_wp, 0.03842_wp, &
                                                           0.04057_wp, 0.04289_wp, 0.04540_wp, 0.04811_wp, 0.05103_wp, 0.05420_wp, &
                                                           0.05761_wp, 0.06130_wp, 0.06529_wp, 0.06959_wp, 0.07424_wp, 0.07927_wp, &
                                                           0.08470_wp, 0.09056_wp, 0.09690_wp, 0.10374_wp, 0.11114_wp, 0.11912_wp, &
                                                           0.12775_wp, 0.13707_wp, 0.14715_wp, 0.15803_wp, 0.16978_wp, 0.18248_wp, &
                                                           0.19620_wp, 0.21102_wp, 0.22703_wp, 0.24433_wp, 0.26301_wp, 0.28320_wp, &
                                                           0.30502_wp, 0.32858_wp, 0.35404_wp, 0.38154_wp, 0.41125_wp, 0.44336_wp, &
                                                               0.47804_wp, &
                                                           0.07464_wp, 0.07480_wp, 0.07499_wp, 0.07518_wp, 0.07539_wp, 0.07562_wp, &
                                                           0.07586_wp, 0.07613_wp, 0.07641_wp, 0.07672_wp, 0.07705_wp, 0.07741_wp, &
                                                           0.07780_wp, 0.07821_wp, 0.07866_wp, 0.07914_wp, 0.07967_wp, 0.08023_wp, &
                                                           0.08083_wp, 0.08149_wp, 0.08219_wp, 0.08295_wp, 0.08377_wp, 0.08466_wp, &
                                                           0.08561_wp, 0.08664_wp, 0.08775_wp, 0.08894_wp, 0.09023_wp, 0.09162_wp, &
                                                           0.09312_wp, 0.09474_wp, 0.09649_wp, 0.09837_wp, 0.10040_wp, 0.10259_wp, &
                                                           0.10495_wp, 0.10749_wp, 0.11024_wp, 0.11320_wp, 0.11639_wp, 0.11984_wp, &
                                                           0.12356_wp, 0.12757_wp, 0.13189_wp, 0.13655_wp, 0.14158_wp, 0.14701_wp, &
                                                           0.15286_wp, 0.15918_wp, 0.16599_wp, 0.17334_wp, 0.18126_wp, 0.18981_wp, &
                                                           0.19903_wp, 0.20898_wp, 0.21971_wp, 0.23129_wp, 0.24378_wp, 0.25725_wp, &
                                                               0.27178_wp, &
                                                            0.3780_wp, 0.37823_wp, 0.37840_wp, 0.37859_wp, 0.37879_wp, 0.37900_wp, &
                                                           0.37923_wp, 0.37948_wp, 0.37976_wp, 0.38005_wp, 0.38036_wp, 0.38070_wp, &
                                                           0.38107_wp, 0.38146_wp, 0.38189_wp, 0.38235_wp, 0.38285_wp, 0.38338_wp, &
                                                           0.38396_wp, 0.38458_wp, 0.38526_wp, 0.38598_wp, 0.38676_wp, 0.38761_wp, &
                                                           0.38852_wp, 0.38950_wp, 0.39056_wp, 0.39171_wp, 0.39294_wp, 0.39428_wp, &
                                                           0.39572_wp, 0.39727_wp, 0.39894_wp, 0.40075_wp, 0.40270_wp, 0.40480_wp, &
                                                           0.40707_wp, 0.40952_wp, 0.41216_wp, 0.41502_wp, 0.41809_wp, 0.42142_wp, &
                                                           0.42500_wp, 0.42887_wp, 0.43304_wp, 0.43754_wp, 0.44240_wp, 0.44765_wp, &
                                                           0.45331_wp, 0.45942_wp, 0.46601_wp, 0.47313_wp, 0.48080_wp, 0.48909_wp, &
                                                           0.49803_wp, 0.50768_wp, 0.51810_wp, 0.52934_wp, 0.54147_wp, 0.55457_wp, &
                                                               0.56870_wp &
                                                               ], [WL_CHL_NROW, 3])
      !! Kd (m-1), column-major: 61 blue values, then 61 green, then 61 red.

end module rdb_wombatlite_chl_table
