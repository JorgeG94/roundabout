!! WOMBAT-lite slot type: the index handles of the 13 tracers, the parameter bundle, the source workspace.
module rdb_wombatlite_types
   !! The `ocean_wombatlite_t` slot of `ocean_state_t`. WOMBAT-lite (Buchanan et al., 2025,
   !! WOMBAT-lite model description) carries 13 prognostic tracers in mol kg-1: nitrate, phytoplankton
   !! carbon / iron / chlorophyll, zooplankton carbon / iron, detritus carbon / iron, calcium
   !! carbonate, dissolved inorganic carbon, alkalinity, dissolved iron and oxygen.
   !!
   !! The tracers live in the tracer registry (`multilayer_state_t%tracers(:)`, passive, `budget_id =
   !! NONE`), so every registry-driven operator moves them. This slot holds only their registry
   !! positions: a kernel indexes `tracers(wl%idx(WL_NO3))`, never a lookup by name.
   !!
   !! Device data exists only with `sources` on (`[ocean.wombatlite] sources`): the light and carbonate work
   !! fields of the source step (`alloc` / `enter_data` / `exit_data` / `bytes`, gated on `sources`, per the
   !! memory gating contract in `docs/codebase/CONTRACTS.md`), scratch recomputed every source call. With
   !! `sources` off the slot is a few host integers, `bytes` 0. `sinking` (needs `sources`) adds the sinking speed
   !! and the solve scratch, and the three sediment pools and the burial and iron-floor ledgers (2-D, restart
   !! state). `gas_exchange` (needs `sources`) adds 2-D fields: the per-step inputs (wind speed squared,
   !! open-water fraction, sea-level pressure), the two interval-mean accumulators of the thermo window (restart
   !! state, with their window counters), and the CO2 / O2 fluxes, applied piston velocities and cap flag of the
   !! last source call (scratch). `runoff_loads` and `virtual_flux` (need `sources`) add the four load fluxes of
   !! the last source call (scratch), the runoff window mean (restart state, with its window counters) and the
   !! exported restoring flux (scratch); the CO2 series (`co2_file`) is two small host arrays (`co2_t`, `co2_v`).
   !! `dust` (`dust_file`, needs `sources`) adds the blended dust flux read from the file (scratch), its window
   !! mean (restart state, with its counters) and the dust flux of the last source call (scratch).
   !!
   !! The sinking, sediment and burial parts and the parameter values are adapted from WOMBAT-lite (Buchanan
   !! et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0, see LICENSES/CC-BY-4.0-WOMBAT-lite.txt).
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_wombatlite_diags, only: WL_NDG
   implicit none
   private

   public :: ocean_wombatlite_t
   public :: wl_params_t
   public :: wl_params_default
   public :: wl_dgmap_t, wl_dgmap_from_slots
   public :: WL_DG_NPP3D, WL_DG_ZSP3D, WL_DG_PHY_MU, WL_DG_PCHL_MU, WL_DG_PHYGROW, WL_DG_PHYMORL
   public :: WL_DG_PHYMORQ, WL_DG_PHY_LPAR, WL_DG_PHY_LNIT, WL_DG_PHY_LFER, WL_DG_PHY_DFEUPT
   public :: WL_DG_ZOOEPS, WL_DG_ZOOGRAZPHY, WL_DG_ZOOGRAZDET, WL_DG_DETREMI, WL_DG_PIC2POC
   public :: WL_DG_FESOURCES, WL_DG_FESINKS
   public :: WL_NTRACER
   public :: WL_NO3, WL_PHY, WL_PHYFE, WL_O2, WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE
   public :: WL_CACO3, WL_DIC, WL_ALK, WL_FE, WL_PCHL
   public :: WL_NAME, WL_LONG_NAME, WL_UNITS
   public :: WL_NAN

   real(wp), parameter :: WL_NAN = transfer(9221120237041090560_int64, 1.0_wp)
      !! Quiet NaN (bits 7FF8...), built without `ieee_value` so it is legal in device code. The
      !! kernels write it into a cell whose inputs are not finite, so a failure surfaces in the
      !! model's own non-finite check instead of being laundered by a `max`/`min` under `-fast`.
   integer, parameter :: WL_NTRACER = 13
      !! Number of WOMBAT-lite prognostic tracers.
   integer, parameter :: WL_NO3 = 1
      !! Slot ordinal of nitrate (mol N kg-1).
   integer, parameter :: WL_PHY = 2
      !! Slot ordinal of phytoplankton carbon.
   integer, parameter :: WL_PHYFE = 3
      !! Slot ordinal of phytoplankton iron.
   integer, parameter :: WL_O2 = 4
      !! Slot ordinal of dissolved oxygen.
   integer, parameter :: WL_ZOO = 5
      !! Slot ordinal of zooplankton carbon.
   integer, parameter :: WL_ZOOFE = 6
      !! Slot ordinal of zooplankton iron.
   integer, parameter :: WL_DET = 7
      !! Slot ordinal of detrital carbon.
   integer, parameter :: WL_DETFE = 8
      !! Slot ordinal of detrital iron.
   integer, parameter :: WL_CACO3 = 9
      !! Slot ordinal of calcium carbonate.
   integer, parameter :: WL_DIC = 10
      !! Slot ordinal of dissolved inorganic carbon.
   integer, parameter :: WL_ALK = 11
      !! Slot ordinal of alkalinity.
   integer, parameter :: WL_FE = 12
      !! Slot ordinal of dissolved iron.
   integer, parameter :: WL_PCHL = 13
      !! Slot ordinal of phytoplankton chlorophyll.

   integer, parameter :: WL_DG_NPP3D = 1
      !! Slab ordinal of `npp3d` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_ZSP3D = 2
      !! Slab ordinal of `zsp3d` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PHY_MU = 3
      !! Slab ordinal of `phy_mu` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PCHL_MU = 4
      !! Slab ordinal of `pchl_mu` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PHYGROW = 5
      !! Slab ordinal of `phygrow` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PHYMORL = 6
      !! Slab ordinal of `phymorl` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PHYMORQ = 7
      !! Slab ordinal of `phymorq` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PHY_LPAR = 8
      !! Slab ordinal of `phy_lpar` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PHY_LNIT = 9
      !! Slab ordinal of `phy_lnit` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PHY_LFER = 10
      !! Slab ordinal of `phy_lfer` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PHY_DFEUPT = 11
      !! Slab ordinal of `phy_dfeupt` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_ZOOEPS = 12
      !! Slab ordinal of `zooeps` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_ZOOGRAZPHY = 13
      !! Slab ordinal of `zoograzphy` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_ZOOGRAZDET = 14
      !! Slab ordinal of `zoograzdet` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_DETREMI = 15
      !! Slab ordinal of `detremi` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_PIC2POC = 16
      !! Slab ordinal of `pic2poc` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_FESOURCES = 17
      !! Slab ordinal of `fesources` (`rdb_wombatlite_diags`).
   integer, parameter :: WL_DG_FESINKS = 18
      !! Slab ordinal of `fesinks` (`rdb_wombatlite_diags`).

   character(len=8), parameter :: WL_NAME(WL_NTRACER) = [character(len=8) :: &
                                                         "no3", "phy", "phyfe", "o2", "zoo", "zoofe", "det", "detfe", &
                                                         "caco3", "dic", "alk", "fe", "pchl"]
      !! Registry names, in registration order (also the diagnostic and restart names).
   character(len=32), parameter :: WL_LONG_NAME(WL_NTRACER) = [character(len=32) :: &
                                                               "Nitrate", "Phytoplankton", "Phytoplankton iron content", "Oxygen", &
                                                               "Zooplankton", "Zooplankton iron content", "Detritus", &
                                                               "Detrital iron content", "CaCO3", "Dissolved Inorganic Carbon", &
                                                               "Alkalinity", "Dissolved Iron", "Phytoplankton chlorophyll"]
      !! Long names, in registration order.
   character(len=8), parameter :: WL_UNITS = "mol kg-1"
      !! Units of every tracer (molality; biomass in carbon units).

   type :: wl_dgmap_t
      !! The slab slot of each process-rate diagnostic (`0` = not requested, the kernel writes nothing for it).
      !! Plain integer scalars, NO default initialisers (by value into device code, as `wl_params_t`): built on
      !! the host by `wl_dgmap_from_slots`.
      integer :: npp3d
         !! Slab slot of `npp3d` (0 = not requested).
      integer :: zsp3d
         !! Slab slot of `zsp3d` (0 = not requested).
      integer :: phy_mu
         !! Slab slot of `phy_mu` (0 = not requested).
      integer :: pchl_mu
         !! Slab slot of `pchl_mu` (0 = not requested).
      integer :: phygrow
         !! Slab slot of `phygrow` (0 = not requested).
      integer :: phymorl
         !! Slab slot of `phymorl` (0 = not requested).
      integer :: phymorq
         !! Slab slot of `phymorq` (0 = not requested).
      integer :: phy_lpar
         !! Slab slot of `phy_lpar` (0 = not requested).
      integer :: phy_lnit
         !! Slab slot of `phy_lnit` (0 = not requested).
      integer :: phy_lfer
         !! Slab slot of `phy_lfer` (0 = not requested).
      integer :: phy_dfeupt
         !! Slab slot of `phy_dfeupt` (0 = not requested).
      integer :: zooeps
         !! Slab slot of `zooeps` (0 = not requested).
      integer :: zoograzphy
         !! Slab slot of `zoograzphy` (0 = not requested).
      integer :: zoograzdet
         !! Slab slot of `zoograzdet` (0 = not requested).
      integer :: detremi
         !! Slab slot of `detremi` (0 = not requested).
      integer :: pic2poc
         !! Slab slot of `pic2poc` (0 = not requested).
      integer :: fesources
         !! Slab slot of `fesources` (0 = not requested).
      integer :: fesinks
         !! Slab slot of `fesinks` (0 = not requested).
   end type wl_dgmap_t

   type :: wl_params_t
      !! WOMBAT-lite biological parameters (rates in s-1, concentrations as noted) and process
      !! switches: the values `wl_params_default` sets are the values the ACCESS-OM3 reference configuration runs
      !! (Buchanan et al., 2025, model description, "Parameter set and default values"; the two
      !! entries that table lacks, `Rho_0` and `dt_npzd`, are the reference configuration's).
      !! Plain scalars only, NO default initialisers (safe `intent(in)` / by-value into device
      !! code, as `ice_params_t`): the OM3 values are set by `wl_params_default`. A flat POD passed
      !! by value to the kernels, never built in device code.
      real(wp) :: Rho_0
         !! Reference density (kg m-3) converting mol kg-1 to mmol m-3 inside the biology. OM3
         !! parity (the description's table does not list it).
      real(wp) :: dt_npzd
         !! Ecosystem sub-step (s): `nint(dt/dt_npzd)` sub-steps per source call (>= 1).
      real(wp) :: alphabio
         !! Initial slope of the photosynthesis-irradiance curve.
      real(wp) :: abioa
         !! Autotrophic growth rate at 0 degC (s-1).
      real(wp) :: bbioa
         !! Eppley base of autotrophic growth.
      real(wp) :: bbioh
         !! Eppley base of heterotrophic rates.
      real(wp) :: phykn
         !! Phytoplankton nitrate half-saturation (mmol m-3), before the size factor.
      real(wp) :: phykf
         !! Phytoplankton dissolved-iron half-saturation (umol m-3), before the size factor.
      real(wp) :: phyminqc
         !! Minimum chlorophyll:carbon (mg mg-1).
      real(wp) :: phymaxqc
         !! Maximum chlorophyll:carbon (mg mg-1).
      real(wp) :: phytauqc
         !! Chlorophyll:carbon relaxation time (s).
      real(wp) :: phyoptqf
         !! Optimal Fe:C quota (mol mol-1).
      real(wp) :: phymaxqf
         !! Maximum Fe:C quota (mol mol-1).
      real(wp) :: phylmor
         !! Linear phytoplankton mortality (s-1).
      real(wp) :: phyqmor
         !! Quadratic phytoplankton mortality (m3 mmol-1 s-1).
      real(wp) :: phybiot
         !! Phytoplankton biomass above which the size factor grows (mmol m-3).
      real(wp) :: alphabio_tri
         !! Nitrogen-fixer initial slope.
      real(wp) :: trikf
         !! Nitrogen-fixer iron half-saturation (umol m-3).
      real(wp) :: trichlc
         !! Nitrogen-fixer chlorophyll:carbon.
      real(wp) :: trin2c
         !! Nitrogen-fixer N:C.
      real(wp) :: zooCingest
         !! Zooplankton carbon ingestion efficiency.
      real(wp) :: zooCassim
         !! Zooplankton carbon assimilation efficiency.
      real(wp) :: zooFeingest
         !! Zooplankton iron ingestion efficiency.
      real(wp) :: zooFeassim
         !! Zooplankton iron assimilation efficiency.
      real(wp) :: fgutdiss
         !! Fraction of gut CaCO3 that dissolves.
      real(wp) :: zookz
         !! Zooplankton mortality half-saturation (mmol m-3).
      real(wp) :: zoogmax
         !! Maximum grazing rate at 0 degC (s-1).
      real(wp) :: zooepsphy
         !! Phytoplankton prey capture coefficient (m3 mmol-1 s-1).
      real(wp) :: zooepsdet
         !! Detritus prey capture coefficient (m3 mmol-1 s-1).
      real(wp) :: zoopreyswitch
         !! Prey-switching exponent (Gentleman et al., 2003).
      real(wp) :: zprefphy
         !! Phytoplankton preference.
      real(wp) :: zprefdet
         !! Detritus preference.
      real(wp) :: zoolmor
         !! Linear zooplankton mortality (s-1).
      real(wp) :: zooqmor
         !! Quadratic zooplankton mortality (m3 mmol-1 s-1).
      real(wp) :: detlrem
         !! Detritus remineralisation rate at 0 degC (s-1).
      real(wp) :: caco3lrem
         !! Static-CaCO3 dissolution rate (s-1), used when `do_caco3_dynamics` is off.
      real(wp) :: f_inorg
         !! Base PIC:POC production ratio.
      real(wp) :: disscal
         !! Calcite dissolution rate (s-1).
      real(wp) :: dissara
         !! Aragonite dissolution rate (s-1).
      real(wp) :: dissdet
         !! Detritus-driven (microenvironment) dissolution coefficient.
      real(wp) :: ligW
         !! Weak-ligand concentration (umol m-3).
      real(wp) :: ligS
         !! Strong-ligand concentration (umol m-3).
      real(wp) :: dfefloor
         !! Dissolved-iron floor (umol m-3) in columns deeper than 200 m.
      real(wp) :: kscav_dfe
         !! Particle scavenging rate of iron (m3 mmol-1 s-1).
      real(wp) :: kcoag_dfe
         !! Colloid coagulation rate of iron.
      real(wp) :: kagg_col
         !! Colloid aggregation rate.
      real(wp) :: kagg_kcol
         !! Colloid aggregation half-saturation (umol m-3).
      real(wp) :: wdetbio
         !! Detritus sinking speed per (mmol C m-3)**0.21 of surface phytoplankton above `phybiot` (m s-1).
      real(wp) :: wdetmax
         !! Detritus sinking speed reached at 5000 m of depth (m s-1). Not a cap: the linear pull toward it
         !! continues below 5000 m, so deeper layers sink faster than `wdetmax` (as the reference).
      real(wp) :: wcaco3
         !! CaCO3 sinking speed per surface phytoplankton as `wdetbio` is for detritus (m s-1): CaCO3 sinks at
         !! the detritus speed times `wcaco3/wdetbio`.
      real(wp) :: bottom_thickness
         !! Thickness of the bottom water the sediment sees (m): its properties are the thickness-weighted mean
         !! of the lowest `bottom_thickness` metres of live water.
      real(wp) :: detlrem_sed
         !! Sediment detritus remineralisation rate at 0 degC (s-1).
      real(wp) :: caco3lrem_sed
         !! Sediment CaCO3 dissolution rate at 0 degC (s-1).
      real(wp) :: omegamax_sed
         !! Ceiling of the pore-water calcite saturation state in the dissolution law.
      real(wp) :: detfesedfloor
         !! Floor of the detrital-iron sediment pool in columns <= 200 m deep (umol m-2).
      real(wp) :: ffeburymin
         !! Minimum fraction of the iron reaching the sediment that is buried.
      real(wp) :: ffeburymax
         !! Maximum fraction of the iron reaching the sediment that is buried.
      logical :: do_burial
         !! `[ocean.wombatlite] do_burial`: permanent burial of part of the particulate flux to the sediment.
      logical :: do_benthic_denitrification
         !! `[ocean.wombatlite] do_benthic_denitrification`: sedimentary denitrification (Bohlen et al., 2012).
      logical :: do_caco3_dynamics
         !! `[ocean.wombatlite] do_caco3_dynamics`: dynamic CaCO3 production and dissolution.
      logical :: do_colloidal_shunt
         !! `[ocean.wombatlite] do_colloidal_shunt`: the iron colloid pool and coagulation.
      logical :: do_nitrogen_fixation
         !! `[ocean.wombatlite] do_nitrogen_fixation`: implicit N fixation.
   end type wl_params_t

   type :: ocean_wombatlite_t
      !! Registry positions of the WOMBAT-lite tracers.
      logical :: enable = .false.
         !! `[ocean.wombatlite] enable`. Latched from the config BEFORE `ocean_state_t%init`, which
         !! registers the tracers only when it is set.
      integer :: idx(WL_NTRACER) = 0
         !! `idx(WL_NO3)` ... `idx(WL_PCHL)`: position of each tracer in `multilayer%tracers(:)`.
         !! 0 = not registered.
      logical :: sources = .false.
         !! `[ocean.wombatlite] sources`: the light + ecosystem source step. Latched from the config
         !! before `ocean_state_t%init`, which allocates the work fields only when it is set.
      logical :: sinking = .false.
         !! `[ocean.wombatlite] sinking`: detritus, detrital iron and CaCO3 sink, coupled into the implicit
         !! vertical diffusion, and the sediment pools, bottom fluxes and burial act. Needs `sources`. Latched
         !! from the config before `ocean_state_t%init`, which allocates the fields below only when it is set.
      logical :: gas_exchange = .false.
         !! `[ocean.wombatlite] gas_exchange`: air-sea CO2 (into `dic`) and O2 (into `o2`) exchange once per source
         !! call (see `rdb_wombatlite_gasex`). Needs `sources`. Latched from the config before `ocean_state_t%init`,
         !! which allocates the fields below only when it is set.
      real(wp) :: xco2 = 284.3e-6_wp
         !! Atmospheric CO2 mole fraction (mol mol-1), constant (`[ocean.wombatlite] xco2`).
      real(wp) :: xo2 = 0.21_wp
         !! Atmospheric O2 mole fraction (mol mol-1) (`[ocean.wombatlite] xo2`).
      real(wp) :: pa_per_atm = 101325.0_wp
         !! Pa per atmosphere for the sea-level pressure (`[ocean.wombatlite] pa_per_atm`); the standard atmosphere.
      real(wp) :: wind_const = -1.0_wp
         !! Test-only constant 10 m wind speed (m s-1); negative = off (the wind comes from the bulk forcing).
      real(wp) :: gx_t_acc = 0.0_wp
         !! Seconds in the open gas-exchange averaging window (steps folded since the last source call). Restart state.
      real(wp) :: gx_n_acc = 0.0_wp
         !! Steps in the open gas-exchange averaging window. Restart state.
      integer(int64) :: n_capped = 0_int64
         !! Owned cells whose piston velocity the thin-layer cap limited, summed over every source call and rank
         !! since the start of the run (not restart state).
      logical :: runoff_loads = .false.
         !! `[ocean.wombatlite] runoff_loads`: liquid runoff carries `no3`, `det`, `dic`, `alk` (see
         !! `rdb_wombatlite_inputs`). Needs `sources`. Latched before `ocean_state_t%init`.
      logical :: virtual_flux = .false.
         !! `[ocean.wombatlite] virtual_flux`: virtual `no3`, `dic`, `alk` fluxes from the salinity-restoring salt
         !! flux. Needs `sources`. Latched before `ocean_state_t%init`.
      real(wp) :: r_no3 = 0.0_wp, r_det = 0.0_wp, r_dic = 0.0_wp, r_alk = 0.0_wp
         !! Runoff concentrations (mol kg-1) of `no3`, `det`, `dic`, `alk`.
      real(wp) :: v_no3 = 0.0_wp, v_dic = 0.0_wp, v_alk = 0.0_wp
         !! Virtual-flux multipliers `virtual_flux_scale * x_global / sal_global` (mol g-1) of `no3`, `dic`, `alk`.
      real(wp) :: ld_t_acc = 0.0_wp
         !! Seconds in the open runoff averaging window (steps folded since the last source call). Restart state.
      real(wp) :: ld_n_acc = 0.0_wp
         !! Steps in the open runoff averaging window. Restart state.
      real(wp) :: t_step_end = 0.0_wp
         !! Model time (s) at the end of the latest outer step, set by `ocean_wombatlite_step_inputs`: the CO2 series
         !! is read at `t_step_end - gx_t_acc/2`, the middle of the forcing window the source call consumes (the same
         !! window as the gas inputs, on both thermo paths). Not restart state.
      real(wp) :: co2_t_read = 0.0_wp
         !! The time (s since `start_date`) the CO2 series was last read at, and `xco2_applied` the value used (host
         !! scalars, set only with `co2_file`; for tests and logs). Not restart state.
      real(wp) :: xco2_applied = 0.0_wp
         !! The CO2 mole fraction applied by the latest source call with `co2_file`. See `co2_t_read`.
      logical :: co2_hold = .false.
         !! `co2_oor = "hold"`: the CO2 series is held at its end values outside the table.
      real(wp), allocatable :: co2_t(:)
         !! CO2 series record times (s since `[time] start_date`), host only; unallocated without `co2_file`.
      real(wp), allocatable :: co2_v(:)
         !! CO2 series values (mol mol-1) at `co2_t`, host only.
      logical :: dust = .false.
         !! `[ocean.wombatlite] dust_file` is set: dust iron is deposited into `fe` (see
         !! `rdb_wombatlite_dust`). Needs `sources`. Latched before `ocean_state_t%init`.
      logical :: dust_open_water = .false.
         !! `dust_under_ice = "open_water"`: the dust flux is weighted by the open-water fraction.
      real(wp) :: dust_factor = 1.0_wp
         !! Multiplier on the file's flux (net sign: +1 puts `+SFe` into the ocean).
      integer :: dust_id = 0
         !! Registration id of the dust field in the data-input reader.
      real(wp) :: dust_t_acc = 0.0_wp
         !! Seconds in the open dust averaging window (steps folded since the last source call). Restart state.
      real(wp) :: dust_n_acc = 0.0_wp
         !! Steps in the open dust averaging window. Restart state.
      logical :: convert_ts = .false.
         !! The carbonate chemistry gets T/S converted (TEOS-10 CT -> potential temperature, SA ->
         !! practical salinity): `carbonate_ts = "convert"` AND `[ocean.eos] ts_convention =
         !! "cons_abs"`. Otherwise (OM3 parity) the model's T/S go in as they are.
      type(wl_params_t) :: p
         !! Biological parameters and process switches (set by `wl_params_default`; latched from the config before `init`).
      integer :: n_source_calls = 0
         !! Diagnostic counter: source calls so far (one per thermo interval).
      integer :: n_sink_calls = 0
         !! Diagnostic counter: sinking-solve calls so far (one per thermo interval; equals `n_source_calls`).
      integer :: dg_slot(WL_NDG) = 0
         !! Slab slot of each process-rate diagnostic (`rdb_wombatlite_diags`, slab order); 0 = not requested.
         !! Resolved from `[ocean.diag] diags` before `ocean_state_t%init`. Host data.
      integer :: ndg = 0
         !! Number of requested slab diagnostics (the slab has `max(1, ndg)` slots).
      logical :: diag_surf = .false.
         !! `pco2` or `dic_csurf` is requested: the source step re-solves the surface carbonate system into
         !! `pco2_s` / `csurf_s`. Needs `gas_exchange`.
      real(wp), allocatable :: dg(:, :, :, :)
         !! Diagnostics slab `(nx, ny, nz, max(1, ndg))`: the requested process rates of the last source call
         !! (published by the ecosystem kernel; see `rdb_wombatlite_diags`). Allocated with the work fields,
         !! device-present, zero until the first source call. With `sources`.
      real(wp), allocatable :: pco2_s(:, :)
         !! Surface aqueous pCO2 (uatm) of the surface carbonate solve of the last source call. Only with
         !! `gas_exchange` and `diag_surf`.
      real(wp), allocatable :: csurf_s(:, :)
         !! Surface CO2* (mol kg-1, unscaled) of that solve: the `csurf` of the gas flux
         !! law. Only with `gas_exchange` and `diag_surf`.
      real(wp), allocatable :: zw(:, :, :)
         !! Depth of the lower interface of each live layer (m, from the surface).
      real(wp), allocatable :: radbio(:, :, :)
         !! Layer-mean visible PAR (W m-2), from the start-of-call pools.
      real(wp), allocatable :: radmld(:, :, :)
         !! Mixed-layer-mean PAR (W m-2) (the layer's own PAR below the mixed layer).
      real(wp), allocatable :: htotal(:, :, :)
         !! Total-scale [H+] (mol kg-1) of the start-of-call carbonate solve.
      real(wp), allocatable :: co3(:, :, :)
         !! Carbonate ion (mol kg-1).
      real(wp), allocatable :: co2s(:, :, :)
         !! CO2* (mol kg-1).
      real(wp), allocatable :: omega_c(:, :, :)
         !! Calcite saturation state.
      real(wp), allocatable :: omega_a(:, :, :)
         !! Aragonite saturation state.
      real(wp), allocatable :: par0(:, :)
         !! Visible PAR entering the ocean (W m-2) of this call: `SW_VIS_FRAC * sw_net`, 0 when the
         !! model has no shortwave component (dark).
      real(wp), allocatable :: hbl(:, :)
         !! Boundary-layer depth (m) of this call: the EPBL depth, else the KPP depth (`sources` without
         !! either is refused at configure).
      real(wp), allocatable :: wsink(:, :, :)
         !! Detritus (= detrital iron) sinking speed of each live layer (m s-1, positive down), set by the
         !! source step; CaCO3 sinks at `wsink * wcaco3/wdetbio`. Sinking only.
      real(wp), allocatable :: sk_cp(:, :, :)
         !! Scratch of the coupled sinking solve (eliminated super-diagonal). Sinking only.
      real(wp), allocatable :: sk_rhs(:, :, :)
         !! Scratch of the coupled sinking solve (eliminated right-hand side). Sinking only.
      real(wp), allocatable :: kd(:, :, :)
         !! Scalar-diffusivity fill `(nx, ny, nz+1)` for runs without a mixing closure. Sinking only.
      real(wp), allocatable :: det_sediment(:, :)
         !! Sediment detritus carbon pool (mol C m-2). Restart state. Sinking only.
      real(wp), allocatable :: detfe_sediment(:, :)
         !! Sediment detrital iron pool (mol Fe m-2). Restart state. Sinking only.
      real(wp), allocatable :: caco3_sediment(:, :)
         !! Sediment CaCO3 pool (mol C m-2). Restart state. Sinking only.
      real(wp), allocatable :: dep_det(:, :)
         !! Detritus carbon that left the bed layer this call (mol C m-2): scratch between the sinking solve
         !! and the burial step. Sinking only.
      real(wp), allocatable :: dep_detfe(:, :)
         !! Detrital iron that left the bed layer this call (mol Fe m-2). Scratch. Sinking only.
      real(wp), allocatable :: dep_caco3(:, :)
         !! CaCO3 that left the bed layer this call (mol C m-2). Scratch. Sinking only.
      real(wp), allocatable :: bury_c(:, :)
         !! Organic carbon buried permanently since the start of the run (mol C m-2), a diagnostic ledger
         !! (restart state). Sinking only.
      real(wp), allocatable :: bury_fe(:, :)
         !! Iron buried permanently since the start of the run (mol Fe m-2). Restart state. Sinking only.
      real(wp), allocatable :: bury_caco3(:, :)
         !! CaCO3 buried permanently since the start of the run (mol C m-2). Restart state. Sinking only.
      real(wp), allocatable :: fe_sed_floor(:, :)
         !! Iron added to the sediment pool by its shallow-column floor (mol Fe m-2), cumulative: an
         !! EXTERNAL iron source (the reference raises `detfe_sediment` to `detfesedfloor` in columns
         !! <= 200 m). Ledger, restart state (optional). Sinking only.
      real(wp), allocatable :: gx_u10sq(:, :)
         !! Gas exchange input: squared 10 m wind speed (m2 s-2), owned cells. Gas exchange only.
      real(wp), allocatable :: gx_openw(:, :)
         !! Gas exchange input: open-water fraction `1 - ice` (the piston velocity weight). Gas exchange only.
      real(wp), allocatable :: gx_patm(:, :)
         !! Gas exchange input: sea-level pressure (atm; 1 without atmospheric forcing). Gas exchange only.
      real(wp), allocatable :: gx_acc_wo(:, :)
         !! Gas exchange window mean of `openw u10sq` (m2 s-2) over the steps since the last source call
         !! (`acc <- acc + (x - acc) w`, `w = dt/(t_acc + dt)`). Restart state (optional). Gas exchange only.
      real(wp), allocatable :: gx_acc_wop(:, :)
         !! Gas exchange window mean of `openw u10sq patm`. Restart state (optional). Gas exchange only.
      real(wp), allocatable :: gx_capped(:, :)
         !! 1 where the thin-layer cap limited the CO2 or O2 piston velocity of the last source call, else 0.
         !! Scratch. Gas exchange only.
      real(wp), allocatable :: stf_dic(:, :)
         !! Air-sea CO2 flux of the last source call (mol m-2 s-1, positive into the ocean). Gas exchange only.
      real(wp), allocatable :: stf_o2(:, :)
         !! Air-sea O2 flux of the last source call (mol m-2 s-1, positive into the ocean). Gas exchange only.
      real(wp), allocatable :: kw_co2(:, :)
         !! CO2 piston velocity APPLIED in the last source call (m s-1), i.e. after the thin-layer cap (what
         !! `stf_dic` used). Gas exchange only.
      real(wp), allocatable :: kw_o2(:, :)
         !! O2 piston velocity applied in the last source call (m s-1), after the thin-layer cap. Gas exchange only.
      real(wp), allocatable :: ld_acc_lr(:, :)
         !! Window mean of the liquid runoff `sf%lrunoff` (kg m-2 s-1) over the steps since the last source call
         !! (`acc <- acc + (x - acc) w`). Restart state (optional). Allocated with the loads; used by `runoff_loads`.
      real(wp), allocatable :: vf_restore(:, :)
         !! Salinity-restoring salt flux (g m-2 s-1, after the net-zero adjustment) of the latest restoring apply:
         !! the ONE writer is `rdb_ocean_sss_restore :: ocean_sss_restore_apply`, called with it only when
         !! `virtual_flux` is on. Scratch. Allocated with the loads (an input of the flux kernel); with
         !! `runoff_loads` alone it is never written and stays 0.
      real(wp), allocatable :: ld_no3(:, :)
         !! Runoff + virtual `no3` flux of the last source call (mol m-2 s-1, positive into the ocean). Loads only.
      real(wp), allocatable :: ld_det(:, :)
         !! Runoff `det` flux of the last source call (mol m-2 s-1). Loads only.
      real(wp), allocatable :: ld_dic(:, :)
         !! Runoff + virtual `dic` flux of the last source call (mol m-2 s-1; the air-sea part is `stf_dic`).
      real(wp), allocatable :: ld_alk(:, :)
         !! Runoff + virtual `alk` flux of the last source call (mol m-2 s-1). Loads only.
      real(wp), allocatable :: dust_raw(:, :)
         !! The dust-flux field of the file at the current step (mol Fe m-2 s-1, as stored; owned cells, ghosts
         !! and land as the file left them). Scratch rewritten by every step's reader blend. `dust` only.
      real(wp), allocatable :: dust_acc(:, :)
         !! Window mean over the steps since the last source call of the flux put into the ocean
         !! (`dust_factor` x `dust_raw`, zero on land, times the open-water fraction with `dust_under_ice =
         !! "open_water"`; mol Fe m-2 s-1). Restart state (optional). `dust` only.
      real(wp), allocatable :: ld_fe(:, :)
         !! The dust iron flux of the last source call (mol Fe m-2 s-1, positive into the ocean): the budget
         !! term, as `ld_no3` of the loads. `dust` only.
      real(wp), allocatable :: zeuphot(:, :)
         !! Euphotic depth (m): lower interface of the deepest layer whose mid-point PAR exceeds 1 % of
         !! the surface PAR and 0.01 W m-2.
   contains
      procedure :: init => wombatlite_init
      procedure :: alloc => wombatlite_alloc
      procedure :: enter_data => wombatlite_enter_data
      procedure :: exit_data => wombatlite_exit_data
      procedure :: destroy => wombatlite_destroy
      procedure :: bytes => wombatlite_bytes
   end type ocean_wombatlite_t

contains

   pure function wl_params_default() result(p)
      !! The OM3 parameter set and process switches (the values documented at each component of
      !! `wl_params_t`), all three process switches on. Host-side constructor: the bundle itself
      !! carries no default initialisers.
      type(wl_params_t) :: p

      p%Rho_0 = 1035.0_wp
      p%dt_npzd = 900.0_wp
      p%alphabio = 3.0_wp
      p%abioa = 1.0_wp/86400.0_wp
      p%bbioa = 1.070_wp
      p%bbioh = 1.072_wp
      p%phykn = 2.0_wp
      p%phykf = 1.0_wp
      p%phyminqc = 0.004_wp
      p%phymaxqc = 0.030_wp
      p%phytauqc = 86400.0_wp
      p%phyoptqf = 10.0e-6_wp
      p%phymaxqf = 50.0e-6_wp
      p%phylmor = 0.0035_wp/86400.0_wp
      p%phyqmor = 0.05_wp/86400.0_wp
      p%phybiot = 0.6_wp
      p%alphabio_tri = 1.8_wp
      p%trikf = 0.125_wp
      p%trichlc = 0.01_wp
      p%trin2c = 50.0_wp/300.0_wp
      p%zooCingest = 0.86_wp
      p%zooCassim = 0.40_wp
      p%zooFeingest = 0.20_wp
      p%zooFeassim = 0.86_wp
      p%fgutdiss = 0.75_wp
      p%zookz = 0.25_wp
      p%zoogmax = 3.3_wp/86400.0_wp
      p%zooepsphy = 0.30_wp/86400.0_wp
      p%zooepsdet = 1.0_wp/86400.0_wp
      p%zoopreyswitch = 1.8_wp
      p%zprefphy = 1.0_wp
      p%zprefdet = 1.0_wp
      p%zoolmor = 0.001_wp/86400.0_wp
      p%zooqmor = 0.8_wp/86400.0_wp
      p%detlrem = 0.3_wp/86400.0_wp
      p%caco3lrem = 0.01_wp/86400.0_wp
      p%f_inorg = 0.045_wp
      p%disscal = 0.10_wp/86400.0_wp
      p%dissara = 0.10_wp/86400.0_wp
      p%dissdet = 0.2_wp
      p%ligW = 1.7_wp
      p%ligS = 0.4_wp
      p%dfefloor = 0.05_wp
      p%kscav_dfe = 0.01_wp/86400.0_wp
      p%kcoag_dfe = 1.0e-7_wp/86400.0_wp
      p%kagg_col = 0.1_wp/86400.0_wp
      p%kagg_kcol = 2.0_wp
      p%wdetbio = 25.0_wp/86400.0_wp
      p%wdetmax = 42.0_wp/86400.0_wp
      p%wcaco3 = 12.5_wp/86400.0_wp
      p%bottom_thickness = 0.1_wp
      p%detlrem_sed = 0.01_wp/86400.0_wp
      p%caco3lrem_sed = 0.01_wp/86400.0_wp
      p%omegamax_sed = 0.8_wp
      p%detfesedfloor = 30.0_wp
      p%ffeburymin = 0.5_wp
      p%ffeburymax = 0.9_wp
      p%do_burial = .true.
      p%do_benthic_denitrification = .true.
      p%do_caco3_dynamics = .true.
      p%do_colloidal_shunt = .true.
      p%do_nitrogen_fixation = .true.
   end function wl_params_default

   pure function wl_dgmap_from_slots(slot) result(m)
      !! The by-value slot bundle of the kernels from the host slot list (slab order).
      integer, intent(in) :: slot(WL_NDG)
      type(wl_dgmap_t) :: m
      m%npp3d = slot(WL_DG_NPP3D)
      m%zsp3d = slot(WL_DG_ZSP3D)
      m%phy_mu = slot(WL_DG_PHY_MU)
      m%pchl_mu = slot(WL_DG_PCHL_MU)
      m%phygrow = slot(WL_DG_PHYGROW)
      m%phymorl = slot(WL_DG_PHYMORL)
      m%phymorq = slot(WL_DG_PHYMORQ)
      m%phy_lpar = slot(WL_DG_PHY_LPAR)
      m%phy_lnit = slot(WL_DG_PHY_LNIT)
      m%phy_lfer = slot(WL_DG_PHY_LFER)
      m%phy_dfeupt = slot(WL_DG_PHY_DFEUPT)
      m%zooeps = slot(WL_DG_ZOOEPS)
      m%zoograzphy = slot(WL_DG_ZOOGRAZPHY)
      m%zoograzdet = slot(WL_DG_ZOOGRAZDET)
      m%detremi = slot(WL_DG_DETREMI)
      m%pic2poc = slot(WL_DG_PIC2POC)
      m%fesources = slot(WL_DG_FESOURCES)
      m%fesinks = slot(WL_DG_FESINKS)
   end function wl_dgmap_from_slots

   pure subroutine wombatlite_init(this)
      !! Reset the handles (no tracer registered). `enable`, `sources` and the parameters are left
      !! as latched.
      class(ocean_wombatlite_t), intent(inout) :: this
      this%idx = 0
      this%n_source_calls = 0
      this%n_sink_calls = 0
   end subroutine wombatlite_init

   subroutine wombatlite_alloc(this, grid, nz)
      !! Allocate the source-step work fields `(nx_total, ny_total, nz)` (zero) when `sources` is
      !! on; no-op otherwise or when already allocated. Host `allocate`, once, at setup.
      class(ocean_wombatlite_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: nz
      integer :: nx, ny

      if (.not. this%sources) return
      if (allocated(this%zw)) return
      nx = grid%nx_total
      ny = grid%ny_total
      if (this%sinking) then
         allocate (this%wsink(nx, ny, nz), source=0.0_wp)
         allocate (this%sk_cp(nx, ny, nz), source=0.0_wp)
         allocate (this%sk_rhs(nx, ny, nz), source=0.0_wp)
         allocate (this%kd(nx, ny, nz + 1), source=0.0_wp)
         allocate (this%det_sediment(nx, ny), source=0.0_wp)
         allocate (this%detfe_sediment(nx, ny), source=0.0_wp)
         allocate (this%caco3_sediment(nx, ny), source=0.0_wp)
         allocate (this%dep_det(nx, ny), source=0.0_wp)
         allocate (this%dep_detfe(nx, ny), source=0.0_wp)
         allocate (this%dep_caco3(nx, ny), source=0.0_wp)
         allocate (this%bury_c(nx, ny), source=0.0_wp)
         allocate (this%bury_fe(nx, ny), source=0.0_wp)
         allocate (this%bury_caco3(nx, ny), source=0.0_wp)
         allocate (this%fe_sed_floor(nx, ny), source=0.0_wp)
      end if
      if (this%runoff_loads .or. this%virtual_flux) then
         allocate (this%ld_no3(nx, ny), source=0.0_wp)
         allocate (this%ld_det(nx, ny), source=0.0_wp)
         allocate (this%ld_dic(nx, ny), source=0.0_wp)
         allocate (this%ld_alk(nx, ny), source=0.0_wp)
         ! Both inputs of the flux kernel exist whichever switch is on (the unused one stays 0: `vf_restore` is
         ! exported into only with `virtual_flux`, `ld_acc_lr` is folded only with `runoff_loads`).
         allocate (this%ld_acc_lr(nx, ny), source=0.0_wp)
         allocate (this%vf_restore(nx, ny), source=0.0_wp)
      end if
      if (this%dust) then
         allocate (this%dust_raw(nx, ny), source=0.0_wp)
         allocate (this%dust_acc(nx, ny), source=0.0_wp)
         allocate (this%ld_fe(nx, ny), source=0.0_wp)
      end if
      if (this%gas_exchange) then
         allocate (this%gx_u10sq(nx, ny), source=max(this%wind_const, 0.0_wp)**2)
         allocate (this%gx_openw(nx, ny), source=1.0_wp)
         allocate (this%gx_patm(nx, ny), source=1.0_wp)
         allocate (this%gx_acc_wo(nx, ny), source=0.0_wp)
         allocate (this%gx_acc_wop(nx, ny), source=0.0_wp)
         allocate (this%gx_capped(nx, ny), source=0.0_wp)
         allocate (this%stf_dic(nx, ny), source=0.0_wp)
         allocate (this%stf_o2(nx, ny), source=0.0_wp)
         allocate (this%kw_co2(nx, ny), source=0.0_wp)
         allocate (this%kw_o2(nx, ny), source=0.0_wp)
      end if
      allocate (this%dg(nx, ny, nz, max(1, this%ndg)), source=0.0_wp)
      if (this%gas_exchange .and. this%diag_surf) then
         allocate (this%pco2_s(nx, ny), source=0.0_wp)
         allocate (this%csurf_s(nx, ny), source=0.0_wp)
      end if
      allocate (this%zw(nx, ny, nz), source=0.0_wp)
      allocate (this%radbio(nx, ny, nz), source=0.0_wp)
      allocate (this%radmld(nx, ny, nz), source=0.0_wp)
      allocate (this%htotal(nx, ny, nz), source=1.0e-8_wp)
      allocate (this%co3(nx, ny, nz), source=0.0_wp)
      allocate (this%co2s(nx, ny, nz), source=0.0_wp)
      allocate (this%omega_c(nx, ny, nz), source=0.0_wp)
      allocate (this%omega_a(nx, ny, nz), source=0.0_wp)
      allocate (this%zeuphot(nx, ny), source=0.0_wp)
      allocate (this%par0(nx, ny), source=0.0_wp)
      allocate (this%hbl(nx, ny), source=0.0_wp)
   end subroutine wombatlite_alloc

   subroutine wombatlite_enter_data(this)
      !! Map the work fields onto the device (`copyin` of the host zeros / seeds). No-op without
      !! `sources`. Component arrays are mapped one by one, never the aggregate.
      class(ocean_wombatlite_t), intent(inout) :: this
      if (.not. allocated(this%zw)) return
      !$acc enter data copyin(this%dg)
      if (allocated(this%pco2_s)) then
         !$acc enter data copyin(this%pco2_s, this%csurf_s)
      end if
      !$acc enter data copyin(this%zw, this%radbio, this%radmld, this%htotal, this%co3, this%co2s, &
      !$acc&                  this%omega_c, this%omega_a, this%zeuphot, this%par0, this%hbl)
      if (allocated(this%ld_no3)) then
         !$acc enter data copyin(this%ld_no3, this%ld_det, this%ld_dic, this%ld_alk)
      end if
      if (allocated(this%ld_acc_lr)) then
         !$acc enter data copyin(this%ld_acc_lr)
      end if
      if (allocated(this%dust_raw)) then
         !$acc enter data copyin(this%dust_raw, this%dust_acc, this%ld_fe)
      end if
      if (allocated(this%vf_restore)) then
         !$acc enter data copyin(this%vf_restore)
      end if
      if (allocated(this%gx_u10sq)) then
         !$acc enter data copyin(this%gx_u10sq, this%gx_openw, this%gx_patm, this%gx_acc_wo, this%gx_acc_wop, &
         !$acc&                  this%gx_capped, this%stf_dic, this%stf_o2, this%kw_co2, this%kw_o2)
      end if
      if (allocated(this%wsink)) then
         !$acc enter data copyin(this%wsink, this%sk_cp, this%sk_rhs, this%kd, this%det_sediment, &
         !$acc&                  this%detfe_sediment, this%caco3_sediment, this%dep_det, this%dep_detfe, &
         !$acc&                  this%dep_caco3, this%bury_c, this%bury_fe, this%bury_caco3, &
         !$acc&                  this%fe_sed_floor)
      end if
   end subroutine wombatlite_enter_data

   subroutine wombatlite_exit_data(this)
      !! Unmap the work fields. No-op without `sources`.
      class(ocean_wombatlite_t), intent(inout) :: this
      if (.not. allocated(this%zw)) return
      if (allocated(this%ld_no3)) then
         !$acc exit data delete(this%ld_no3, this%ld_det, this%ld_dic, this%ld_alk)
      end if
      if (allocated(this%ld_acc_lr)) then
         !$acc exit data delete(this%ld_acc_lr)
      end if
      if (allocated(this%dust_raw)) then
         !$acc exit data delete(this%dust_raw, this%dust_acc, this%ld_fe)
      end if
      if (allocated(this%vf_restore)) then
         !$acc exit data delete(this%vf_restore)
      end if
      if (allocated(this%gx_u10sq)) then
         !$acc exit data delete(this%gx_u10sq, this%gx_openw, this%gx_patm, this%gx_acc_wo, this%gx_acc_wop, &
         !$acc&                 this%gx_capped, this%stf_dic, this%stf_o2, this%kw_co2, this%kw_o2)
      end if
      if (allocated(this%wsink)) then
         !$acc exit data delete(this%wsink, this%sk_cp, this%sk_rhs, this%kd, this%det_sediment, &
         !$acc&                 this%detfe_sediment, this%caco3_sediment, this%dep_det, this%dep_detfe, &
         !$acc&                 this%dep_caco3, this%bury_c, this%bury_fe, this%bury_caco3, &
         !$acc&                 this%fe_sed_floor)
      end if
      !$acc exit data delete(this%dg)
      if (allocated(this%pco2_s)) then
         !$acc exit data delete(this%pco2_s, this%csurf_s)
      end if
      !$acc exit data delete(this%zw, this%radbio, this%radmld, this%htotal, this%co3, this%co2s, &
      !$acc&                 this%omega_c, this%omega_a, this%zeuphot, this%par0, this%hbl)
   end subroutine wombatlite_exit_data

   pure subroutine wombatlite_destroy(this)
      !! Back to the default (off, no handles, no work fields).
      class(ocean_wombatlite_t), intent(inout) :: this
      this%enable = .false.
      this%sources = .false.
      this%sinking = .false.
      this%gas_exchange = .false.
      this%xco2 = 284.3e-6_wp
      this%xo2 = 0.21_wp
      this%pa_per_atm = 101325.0_wp
      this%wind_const = -1.0_wp
      this%gx_t_acc = 0.0_wp
      this%gx_n_acc = 0.0_wp
      this%n_capped = 0_int64
      this%runoff_loads = .false.
      this%virtual_flux = .false.
      this%dust = .false.
      this%dust_open_water = .false.
      this%dust_factor = 1.0_wp
      this%dust_id = 0
      this%dust_t_acc = 0.0_wp
      this%dust_n_acc = 0.0_wp
      this%r_no3 = 0.0_wp
      this%r_det = 0.0_wp
      this%r_dic = 0.0_wp
      this%r_alk = 0.0_wp
      this%v_no3 = 0.0_wp
      this%v_dic = 0.0_wp
      this%v_alk = 0.0_wp
      this%ld_t_acc = 0.0_wp
      this%ld_n_acc = 0.0_wp
      this%t_step_end = 0.0_wp
      this%co2_t_read = 0.0_wp
      this%xco2_applied = 0.0_wp
      this%co2_hold = .false.
      this%convert_ts = .false.
      this%idx = 0
      this%n_source_calls = 0
      this%n_sink_calls = 0
      this%p = wl_params_default()
      this%dg_slot = 0
      this%ndg = 0
      this%diag_surf = .false.
      if (allocated(this%dg)) deallocate (this%dg)
      if (allocated(this%pco2_s)) deallocate (this%pco2_s)
      if (allocated(this%csurf_s)) deallocate (this%csurf_s)
      if (allocated(this%zw)) deallocate (this%zw)
      if (allocated(this%radbio)) deallocate (this%radbio)
      if (allocated(this%radmld)) deallocate (this%radmld)
      if (allocated(this%htotal)) deallocate (this%htotal)
      if (allocated(this%co3)) deallocate (this%co3)
      if (allocated(this%co2s)) deallocate (this%co2s)
      if (allocated(this%omega_c)) deallocate (this%omega_c)
      if (allocated(this%omega_a)) deallocate (this%omega_a)
      if (allocated(this%zeuphot)) deallocate (this%zeuphot)
      if (allocated(this%par0)) deallocate (this%par0)
      if (allocated(this%hbl)) deallocate (this%hbl)
      if (allocated(this%co2_t)) deallocate (this%co2_t)
      if (allocated(this%co2_v)) deallocate (this%co2_v)
      if (allocated(this%ld_acc_lr)) deallocate (this%ld_acc_lr)
      if (allocated(this%dust_raw)) deallocate (this%dust_raw)
      if (allocated(this%dust_acc)) deallocate (this%dust_acc)
      if (allocated(this%ld_fe)) deallocate (this%ld_fe)
      if (allocated(this%vf_restore)) deallocate (this%vf_restore)
      if (allocated(this%ld_no3)) deallocate (this%ld_no3)
      if (allocated(this%ld_det)) deallocate (this%ld_det)
      if (allocated(this%ld_dic)) deallocate (this%ld_dic)
      if (allocated(this%ld_alk)) deallocate (this%ld_alk)
      if (allocated(this%gx_u10sq)) deallocate (this%gx_u10sq)
      if (allocated(this%gx_openw)) deallocate (this%gx_openw)
      if (allocated(this%gx_patm)) deallocate (this%gx_patm)
      if (allocated(this%gx_acc_wo)) deallocate (this%gx_acc_wo)
      if (allocated(this%gx_acc_wop)) deallocate (this%gx_acc_wop)
      if (allocated(this%gx_capped)) deallocate (this%gx_capped)
      if (allocated(this%stf_dic)) deallocate (this%stf_dic)
      if (allocated(this%stf_o2)) deallocate (this%stf_o2)
      if (allocated(this%kw_co2)) deallocate (this%kw_co2)
      if (allocated(this%kw_o2)) deallocate (this%kw_o2)
      if (allocated(this%wsink)) deallocate (this%wsink)
      if (allocated(this%sk_cp)) deallocate (this%sk_cp)
      if (allocated(this%sk_rhs)) deallocate (this%sk_rhs)
      if (allocated(this%kd)) deallocate (this%kd)
      if (allocated(this%det_sediment)) deallocate (this%det_sediment)
      if (allocated(this%detfe_sediment)) deallocate (this%detfe_sediment)
      if (allocated(this%caco3_sediment)) deallocate (this%caco3_sediment)
      if (allocated(this%dep_det)) deallocate (this%dep_det)
      if (allocated(this%dep_detfe)) deallocate (this%dep_detfe)
      if (allocated(this%dep_caco3)) deallocate (this%dep_caco3)
      if (allocated(this%bury_c)) deallocate (this%bury_c)
      if (allocated(this%bury_fe)) deallocate (this%bury_fe)
      if (allocated(this%bury_caco3)) deallocate (this%bury_caco3)
      if (allocated(this%fe_sed_floor)) deallocate (this%fe_sed_floor)
   end subroutine wombatlite_destroy

   pure function wombatlite_bytes(this) result(nbytes)
      !! Device bytes owned by the slot: the eight 3-D work fields, the diagnostics slab and the three 2-D ones (euphotic depth, surface PAR, boundary-layer depth)
      !! (0 without `sources`; the tracers are counted by the tracer registry).
      class(ocean_wombatlite_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%dg) + arr_bytes(this%pco2_s) + arr_bytes(this%csurf_s) + arr_bytes(this%zw) + arr_bytes(this%radbio) + arr_bytes(this%radmld) &
               + arr_bytes(this%htotal) + arr_bytes(this%co3) + arr_bytes(this%co2s) &
               + arr_bytes(this%omega_c) + arr_bytes(this%omega_a) + arr_bytes(this%zeuphot) &
               + arr_bytes(this%par0) + arr_bytes(this%hbl) &
               + arr_bytes(this%wsink) + arr_bytes(this%sk_cp) + arr_bytes(this%sk_rhs) &
               + arr_bytes(this%kd) + arr_bytes(this%det_sediment) + arr_bytes(this%detfe_sediment) &
               + arr_bytes(this%caco3_sediment) + arr_bytes(this%dep_det) + arr_bytes(this%dep_detfe) &
               + arr_bytes(this%dep_caco3) + arr_bytes(this%bury_c) + arr_bytes(this%bury_fe) &
               + arr_bytes(this%bury_caco3) + arr_bytes(this%fe_sed_floor) &
               + arr_bytes(this%gx_u10sq) + arr_bytes(this%gx_openw) + arr_bytes(this%gx_patm) &
               + arr_bytes(this%gx_acc_wo) + arr_bytes(this%gx_acc_wop) + arr_bytes(this%gx_capped) &
               + arr_bytes(this%stf_dic) + arr_bytes(this%stf_o2) + arr_bytes(this%kw_co2) + arr_bytes(this%kw_o2) &
               + arr_bytes(this%ld_acc_lr) + arr_bytes(this%vf_restore) + arr_bytes(this%ld_no3) &
               + arr_bytes(this%ld_det) + arr_bytes(this%ld_dic) + arr_bytes(this%ld_alk) &
               + arr_bytes(this%dust_raw) + arr_bytes(this%dust_acc) + arr_bytes(this%ld_fe) &
               + arr_bytes(this%co2_t) + arr_bytes(this%co2_v)
   end function wombatlite_bytes

end module rdb_wombatlite_types
