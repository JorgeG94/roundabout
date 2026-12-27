!! Library of derived ocean diagnostics: a static catalog binding a diagnostic name to a fill
!! procedure + CF-1.8 metadata, picked by name from the input. Every fill is a pure function of the
!! current `ocean_state_t`, output at cell centres (vgrid LAYER, z-level remap via
!! `remap_layer_to_z`). Includes the opt-in sea-ice drift diagnostics (`ice_speed`/`ice_u`/`ice_v`);
!! the canonical `ice_conc`/`ice_thick` fills live in `rdb_ocean_diag_fills`, which this module USES.
module rdb_ocean_diag_derived
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use pic_logger, only: global_logger
   use rdb_constants, only: wp, GRAVITY, H_VANISHED
   use rdb_eos, only: TS_CONS_ABS
   use rdb_error_ring, only: fail
   use rdb_nml_schema, only: suggest
   use rdb_ocean_diag, only: ocean_diag_t, diag_fill_proc, diag_remap_proc, &
                             DIAG_OP_MEAN, DIAG_OP_INSTANT, DIAG_OP_INTEGRAL, DIAG_OP_UNSET, &
                             DIAG_VGRID_LAYER, DIAG_VGRID_SURFACE, DIAG_VGRID_GLOBAL, DIAG_COORD_UNSET, &
                             DIAG_VGRID_DENSITY, diag_spec_t, parse_diag_spec, diag_spec_output_name, &
                             DIAG_MISSING_VALUE, cadence_is_monthly
   use rdb_ocean_diag_fills, only: register_default_diags, is_canonical_diag_name, &
                                   coord_remap_proc, diag_mask_vanished_is_on, diag_is_thermo_paced, &
                                   DIAG_FACE_NONE, DIAG_FACE_U, DIAG_FACE_V, &
                                   canonical_diag_gate_hint, canonical_diag_catalog_size, &
                                   canonical_diag_catalog_name
   use rdb_ocean_diag_globals, only: reduce_total, reduce_area_mean, reduce_volume_mean, &
                                     fill_global_evap, fill_global_lprec, fill_global_fprec, &
                                     fill_global_massin_heat, fill_global_massout_heat, fill_global_wfo, &
                                     fill_global_lat_evap, fill_global_salt_adjust, fill_global_mass, &
                                     fill_global_heat, fill_global_salt, fill_global_sst, &
                                     fill_global_sss
   use rdb_ocean_diag_mom6, only: fill_t_adx_2d, fill_t_ady_2d, fill_t_diffx_2d, fill_t_diffy_2d, &
                                  fill_t_varprod_adv, fill_s_varprod_adv, fill_t_varprod_remap, &
                                  fill_s_varprod_remap, request_mom6_storage, fill_khh, fill_ahh, fill_kv_u, fill_kv_v, &
                                  fill_taux_bot, fill_tauy_bot, fill_mstar, fill_mstar_lt, &
                                  fill_kd_itidal_work, fill_rsdoabsorb, &
                                  fill_tob, fill_pbo, fill_pso, fill_speed, fill_zos, &
                                  fill_zossq, fill_rhopot0, fill_rhopot2, fill_e, fill_difvso, &
                                  fill_kd_bkgnd, fill_meke_ku, fill_kv_bbl_u, fill_kv_bbl_v, fill_chl_opac, &
                                  fill_sw_pen, fill_friver, fill_ficeberg, fill_fsitherm, fill_precip, &
                                  fill_net_massin, fill_net_massout, fill_massin_flux, fill_massout_flux, fill_hfrainds, &
                                  fill_hfrunoffds, fill_umo_2d, fill_vmo_2d
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   use rdb_ocean_surface_flux_diag, only: surface_flux_diag_request, SFD_NAPPLIED, SFD_FRAZIL, &
                                          SFD_HEAT, SFD_HEAT_RESTORE, SFD_SALT, SFD_SALT_RESTORE, &
                                          SFD_SW, SFD_LW, SFD_LATENT, SFD_SENSIBLE, SFD_FUSION_SNOW, &
                                          SFD_FUSION_RUNOFF, SFD_ICE_HEAT, SFD_HEAT_ADDED, SFD_ICE_SALT
   use rdb_ocean_vcoord, only: VCOORD_EULERIAN_Z, VCOORD_LAGRANGIAN
   use rdb_teos10_convert, only: pt_from_ct, sp_from_sr, ct_from_pt
   implicit none
   private

   public :: derived_entry_t
   public :: register_derived, apply_diag_selection
   public :: derived_catalog_size, derived_catalog_name, derived_catalog_requires
   public :: fill_h_layer, fill_rho_layer, fill_vorticity_z, fill_vorticity_z_impl
   public :: fill_ke_total, fill_transport_x, fill_transport_y
   public :: fill_mld_density
   public :: fill_temperature_pt, fill_salinity_sp
   public :: fill_temperature_pt_impl, fill_salinity_sp_impl
   public :: fill_umo, fill_vmo, fill_tauuo, fill_tauvo, fill_kd_interface
   public :: fill_uhgm, fill_vhgm
   public :: fill_ice_speed, fill_ice_u, fill_ice_v
   public :: deposit_time_op_ok
   public :: fill_melt, fill_melt_m_per_yr, fill_thermal_driving
   public :: fill_haline_driving, fill_tbdry, fill_sbdry, fill_tfreeze_ib
   public :: fill_exch_vel_t, fill_exch_vel_s, fill_ustar_shelf
   public :: fill_cavity_melt_status, fill_z_draft, fill_water_column
   public :: cavity_mask_impl, melt_m_per_yr_factor

   integer, parameter, public :: DERIVED_REQ_NONE = 0
      !! No prerequisite — the entry reads state that always exists.
   integer, parameter, public :: DERIVED_REQ_CAVITY_DYN = 1
      !! Needs `[ocean.cavity_dyn] enable` (the draft geometry).
   integer, parameter, public :: DERIVED_REQ_CAVITY_MELT = 2
      !! Needs `[ocean.cavity_melt] enable` (the melt slot), which in
      !! turn requires `[ocean.cavity_dyn]`.
   integer, parameter, public :: DERIVED_REQ_THERMO = 3
      !! Needs `[ocean.thermo] enable_thermodynamics`.
   integer, parameter, public :: DERIVED_REQ_FLUX_COMPONENTS = 4
      !! Needs `[ocean.forcing] enable_components`.
   integer, parameter, public :: DERIVED_REQ_ICE = 5
      !! Needs `[ocean.ice] enable`.
   integer, parameter, public :: DERIVED_REQ_ICE_COMPONENTS = 6
      !! Needs `[ocean.ice] enable` and `[ocean.forcing] enable_components`.
   integer, parameter, public :: DERIVED_REQ_RESTORE_T = 7
      !! Needs `[ocean.restore] enable_restore_temp` and a non-zero `piston_t`.
   integer, parameter, public :: DERIVED_REQ_RESTORE_S = 8
      !! Needs `[ocean.restore] enable_restore_salt` and a non-zero `piston_s`.
   integer, parameter, public :: DERIVED_REQ_GM = 9
      !! Needs `[ocean.gm] enable` (the bolus transports are allocated only then).
   integer, parameter, public :: DERIVED_REQ_TS = 10
      !! Needs the temperature and salinity tracers.
   integer, parameter, public :: DERIVED_REQ_MEKE = 11
      !! Needs `[ocean.meke] enable`.
   integer, parameter, public :: DERIVED_REQ_BBL = 12
      !! Needs `[ocean.vdiff] bbl_glue` with a bottom drag.
   integer, parameter, public :: DERIVED_REQ_SW_CHL = 13
      !! Needs `[ocean.thermo] sw_scheme = "manizza05"`.
   integer, parameter, public :: DERIVED_REQ_QSW = 14
      !! Needs `[ocean.thermo] sw_source = "q_sw"`.
   integer, parameter, public :: DERIVED_REQ_HVISC_BIHARM = 15
      !! Needs a biharmonic lateral viscosity.
   integer, parameter, public :: DERIVED_REQ_EPBL = 16
      !! Needs `[ocean.epbl] enable`.
   integer, parameter, public :: DERIVED_REQ_TIDAL = 17
      !! Needs `[ocean.tidal_mixing] enable`.
   integer, parameter, public :: DERIVED_REQ_SW = 18
      !! Needs penetrating shortwave.
   integer, parameter, public :: DERIVED_REQ_TRACER_WINDOW = 19
      !! Needs `[ocean.vmix] dt_tracer_advect_ratio > 1`.
   integer, parameter, public :: DERIVED_REQ_TRACER_DIFF = 20
      !! Needs a lateral tracer diffusion.
   integer, parameter, public :: DERIVED_REQ_REMAP = 21
      !! Needs a vertical coordinate that remaps.

   type :: derived_entry_t
      !! One entry in the static catalog.  Buffer layout is implicit
      !! in `is_layered`: layered → (nx, ny, nz_ml), 2D → (nx, ny, 1).
      character(len=64)  :: name = ""
      character(len=64)  :: readable = ""
         !! Second, descriptive name `diags` accepts; an output asked for by it is written under it.
         !! Given to the entries with a MOM6 or CMOR short name; blank: there is none.
      character(len=128) :: long_name = ""
      character(len=32)  :: units = ""
      character(len=80)  :: standard_name = ""
      character(len=128) :: long_name_cons_abs = ""
         !! Replaces `long_name` under `[ocean.eos] ts_convention = "cons_abs"`; blank keeps it.
      character(len=64)  :: standard_name_cons_abs = ""
         !! Replaces `standard_name` under `"cons_abs"`; blank keeps it.
      procedure(diag_fill_proc), pointer, nopass :: fill => null()
      logical :: is_layered = .true.
      integer :: requires = DERIVED_REQ_NONE
          !! Prerequisite knob, if any. Registering an entry whose prerequisite is off FAILS LOUD at
          !! configure, as `register_derived` does for an unknown name: a requested diagnostic that
          !! comes back as a plane of missing values or zeros is indistinguishable from a physical
          !! answer.
      logical :: masks_land = .false.
          !! The fill writes `DIAG_MISSING_VALUE` at land T-cells, so the NetCDF variable advertises
          !! `_FillValue` on BOTH registration paths, independent of `requires` and
          !! `mask_vanished_layers`.
      logical :: is_extensive = .false.
          !! Forwarded to `state%diag%register`'s `is_extensive` on the remap path: `.false.`
          !! (default) is INTENSIVE, a weighted-average remap (right for a layer-mean quantity like
          !! `rho_layer`/`vorticity_z`). A per-layer FLUX (umo/vmo) is EXTENSIVE: combining two
          !! source layers into one target bin must SUM their transports, so those entries set
          !! `.true.`.
      integer :: face = DIAG_FACE_NONE
          !! `DIAG_FACE_U` / `DIAG_FACE_V` for a transport through that face: its density classes are
          !! those of the face, not of the cell (`remap_face_to_density`).
      integer :: flux_slot = 0
          !! `SFD_*` plane of `surface_flux%diag_flux` the fill copies; 0 for every other entry.
      procedure(diag_remap_proc), pointer, nopass :: reduce => null()
          !! Reduction to one number for the whole ocean; the entry is then a time series.
   end type derived_entry_t

   integer, parameter :: N_BASE = 34
      !! Entries listed one by one in `ensure_catalog_initialised`.
   integer, parameter :: N_SURFACE_FLUX = 14
      !! Entries of `add_surface_flux_entries`, after the `N_BASE` first ones.
   integer, parameter :: N_MOM6 = 46
      !! Entries of `add_mom6_entries`, after those.
   integer, parameter :: N_GLOBAL = 34
      !! Entries of `add_global_entries`, after all the others.
   integer, parameter :: N_CATALOG = N_BASE + N_SURFACE_FLUX + N_MOM6 + N_GLOBAL
   type(derived_entry_t) :: CATALOG(N_CATALOG)
   logical :: catalog_initialised = .false.

   real(wp), parameter :: MLD_DENSITY_THRESHOLD = 0.03_wp
      !! De Boyer Montégut (2004) MLD criterion: Δσ_0 = 0.03 kg/m³ vs surface.

   real(wp), parameter :: RHO_FRESHWATER_ISOMIP = 1000.0_wp
       !! Freshwater density (kg/m³) the ISOMIP+ melt-rate CONVENTION divides by (Asay-Davis et al.
       !! 2016, *GMD* **9**, 2471–2497, §3.3: melt rates are reported in m/yr of ICE-EQUIVALENT
       !! freshwater). It is deliberately NOT the model's Boussinesq `rho_0` (1035) nor the melt
       !! law's `const%rho_w`: any other value puts `melt_m_per_yr` 3.5 % off published ISOMIP+
       !! figures.
   real(wp), parameter :: SECONDS_PER_YEAR = 365.0_wp*86400.0_wp
      !! 365-day year, the ISOMIP+ protocol's calendar (a Julian year would shift melt rates by
      !! 0.07 %).

contains

   subroutine ensure_catalog_initialised()
      !! Populate the catalog at runtime (procedure pointers can't be a
      !! parameter constructor).  Idempotent.
      if (catalog_initialised) return
      CATALOG(1) = derived_entry_t( &
                   name="h_layer", &
                   long_name="layer_thickness", &
                   units="m", &
                   standard_name="ocean_layer_thickness", &
                   fill=fill_h_layer, is_layered=.true.)
      CATALOG(2) = derived_entry_t( &
                   name="rho_layer", &
                   long_name="layer_in_situ_density", &
                   units="kg m-3", &
                   standard_name="sea_water_density", &
                   fill=fill_rho_layer, is_layered=.true.)
      CATALOG(3) = derived_entry_t( &
                   name="vorticity_z", &
                   long_name="vertical_relative_vorticity_at_cell_centre", &
                   units="s-1", &
                   standard_name="ocean_relative_vorticity", &
                   fill=fill_vorticity_z, is_layered=.true., masks_land=.true.)
      CATALOG(4) = derived_entry_t( &
                   name="ke_total", &
                   long_name="depth_integrated_kinetic_energy", &
                   units="m3 s-2", &
                   standard_name="ocean_kinetic_energy_content", &
                   fill=fill_ke_total, is_layered=.false.)
      CATALOG(5) = derived_entry_t( &
                   name="transport_x", &
                   long_name="depth_integrated_eastward_transport", &
                   units="m2 s-1", &
                   standard_name="ocean_volume_transport_x", &
                   fill=fill_transport_x, is_layered=.false.)
      CATALOG(6) = derived_entry_t( &
                   name="transport_y", &
                   long_name="depth_integrated_northward_transport", &
                   units="m2 s-1", &
                   standard_name="ocean_volume_transport_y", &
                   fill=fill_transport_y, is_layered=.false.)
      CATALOG(7) = derived_entry_t( &
                   name="mld_density", &
                   long_name="mixed_layer_depth_density_threshold", &
                   units="m", &
                   standard_name="ocean_mixed_layer_thickness_defined_by_sigma_t", &
                   fill=fill_mld_density, is_layered=.false.)
      CATALOG(8) = derived_entry_t( &
                   name="ice_speed", &
                   long_name="sea_ice_drift_speed_at_cell_centre", &
                   units="m s-1", &
                   standard_name="sea_ice_speed", &
                   fill=fill_ice_speed, is_layered=.false.)
      CATALOG(9) = derived_entry_t( &
                   name="ice_u", &
                   long_name="eastward_sea_ice_velocity_at_cell_centre", &
                   units="m s-1", &
                   standard_name="sea_ice_x_velocity", &
                   fill=fill_ice_u, is_layered=.false.)
      CATALOG(10) = derived_entry_t( &
                    name="ice_v", &
                    long_name="northward_sea_ice_velocity_at_cell_centre", &
                    units="m s-1", &
                    standard_name="sea_ice_y_velocity", &
                    fill=fill_ice_v, is_layered=.false.)
      CATALOG(29) = derived_entry_t( &
                    name="uvel", &
                    long_name="eastward_sea_ice_velocity_cell_centre_alias_of_ice_u", &
                    units="m s-1", &
                    standard_name="sea_ice_x_velocity", &
                    fill=fill_ice_u, is_layered=.false.)
      ! CICE `uvel`/`vvel` are B-grid U/V-point velocities; this catalog value is the cell-CENTRE
      ! average of the face velocity (`ice_u`), so the staggering differs.
      CATALOG(30) = derived_entry_t( &
                    name="vvel", &
                    long_name="northward_sea_ice_velocity_cell_centre_alias_of_ice_v", &
                    units="m s-1", &
                    standard_name="sea_ice_y_velocity", &
                    fill=fill_ice_v, is_layered=.false.)
      ! ---- TEOS-10 derived pair. Under `ts_convention = "cons_abs"` the canonical `temperature` /
      ! `salinity` are CT / SA (CMOR `bigthetao` / `absso`); these two give theta / SP (CMOR
      ! `thetao` / `so`), computed per layer from the SA and CT tracers. Under `pot_prac` they are
      ! identity copies of T / S so a diag list stays portable.
      CATALOG(31) = derived_entry_t( &
                    name="temperature_pt", &
                    long_name="potential temperature", &
                    units="degC", &
                    standard_name="sea_water_potential_temperature", &
                    fill=fill_temperature_pt, is_layered=.true.)
      ! CMOR name: thetao.
      CATALOG(32) = derived_entry_t( &
                    name="salinity_sp", &
                    long_name="practical salinity", &
                    units="1e-3", &
                    standard_name="sea_water_salinity", &
                    fill=fill_salinity_sp, is_layered=.true.)
      ! CMOR name: so.
      ! ---- Ice-shelf cavity. Eleven melt-interface fields, all gated on `[ocean.cavity_melt]
      ! enable`, plus two GEOMETRY fields that need only `[ocean.cavity_dyn]`. Every one is NaN
      ! outside the cover, so a domain mean is a mean over the CAVITY (see `cavity_mask_impl`).
      CATALOG(11) = derived_entry_t( &
                    name="melt", &
                    long_name="ice_shelf_basal_melt_mass_flux", &
                    units="kg m-2 s-1", &
                    standard_name="water_flux_into_sea_water_from_ice_shelf", &
                    fill=fill_melt, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(12) = derived_entry_t( &
                    name="melt_m_per_yr", &
                    long_name="ice_shelf_basal_melt_rate_isomip_convention", &
                    units="m yr-1", &
                    standard_name="ice_shelf_basal_melt_rate", &
                    fill=fill_melt_m_per_yr, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(13) = derived_entry_t( &
                    name="thermal_driving", &
                    long_name="far_field_thermal_driving_above_in_situ_freezing_point", &
                    units="degC", &
                    standard_name="ocean_thermal_driving", &
                    long_name_cons_abs="far-field conservative temperature above in-situ freezing point", &
                    standard_name_cons_abs="ocean_conservative_temperature_driving", &
                    fill=fill_thermal_driving, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(14) = derived_entry_t( &
                    name="haline_driving", &
                    long_name="far_field_haline_driving_above_interface_salinity", &
                    units="g kg-1", &
                    standard_name="ocean_haline_driving", &
                    long_name_cons_abs="far-field absolute salinity above interface absolute salinity", &
                    standard_name_cons_abs="ocean_absolute_salinity_driving", &
                    fill=fill_haline_driving, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(15) = derived_entry_t( &
                    name="tbdry", &
                    long_name="ice_ocean_interface_temperature", &
                    units="degC", &
                    standard_name="sea_water_temperature_at_ice_shelf_base", &
                    long_name_cons_abs="ice-ocean interface conservative temperature", &
                    standard_name_cons_abs="sea_water_conservative_temperature", &
                    fill=fill_tbdry, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(16) = derived_entry_t( &
                    name="sbdry", &
                    long_name="ice_ocean_interface_salinity", &
                    units="g kg-1", &
                    standard_name="sea_water_salinity_at_ice_shelf_base", &
                    long_name_cons_abs="ice-ocean interface absolute salinity", &
                    standard_name_cons_abs="sea_water_absolute_salinity", &
                    fill=fill_sbdry, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(17) = derived_entry_t( &
                    name="tfreeze_ib", &
                    long_name="in_situ_freezing_point_of_the_far_field_at_the_ice_base", &
                    units="degC", &
                    standard_name="sea_water_freezing_temperature", &
                    long_name_cons_abs="far-field in-situ freezing point at the ice base, conservative temperature", &
                    standard_name_cons_abs="sea_water_freezing_conservative_temperature", &
                    fill=fill_tfreeze_ib, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(18) = derived_entry_t( &
                    name="exch_vel_t", &
                    long_name="thermal_exchange_velocity_at_the_ice_base", &
                    units="m s-1", &
                    standard_name="ocean_thermal_exchange_velocity", &
                    fill=fill_exch_vel_t, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(19) = derived_entry_t( &
                    name="exch_vel_s", &
                    long_name="haline_exchange_velocity_at_the_ice_base", &
                    units="m s-1", &
                    standard_name="ocean_haline_exchange_velocity", &
                    fill=fill_exch_vel_s, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(20) = derived_entry_t( &
                    name="ustar_shelf", &
                    long_name="friction_velocity_of_the_ice_shelf_melt_law", &
                    units="m s-1", &
                    standard_name="ocean_friction_velocity_at_ice_shelf_base", &
                    fill=fill_ustar_shelf, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(21) = derived_entry_t( &
                    name="cavity_melt_status", &
                    long_name="per_column_basal_melt_solver_status_code", &
                    units="1", &
                    standard_name="ocean_basal_melt_solver_status", &
                    fill=fill_cavity_melt_status, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_MELT)
      CATALOG(22) = derived_entry_t( &
                    name="z_draft", &
                    long_name="ice_shelf_draft_below_the_geoid", &
                    units="m", &
                    standard_name="ice_shelf_draft", &
                    fill=fill_z_draft, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_DYN)
      CATALOG(23) = derived_entry_t( &
                    name="water_column", &
                    long_name="water_column_thickness_under_the_ice_shelf", &
                    units="m", &
                    standard_name="sea_water_column_thickness", &
                    fill=fill_water_column, is_layered=.false., &
                    requires=DERIVED_REQ_CAVITY_DYN)
      ! ---- ACCESS-OM3 parity: 3-D layer mass transports, the applied wind stress and the total
      ! interior+boundary-layer diapycnal diffusivity for heat. The intended MOM6/CMOR name is
      ! noted per entry; the catalog keeps roundabout's own naming (REFERENCE.md documents the
      ! map).
      CATALOG(24) = derived_entry_t( &
                    name="umo", &
                    readable="mass_transport_x", &
                    long_name="ocean_mass_x_transport_per_layer", &
                    units="kg s-1", &
                    standard_name="ocean_mass_x_transport", &
                    fill=fill_umo, is_layered=.true., is_extensive=.true., face=DIAG_FACE_U)
      ! MOM6/CMOR name: umo.
      CATALOG(25) = derived_entry_t( &
                    name="vmo", &
                    readable="mass_transport_y", &
                    long_name="ocean_mass_y_transport_per_layer", &
                    units="kg s-1", &
                    standard_name="ocean_mass_y_transport", &
                    fill=fill_vmo, is_layered=.true., is_extensive=.true., face=DIAG_FACE_V)
      ! MOM6/CMOR name: vmo.
      ! ---- The Gent-McWilliams bolus transport, which `umo`/`vmo` do not hold.
      CATALOG(33) = derived_entry_t( &
                    name="uhGM", &
                    readable="gm_mass_transport_x", &
                    long_name="ocean_mass_x_transport_per_layer_due_to_gm_thickness_diffusion", &
                    units="kg s-1", &
                    fill=fill_uhgm, is_layered=.true., &
                    requires=DERIVED_REQ_GM, is_extensive=.true., face=DIAG_FACE_U)
      ! MOM6 name: uhGM.
      CATALOG(34) = derived_entry_t( &
                    name="vhGM", &
                    readable="gm_mass_transport_y", &
                    long_name="ocean_mass_y_transport_per_layer_due_to_gm_thickness_diffusion", &
                    units="kg s-1", &
                    fill=fill_vhgm, is_layered=.true., &
                    requires=DERIVED_REQ_GM, is_extensive=.true., face=DIAG_FACE_V)
      ! MOM6 name: vhGM.
      CATALOG(26) = derived_entry_t( &
                    name="tauuo", &
                    readable="surface_stress_x", &
                    long_name="surface_downward_eastward_wind_stress_on_u_face", &
                    units="N m-2", &
                    standard_name="surface_downward_x_stress", &
                    fill=fill_tauuo, is_layered=.false.)
      ! MOM6/CMOR name: tauuo.
      CATALOG(27) = derived_entry_t( &
                    name="tauvo", &
                    readable="surface_stress_y", &
                    long_name="surface_downward_northward_wind_stress_on_v_face", &
                    units="N m-2", &
                    standard_name="surface_downward_y_stress", &
                    fill=fill_tauvo, is_layered=.false.)
      ! MOM6/CMOR name: tauvo.
      CATALOG(28) = derived_entry_t( &
                    name="Kd_interface", &
                    long_name="total_interior_plus_boundary_layer_diapycnal_diffusivity_for_heat", &
                    units="m2 s-1", &
                    standard_name="ocean_vertical_heat_diffusivity", &
                    fill=fill_kd_interface, is_layered=.true.)
      ! MOM6/CMOR name: difvho.
      call add_surface_flux_entries()
      call add_mom6_entries()
      call add_global_entries()
      catalog_initialised = .true.
   end subroutine ensure_catalog_initialised

   subroutine add_surface_flux_entries()
      !! Surface heat and salt fluxes (`rdb_ocean_surface_flux_diag` holds their definitions and
      !! timing). CMOR or MOM6 names where the meaning is the same; `heat_restore` and
      !! `salt_flux_ice` are ours. Positive into the ocean.
      CATALOG(N_BASE + 1) = derived_entry_t( &
                            name="hfds", &
                            readable="net_surface_heat_flux", &
                            long_name="net_downward_heat_flux_into_the_water_column_applied", &
                            units="W m-2", &
                            standard_name="surface_downward_heat_flux_in_sea_water", &
                            fill=fill_hfds, is_layered=.false., &
                            requires=DERIVED_REQ_THERMO, flux_slot=SFD_HEAT)
      CATALOG(N_BASE + 2) = derived_entry_t( &
                            name="hfsifrazil", &
                            readable="frazil_heat_flux", &
                            long_name="heat_flux_into_sea_water_due_to_frazil_ice_formation", &
                            units="W m-2", &
                            standard_name="heat_flux_into_sea_water_due_to_frazil_ice_formation", &
                            fill=fill_hfsifrazil, is_layered=.false., &
                            requires=DERIVED_REQ_ICE, flux_slot=SFD_FRAZIL)
      CATALOG(N_BASE + 3) = derived_entry_t( &
                            name="heat_restore", &
                            long_name="heat_flux_into_sea_water_due_to_sst_restoring_applied", &
                            units="W m-2", &
                            standard_name="ocean_heat_flux_due_to_restoring", &
                            fill=fill_heat_restore, is_layered=.false., &
                            requires=DERIVED_REQ_RESTORE_T, flux_slot=SFD_HEAT_RESTORE)
      CATALOG(N_BASE + 4) = derived_entry_t( &
                            name="salt_flux", &
                            long_name="net_downward_salt_flux_into_the_water_column_applied", &
                            units="kg m-2 s-1", &
                            standard_name="ocean_net_surface_salt_flux", &
                            fill=fill_salt_flux, is_layered=.false., &
                            requires=DERIVED_REQ_THERMO, flux_slot=SFD_SALT)
      CATALOG(N_BASE + 5) = derived_entry_t( &
                            name="salt_flux_added", &
                            readable="restoring_salt_flux", &
                            long_name="salt_flux_into_sea_water_due_to_sss_restoring_applied", &
                            units="kg m-2 s-1", &
                            standard_name="ocean_salt_flux_due_to_restoring", &
                            fill=fill_salt_flux_added, is_layered=.false., &
                            requires=DERIVED_REQ_RESTORE_S, flux_slot=SFD_SALT_RESTORE)
      CATALOG(N_BASE + 6) = derived_entry_t( &
                            name="rsntds", &
                            readable="net_shortwave_flux", &
                            long_name="net_downward_shortwave_flux_at_sea_water_surface", &
                            units="W m-2", &
                            standard_name="net_downward_shortwave_flux_at_sea_water_surface", &
                            fill=fill_rsntds, is_layered=.false., &
                            requires=DERIVED_REQ_FLUX_COMPONENTS, flux_slot=SFD_SW)
      CATALOG(N_BASE + 7) = derived_entry_t( &
                            name="rlntds", &
                            readable="net_longwave_flux", &
                            long_name="net_downward_longwave_flux_at_sea_water_surface", &
                            units="W m-2", &
                            standard_name="surface_net_downward_longwave_flux", &
                            fill=fill_rlntds, is_layered=.false., &
                            requires=DERIVED_REQ_FLUX_COMPONENTS, flux_slot=SFD_LW)
      CATALOG(N_BASE + 8) = derived_entry_t( &
                            name="hflso", &
                            readable="latent_heat_flux", &
                            long_name="downward_latent_heat_flux_evaporation_plus_melt_of_snow_and_frozen_runoff", &
                            units="W m-2", &
                            standard_name="surface_downward_latent_heat_flux", &
                            fill=fill_hflso, is_layered=.false., &
                            requires=DERIVED_REQ_FLUX_COMPONENTS, flux_slot=SFD_LATENT)
      CATALOG(N_BASE + 9) = derived_entry_t( &
                            name="hfsso", &
                            readable="sensible_heat_flux", &
                            long_name="downward_sensible_heat_flux", &
                            units="W m-2", &
                            standard_name="surface_downward_sensible_heat_flux", &
                            fill=fill_hfsso, is_layered=.false., &
                            requires=DERIVED_REQ_FLUX_COMPONENTS, flux_slot=SFD_SENSIBLE)
      CATALOG(N_BASE + 10) = derived_entry_t( &
                             name="hfsnthermds", &
                             readable="snow_melt_latent_heat_flux", &
                             long_name="latent_heat_to_melt_frozen_precipitation", &
                             units="W m-2", &
                             standard_name="heat_flux_into_sea_water_due_to_snow_thermodynamics", &
                             fill=fill_hfsnthermds, is_layered=.false., &
                             requires=DERIVED_REQ_FLUX_COMPONENTS, flux_slot=SFD_FUSION_SNOW)
      CATALOG(N_BASE + 11) = derived_entry_t( &
                             name="hfibthermds", &
                             readable="frozen_runoff_melt_latent_heat_flux", &
                             long_name="latent_heat_to_melt_frozen_runoff", &
                             units="W m-2", &
                             standard_name="heat_flux_into_sea_water_due_to_iceberg_thermodynamics", &
                             fill=fill_hfibthermds, is_layered=.false., &
                             requires=DERIVED_REQ_FLUX_COMPONENTS, flux_slot=SFD_FUSION_RUNOFF)
      CATALOG(N_BASE + 12) = derived_entry_t( &
                             name="seaice_melt_heat", &
                             readable="sea_ice_melt_heat_flux", &
                             long_name="sea_ice_to_ocean_heat_flux_without_shortwave_and_frazil", &
                             units="W m-2", &
                             standard_name="snow_ice_melt_heat_flux", &
                             fill=fill_seaice_melt_heat, is_layered=.false., &
                             requires=DERIVED_REQ_ICE_COMPONENTS, flux_slot=SFD_ICE_HEAT)
      CATALOG(N_BASE + 13) = derived_entry_t( &
                             name="heat_added", &
                             readable="prescribed_heat_flux", &
                             long_name="prescribed_heat_flux_constant_plus_data_override", &
                             units="W m-2", &
                             standard_name="ocean_prescribed_heat_flux", &
                             fill=fill_heat_added, is_layered=.false., &
                             requires=DERIVED_REQ_FLUX_COMPONENTS, flux_slot=SFD_HEAT_ADDED)
      CATALOG(N_BASE + 14) = derived_entry_t( &
                             name="salt_flux_ice", &
                             long_name="sea_ice_to_ocean_salt_flux_as_handed_to_the_ocean", &
                             units="kg m-2 s-1", &
                             standard_name="ocean_salt_flux_due_to_sea_ice", &
                             fill=fill_salt_flux_ice, is_layered=.false., &
                             requires=DERIVED_REQ_ICE_COMPONENTS, flux_slot=SFD_ICE_SALT)
   end subroutine add_surface_flux_entries

   subroutine add_mom6_entries()
      !! The entries of `rdb_ocean_diag_mom6`: MOM6 names, units and long names.
      CATALOG(N_BASE + N_SURFACE_FLUX + 1) = derived_entry_t( &
                                             name="tob", &
                                             readable="bottom_potential_temperature", &
                                             long_name="Sea Water Potential Temperature at Sea Floor", &
                                             units="degC", &
                                             standard_name="sea_water_potential_temperature_at_sea_floor", &
                                             fill=fill_tob, is_layered=.false., &
                                             requires=DERIVED_REQ_TS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 2) = derived_entry_t( &
                                             name="pbo", &
                                             readable="bottom_pressure", &
                                             long_name="Sea Water Pressure at Sea Floor", &
                                             units="Pa", &
                                             standard_name="sea_water_pressure_at_sea_floor", &
                                             fill=fill_pbo, is_layered=.false., &
                                             requires=DERIVED_REQ_TS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 3) = derived_entry_t( &
                                             name="pso", &
                                             readable="surface_pressure", &
                                             long_name="Sea Water Pressure at Sea Water Surface", &
                                             units="Pa", &
                                             standard_name="sea_water_pressure_at_sea_water_surface", &
                                             fill=fill_pso, is_layered=.false., &
                                             requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 4) = derived_entry_t( &
                                             name="speed", &
                                             readable="surface_speed", &
                                             long_name="Sea Surface Speed", &
                                             units="m s-1", &
                                             fill=fill_speed, is_layered=.false.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 5) = derived_entry_t( &
                                             name="zos", &
                                             readable="dynamic_sea_level", &
                                             long_name="Sea surface height above geoid", &
                                             units="m", &
                                             standard_name="sea_surface_height_above_geoid", &
                                             fill=fill_zos, is_layered=.false., &
                                             requires=DERIVED_REQ_TS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 6) = derived_entry_t( &
                                             name="zossq", &
                                             readable="dynamic_sea_level_squared", &
                                             long_name="Square of sea surface height above geoid", &
                                             units="m2", &
                                             standard_name="square_of_sea_surface_height_above_geoid", &
                                             fill=fill_zossq, is_layered=.false., &
                                             requires=DERIVED_REQ_TS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 7) = derived_entry_t( &
                                             name="rhopot0", &
                                             readable="potential_density_0dbar", &
                                             long_name="Potential density referenced to surface", &
                                             units="kg m-3", &
                                             fill=fill_rhopot0, is_layered=.true., &
                                             requires=DERIVED_REQ_TS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 8) = derived_entry_t( &
                                             name="rhopot2", &
                                             readable="potential_density_2000dbar", &
                                             long_name="Potential density referenced to 2000 dbar", &
                                             units="kg m-3", &
                                             fill=fill_rhopot2, is_layered=.true., &
                                             requires=DERIVED_REQ_TS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 9) = derived_entry_t( &
                                             name="e", &
                                             readable="interface_height", &
                                             long_name="Interface Height Relative to Mean Sea Level", &
                                             units="m", &
                                             fill=fill_e, is_layered=.true.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 10) = derived_entry_t( &
                                              name="difvso", &
                                              readable="vertical_salt_diffusivity", &
                                              long_name="Ocean vertical salt diffusivity", &
                                              units="m2 s-1", &
                                              standard_name="ocean_vertical_salt_diffusivity", &
                                              fill=fill_difvso, is_layered=.true.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 11) = derived_entry_t( &
                                              name="Kd_bkgnd", &
                                              readable="background_vertical_diffusivity", &
                                              long_name="Background diffusivity", &
                                              units="m2 s-1", &
                                              fill=fill_kd_bkgnd, is_layered=.true.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 12) = derived_entry_t( &
                                              name="MEKE_KU", &
                                              readable="mesoscale_eddy_viscosity", &
                                              long_name="MEKE derived lateral viscosity", &
                                              units="m2 s-1", &
                                              fill=fill_meke_ku, is_layered=.false., &
                                              requires=DERIVED_REQ_MEKE)
      CATALOG(N_BASE + N_SURFACE_FLUX + 13) = derived_entry_t( &
                                              name="kv_bbl_u", &
                                              readable="bottom_boundary_layer_viscosity_u", &
                                              long_name="BBL viscosity at u points", &
                                              units="m2 s-1", &
                                              fill=fill_kv_bbl_u, is_layered=.false., &
                                              requires=DERIVED_REQ_BBL)
      CATALOG(N_BASE + N_SURFACE_FLUX + 14) = derived_entry_t( &
                                              name="kv_bbl_v", &
                                              readable="bottom_boundary_layer_viscosity_v", &
                                              long_name="BBL viscosity at v points", &
                                              units="m2 s-1", &
                                              fill=fill_kv_bbl_v, is_layered=.false., &
                                              requires=DERIVED_REQ_BBL)
      CATALOG(N_BASE + N_SURFACE_FLUX + 15) = derived_entry_t( &
                                              name="Chl_opac", &
                                              readable="chlorophyll_for_opacity", &
                                              long_name="Surface chlorophyll A concentration used to find opacity", &
                                              units="mg m-3", &
                                              fill=fill_chl_opac, is_layered=.false., &
                                              requires=DERIVED_REQ_SW_CHL)
      CATALOG(N_BASE + N_SURFACE_FLUX + 16) = derived_entry_t( &
                                              name="SW_pen", &
                                              readable="penetrating_shortwave_flux", &
                                              long_name="Penetrating shortwave radiation flux into ocean", &
                                              units="W m-2", &
                                              fill=fill_sw_pen, is_layered=.false., &
                                              requires=DERIVED_REQ_QSW)
      CATALOG(N_BASE + N_SURFACE_FLUX + 17) = derived_entry_t( &
                                              name="friver", &
                                              readable="liquid_runoff_flux", &
                                              long_name="Water Flux into Sea Water From Rivers", &
                                              units="kg m-2 s-1", &
                                              standard_name="water_flux_into_sea_water_from_rivers", &
                                              fill=fill_friver, is_layered=.false., &
                                              requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 18) = derived_entry_t( &
                                              name="ficeberg", &
                                              readable="frozen_runoff_flux", &
                                              long_name="Water Flux into Seawater from Icebergs", &
                                              units="kg m-2 s-1", &
                                              standard_name="water_flux_into_sea_water_from_icebergs", &
                                              fill=fill_ficeberg, is_layered=.false., &
                                              requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 19) = derived_entry_t( &
                                              name="fsitherm", &
                                              readable="sea_ice_melt_water_flux", &
                                              long_name="water flux to ocean from sea ice melt(> 0) or form(< 0)", &
                                              units="kg m-2 s-1", &
                                              standard_name="water_flux_into_sea_water_due_to_sea_ice_thermodynamics", &
                                              fill=fill_fsitherm, is_layered=.false., &
                                              requires=DERIVED_REQ_ICE_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 20) = derived_entry_t( &
                                              name="precip", &
                                              readable="precipitation_flux", &
                                              long_name="Liquid + frozen precipitation into ocean", &
                                              units="kg m-2 s-1", &
                                              fill=fill_precip, is_layered=.false., &
                                              requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 21) = derived_entry_t( &
                                              name="net_massin", &
                                              readable="surface_water_flux_in", &
                                              long_name="Net mass entering ocean due to precip, runoff, ice melt", &
                                              units="kg m-2 s-1", &
                                              fill=fill_net_massin, is_layered=.false., &
                                              requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 22) = derived_entry_t( &
                                              name="net_massout", &
                                              readable="surface_water_flux_out", &
                                              long_name="Net mass leaving the ocean due to evaporation, seaice formation", &
                                              units="kg m-2 s-1", &
                                              fill=fill_net_massout, is_layered=.false., &
                                              requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 23) = derived_entry_t( &
                                              name="massin_flux", &
                                              readable="surface_water_mass_in_per_step", &
                                              long_name="Net mass of freshwater into the ocean per thermodynamic step", &
                                              units="kg m-2", &
                                              fill=fill_massin_flux, is_layered=.false., &
                                              requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 24) = derived_entry_t( &
                                              name="massout_flux", &
                                              readable="surface_water_mass_out_per_step", &
                                              long_name="Net mass of freshwater out of the ocean per thermodynamic step", &
                                              units="kg m-2", &
                                              fill=fill_massout_flux, is_layered=.false., &
                                              requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 25) = derived_entry_t( &
                                              name="hfrainds", &
                                              readable="precipitation_heat_content_flux", &
                                              long_name="Heat Content (relative to 0degC) of Liquid + Frozen Precipitation", &
                                              units="W m-2", &
                                           standard_name="temperature_flux_due_to_rainfall_expressed_as_heat_flux_into_sea_water", &
                                              fill=fill_hfrainds, is_layered=.false., &
                                              requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 26) = derived_entry_t( &
                                              name="hfrunoffds", &
                                              readable="runoff_heat_content_flux", &
                                              long_name="Heat content (relative to 0C) of liquid+solid runoff into ocean", &
                                              units="W m-2", &
                                             standard_name="temperature_flux_due_to_runoff_expressed_as_heat_flux_into_sea_water", &
                                              fill=fill_hfrunoffds, is_layered=.false., &
                                              requires=DERIVED_REQ_FLUX_COMPONENTS)
      CATALOG(N_BASE + N_SURFACE_FLUX + 27) = derived_entry_t( &
                                              name="umo_2d", &
                                              readable="depth_integrated_mass_transport_x", &
                                              long_name="Ocean Mass X Transport Vertical Sum", &
                                              units="kg s-1", &
                                              standard_name="ocean_mass_x_transport_vertical_sum", &
                                              fill=fill_umo_2d, is_layered=.false.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 28) = derived_entry_t( &
                                              name="vmo_2d", &
                                              readable="depth_integrated_mass_transport_y", &
                                              long_name="Ocean Mass Y Transport Vertical Sum", &
                                              units="kg s-1", &
                                              standard_name="ocean_mass_y_transport_vertical_sum", &
                                              fill=fill_vmo_2d, is_layered=.false.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 29) = derived_entry_t( &
                                              name="Khh", &
                                              readable="laplacian_lateral_viscosity", &
                                              long_name="Laplacian Horizontal Viscosity at h Points", &
                                              units="m2 s-1", &
                                              fill=fill_khh, is_layered=.true., &
                                              requires=DERIVED_REQ_NONE)
      CATALOG(N_BASE + N_SURFACE_FLUX + 30) = derived_entry_t( &
                                              name="Ahh", &
                                              readable="biharmonic_lateral_viscosity", &
                                              long_name="Biharmonic Horizontal Viscosity at h Points", &
                                              units="m4 s-1", &
                                              fill=fill_ahh, is_layered=.true., &
                                              requires=DERIVED_REQ_HVISC_BIHARM)
      CATALOG(N_BASE + N_SURFACE_FLUX + 31) = derived_entry_t( &
                                              name="Kv_u", &
                                              readable="vertical_viscosity_u", &
                                              long_name="Total vertical viscosity at u-points", &
                                              units="m2 s-1", &
                                              fill=fill_kv_u, is_layered=.true., &
                                              requires=DERIVED_REQ_BBL)
      CATALOG(N_BASE + N_SURFACE_FLUX + 32) = derived_entry_t( &
                                              name="Kv_v", &
                                              readable="vertical_viscosity_v", &
                                              long_name="Total vertical viscosity at v-points", &
                                              units="m2 s-1", &
                                              fill=fill_kv_v, is_layered=.true., &
                                              requires=DERIVED_REQ_BBL)
      CATALOG(N_BASE + N_SURFACE_FLUX + 33) = derived_entry_t( &
                                              name="taux_bot", &
                                              readable="bottom_stress_x", &
                                              long_name="Zonal Bottom Stress from Ocean to Earth", &
                                              units="Pa", &
                                              fill=fill_taux_bot, is_layered=.false., &
                                              requires=DERIVED_REQ_BBL)
      CATALOG(N_BASE + N_SURFACE_FLUX + 34) = derived_entry_t( &
                                              name="tauy_bot", &
                                              readable="bottom_stress_y", &
                                              long_name="Meridional Bottom Stress from Ocean to Earth", &
                                              units="Pa", &
                                              fill=fill_tauy_bot, is_layered=.false., &
                                              requires=DERIVED_REQ_BBL)
      CATALOG(N_BASE + N_SURFACE_FLUX + 35) = derived_entry_t( &
                                              name="MSTAR", &
                                              readable="boundary_layer_mstar", &
                                              long_name="Total mstar that is used.", &
                                              units="nondim", &
                                              fill=fill_mstar, is_layered=.false., &
                                              requires=DERIVED_REQ_EPBL)
      CATALOG(N_BASE + N_SURFACE_FLUX + 36) = derived_entry_t( &
                                              name="MSTAR_LT", &
                                              readable="boundary_layer_mstar_langmuir", &
                                              long_name="Increase in mstar due to Langmuir Turbulence.", &
                                              units="nondim", &
                                              fill=fill_mstar_lt, is_layered=.false., &
                                              requires=DERIVED_REQ_EPBL)
      CATALOG(N_BASE + N_SURFACE_FLUX + 37) = derived_entry_t( &
                                              name="Kd_Itidal_Work", &
                                              readable="internal_tide_mixing_power", &
                                              long_name="Work done by Internal Tide Diapycnal Mixing", &
                                              units="W m-2", &
                                              fill=fill_kd_itidal_work, is_layered=.true., &
                                              requires=DERIVED_REQ_TIDAL, is_extensive=.true.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 38) = derived_entry_t( &
                                              name="rsdoabsorb", &
                                              readable="shortwave_absorbed_per_layer", &
                                              long_name="Convergence of Penetrative Shortwave Flux in Sea Water Layer", &
                                              units="W m-2", &
                                              standard_name="net_rate_of_absorption_of_shortwave_energy_in_ocean_layer", &
                                              fill=fill_rsdoabsorb, is_layered=.true., &
                                              requires=DERIVED_REQ_SW, is_extensive=.true.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 39) = derived_entry_t( &
                                              name="T_adx_2d", &
                                              readable="depth_integrated_advective_heat_transport_x", &
                                              long_name="Vertically Integrated Advective Zonal Flux of Heat", &
                                              units="W", &
                                              fill=fill_t_adx_2d, is_layered=.false., &
                                              requires=DERIVED_REQ_TRACER_WINDOW)
      CATALOG(N_BASE + N_SURFACE_FLUX + 40) = derived_entry_t( &
                                              name="T_ady_2d", &
                                              readable="depth_integrated_advective_heat_transport_y", &
                                              long_name="Vertically Integrated Advective Meridional Flux of Heat", &
                                              units="W", &
                                              fill=fill_t_ady_2d, is_layered=.false., &
                                              requires=DERIVED_REQ_TRACER_WINDOW)
      CATALOG(N_BASE + N_SURFACE_FLUX + 41) = derived_entry_t( &
                                              name="T_diffx_2d", &
                                              readable="depth_integrated_diffusive_heat_transport_x", &
                                              long_name="Vertically Integrated Diffusive Zonal Flux of Heat", &
                                              units="W", &
                                              fill=fill_t_diffx_2d, is_layered=.false., &
                                              requires=DERIVED_REQ_TRACER_DIFF)
      CATALOG(N_BASE + N_SURFACE_FLUX + 42) = derived_entry_t( &
                                              name="T_diffy_2d", &
                                              readable="depth_integrated_diffusive_heat_transport_y", &
                                              long_name="Vertically Integrated Diffusive Meridional Flux of Heat", &
                                              units="W", &
                                              fill=fill_t_diffy_2d, is_layered=.false., &
                                              requires=DERIVED_REQ_TRACER_DIFF)
      CATALOG(N_BASE + N_SURFACE_FLUX + 43) = derived_entry_t( &
                                              name="T_varprod_adv", &
                                              readable="temperature_variance_production_by_advection", &
                                              long_name="Spurious production of T variance due to advection", &
                                              units="degC2 m s-1", &
                                              fill=fill_t_varprod_adv, is_layered=.true., &
                                              requires=DERIVED_REQ_TRACER_WINDOW, is_extensive=.true.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 44) = derived_entry_t( &
                                              name="S_varprod_adv", &
                                              readable="salinity_variance_production_by_advection", &
                                              long_name="Spurious production of S variance due to advection", &
                                              units="psu2 m s-1", &
                                              fill=fill_s_varprod_adv, is_layered=.true., &
                                              requires=DERIVED_REQ_TRACER_WINDOW, is_extensive=.true.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 45) = derived_entry_t( &
                                              name="T_varprod_remap", &
                                              readable="temperature_variance_production_by_remapping", &
                                              long_name="Spurious production of T variance due to remapping", &
                                              units="degC2 m s-1", &
                                              fill=fill_t_varprod_remap, is_layered=.true., &
                                              requires=DERIVED_REQ_REMAP, is_extensive=.true.)
      CATALOG(N_BASE + N_SURFACE_FLUX + 46) = derived_entry_t( &
                                              name="S_varprod_remap", &
                                              readable="salinity_variance_production_by_remapping", &
                                              long_name="Spurious production of S variance due to remapping", &
                                              units="psu2 m s-1", &
                                              fill=fill_s_varprod_remap, is_layered=.true., &
                                              requires=DERIVED_REQ_REMAP, is_extensive=.true.)
   end subroutine add_mom6_entries

   subroutine add_global_entries()
      !! Global scalars with the names of MOM6: a total, or a mean over the ocean, of a plane. `base`
      !! names the field whose plane, prerequisite and flux slot an entry takes over.
      integer :: n
      n = N_BASE + N_SURFACE_FLUX + N_MOM6
      call add("masso", "Mass of liquid ocean", "kg", reduce_total, &
               fill=fill_global_mass, &
               readable="total_ocean_mass")
      call add("thetaoga", "Global Mean Ocean Potential Temperature", "degC", reduce_volume_mean, &
               fill=fill_global_heat, requires=DERIVED_REQ_TS, &
               readable="global_mean_potential_temperature")
      call add("soga", "Global Mean Ocean Salinity", "psu", reduce_volume_mean, &
               fill=fill_global_salt, requires=DERIVED_REQ_TS, &
               readable="global_mean_salinity")
      call add("tosga", "Global Area Average Sea Surface Temperature", "degC", reduce_area_mean, &
               fill=fill_global_sst, requires=DERIVED_REQ_TS, &
               readable="global_mean_surface_temperature")
      call add("sosga", "Global Area Average Sea Surface Salinity", "psu", reduce_area_mean, &
               fill=fill_global_sss, requires=DERIVED_REQ_TS, &
               readable="global_mean_surface_salinity")
      call add("total_salt_flux", "Area integrated surface salt flux", "kg s-1", reduce_total, &
               base="salt_flux")
      call add("total_salt_Flux_In", "Area integrated surface salt flux at surface from coupler", "kg s-1", reduce_total, &
               base="salt_flux_ice", &
               readable="total_sea_ice_salt_flux")
      call add("total_salt_Flux_Added", "Area integrated surface salt flux due to restoring or flux adjustment", &
               "kg s-1", reduce_total, &
               base="salt_flux_added", &
               readable="total_restoring_salt_flux")
      call add("salt_flux_global_restoring_adjustment", "Adjustment needed to balance net global salt flux into ocean at surface", "kg m-2 s-1", reduce_area_mean, &
               fill=fill_global_salt_adjust, requires=DERIVED_REQ_RESTORE_S)
      call add("total_wfo", "Area integrated net surface water flux (precip+melt+liq runoff+ice calving-evap)", &
               "kg s-1", reduce_total, &
               fill=fill_global_wfo, requires=DERIVED_REQ_FLUX_COMPONENTS, &
               readable="total_net_surface_water_flux")
      call add("total_PRCmE", "Area integrated net surface water flux (precip+melt+liq runoff+ice calving-evap)", "kg s-1", reduce_total, &
               fill=fill_global_wfo, requires=DERIVED_REQ_FLUX_COMPONENTS)
      call add("total_evs", "Area integrated evap/condense at ocean surface", "kg s-1", reduce_total, &
               fill=fill_global_evap, requires=DERIVED_REQ_FLUX_COMPONENTS, &
               readable="total_evaporation_flux")
      call add("total_fsitherm", "Area integrated sea ice melt (>0) or form (<0)", "kg s-1", reduce_total, &
               base="fsitherm", &
               readable="total_sea_ice_melt_water_flux")
      call add("total_icemelt", "Area integrated sea ice melt (>0) or form (<0)", "kg s-1", reduce_total, &
               base="fsitherm")
      call add("total_precip", "Area integrated liquid+frozen precip into ocean", "kg s-1", reduce_total, &
               base="precip", &
               readable="total_precipitation_flux")
      call add("total_prsn", "Area integrated frozen precip into ocean", "kg s-1", reduce_total, &
               fill=fill_global_fprec, requires=DERIVED_REQ_FLUX_COMPONENTS, &
               readable="total_snowfall_flux")
      call add("total_lprec", "Area integrated liquid precip into ocean", "kg s-1", reduce_total, &
               fill=fill_global_lprec, requires=DERIVED_REQ_FLUX_COMPONENTS, &
               readable="total_rainfall_flux")
      call add("total_ficeberg", "Area integrated frozen runoff (calving) & iceberg melt into ocean", "kg s-1", reduce_total, &
               base="ficeberg", &
               readable="total_frozen_runoff_flux")
      call add("total_frunoff", "Area integrated frozen runoff (calving) & iceberg melt into ocean", "kg s-1", reduce_total, &
               base="ficeberg")
      call add("total_friver", "Area integrated liquid runoff into ocean", "kg s-1", reduce_total, &
               base="friver", &
               readable="total_liquid_runoff_flux")
      call add("total_lrunoff", "Area integrated liquid runoff into ocean", "kg s-1", reduce_total, &
               base="friver")
      call add("total_net_massout", "Area integrated mass leaving ocean due to evap and seaice form", "kg s-1", reduce_total, &
               base="net_massout", &
               readable="total_surface_water_flux_out")
      call add("total_net_massin", "Area integrated mass entering ocean due to precip, runoff, ice melt", "kg s-1", reduce_total, &
               base="net_massin", &
               readable="total_surface_water_flux_in")
      call add("total_hfevapds", "Area integrated heat content (relative to 0C) of water leaving ocean", "W", reduce_total, &
               fill=fill_global_massout_heat, requires=DERIVED_REQ_FLUX_COMPONENTS, &
               readable="total_outgoing_water_heat_content_flux")
      call add("total_heat_content_massin", "Area integrated heat content (relative to 0C) of water entering ocean", &
               "W", reduce_total, &
               fill=fill_global_massin_heat, requires=DERIVED_REQ_FLUX_COMPONENTS, &
               readable="total_incoming_water_heat_content_flux")
      call add("total_hfds", "Area integrated surface heat flux into the ocean, with frazil and restoring", "W", reduce_total, &
               base="hfds", &
               readable="total_net_surface_heat_flux")
      call add("total_rsntds", "Area integrated net downward shortwave at sea water surface", "W", reduce_total, &
               base="rsntds", &
               readable="total_net_shortwave_flux")
      call add("total_rlntds", "Area integrated net downward longwave at sea water surface", "W", reduce_total, &
               base="rlntds", &
               readable="total_net_longwave_flux")
      call add("total_hflso", "Area integrated surface downward latent heat flux", "W", reduce_total, &
               base="hflso", &
               readable="total_latent_heat_flux")
      call add("total_lat_evap", "Area integrated latent heat flux due to evap/condense", "W", reduce_total, &
               base="hflso", fill=fill_global_lat_evap, &
               readable="total_evaporation_latent_heat_flux")
      call add("total_hfsnthermds", "Area integrated latent heat flux due to melting frozen precip", "W", reduce_total, &
               base="hfsnthermds", &
               readable="total_snow_melt_latent_heat_flux")
      call add("total_hfibthermds", "Area integrated latent heat flux due to melting frozen runoff", "W", reduce_total, &
               base="hfibthermds", &
               readable="total_frozen_runoff_melt_latent_heat_flux")
      call add("total_hfsso", "Area integrated downward sensible heat flux", "W", reduce_total, &
               base="hfsso", &
               readable="total_sensible_heat_flux")
      call add("total_seaice_melt_heat", "Area integrated surface heat flux from snow and sea ice melt", "W", reduce_total, &
               base="seaice_melt_heat", &
               readable="total_sea_ice_melt_heat_flux")
   contains
      subroutine add(name, long_name, units, reduce, base, fill, requires, readable)
         character(len=*), intent(in) :: name, long_name, units
         procedure(diag_remap_proc) :: reduce
         character(len=*), intent(in), optional :: base
         procedure(diag_fill_proc), optional :: fill
            !! The plane to reduce; default, the one of `base`.
         integer, intent(in), optional :: requires
         character(len=*), intent(in), optional :: readable
         type(derived_entry_t) :: entry
         integer :: i
         if (present(base)) then
            do i = 1, N_BASE + N_SURFACE_FLUX + N_MOM6
               if (trim(CATALOG(i)%name) == base) entry = CATALOG(i)
            end do
            if (len_trim(entry%name) == 0 .or. entry%is_layered) error stop "add_global_entries: no plane to reduce"
         end if
         entry%name = name
         entry%readable = ""
         if (present(readable)) entry%readable = readable
         entry%long_name = long_name
         entry%units = units
         entry%standard_name = ""
         entry%long_name_cons_abs = ""
         entry%standard_name_cons_abs = ""
         entry%is_layered = .false.
         entry%masks_land = .false.
         if (present(fill)) entry%fill => fill
         if (present(requires)) entry%requires = requires
         entry%reduce => reduce
         n = n + 1
         CATALOG(n) = entry
      end subroutine add
   end subroutine add_global_entries

   function derived_catalog_size() result(n)
      !! Number of names `derived_catalog_name` lists: every entry, then every readable name.
      integer :: n
      call ensure_catalog_initialised()
      n = N_CATALOG + count(CATALOG%readable /= "")
   end function derived_catalog_size

   function derived_catalog_name(i) result(name)
      !! Name `i` (1-based) of the derived catalog: the entries first, then the readable names.
      integer, intent(in) :: i
      character(len=64) :: name
      integer :: m, n
      call ensure_catalog_initialised()
      name = ""
      if (i <= N_CATALOG) then
         name = CATALOG(i)%name
         return
      end if
      n = N_CATALOG
      do m = 1, N_CATALOG
         if (len_trim(CATALOG(m)%readable) == 0) cycle
         n = n + 1
         if (n == i) name = CATALOG(m)%readable
      end do
   end function derived_catalog_name

   function derived_catalog_index(name) result(idx)
      !! Catalog entry called `name`, by its own or its readable name; 0 when there is none.
      character(len=*), intent(in) :: name
      integer :: idx
      call ensure_catalog_initialised()
      if (len_trim(name) == 0) then
         idx = 0
         return
      end if
      do idx = 1, N_CATALOG
         if (CATALOG(idx)%name == name .or. CATALOG(idx)%readable == name) return
      end do
      idx = 0
   end function derived_catalog_index

   subroutine resolve_readable_names(specs)
      !! Turn each entry that uses a readable name into one for the field's own name, with the readable
      !! name as its output name unless `as=` gives another. The checks then see one name per field.
      type(diag_spec_t), intent(inout) :: specs(:)
      integer :: i, idx
      do i = 1, size(specs)
         idx = derived_catalog_index(trim(specs(i)%name))
         if (idx == 0) cycle
         if (specs(i)%name == CATALOG(idx)%name) cycle
         if (.not. specs(i)%off .and. len_trim(specs(i)%alias) == 0) specs(i)%alias = specs(i)%name
         specs(i)%name = CATALOG(idx)%name
      end do
   end subroutine resolve_readable_names

   function derived_catalog_requires(name) result(req)
       !! The `DERIVED_REQ_*` code a catalog entry is gated on, `-1` for an unknown name. The
       !! DECISION `register_derived` fails loud on, exposed as a lookup so the suite can assert it
       !! without provoking `error stop`.
      character(len=*), intent(in) :: name
      integer :: req
      integer :: idx
      req = -1
      idx = derived_catalog_index(name)
      if (idx > 0) req = CATALOG(idx)%requires
   end function derived_catalog_requires

   subroutine register_derived(state, name, time_op, dt_out, coord, out_name, ierr)
       !! Register ONE derived diagnostic by catalog `name` (used by `apply_diag_selection`): look
       !! it up and forward to `state%diag%register(...)` with the catalog metadata + correct
       !! buffer shape. An unknown name, or one whose prerequisite is off, sets `ierr` and registers
       !! nothing (`error stop` when `ierr` is absent). `name` may be a readable name. `coord` (a `DIAG_VGRID_*`) sets the output
       !! vgrid for a LAYERED diag + attaches the conservative remap (2D entries ignore it);
       !! default LAYER. Remaps INTENSIVE. `out_name` is the name it is registered under (default `name`).
      type(ocean_state_t), intent(inout), target :: state
      character(len=*), intent(in) :: name
      integer, intent(in), optional :: time_op
      real(wp), intent(in), optional :: dt_out
      integer, intent(in), optional :: coord
      character(len=*), intent(in), optional :: out_name
      integer, intent(out), optional :: ierr
      integer :: idx, nx, ny, nz, n3, ocoord
      character(len=64) :: reg_name
      type(derived_entry_t) :: entry
      procedure(diag_remap_proc), pointer :: remap

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      idx = derived_catalog_index(name)
      if (idx == 0) then
         call fail("unknown derived diagnostic '"//trim(name)//"'"//diag_name_hint(trim(name)), &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      entry = CATALOG(idx)
      if (state%eos%ts_convention == TS_CONS_ABS) then
         if (len_trim(entry%long_name_cons_abs) > 0) entry%long_name = entry%long_name_cons_abs
         if (len_trim(entry%standard_name_cons_abs) > 0) then
            entry%standard_name = entry%standard_name_cons_abs
         end if
      end if

      ! Prerequisite gate. FAIL LOUD, never a silent plane of zeros or missing values: a user who
      ! asked for `melt` on a run with no melt slot has made a configuration error.
      select case (entry%requires)
      case (DERIVED_REQ_CAVITY_DYN)
         if (.not. state%metrics%use_cavity) then
            call derived_requires_fail(trim(entry%name), "[ocean.cavity_dyn] enable", &
                                       "the ice-shelf draft geometry", ierr)
         end if
      case (DERIVED_REQ_CAVITY_MELT)
         if (.not. state%cavity_flux%enable) then
            call derived_requires_fail(trim(entry%name), "[ocean.cavity_melt] enable", &
                                       "the basal-melt interface slot", ierr)
         end if
      case (DERIVED_REQ_THERMO)
         if (.not. state%surface_flux%diag_thermo) then
            call derived_requires_fail(trim(entry%name), "[ocean.thermo] enable_thermodynamics", &
                                       "the surface tracer deposits", ierr)
         end if
      case (DERIVED_REQ_FLUX_COMPONENTS, DERIVED_REQ_ICE_COMPONENTS)
         if (.not. state%surface_flux%use_components) then
            call derived_requires_fail(trim(entry%name), "[ocean.forcing] enable_components", &
                                       "the surface flux components", ierr)
         end if
         if (entry%requires == DERIVED_REQ_ICE_COMPONENTS .and. .not. state%ice%enable) then
            call derived_requires_fail(trim(entry%name), "[ocean.ice] enable", "the sea-ice fluxes", ierr)
         end if
      case (DERIVED_REQ_ICE)
         if (.not. state%ice%enable) then
            call derived_requires_fail(trim(entry%name), "[ocean.ice] enable", "the frazil heat", ierr)
         end if
      case (DERIVED_REQ_RESTORE_T)
         if (.not. (state%surface_flux%has_restore_T .and. state%surface_flux%diag_thermo)) then
            call derived_requires_fail(trim(entry%name), &
                                       "[ocean.restore] piston_t /= 0 with enable_restore_temp", &
                                       "the SST restoring deposit", ierr)
         end if
      case (DERIVED_REQ_RESTORE_S)
         if (.not. (state%surface_flux%diag_thermo .and. &
                    (state%surface_flux%has_restore_S .or. state%surface_flux%has_restore_S_file))) then
            call derived_requires_fail(trim(entry%name), &
                                       "[ocean.restore] piston_s /= 0 with enable_restore_salt", &
                                       "the SSS restoring deposit", ierr)
         end if
      case (DERIVED_REQ_GM)
         if (.not. state%gm%enable) then
            call derived_requires_fail(trim(entry%name), "[ocean.gm] enable", &
                                       "the Gent-McWilliams bolus transport", ierr)
         end if
      case (DERIVED_REQ_TS)
         if (state%multilayer%idx_temperature <= 0 .or. state%multilayer%idx_salinity <= 0) then
            call derived_requires_fail(trim(entry%name), "temperature and salinity", "the density", ierr)
         end if
      case (DERIVED_REQ_MEKE)
         if (.not. state%meke%enable) then
            call derived_requires_fail(trim(entry%name), "[ocean.meke] enable", "the eddy viscosity", ierr)
         end if
      case (DERIVED_REQ_BBL)
         if (.not. state%vdiff%diag_bbl) then
            call derived_requires_fail(trim(entry%name), "[ocean.vdiff] bbl_glue=.true. and an [ocean.bdrag] drag", &
                                       "the bottom boundary layer viscosity", ierr)
         end if
      case (DERIVED_REQ_SW_CHL)
         if (.not. state%surface_flux%diag_sw_chl) then
            call derived_requires_fail(trim(entry%name), '[ocean.thermo] sw_scheme = "manizza05"', &
                                       "the chlorophyll field", ierr)
         end if
      case (DERIVED_REQ_QSW)
         if (.not. state%surface_flux%diag_sw_from_qsw) then
            call derived_requires_fail(trim(entry%name), '[ocean.thermo] sw_source = "q_sw"', &
                                       "the shortwave that enters the water", ierr)
         end if
      case (DERIVED_REQ_HVISC_BIHARM)
         if (.not. state%hvisc%diag_biharm) then
            call derived_requires_fail(trim(entry%name), &
                                       '[ocean.hvisc] nu_4 > 0, smag_ah, biharm_stress or lateral_closure = "leith_biharm"', &
                                       "the biharmonic viscosity", ierr)
         end if
      case (DERIVED_REQ_EPBL)
         if (.not. state%epbl%enable) then
            call derived_requires_fail(trim(entry%name), "[ocean.epbl] enable", "the mixed-layer energetics", ierr)
         end if
      case (DERIVED_REQ_TIDAL)
         if (.not. state%vmix_tidal%enable) then
            call derived_requires_fail(trim(entry%name), "[ocean.tidal_mixing] enable", "the internal-tide power", ierr)
         end if
      case (DERIVED_REQ_SW)
         if (.not. state%surface_flux%diag_sw) then
            call derived_requires_fail(trim(entry%name), &
                                       '[ocean.thermo] sw_pen_frac > 0 or sw_scheme = "manizza05"', &
                                       "the penetrating shortwave", ierr)
         end if
      case (DERIVED_REQ_TRACER_WINDOW)
         if (.not. state%continuity%windowed_advection) then
            call derived_requires_fail(trim(entry%name), "[ocean.vmix] dt_tracer_advect_ratio > 1", &
                                       "the fluxes the windowed tracer advection keeps", ierr)
         end if
      case (DERIVED_REQ_TRACER_DIFF)
         if (.not. (state%redi%enable .or. state%hdiff_tracer%diag_on)) then
            call derived_requires_fail(trim(entry%name), "[ocean.redi] enable or [ocean.hdiff] kappa_h > 0", &
                                       "the lateral diffusion of heat", ierr)
         end if
      case (DERIVED_REQ_REMAP)
         if (state%vcoord%coord_type == VCOORD_EULERIAN_Z .or. state%vcoord%coord_type == VCOORD_LAGRANGIAN) then
            call derived_requires_fail(trim(entry%name), "a [vcoord] vcoord_type that remaps", "the vertical remap", ierr)
         end if
      case default
         continue
      end select
      if (present(ierr)) then
         if (ierr /= OCEAN_STATUS_OK) return
      end if

      reg_name = name
      if (present(out_name)) reg_name = out_name

      nx = size(state%barotropic%h, 1)
      ny = size(state%barotropic%h, 2)
      nz = state%multilayer%nz_ml
      if (entry%flux_slot > 0) then
         call check_deposit_time_op(entry, state%surface_flux%diag_therm_ratio, time_op, ierr)
         if (present(ierr)) then
            if (ierr /= OCEAN_STATUS_OK) return
         end if
         call surface_flux_diag_request(state%surface_flux, state%multilayer, nx, ny, entry%flux_slot)
      end if
      call request_mom6_storage(state, trim(entry%name))
      n3 = nz
      if (.not. entry%is_layered) n3 = 1

      ocoord = DIAG_VGRID_LAYER
      if (present(coord) .and. entry%is_layered) ocoord = coord
      call coord_remap_proc(ocoord, remap, face=entry%face)

      if (associated(entry%reduce)) then
         call state%diag%register(name=trim(reg_name), units=trim(entry%units), &
                                  fill=entry%fill, n1=nx, n2=ny, n3=1, &
                                  long_name=trim(entry%long_name), &
                                  time_op=time_op, dt_out=dt_out, &
                                  output_vgrid=DIAG_VGRID_GLOBAL, remap=entry%reduce)
      else if (associated(remap)) then
         call state%diag%register(name=trim(reg_name), units=trim(entry%units), &
                                  fill=entry%fill, n1=nx, n2=ny, n3=n3, &
                                  long_name=trim(entry%long_name), &
                                  standard_name=trim(entry%standard_name), &
                                  time_op=time_op, dt_out=dt_out, &
                                  output_vgrid=ocoord, remap=remap, is_extensive=entry%is_extensive, &
                                  ! A `masks_land` entry (`vorticity_z`) writes
                                  ! `DIAG_MISSING_VALUE` at every land T-cell on this
                                  ! (remapped, layered) path too, so it must advertise
                                  ! `_FillValue` here as well as below.
                                  has_missing=((diag_mask_vanished_is_on() .and. &
                                                ocoord /= DIAG_VGRID_DENSITY) .or. &
                                               entry%masks_land))
      else
         ! Every cavity entry writes the NaN sentinel outside the cover (`cavity_mask_impl`), so
         ! the NetCDF variable must advertise a `_FillValue` unconditionally, not via
         ! `diag_mask_vanished_is_on()` (which gates the REMAP path's below-target fill). A
         ! `masks_land` entry (`vorticity_z`, `fill_vorticity_z_impl`) writes `DIAG_MISSING_VALUE`
         ! at every land T-cell regardless of `mask_vanished_layers`, so it advertises
         ! unconditionally too.
         call state%diag%register(name=trim(reg_name), units=trim(entry%units), &
                                  fill=entry%fill, n1=nx, n2=ny, n3=n3, &
                                  long_name=trim(entry%long_name), &
                                  standard_name=trim(entry%standard_name), &
                                  time_op=time_op, dt_out=dt_out, &
                                  has_missing=(entry%requires /= DERIVED_REQ_NONE .or. &
                                               entry%masks_land), &
                                  thermo_paced=diag_is_thermo_paced(entry%name))
      end if
   end subroutine register_derived

   pure function deposit_time_op_ok(flux_slot, therm_ratio, time_op) result(ok)
      !! Whether `time_op` gives a flux for the surface flux slot `flux_slot`. With
      !! `dt_therm_ratio = N > 1` the deposit of N steps lands on one step, so a snapshot or an
      !! extreme of an applied slot is N times the flux or zero. The frazil clamp acts every step.
      integer, intent(in) :: flux_slot, therm_ratio
      integer, intent(in), optional :: time_op
         !! Absent: the registry's default, instantaneous.
      logical :: ok

      ok = therm_ratio <= 1 .or. flux_slot > SFD_NAPPLIED .or. flux_slot == SFD_FRAZIL
      if (ok .or. .not. present(time_op)) return
      ok = time_op == DIAG_OP_MEAN .or. time_op == DIAG_OP_INTEGRAL
   end function deposit_time_op_ok

   subroutine check_deposit_time_op(entry, therm_ratio, time_op, ierr)
      !! Refuse an applied surface flux whose time operator would not give a flux.
      type(derived_entry_t), intent(in) :: entry
      integer, intent(in) :: therm_ratio
      integer, intent(in), optional :: time_op
      integer, intent(inout), optional :: ierr
         !! Set on a refusal, else untouched. Absent: `error stop`.

      if (deposit_time_op_ok(entry%flux_slot, therm_ratio, time_op)) return
      call fail("[ocean.diag] diags: '"//trim(entry%name)//"' needs ':mean' or ':integral' with "// &
                "[ocean.vmix] dt_therm_ratio > 1: the whole thermo interval is deposited on one step, "// &
                "so a single sample is not a flux.", ierr, OCEAN_STATUS_ERR_SETUP)
   end subroutine check_deposit_time_op

   subroutine derived_requires_fail(name, knob, what, ierr)
       !! Fail loud on a derived diagnostic whose prerequisite knob is off, through `fail` as
       !! `register_derived` does for an unknown name.
      character(len=*), intent(in) :: name
         !! Catalog name the user asked for.
      character(len=*), intent(in) :: knob
         !! The input key that has to be on.
      character(len=*), intent(in) :: what
         !! One phrase naming what that knob builds.
      integer, intent(inout), optional :: ierr
         !! Set to the setup error code. Absent: `error stop`.
      character(len=:), allocatable :: need, asked
      integer :: idx

      asked = "'"//name//"'"
      idx = derived_catalog_index(name)
      if (len_trim(CATALOG(idx)%readable) > 0) asked = asked//" ("//trim(CATALOG(idx)%readable)//")"
      need = knob
      if (index(knob, "] enable") > 0) need = knob//"=.true."
      call fail("[ocean.diag] diags requested "//asked//", which reads "//what// &
                " and therefore requires "//need//".  Refused rather than "// &
                "registered: the fill would be a plane of missing values, which is "// &
                "indistinguishable from a physical answer once it reaches a figure.", &
                ierr, OCEAN_STATUS_ERR_SETUP)
   end subroutine derived_requires_fail

   pure function is_passive_name(state, name) result(yes)
      !! Whether `name` is a tracer of `[ocean.tracers] passive`.
      type(ocean_state_t), intent(in) :: state
      character(len=*), intent(in) :: name
      logical :: yes
      integer :: i

      yes = .false.
      if (.not. allocated(state%passive)) return
      do i = 1, size(state%passive)
         if (trim(state%passive(i)%name) == name) yes = .true.
      end do
   end function is_passive_name

   subroutine check_passive_names(state, ierr)
      !! Refuse a passive tracer with the name of a diagnostic: two outputs would share it.
      type(ocean_state_t), intent(in) :: state
      integer, intent(inout), optional :: ierr
         !! Set on a refusal, else untouched. Absent: `error stop`.
      integer :: i

      if (.not. allocated(state%passive)) return
      do i = 1, size(state%passive)
         if (is_canonical_diag_name(trim(state%passive(i)%name)) .or. &
             derived_catalog_requires(trim(state%passive(i)%name)) >= 0) then
            call fail("[ocean.tracers] passive: '"//trim(state%passive(i)%name)// &
                      "' is the name of a diagnostic; choose another", ierr, OCEAN_STATUS_ERR_SETUP)
         end if
      end do
   end subroutine check_passive_names

   subroutine check_diag_specs(state, specs, ierr)
      !! Refuse `diags` entries that name no diagnostic or cannot each have their own output, logging and
      !! pushing one reason per bad entry (`diag_spec_conflict`). `ierr` absent: `error stop`.
      type(ocean_state_t), intent(in) :: state
      type(diag_spec_t), intent(in) :: specs(:)
      integer, intent(out), optional :: ierr
      character(len=:), allocatable :: reason
      integer :: i, istat

      istat = OCEAN_STATUS_OK
      do i = 1, size(specs)
         reason = diag_spec_conflict(specs, i)
         if (len(reason) == 0 .and. .not. specs(i)%off) then
            if (.not. is_canonical_diag_name(trim(specs(i)%name)) .and. &
                .not. is_passive_name(state, trim(specs(i)%name)) .and. &
                derived_catalog_requires(trim(specs(i)%name)) < 0) then
               reason = "there is no diagnostic of that name"//diag_name_hint(trim(specs(i)%name))
            end if
         end if
         if (len(reason) == 0) cycle
         call fail("[ocean.diag] diags entry '"//trim(specs(i)%entry)//"' is refused: "//reason, &
                   istat, OCEAN_STATUS_ERR_SETUP)
      end do
      if (present(ierr)) then
         ierr = istat
      else if (istat /= OCEAN_STATUS_OK) then
         error stop "apply_diag_selection: refused [ocean.diag] diags entry"
      end if
   end subroutine check_diag_specs

   function diag_spec_conflict(specs, i) result(reason)
      !! Why entry `i` cannot be written beside the entries before it, with the fix; zero length when it can.
      !! `:off` drops the whole field, so it stands alone. A repeat needs another name. An output name is used once,
      !! and is never the name of another field: that would put the wrong quantity under a known name, and
      !! would clash with that field's own output whenever it is on.
      type(diag_spec_t), intent(in) :: specs(:)
      integer, intent(in) :: i
      character(len=:), allocatable :: reason
      character(len=:), allocatable :: field, out
      integer :: j

      reason = ""
      field = trim(specs(i)%name)
      out = trim(diag_spec_output_name(specs(i)))
      if (len_trim(specs(i)%problem) > 0) then
         reason = trim(specs(i)%problem)
      else if (specs(i)%off .and. len_trim(specs(i)%alias) > 0) then
         reason = "':off' drops the field '"//field//"' altogether and takes no 'as='; keep one of the two"
      else if (out /= field .and. (is_canonical_diag_name(out) .or. &
                                   (derived_catalog_requires(out) >= 0 .and. &
                                    derived_catalog_index(out) /= derived_catalog_index(field)))) then
         reason = "'"//out//"' is the name of another diagnostic; choose another 'as=' name"
      end if
      if (len(reason) > 0) return

      do j = 1, i - 1
         if (trim(specs(j)%name) == field) then
            if (specs(i)%off .or. specs(j)%off) then
               reason = "'"//trim(specs(j)%entry)//"' names the same field, and ':off' drops a field "// &
                        "altogether; remove the ':off' entry (a named field writes only its entries) or the other one"
            else if (len_trim(specs(i)%alias) == 0 .and. trim(diag_spec_output_name(specs(j))) == out) then
               reason = "'"//trim(specs(j)%entry)//"' already names this field, and a repeat needs its own "// &
                        "output name; add one, e.g. '"//trim(specs(i)%entry)//":as="//field//"_2'"
            end if
         end if
         if (len(reason) == 0 .and. .not. (specs(i)%off .or. specs(j)%off) .and. &
             trim(diag_spec_output_name(specs(j))) == out) then
            reason = "'"//trim(specs(j)%entry)//"' already writes the output name '"//out// &
                     "'; choose another 'as=' name"
         end if
         if (len(reason) > 0) return
      end do
   end function diag_spec_conflict

   subroutine apply_diag_selection(state, spec, dt_out, default_coord, ierr)
       !! Configure the ocean diagnostic set from the unified `[ocean.diag] diags` selection string.
       !! Parses `spec` once, registers the canonical defaults (with per-diagnostic `:off` /
       !! `:cadence` / `:op` / `:coord` overrides), then registers spec-named derived diagnostics.
       !! `default_coord` (`DIAG_VGRID_*`, default LAYER) is the global output vgrid for layered
       !! diagnostics without a per-diag `:coord`. A spec name that is neither canonical nor derived
       !! is refused by `check_diag_specs`; `:off` on an unregistered non-canonical name is a
       !! no-op.
       !! Each entry is an output of its own (`:as=` names a repeat). Entries `check_diag_specs` refuses
       !! register nothing: `ierr` is set, or `error stop` without it.
       !! Must run AFTER the output-level setters so non-layer diagnostics size their remap targets.
      type(ocean_state_t), intent(inout), target :: state
      character(len=*), intent(in) :: spec
      real(wp), intent(in), optional :: dt_out
      integer, intent(in), optional :: default_coord
      integer, intent(out), optional :: ierr
      type(diag_spec_t), allocatable :: specs(:)
      integer :: i, op, dcoord, coord
      real(wp) :: dtout, dto

      dtout = 3600.0_wp
      if (present(dt_out)) dtout = dt_out
      dcoord = DIAG_VGRID_LAYER
      if (present(default_coord)) dcoord = default_coord

      specs = parse_diag_spec(spec)
      call resolve_readable_names(specs)
      call check_diag_specs(state, specs, ierr)
      call check_passive_names(state, ierr)
      if (present(ierr)) then
         if (ierr /= OCEAN_STATUS_OK) return
      end if

      ! Canonical set, with the spec's per-diagnostic skips / overrides.
      call register_default_diags(state, dt_out=dtout, specs=specs, default_coord=dcoord)

      ! Derived-catalog additions: any spec entry that is not a canonical
      ! diagnostic and is not turned off.
      do i = 1, size(specs)
         if (specs(i)%off) cycle
         if (is_passive_name(state, trim(specs(i)%name))) cycle
         if (is_canonical_diag_name(trim(specs(i)%name))) then
            if (.not. state%diag%is_registered(trim(diag_spec_output_name(specs(i))))) then
               call global_logger%warning( &
                  "[ocean.diag] diags requested '"//trim(specs(i)%name)// &
                  "', which is a canonical diagnostic but is NOT registered — it will "// &
                  "be absent from the output. "//gate_clause(trim(specs(i)%name)))
            end if
            cycle
         end if
         op = DIAG_OP_INSTANT
         if (specs(i)%time_op /= DIAG_OP_UNSET) op = specs(i)%time_op
         dto = dtout
         if (specs(i)%dt_out > 0.0_wp .or. cadence_is_monthly(specs(i)%dt_out)) then
            dto = specs(i)%dt_out
         end if
         coord = dcoord
         if (specs(i)%coord /= DIAG_COORD_UNSET) coord = specs(i)%coord
         call register_derived(state, trim(specs(i)%name), time_op=op, dt_out=dto, coord=coord, &
                               out_name=trim(diag_spec_output_name(specs(i))), ierr=ierr)
         if (present(ierr)) then
            if (ierr /= OCEAN_STATUS_OK) return
         end if
      end do
   end subroutine apply_diag_selection

   pure function gate_clause(name) result(clause)
       !! Render `canonical_diag_gate_hint(name)` into a sentence for the "requested but not
       !! registered" warning. Phrased as a QUESTION, never a diagnosis: the hint is a
       !! hand-maintained mirror of `register_default_diags`'s gates and can drift from the true
       !! cause. An empty hint means the diagnostic is one of the four unconditional ones
       !! (SSH/u/v/KE) and SHOULD have registered, which is a bug, not a closed gate.
      character(len=*), intent(in) :: name
      character(len=96) :: clause
      character(len=64) :: hint

      hint = canonical_diag_gate_hint(name)
      if (len_trim(hint) > 0) then
         clause = "Is "//trim(hint)//" off?"
      else
         clause = "This diagnostic has no feature gate — please report this."
      end if
   end function gate_clause

   function diag_name_hint(name) result(hint)
      !! ` (did you mean 'x'?)` for the closest canonical or derived name, else empty.
      character(len=*), intent(in) :: name
      character(len=:), allocatable :: hint
      character(len=64), allocatable :: names(:)
      integer :: i, nc

      nc = canonical_diag_catalog_size()
      allocate (names(nc + derived_catalog_size()))
      do i = 1, nc
         names(i) = canonical_diag_catalog_name(i)
      end do
      do i = nc + 1, size(names)
         names(i) = derived_catalog_name(i - nc)
      end do
      hint = suggest(name, names)
   end function diag_name_hint

   ! ---------------------------------------------------------------------
   ! Fill procedures
   ! ---------------------------------------------------------------------

   ! Outer-shim + flat-impl: public fills are host-side `select type`
   ! shims that deref the multilayer slot then forward device-resident
   ! arrays to a `do concurrent` `_impl` — keeps polymorphic dispatch out
   ! of the device kernel.

   subroutine fill_h_layer(state_handle, buf)
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call copy3_impl(state%multilayer%h_layer, buf)
      end select
   end subroutine fill_h_layer

   subroutine fill_rho_layer(state_handle, buf)
       !! In-situ density per layer: a direct read of the EOS slot (the driver must have run
       !! `ocean_eos_compute` this step; not re-invoked here), NaN on every vanished layer.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_rho_layer_impl(state%multilayer%h_layer, &
                                  state%multilayer%rho_layer, buf)
      end select
   end subroutine fill_rho_layer

   pure subroutine fill_rho_layer_impl(h_layer, rho_layer, buf)
       !! `buf = rho_layer` on live layers, IEEE NaN on vanished ones.
       !!
       !! The EOS evaluates a vanished layer at the reference `T_ref`/`S_ref`, so `rho_layer` holds
       !! `rho_0` there (a filler must not perturb the PGF's density column). That is not a
       !! measurement, so it is reported as missing, as `fill_tracer_impl` does for T and S.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: h_layer(:, :, :)
      real(wp), intent(in)    :: rho_layer(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      real(wp) :: qnan
      nx = min(size(buf, 1), size(rho_layer, 1), size(h_layer, 1))
      ny = min(size(buf, 2), size(rho_layer, 2), size(h_layer, 2))
      nz = min(size(buf, 3), size(rho_layer, 3), size(h_layer, 3))
      ! Sentinel computed once on the HOST (the `fill_tracer_impl` pattern).
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         ! diagnostics report a vanished layer as NaN, not
         ! the EOS's reference-density substitution.
         if (rdb_vl_is_live(h_layer(i, j, k))) then
            buf(i, j, k) = rho_layer(i, j, k)
         else
            buf(i, j, k) = qnan
         end if
      end do
   end subroutine fill_rho_layer_impl

   subroutine fill_temperature_pt(state_handle, buf)
      !! Potential temperature theta per layer.  `cons_abs`:
      !! `pt_from_ct(SA, CT)` from the two tracers (McDougall & Barker
      !! 2011); `pot_prac`: identity copy of the temperature tracer.
      !! NaN on vanished layers (the tracer-diag convention).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it, is
      select type (state => state_handle)
      class is (ocean_state_t)
         it = state%multilayer%idx_temperature
         is = state%multilayer%idx_salinity
         if (it <= 0) then
            buf = 0.0_wp
            return
         end if
         if (state%eos%ts_convention == TS_CONS_ABS .and. is > 0) then
            call fill_temperature_pt_impl(.true., state%multilayer%h_layer, &
                                          state%multilayer%tracers(it)%c, &
                                          state%multilayer%tracers(is)%c, buf)
         else
            call fill_temperature_pt_impl(.false., state%multilayer%h_layer, &
                                          state%multilayer%tracers(it)%c, &
                                          state%multilayer%tracers(it)%c, buf)
         end if
      end select
   end subroutine fill_temperature_pt

   subroutine fill_salinity_sp(state_handle, buf)
      !! Practical salinity SP per layer.  `cons_abs`: `sp_from_sr(SA)`
      !! (Reference Salinity = Absolute Salinity, no delta-SA);
      !! `pot_prac`: identity copy of the salinity tracer.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: is
      select type (state => state_handle)
      class is (ocean_state_t)
         is = state%multilayer%idx_salinity
         if (is <= 0) then
            buf = 0.0_wp
            return
         end if
         call fill_salinity_sp_impl(state%eos%ts_convention == TS_CONS_ABS, &
                                    state%multilayer%h_layer, &
                                    state%multilayer%tracers(is)%c, buf)
      end select
   end subroutine fill_salinity_sp

   pure subroutine fill_temperature_pt_impl(cons, h_layer, c_T, c_S, buf)
      !! `buf = theta` on live layers (`cons`: from CT, SA; else a copy of
      !! T), IEEE NaN on vanished ones.
      logical, intent(in) :: cons
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: h_layer(:, :, :)
      real(wp), intent(in)    :: c_T(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(in)    :: c_S(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      real(wp) :: qnan, h
      nx = min(size(buf, 1), size(h_layer, 1))
      ny = min(size(buf, 2), size(h_layer, 2))
      nz = min(size(buf, 3), size(h_layer, 3))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(h)
         h = h_layer(i, j, k)
         ! NaN missing-data sentinel, as `fill_tracer_impl`.
         if (rdb_vl_is_live(h)) then
            if (cons) then
               buf(i, j, k) = pt_from_ct(c_S(i, j, k), &
                                         c_T(i, j, k))
            else
               buf(i, j, k) = c_T(i, j, k)
            end if
         else
            buf(i, j, k) = qnan
         end if
      end do
   end subroutine fill_temperature_pt_impl

   pure subroutine fill_salinity_sp_impl(cons, h_layer, c_S, buf)
      !! `buf = SP` on live layers (`cons`: `sp_from_sr(SA)`; else a copy
      !! of S), IEEE NaN on vanished ones.
      logical, intent(in) :: cons
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: h_layer(:, :, :)
      real(wp), intent(in)    :: c_S(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      real(wp) :: qnan, h
      nx = min(size(buf, 1), size(h_layer, 1))
      ny = min(size(buf, 2), size(h_layer, 2))
      nz = min(size(buf, 3), size(h_layer, 3))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(h)
         h = h_layer(i, j, k)
         ! NaN missing-data sentinel, as `fill_tracer_impl`.
         if (rdb_vl_is_live(h)) then
            if (cons) then
               buf(i, j, k) = sp_from_sr(c_S(i, j, k))
            else
               buf(i, j, k) = c_S(i, j, k)
            end if
         else
            buf(i, j, k) = qnan
         end if
      end do
   end subroutine fill_salinity_sp_impl

   pure subroutine copy3_impl(src, buf)
      !! Shared device copy `buf = src` with shape clipping — every
      !! direct-copy derived field routes through here.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: src(:, :, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      nx = min(size(buf, 1), size(src, 1))
      ny = min(size(buf, 2), size(src, 2))
      nz = min(size(buf, 3), size(src, 3))
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = src(i, j, k)
      end do
   end subroutine copy3_impl

   subroutine fill_vorticity_z(state_handle, buf)
       !! The model's OWN relative vorticity ζ = ∂v/∂x − ∂u/∂y, at the same C-grid corners
       !! `coriolis_adv` computes it at (circulation/area form, C1 slip factor), averaged corner ->
       !! cell centre. See `fill_vorticity_z_impl`. A centred T-point stencil would difference
       !! ocean velocity against the zero stored at land faces, a spurious no-slip-like vorticity
       !! sheet at every coast.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. state%metrics%is_init) then
            call zero3_impl(buf)
            return
         end if
         call fill_vorticity_z_impl(state%multilayer%u_face_x_layer, &
                                    state%multilayer%v_face_y_layer, &
                                    state%metrics%dyCv, &
                                    state%metrics%dxCu, &
                                    state%metrics%wet_q, &
                                    state%metrics%wet_T, &
                                    state%metrics%iareaBu, &
                                    state%coriolis_adv%no_slip, &
                                    state%multilayer%nz_ml, buf)
      end select
   end subroutine fill_vorticity_z

   pure subroutine fill_vorticity_z_impl(u_face, v_face, dyCv, dxCu, wet_q, wet_T, &
                                         iareaBu, no_slip, nz_ml, buf)
      ! assumed-shape-ok: diag fill, cadence-bounded; size() min-clips at call.
       !! Cell-centred relative vorticity that MIRRORS the dynamics' corner zeta bit-for-bit: the
       !! shared `rdb_rvc_zeta_corner` body, the circulation-form formula of
       !! `coriolis_adv_compute_tendencies` Pass 1. `no_slip=.false.` (default, free-slip) masks a
       !! land corner (`wet_q=0`) to zero; `.true.` (no-slip) gives it the `2-wet_q` image-vorticity
       !! value.
       !!
       !! The 4 corners of each T-cell are averaged with a plain `0.25*(sw+se+nw+ne)`, the same
       !! fixed-count average the dynamics uses, NOT re-weighted by `wet_q`: the C1 factor already
       !! carries the land/coast physics. A land cell (`wet_T=0`) reports `DIAG_MISSING_VALUE`.
      real(wp), intent(in)    :: u_face(:, :, :), v_face(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      ! assumed-shape-ok: diag fill — cadence-bounded (once per output frame)
      real(wp), intent(in)    :: dyCv(:, :), dxCu(:, :), wet_q(:, :), wet_T(:, :)  ! assumed-shape-ok: diag fill
      real(wp), intent(in)    :: iareaBu(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      logical, intent(in)     :: no_slip
      integer, intent(in)    :: nz_ml
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      real(wp) :: ns, z_sw, z_se, z_nw, z_ne
      call zero3_impl(buf)
      nx = min(size(buf, 1), size(wet_T, 1))
      ny = min(size(buf, 2), size(wet_T, 2))
      nz = min(size(buf, 3), nz_ml)
      ns = merge(1.0_wp, 0.0_wp, no_slip)
      ! Interior cells only (i in [2, nx-1], j in [2, ny-1]): the ±1 corner reach needs i-1/i+1
      ! and j-1/j+1 in bounds, so the outer rim stays at the zero seed.
      do concurrent(k=1:nz, j=2:ny - 1, i=2:nx - 1) &
         local(z_sw, z_se, z_nw, z_ne)
         if (wet_T(i, j) > 0.5_wp) then
            z_sw = rdb_rvc_zeta_corner(v_face(i, j, k), v_face(i - 1, j, k), &
                                       dyCv(i, j), dyCv(i - 1, j), &
                                       u_face(i, j, k), u_face(i, j - 1, k), &
                                       dxCu(i, j), dxCu(i, j - 1), &
                                       iareaBu(i, j), wet_q(i, j), ns)
            z_se = rdb_rvc_zeta_corner(v_face(i + 1, j, k), v_face(i, j, k), &
                                       dyCv(i + 1, j), dyCv(i, j), &
                                       u_face(i + 1, j, k), u_face(i + 1, j - 1, k), &
                                       dxCu(i + 1, j), dxCu(i + 1, j - 1), &
                                       iareaBu(i + 1, j), wet_q(i + 1, j), ns)
            z_nw = rdb_rvc_zeta_corner(v_face(i, j + 1, k), v_face(i - 1, j + 1, k), &
                                       dyCv(i, j + 1), dyCv(i - 1, j + 1), &
                                       u_face(i, j + 1, k), u_face(i, j, k), &
                                       dxCu(i, j + 1), dxCu(i, j), &
                                       iareaBu(i, j + 1), wet_q(i, j + 1), ns)
            z_ne = rdb_rvc_zeta_corner(v_face(i + 1, j + 1, k), v_face(i, j + 1, k), &
                                       dyCv(i + 1, j + 1), dyCv(i, j + 1), &
                                       u_face(i + 1, j + 1, k), u_face(i + 1, j, k), &
                                       dxCu(i + 1, j + 1), dxCu(i + 1, j), &
                                       iareaBu(i + 1, j + 1), wet_q(i + 1, j + 1), ns)
            buf(i, j, k) = 0.25_wp*((z_sw + z_se) + (z_nw + z_ne))
         else
            buf(i, j, k) = DIAG_MISSING_VALUE
         end if
      end do
   end subroutine fill_vorticity_z_impl

   pure subroutine zero3_impl(buf)
      !! Device-side zero of `buf` (seeds column sums / clean bail-out).
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: i, j, k, nx, ny, nz
      nx = size(buf, 1)
      ny = size(buf, 2)
      nz = size(buf, 3)
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = 0.0_wp
      end do
   end subroutine zero3_impl

   subroutine fill_ke_total(state_handle, buf)
      !! Depth-integrated kinetic energy at each cell:
      !!   KE_total(i, j) = Σ_k 0.5 · h_layer(k) · (u_c² + v_c²)
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ke_total_impl(state%multilayer%h_layer, &
                                 state%multilayer%u_face_x_layer, &
                                 state%multilayer%v_face_y_layer, buf)
      end select
   end subroutine fill_ke_total

   pure subroutine fill_ke_total_impl(h_layer, u_face, v_face, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded);
      ! face-sized arrays have nx+1/ny+1 dims; size() min-clips at call.
      real(wp), intent(in)    :: h_layer(:, :, :)
      real(wp), intent(in)    :: u_face(:, :, :), v_face(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded; face-sized dims
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      real(wp) :: uc, vc, col_ke
      nx = min(size(buf, 1), size(u_face, 1) - 1, size(v_face, 1))
      ny = min(size(buf, 2), size(u_face, 2), size(v_face, 2) - 1)
      nz = min(size(u_face, 3), size(v_face, 3), size(h_layer, 3))
      ! Per-cell column sum: outer DC over (j, i), inner serial over k.
      do concurrent(j=1:ny, i=1:nx) &
         local(uc, vc, col_ke, k)
         col_ke = 0.0_wp
         do k = 1, nz
            uc = 0.5_wp*(u_face(i, j, k) + u_face(i + 1, j, k))
            vc = 0.5_wp*(v_face(i, j, k) + v_face(i, j + 1, k))
            col_ke = col_ke + 0.5_wp*h_layer(i, j, k)*(uc*uc + vc*vc)
         end do
         buf(i, j, 1) = col_ke
      end do
   end subroutine fill_ke_total_impl

   subroutine fill_transport_x(state_handle, buf)
      !! Depth-integrated zonal transport (m²/s):
      !!   T_x(i, j) = Σ_k h_c · u_c   (cell-centre form)
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_transport_x_impl(state%multilayer%h_layer, &
                                    state%multilayer%u_face_x_layer, buf)
      end select
   end subroutine fill_transport_x

   pure subroutine fill_transport_x_impl(h_layer, u_face, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: h_layer(:, :, :), u_face(:, :, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      real(wp) :: u_c, col
      nx = min(size(buf, 1), size(u_face, 1) - 1)
      ny = min(size(buf, 2), size(u_face, 2))
      nz = min(size(u_face, 3), size(h_layer, 3))
      do concurrent(j=1:ny, i=1:nx) &
         local(u_c, col, k)
         col = 0.0_wp
         do k = 1, nz
            u_c = 0.5_wp*(u_face(i, j, k) + u_face(i + 1, j, k))
            col = col + h_layer(i, j, k)*u_c
         end do
         buf(i, j, 1) = col
      end do
   end subroutine fill_transport_x_impl

   subroutine fill_transport_y(state_handle, buf)
      !! Depth-integrated meridional transport (m²/s) — mirror of x.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_transport_y_impl(state%multilayer%h_layer, &
                                    state%multilayer%v_face_y_layer, buf)
      end select
   end subroutine fill_transport_y

   pure subroutine fill_transport_y_impl(h_layer, v_face, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: h_layer(:, :, :), v_face(:, :, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      real(wp) :: v_c, col
      nx = min(size(buf, 1), size(v_face, 1))
      ny = min(size(buf, 2), size(v_face, 2) - 1)
      nz = min(size(v_face, 3), size(h_layer, 3))
      do concurrent(j=1:ny, i=1:nx) &
         local(v_c, col, k)
         col = 0.0_wp
         do k = 1, nz
            v_c = 0.5_wp*(v_face(i, j, k) + v_face(i, j + 1, k))
            col = col + h_layer(i, j, k)*v_c
         end do
         buf(i, j, 1) = col
      end do
   end subroutine fill_transport_y_impl

   subroutine fill_umo(state_handle, buf)
       !! 3-D layer mass transport through the zonal (u) face, kg/s: MOM6/CMOR `umo`. Reads
       !! `ms%mass_flux_x_layer`, the SAME per-layer volume flux (`u · h_face · dy_cu`, m^3/s)
       !! continuity differences to advance `h_layer` (cf. `transport_x`, which averages the two
       !! bounding faces onto the T-cell for a depth-integrated VELOCITY diagnostic).
       !! `umo = rho_0 · mass_flux_x_layer` (Boussinesq). A STAGE flux: `mass_flux_x_layer` is
       !! overwritten by every `rdb_continuity` call, so this reports whatever the LAST continuity
       !! call of the step left there, not a time-mean. It holds the mixed-layer eddy transport
       !! (`mle_fold_x`), not the Gent-McWilliams one (`fill_uhgm`). See
       !! `fill_mass_transport_x_impl` for the face/T-cell index convention (and the dropped eastmost
       !! boundary face).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_mass_transport_x_impl(state%multilayer%mass_flux_x_layer, &
                                         state%eos%rho0, buf)
      end select
   end subroutine fill_umo

   pure subroutine fill_mass_transport_x_impl(mass_flux_x, rho0, buf)
       !! `buf(i,j,k) = rho0 * mass_flux_x(i,j,k)`: the WEST-face mass transport of T-cell (i,j,k)
       !! (face index `i` is the west face of T-cell `i`, `i+1` the east face, as in
       !! `fill_ke_total_impl`/`fill_transport_x_impl`), reported AS-IS, not averaged (MOM6's `umo`
       !! is a face quantity). The eastmost face (`i = nx+1`) has no T-cell slot in an
       !! (nx,ny,nz)-shaped buffer and is dropped, as for `u`/`KE`.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: mass_flux_x(:, :, :)
      real(wp), intent(in)    :: rho0
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      nx = min(size(buf, 1), size(mass_flux_x, 1) - 1)
      ny = min(size(buf, 2), size(mass_flux_x, 2))
      nz = min(size(buf, 3), size(mass_flux_x, 3))
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = rho0*mass_flux_x(i, j, k)
      end do
   end subroutine fill_mass_transport_x_impl

   subroutine fill_vmo(state_handle, buf)
       !! 3-D layer mass transport through the meridional (v) face, kg/s: MOM6/CMOR `vmo`. Mirror
       !! of `fill_umo`: reads `ms%mass_flux_y_layer`, a STAGE flux (whatever the last
       !! `rdb_continuity` call of the step left there), with the northmost boundary face dropped.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_mass_transport_y_impl(state%multilayer%mass_flux_y_layer, &
                                         state%eos%rho0, buf)
      end select
   end subroutine fill_vmo

   pure subroutine fill_mass_transport_y_impl(mass_flux_y, rho0, buf)
      !! `buf(i,j,k) = rho0 * mass_flux_y(i,j,k)` — SOUTH-face mass
      !! transport of T-cell (i,j,k); mirror of `fill_mass_transport_x_impl`.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: mass_flux_y(:, :, :)
      real(wp), intent(in)    :: rho0
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      nx = min(size(buf, 1), size(mass_flux_y, 1))
      ny = min(size(buf, 2), size(mass_flux_y, 2) - 1)
      nz = min(size(buf, 3), size(mass_flux_y, 3))
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = rho0*mass_flux_y(i, j, k)
      end do
   end subroutine fill_mass_transport_y_impl

   subroutine fill_uhgm(state_handle, buf)
      !! Gent-McWilliams bolus mass transport per layer through the zonal (u) face, kg/s: MOM6
      !! `uhGM`. `rho_0 * gm%uhD`, on the faces of `umo` (`fill_mass_transport_x_impl`).
      !!
      !! `gm%uhD` is the transport that moved `h_layer`: `continuity_gm_apply` closes the edges in
      !! place, runs once per outer step at any `dt_therm_ratio` / `dt_tracer_advect_ratio`, and
      !! nothing writes `uhD` after it. Not part of `umo`: total transport = `umo + uhGM`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. allocated(state%gm%uhD)) return
         call fill_mass_transport_x_impl(state%gm%uhD, state%eos%rho0, buf)
      end select
   end subroutine fill_uhgm

   subroutine fill_vhgm(state_handle, buf)
      !! Gent-McWilliams bolus mass transport per layer through the meridional (v) face, kg/s: MOM6
      !! `vhGM`. Mirror of `fill_uhgm`: total transport = `vmo + vhGM`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. allocated(state%gm%vhD)) return
         call fill_mass_transport_y_impl(state%gm%vhD, state%eos%rho0, buf)
      end select
   end subroutine fill_vhgm

   subroutine fill_tauuo(state_handle, buf)
       !! Applied zonal wind stress on the u face (N/m^2): MOM6/CMOR `tauuo`. Direct read of
       !! `surface_stress%tau_x`, the stress the momentum solve applies (so it reflects
       !! `[ocean.vdiff] implicit_stress` / cover masking upstream).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_tau_x_impl(state%surface_stress%tau_x, buf)
      end select
   end subroutine fill_tauuo

   pure subroutine fill_tau_x_impl(tau_x, buf)
      !! `buf(i,j,1) = tau_x(i,j)` — WEST-face stress of T-cell (i,j),
      !! same face/T-cell index convention as `fill_mass_transport_x_impl`.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: tau_x(:, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      nx = min(size(buf, 1), size(tau_x, 1) - 1)
      ny = min(size(buf, 2), size(tau_x, 2))
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = tau_x(i, j)
      end do
   end subroutine fill_tau_x_impl

   subroutine fill_tauvo(state_handle, buf)
      !! Applied meridional wind stress on the v face (N/m^2) — MOM6/CMOR
      !! `tauvo`. Mirror of `fill_tauuo`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_tau_y_impl(state%surface_stress%tau_y, buf)
      end select
   end subroutine fill_tauvo

   pure subroutine fill_tau_y_impl(tau_y, buf)
      !! `buf(i,j,1) = tau_y(i,j)` — SOUTH-face stress of T-cell (i,j).
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: tau_y(:, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      nx = min(size(buf, 1), size(tau_y, 1))
      ny = min(size(buf, 2), size(tau_y, 2) - 1)
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = tau_y(i, j)
      end do
   end subroutine fill_tau_y_impl

   subroutine fill_flux_slot(state_handle, slot, buf)
      !! `buf(:, :, 1) = surface_flux%diag_flux(:, :, slot)`. Land is NaN there already.
      class(*), intent(in) :: state_handle
      integer, intent(in) :: slot
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_flux_slot_impl(size(state%surface_flux%diag_flux, 1), size(state%surface_flux%diag_flux, 2), &
                                  size(state%surface_flux%diag_flux, 3), slot, state%surface_flux%diag_flux, buf)
      end select
   end subroutine fill_flux_slot

   pure subroutine fill_flux_slot_impl(nx, ny, nslot, slot, flux, buf)
      integer, intent(in) :: nx, ny, nslot, slot
      real(wp), intent(in) :: flux(nx, ny, nslot)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = flux(i, j, slot)
      end do
   end subroutine fill_flux_slot_impl

   subroutine fill_hfds(state_handle, buf)
      !! `hfds`, slot `SFD_HEAT`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_HEAT, buf)
   end subroutine fill_hfds

   subroutine fill_hfsifrazil(state_handle, buf)
      !! `hfsifrazil`, slot `SFD_FRAZIL`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_FRAZIL, buf)
   end subroutine fill_hfsifrazil

   subroutine fill_heat_restore(state_handle, buf)
      !! `heat_restore`, slot `SFD_HEAT_RESTORE`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_HEAT_RESTORE, buf)
   end subroutine fill_heat_restore

   subroutine fill_salt_flux(state_handle, buf)
      !! `salt_flux`, slot `SFD_SALT`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_SALT, buf)
   end subroutine fill_salt_flux

   subroutine fill_salt_flux_added(state_handle, buf)
      !! `salt_flux_added`, slot `SFD_SALT_RESTORE`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_SALT_RESTORE, buf)
   end subroutine fill_salt_flux_added

   subroutine fill_rsntds(state_handle, buf)
      !! `rsntds`, slot `SFD_SW`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_SW, buf)
   end subroutine fill_rsntds

   subroutine fill_rlntds(state_handle, buf)
      !! `rlntds`, slot `SFD_LW`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_LW, buf)
   end subroutine fill_rlntds

   subroutine fill_hflso(state_handle, buf)
      !! `hflso`, slot `SFD_LATENT`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_LATENT, buf)
   end subroutine fill_hflso

   subroutine fill_hfsso(state_handle, buf)
      !! `hfsso`, slot `SFD_SENSIBLE`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_SENSIBLE, buf)
   end subroutine fill_hfsso

   subroutine fill_hfsnthermds(state_handle, buf)
      !! `hfsnthermds`, slot `SFD_FUSION_SNOW`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_FUSION_SNOW, buf)
   end subroutine fill_hfsnthermds

   subroutine fill_hfibthermds(state_handle, buf)
      !! `hfibthermds`, slot `SFD_FUSION_RUNOFF`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_FUSION_RUNOFF, buf)
   end subroutine fill_hfibthermds

   subroutine fill_seaice_melt_heat(state_handle, buf)
      !! `seaice_melt_heat`, slot `SFD_ICE_HEAT`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_ICE_HEAT, buf)
   end subroutine fill_seaice_melt_heat

   subroutine fill_heat_added(state_handle, buf)
      !! `heat_added`, slot `SFD_HEAT_ADDED`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_HEAT_ADDED, buf)
   end subroutine fill_heat_added

   subroutine fill_salt_flux_ice(state_handle, buf)
      !! `salt_flux_ice`, slot `SFD_ICE_SALT`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_flux_slot(state_handle, SFD_ICE_SALT, buf)
   end subroutine fill_salt_flux_ice

   subroutine fill_kd_interface(state_handle, buf)
       !! Total diapycnal diffusivity applied to temperature (m^2/s): MOM6/CMOR `difvho`. Direct
       !! read of `vmix%kt`, the post-`vmix_assemble` field every interior + boundary-layer closure
       !! contributes into and `vdiff_apply_tracers` consumes as `kt_source` (cf. `Kd_EPBL` /
       !! `Kd_KSHEAR`, the single-closure diagnostics). `kt` is interface-shaped (nx,ny,nz+1);
       !! `copy3_impl`'s shape-min clips to the first `nz` interfaces (the "drop the zero surface
       !! interface" convention of `fill_kd_epbl_impl`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call copy3_impl(state%vmix%kt, buf)
      end select
   end subroutine fill_kd_interface

   subroutine fill_mld_density(state_handle, buf)
      !! Mixed-layer depth via the de Boyer Montégut threshold.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: nz_ml
      select type (state => state_handle)
      class is (ocean_state_t)
         nz_ml = state%multilayer%nz_ml
         if (nz_ml < 1) then
            call zero3_impl(buf)
            return
         end if
         call fill_mld_density_impl(state%multilayer%h_layer, &
                                    state%multilayer%rho_layer, &
                                    state%multilayer%k_top, &
                                    nz_ml, buf)
      end select
      if (.false.) buf(1, 1, 1) = GRAVITY  ! keep GRAVITY import live
   end subroutine fill_mld_density

   pure subroutine fill_mld_density_impl(h_layer, rho_layer, k_top, nz_ml, buf)
       !! Per-column scan from the first LIVE layer (`k_top`, which is `nz_ml` unless a rigid top
       !! has vanished the layers above it) toward the bed; the first layer whose ρ exceeds
       !! (surface ρ + MLD_DENSITY_THRESHOLD) marks the MLD as the cumulative h-sum above it. No
       !! crossing → MLD = full column depth. Threshold met at the surface itself → MLD = 0.
       !!
       !! A vanished layer cannot mark the crossing: its `rho_layer` is the EOS's reference-density
       !! substitution (`rho_0`), which a filler bed layer would otherwise read as a pycnocline.
       !! Its (sub-`H_VANISHED`) thickness still counts toward the depth.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: h_layer(:, :, :), rho_layer(:, :, :)
      integer, intent(in)    :: k_top(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer, intent(in)    :: nz_ml
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, kt, nx, ny
      real(wp) :: rho_surf, d_acc, mld
      logical :: crossed
      nx = min(size(buf, 1), size(rho_layer, 1))
      ny = min(size(buf, 2), size(rho_layer, 2))
      do concurrent(j=1:ny, i=1:nx) &
         local(rho_surf, d_acc, mld, crossed, k, kt)
         kt = k_top(i, j)
         rho_surf = rho_layer(i, j, kt)
         d_acc = 0.0_wp
         mld = 0.0_wp
         crossed = .false.
         do k = kt, 1, -1
            if (rdb_vl_is_live(h_layer(i, j, k)) .and. &
                rho_layer(i, j, k) - rho_surf >= MLD_DENSITY_THRESHOLD) then
               mld = d_acc
               crossed = .true.
               exit
            end if
            d_acc = d_acc + h_layer(i, j, k)
         end do
         if (.not. crossed) mld = d_acc
         buf(i, j, 1) = mld
      end do
   end subroutine fill_mld_density_impl

   subroutine fill_ice_speed(state_handle, buf)
      !! Sea-ice drift speed |u_ice| at T-centres (m/s) — C-face pairs
      !! averaged to centre, 2-D twin of the ocean `fill_ke` stencil.
      !! Ice off / not init ⇒ zeros (never registered by default; opt-in
      !! via `[ocean.diag] diags`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. state%ice%is_init) then
            call zero3_impl(buf)
            return
         end if
         call fill_ice_speed_impl(state%ice%u_ice, state%ice%v_ice, buf)
      end select
   end subroutine fill_ice_speed

   pure subroutine fill_ice_speed_impl(u_ice, v_ice, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded);
      ! face-sized u_ice/v_ice have nx+1/ny+1 dims; size() min-clips at call.
      real(wp), intent(in)    :: u_ice(:, :), v_ice(:, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      real(wp) :: uc, vc
      nx = min(size(buf, 1), size(u_ice, 1) - 1, size(v_ice, 1))
      ny = min(size(buf, 2), size(u_ice, 2), size(v_ice, 2) - 1)
      do concurrent(j=1:ny, i=1:nx) local(uc, vc)
         uc = 0.5_wp*(u_ice(i, j) + u_ice(i + 1, j))
         vc = 0.5_wp*(v_ice(i, j) + v_ice(i, j + 1))
         buf(i, j, 1) = sqrt(uc*uc + vc*vc)
      end do
   end subroutine fill_ice_speed_impl

   subroutine fill_ice_u(state_handle, buf)
      !! Eastward sea-ice velocity at T-centres (m/s) — u-face pair
      !! averaged to centre, 2-D twin of `fill_u_centre`.  Ice off / not
      !! init ⇒ zeros.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. state%ice%is_init) then
            call zero3_impl(buf)
            return
         end if
         call fill_ice_u_impl(state%ice%u_ice, buf)
      end select
   end subroutine fill_ice_u

   pure subroutine fill_ice_u_impl(u_ice, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded);
      ! face-sized u_ice(:,:) has nx+1 first dim, incompatible with cell-sized buf.
      real(wp), intent(in)    :: u_ice(:, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      nx = min(size(buf, 1), size(u_ice, 1) - 1)
      ny = min(size(buf, 2), size(u_ice, 2))
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = 0.5_wp*(u_ice(i, j) + u_ice(i + 1, j))
      end do
   end subroutine fill_ice_u_impl

   subroutine fill_ice_v(state_handle, buf)
      !! Northward sea-ice velocity at T-centres (m/s) — v-face pair
      !! averaged to centre, 2-D twin of `fill_v_centre`.  Ice off / not
      !! init ⇒ zeros.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. state%ice%is_init) then
            call zero3_impl(buf)
            return
         end if
         call fill_ice_v_impl(state%ice%v_ice, buf)
      end select
   end subroutine fill_ice_v

   ! ---------------------------------------------------------------------
   ! Ice-shelf cavity: eleven melt-interface fields and two geometry fields
   ! ---------------------------------------------------------------------
   !
   ! MISSING OUTSIDE THE CAVITY: melt is IEEE NaN where the column was not solved (`_FillValue`), so
   ! means cover the cavity only. Zero would be wrong: zero melt is a legal answer.
   ! THE MASK IS `cavity_flux%active`, not `cover_frac`: a covered column the kernel skipped reads
   ! missing. NOTHING IS RE-DERIVED: `exch_vel_t`/`exch_vel_s` come off the slot, and `tfreeze_ib`
   ! uses the liquidus handle the solve used (`cavity_liquidus_eos`). Every T and S is in the
   ! model convention (CT/SA under `cons_abs`), like `temperature`/`salinity`.

   pure subroutine cavity_mask_impl(src, active, buf)
       !! Copy a 2-D cavity field into the diag buffer, writing IEEE NaN wherever the column was not
       !! solved. Every cavity fill that is a plain read of a slot array routes through here.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: src(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(in)    :: active(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      real(wp) :: qnan
      nx = min(size(buf, 1), size(src, 1), size(active, 1))
      ny = min(size(buf, 2), size(src, 2), size(active, 2))
      ! Sentinel computed once on the HOST before the device loop —
      ! `ieee_value` is a host intrinsic (the `fill_tracer_impl` pattern).
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:ny, i=1:nx)
         if (active(i, j) > 0.5_wp) then
            buf(i, j, 1) = src(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cavity_mask_impl

   pure function melt_m_per_yr_factor() result(f)
       !! The ISOMIP+ melt-rate conversion, `kg m-2 s-1` → `m yr-1` of ice-equivalent freshwater:
       !! `f = SECONDS_PER_YEAR / rho_fw` (Asay-Davis et al. 2016, *GMD* **9**, 2471–2497 §3.3).
       !! With `rho_fw = 1000 kg/m^3` and a 365-day year, `f = 31 536 m yr-1 per kg m-2 s-1`, i.e.
       !! a melt flux of 1e-3 kg/m^2/s is 31.536 m/yr. A function (not a parameter) so a test can
       !! assert the CONVERSION.
      real(wp) :: f
      f = SECONDS_PER_YEAR/RHO_FRESHWATER_ISOMIP
   end function melt_m_per_yr_factor

   subroutine fill_melt(state_handle, buf)
      !! Basal melt mass flux (kg m-2 s-1), **positive = melting**.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_mask_impl(state%cavity_flux%melt, state%cavity_flux%active, buf)
      end select
   end subroutine fill_melt

   subroutine fill_melt_m_per_yr(state_handle, buf)
      !! Basal melt rate in the ISOMIP+ reporting unit (m yr-1 of
      !! ice-equivalent freshwater) — see `melt_m_per_yr_factor`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_scale_impl(state%cavity_flux%melt, state%cavity_flux%active, &
                                melt_m_per_yr_factor(), buf)
      end select
   end subroutine fill_melt_m_per_yr

   pure subroutine cavity_scale_impl(src, active, scale, buf)
      !! `cavity_mask_impl` with a constant multiplier folded in.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: src(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(in)    :: active(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(in)    :: scale
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      real(wp) :: qnan
      nx = min(size(buf, 1), size(src, 1), size(active, 1))
      ny = min(size(buf, 2), size(src, 2), size(active, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:ny, i=1:nx)
         if (active(i, j) > 0.5_wp) then
            buf(i, j, 1) = scale*src(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cavity_scale_impl

   subroutine fill_thermal_driving(state_handle, buf)
       !! `T* = T_far − T_f(S_far, p_top)` (degC): the far-field temperature above the IN-SITU
       !! freezing point at the interface pressure. Positive drives melting; the melt rate is
       !! roughly linear in it. A CT difference under `cons_abs`: same sign as the theta
       !! difference the solver uses, but larger in fresh water and smaller in salty water: by about
       !! 0.06% at SP 34.5, 0.3% at 36, 0.6% at 30, 2.2% at 20 and 4.8% at 5.
      use rdb_ocean_cavity_melt, only: cavity_liquidus_eos
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call thermal_driving_impl(state%cavity_flux%t_far, state%cavity_flux%s_far, &
                                   state%multilayer%p_top, state%cavity_flux%active, &
                                   cavity_liquidus_eos(state%eos), buf)
      end select
   end subroutine fill_thermal_driving

   pure subroutine thermal_driving_impl(t_far, s_far, p_top, active, eos, buf)
       !! `T_far − T_f(S_far, p_top)`. The liquidus comes off the SAME `eos_t` handle the solve
       !! used, never a local copy of the coefficients (the two sets differ by ~0.03 degC, enough
       !! to flip the sign). Under `cons_abs` it is evaluated at SP and returned as CT.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      use rdb_eos, only: eos_t, eos_freezing_point
      real(wp), intent(in)    :: t_far(:, :), s_far(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(in)    :: p_top(:, :), active(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      type(eos_t), intent(in) :: eos
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      logical :: cons
      real(wp) :: qnan
      cons = eos%ts_convention == TS_CONS_ABS
      nx = min(size(buf, 1), size(t_far, 1), size(p_top, 1), size(active, 1))
      ny = min(size(buf, 2), size(t_far, 2), size(p_top, 2), size(active, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:ny, i=1:nx)
         if (active(i, j) > 0.5_wp) then
            if (cons) then
               buf(i, j, 1) = t_far(i, j) - &
                              ct_from_pt(s_far(i, j), &
                                         eos_freezing_point(eos, sp_from_sr(s_far(i, j)), p_top(i, j)))
            else
               buf(i, j, 1) = t_far(i, j) - eos_freezing_point(eos, s_far(i, j), p_top(i, j))
            end if
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine thermal_driving_impl

   subroutine fill_tfreeze_ib(state_handle, buf)
       !! `T_f(S_far, p_top)` (degC): the in-situ freezing point of the FAR FIELD at the ice base.
       !! Distinct from `tbdry`, the freezing point of the INTERFACE salinity `S_b`; their
       !! difference is the three-equation correction. On the melt solver's liquidus, as CT under
       !! `cons_abs`.
      use rdb_ocean_cavity_melt, only: cavity_liquidus_eos
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call tfreeze_ib_impl(state%cavity_flux%s_far, state%multilayer%p_top, &
                              state%cavity_flux%active, cavity_liquidus_eos(state%eos), buf)
      end select
   end subroutine fill_tfreeze_ib

   pure subroutine tfreeze_ib_impl(s_far, p_top, active, eos, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      use rdb_eos, only: eos_t, eos_freezing_point
      real(wp), intent(in)    :: s_far(:, :), p_top(:, :), active(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      type(eos_t), intent(in) :: eos
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      logical :: cons
      real(wp) :: qnan
      cons = eos%ts_convention == TS_CONS_ABS
      nx = min(size(buf, 1), size(s_far, 1), size(p_top, 1), size(active, 1))
      ny = min(size(buf, 2), size(s_far, 2), size(p_top, 2), size(active, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:ny, i=1:nx)
         if (active(i, j) > 0.5_wp) then
            if (cons) then
               buf(i, j, 1) = ct_from_pt(s_far(i, j), &
                                         eos_freezing_point(eos, sp_from_sr(s_far(i, j)), p_top(i, j)))
            else
               buf(i, j, 1) = eos_freezing_point(eos, s_far(i, j), p_top(i, j))
            end if
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine tfreeze_ib_impl

   subroutine fill_haline_driving(state_handle, buf)
      !! `S* = S_far − S_b` (g/kg) — the salinity contrast the haline
      !! exchange acts on.  Positive under melting (meltwater freshens
      !! the interface).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_diff_impl(state%cavity_flux%s_far, state%cavity_flux%s_b, &
                               state%cavity_flux%active, buf)
      end select
   end subroutine fill_haline_driving

   pure subroutine cavity_diff_impl(a, b, active, buf)
      !! `a - b` with the cavity missing-value convention.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: a(:, :), b(:, :), active(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      real(wp) :: qnan
      nx = min(size(buf, 1), size(a, 1), size(b, 1), size(active, 1))
      ny = min(size(buf, 2), size(a, 2), size(b, 2), size(active, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:ny, i=1:nx)
         if (active(i, j) > 0.5_wp) then
            buf(i, j, 1) = a(i, j) - b(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cavity_diff_impl

   subroutine fill_tbdry(state_handle, buf)
      !! Interface temperature `T_b` (degC) — on the liquidus at `S_b`; CT under `cons_abs`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_mask_impl(state%cavity_flux%t_b, state%cavity_flux%active, buf)
      end select
   end subroutine fill_tbdry

   subroutine fill_sbdry(state_handle, buf)
      !! Interface salinity `S_b` (g/kg); SA under `cons_abs`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_mask_impl(state%cavity_flux%s_b, state%cavity_flux%active, buf)
      end select
   end subroutine fill_sbdry

   subroutine fill_exch_vel_t(state_handle, buf)
      !! Thermal exchange velocity `gamma_T` (m/s) the solve CONVERGED
      !! on — not `Gamma_T·u*` re-derived here.  Under `hj99`/`yung25`
      !! the two differ by the stratification suppression.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_mask_impl(state%cavity_flux%gamma_t, state%cavity_flux%active, buf)
      end select
   end subroutine fill_exch_vel_t

   subroutine fill_exch_vel_s(state_handle, buf)
      !! Haline exchange velocity `gamma_S` (m/s) — see `fill_exch_vel_t`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_mask_impl(state%cavity_flux%gamma_s, state%cavity_flux%active, buf)
      end select
   end subroutine fill_exch_vel_s

   subroutine fill_ustar_shelf(state_handle, buf)
      !! Melt friction velocity `u*` (m/s), `max(sqrt(C_d(u²+v²+u_tide²)),
      !! u*_min)`.  This is the MELT law's `u*` and nothing else: it
      !! drives no momentum drag, and KPP/EPBL do not read it.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_mask_impl(state%cavity_flux%ustar, state%cavity_flux%active, buf)
      end select
   end subroutine fill_ustar_shelf

   subroutine fill_cavity_melt_status(state_handle, buf)
       !! Per-column `CAVITY_MELT_*` status code, as a real. `0` is OK; anything else is a column
       !! that took the kernel's documented zero-melt safe state (the console warning says how
       !! many). Masked like the rest.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_status_impl(state%cavity_flux%status, state%cavity_flux%active, buf)
      end select
   end subroutine fill_cavity_melt_status

   pure subroutine cavity_status_impl(status, active, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      integer, intent(in)     :: status(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(in)    :: active(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      real(wp) :: qnan
      nx = min(size(buf, 1), size(status, 1), size(active, 1))
      ny = min(size(buf, 2), size(status, 2), size(active, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:ny, i=1:nx)
         if (active(i, j) > 0.5_wp) then
            buf(i, j, 1) = real(status(i, j), wp)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cavity_status_impl

   subroutine fill_z_draft(state_handle, buf)
       !! Ice-shelf draft (m, POSITIVE DOWN from the geoid): geometry, so it needs only
       !! `[ocean.cavity_dyn]` and is masked by `cover_frac` rather than the melt slot's `active`.
       !! Beyond the calving front there is no draft (missing data, not zero).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cavity_mask_impl(state%metrics%z_draft, state%metrics%cover_frac, buf)
      end select
   end subroutine fill_z_draft

   subroutine fill_water_column(state_handle, buf)
       !! Water-column thickness under the shelf, `D = bt_H_ref + bt_eta` (m), the expression every
       !! consumer of the column depth uses (the cavity datum is `bt_H_ref = b − z_draft`). Masked
       !! by `cover_frac` so a domain mean is the mean cavity thickness.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call water_column_impl(state%dyn%bt_work%bt_H_ref, state%dyn%bt_work%bt_eta, &
                                state%metrics%cover_frac, buf)
      end select
   end subroutine fill_water_column

   pure subroutine water_column_impl(bt_H_ref, bt_eta, cover, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: bt_H_ref(:, :), bt_eta(:, :), cover(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      real(wp) :: qnan
      nx = min(size(buf, 1), size(bt_H_ref, 1), size(bt_eta, 1), size(cover, 1))
      ny = min(size(buf, 2), size(bt_H_ref, 2), size(bt_eta, 2), size(cover, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:ny, i=1:nx)
         if (cover(i, j) > 0.5_wp) then
            buf(i, j, 1) = bt_H_ref(i, j) + bt_eta(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine water_column_impl

   pure subroutine fill_ice_v_impl(v_ice, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded);
      ! face-sized v_ice(:,:) has ny+1 second dim, incompatible with cell-sized buf.
      real(wp), intent(in)    :: v_ice(:, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      nx = min(size(buf, 1), size(v_ice, 1))
      ny = min(size(buf, 2), size(v_ice, 2) - 1)
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = 0.5_wp*(v_ice(i, j) + v_ice(i, j + 1))
      end do
   end subroutine fill_ice_v_impl

#include "rdb_vanished_layer.inc"
#include "rdb_rel_vort_corner.inc"

end module rdb_ocean_diag_derived
