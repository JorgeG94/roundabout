!! Default fill routines for the ocean diagnostics registry.
module rdb_ocean_diag_fills
    !! Per-variable fill procedures the diag manager invokes on cadence-fire; the bridge between
    !! the manager and `ocean_state_t`. Each fill `select type`-casts the `class(*)` state handle
    !! back to `ocean_state_t` and populates a pre-allocated buffer. Face-staggered fields
    !! (u_face_x, v_face_y) are averaged to cell centres so every default variable is
    !! `(nx, ny, nz)`.
   !! Defaults: SSH (m), temperature (°C), salinity (PSU), u/v_centre (m/s),
   !! ke (m²/s²); conditionally ice_conc (1) / ice_thick (m) when
   !! `[ocean.ice] enable`; conditionally the ten `atm_*` prescribed-
   !! forcing passthroughs (tas/huss/uas/vas/psl/rlds/rsds/prra/prsn/cosz)
   !! when `[ocean.atm_forcing] enable`.
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: wp, H_VANISHED, REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4
#else
   use rdb_constants, only: wp, WS_LANES, H_VANISHED, &
                            REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4
#endif
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use rdb_eos, only: eos_t, eos_density_point, TS_CONS_ABS
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity
   use rdb_ocean_diag, only: ocean_diag_t, DIAG_OP_INSTANT, DIAG_OP_MEAN, &
                             DIAG_OP_MAX, DIAG_OP_MIN, DIAG_OP_UNSET, &
                             diag_spec_t, diag_spec_output_name, diag_remap_proc, diag_fill_proc, &
                             DIAG_VGRID_LAYER, DIAG_VGRID_Z_FIXED, &
                             DIAG_VGRID_SIGMA, DIAG_VGRID_ZSTAR, &
                             DIAG_VGRID_DENSITY, DIAG_COORD_UNSET, &
                             DIAG_MISSING_VALUE, cadence_is_monthly
   use rdb_ocean_kappa_shear, only: KC_CALLS, KC_ACTIVE, KC_ITERS_SUM, KC_ITERS_MAX, KC_SUB_SUM, KC_TRIALS, &
                                    KC_CAP_INNER, KC_CAP_SUB, KC_RIMIN, KC_NSRC, KC_NWEAK
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ocean_surface_flux_diag, only: surface_flux_diag_water_plane, SFW_EVAP, SFW_LPREC, SFW_FPREC
   use rdb_ocean_vcoord, only: invert_density_targets_l, density_edge, density_limit_edges, &
                               density_newton_xi, DENSITY_MATCH_TOL
#ifdef LFORTRAN_PASSING
   use rdb_remap_column, only: remap_column_l
#else
   use rdb_remap_column, only: remap_column_l, REMAP_NSLOT
#endif
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_array_utils, only: ws_balanced_nwork
   use rdb_column_pool, only: col_pool, column_pool_ensure, column_pool_reserve
   use rdb_field_pool, only: fld_pool, field_pool_acquire, field_pool_release
   use rdb_ice_column, only: ICE_RHO_ICE
   use rdb_ice_frazil_suspended, only: frazil_supercooling, frazil_inventory, frazil_surfacing
   use rdb_ocean_diag_ice_cice, only: cice_fill, cice_scheme_active, CD_CONGEL, CD_FRAZIL, CD_SNOICE, &
                                      CD_MELTT, CD_MELTB, CD_MELTL, CD_DVIDTT, CD_DVIDTD, CD_DAIDTT, &
                                      CD_DAIDTD, CD_TSFC, CD_FSWABS, CD_FLWUP, CD_FSENS, CD_FLAT, &
                                CD_FHOCN, CD_FSWTHRU, CD_FRESH, CD_FSALT, CD_EVAP, CD_ALBSNI, CD_EVAPI, CD_EVAPS, CD_MELTS, CD_FSWDN
   use rdb_ocean_diag_ice_fast, only: fast_fill, FD_IND, FD_HOLD, FD_HI, FD_MAP, FD_OPEN, FD_TAUX, FD_TAUY, FD_PROD
   use rdb_ocean_pseudo_salt, only: ocean_pseudo_salt_deviation
   use rdb_wombatlite_diags, only: N_WL_DIAG, WL_NDG, WL_DIAG_NAME, WL_DIAG_UNITS, WL_DIAG_LONG, WL_DIAG_NEEDS, &
                                   WL_DIAG_SLAB, WL_DIAG_NDIM, WL_NEEDS_SINKING, WL_NEEDS_GAS, &
                               WLD_NPP3D, WLD_ZSP3D, WLD_PHY_MU, WLD_PCHL_MU, WLD_PHYGROW, WLD_PHYMORL, WLD_PHYMORQ, WLD_PHY_LPAR, &
                              WLD_PHY_LNIT, WLD_PHY_LFER, WLD_PHY_DFEUPT, WLD_ZOOEPS, WLD_ZOOGRAZPHY, WLD_ZOOGRAZDET, WLD_DETREMI, &
                                   WLD_PIC2POC, WLD_FESOURCES, WLD_FESINKS, WLD_HTOTAL, WLD_OMEGA_CAL, WLD_OMEGA_ARA, WLD_RADBIO, &
                                   WLD_DET_VMOVE, WLD_CACO3_VMOVE, WLD_PCO2, WLD_DIC_STF, WLD_O2_STF, WLD_DIC_CSURF, WLD_ZEUPHOT, &
                                   WLD_DET_SEDIMENT, WLD_DETFE_SEDIMENT, WLD_CACO3_SEDIMENT
   use rdb_wombatlite_types, only: WL_NTRACER, WL_NAME, WL_LONG_NAME, WL_UNITS, &
                                   WL_NO3, WL_PHY, WL_PHYFE, WL_O2, WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, &
                                   WL_CACO3, WL_DIC, WL_ALK, WL_FE, WL_PCHL
   implicit none

#ifdef LFORTRAN_PASSING
   integer, parameter :: REMAP_NSLOT = 17
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape
      !! dummy bound inside a PURE call becomes an impure getter): `rdb_remap_column :: REMAP_NSLOT`.
   integer, parameter :: WS_LANES = 1
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape
      !! dummy bound inside a PURE call becomes an impure getter): `rdb_constants :: WS_LANES` on a CPU build.
#endif
   private

   public :: fill_ssh, fill_temperature, fill_salinity
   public :: fill_age, fill_wombatlite_diag
   public :: fill_pseudo_salt, fill_pseudo_salt_diff
   public :: fill_u_centre, fill_v_centre, fill_ke
   public :: fill_mld_epbl, fill_kd_epbl, fill_sst, fill_sss
   public :: fill_kd_kshear
   public :: fill_kd_tidal
   public :: fill_ice_conc, fill_ice_thick
   public :: fill_ice_hs, fill_ice_tsfc, fill_ice_congel, fill_ice_frazil
   public :: fill_ice_snoice, fill_ice_meltt, fill_ice_meltb, fill_ice_meltl
   public :: fill_ice_dvidtt
   public :: fill_ice_dvidtd, fill_ice_daidtt, fill_ice_daidtd, fill_ice_fswabs, fill_ice_fswthru
   public :: fill_ice_albsni, fill_ice_flwup, fill_ice_fsens, fill_ice_flat, fill_ice_fhocn
   public :: fill_ice_fresh, fill_ice_fsalt, fill_ice_evap, fill_ice_evapi, fill_ice_evaps, fill_ice_melts, fill_ice_fswdn
   public :: fill_atm_tas, fill_atm_huss, fill_atm_uas, fill_atm_vas, fill_atm_psl
   public :: fill_atm_rlds, fill_atm_rsds, fill_atm_prra, fill_atm_prsn, fill_atm_cosz
   public :: fill_fw_net, fill_fw_evap, fill_fw_lprec, fill_fw_fprec, fill_fw_passdown
   public :: remap_layer_to_z, fold_group_to_z
   public :: remap_layer_to_sigma, remap_layer_to_zstar
   public :: remap_layer_to_density
   public :: remap_layer_to_density_u, remap_layer_to_density_v
   public :: set_diag_col_nwork, diag_col_workspace_reserve
   public :: coord_remap_proc
   public :: register_default_diags
   public :: is_canonical_diag_name
   public :: diag_is_thermo_paced
   public :: canonical_diag_gate_hint
   public :: canonical_diag_catalog_size, canonical_diag_catalog_name
   public :: set_diag_remap_method, parse_diag_remap_scheme
   public :: set_diag_mask_vanished, diag_mask_vanished_is_on
   public :: set_diag_remap_flat, diag_remap_workspace_cleanup
   public :: diag_remap_share_begin, diag_remap_share_end

   integer, save :: diag_remap_method = REMAP_PPM
       !! Reconstruction for the conservative diagnostic vertical remap (`remap_column`). Set from
       !! `[ocean.diag] diag_remap_scheme` via `set_diag_remap_method`; passed by value into the
       !! device `_impl`. PPM default; all schemes conservative (donor-cell overlap integral).

   logical, save :: diag_mask_vanished = .false.
       !! When `.true.`, the conservative remap fills target cells that overlap no water
       !! (below-bottom / pinched-out in a shallow column) with `DIAG_MISSING_VALUE` instead of 0.
       !! Set from `[ocean.diag] mask_vanished_layers` at configure (`set_diag_mask_vanished`);
       !! read host-side and passed BY VALUE into the device `_impl`. Default `.false.`: below-bottom
       !! cells read 0.

   logical, save :: diag_remap_flat = .true.
       !! Route the PCM / PLM / PPM diagnostic remap through the flat column-walk
       !! kernel (`remap_overlap_flat_impl`). `.false.` forces the per-column
       !! `remap_column` kernel for every scheme, the reference the flat kernel is gated against
       !! (`set_diag_remap_flat`; test hook, no input knob).

   integer, parameter, public :: DIAG_FACE_NONE = 0
      !! A field on cell centres (`coord_remap_proc`).
   integer, parameter, public :: DIAG_FACE_U = 1
      !! A transport through the west face of the cell.
   integer, parameter, public :: DIAG_FACE_V = 2
      !! A transport through the south face of the cell.

   logical, save :: diag_remap_share = .false.
       !! Inside `diag_remap_share_begin` / `_end` the state does not change, so the
       !! interface depths of an output grid are found once and reused by the diagnostics on it.
   integer, save :: diag_remap_held = 0
       !! Depth-type output grid (`DIAG_VGRID_*`) whose interfaces `diag_remap_zo` / `zn` / `dzn`
       !! hold in this sharing window; 0: none.
   logical, save :: diag_density_ready = .false.
       !! The interface depths of this sharing window are in `diag_density_zo` / `zn` / `dzn`.

   ! Column workspace of the per-column diagnostic remaps (`remap_layer_to_vcoord_impl`,
   ! `remap_layer_to_density_impl`): a `(WS_LANES, n+2, DC_NSLOT, nblk)` region of the shared
   ! column pool (`rdb_column_pool`), slot OUTSIDE the level index (the layout
   ! `remap_column_l` takes its scratch in).  Worker `w` owns lane `mod(w-1, WS_LANES)+1` of
   ! block `(w-1)/WS_LANES+1`.  Sized by `diag_col_workspace_ensure` before every launch.
   integer, parameter :: C_DZO = 1, C_DZN = 2, C_QO = 3, C_QN = 4
      !! Source / target thickness and value columns.
   integer, parameter :: C_RHOC = 5, C_ZIF = 6, C_RTGT = 7
      !! Density remap: layer densities, target interfaces, target densities.
   integer, parameter :: C_R0 = 8
      !! First of the `REMAP_NSLOT` scratch slots of `remap_column_l`; the density inversion
      !! borrows the first four before the remap runs.
   integer, parameter :: DC_NSLOT = C_R0 - 1 + REMAP_NSLOT
   integer, parameter :: DC_NWORK_CAP = merge(8192, 1024, WS_LANES > 1)
      !! Most workers of a per-column diagnostic remap (cadence-bounded: a small cap keeps the
      !! workspace small).
   integer, save :: diag_col_nwork_override = 0
      !! `> 0`: the per-column remaps use exactly this many workers (test hook).

   ! Device-resident scratch of the flat diagnostic remap: lazily sized by
   ! `diag_remap_workspace_ensure`, released by `diag_remap_workspace_cleanup` (engine teardown).
   ! Never local-allocated: a time-MEAN diagnostic on a non-layer output grid remaps every step.
   real(wp), allocatable, save :: diag_remap_zo(:, :, :)
      !! Source interface depth below work layer `k` (top-down, `(nx,ny,n)`).
   real(wp), allocatable, save :: diag_remap_zn(:, :, :)
      !! Target interface depth below output cell `m` (`(nx,ny,nz_out)`).
   real(wp), allocatable, save :: diag_remap_dzn(:, :, :)
      !! Target cell thickness, clipped to the column (`(nx,ny,nz_out)`).
   ! The same three for the density classes.  Their own arrays, because a sharing window keeps
   ! them across remaps onto other output grids.
   real(wp), allocatable, save :: diag_density_zo(:, :, :)
      !! Source interface depth below work layer `k` (`(nx,ny,n)`).
   real(wp), allocatable, save :: diag_density_zn(:, :, :)
      !! Interface depth below density class `m` (`(nx,ny,n_bin)`).
   real(wp), allocatable, save :: diag_density_dzn(:, :, :)
      !! Thickness of density class `m` (`(nx,ny,n_bin)`).

   integer, parameter :: N_CANONICAL_DIAGS = 129
   real(wp), parameter :: CM_DAY_PER_M_S = 8.64e6_wp
      !! Unit conversion for the CICE thickness-rate diagnostics: m/s -> cm/day
      !! (86400 s/day x 100 cm/m). CICE writes every thickness-tendency field
      !! in cm/day via this same factor (`mps_to_cmpdy`).
   character(len=16), parameter :: CANONICAL_DIAG_NAMES(N_CANONICAL_DIAGS) = &
                                   [character(len=16) :: &
                                    "SSH", "temperature", "salinity", "age", "u", "v", "KE", &
                                    "MLD_EPBL", "Kd_EPBL", "Kd_KSHEAR", "Kd_TIDAL", "Kd_BBL", &
                                    "ice_conc", "ice_thick", &
                                    "aice", "hi", "hs", "Tsfc", &
                                    "congel", "frazil", "snoice", "meltt", "meltb", "meltl", &
                                    "dvidtt", &
                                    "pseudo_salt", "pseudo_salt_diff", &
                                    "atm_tas", "atm_huss", "atm_uas", "atm_vas", "atm_psl", &
                                    "atm_rlds", "atm_rsds", "atm_prra", "atm_prsn", "atm_cosz", &
                                    "dvidtd", "daidtt", "daidtd", "albsni", "fswabs_ai", "fswthru_ai", &
                                    "flwup_ai", "fsens_ai", "flat_ai", "fhocn_ai", "fresh_ai", &
                                    "fsalt_ai", "evap_ai", "evapi_ai", "evaps_ai", "melts", "fswdn_ai", &
                                    "net_fw", "evap", "lprec", "fprec", "fw_passdown", "SST", "SSS", &
                                    "ks_calls", "ks_active_calls", "ks_iters_sum", "ks_iters_max", &
                                    "ks_substeps_sum", "ks_trials_sum", "ks_cap_hits", "ks_cap_substeps", &
                                    "ks_minri", "ks_src_ifaces", "ks_weak_ifaces", &
                                    "npp3d", "zsp3d", "phy_mu", "pchl_mu", "phygrow", "phymorl", "phymorq", &
                                    "phy_lpar", "phy_lnit", "phy_lfer", "phy_dfeupt", "zooeps", "zoograzphy", &
                                    "zoograzdet", "detremi", "pic2poc", "fesources", "fesinks", "htotal", &
                                    "omega_cal", "omega_ara", "radbio", "det_vmove", "caco3_vmove", "pco2", &
                                    "dic_stf", "o2_stf", "dic_csurf", "zeuphot", "det_sediment", &
                                    "detfe_sediment", "caco3_sediment", &
                                    "no3", "phy", "phyfe", "o2", "zoo", "zoofe", "det", "detfe", &
                                    "caco3", "dic", "alk", "fe", "pchl", &
                                    "fast_ind", "fast_prod", "fast_taux", "fast_tauy", "fast_hold", "fast_hi", &
                                    "fast_map", "fast_open", &
                                    "frazil_conc", "supercooling", "frazil_inv", "frazil_rise"]
       !! New names are APPENDED: the C-ABI catalog indices of the existing ones never move. The
       !! single source of truth for `is_canonical_diag_name` AND the discoverability getters
       !! (`canonical_diag_catalog_size`/`_name`, wrapped by the C ABI as `rdb_ocean_canonical_*`).
       !! This is the catalog of NAMES `register_default_diags` may register, not what IS
       !! registered on a live instance (some entries are gated, see `canonical_diag_gate_hint`);
       !! the live set is `ocean_diag_t%vars(1:nvars)%name`.

   real(wp), parameter :: VANISHED_TARGET_FLOOR = 1.0e-10_wp
       !! Target-cell thickness at/below which the cell is treated as overlapping no water
       !! (below-bottom / pinched-out). A tiny absolute floor: catches exactly-zero below-bottom
       !! cells (and z*/sigma cells in a dry column) without masking genuinely thin overlaps.

contains

   pure function parse_diag_remap_scheme(name) result(method)
      !! Map a `[ocean.diag] diag_remap_scheme` string to the `REMAP_*`
      !! enum; returns -1 for an unrecognised name (caller fails loud).
      character(len=*), intent(in) :: name
      integer :: method
      select case (trim(name))
      case ("pcm", "PCM")
         method = REMAP_PCM
      case ("plm", "PLM")
         method = REMAP_PLM
      case ("ppm", "PPM")
         method = REMAP_PPM
      case ("ppm_h4", "PPM_H4")
         method = REMAP_PPM_H4
      case default
         method = -1
      end select
   end function parse_diag_remap_scheme

   subroutine set_diag_remap_method(method)
      !! Seed the module-level diagnostic remap reconstruction (host only).
      integer, intent(in) :: method
      diag_remap_method = method
   end subroutine set_diag_remap_method

   subroutine set_diag_mask_vanished(flag)
      !! Enable / disable masking of vanished (no-water) remap target cells
      !! to `DIAG_MISSING_VALUE` (host only).  Default off.
      logical, intent(in) :: flag
      diag_mask_vanished = flag
   end subroutine set_diag_mask_vanished

   pure function diag_mask_vanished_is_on() result(on)
      !! Query the vanished-masking mode (used by the registration path to
      !! tag non-layer diagnostics with `has_missing` for the NetCDF writer).
      logical :: on
      on = diag_mask_vanished
   end function diag_mask_vanished_is_on

   ! Outer shim + flat impl: each fill recovers the concrete `ocean_state_t` via `select type`
   ! host-side, then forwards to a flat-impl `do concurrent` device kernel, keeping the `class(*)`
   ! polymorphic dispatch (which blocks NVHPC device codegen) off the device.

   subroutine fill_ssh(state_handle, buf)
      !! SSH = total column thickness minus bathymetry depth, into the k=1
      !! plane of `buf`.  Multilayer or barotropic path per `use_multilayer`.
      !! Public only for the unit-test suite.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (state%use_multilayer .and. allocated(state%multilayer%h_layer)) then
            call fill_ssh_ml_impl(state%multilayer%h_layer, state%barotropic%b, &
                                  state%multilayer%nz_ml, buf)
         else
            call fill_ssh_bt_impl(state%barotropic%h, state%barotropic%b, buf)
         end if
      end select
   end subroutine fill_ssh

   pure subroutine fill_ssh_ml_impl(h_layer, b, nz_ml, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: h_layer(:, :, :)
      real(wp), intent(in)    :: b(:, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer, intent(in)    :: nz_ml
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny
      real(wp) :: col_sum
      nx = size(buf, 1)
      ny = size(buf, 2)
      do concurrent(j=1:ny, i=1:nx) local(col_sum, k)
         col_sum = 0.0_wp
         do k = 1, nz_ml
            col_sum = col_sum + h_layer(i, j, k)
         end do
         buf(i, j, 1) = col_sum - b(i, j)
      end do
   end subroutine fill_ssh_ml_impl

   pure subroutine fill_ssh_bt_impl(h, b, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: h(:, :), b(:, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      nx = size(buf, 1)
      ny = size(buf, 2)
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = h(i, j) - b(i, j)
      end do
   end subroutine fill_ssh_bt_impl

   subroutine fill_temperature(state_handle, buf)
       !! Layer temperature = tracers(idx_temperature)%c / h_layer. The tracer-registry
       !! indirection is dereferenced HOST-side before the flat-impl kernel (array-of-DT deep
       !! deref blocks NVHPC device codegen). Public only for the unit-test suite.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it
      select type (state => state_handle)
      class is (ocean_state_t)
         it = state%multilayer%idx_temperature
         if (it <= 0) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_tracer_impl(state%multilayer%h_layer, &
                               state%multilayer%tracers(it)%c, buf)
      end select
   end subroutine fill_temperature

   subroutine fill_salinity(state_handle, buf)
      !! Layer salinity, same pattern as temperature.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it
      select type (state => state_handle)
      class is (ocean_state_t)
         it = state%multilayer%idx_salinity
         if (it <= 0) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_tracer_impl(state%multilayer%h_layer, &
                               state%multilayer%tracers(it)%c, buf)
      end select
   end subroutine fill_salinity

   subroutine fill_age(state_handle, buf)
      !! Layer ideal age = tracers(idx_age)%c / h_layer (s).  Read-out only;
      !! registered when `[ocean.tracers] enable_ideal_age` (idx_age > 0).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it
      select type (state => state_handle)
      class is (ocean_state_t)
         it = state%multilayer%idx_age
         if (it <= 0) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_tracer_impl(state%multilayer%h_layer, &
                               state%multilayer%tracers(it)%c, buf)
      end select
   end subroutine fill_age

   subroutine fill_pseudo_salt(state_handle, buf)
      !! Layer pseudo-salt = tracers(idx_pseudo_salt)%c / h_layer (psu).
      !! Read-out only; registered when `[ocean.tracers]
      !! enable_pseudo_salt` (idx_pseudo_salt > 0).  Mirrors `fill_age`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it
      select type (state => state_handle)
      class is (ocean_state_t)
         it = state%multilayer%idx_pseudo_salt
         if (it <= 0) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_tracer_impl(state%multilayer%h_layer, &
                               state%multilayer%tracers(it)%c, buf)
      end select
   end subroutine fill_pseudo_salt

   subroutine fill_passive_slot(state_handle, slot, buf)
      !! Shared body of the fills of `[ocean.tracers] passive`: the concentration of its tracer `slot`.
      class(*), intent(in) :: state_handle
      integer, intent(in) :: slot
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_tracer_impl(state%multilayer%h_layer, &
                               state%multilayer%tracers(state%passive(slot)%idx)%c, buf)
      end select
   end subroutine fill_passive_slot

   subroutine fill_passive_1(state_handle, buf)
      !! Tracer 1 of `[ocean.tracers] passive`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_passive_slot(state_handle, 1, buf)
   end subroutine fill_passive_1

   subroutine fill_passive_2(state_handle, buf)
      !! Tracer 2 of `[ocean.tracers] passive`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_passive_slot(state_handle, 2, buf)
   end subroutine fill_passive_2

   subroutine fill_passive_3(state_handle, buf)
      !! Tracer 3 of `[ocean.tracers] passive`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_passive_slot(state_handle, 3, buf)
   end subroutine fill_passive_3

   subroutine fill_passive_4(state_handle, buf)
      !! Tracer 4 of `[ocean.tracers] passive`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_passive_slot(state_handle, 4, buf)
   end subroutine fill_passive_4

   subroutine fill_passive_5(state_handle, buf)
      !! Tracer 5 of `[ocean.tracers] passive`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_passive_slot(state_handle, 5, buf)
   end subroutine fill_passive_5

   subroutine fill_passive_6(state_handle, buf)
      !! Tracer 6 of `[ocean.tracers] passive`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_passive_slot(state_handle, 6, buf)
   end subroutine fill_passive_6

   subroutine fill_passive_7(state_handle, buf)
      !! Tracer 7 of `[ocean.tracers] passive`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_passive_slot(state_handle, 7, buf)
   end subroutine fill_passive_7

   subroutine fill_passive_8(state_handle, buf)
      !! Tracer 8 of `[ocean.tracers] passive`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_passive_slot(state_handle, 8, buf)
   end subroutine fill_passive_8

   subroutine passive_diag_fill(slot, fill)
      !! The fill procedure of tracer `slot` of `[ocean.tracers] passive`.
      integer, intent(in) :: slot
      procedure(diag_fill_proc), pointer, intent(out) :: fill
      select case (slot)
      case (1)
         fill => fill_passive_1
      case (2)
         fill => fill_passive_2
      case (3)
         fill => fill_passive_3
      case (4)
         fill => fill_passive_4
      case (5)
         fill => fill_passive_5
      case (6)
         fill => fill_passive_6
      case (7)
         fill => fill_passive_7
      case (8)
         fill => fill_passive_8
      case default
         fill => null()
      end select
   end subroutine passive_diag_fill

   subroutine fill_wombatlite_slot(state_handle, slot, buf)
      !! Shared body of the 13 WOMBAT-lite tracer fills: the concentration (mol kg-1) of tracer
      !! number `slot` (`WL_NO3` ... `WL_PCHL`), read through `wombatlite%idx(slot)`; zero when
      !! the package is off.
      class(*), intent(in) :: state_handle
      integer, intent(in) :: slot
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it
      select type (state => state_handle)
      class is (ocean_state_t)
         it = state%wombatlite%idx(slot)
         if (it <= 0) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_tracer_impl(state%multilayer%h_layer, &
                               state%multilayer%tracers(it)%c, buf)
      end select
   end subroutine fill_wombatlite_slot

   subroutine fill_wl_no3(state_handle, buf)
      !! WOMBAT-lite `no3` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_NO3, buf)
   end subroutine fill_wl_no3

   subroutine fill_wl_phy(state_handle, buf)
      !! WOMBAT-lite `phy` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_PHY, buf)
   end subroutine fill_wl_phy

   subroutine fill_wl_phyfe(state_handle, buf)
      !! WOMBAT-lite `phyfe` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_PHYFE, buf)
   end subroutine fill_wl_phyfe

   subroutine fill_wl_o2(state_handle, buf)
      !! WOMBAT-lite `o2` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_O2, buf)
   end subroutine fill_wl_o2

   subroutine fill_wl_zoo(state_handle, buf)
      !! WOMBAT-lite `zoo` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_ZOO, buf)
   end subroutine fill_wl_zoo

   subroutine fill_wl_zoofe(state_handle, buf)
      !! WOMBAT-lite `zoofe` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_ZOOFE, buf)
   end subroutine fill_wl_zoofe

   subroutine fill_wl_det(state_handle, buf)
      !! WOMBAT-lite `det` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_DET, buf)
   end subroutine fill_wl_det

   subroutine fill_wl_detfe(state_handle, buf)
      !! WOMBAT-lite `detfe` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_DETFE, buf)
   end subroutine fill_wl_detfe

   subroutine fill_wl_caco3(state_handle, buf)
      !! WOMBAT-lite `caco3` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_CACO3, buf)
   end subroutine fill_wl_caco3

   subroutine fill_wl_dic(state_handle, buf)
      !! WOMBAT-lite `dic` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_DIC, buf)
   end subroutine fill_wl_dic

   subroutine fill_wl_alk(state_handle, buf)
      !! WOMBAT-lite `alk` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_ALK, buf)
   end subroutine fill_wl_alk

   subroutine fill_wl_fe(state_handle, buf)
      !! WOMBAT-lite `fe` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_FE, buf)
   end subroutine fill_wl_fe

   subroutine fill_wl_pchl(state_handle, buf)
      !! WOMBAT-lite `pchl` (mol kg-1), registered when `[ocean.wombatlite] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_slot(state_handle, WL_PCHL, buf)
   end subroutine fill_wl_pchl

   subroutine fill_wombatlite_diag(state_handle, idx, buf)
      !! Shared body of the WOMBAT-lite diagnostic fills (catalogue index `idx` of `rdb_wombatlite_diags`): a process
      !! rate copies its slab slice, the other 3-D fields the stored array (the CaCO3 sinking speed is the detritus one
      !! times `wcaco3/wdetbio`), the 2-D fields the stored surface or column array. A layer or column with no water
      !! reads NaN (the tracer convention); a field whose storage is missing reads zero (registration is gated, so
      !! this is a defence only).
      class(*), intent(in) :: state_handle
      integer, intent(in) :: idx
      real(wp), intent(inout) :: buf(:, :, :)
      real(wp) :: qnan
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (WL_DIAG_SLAB(idx) > 0) then
            if (.not. allocated(state%wombatlite%dg) .or. state%wombatlite%dg_slot(WL_DIAG_SLAB(idx)) <= 0) then
               call fill_zero_impl(buf)
               return
            end if
            call fill_wl_slab_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), &
                                   size(state%multilayer%h_layer, 3), size(state%wombatlite%dg, 4), size(buf, 1), &
                                   size(buf, 2), size(buf, 3), state%multilayer%h_layer, state%wombatlite%dg, &
                                   state%wombatlite%dg_slot(WL_DIAG_SLAB(idx)), buf)
            return
         end if
         select case (idx)
         case (WLD_HTOTAL)
            call fill_wl_field3(state, state%wombatlite%htotal, 1.0_wp, buf)
         case (WLD_OMEGA_CAL)
            call fill_wl_field3(state, state%wombatlite%omega_c, 1.0_wp, buf)
         case (WLD_OMEGA_ARA)
            call fill_wl_field3(state, state%wombatlite%omega_a, 1.0_wp, buf)
         case (WLD_RADBIO)
            call fill_wl_field3(state, state%wombatlite%radbio, 1.0_wp, buf)
         case (WLD_DET_VMOVE)
            call fill_wl_field3(state, state%wombatlite%wsink, 1.0_wp, buf)
         case (WLD_CACO3_VMOVE)
            call fill_wl_field3(state, state%wombatlite%wsink, state%wombatlite%p%wcaco3/state%wombatlite%p%wdetbio, buf)
         case (WLD_PCO2)
            call fill_wl_field2(state, state%wombatlite%pco2_s, qnan, buf)
         case (WLD_DIC_STF)
            ! OM3's `dic` surface flux: the gas flux plus what the framework adds to `stf` (the runoff
            ! load and the virtual flux), which the port holds as the load flux `ld_dic`.
            call fill_wl_field2(state, state%wombatlite%stf_dic, qnan, buf)
            if (allocated(state%wombatlite%ld_dic) .and. allocated(state%wombatlite%stf_dic)) then
               call fill_wl_add2_impl(size(state%wombatlite%ld_dic, 1), size(state%wombatlite%ld_dic, 2), &
                                      size(buf, 1), size(buf, 2), size(buf, 3), state%wombatlite%ld_dic, buf)
            end if
         case (WLD_O2_STF)
            call fill_wl_field2(state, state%wombatlite%stf_o2, qnan, buf)
         case (WLD_DIC_CSURF)
            call fill_wl_field2(state, state%wombatlite%csurf_s, qnan, buf)
         case (WLD_ZEUPHOT)
            call fill_wl_field2(state, state%wombatlite%zeuphot, qnan, buf)
         case (WLD_DET_SEDIMENT)
            call fill_wl_field2(state, state%wombatlite%det_sediment, qnan, buf)
         case (WLD_DETFE_SEDIMENT)
            call fill_wl_field2(state, state%wombatlite%detfe_sediment, qnan, buf)
         case (WLD_CACO3_SEDIMENT)
            call fill_wl_field2(state, state%wombatlite%caco3_sediment, qnan, buf)
         case default
            call fill_zero_impl(buf)
         end select
      end select
   end subroutine fill_wombatlite_diag

   subroutine fill_wl_field3(state, field, factor, buf)
      !! `buf = factor x field` on live layers, NaN elsewhere; zero when `field` is not allocated.
      type(ocean_state_t), intent(in) :: state
      real(wp), allocatable, intent(in) :: field(:, :, :)
      real(wp), intent(in) :: factor
      real(wp), intent(inout) :: buf(:, :, :)
      if (.not. allocated(field)) then
         call fill_zero_impl(buf)
         return
      end if
      call fill_wl_field3_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), &
                               size(state%multilayer%h_layer, 3), size(buf, 1), size(buf, 2), size(buf, 3), &
                               state%multilayer%h_layer, field, factor, buf)
   end subroutine fill_wl_field3

   subroutine fill_wl_field2(state, field, qnan, buf)
      !! `buf(:, :, 1) = field` in columns with water, NaN elsewhere; zero when `field` is not allocated.
      type(ocean_state_t), intent(in) :: state
      real(wp), allocatable, intent(in) :: field(:, :)
      real(wp), intent(in) :: qnan
      real(wp), intent(inout) :: buf(:, :, :)
      if (.not. allocated(field)) then
         call fill_zero_impl(buf)
         return
      end if
      call fill_wl_field2_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), &
                               state%multilayer%nz_ml, size(buf, 1), size(buf, 2), size(buf, 3), &
                               state%multilayer%h_layer, state%multilayer%k_top, field, qnan, buf)
   end subroutine fill_wl_field2

   pure subroutine fill_wl_slab_impl(nx, ny, nz, nslot, bx, by, bz, h_layer, dg, slot, buf)
      !! `buf = dg(:, :, :, slot)` on live layers, NaN elsewhere (over the extents `buf` and the state share).
      integer, intent(in) :: nx, ny, nz, nslot, bx, by, bz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: dg(nx, ny, nz, nslot)
      integer, intent(in) :: slot
      real(wp), intent(inout) :: buf(bx, by, bz)
      integer :: i, j, k, mx, my, mz
      real(wp) :: qnan
      mx = min(bx, nx)
      my = min(by, ny)
      mz = min(bz, nz)
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(k=1:mz, j=1:my, i=1:mx)
         if (rdb_vl_is_live(h_layer(i, j, k))) then
            buf(i, j, k) = dg(i, j, k, slot)
         else
            buf(i, j, k) = qnan
         end if
      end do
   end subroutine fill_wl_slab_impl

   pure subroutine fill_wl_field3_impl(nx, ny, nz, bx, by, bz, h_layer, c, factor, buf)
      !! `buf = factor c` on live layers, NaN elsewhere (over the extents `buf` and the state share).
      integer, intent(in) :: nx, ny, nz, bx, by, bz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: c(nx, ny, nz)
      real(wp), intent(in) :: factor
      real(wp), intent(inout) :: buf(bx, by, bz)
      integer :: i, j, k, mx, my, mz
      real(wp) :: qnan
      mx = min(bx, nx)
      my = min(by, ny)
      mz = min(bz, nz)
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(k=1:mz, j=1:my, i=1:mx)
         if (rdb_vl_is_live(h_layer(i, j, k))) then
            buf(i, j, k) = factor*c(i, j, k)
         else
            buf(i, j, k) = qnan
         end if
      end do
   end subroutine fill_wl_field3_impl

   pure subroutine fill_wl_add2_impl(nx, ny, bx, by, bz, field, buf)
      !! `buf(i,j,1) += field(i,j)` (a NaN sentinel stays NaN).
      integer, intent(in) :: nx, ny, bx, by, bz
      real(wp), intent(in) :: field(nx, ny)
      real(wp), intent(inout) :: buf(bx, by, bz)
      integer :: i, j, mx, my
      mx = min(bx, nx)
      my = min(by, ny)
      do concurrent(j=1:my, i=1:mx)
         buf(i, j, 1) = buf(i, j, 1) + field(i, j)
      end do
   end subroutine fill_wl_add2_impl

   pure subroutine fill_wl_field2_impl(nx, ny, nz, bx, by, bz, h_layer, k_top, field, qnan, buf)
      !! `buf(i,j,1) = field(i,j)` where the column has live water at or below `k_top` (the first live layer, the
      !! surface-fill rule), the NaN sentinel where it has none.
      integer, intent(in) :: nx, ny, nz, bx, by, bz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: field(nx, ny)
      real(wp), intent(in) :: qnan
      real(wp), intent(inout) :: buf(bx, by, bz)
      integer :: i, j, k, mx, my
      mx = min(bx, nx)
      my = min(by, ny)
      do concurrent(j=1:my, i=1:mx) local(k)
         k = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         if (rdb_vl_is_live(h_layer(i, j, k))) then
            buf(i, j, 1) = field(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine fill_wl_field2_impl

   pure function wl_diag_available(state, i) result(yes)
      !! True when the configured package can answer WOMBAT-lite diagnostic `i` (catalogue index of
      !! `rdb_wombatlite_diags`): enabled, the part it needs on (`sources`, `sinking`, `gas_exchange`), and for a
      !! slab field a requested slot, for `pco2` / `dic_csurf` the latched surface re-solve.
      type(ocean_state_t), intent(in) :: state
      integer, intent(in) :: i
      logical :: yes
      yes = state%wombatlite%enable .and. state%wombatlite%sources
      if (.not. yes) return
      select case (WL_DIAG_NEEDS(i))
      case (WL_NEEDS_SINKING)
         yes = state%wombatlite%sinking
      case (WL_NEEDS_GAS)
         yes = state%wombatlite%gas_exchange
      case default
         yes = .true.
      end select
      if (yes .and. WL_DIAG_SLAB(i) > 0) yes = state%wombatlite%dg_slot(WL_DIAG_SLAB(i)) > 0
      if (yes .and. (i == WLD_PCO2 .or. i == WLD_DIC_CSURF)) then
         yes = state%wombatlite%diag_surf
      end if
   end function wl_diag_available

   subroutine fill_wld_npp3d(state_handle, buf)
      !! WOMBAT-lite `npp3d` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_NPP3D, buf)
   end subroutine fill_wld_npp3d

   subroutine fill_wld_zsp3d(state_handle, buf)
      !! WOMBAT-lite `zsp3d` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_ZSP3D, buf)
   end subroutine fill_wld_zsp3d

   subroutine fill_wld_phy_mu(state_handle, buf)
      !! WOMBAT-lite `phy_mu` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PHY_MU, buf)
   end subroutine fill_wld_phy_mu

   subroutine fill_wld_pchl_mu(state_handle, buf)
      !! WOMBAT-lite `pchl_mu` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PCHL_MU, buf)
   end subroutine fill_wld_pchl_mu

   subroutine fill_wld_phygrow(state_handle, buf)
      !! WOMBAT-lite `phygrow` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PHYGROW, buf)
   end subroutine fill_wld_phygrow

   subroutine fill_wld_phymorl(state_handle, buf)
      !! WOMBAT-lite `phymorl` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PHYMORL, buf)
   end subroutine fill_wld_phymorl

   subroutine fill_wld_phymorq(state_handle, buf)
      !! WOMBAT-lite `phymorq` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PHYMORQ, buf)
   end subroutine fill_wld_phymorq

   subroutine fill_wld_phy_lpar(state_handle, buf)
      !! WOMBAT-lite `phy_lpar` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PHY_LPAR, buf)
   end subroutine fill_wld_phy_lpar

   subroutine fill_wld_phy_lnit(state_handle, buf)
      !! WOMBAT-lite `phy_lnit` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PHY_LNIT, buf)
   end subroutine fill_wld_phy_lnit

   subroutine fill_wld_phy_lfer(state_handle, buf)
      !! WOMBAT-lite `phy_lfer` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PHY_LFER, buf)
   end subroutine fill_wld_phy_lfer

   subroutine fill_wld_phy_dfeupt(state_handle, buf)
      !! WOMBAT-lite `phy_dfeupt` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PHY_DFEUPT, buf)
   end subroutine fill_wld_phy_dfeupt

   subroutine fill_wld_zooeps(state_handle, buf)
      !! WOMBAT-lite `zooeps` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_ZOOEPS, buf)
   end subroutine fill_wld_zooeps

   subroutine fill_wld_zoograzphy(state_handle, buf)
      !! WOMBAT-lite `zoograzphy` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_ZOOGRAZPHY, buf)
   end subroutine fill_wld_zoograzphy

   subroutine fill_wld_zoograzdet(state_handle, buf)
      !! WOMBAT-lite `zoograzdet` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_ZOOGRAZDET, buf)
   end subroutine fill_wld_zoograzdet

   subroutine fill_wld_detremi(state_handle, buf)
      !! WOMBAT-lite `detremi` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_DETREMI, buf)
   end subroutine fill_wld_detremi

   subroutine fill_wld_pic2poc(state_handle, buf)
      !! WOMBAT-lite `pic2poc` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PIC2POC, buf)
   end subroutine fill_wld_pic2poc

   subroutine fill_wld_fesources(state_handle, buf)
      !! WOMBAT-lite `fesources` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_FESOURCES, buf)
   end subroutine fill_wld_fesources

   subroutine fill_wld_fesinks(state_handle, buf)
      !! WOMBAT-lite `fesinks` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_FESINKS, buf)
   end subroutine fill_wld_fesinks

   subroutine fill_wld_htotal(state_handle, buf)
      !! WOMBAT-lite `htotal` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_HTOTAL, buf)
   end subroutine fill_wld_htotal

   subroutine fill_wld_omega_cal(state_handle, buf)
      !! WOMBAT-lite `omega_cal` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_OMEGA_CAL, buf)
   end subroutine fill_wld_omega_cal

   subroutine fill_wld_omega_ara(state_handle, buf)
      !! WOMBAT-lite `omega_ara` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_OMEGA_ARA, buf)
   end subroutine fill_wld_omega_ara

   subroutine fill_wld_radbio(state_handle, buf)
      !! WOMBAT-lite `radbio` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_RADBIO, buf)
   end subroutine fill_wld_radbio

   subroutine fill_wld_det_vmove(state_handle, buf)
      !! WOMBAT-lite `det_vmove` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_DET_VMOVE, buf)
   end subroutine fill_wld_det_vmove

   subroutine fill_wld_caco3_vmove(state_handle, buf)
      !! WOMBAT-lite `caco3_vmove` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_CACO3_VMOVE, buf)
   end subroutine fill_wld_caco3_vmove

   subroutine fill_wld_pco2(state_handle, buf)
      !! WOMBAT-lite `pco2` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_PCO2, buf)
   end subroutine fill_wld_pco2

   subroutine fill_wld_dic_stf(state_handle, buf)
      !! WOMBAT-lite `dic_stf` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_DIC_STF, buf)
   end subroutine fill_wld_dic_stf

   subroutine fill_wld_o2_stf(state_handle, buf)
      !! WOMBAT-lite `o2_stf` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_O2_STF, buf)
   end subroutine fill_wld_o2_stf

   subroutine fill_wld_dic_csurf(state_handle, buf)
      !! WOMBAT-lite `dic_csurf` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_DIC_CSURF, buf)
   end subroutine fill_wld_dic_csurf

   subroutine fill_wld_zeuphot(state_handle, buf)
      !! WOMBAT-lite `zeuphot` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_ZEUPHOT, buf)
   end subroutine fill_wld_zeuphot

   subroutine fill_wld_det_sediment(state_handle, buf)
      !! WOMBAT-lite `det_sediment` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_DET_SEDIMENT, buf)
   end subroutine fill_wld_det_sediment

   subroutine fill_wld_detfe_sediment(state_handle, buf)
      !! WOMBAT-lite `detfe_sediment` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_DETFE_SEDIMENT, buf)
   end subroutine fill_wld_detfe_sediment

   subroutine fill_wld_caco3_sediment(state_handle, buf)
      !! WOMBAT-lite `caco3_sediment` (`rdb_wombatlite_diags`), registered on request.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call fill_wombatlite_diag(state_handle, WLD_CACO3_SEDIMENT, buf)
   end subroutine fill_wld_caco3_sediment

   subroutine wombatlite_diag_fill2(i, fill)
      !! The fill procedure of WOMBAT-lite diagnostic `i` (catalogue index of `rdb_wombatlite_diags`).
      integer, intent(in) :: i
      procedure(diag_fill_proc), pointer, intent(out) :: fill
      fill => null()
      select case (i)
      case (WLD_NPP3D)
         fill => fill_wld_npp3d
      case (WLD_ZSP3D)
         fill => fill_wld_zsp3d
      case (WLD_PHY_MU)
         fill => fill_wld_phy_mu
      case (WLD_PCHL_MU)
         fill => fill_wld_pchl_mu
      case (WLD_PHYGROW)
         fill => fill_wld_phygrow
      case (WLD_PHYMORL)
         fill => fill_wld_phymorl
      case (WLD_PHYMORQ)
         fill => fill_wld_phymorq
      case (WLD_PHY_LPAR)
         fill => fill_wld_phy_lpar
      case (WLD_PHY_LNIT)
         fill => fill_wld_phy_lnit
      case (WLD_PHY_LFER)
         fill => fill_wld_phy_lfer
      case (WLD_PHY_DFEUPT)
         fill => fill_wld_phy_dfeupt
      case (WLD_ZOOEPS)
         fill => fill_wld_zooeps
      case (WLD_ZOOGRAZPHY)
         fill => fill_wld_zoograzphy
      case (WLD_ZOOGRAZDET)
         fill => fill_wld_zoograzdet
      case (WLD_DETREMI)
         fill => fill_wld_detremi
      case (WLD_PIC2POC)
         fill => fill_wld_pic2poc
      case (WLD_FESOURCES)
         fill => fill_wld_fesources
      case (WLD_FESINKS)
         fill => fill_wld_fesinks
      case (WLD_HTOTAL)
         fill => fill_wld_htotal
      case (WLD_OMEGA_CAL)
         fill => fill_wld_omega_cal
      case (WLD_OMEGA_ARA)
         fill => fill_wld_omega_ara
      case (WLD_RADBIO)
         fill => fill_wld_radbio
      case (WLD_DET_VMOVE)
         fill => fill_wld_det_vmove
      case (WLD_CACO3_VMOVE)
         fill => fill_wld_caco3_vmove
      case (WLD_PCO2)
         fill => fill_wld_pco2
      case (WLD_DIC_STF)
         fill => fill_wld_dic_stf
      case (WLD_O2_STF)
         fill => fill_wld_o2_stf
      case (WLD_DIC_CSURF)
         fill => fill_wld_dic_csurf
      case (WLD_ZEUPHOT)
         fill => fill_wld_zeuphot
      case (WLD_DET_SEDIMENT)
         fill => fill_wld_det_sediment
      case (WLD_DETFE_SEDIMENT)
         fill => fill_wld_detfe_sediment
      case (WLD_CACO3_SEDIMENT)
         fill => fill_wld_caco3_sediment
      case default
         fill => null()
      end select
   end subroutine wombatlite_diag_fill2

   subroutine wombatlite_diag_fill(slot, fill)
      !! The fill procedure of WOMBAT-lite tracer number `slot` (`WL_NO3` ... `WL_PCHL`).
      integer, intent(in) :: slot
      procedure(diag_fill_proc), pointer, intent(out) :: fill
      select case (slot)
      case (WL_NO3)
         fill => fill_wl_no3
      case (WL_PHY)
         fill => fill_wl_phy
      case (WL_PHYFE)
         fill => fill_wl_phyfe
      case (WL_O2)
         fill => fill_wl_o2
      case (WL_ZOO)
         fill => fill_wl_zoo
      case (WL_ZOOFE)
         fill => fill_wl_zoofe
      case (WL_DET)
         fill => fill_wl_det
      case (WL_DETFE)
         fill => fill_wl_detfe
      case (WL_CACO3)
         fill => fill_wl_caco3
      case (WL_DIC)
         fill => fill_wl_dic
      case (WL_ALK)
         fill => fill_wl_alk
      case (WL_FE)
         fill => fill_wl_fe
      case (WL_PCHL)
         fill => fill_wl_pchl
      case default
         fill => null()
      end select
   end subroutine wombatlite_diag_fill

   subroutine fill_frazil_conc(state_handle, buf)
      !! Suspended frazil crystals (kg ice / kg sea water), registered with `[ocean.ice_frazil] enable`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_tracer_impl(state%multilayer%h_layer, &
                               state%multilayer%tracers(state%ice_frazil%idx)%c, buf)
      end select
   end subroutine fill_frazil_conc

   subroutine fill_supercooling(state_handle, buf)
      !! `T_f - T` (K) at the pressure the frazil kernel uses; positive = supercooled.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call frazil_supercooling(state%ice_frazil, state%multilayer, state%eos, state%metrics%wet_T, &
                                  ieee_value(0.0_wp, ieee_quiet_nan), buf)
      end select
   end subroutine fill_supercooling

   subroutine fill_frazil_inventory(state_handle, buf)
      !! Suspended ice mass of the column (kg m-2).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call frazil_inventory(state%ice_frazil, state%multilayer, state%metrics%wet_T, &
                               ieee_value(0.0_wp, ieee_quiet_nan), buf)
      end select
   end subroutine fill_frazil_inventory

   subroutine fill_frazil_surfacing(state_handle, buf)
      !! Crystal mass surfacing into the ice model (kg m-2 s-1) over the last outer step.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call frazil_surfacing(state%ice_frazil, state%metrics%wet_T, &
                               ieee_value(0.0_wp, ieee_quiet_nan), buf)
      end select
   end subroutine fill_frazil_surfacing

   subroutine fill_pseudo_salt_diff(state_handle, buf)
      !! Pseudo-salt deviation D = pseudo_salt - S (psu): a direct,
      !! measured proxy for how far the passive-tracer transport path
      !! has drifted from the active-tracer (salinity) path.  Gated on
      !! BOTH indices being registered.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it_ps, it_s
      select type (state => state_handle)
      class is (ocean_state_t)
         it_ps = state%multilayer%idx_pseudo_salt
         it_s = state%multilayer%idx_salinity
         if (it_ps <= 0 .or. it_s <= 0) then
            call fill_zero_impl(buf)
            return
         end if
         call ocean_pseudo_salt_deviation(state%multilayer%h_layer, &
                                          state%multilayer%tracers(it_ps)%c, &
                                          state%multilayer%tracers(it_s)%c, buf, &
                                          size(buf, 1), size(buf, 2), size(buf, 3), &
                                          ieee_value(0.0_wp, ieee_quiet_nan))
      end select
   end subroutine fill_pseudo_salt_diff

   pure subroutine fill_tracer_impl(h_layer, c, buf)
       !! Shared flat-impl for any tracer concentration field. A vanishing layer (below-bottom or
       !! pinched-out bed layer under ZSTAR_FULL) is written as IEEE NaN, not 0: 0 degC / 0 PSU are
       !! legal ocean values. The divisor guard is `H_VANISHED` (dynamic-vanish threshold, not the
       !! pure 1/0 guard `H_DIV_EPS`; see `rdb_constants`). NaN matches the Python accessor, so an
       !! in-memory read and the NetCDF stream agree. Independent of `[ocean.diag]
       !! mask_vanished_layers`,
       !! which gates only the conservative REMAP path's below-target fill. At the default LAYER
       !! vgrid
       !! this fill is the only thing between "no water" and a plausible number.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: h_layer(:, :, :)
      real(wp), intent(in)    :: c(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz, nz_h
      real(wp) :: h, qnan
      nx = size(buf, 1)
      ny = size(buf, 2)
      nz = size(buf, 3)
      nz_h = size(h_layer, 3)
      ! Sentinel computed once, host-side, before the do-concurrent body (`ieee_value` is a host
      ! intrinsic; same pattern as rdb_ocean_ghost_poison's qnan): the device kernel gets a plain
      ! IEEE bit pattern.
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(k=1:min(nz, nz_h), j=1:ny, i=1:nx)
         h = h_layer(i, j, k)
         ! a diagnostic substitutes the NaN missing-data sentinel on a vanished layer, not the
         ! stored c it kept (see the consumer table in docs/codebase/CONTRACTS.md).
         if (rdb_vl_is_live(h)) then
            buf(i, j, k) = c(i, j, k)
         else
            buf(i, j, k) = qnan
         end if
      end do
   end subroutine fill_tracer_impl

   subroutine fill_ice_conc(state_handle, buf)
      !! Total sea-ice concentration (0..1) at T-centres — the scheme-neutral
      !! aggregate `ice%aice` (see fill_ice_conc_thick_impl).  Registered by
      !! `register_default_diags` only when `[ocean.ice] enable`.
      !! Public only for the unit-test suite.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. state%ice%is_init) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_ice_conc_thick_impl(size(state%ice%aice, 1), &
                                       size(state%ice%aice, 2), &
                                       state%metrics%wet_T, state%ice%aice, &
                                       state%ice%vice, .false., buf)
      end select
   end subroutine fill_ice_conc

   subroutine fill_ice_thick(state_handle, buf)
      !! Grid-mean sea-ice thickness (m) at T-centres: mice/ICE_RHO_ICE
      !! (MOM6 effective-thickness convention) — the scheme-neutral
      !! aggregate `ice%vice` (see fill_ice_conc_thick_impl).  Registered by `register_default_diags`
      !! only when `[ocean.ice] enable`.  Public only for the unit-test
      !! suite.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. state%ice%is_init) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_ice_conc_thick_impl(size(state%ice%aice, 1), &
                                       size(state%ice%aice, 2), &
                                       state%metrics%wet_T, state%ice%aice, &
                                       state%ice%vice, .true., buf)
      end select
   end subroutine fill_ice_thick

   subroutine fill_ice_hs(state_handle, buf)
      !! CICE `hs`: grid-cell mean snow thickness (m) at T-centres,
      !! the scheme-neutral snow aggregate `ice%vsno`. Land/ghost = NaN.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. state%ice%is_init) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_ice_hs_impl(size(state%ice%vsno, 1), size(state%ice%vsno, 2), &
                               state%metrics%wet_T, state%ice%vsno, buf)
      end select
   end subroutine fill_ice_hs

   subroutine fill_ice_tsfc(state_handle, buf)
      !! `Tsfc`: aggregate surface temperature (degC).  Under SIS2: the
      !! ice-area-weighted mean of the per-category skin temperatures with
      !! the open-water share of the cell at the seawater freezing
      !! temperature (a cell-mean blend; it is NOT CICE's definition, which
      !! is the ice-area mean with the freezing point only where there is no
      !! ice, as `scheme = "cice"` computes).  Land/ghost = NaN, and so are
      !! cells under an ice shelf, where the ice has no freezing point.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (.not. state%ice%is_init) then
            call fill_zero_impl(buf)
            return
         end if
         if (cice_scheme_active(state)) then
            call cice_fill(state, CD_TSFC, buf)
            return
         end if
         if (allocated(state%ice%ice_mask)) then
            call fill_ice_tsfc_impl(state%ice%ncat, size(state%ice%m_ice, 1), &
                                    size(state%ice%m_ice, 2), state%ice%ice_mask, &
                                    state%ice%part_size, state%ice%m_ice, state%ice%tsurf_out, &
                                    state%ice%tfw_seam, buf)
         else
            call fill_ice_tsfc_impl(state%ice%ncat, size(state%ice%m_ice, 1), &
                                    size(state%ice%m_ice, 2), state%metrics%wet_T, &
                                    state%ice%part_size, state%ice%m_ice, state%ice%tsurf_out, &
                                    state%ice%tfw_seam, buf)
         end if
      end select
   end subroutine fill_ice_tsfc

   subroutine fill_ice_congel(state_handle, buf)
      !! CICE `congel`: basal congelation growth rate (cm/day), the
      !! window mass `m_congel_win` over the last thermo window.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (cice_scheme_active(state)) then
            call cice_fill(state, CD_CONGEL, buf)
            return
         end if
         call fill_ice_rate_src(state, state%ice%m_congel_win, 1.0_wp, buf)
      end select
   end subroutine fill_ice_congel

   subroutine fill_ice_frazil(state_handle, buf)
      !! CICE `frazil`: frazil growth rate (cm/day) from the per-cell
      !! frazil mass `m_frozen_diag` of the last thermo window.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (cice_scheme_active(state)) then
            call cice_fill(state, CD_FRAZIL, buf)
            return
         end if
         call fill_ice_rate_src(state, state%ice%m_frozen_diag, 1.0_wp, buf)
      end select
   end subroutine fill_ice_frazil

   subroutine fill_ice_snoice(state_handle, buf)
      !! CICE `snoice`: snow-ice (flooding) formation rate (cm/day).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (cice_scheme_active(state)) then
            call cice_fill(state, CD_SNOICE, buf)
            return
         end if
         call fill_ice_rate_src(state, state%ice%m_snoice_win, 1.0_wp, buf)
      end select
   end subroutine fill_ice_snoice

   subroutine fill_ice_meltt(state_handle, buf)
      !! CICE `meltt`: top ICE melt rate (cm/day; snow melt is excluded).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (cice_scheme_active(state)) then
            call cice_fill(state, CD_MELTT, buf)
            return
         end if
         call fill_ice_rate_src(state, state%ice%m_meltt_win, 1.0_wp, buf)
      end select
   end subroutine fill_ice_meltt

   subroutine fill_ice_meltb(state_handle, buf)
      !! CICE `meltb`: basal ICE melt rate (cm/day).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (cice_scheme_active(state)) then
            call cice_fill(state, CD_MELTB, buf)
            return
         end if
         call fill_ice_rate_src(state, state%ice%m_meltb_win, 1.0_wp, buf)
      end select
   end subroutine fill_ice_meltb

   subroutine fill_ice_meltl(state_handle, buf)
      !! CICE `meltl`: lateral melt rate (cm/day). This model has NO lateral
      !! melt scheme (CLOSURE_MATRIX: absent), so the field is identically 0
      !! on ice-covered wet cells -- registered so CICE-named notebooks read
      !! it, documented as a structural zero, never a computed quantity.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (cice_scheme_active(state)) then
            call cice_fill(state, CD_MELTL, buf)
            return
         end if
         call fill_ice_rate_src(state, state%ice%m_meltb_win, 0.0_wp, buf)
      end select
   end subroutine fill_ice_meltl

   subroutine fill_ice_dvidtt(state_handle, buf)
      !! CICE `dvidtt`: thermodynamic ice-volume tendency (cm/day),
      !! congel + frazil + snoice - meltt - meltb (the CICE identity; there
      !! is no ice sublimation term in this model's melt paths and no
      !! evaporation at all, so the identity is exact). The lateral term is
      !! structurally zero. Not the dynamics tendency (`dvidtd`, deferred).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      real(wp) :: scale
      select type (state => state_handle)
      class is (ocean_state_t)
         if (cice_scheme_active(state)) then
            call cice_fill(state, CD_DVIDTT, buf)
            return
         end if
         scale = ice_rate_scale(state%ice%dt_win)
         if (.not. state%ice%is_init) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_ice_dvidtt_impl(size(state%ice%m_congel_win, 1), &
                                   size(state%ice%m_congel_win, 2), state%metrics%wet_T, &
                                   state%ice%m_congel_win, state%ice%m_frozen_diag, &
                                   state%ice%m_snoice_win, state%ice%m_meltt_win, &
                                   state%ice%m_meltb_win, scale, buf)
      end select
   end subroutine fill_ice_dvidtt

   subroutine fill_ice_dvidtd(state_handle, buf)
      !! CICE `dvidtd`: dynamic ice-volume tendency (cm/day), `(vice_end - vice_after_thermo)/dt`.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_DVIDTD, buf)
      end select
   end subroutine fill_ice_dvidtd

   subroutine fill_ice_daidtt(state_handle, buf)
      !! CICE `daidtt`: thermodynamic ice-area tendency (%/day).  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_DAIDTT, buf)
      end select
   end subroutine fill_ice_daidtt

   subroutine fill_ice_daidtd(state_handle, buf)
      !! CICE `daidtd`: dynamic ice-area tendency (%/day).  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_DAIDTD, buf)
      end select
   end subroutine fill_ice_daidtd

   subroutine fill_ice_fswabs(state_handle, buf)
      !! CICE `fswabs_ai`: shortwave absorbed by snow, ice and the part passed to the ocean (W m-2, + down), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_FSWABS, buf)
      end select
   end subroutine fill_ice_fswabs

   subroutine fill_ice_fswthru(state_handle, buf)
      !! CICE `fswthru_ai`: shortwave through the ice into the ocean (W m-2, + down), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_FSWTHRU, buf)
      end select
   end subroutine fill_ice_fswthru

   subroutine fill_ice_albsni(state_handle, buf)
      !! CICE `albsni`: broadband snow/ice albedo (%), ice-area weighted.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_ALBSNI, buf)
      end select
   end subroutine fill_ice_albsni

   subroutine fill_ice_flwup(state_handle, buf)
      !! CICE `flwup_ai`: outgoing longwave (W m-2, NEGATIVE: + is downward), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_FLWUP, buf)
      end select
   end subroutine fill_ice_flwup

   subroutine fill_ice_fsens(state_handle, buf)
      !! CICE `fsens_ai`: sensible heat flux, + downward (W m-2), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_FSENS, buf)
      end select
   end subroutine fill_ice_fsens

   subroutine fill_ice_flat(state_handle, buf)
      !! CICE `flat_ai`: latent heat flux, + downward (W m-2), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_FLAT, buf)
      end select
   end subroutine fill_ice_flat

   subroutine fill_ice_fhocn(state_handle, buf)
      !! CICE `fhocn_ai`: heat flux ice to ocean, + into the ocean (W m-2), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_FHOCN, buf)
      end select
   end subroutine fill_ice_fhocn

   subroutine fill_ice_fresh(state_handle, buf)
      !! CICE `fresh_ai`: fresh-water flux ice to ocean, + into the ocean (cm/day water equivalent), per cell area.
      !! It includes the rain that falls through the ice, which the hand-off removes from the ocean's input under the
      !! prescribed atmosphere with `freshwater = "none"`.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_FRESH, buf)
      end select
   end subroutine fill_ice_fresh

   subroutine fill_ice_fsalt(state_handle, buf)
      !! CICE `fsalt_ai`: salt flux ice to ocean, + into the ocean (kg m-2 s-1), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_FSALT, buf)
      end select
   end subroutine fill_ice_fsalt

   subroutine fill_ice_evap(state_handle, buf)
      !! CICE `evap_ai`: evaporative water flux, + condensation (cm/day water equivalent), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_EVAP, buf)
      end select
   end subroutine fill_ice_evap

   subroutine fill_ice_evapi(state_handle, buf)
      !! CICE `evapi_ai`: evaporation (+ condensation) of the ICE part of `evap_ai` (cm/day water equivalent), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_EVAPI, buf)
      end select
   end subroutine fill_ice_evapi

   subroutine fill_ice_evaps(state_handle, buf)
      !! CICE `evaps_ai`: evaporation (+ condensation) of the SNOW part of `evap_ai` (cm/day water equivalent), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_EVAPS, buf)
      end select
   end subroutine fill_ice_evaps

   subroutine fill_fast_ind(state_handle, buf)
      !! `fast_ind`: 1 where the ice is landfast: slow and present on `indicator_days` of the last `indicator_window` days (see `rdb_ocean_diag_ice_fast`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fast_fill(state, FD_IND, buf)
      end select
   end subroutine fill_fast_ind

   subroutine fill_fast_hold(state_handle, buf)
      !! `fast_hold`: 1 where the ice of a flagged cell is stopped (see `rdb_ocean_diag_ice_fast`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fast_fill(state, FD_HOLD, buf)
      end select
   end subroutine fill_fast_hold

   subroutine fill_fast_hi(state_handle, buf)
      !! `fast_hi`: ice volume per cell area in stopped cells, 0 elsewhere (see `rdb_ocean_diag_ice_fast`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fast_fill(state, FD_HI, buf)
      end select
   end subroutine fill_fast_hi

   subroutine fill_fast_map(state_handle, buf)
      !! `fast_map`: landfast fraction of the observed map (see `rdb_ocean_diag_ice_fast`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fast_fill(state, FD_MAP, buf)
      end select
   end subroutine fill_fast_map

   subroutine fill_fast_open(state_handle, buf)
      !! `fast_open`: open-water fraction of the cells the map flags (see `rdb_ocean_diag_ice_fast`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fast_fill(state, FD_OPEN, buf)
      end select
   end subroutine fill_fast_open

   subroutine fill_fast_taux(state_handle, buf)
      !! `fast_taux`: x force of the ice on the solid earth per cell area (see `rdb_ocean_diag_ice_fast`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fast_fill(state, FD_TAUX, buf)
      end select
   end subroutine fill_fast_taux

   subroutine fill_fast_tauy(state_handle, buf)
      !! `fast_tauy`: y force of the ice on the solid earth per cell area (see `rdb_ocean_diag_ice_fast`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fast_fill(state, FD_TAUY, buf)
      end select
   end subroutine fill_fast_tauy

   subroutine fill_fast_prod(state_handle, buf)
      !! `fast_prod`: ice growth of the last completed day where it was a polynya day (see `rdb_ocean_diag_ice_fast`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fast_fill(state, FD_PROD, buf)
      end select
   end subroutine fill_fast_prod

   subroutine fill_ice_melts(state_handle, buf)
      !! CICE `melts`: top snow melt, snow thickness (cm/day), per cell area.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_MELTS, buf)
      end select
   end subroutine fill_ice_melts

   subroutine fill_ice_fswdn(state_handle, buf)
      !! CICE `fswdn_ai`: incoming shortwave on the ice, `sw_down*aice_init` (W m-2, + down); the denominator of the shortwave-weighted albedo.  Registered only under
      !! `[ocean.ice] scheme = "cice"` (see `rdb_ocean_diag_ice_cice`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call cice_fill(state, CD_FSWDN, buf)
      end select
   end subroutine fill_ice_fswdn

   pure function ice_rate_scale(dt_win) result(scale)
      !! Window mass (kg/m^2 of cell) -> cm/day rate factor:
      !! rate = m/(rho_ice*dt_win) [m/s] * 8.64e6 [cm/day per m/s].
      !! `dt_win <= 0` (no thermo window yet) gives 0 -- never a divide by 0.
      real(wp), intent(in) :: dt_win
      real(wp) :: scale
      if (dt_win > 0.0_wp) then
         scale = CM_DAY_PER_M_S/(ICE_RHO_ICE*dt_win)
      else
         scale = 0.0_wp
      end if
   end function ice_rate_scale

   subroutine fill_ice_rate_src(state, src, mult, buf)
      !! Shared host shim for the window-mass rate fills: `buf = mult *
      !! src * scale(dt_win)`, NaN on land/ghost (fill_ice_rate_impl).
      type(ocean_state_t), intent(in) :: state
      real(wp), intent(in) :: src(:, :)
      real(wp), intent(in) :: mult
      real(wp), intent(inout) :: buf(:, :, :)
      real(wp) :: scale
      if (.not. state%ice%is_init) then
         call fill_zero_impl(buf)
         return
      end if
      scale = mult*ice_rate_scale(state%ice%dt_win)
      call fill_ice_rate_impl(size(src, 1), size(src, 2), state%metrics%wet_T, src, scale, buf)
   end subroutine fill_ice_rate_src

   subroutine fill_atm_tas(state_handle, buf)
      !! Prescribed 2 m air temperature (K), straight passthrough of
      !! `atm_state_t%tas`. Registered by `register_default_diags` only
      !! when `[ocean.atm_forcing] enable`. Public only for the
      !! unit-test suite.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%tas, 1), size(state%atm%tas, 2), &
                                  state%atm%tas, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_tas

   subroutine fill_atm_huss(state_handle, buf)
      !! Prescribed 2 m specific humidity (1), straight passthrough of
      !! `atm_state_t%huss`. Gated as `fill_atm_tas`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%huss, 1), size(state%atm%huss, 2), &
                                  state%atm%huss, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_huss

   subroutine fill_atm_uas(state_handle, buf)
      !! Prescribed 10 m eastward wind (m/s), straight passthrough of
      !! `atm_state_t%uas`. Gated as `fill_atm_tas`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%uas, 1), size(state%atm%uas, 2), &
                                  state%atm%uas, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_uas

   subroutine fill_atm_vas(state_handle, buf)
      !! Prescribed 10 m northward wind (m/s), straight passthrough of
      !! `atm_state_t%vas`. Gated as `fill_atm_tas`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%vas, 1), size(state%atm%vas, 2), &
                                  state%atm%vas, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_vas

   subroutine fill_atm_psl(state_handle, buf)
      !! Prescribed sea-level pressure (Pa), straight passthrough of
      !! `atm_state_t%psl`. Gated as `fill_atm_tas`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%psl, 1), size(state%atm%psl, 2), &
                                  state%atm%psl, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_psl

   subroutine fill_atm_rlds(state_handle, buf)
      !! Prescribed downward longwave (W/m2), straight passthrough of
      !! `atm_state_t%rlds`. Gated as `fill_atm_tas`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%rlds, 1), size(state%atm%rlds, 2), &
                                  state%atm%rlds, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_rlds

   subroutine fill_atm_rsds(state_handle, buf)
      !! Prescribed downward shortwave (W/m2) -- the coszen-shaped (or,
      !! under `sw_interp="linear"`, plain-blended) FINAL field, straight
      !! passthrough of `atm_state_t%rsds`. Gated as `fill_atm_tas`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%rsds, 1), size(state%atm%rsds, 2), &
                                  state%atm%rsds, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_rsds

   subroutine fill_atm_prra(state_handle, buf)
      !! Prescribed liquid precipitation rate (kg/m2/s), straight
      !! passthrough of `atm_state_t%prra`. Gated as `fill_atm_tas`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%prra, 1), size(state%atm%prra, 2), &
                                  state%atm%prra, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_prra

   subroutine fill_atm_prsn(state_handle, buf)
      !! Prescribed solid (snow) precipitation rate (kg/m2/s), straight
      !! passthrough of `atm_state_t%prsn`. Gated as `fill_atm_tas`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%prsn, 1), size(state%atm%prsn, 2), &
                                  state%atm%prsn, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_prsn

   subroutine fill_atm_cosz(state_handle, buf)
      !! Step-mean cosine of the solar zenith angle, straight
      !! passthrough of `atm_state_t%cosz` -- stays 0 under
      !! `sw_interp="linear"` (never computed there). Gated as
      !! `fill_atm_tas` (`[ocean.atm_forcing] enable`, not
      !! `sw_interp`-specific -- a "linear" run simply reports 0).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
#ifndef RDB_NO_NETCDF
         if (.not. state%atm%enable) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_atm_field_impl(size(state%atm%cosz, 1), size(state%atm%cosz, 2), &
                                  state%atm%cosz, buf)
#else
         ! No `atm` slot without NetCDF (see `ocean_state_t`); never
         ! registered in that build, so this branch is unreachable.
         call fill_zero_impl(buf)
#endif
      end select
   end subroutine fill_atm_cosz

   subroutine fill_fw_net(state_handle, buf)
       !! Net open-ocean fresh-water mass flux the real-mass step spends (`sf%fw_net`, kg m-2 s-1,
       !! positive INTO the ocean; the assembled snapshot, MOM6 `PRCmE`). Registered only under
       !! `[ocean.forcing] freshwater = "mass"`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_atm_field_impl(size(state%surface_flux%fw_net, 1), &
                                  size(state%surface_flux%fw_net, 2), state%surface_flux%fw_net, buf)
      end select
   end subroutine fill_fw_net

   subroutine fill_fw_evap(state_handle, buf)
      !! Evaporation the ocean spends (kg m-2 s-1, <= 0 out of the ocean): `sf%evap`, or its interval
      !! mean at `dt_therm_ratio > 1`.
      !! Registered only under `freshwater = "mass"`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call surface_flux_diag_water_plane(state%surface_flux, SFW_EVAP, buf)
      end select
   end subroutine fill_fw_evap

   subroutine fill_fw_lprec(state_handle, buf)
      !! `sf%lprec` (kg m-2 s-1, >= 0), the open-water liquid precipitation component, or its
      !! interval mean at `dt_therm_ratio > 1`.
      !! Registered only under `freshwater = "mass"`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call surface_flux_diag_water_plane(state%surface_flux, SFW_LPREC, buf)
      end select
   end subroutine fill_fw_lprec

   subroutine fill_fw_fprec(state_handle, buf)
      !! `sf%fprec` (kg m-2 s-1, >= 0), the open-water frozen precipitation component, or its
      !! interval mean at `dt_therm_ratio > 1`.
      !! Registered only under `freshwater = "mass"`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call surface_flux_diag_water_plane(state%surface_flux, SFW_FPREC, buf)
      end select
   end subroutine fill_fw_fprec

   subroutine fill_fw_passdown(state_handle, buf)
      !! Number of layers below the first live one that supplied part of the last evaporative
      !! withdrawal (`ms%fw_passdown`; 0 where the top layer sufficed).  Registered only under
      !! `freshwater = "mass"`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_atm_field_impl(size(state%multilayer%fw_passdown, 1), &
                                  size(state%multilayer%fw_passdown, 2), &
                                  state%multilayer%fw_passdown, buf)
      end select
   end subroutine fill_fw_passdown

   pure subroutine fill_atm_field_impl(nx, ny, src, buf)
      !! Shared device kernel for the ten `atm_*` diagnostics: a plain
      !! elementwise copy into the `k=1` plane of `buf`. Explicit-shape
      !! throughout (CLAUDE.md `do-concurrent` dummy rule).
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: src(nx, ny)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nxl, nyl
      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      do concurrent(j=1:nyl, i=1:nxl)
         buf(i, j, 1) = src(i, j)
      end do
   end subroutine fill_atm_field_impl

   pure subroutine fill_ice_conc_thick_impl(nx, ny, wet_T, aice, vice, emit_thick, buf)
       !! Shared conc/thick device kernel: a wet-masked copy of the scheme-neutral cell aggregates
       !! (`ocean_sea_ice_t%aice` / `%vice`, filled by `ice_aggregates_fill`, which owns the
       !! category gather). `emit_thick=.false.` => buf = aice; `.true.` => buf = vice (grid-mean
       !! thickness, m). The scalar flag branch is constant-folded on the device.
       !!
       !! Land AND ghost cells (`wet_T <= 0.5`) write the IEEE NaN missing-data sentinel, as
       !! `fill_tracer_impl`: a plain 0.0 is a LEGAL value, so `diag_field_stats`'s finite-cell
       !! mean would count the ghost ring as "0% ice" ocean and dilute the mean
       !! (`test_fill_ice_conc_thick_nan_ghost`).
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: aice(nx, ny)
      real(wp), intent(in) :: vice(nx, ny)
      logical, intent(in) :: emit_thick
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = merge(vice(i, j), aice(i, j), emit_thick)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine fill_ice_conc_thick_impl

   pure subroutine fill_ice_rate_impl(nx, ny, wet_T, src, scale, buf)
      !! buf = scale * src on wet cells, the NaN sentinel on land/ghost
      !! (same convention as fill_ice_conc_thick_impl). Shared by the
      !! window-mass rate diagnostics.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: src(nx, ny)
      real(wp), intent(in) :: scale
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = scale*src(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine fill_ice_rate_impl

   pure subroutine fill_ice_dvidtt_impl(nx, ny, wet_T, congel, frazil, snoice, meltt, meltb, &
                                        scale, buf)
      !! buf = scale*(congel + frazil + snoice - meltt - meltb) on wet cells
      !! (the CICE thermodynamic volume-tendency identity), NaN elsewhere.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: congel(nx, ny), frazil(nx, ny), snoice(nx, ny)
      real(wp), intent(in) :: meltt(nx, ny), meltb(nx, ny)
      real(wp), intent(in) :: scale
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = scale*(congel(i, j) + frazil(i, j) + snoice(i, j) &
                                  - meltt(i, j) - meltb(i, j))
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine fill_ice_dvidtt_impl

   pure subroutine fill_ice_hs_impl(nx, ny, wet_T, vsno, buf)
      !! Grid-mean snow thickness: a wet-masked copy of the cell aggregate
      !! `vsno` (m).  NaN on land/ghost.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: vsno(nx, ny)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = vsno(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine fill_ice_hs_impl

   pure subroutine fill_ice_tsfc_impl(ncat, nx, ny, open_t, part_size, m_ice, tsurf, tfw, buf)
       !! Cell-mean aggregate surface temperature (SIS2 path; NOT the CICE definition, which is
       !! the ice-area mean): ice-covered categories (the column's own entry gate, m_ice >
       !! ICE_RHO_ICE*H_VANISHED) weighted by their area, plus the open-water share at the seawater
       !! freezing temperature `tfw`. ncat==1 is the lumped cell (one category, or `tfw` when the
       !! cell is ice-free). NaN where `open_t` is 0 (land, ghost, ice shelf).
      integer, intent(in) :: ncat, nx, ny
      real(wp), intent(in) :: open_t(nx, ny)
      real(wp), intent(in) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(in) :: m_ice(nx, ny, ncat)
      real(wp), intent(in) :: tsurf(nx, ny, ncat)
      real(wp), intent(in) :: tfw(nx, ny)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, c, nxl, nyl
      real(wp) :: t_ice, cover, qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl) local(c, t_ice, cover)
         if (open_t(i, j) > 0.5_wp) then
            t_ice = 0.0_wp
            cover = 0.0_wp
            do c = 1, ncat
               if (m_ice(i, j, c) > ICE_RHO_ICE*H_VANISHED) then
                  if (ncat == 1) then
                     t_ice = tsurf(i, j, c)
                     cover = 1.0_wp
                  else
                     t_ice = t_ice + part_size(i, j, c)*tsurf(i, j, c)
                     cover = cover + part_size(i, j, c)
                  end if
               end if
            end do
            if (ncat == 1) then
               if (cover > 0.0_wp) then
                  buf(i, j, 1) = t_ice
               else
                  buf(i, j, 1) = tfw(i, j)
               end if
            else
               buf(i, j, 1) = t_ice + max(0.0_wp, 1.0_wp - cover)*tfw(i, j)
            end if
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine fill_ice_tsfc_impl

   pure subroutine fill_zero_impl(buf)
      !! Device-side zero of `buf` — used when a fill's input is missing
      !! (e.g. tracer not registered) so the fold reads a defined value.
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: i, j, k, nx, ny, nz
      nx = size(buf, 1)
      ny = size(buf, 2)
      nz = size(buf, 3)
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = 0.0_wp
      end do
   end subroutine fill_zero_impl

   subroutine fill_u_centre(state_handle, buf)
      !! C-grid u-face → cell centre by simple 2-point average.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_u_centre_impl(state%multilayer%u_face_x_layer, buf)
      end select
   end subroutine fill_u_centre

   pure subroutine fill_u_centre_impl(u_face, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded);
      ! face-sized u_face(:,:,:) has nx+1 first dim, incompatible with cell-sized buf.
      real(wp), intent(in)    :: u_face(:, :, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      nx = min(size(buf, 1), size(u_face, 1) - 1)
      ny = min(size(buf, 2), size(u_face, 2))
      nz = min(size(buf, 3), size(u_face, 3))
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = 0.5_wp*(u_face(i, j, k) + u_face(i + 1, j, k))
      end do
   end subroutine fill_u_centre_impl

   subroutine fill_v_centre(state_handle, buf)
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_v_centre_impl(state%multilayer%v_face_y_layer, buf)
      end select
   end subroutine fill_v_centre

   pure subroutine fill_v_centre_impl(v_face, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded);
      ! face-sized v_face(:,:,:) has ny+1 second dim, incompatible with cell-sized buf.
      real(wp), intent(in)    :: v_face(:, :, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      nx = min(size(buf, 1), size(v_face, 1))
      ny = min(size(buf, 2), size(v_face, 2) - 1)
      nz = min(size(buf, 3), size(v_face, 3))
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = 0.5_wp*(v_face(i, j, k) + v_face(i, j + 1, k))
      end do
   end subroutine fill_v_centre_impl

   subroutine fill_ke(state_handle, buf)
      !! KE per cell on the C-grid: KE = 0.25·(u_W² + u_E² + v_S² + v_N²),
      !! the discrete C-grid KE-density (consistent with the Coriolis
      !! KE_ARAKAWA stencil).  Public only for the unit-test suite.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ke_impl(state%multilayer%u_face_x_layer, &
                           state%multilayer%v_face_y_layer, buf)
      end select
   end subroutine fill_ke

   pure subroutine fill_ke_impl(u_face, v_face, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded);
      ! face-sized arrays have nx+1/ny+1 first/second dims, incompatible with buf.
      real(wp), intent(in)    :: u_face(:, :, :), v_face(:, :, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      nx = min(size(buf, 1), size(u_face, 1) - 1, size(v_face, 1))
      ny = min(size(buf, 2), size(u_face, 2), size(v_face, 2) - 1)
      nz = min(size(buf, 3), size(u_face, 3), size(v_face, 3))
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = 0.25_wp*( &
                        u_face(i, j, k)*u_face(i, j, k) + &
                        u_face(i + 1, j, k)*u_face(i + 1, j, k) + &
                        v_face(i, j, k)*v_face(i, j, k) + &
                        v_face(i, j + 1, k)*v_face(i, j + 1, k))
      end do
   end subroutine fill_ke_impl

   subroutine remap_layer_to_z(state_handle, z_out, layer_buf, output_buf, is_extensive)
       !! Layer→fixed-z vertical remap, CONSERVATIVE (donor-cell overlap via `remap_column`,
       !! scheme `diag_remap_method`). `is_extensive=.false.` ⇒ INTENSIVE (thickness-weighted
       !! average of overlapping source layers); `.true.` ⇒ EXTENSIVE (thickness-integrated field:
       !! column integral redistributed across targets, Σ preserved when the z-grid spans H).
       !! `z_out(:)` = target INTERFACE depths (m, positive-down, shallow→deep, implicit 0
       !! surface); output cell m spans `[z_out(m-1), z_out(m)]`. Thicknesses are clipped to the
       !! column total H = Σ h_layer over the LIVE layers (exact conservation; a vanished layer
       !! carries zero weight, see `remap_layer_to_vcoord_impl`); below-seafloor cells read 0.
       !! k=1 bed, k=nz surface.
      !! Public only for the unit-test suite.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: z_out(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive

      select type (state => state_handle)
      class is (ocean_state_t)
         call remap_layer_to_vcoord(DIAG_VGRID_Z_FIXED, state%multilayer%h_layer, &
                                    z_out, layer_buf, output_buf, is_extensive)
      end select
   end subroutine remap_layer_to_z

   subroutine remap_layer_to_sigma(state_handle, levels, layer_buf, output_buf, is_extensive)
      !! Layer→fixed-sigma vertical remap (terrain-following output grid).
      !! `levels(:)` are cumulative sigma fractions (0..1, shallow→deep); the
      !! m-th output cell spans `[levels(m-1), levels(m)] * col_h`.  Same
      !! conservative donor-cell overlap as `remap_layer_to_z`; see its
      !! docstring for the intensive/extensive contract.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: levels(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive

      select type (state => state_handle)
      class is (ocean_state_t)
         call remap_layer_to_vcoord(DIAG_VGRID_SIGMA, state%multilayer%h_layer, &
                                    levels, layer_buf, output_buf, is_extensive)
      end select
   end subroutine remap_layer_to_sigma

   subroutine remap_layer_to_zstar(state_handle, levels, layer_buf, output_buf, is_extensive)
       !! Layer→fixed-z* vertical remap (SSH-tracking stretched-depth output grid). `levels(:)` are
       !! reference interface depths (m, positive-down, shallow→deep); the deepest is the reference
       !! total depth H_ref and the per-column grid is stretched by `col_h / H_ref`. Equal to
       !! `remap_layer_to_sigma` under uniform levels; a non-uniform (fine-near-surface) reference
       !! makes them differ. Same conservative donor-cell overlap; see `remap_layer_to_z` for the
       !! intensive/extensive contract.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: levels(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive

      select type (state => state_handle)
      class is (ocean_state_t)
         call remap_layer_to_vcoord(DIAG_VGRID_ZSTAR, state%multilayer%h_layer, &
                                    levels, layer_buf, output_buf, is_extensive)
      end select
   end subroutine remap_layer_to_zstar

   subroutine coord_remap_proc(coord, remap, face)
      !! Return the default remap procedure pointer for an output vgrid.
      !! Used by the registration path to attach the right conservative
      !! remap when a diagnostic selects a non-layer output coordinate.
      !! Null for LAYER / unknown (no remap needed).
      integer, intent(in) :: coord
      procedure(diag_remap_proc), pointer, intent(out) :: remap
      integer, intent(in), optional :: face
         !! `DIAG_FACE_U` / `DIAG_FACE_V`: the field is a transport through that face, which the
         !! density classes take from both cells beside it.  No effect on the other vgrids.
      if (present(face) .and. coord == DIAG_VGRID_DENSITY) then
         if (face == DIAG_FACE_U) then
            remap => remap_layer_to_density_u
            return
         end if
         if (face == DIAG_FACE_V) then
            remap => remap_layer_to_density_v
            return
         end if
      end if
      select case (coord)
      case (DIAG_VGRID_Z_FIXED)
         remap => remap_layer_to_z
      case (DIAG_VGRID_SIGMA)
         remap => remap_layer_to_sigma
      case (DIAG_VGRID_ZSTAR)
         remap => remap_layer_to_zstar
      case (DIAG_VGRID_DENSITY)
         remap => remap_layer_to_density
      case default
         remap => null()
      end select
   end subroutine coord_remap_proc

   subroutine set_diag_remap_flat(flag)
      !! Select the flat (`.true.`, default) or the per-column reference
      !! (`.false.`) kernel for the PCM / PLM / PPM diagnostic remap.  Test
      !! hook: the two must agree (`test_ocean_diag_remap`).
      logical, intent(in) :: flag
      diag_remap_flat = flag
   end subroutine set_diag_remap_flat

   subroutine diag_remap_workspace_ensure(nx, ny, n, nz_out)
       !! Lazily size + device-map the flat remap's scratch. GROW-ONLY in the vertical: a buffer at
       !! least as deep as the request is reused (the kernel takes explicit shapes, so spare levels
       !! are never touched), so time-mean diagnostics on output grids of different depth do not
       !! re-allocate + re-map every call. A no-op once large enough (four `size` tests per call).
      integer, intent(in) :: nx, ny, n, nz_out
      integer :: n_alloc, nz_out_alloc
      n_alloc = n
      nz_out_alloc = nz_out
      if (allocated(diag_remap_zo)) then
         if (size(diag_remap_zo, 1) == nx .and. size(diag_remap_zo, 2) == ny) then
            if (size(diag_remap_zo, 3) >= n .and. size(diag_remap_zn, 3) >= nz_out) return
            n_alloc = max(n, size(diag_remap_zo, 3))
            nz_out_alloc = max(nz_out, size(diag_remap_zn, 3))
         end if
         call diag_remap_workspace_cleanup()
      end if
      allocate (diag_remap_zo(nx, ny, n_alloc), diag_remap_zn(nx, ny, nz_out_alloc), &
                diag_remap_dzn(nx, ny, nz_out_alloc))
      diag_remap_zo = 0.0_wp
      diag_remap_zn = 0.0_wp
      diag_remap_dzn = 0.0_wp
      !$acc enter data copyin(diag_remap_zo, diag_remap_zn, diag_remap_dzn)
   end subroutine diag_remap_workspace_ensure

   subroutine diag_density_workspace_ensure(nx, ny, n, n_bin)
      !! Size and device-map the density classes' interface depths (exact shape; a new shape ends
      !! what a sharing window holds).
      integer, intent(in) :: nx, ny, n, n_bin
      if (allocated(diag_density_zo)) then
         if (all(shape(diag_density_zo) == [nx, ny, n]) .and. &
             all(shape(diag_density_zn) == [nx, ny, n_bin])) return
         call diag_density_workspace_cleanup()
      end if
      allocate (diag_density_zo(nx, ny, n), source=0.0_wp)
      allocate (diag_density_zn(nx, ny, n_bin), source=0.0_wp)
      allocate (diag_density_dzn(nx, ny, n_bin), source=0.0_wp)
      !$acc enter data copyin(diag_density_zo, diag_density_zn, diag_density_dzn)
   end subroutine diag_density_workspace_ensure

   subroutine diag_density_workspace_cleanup()
      !! Release the density classes' interface depths (idempotent).
      diag_density_ready = .false.
      if (.not. allocated(diag_density_zo)) return
      !$acc exit data delete(diag_density_zo, diag_density_zn, diag_density_dzn)
      deallocate (diag_density_zo, diag_density_zn, diag_density_dzn)
   end subroutine diag_density_workspace_cleanup

   subroutine diag_remap_share_begin()
      !! Open a sharing window: until `diag_remap_share_end` the caller keeps h, T, S and the
      !! levels of every output grid unchanged, so the density classes' interface depths are found
      !! at most once, and those of a depth-type grid once per run of outputs on it.
      diag_remap_share = .true.
      diag_remap_held = 0
      diag_density_ready = .false.
   end subroutine diag_remap_share_begin

   subroutine diag_remap_share_end()
      !! Close the sharing window: every later remap finds its depths anew.
      diag_remap_share = .false.
      diag_remap_held = 0
      diag_density_ready = .false.
   end subroutine diag_remap_share_end

   subroutine diag_remap_workspace_cleanup()
      !! Release the flat remap's scratch (engine teardown; idempotent).
      call diag_density_workspace_cleanup()
      diag_remap_held = 0
      if (.not. allocated(diag_remap_zo)) return
      !$acc exit data delete(diag_remap_zo, diag_remap_zn, diag_remap_dzn)
      deallocate (diag_remap_zo, diag_remap_zn, diag_remap_dzn)
   end subroutine diag_remap_workspace_cleanup

   subroutine diag_col_workspace_ensure(ncol, n, nwork, nlev, nblk)
      !! Workspace extents of a per-column remap with work columns of `n` cells over `ncol`
      !! columns, the shared pool made large enough for them, and the worker count.
      integer, intent(in) :: ncol, n
      integer, intent(out) :: nwork
      integer, intent(out) :: nlev, nblk
         !! Levels (`n + 2`) and blocks (one spare) of the `(WS_LANES, nlev, DC_NSLOT, nblk)`
         !! region the kernel views `col_pool` as.
      integer :: nw_ws
      nw_ws = diag_col_ws_nwork(ncol)
      nblk = nw_ws/WS_LANES + 1
      nlev = n + 2
      call column_pool_ensure(diag_col_ws_elems(ncol, n))
      nwork = max(1, min(nw_ws, ws_balanced_nwork(ncol, DC_NWORK_CAP)))
      if (diag_col_nwork_override > 0) then
         nwork = min(diag_col_nwork_override, (nblk - 1)*WS_LANES)
      end if
   end subroutine diag_col_workspace_ensure

   pure function diag_col_ws_nwork(ncol) result(nwork)
      !! Workers the per-column remap workspace holds for `ncol` columns (whole lanes, capped).
      integer, intent(in) :: ncol
      integer :: nwork
      nwork = min(DC_NWORK_CAP, ncol)
      nwork = ((nwork + WS_LANES - 1)/WS_LANES)*WS_LANES
   end function diag_col_ws_nwork

   pure function diag_col_ws_elems(ncol, n) result(nelem)
      !! Elements of the `(WS_LANES, n+2, DC_NSLOT, nwork/WS_LANES + 1)` pool region.
      integer, intent(in) :: ncol, n
      integer(int64) :: nelem
      nelem = int(WS_LANES*DC_NSLOT, int64)*(n + 2)*(diag_col_ws_nwork(ncol)/WS_LANES + 1)
   end function diag_col_ws_elems

   subroutine diag_col_workspace_reserve(ncol, n)
      !! Announce the per-column remap workspace (work columns of `n` cells over `ncol`
      !! columns) to the shared pool at setup, so the first diagnostic fire does not grow it.
      integer, intent(in) :: ncol, n
      call column_pool_reserve(diag_col_ws_elems(ncol, n))
   end subroutine diag_col_workspace_reserve

   subroutine set_diag_col_nwork(nwork)
      !! Test hook: run the per-column diagnostic remaps with `nwork` workers (`0` restores the
      !! balanced default).  The answers must not depend on it.
      integer, intent(in) :: nwork
      diag_col_nwork_override = max(nwork, 0)
   end subroutine set_diag_col_nwork

   subroutine remap_layer_to_vcoord(coord_type, h_layer, levels, layer_buf, output_buf, &
                                    is_extensive)
      !! Host-side dispatch of the conservative layer→output-coordinate
      !! remap.  PCM / PLM / PPM go through the flat column-walk
      !! kernel (`remap_overlap_flat_impl`); PPM_H4, a column of
      !! fewer than three work layers, mismatched buffer shapes and
      !! `set_diag_remap_flat(.false.)` take the per-column
      !! `remap_layer_to_vcoord_impl`.
      ! assumed-shape-ok: host dispatcher, no kernel here — the flat impl is explicit-shape.
      integer, intent(in)    :: coord_type
      real(wp), intent(in)    :: h_layer(:, :, :)
      real(wp), intent(in)    :: levels(:)
      real(wp), intent(in)    :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in)    :: is_extensive
      integer :: nx, ny, nz, nz_out, n, nwork, nlev, nblk
      logical :: flat
      nx = size(layer_buf, 1)
      ny = size(layer_buf, 2)
      nz = size(layer_buf, 3)
      nz_out = size(levels)
      n = max(nz, nz_out)
      flat = diag_remap_flat .and. n >= 3 .and. nz_out >= 1 .and. &
             (diag_remap_method == REMAP_PCM .or. diag_remap_method == REMAP_PLM .or. &
              diag_remap_method == REMAP_PPM) .and. &
             size(h_layer, 1) == nx .and. size(h_layer, 2) == ny .and. &
             size(h_layer, 3) == nz .and. size(output_buf, 1) == nx .and. &
             size(output_buf, 2) == ny .and. size(output_buf, 3) == nz_out
      if (flat) then
         call vcoord_interfaces_ensure(coord_type, nx, ny, nz, nz_out, n, h_layer, levels)
         call remap_overlap_flat_impl(nx, ny, nz, nz_out, n, h_layer, layer_buf, output_buf, &
                                      is_extensive, diag_remap_method, diag_mask_vanished, &
                                      DIAG_MISSING_VALUE, diag_remap_zo, diag_remap_zn, &
                                      diag_remap_dzn)
      else
         call diag_col_workspace_ensure(nx*ny, n, nwork, nlev, nblk)
         call remap_layer_to_vcoord_impl(coord_type, nx, ny, nz, nz_out, size(h_layer, 1), &
                                         size(h_layer, 2), size(h_layer, 3), size(output_buf, 1), &
                                         size(output_buf, 2), size(output_buf, 3), h_layer, &
                                         levels, layer_buf, output_buf, &
                                         is_extensive, diag_remap_method, diag_mask_vanished, &
                                         DIAG_MISSING_VALUE, nwork, nlev, nblk, col_pool)
      end if
   end subroutine remap_layer_to_vcoord

   subroutine vcoord_interfaces_ensure(coord_type, nx, ny, nz, nz_out, n, h_layer, levels)
      !! Interface depths of a depth-type output grid in `diag_remap_zo` / `zn` / `dzn`, found again
      !! unless this sharing window already holds them.
      integer, intent(in) :: coord_type, nx, ny, nz, nz_out, n
      real(wp), intent(in) :: h_layer(nx, ny, nz), levels(nz_out)
      call diag_remap_workspace_ensure(nx, ny, n, nz_out)
      if (diag_remap_held == coord_type) return
      call vcoord_interfaces_flat_impl(coord_type, nx, ny, nz, nz_out, n, h_layer, levels, &
                                       diag_remap_zo, diag_remap_zn, diag_remap_dzn)
      diag_remap_held = merge(coord_type, 0, diag_remap_share)
   end subroutine vcoord_interfaces_ensure

   pure function diag_remap_src_q(nx, ny, nz, i, j, kw, h_layer, layer_buf, is_extensive) &
      result(q)
      !$acc routine seq
      !! Source value of TOP-DOWN work layer `kw` (state layer `nz-kw+1`)
      !! as the remap sees it: 0 for a vanished layer (zero weight, its
      !! buffer value — possibly the NaN sentinel — is never read) and for
      !! the zero-thickness padding `kw > nz`; an extensive field is
      !! divided by the thickness (integral → concentration).
      !!
      !! The cell indices are `value` dummies: nvfortran passes a
      !! `do concurrent` index by reference as its lower bound when the index
      !! has no other use in the loop body.
      integer, intent(in) :: nx, ny, nz
      integer, value :: i, j, kw
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: layer_buf(nx, ny, nz)
      logical, intent(in) :: is_extensive
      real(wp) :: q, h
      q = 0.0_wp
      if (kw > nz) return
      h = h_layer(i, j, nz - kw + 1)
      if (rdb_vl_is_live(h)) then
         q = layer_buf(i, j, nz - kw + 1)
         if (is_extensive) then
            if (h > 1.0e-12_wp) then
               q = q/h
            else
               q = 0.0_wp
            end if
         end if
      end if
   end function diag_remap_src_q

   pure subroutine vcoord_interfaces_flat_impl(coord_type, nx, ny, nz, nz_out, n, h_layer, levels, &
                                               zo, zn, dzn)
      !! Interface depths of a depth-type output grid, for `remap_overlap_flat_impl`: together they
      !! have the contract of `remap_layer_to_vcoord_impl` (source masking, target clipping, padding
      !! to `n = max(nz, nz_out)`, missing-value rules; read that docstring), without its
      !! column workspace. The depths depend on the thickness and the levels
      !! only, so fields on one grid can share them. **Equivalence:** identical, except a target
      !! cell clipped at the column bottom may differ by an ulp (gate: `test_ocean_diag_remap`, flat
      !! vs column).
      integer, intent(in)    :: coord_type
      integer, intent(in)    :: nx, ny, nz, nz_out, n
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: levels(nz_out)
      real(wp), intent(inout) :: zo(nx, ny, n)
         !! Source interface below work layer `k` (top-down).
      real(wp), intent(inout) :: zn(nx, ny, nz_out)
         !! Target interface below output cell `m`.
      real(wp), intent(inout) :: dzn(nx, ny, nz_out)
         !! Clipped target thickness.
      integer :: i, j, k, m
      real(wp) :: href, acc, h, col_h, lvl_scale, zf_prev, zf, dz, zacc

      href = levels(nz_out)   ! ZSTAR reference total depth (deepest interface)

      do concurrent(j=1:ny, i=1:nx) &
         local(k, m, acc, h, col_h, lvl_scale, zf_prev, zf, dz, zacc)
         acc = 0.0_wp
         do k = 1, n
            if (k <= nz) then
               h = h_layer(i, j, nz - k + 1)
               if (.not. rdb_vl_is_live(h)) h = 0.0_wp
               acc = acc + h
            end if
            zo(i, j, k) = acc
         end do
         col_h = acc
         if (coord_type == DIAG_VGRID_SIGMA) then
            lvl_scale = col_h
         else if (coord_type == DIAG_VGRID_ZSTAR) then
            if (href > 1.0e-12_wp) then
               lvl_scale = col_h/href
            else
               lvl_scale = 1.0_wp
            end if
         else   ! DIAG_VGRID_Z_FIXED: levels are absolute depths
            lvl_scale = 1.0_wp
         end if
         zf_prev = 0.0_wp
         zacc = 0.0_wp
         do m = 1, nz_out
            zf = min(max(levels(m)*lvl_scale, 0.0_wp), col_h)
            dz = zf - zf_prev
            if (dz < 0.0_wp) dz = 0.0_wp
            dzn(i, j, m) = dz
            zacc = zacc + dz
            zn(i, j, m) = zacc
            zf_prev = zf
         end do
      end do
   end subroutine vcoord_interfaces_flat_impl

   pure subroutine remap_overlap_flat_impl(nx, ny, nz, nz_out, n, h_layer, layer_buf, output_buf, &
                                           is_extensive, method, mask_vanished, missing, zo, zn, dzn)
      !! Overlap integral of the flat remaps (PCM / PLM / PPM), one thread per column.  Source cells
      !! and targets are both ordered top-down, so one walk down the column meets every overlapping
      !! pair: a source value is read once and a cell reconstructed once, whatever the number of
      !! targets it reaches.  Each target sums its pairs in the order of
      !! `remap_column_{pcm,plm,ppm}`.  Shared by the depth and the density outputs.
      integer, intent(in)    :: nx, ny, nz, nz_out, n
         !! `n >= 3`.
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: layer_buf(nx, ny, nz)
      real(wp), intent(inout) :: output_buf(nx, ny, nz_out)
      logical, intent(in)    :: is_extensive
      integer, intent(in)    :: method
      logical, intent(in)    :: mask_vanished
      real(wp), intent(in)    :: missing
      real(wp), intent(in)    :: zo(nx, ny, n)
         !! Source interface below work layer `k` (top-down, not decreasing).
      real(wp), intent(in)    :: zn(nx, ny, nz_out)
         !! Target interface below output cell `m` (not decreasing).
      real(wp), intent(in)    :: dzn(nx, ny, nz_out)
         !! Target thickness.
      integer :: i, j, m, ko
      real(wp) :: dz, zn_lo, zn_hi, zo_lo, zo_hi, overlap, integral, dzo, qn
      real(wp) :: xi_lo, xi_hi, qm2, qm1, q0, qp1, qp2, q_l, q_r, q_6, slope

      do concurrent(j=1:ny, i=1:nx) &
         local(m, ko, dz, zn_lo, zn_hi, zo_lo, zo_hi, overlap, integral, dzo, qn, &
               xi_lo, xi_hi, qm2, qm1, q0, qp1, qp2, q_l, q_r, q_6, slope)
         ! Above the first source cell; the walk below steps into it.
         ko = 0
         zo_lo = 0.0_wp
         zo_hi = 0.0_wp
         dzo = 0.0_wp
         qm2 = 0.0_wp
         qm1 = 0.0_wp
         q0 = 0.0_wp
         qp1 = diag_remap_src_q(nx, ny, nz, i, j, 1, h_layer, layer_buf, is_extensive)
         qp2 = diag_remap_src_q(nx, ny, nz, i, j, 2, h_layer, layer_buf, is_extensive)
         q_l = 0.0_wp
         q_r = 0.0_wp
         q_6 = 0.0_wp
         slope = 0.0_wp
         zn_hi = 0.0_wp
         do m = 1, nz_out
            dz = dzn(i, j, m)
            zn_lo = zn_hi
            zn_hi = zn(i, j, m)
            qn = 0.0_wp
            if (dz > 0.0_wp) then
               integral = 0.0_wp
               do
                  ! ---- source cell ko inside target m ----
                  if (zo_hi > zn_lo) then
                     overlap = min(zn_hi, zo_hi) - max(zn_lo, zo_lo)
                     if (overlap > 0.0_wp) then
                        if (method == REMAP_PCM .or. .not. dzo > 0.0_wp) then
                           integral = integral + q0*overlap
                        else
                           xi_lo = (max(zn_lo, zo_lo) - zo_lo)/dzo
                           xi_hi = (min(zn_hi, zo_hi) - zo_lo)/dzo
                           if (method == REMAP_PLM) then
                              integral = integral + overlap*(q0 + slope*(xi_lo + xi_hi - 1.0_wp))
                           else
                              integral = integral + dzo*( &
                                         (xi_hi - xi_lo)*q_l &
                                         + 0.5_wp*(xi_hi*xi_hi - xi_lo*xi_lo)*(q_r - q_l + q_6) &
                                         - (xi_hi*xi_hi*xi_hi - xi_lo*xi_lo*xi_lo)*q_6/3.0_wp)
                           end if
                        end if
                     end if
                     if (zo_hi > zn_hi) exit   ! the cell goes on into the next target
                  end if
                  if (ko == n) exit
                  ! ---- step down to the next source cell ----
                  ko = ko + 1
                  zo_lo = zo_hi
                  zo_hi = zo(i, j, ko)
                  dzo = 0.0_wp
                  if (ko <= nz) then
                     dzo = h_layer(i, j, nz - ko + 1)
                     if (.not. rdb_vl_is_live(dzo)) dzo = 0.0_wp
                  end if
                  qm2 = qm1
                  qm1 = q0
                  q0 = qp1
                  qp1 = qp2
                  qp2 = diag_remap_src_q(nx, ny, nz, i, j, ko + 2, h_layer, layer_buf, is_extensive)
                  if (dzo > 0.0_wp) then
                     if (method == REMAP_PLM) then
                        slope = diag_plm_slope(ko, n, qm1, q0, qp1)
                     else if (method == REMAP_PPM) then
                        call diag_ppm_edges(ko, n, qm2, qm1, q0, qp1, qp2, q_l, q_r, q_6)
                     end if
                  end if
               end do
               qn = integral/dz
            end if
            if (mask_vanished .and. dz <= VANISHED_TARGET_FLOOR) then
               output_buf(i, j, m) = missing
            else if (is_extensive) then
               output_buf(i, j, m) = qn*dz
            else
               output_buf(i, j, m) = qn
            end if
         end do
      end do
   end subroutine remap_overlap_flat_impl

   subroutine fold_group_to_z(state_handle, levels, nf, b1, b2, b3, b4, dt, a1, a2, a3, a4, done)
      !! `diag_fold_group_proc` for `remap_layer_to_z`: PPM through the flat kernel only.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: levels(:)
      integer, intent(in) :: nf
      ! assumed-shape-ok: host dispatcher, no kernel here - the flat impl is explicit-shape.
      real(wp), intent(in) :: b1(:, :, :), b2(:, :, :), b3(:, :, :), b4(:, :, :)
      real(wp), intent(in) :: dt
      real(wp), intent(inout) :: a1(:, :, :), a2(:, :, :), a3(:, :, :), a4(:, :, :)
      logical, intent(out) :: done
      integer :: nx, ny, nz, nz_out, n

      done = .false.
      nx = size(b1, 1)
      ny = size(b1, 2)
      nz = size(b1, 3)
      nz_out = size(levels)
      n = max(nz, nz_out)
      if (.not. diag_remap_flat .or. diag_remap_method /= REMAP_PPM .or. n < 3 .or. nz_out < 1) return
      if (any(shape(a1) /= [nx, ny, nz_out])) return
      select type (state => state_handle)
      class is (ocean_state_t)
         if (any(shape(state%multilayer%h_layer) /= [nx, ny, nz])) return
         call vcoord_interfaces_ensure(DIAG_VGRID_Z_FIXED, nx, ny, nz, nz_out, n, &
                                       state%multilayer%h_layer, levels)
         call fold_group_ppm_impl(nx, ny, nz, nz_out, n, nf, state%multilayer%h_layer, b1, b2, b3, b4, &
                                  dt, a1, a2, a3, a4, diag_mask_vanished, DIAG_MISSING_VALUE, &
                                  diag_remap_zo, diag_remap_zn, diag_remap_dzn)
         done = .true.
      end select
   end subroutine fold_group_to_z

   pure subroutine fold_group_ppm_impl(nx, ny, nz, nz_out, n, nf, h_layer, b1, b2, b3, b4, &
                                       dt, a1, a2, a3, a4, mask_vanished, missing, zo, zn, dzn)
      !! The walk of `remap_overlap_flat_impl` (PPM, intensive) for `nf` = 2 to 4 fields at once,
      !! adding `dt` times each target value to that field's running sum by the rules of a time mean:
      !! a missing sample makes the cell missing for the window.  Thickness and depths are read once,
      !! and nothing is written that is only read back.  Variables `*_1` to `*_4` belong to the
      !! fields; scalars, because a `local()` array would live in GPU stack memory.
      integer, intent(in) :: nx, ny, nz, nz_out, n
         !! `n >= 3`.
      integer, intent(in) :: nf
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: b1(nx, ny, nz), b2(nx, ny, nz), b3(nx, ny, nz), b4(nx, ny, nz)
      real(wp), intent(in) :: dt
      real(wp), intent(inout) :: a1(nx, ny, nz_out), a2(nx, ny, nz_out)
      real(wp), intent(inout) :: a3(nx, ny, nz_out), a4(nx, ny, nz_out)
      logical, intent(in) :: mask_vanished
      real(wp), intent(in) :: missing
      real(wp), intent(in) :: zo(nx, ny, n), zn(nx, ny, nz_out), dzn(nx, ny, nz_out)
         !! As in `remap_overlap_flat_impl`.
      integer :: i, j, m, ko, k
      logical :: gone
      real(wp) :: dz, zn_lo, zn_hi, zo_lo, zo_hi, overlap, dzo, h, xi_lo, xi_hi, w1, w2, w3
      real(wp) :: qm2_1, qm1_1, q0_1, qp1_1, qp2_1, ql_1, qr_1, q6_1, sum_1
      real(wp) :: qm2_2, qm1_2, q0_2, qp1_2, qp2_2, ql_2, qr_2, q6_2, sum_2
      real(wp) :: qm2_3, qm1_3, q0_3, qp1_3, qp2_3, ql_3, qr_3, q6_3, sum_3
      real(wp) :: qm2_4, qm1_4, q0_4, qp1_4, qp2_4, ql_4, qr_4, q6_4, sum_4

      do concurrent(j=1:ny, i=1:nx) &
         local(m, ko, k, gone, dz, zn_lo, zn_hi, zo_lo, zo_hi, overlap, dzo, h, xi_lo, xi_hi, w1, w2, w3, &
               qm2_1, qm1_1, q0_1, qp1_1, qp2_1, ql_1, qr_1, q6_1, sum_1, &
               qm2_2, qm1_2, q0_2, qp1_2, qp2_2, ql_2, qr_2, q6_2, sum_2, &
               qm2_3, qm1_3, q0_3, qp1_3, qp2_3, ql_3, qr_3, q6_3, sum_3, &
               qm2_4, qm1_4, q0_4, qp1_4, qp2_4, ql_4, qr_4, q6_4, sum_4)
         ! Above the first source cell; the walk below steps into it.
         ko = 0
         zo_lo = 0.0_wp
         zo_hi = 0.0_wp
         zn_hi = 0.0_wp
         dzo = 0.0_wp
         qm2_1 = 0.0_wp
         qm1_1 = 0.0_wp
         q0_1 = 0.0_wp
         qp1_1 = 0.0_wp
         qp2_1 = 0.0_wp
         ql_1 = 0.0_wp
         qr_1 = 0.0_wp
         q6_1 = 0.0_wp
         qm2_2 = 0.0_wp
         qm1_2 = 0.0_wp
         q0_2 = 0.0_wp
         qp1_2 = 0.0_wp
         qp2_2 = 0.0_wp
         ql_2 = 0.0_wp
         qr_2 = 0.0_wp
         q6_2 = 0.0_wp
         qm2_3 = 0.0_wp
         qm1_3 = 0.0_wp
         q0_3 = 0.0_wp
         qp1_3 = 0.0_wp
         qp2_3 = 0.0_wp
         ql_3 = 0.0_wp
         qr_3 = 0.0_wp
         q6_3 = 0.0_wp
         qm2_4 = 0.0_wp
         qm1_4 = 0.0_wp
         q0_4 = 0.0_wp
         qp1_4 = 0.0_wp
         qp2_4 = 0.0_wp
         ql_4 = 0.0_wp
         qr_4 = 0.0_wp
         q6_4 = 0.0_wp
         if (rdb_vl_is_live(h_layer(i, j, nz))) then
            qp1_1 = b1(i, j, nz)
            qp1_2 = b2(i, j, nz)
            if (nf >= 3) qp1_3 = b3(i, j, nz)
            if (nf >= 4) qp1_4 = b4(i, j, nz)
         end if
         if (nz > 1) then
            if (rdb_vl_is_live(h_layer(i, j, nz - 1))) then
               qp2_1 = b1(i, j, nz - 1)
               qp2_2 = b2(i, j, nz - 1)
               if (nf >= 3) qp2_3 = b3(i, j, nz - 1)
               if (nf >= 4) qp2_4 = b4(i, j, nz - 1)
            end if
         end if
         do m = 1, nz_out
            dz = dzn(i, j, m)
            zn_lo = zn_hi
            zn_hi = zn(i, j, m)
            sum_1 = 0.0_wp
            sum_2 = 0.0_wp
            sum_3 = 0.0_wp
            sum_4 = 0.0_wp
            if (dz > 0.0_wp) then
               do
                  ! ---- source cell ko inside target m ----
                  if (zo_hi > zn_lo) then
                     overlap = min(zn_hi, zo_hi) - max(zn_lo, zo_lo)
                     if (overlap > 0.0_wp) then
                        if (dzo > 0.0_wp) then
                           xi_lo = (max(zn_lo, zo_lo) - zo_lo)/dzo
                           xi_hi = (min(zn_hi, zo_hi) - zo_lo)/dzo
                           w1 = xi_hi - xi_lo
                           w2 = xi_hi*xi_hi - xi_lo*xi_lo
                           w3 = xi_hi*xi_hi*xi_hi - xi_lo*xi_lo*xi_lo
                           sum_1 = sum_1 + diag_ppm_overlap(dzo, w1, w2, w3, ql_1, qr_1, q6_1)
                           sum_2 = sum_2 + diag_ppm_overlap(dzo, w1, w2, w3, ql_2, qr_2, q6_2)
                           if (nf >= 3) sum_3 = sum_3 + diag_ppm_overlap(dzo, w1, w2, w3, ql_3, qr_3, q6_3)
                           if (nf >= 4) sum_4 = sum_4 + diag_ppm_overlap(dzo, w1, w2, w3, ql_4, qr_4, q6_4)
                        else
                           sum_1 = sum_1 + q0_1*overlap
                           sum_2 = sum_2 + q0_2*overlap
                           if (nf >= 3) sum_3 = sum_3 + q0_3*overlap
                           if (nf >= 4) sum_4 = sum_4 + q0_4*overlap
                        end if
                     end if
                     if (zo_hi > zn_hi) exit   ! the cell goes on into the next target
                  end if
                  if (ko == n) exit
                  ! ---- step down to the next source cell ----
                  ko = ko + 1
                  zo_lo = zo_hi
                  zo_hi = zo(i, j, ko)
                  dzo = 0.0_wp
                  if (ko <= nz) then
                     dzo = h_layer(i, j, nz - ko + 1)
                     if (.not. rdb_vl_is_live(dzo)) dzo = 0.0_wp
                  end if
                  qm2_1 = qm1_1
                  qm1_1 = q0_1
                  q0_1 = qp1_1
                  qp1_1 = qp2_1
                  qp2_1 = 0.0_wp
                  qm2_2 = qm1_2
                  qm1_2 = q0_2
                  q0_2 = qp1_2
                  qp1_2 = qp2_2
                  qp2_2 = 0.0_wp
                  qm2_3 = qm1_3
                  qm1_3 = q0_3
                  q0_3 = qp1_3
                  qp1_3 = qp2_3
                  qp2_3 = 0.0_wp
                  qm2_4 = qm1_4
                  qm1_4 = q0_4
                  q0_4 = qp1_4
                  qp1_4 = qp2_4
                  qp2_4 = 0.0_wp
                  k = nz - ko - 1   ! state layer of work layer ko + 2
                  h = 0.0_wp
                  if (k >= 1) h = h_layer(i, j, k)
                  if (rdb_vl_is_live(h)) then
                     qp2_1 = b1(i, j, k)
                     qp2_2 = b2(i, j, k)
                     if (nf >= 3) qp2_3 = b3(i, j, k)
                     if (nf >= 4) qp2_4 = b4(i, j, k)
                  end if
                  if (dzo > 0.0_wp) then
                     call diag_ppm_edges(ko, n, qm2_1, qm1_1, q0_1, qp1_1, qp2_1, ql_1, qr_1, q6_1)
                     call diag_ppm_edges(ko, n, qm2_2, qm1_2, q0_2, qp1_2, qp2_2, ql_2, qr_2, q6_2)
                     if (nf >= 3) call diag_ppm_edges(ko, n, qm2_3, qm1_3, q0_3, qp1_3, qp2_3, ql_3, qr_3, q6_3)
                     if (nf >= 4) call diag_ppm_edges(ko, n, qm2_4, qm1_4, q0_4, qp1_4, qp2_4, ql_4, qr_4, q6_4)
                  end if
               end do
               sum_1 = sum_1/dz
               sum_2 = sum_2/dz
               sum_3 = sum_3/dz
               sum_4 = sum_4/dz
            end if
            gone = mask_vanished .and. dz <= VANISHED_TARGET_FLOOR
            a1(i, j, m) = diag_fold_mean(a1(i, j, m), sum_1, dt, gone, missing)
            a2(i, j, m) = diag_fold_mean(a2(i, j, m), sum_2, dt, gone, missing)
            if (nf >= 3) a3(i, j, m) = diag_fold_mean(a3(i, j, m), sum_3, dt, gone, missing)
            if (nf >= 4) a4(i, j, m) = diag_fold_mean(a4(i, j, m), sum_4, dt, gone, missing)
         end do
      end do
   end subroutine fold_group_ppm_impl

   pure function diag_ppm_overlap(dzo, w1, w2, w3, q_l, q_r, q_6) result(part)
      !$acc routine seq
      !! Integral of a source cell's parabola over the part of the cell between `xi_lo` and `xi_hi`;
      !! `w1`, `w2`, `w3` are the differences of the first, second and third powers of those.
      real(wp), value :: dzo, w1, w2, w3, q_l, q_r, q_6
      real(wp) :: part
      part = dzo*(w1*q_l + 0.5_wp*w2*(q_r - q_l + q_6) - w3*q_6/3.0_wp)
   end function diag_ppm_overlap

   pure function diag_fold_mean(a, q, dt, gone, missing) result(a_new)
      !$acc routine seq
      !! Running sum `a` after a sample `q` that stands for `dt`; `gone`: the target holds no water.
      real(wp), value :: a, q, dt, missing
      logical, value :: gone
      real(wp) :: a_new
      if (gone .or. q == missing .or. a == missing) then
         a_new = missing
      else
         a_new = a + q*dt
      end if
   end function diag_fold_mean

   pure function diag_plm_slope(ko, n, qm1, q0, qp1) result(slope)
      !$acc routine seq
      !! Minmod half-difference of source cell `ko` of `n`; the two end cells are PCM.
      integer, value :: ko, n
      real(wp), value :: qm1, q0, qp1
      real(wp) :: slope, dq_l, dq_r
      slope = 0.0_wp
      if (ko > 1 .and. ko < n) then
         dq_l = q0 - qm1
         dq_r = qp1 - q0
         if (dq_l*dq_r > 0.0_wp) then
            slope = 0.5_wp*sign(min(abs(dq_l), abs(dq_r)), dq_l)
         end if
      end if
   end function diag_plm_slope

   pure subroutine diag_ppm_edges(ko, n, qm2, qm1, q0, qp1, qp2, q_l, q_r, q_6)
      !$acc routine seq
      !! Limited PPM parabola of source cell `ko` of `n` from its five-cell stencil: edge values
      !! `q_l`, `q_r` and curvature `q_6`.  A neighbour outside `1..n` is not used.
      integer, value :: ko, n
      real(wp), value :: qm2, qm1, q0, qp1, qp2
      real(wp), intent(out) :: q_l, q_r, q_6
      real(wp) :: e_l, e_r, q_min, q_max, dq, dq_l, dq_r
      ! ---- unlimited edges.  Edge k|k+1 is the two-cell mean at k = 1 and k = n-1, the 4th-order
      ! (7/12, -1/12) value elsewhere; the column ends are PCM. ----
      if (ko == 1) then
         e_l = q0
      else if (ko == 2 .or. ko == n) then
         e_l = 0.5_wp*(qm1 + q0)
      else
         e_l = (7.0_wp/12.0_wp)*(qm1 + q0) - (1.0_wp/12.0_wp)*(qm2 + qp1)
      end if
      if (ko == n) then
         e_r = q0
      else if (ko == 1 .or. ko == n - 1) then
         e_r = 0.5_wp*(q0 + qp1)
      else
         e_r = (7.0_wp/12.0_wp)*(q0 + qp1) - (1.0_wp/12.0_wp)*(qm1 + qp2)
      end if
      ! ---- Colella-Woodward monotonicity limiting ----
      q_min = q0
      q_max = q0
      if (ko > 1) then
         q_min = min(q_min, qm1)
         q_max = max(q_max, qm1)
      end if
      if (ko < n) then
         q_min = min(q_min, qp1)
         q_max = max(q_max, qp1)
      end if
      q_l = max(q_min, min(q_max, e_l))
      q_r = max(q_min, min(q_max, e_r))
      dq = q_r - q_l
      dq_l = q0 - q_l
      dq_r = q_r - q0
      if (dq_l*dq_r <= 0.0_wp) then
         q_l = q0
         q_r = q0
      else
         q_6 = 6.0_wp*q0 - 3.0_wp*(q_l + q_r)
         if (abs(q_6) > abs(dq)) then
            if (q_6*dq > 0.0_wp) then
               q_l = 3.0_wp*q0 - 2.0_wp*q_r
            else
               q_r = 3.0_wp*q0 - 2.0_wp*q_l
            end if
         end if
      end if
      q_6 = 6.0_wp*q0 - 3.0_wp*(q_l + q_r)
   end subroutine diag_ppm_edges

   pure subroutine remap_layer_to_vcoord_impl(coord_type, nx, ny, nz, nz_out, hx, hy, hz, &
                                              ox, oy, oz, h_layer, levels, layer_buf, &
                                              output_buf, is_extensive, method, &
                                              mask_vanished, missing, nwork, nzw, nblk, ws)
      !! Per-column conservative layer→output-coordinate remap, `do concurrent` over (j, i). Builds
      !! the source column top-down, clips the target cells from `levels` to the column total, then
      !! runs the donor-cell overlap integral on `n = max(nz, nz_out)` padded interfaces. Extensive
      !! fields divide by thickness in and multiply out (column integral preserved).
      !! `coord_type`: `Z_FIXED` absolute depths (m, positive down); `SIGMA` fractions (0..1) of
      !! `col_h`; `ZSTAR` reference depths scaled by `col_h/H_ref`.
      !! Vanished source layers (not `rdb_vl_is_live`) carry zero weight: their `layer_buf` value
      !! (the NaN concentration sentinel) is never read, or the reconstruction smears it into the
      !! column.
      ! Explicit-shape: each array keeps its own extents (runs every step, not cadence-bounded).
      integer, intent(in)    :: coord_type
      integer, intent(in)    :: nx, ny, nz, nz_out
         !! Extents of `layer_buf` (`nx, ny, nz`) and of `levels` (`nz_out`).
      integer, intent(in)    :: hx, hy, hz, ox, oy, oz
         !! Extents of `h_layer` and of `output_buf`.
      real(wp), intent(in)    :: h_layer(hx, hy, hz)
      real(wp), intent(in)    :: levels(nz_out)
      real(wp), intent(in)    :: layer_buf(nx, ny, nz)
      real(wp), intent(inout) :: output_buf(ox, oy, oz)
      logical, intent(in)    :: is_extensive
      integer, intent(in)    :: method
      logical, intent(in)    :: mask_vanished
      real(wp), intent(in)    :: missing
      integer, intent(in)    :: nwork, nzw, nblk
         !! Workers, and the extents of `ws` (`>= n + 2` levels).
      real(wp), intent(inout) :: ws(WS_LANES, nzw, DC_NSLOT, nblk)
      integer :: i, j, k, m, n, w, lane, blk, cell
      real(wp) :: col_h, zf_prev, zf, dz, lvl_scale, href
      n = max(nz, nz_out)
      href = levels(nz_out)   ! ZSTAR reference total depth (deepest interface)
      if (nzw < n + 2 .or. (nwork + WS_LANES - 1)/WS_LANES > nblk) then
         error stop "remap_layer_to_vcoord_impl: workspace smaller than n+2 levels x nwork workers"
      end if
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, cell, i, j, k, m, col_h, zf_prev, zf, dz, lvl_scale)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do cell = w, nx*ny, nwork
            i = mod(cell - 1, nx) + 1
            j = (cell - 1)/nx + 1
            ! --- source column TOP-DOWN: work index k = state index nz-k+1 ---
            ! A vanished layer gets zero weight (see the docstring).
            col_h = 0.0_wp
            do k = 1, nz
               ws(lane, k, C_DZO, blk) = h_layer(i, j, nz - k + 1)
               if (rdb_vl_is_live(ws(lane, k, C_DZO, blk))) then
                  ws(lane, k, C_QO, blk) = layer_buf(i, j, nz - k + 1)
               else
                  ws(lane, k, C_DZO, blk) = 0.0_wp
                  ws(lane, k, C_QO, blk) = 0.0_wp
               end if
               col_h = col_h + ws(lane, k, C_DZO, blk)
            end do
            if (is_extensive) then
               do k = 1, nz
                  if (ws(lane, k, C_DZO, blk) > 1.0e-12_wp) then
                     ws(lane, k, C_QO, blk) = ws(lane, k, C_QO, blk)/ws(lane, k, C_DZO, blk)   ! integral -> concentration
                  else
                     ws(lane, k, C_QO, blk) = 0.0_wp
                  end if
               end do
            end if
            ! pad the source to n with zero-thickness layers at the deep end
            do k = nz + 1, n
               ws(lane, k, C_DZO, blk) = 0.0_wp
               ws(lane, k, C_QO, blk) = 0.0_wp
            end do
            ! --- per-column level->depth scale (loop-invariant, hoisted) ---
            select case (coord_type)
            case (DIAG_VGRID_SIGMA)
               lvl_scale = col_h
            case (DIAG_VGRID_ZSTAR)
               if (href > 1.0e-12_wp) then
                  lvl_scale = col_h/href
               else
                  lvl_scale = 1.0_wp
               end if
            case default   ! DIAG_VGRID_Z_FIXED: levels are absolute depths
               lvl_scale = 1.0_wp
            end select
            ! --- target cells from scaled interfaces (implicit 0 surface),
            !     clipped to the column total H so the totals match exactly ---
            zf_prev = 0.0_wp
            do m = 1, nz_out
               zf = min(max(levels(m)*lvl_scale, 0.0_wp), col_h)
               dz = zf - zf_prev
               if (dz < 0.0_wp) dz = 0.0_wp
               ws(lane, m, C_DZN, blk) = dz
               zf_prev = zf
            end do
            do m = nz_out + 1, n
               ws(lane, m, C_DZN, blk) = 0.0_wp
            end do
            call remap_column_l(method, WS_LANES, n, nzw, ws(lane, 1, C_DZO, blk), &
                                ws(lane, 1, C_DZN, blk), ws(lane, 1, C_QO, blk), &
                                ws(lane, 1, C_QN, blk), .false., .false., ws(lane, 1, C_R0, blk))
            do m = 1, nz_out
               if (mask_vanished .and. ws(lane, m, C_DZN, blk) <= VANISHED_TARGET_FLOOR) then
                  ! Target cell overlaps no water (below-bottom / pinched-out):
                  ! emit the missing sentinel instead of a misleading 0.
                  output_buf(i, j, m) = missing
               else if (is_extensive) then
                  output_buf(i, j, m) = ws(lane, m, C_QN, blk)*ws(lane, m, C_DZN, blk)
               else
                  output_buf(i, j, m) = ws(lane, m, C_QN, blk)
               end if
            end do
         end do
      end do
      !$acc end data
   end subroutine remap_layer_to_vcoord_impl

   subroutine remap_layer_to_density(state_handle, z_out, layer_buf, output_buf, is_extensive)
      !! Conservative layer→DENSITY-space remap (`DIAG_VGRID_DENSITY`).
      !! `z_out(:)` = monotone-increasing target potential DENSITIES (kg/m³).
      !! Per column: layer potential density via device EOS (`density_salinity`, as
      !! `rho_layer`) at the diag reference pressure, invert the profile to target-interface depths
      !! (`invert_density_targets_l`), then remap.  Lightest target → surface.
      !! `is_extensive=.false.` ⇒ INTENSIVE (weighted average); `.true.` ⇒
      !! EXTENSIVE (column integral redistributed across bins, Σ preserved).
      !! Public only for the unit-test suite.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: z_out(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive
      select type (state => state_handle)
      class is (ocean_state_t)
         call remap_state_to_density(state%multilayer, state%eos, state%vcoord%rho_ref_pressure, z_out, &
                                     layer_buf, output_buf, is_extensive)
      end select
   end subroutine remap_layer_to_density

   subroutine remap_state_to_density(ms, eos, pref, z_out, layer_buf, output_buf, is_extensive)
      !! Host shim of `remap_layer_to_density`: `ms` is a target dummy (`density_salinity`), which the
      !! `diag_remap_proc` interface does not offer.
      type(multilayer_state_t), intent(in), target :: ms
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: pref
      real(wp), intent(in) :: z_out(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive
      integer :: nwork, nlev, nblk
      integer :: nx, ny, nz, n, n_bin
      logical :: flat
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      if (ms%idx_temperature <= 0 .or. ms%idx_salinity <= 0) then
         call fill_zero_impl(output_buf)
         return
      end if
      nx = size(layer_buf, 1)
      ny = size(layer_buf, 2)
      nz = size(layer_buf, 3)
      n_bin = size(z_out)
      n = max(nz, n_bin)
      flat = diag_remap_flat .and. nz >= 2 .and. n >= 3 .and. n_bin >= 1 .and. &
             (diag_remap_method == REMAP_PCM .or. diag_remap_method == REMAP_PLM .or. &
              diag_remap_method == REMAP_PPM) .and. &
             all(shape(ms%h_layer) == [nx, ny, nz]) .and. &
             all(shape(output_buf) == [nx, ny, n_bin])
      if (flat) then
         call density_classes_find(ms, eos, pref, z_out, nx, ny, nz, n)
         call remap_overlap_flat_impl(nx, ny, nz, n_bin, n, ms%h_layer, layer_buf, output_buf, &
                                      is_extensive, diag_remap_method, .false., &
                                      DIAG_MISSING_VALUE, diag_density_zo, diag_density_zn, &
                                      diag_density_dzn)
         return
      end if
      call diag_col_workspace_ensure(nx*ny, n, nwork, nlev, nblk)
      call density_salinity(ms, s_rho)
      call remap_layer_to_density_impl(size(layer_buf, 1), size(layer_buf, 2), &
                                       size(layer_buf, 3), size(z_out), &
                                       size(ms%h_layer, 1), size(ms%h_layer, 2), size(ms%h_layer, 3), &
                                       size(output_buf, 1), size(output_buf, 2), &
                                       size(output_buf, 3), ms%h_layer, &
                                       ms%tracers(ms%idx_temperature)%c, s_rho, &
                                       eos, pref, z_out, &
                                       layer_buf, output_buf, is_extensive, &
                                       diag_remap_method, nwork, nlev, nblk, col_pool)
   end subroutine remap_state_to_density

   subroutine density_classes_find(ms, eos, pref, rho_tgt, nx, ny, nz, n)
      !! Fill the interface depths of the density classes (`diag_density_zo` / `zn` / `dzn`) from the
      !! state, once per sharing window.
      type(multilayer_state_t), intent(in), target :: ms
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: pref
      real(wp), intent(in) :: rho_tgt(:)
      integer, intent(in) :: nx, ny, nz, n
      integer(int64) :: nc
      integer :: n_bin
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      n_bin = size(rho_tgt)
      call diag_density_workspace_ensure(nx, ny, n, n_bin)
      if (diag_density_ready) return
      call density_salinity(ms, s_rho)
      nc = int(nx, int64)*ny*nz
      call field_pool_acquire(3*nc, 0_int64, "diag_density")
      call density_interfaces_flat_impl(nx, ny, nz, n, n_bin, ms%h_layer, &
                                        ms%tracers(ms%idx_temperature)%c, s_rho, eos, pref, &
                                        rho_tgt, fld_pool(1), fld_pool(nc + 1), &
                                        fld_pool(2*nc + 1), diag_density_zo, &
                                        diag_density_zn, diag_density_dzn)
      call field_pool_release("diag_density")
      diag_density_ready = diag_remap_share
   end subroutine density_classes_find

   subroutine remap_layer_to_density_u(state_handle, z_out, layer_buf, output_buf, is_extensive)
      !! `remap_layer_to_density` for a transport through the west faces (`umo`, `uhGM`): see
      !! `remap_face_to_density`.  `is_extensive` is always true for such a field.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: z_out(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive
      select type (state => state_handle)
      class is (ocean_state_t)
         call remap_face_to_density(state%multilayer, state%eos, state%vcoord%rho_ref_pressure, z_out, &
                                    1, 0, layer_buf, output_buf, is_extensive)
      end select
   end subroutine remap_layer_to_density_u

   subroutine remap_layer_to_density_v(state_handle, z_out, layer_buf, output_buf, is_extensive)
      !! `remap_layer_to_density` for a transport through the south faces (`vmo`, `vhGM`): see
      !! `remap_face_to_density`.  `is_extensive` is always true for such a field.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: z_out(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive
      select type (state => state_handle)
      class is (ocean_state_t)
         call remap_face_to_density(state%multilayer, state%eos, state%vcoord%rho_ref_pressure, z_out, &
                                    0, 1, layer_buf, output_buf, is_extensive)
      end select
   end subroutine remap_layer_to_density_v

   subroutine remap_face_to_density(ms, eos, pref, z_out, di, dj, layer_buf, output_buf, is_extensive)
      !! Transport per layer through a face -> transport per density class.  Layer and class
      !! thicknesses at the face are the means of the two cells beside it, and a layer's transport is
      !! uniform over its thickness: MOM6 `vertically_reintegrate_field`, so `vmo` on density classes
      !! compares with MOM6's `rho2` output.  The sum over the classes is the sum over the layers.
      !! A one-layer state takes the cell remap (the class search needs two layers).
      type(multilayer_state_t), intent(in), target :: ms
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: pref
      real(wp), intent(in) :: z_out(:)
      integer, intent(in) :: di, dj
         !! Offset of the cell across the face: `(1, 0)` west, `(0, 1)` south.
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive
      integer :: nx, ny, nz, n, n_bin

      nx = size(layer_buf, 1)
      ny = size(layer_buf, 2)
      nz = size(layer_buf, 3)
      n_bin = size(z_out)
      if (ms%idx_temperature <= 0 .or. ms%idx_salinity <= 0 .or. nz < 2 .or. .not. is_extensive .or. &
          .not. all(shape(ms%h_layer) == [nx, ny, nz])) then
         call remap_state_to_density(ms, eos, pref, z_out, layer_buf, output_buf, is_extensive)
         return
      end if
      n = max(nz, n_bin)
      call density_classes_find(ms, eos, pref, z_out, nx, ny, nz, n)
      call remap_face_to_density_impl(nx, ny, nz, n, n_bin, di, dj, diag_density_zo, diag_density_zn, &
                                      layer_buf, output_buf)
   end subroutine remap_face_to_density

   pure subroutine remap_face_to_density_impl(nx, ny, nz, n, n_bin, di, dj, zo, zn, flux, out)
      !! `out(m)` = sum over the layers of `flux` times the share of the layer inside class `m`.  The
      !! interfaces at the face are the means of the two cells' (`zo` layers, `zn` classes, both
      !! top-down).  The first class is open upward and the last one downward, and a layer without
      !! thickness goes whole to the class it lies in, so no transport is lost.
      integer, intent(in) :: nx, ny, nz, n, n_bin, di, dj
      real(wp), intent(in) :: zo(nx, ny, n), zn(nx, ny, n_bin)
      real(wp), intent(in) :: flux(nx, ny, nz)
         !! Bottom-up, as every layer buffer.
      real(wp), intent(inout) :: out(nx, ny, n_bin)
      integer :: i, j, m, k, i2, j2, lo, hi, mid
      real(wp) :: z_lo, z_hi, top, bot, acc

      do concurrent(j=1:ny, m=1:n_bin, i=1:nx) &
         local(k, i2, j2, lo, hi, mid, z_lo, z_hi, top, bot, acc)
         i2 = max(i - di, 1)
         j2 = max(j - dj, 1)
         z_lo = -1.0_wp
         if (m > 1) z_lo = 0.5_wp*(zn(i, j, m - 1) + zn(i2, j2, m - 1))
         z_hi = huge(1.0_wp)
         if (m < n_bin) z_hi = 0.5_wp*(zn(i, j, m) + zn(i2, j2, m))
         acc = 0.0_wp
         if (z_hi > z_lo) then
            ! First layer whose lower interface is not above the class (nz + 1 if none).
            lo = 0
            hi = nz + 1
            do while (hi - lo > 1)
               mid = (lo + hi)/2
               if (0.5_wp*(zo(i, j, mid) + zo(i2, j2, mid)) >= z_lo) then
                  hi = mid
               else
                  lo = mid
               end if
            end do
            do k = hi, nz
               top = 0.0_wp
               if (k > 1) top = 0.5_wp*(zo(i, j, k - 1) + zo(i2, j2, k - 1))
               if (top >= z_hi) exit
               bot = 0.5_wp*(zo(i, j, k) + zo(i2, j2, k))
               if (bot > top) then
                  acc = acc + flux(i, j, nz - k + 1)*max(min(bot, z_hi) - max(top, z_lo), 0.0_wp)/(bot - top)
               else if (top >= z_lo) then
                  acc = acc + flux(i, j, nz - k + 1)
               end if
            end do
         end if
         out(i, j, m) = acc
      end do
   end subroutine remap_face_to_density_impl

   pure subroutine density_interfaces_flat_impl(nx, ny, nz, n, n_bin, h_layer, hT, hS, eos, rho_ref_p, &
                                                rho_tgt, rhoc, rhoL, rhoR, zo, zn, dzn)
      !! Interface depths of the density classes, for `remap_overlap_flat_impl`.  Same contract and
      !! arithmetic as the first half of `remap_layer_to_density_impl` (vanished layers, density at
      !! `rho_ref_p`, inversion of `invert_density_targets_l`, last class down to the bed), laid out
      !! as one thread per layer or per class instead of one per column.
      integer, intent(in) :: nx, ny, nz, n, n_bin
         !! Grid, layers, work layers `n = max(nz, n_bin)`, density classes.
      real(wp), intent(in) :: h_layer(nx, ny, nz), hT(nx, ny, nz), hS(nx, ny, nz)
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rho_ref_p
      real(wp), intent(in) :: rho_tgt(n_bin)
      real(wp), intent(inout) :: rhoc(nx, ny, nz), rhoL(nx, ny, nz), rhoR(nx, ny, nz)
         !! Scratch, top-down: layer density and its limited edges.
      real(wp), intent(inout) :: zo(nx, ny, n), zn(nx, ny, n_bin), dzn(nx, ny, n_bin)
      integer :: i, j, k, m, ii, k_live
      real(wp) :: h, acc, rho_live, h_up, h_mid, h_dn, el, er, er_up, tgt, z, z_top, z_prev, z_this, dz, zacc
      logical :: placed

      ! ---- layer densities, top-down ----
      do concurrent(j=1:ny, k=1:nz, i=1:nx)
         if (rdb_vl_is_live(h_layer(i, j, nz - k + 1))) then
            rhoc(i, j, k) = eos_density_point(eos, hT(i, j, nz - k + 1), hS(i, j, nz - k + 1), rho_ref_p)
         end if
      end do

      ! ---- source interfaces; a vanished layer takes the nearest live density (above, else below) ----
      do concurrent(j=1:ny, i=1:nx) local(k, k_live, h, acc, rho_live)
         k_live = 0
         do k = 1, nz
            if (rdb_vl_is_live(h_layer(i, j, nz - k + 1))) then
               k_live = k
               exit
            end if
         end do
         if (k_live > 0) then
            rho_live = rhoc(i, j, k_live)
         else
            rho_live = eos_density_point(eos, 0.0_wp, 0.0_wp, rho_ref_p)
         end if
         acc = 0.0_wp
         do k = 1, n
            if (k <= nz) then
               h = h_layer(i, j, nz - k + 1)
               if (rdb_vl_is_live(h)) then
                  rho_live = rhoc(i, j, k)
                  acc = acc + h
               else
                  rhoc(i, j, k) = rho_live
               end if
            end if
            zo(i, j, k) = acc
         end do
      end do

      ! ---- limited PPM edges of each layer ----
      do concurrent(j=1:ny, k=1:nz, i=1:nx) local(h_up, h_mid, h_dn, el, er)
         h_mid = h_layer(i, j, nz - k + 1)
         if (.not. rdb_vl_is_live(h_mid)) h_mid = 0.0_wp
         if (k == 1) then
            el = rhoc(i, j, 1)
         else
            h_up = h_layer(i, j, nz - k + 2)
            if (.not. rdb_vl_is_live(h_up)) h_up = 0.0_wp
            el = density_edge(h_up, h_mid, rhoc(i, j, k - 1), rhoc(i, j, k))
         end if
         if (k == nz) then
            er = rhoc(i, j, nz)
         else
            h_dn = h_layer(i, j, nz - k)
            if (.not. rdb_vl_is_live(h_dn)) h_dn = 0.0_wp
            er = density_edge(h_mid, h_dn, rhoc(i, j, k), rhoc(i, j, k + 1))
         end if
         call density_limit_edges(rhoc(i, j, k), el, er)
         rhoL(i, j, k) = el
         rhoR(i, j, k) = er
      end do

      ! ---- depth of each class's lower interface; -1 = no crossing found, takes the one above ----
      do concurrent(j=1:ny, m=1:n_bin, i=1:nx) &
         local(tgt, z, z_top, el, er, er_up, h_mid, ii, placed)
         tgt = rho_tgt(m)
         if (tgt <= rhoL(i, j, 1)) then
            z = 0.0_wp
         else if (tgt >= rhoR(i, j, nz)) then
            z = zo(i, j, nz)
         else
            z = -1.0_wp
            z_top = 0.0_wp
            er_up = 0.0_wp
            placed = .false.
            do ii = 1, nz
               el = rhoL(i, j, ii)
               er = rhoR(i, j, ii)
               if (ii > 1) then
                  if (er_up <= tgt .and. tgt <= el) placed = .true.
               end if
               if (placed) then
                  z = z_top
               else if (el == er) then
                  if (abs(tgt - el) < DENSITY_MATCH_TOL) then
                     z = z_top
                     placed = .true.
                  end if
               else if ((el - tgt)*(er - tgt) <= 0.0_wp) then
                  h_mid = h_layer(i, j, nz - ii + 1)
                  if (.not. rdb_vl_is_live(h_mid)) h_mid = 0.0_wp
                  z = z_top + density_newton_xi(rhoc(i, j, ii), el, er, tgt)*h_mid
                  placed = .true.
               end if
               if (placed) exit
               er_up = er
               z_top = zo(i, j, ii)
            end do
         end if
         zn(i, j, m) = z
      end do

      ! ---- monotone interfaces, class thicknesses, and the interfaces they sum to ----
      ! Class m spans targets m-1 to m (class 1 from the surface); the last one reaches the bed.
      do concurrent(j=1:ny, i=1:nx) local(m, z_prev, z_this, dz, zacc)
         z_prev = 0.0_wp
         zacc = 0.0_wp
         do m = 1, n_bin
            if (m < n_bin) then
               z_this = max(zn(i, j, m), z_prev)
            else
               z_this = max(zo(i, j, nz), max(zn(i, j, m), z_prev))
            end if
            dz = z_this - z_prev
            if (dz < 0.0_wp) dz = 0.0_wp
            zacc = zacc + dz
            dzn(i, j, m) = dz
            zn(i, j, m) = zacc
            z_prev = z_this
         end do
      end do
   end subroutine density_interfaces_flat_impl

   pure subroutine remap_layer_to_density_impl(nx, ny, nz, n_bin, hx, hy, hz, ox, oy, oz, &
                                               h_layer, hT, hS, eos, rho_ref_p, &
                                               rho_tgt, layer_buf, output_buf, &
                                               is_extensive, method, nwork, nzw, nblk, ws)
       !! Per-column density-space remap, `do concurrent` over (j, i): source column top-down with
       !! layer potential density (EOS at `rho_ref_p`), invert the profile to interface depths
       !! (`invert_density_targets_l`), then donor-cell remap. Cells outside the density range read
       !! 0. Intensive/extensive as the z-remap.
       !! Vanished source layers carry zero weight and take the density of the nearest LIVE layer
       !! (above, else first below), not an EOS evaluation of the filler: the PPM edge to a zero-
       !! thickness neighbour is that neighbour's density, and an EOS filler would kink the profile.
       !! A column with no live layer keeps the `eos(0, 0)` fill.
      ! Explicit-shape: each array keeps its own extents (runs every step, not cadence-bounded).
      integer, intent(in)    :: nx, ny, nz, n_bin
         !! Extents of `layer_buf` (`nx, ny, nz`) and of `rho_tgt` (`n_bin` density bins).
      integer, intent(in)    :: hx, hy, hz, ox, oy, oz
         !! Extents of `h_layer` / `hT` / `hS` and of `output_buf`.
      real(wp), intent(in)    :: h_layer(hx, hy, hz)
      real(wp), intent(in)    :: hT(hx, hy, hz)
      real(wp), intent(in)    :: hS(hx, hy, hz)
      type(eos_t), intent(in) :: eos
      real(wp), intent(in)    :: rho_ref_p
      real(wp), intent(in)    :: rho_tgt(n_bin)
      real(wp), intent(in)    :: layer_buf(nx, ny, nz)
      real(wp), intent(inout) :: output_buf(ox, oy, oz)
      logical, intent(in)    :: is_extensive
      integer, intent(in)    :: method
      integer, intent(in)    :: nwork, nzw, nblk
         !! Workers, and the extents of `ws` (`>= n + 2` levels: the interfaces `C_ZIF` hold
         !! `n_bin + 2` entries).
      real(wp), intent(inout) :: ws(WS_LANES, nzw, DC_NSLOT, nblk)
      integer :: i, j, k, m, n, w, lane, blk, cell
      real(wp) :: hh, tt, ss, rho_live
      logical :: seen_live
      n = max(nz, n_bin)
      if (nzw < n + 2 .or. (nwork + WS_LANES - 1)/WS_LANES > nblk) then
         error stop "remap_layer_to_density_impl: workspace smaller than n+2 levels x nwork workers"
      end if
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, cell, i, j, k, m, hh, tt, ss, rho_live, seen_live)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do cell = w, nx*ny, nwork
            i = mod(cell - 1, nx) + 1
            j = (cell - 1)/nx + 1
            ! --- source column TOP-DOWN + layer potential density ---
            ! Vanished layers: zero weight, density of the nearest live layer
            ! (see the docstring).
            seen_live = .false.
            rho_live = 0.0_wp
            do k = 1, nz
               hh = h_layer(i, j, nz - k + 1)
               if (rdb_vl_is_live(hh)) then
                  ws(lane, k, C_DZO, blk) = hh
                  ws(lane, k, C_QO, blk) = layer_buf(i, j, nz - k + 1)
                  tt = hT(i, j, nz - k + 1)
                  ss = hS(i, j, nz - k + 1)
                  ws(lane, k, C_RHOC, blk) = eos_density_point(eos, tt, ss, rho_ref_p)
                  if (.not. seen_live) then
                     ! Back-fill the vanished run above the first live layer.
                     do m = 1, k - 1
                        ws(lane, m, C_RHOC, blk) = ws(lane, k, C_RHOC, blk)
                     end do
                  end if
                  seen_live = .true.
                  rho_live = ws(lane, k, C_RHOC, blk)
               else
                  ws(lane, k, C_DZO, blk) = 0.0_wp
                  ws(lane, k, C_QO, blk) = 0.0_wp
                  if (seen_live) then
                     ws(lane, k, C_RHOC, blk) = rho_live
                  else
                     ws(lane, k, C_RHOC, blk) = eos_density_point(eos, 0.0_wp, 0.0_wp, rho_ref_p)
                  end if
               end if
            end do
            if (is_extensive) then
               do k = 1, nz
                  if (ws(lane, k, C_DZO, blk) > 1.0e-12_wp) then
                     ws(lane, k, C_QO, blk) = ws(lane, k, C_QO, blk)/ws(lane, k, C_DZO, blk)
                  else
                     ws(lane, k, C_QO, blk) = 0.0_wp
                  end if
               end do
            end if
            do k = nz + 1, n
               ws(lane, k, C_DZO, blk) = 0.0_wp
               ws(lane, k, C_QO, blk) = 0.0_wp
            end do
            ! --- invert instantaneous density to target-interface depths ---
            ! n_bin output cells; the LAST cell absorbs to the bed so
            ! Σ dz_new == H exactly (extensive conservation, densest mass kept).
            ! Copy rho_tgt into the lane first.  Added when rho_tgt was assumed-shape (passing
            ! that actual to the helper's explicit-shape dummy made flang emit host copy helpers
            ! absent in the AMD device runtime, so the offload link failed); kept, it costs
            ! n_bin loads per column and the flang offload path is not re-proven without it.
            do m = 1, n_bin
               ws(lane, m, C_RTGT, blk) = rho_tgt(m)
            end do
            call invert_density_targets_l(WS_LANES, nz, n_bin, ws(lane, 1, C_DZO, blk), &
                                          ws(lane, 1, C_RHOC, blk), ws(lane, 1, C_RTGT, blk), &
                                          ws(lane, 1, C_ZIF, blk), ws(lane, 1, C_R0, blk), &
                                          ws(lane, 1, C_R0 + 1, blk), ws(lane, 1, C_R0 + 2, blk), &
                                          ws(lane, 1, C_R0 + 3, blk))
            do m = 1, n_bin - 1
               ws(lane, m, C_DZN, blk) = ws(lane, m + 1, C_ZIF, blk) - ws(lane, m, C_ZIF, blk)
               if (ws(lane, m, C_DZN, blk) < 0.0_wp) ws(lane, m, C_DZN, blk) = 0.0_wp
            end do
            ws(lane, n_bin, C_DZN, blk) = ws(lane, n_bin + 2, C_ZIF, blk) - ws(lane, n_bin, C_ZIF, blk)
            if (ws(lane, n_bin, C_DZN, blk) < 0.0_wp) ws(lane, n_bin, C_DZN, blk) = 0.0_wp
            do m = n_bin + 1, n
               ws(lane, m, C_DZN, blk) = 0.0_wp
            end do
            call remap_column_l(method, WS_LANES, n, nzw, ws(lane, 1, C_DZO, blk), &
                                ws(lane, 1, C_DZN, blk), ws(lane, 1, C_QO, blk), &
                                ws(lane, 1, C_QN, blk), .false., .false., ws(lane, 1, C_R0, blk))
            do m = 1, n_bin
               if (is_extensive) then
                  output_buf(i, j, m) = ws(lane, m, C_QN, blk)*ws(lane, m, C_DZN, blk)
               else
                  output_buf(i, j, m) = ws(lane, m, C_QN, blk)
               end if
            end do
         end do
      end do
      !$acc end data
   end subroutine remap_layer_to_density_impl

   subroutine fill_mld_epbl(state_handle, buf)
      !! EPBL active-mixing-layer depth (m) into the k=1 plane.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_2d_impl(state%epbl%mld, buf)
      end select
   end subroutine fill_mld_epbl

   subroutine fill_sst(state_handle, buf)
      !! Sea-surface temperature into the k=1 plane: the temperature of the first live layer at or
      !! below `k_top` (`rdb_vl_first_live`, the layer surface fluxes land on).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it
      select type (state => state_handle)
      class is (ocean_state_t)
         it = state%multilayer%idx_temperature
         if (it <= 0) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_surface_tracer_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), &
                                       state%multilayer%nz_ml, &
                                       state%multilayer%h_layer, state%multilayer%tracers(it)%c, &
                                       state%multilayer%k_top, ieee_value(0.0_wp, ieee_quiet_nan), buf)
      end select
   end subroutine fill_sst

   subroutine fill_sss(state_handle, buf)
      !! Sea-surface salinity into the k=1 plane, same rule as `fill_sst`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it
      select type (state => state_handle)
      class is (ocean_state_t)
         it = state%multilayer%idx_salinity
         if (it <= 0) then
            call fill_zero_impl(buf)
            return
         end if
         call fill_surface_tracer_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), &
                                       state%multilayer%nz_ml, &
                                       state%multilayer%h_layer, state%multilayer%tracers(it)%c, &
                                       state%multilayer%k_top, ieee_value(0.0_wp, ieee_quiet_nan), buf)
      end select
   end subroutine fill_sss

   pure subroutine fill_surface_tracer_impl(nx, ny, nz, h_layer, c, k_top, qnan, buf)
      !! `buf(i,j,1) = c(i,j,k)` at the first live layer at or below `k_top(i,j)`, the NaN
      !! missing-data sentinel where that layer is not live (land, a fully dry column:
      !! `rdb_vl_first_live` then returns `k_top` itself) -- the `fill_tracer_impl` convention, so no
      !! "no water here" cell gets a plausible-looking value.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: c(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: qnan
         !! Quiet NaN, built host-side (`ieee_value` is a host intrinsic).
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nxl, nyl
      ! `nx`/`ny` are the STATE extents (the explicit-shape dummies must match the actual arrays);
      ! write only the part of `buf` that exists (the registered buffer matches the state).
      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      do concurrent(j=1:nyl, i=1:nxl) local(k)
         k = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         if (rdb_vl_is_live(h_layer(i, j, k))) then
            buf(i, j, 1) = c(i, j, k)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine fill_surface_tracer_impl

   pure subroutine fill_2d_impl(field, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: field(:, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nx, ny
      nx = size(buf, 1)
      ny = size(buf, 2)
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = field(i, j)
      end do
   end subroutine fill_2d_impl

   subroutine fill_kd_epbl(state_handle, buf)
      !! EPBL interface diffusivity (m^2/s).  Buffer is layer-shaped
      !! (nx, ny, nz); we emit the value at the BOTTOM interface of
      !! each layer (kd_int(:, :, k) convention), losing only the
      !! identically-zero surface interface.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_kd_epbl_impl(state%epbl%kd_int, buf)
      end select
   end subroutine fill_kd_epbl

   subroutine fill_kd_kshear(state_handle, buf)
      !! Kappa-shear interface diffusivity (m^2/s).  Buffer is
      !! layer-shaped (nx, ny, nz); we emit the value at the BOTTOM
      !! interface of each layer (kd_int(:, :, k) convention), losing
      !! only the identically-zero surface interface.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_kd_epbl_impl(state%kshear%kd_int, buf)
      end select
   end subroutine fill_kd_kshear

   subroutine register_ks_counter(state, specs, dcoord, dtout, name, fill, long_name)
      !! Register one kappa-shear run-counter diagnostic, only when named in `diags` (opt-in).
      type(ocean_state_t), intent(inout), target :: state
      type(diag_spec_t), intent(in), optional :: specs(:)
      integer, intent(in) :: dcoord
      real(wp), intent(in) :: dtout
      character(len=*), intent(in) :: name, long_name
      procedure(diag_fill_proc) :: fill
      if (.not. spec_requested(specs, name)) return
      call register_one_canonical(state, specs, dcoord, dtout, name, "1", fill, 1, DIAG_OP_INSTANT, long_name)
   end subroutine register_ks_counter

   subroutine fill_ks_calls(state_handle, buf)
      !! Kappa-shear column solves so far (counter plane `KC_CALLS`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_CALLS, 0, buf)
      end select
   end subroutine fill_ks_calls

   subroutine fill_ks_active(state_handle, buf)
      !! Kappa-shear column solves that ran an inner solve (`KC_ACTIVE`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_ACTIVE, 0, buf)
      end select
   end subroutine fill_ks_active

   subroutine fill_ks_iters_sum(state_handle, buf)
      !! Total inner Picard iterations (`KC_ITERS_SUM`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_ITERS_SUM, 0, buf)
      end select
   end subroutine fill_ks_iters_sum

   subroutine fill_ks_iters_max(state_handle, buf)
      !! Largest per-call inner iteration total (`KC_ITERS_MAX`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_ITERS_MAX, 0, buf)
      end select
   end subroutine fill_ks_iters_max

   subroutine fill_ks_sub_sum(state_handle, buf)
      !! Total outer substeps (`KC_SUB_SUM`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_SUB_SUM, 0, buf)
      end select
   end subroutine fill_ks_sub_sum

   subroutine fill_ks_trials(state_handle, buf)
      !! Total time-step-search trials (`KC_TRIALS`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_TRIALS, 0, buf)
      end select
   end subroutine fill_ks_trials

   subroutine fill_ks_cap_inner(state_handle, buf)
      !! Inner solves that used all `max_inner_it` iterations (`KC_CAP_INNER`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_CAP_INNER, 0, buf)
      end select
   end subroutine fill_ks_cap_inner

   subroutine fill_ks_cap_sub(state_handle, buf)
      !! Calls that used all `max_substep_it` substeps (`KC_CAP_SUB`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_CAP_SUB, 0, buf)
      end select
   end subroutine fill_ks_cap_sub

   subroutine fill_ks_minri(state_handle, buf)
      !! Minimum Richardson number at entry over the run (`KC_RIMIN`; 1e30 = never set).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_RIMIN, 0, buf)
      end select
   end subroutine fill_ks_minri

   subroutine fill_ks_nsrc(state_handle, buf)
      !! Interfaces with a shear source at entry, summed over calls (`KC_NSRC`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_NSRC, 0, buf)
      end select
   end subroutine fill_ks_nsrc

   subroutine fill_ks_nweak(state_handle, buf)
      !! Weakly unstable interfaces at entry, summed over calls (`KC_NWEAK`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_ks_plane_impl(state%kshear%ks_cnt, KC_NWEAK, 0, buf)
      end select
   end subroutine fill_ks_nweak

   pure subroutine fill_ks_plane_impl(cnt, kc, kc2, buf)
      ! assumed-shape-ok: diag fill, cadence-bounded
      real(wp), intent(in) :: cnt(:, :, :)
      integer, intent(in) :: kc, kc2
         !! Plane to emit; `kc2 > 0` adds a second plane.
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      integer :: i, j, nx, ny
      nx = size(buf, 1)
      ny = size(buf, 2)
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = cnt(kc, i, j)
         if (kc2 > 0) buf(i, j, 1) = buf(i, j, 1) + cnt(kc2, i, j)
      end do
   end subroutine fill_ks_plane_impl

   subroutine fill_kd_tidal(state_handle, buf)
      !! Internal-tide interface diffusivity (m^2/s).  Buffer is
      !! layer-shaped (nx, ny, nz); we emit the value at the BOTTOM
      !! interface of each layer (kd_int(:, :, k) convention).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_kd_epbl_impl(state%vmix_tidal%kd_int, buf)
      end select
   end subroutine fill_kd_tidal

   subroutine fill_kd_bbl(state_handle, buf)
      !! Law-of-the-wall BBL diffusivity (m^2/s) at the BOTTOM interface of
      !! each layer (`kd_int(:, :, k)` convention).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call fill_kd_epbl_impl(state%vdiff%bbl_mix%kd_int, buf)
      end select
   end subroutine fill_kd_bbl

   pure subroutine fill_kd_epbl_impl(kd_int, buf)
      ! assumed-shape-ok: diag fill — fires once per output frame (cadence-bounded).
      real(wp), intent(in)    :: kd_int(:, :, :)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      nx = size(buf, 1)
      ny = size(buf, 2)
      nz = size(buf, 3)
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = kd_int(i, j, k)
      end do
   end subroutine fill_kd_epbl_impl

   subroutine register_default_diags(state, dt_out, specs, default_coord)
       !! Register the canonical ocean diagnostic variable set. Called once from setup (driver init
       !! or test) after `state%diag%init`. When `specs` (parsed `[ocean.diag] diags`) is present,
       !! each canonical diagnostic consults it: a `:off` entry skips registration entirely, and
       !! `:cadence` / `:op` / `:coord` attributes override the defaults. `default_coord` (the
       !! global `[ocean.diag] vgrid`, default LAYER) sets the output vgrid for layered diagnostics
       !! absent a per-diag `:coord`. A diagnostic named by several entries (`:as=`) is registered once
       !! per entry, each with its own fill and buffers. The canonical set also gains `ice_conc` / `ice_thick` when
       !! `[ocean.ice] enable`.
      type(ocean_state_t), intent(inout), target :: state
      real(wp), intent(in), optional :: dt_out
      type(diag_spec_t), intent(in), optional :: specs(:)
      integer, intent(in), optional :: default_coord
      integer :: nz, dcoord, n_wl
      real(wp) :: dtout
      procedure(diag_fill_proc), pointer :: fill_wl

      dtout = 3600.0_wp
      if (present(dt_out)) dtout = dt_out
      dcoord = DIAG_VGRID_LAYER
      if (present(default_coord)) dcoord = default_coord
      nz = state%multilayer%nz_ml
      ! Time means on the fixed-depth grid are remapped and folded several at a time.
      state%diag%group_remap => remap_layer_to_z
      state%diag%fold_group => fold_group_to_z

      call register_one_canonical(state, specs, dcoord, dtout, "SSH", "m", fill_ssh, &
                                  1, DIAG_OP_INSTANT, "sea_surface_height_above_geoid", &
                                  "sea_surface_height")
      if (state%multilayer%idx_temperature > 0) then
         if (state%eos%ts_convention == TS_CONS_ABS) then
            ! TEOS-10 convention: same slot/key, CF metadata follows the
            ! tracer (`register_default_tracers`).
            call register_one_canonical(state, specs, dcoord, dtout, "temperature", "degC", &
                                        fill_temperature, nz, DIAG_OP_MEAN, &
                                        "conservative temperature", &
                                        "sea_water_conservative_temperature")
         else
            call register_one_canonical(state, specs, dcoord, dtout, "temperature", "degC", &
                                        fill_temperature, nz, DIAG_OP_MEAN, &
                                        "sea_water_potential_temperature", &
                                        "sea_water_potential_temperature")
         end if
      end if
      if (state%multilayer%idx_salinity > 0) then
         if (state%eos%ts_convention == TS_CONS_ABS) then
            call register_one_canonical(state, specs, dcoord, dtout, "salinity", "g kg-1", &
                                        fill_salinity, nz, DIAG_OP_MEAN, &
                                        "absolute salinity", &
                                        "sea_water_absolute_salinity")
         else
            call register_one_canonical(state, specs, dcoord, dtout, "salinity", "psu", &
                                        fill_salinity, nz, DIAG_OP_MEAN, &
                                        "sea_water_salinity", "sea_water_salinity")
         end if
      end if
      ! Sea-surface temperature / salinity: 2-D, the first LIVE layer at or below the column top
      ! (`rdb_vl_first_live` from `k_top`, the surface-flux rule).  A daily surface field costs a
      ! 1/nz of the 3-D one.  Opt-in: registered ONLY when named in `diags`, so the default output
      ! set is unchanged.
      ! Metadata follows the T/S convention exactly as `temperature`/`salinity` do: under TEOS-10
      ! (`cons_abs`) the surface values are conservative temperature and absolute salinity, which
      ! CF names as sea-water quantities (no sea-surface-specific CF name exists for them).
      if (state%multilayer%idx_temperature > 0 .and. spec_requested(specs, "SST")) then
         if (state%eos%ts_convention == TS_CONS_ABS) then
            call register_one_canonical(state, specs, dcoord, dtout, "SST", "degC", fill_sst, &
                                        1, DIAG_OP_MEAN, "sea-surface conservative temperature", &
                                        "sea_water_conservative_temperature")
         else
            call register_one_canonical(state, specs, dcoord, dtout, "SST", "degC", fill_sst, &
                                        1, DIAG_OP_MEAN, "sea_surface_temperature", &
                                        "sea_surface_temperature")
         end if
      end if
      if (state%multilayer%idx_salinity > 0 .and. spec_requested(specs, "SSS")) then
         if (state%eos%ts_convention == TS_CONS_ABS) then
            call register_one_canonical(state, specs, dcoord, dtout, "SSS", "g kg-1", fill_sss, &
                                        1, DIAG_OP_MEAN, "sea-surface absolute salinity", &
                                        "sea_water_absolute_salinity")
         else
            call register_one_canonical(state, specs, dcoord, dtout, "SSS", "psu", fill_sss, &
                                        1, DIAG_OP_MEAN, "sea_surface_salinity", &
                                        "sea_surface_salinity")
         end if
      end if
      if (state%multilayer%idx_age > 0) then
         call register_one_canonical(state, specs, dcoord, dtout, "age", "s", fill_age, &
                                     nz, DIAG_OP_MEAN, "ideal_age_of_sea_water", &
                                     "age_of_sea_water")
      end if
      if (state%multilayer%idx_pseudo_salt > 0) then
         call register_one_canonical(state, specs, dcoord, dtout, "pseudo_salt", "psu", &
                                     fill_pseudo_salt, nz, DIAG_OP_MEAN, &
                                     "pseudo_salt_passive_tracer")
         call register_one_canonical(state, specs, dcoord, dtout, "pseudo_salt_diff", "psu", &
                                     fill_pseudo_salt_diff, nz, DIAG_OP_MEAN, &
                                     "difference_between_pseudo_salt_and_salt")
      end if
      if (state%ice_frazil%enable) then
         call register_one_canonical(state, specs, dcoord, dtout, "frazil_conc", "kg kg-1", &
                                     fill_frazil_conc, nz, DIAG_OP_MEAN, &
                                     "suspended frazil ice mass per mass of sea water")
         call register_one_canonical(state, specs, dcoord, dtout, "supercooling", "K", &
                                     fill_supercooling, nz, DIAG_OP_MEAN, &
                                     "in-situ freezing point minus temperature")
         call register_one_canonical(state, specs, dcoord, dtout, "frazil_inv", "kg m-2", &
                                     fill_frazil_inventory, 1, DIAG_OP_MEAN, &
                                     "suspended frazil ice mass of the column")
         call register_one_canonical(state, specs, dcoord, dtout, "frazil_rise", "kg m-2 s-1", &
                                     fill_frazil_surfacing, 1, DIAG_OP_MEAN, &
                                     "frazil ice mass surfacing into the sea ice")
      end if
      if (allocated(state%passive)) then
         do n_wl = 1, size(state%passive)
            call passive_diag_fill(n_wl, fill_wl)
            call register_one_canonical(state, specs, dcoord, dtout, trim(state%passive(n_wl)%name), &
                                        trim(state%passive(n_wl)%units), fill_wl, nz, DIAG_OP_MEAN, &
                                        "passive tracer "//trim(state%passive(n_wl)%name))
         end do
      end if
      if (state%wombatlite%enable) then
         do n_wl = 1, WL_NTRACER
            if (state%wombatlite%idx(n_wl) <= 0) cycle
            call wombatlite_diag_fill(n_wl, fill_wl)
            call register_one_canonical(state, specs, dcoord, dtout, trim(WL_NAME(n_wl)), &
                                        trim(WL_UNITS), fill_wl, nz, DIAG_OP_MEAN, &
                                        trim(WL_LONG_NAME(n_wl)))
         end do
      end if
      ! WOMBAT-lite process rates and the other OM3 fields (`rdb_wombatlite_diags`): opt-in, registered only when
      ! named in `diags` AND the part of the package that computes them is on.
      if (state%wombatlite%enable) then
         do n_wl = 1, N_WL_DIAG
            if (.not. spec_requested(specs, trim(WL_DIAG_NAME(n_wl)))) cycle
            if (.not. wl_diag_available(state, n_wl)) cycle
            call wombatlite_diag_fill2(n_wl, fill_wl)
            call register_one_canonical(state, specs, dcoord, dtout, trim(WL_DIAG_NAME(n_wl)), &
                                        trim(WL_DIAG_UNITS(n_wl)), fill_wl, merge(nz, 1, WL_DIAG_NDIM(n_wl) == 3), &
                                        DIAG_OP_MEAN, trim(WL_DIAG_LONG(n_wl)))
         end do
      end if
      call register_one_canonical(state, specs, dcoord, dtout, "u", "m s-1", fill_u_centre, &
                                  nz, DIAG_OP_MEAN, "eastward_velocity_at_cell_centre")
      call register_one_canonical(state, specs, dcoord, dtout, "v", "m s-1", fill_v_centre, &
                                  nz, DIAG_OP_MEAN, "northward_velocity_at_cell_centre")
      call register_one_canonical(state, specs, dcoord, dtout, "KE", "m2 s-2", fill_ke, &
                                  nz, DIAG_OP_MEAN, "kinetic_energy_per_unit_mass")
      if (state%epbl%enable) then
         call register_one_canonical(state, specs, dcoord, dtout, "MLD_EPBL", "m", &
                                     fill_mld_epbl, 1, DIAG_OP_MEAN, &
                                     "epbl_active_mixing_layer_depth")
         call register_one_canonical(state, specs, dcoord, dtout, "Kd_EPBL", "m2 s-1", &
                                     fill_kd_epbl, nz, DIAG_OP_MEAN, &
                                     "epbl_diffusivity_at_layer_bottom_interface")
      end if
      if (state%kshear%enable) then
         call register_one_canonical(state, specs, dcoord, dtout, "Kd_KSHEAR", "m2 s-1", &
                                     fill_kd_kshear, nz, DIAG_OP_MEAN, &
                                     "kappa_shear_diffusivity_at_layer_bottom_interface")
      end if
      if (state%kshear%enable .and. state%kshear%diag_counters) then
         ! Opt-in run counters (cumulative since the start of the run; instantaneous at each output).
         call register_ks_counter(state, specs, dcoord, dtout, "ks_calls", fill_ks_calls, &
                                  "kappa_shear_column_solves")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_active_calls", fill_ks_active, &
                                  "kappa_shear_column_solves_with_a_shear_source")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_iters_sum", fill_ks_iters_sum, &
                                  "kappa_shear_inner_picard_iterations")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_iters_max", fill_ks_iters_max, &
                                  "kappa_shear_max_inner_iterations_in_one_call")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_substeps_sum", fill_ks_sub_sum, &
                                  "kappa_shear_outer_substeps")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_trials_sum", fill_ks_trials, &
                                  "kappa_shear_time_step_search_trials")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_cap_hits", fill_ks_cap_inner, &
                                  "kappa_shear_inner_solves_at_the_iteration_cap")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_cap_substeps", fill_ks_cap_sub, &
                                  "kappa_shear_calls_at_the_substep_cap")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_minri", fill_ks_minri, &
                                  "kappa_shear_minimum_richardson_number_at_entry")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_src_ifaces", fill_ks_nsrc, &
                                  "kappa_shear_interfaces_with_a_shear_source_summed_over_calls")
         call register_ks_counter(state, specs, dcoord, dtout, "ks_weak_ifaces", fill_ks_nweak, &
                                  "kappa_shear_weakly_unstable_interfaces_summed_over_calls")
      end if
      if (state%vmix_tidal%enable) then
         call register_one_canonical(state, specs, dcoord, dtout, "Kd_TIDAL", "m2 s-1", &
                                     fill_kd_tidal, nz, DIAG_OP_MEAN, &
                                     "internal_tide_diffusivity_at_layer_bottom_interface")
      end if
      if (state%vdiff%bbl_mix%enable) then
         call register_one_canonical(state, specs, dcoord, dtout, "Kd_BBL", "m2 s-1", &
                                     fill_kd_bbl, nz, DIAG_OP_MEAN, &
                                     "bbl_diffusivity_at_layer_bottom_interface")
      end if
      if (state%ice%enable) then
         ! CICE-named grid-cell means (CICE history names). `ice_conc`/`ice_thick` stay opt-in
         ! aliases (below).
         call register_one_canonical(state, specs, dcoord, dtout, "aice", "1", &
                                     fill_ice_conc, 1, DIAG_OP_MEAN, &
                                     "sea_ice_area_fraction", "sea_ice_area_fraction")
         ! hi carries NO CF standard_name: the CF `sea_ice_thickness`
         ! conventionally means actual floe thickness, but this is the
         ! grid-mean (effective) thickness mice/ICE_RHO_ICE — so only the
         ! long_name identifies it (omit standard_name, as u/v/KE do).
         call register_one_canonical(state, specs, dcoord, dtout, "hi", "m", &
                                     fill_ice_thick, 1, DIAG_OP_MEAN, &
                                     "grid_mean_sea_ice_thickness")
         call register_one_canonical(state, specs, dcoord, dtout, "hs", "m", &
                                     fill_ice_hs, 1, DIAG_OP_MEAN, &
                                     "grid_mean_snow_thickness")
         call register_one_canonical(state, specs, dcoord, dtout, "Tsfc", "degC", &
                                     fill_ice_tsfc, 1, DIAG_OP_MEAN, &
                                     "sea_ice_aggregate_surface_temperature")
         ! Opt-in aliases: registered ONLY when named in `diags` (and not
         ! `:off`), so the default ice-on output is the CICE set above.
         if (spec_requested(specs, "ice_conc")) then
            call register_one_canonical(state, specs, dcoord, dtout, "ice_conc", "1", &
                                        fill_ice_conc, 1, DIAG_OP_MEAN, &
                                        "sea_ice_area_fraction", "sea_ice_area_fraction")
         end if
         if (spec_requested(specs, "ice_thick")) then
            call register_one_canonical(state, specs, dcoord, dtout, "ice_thick", "m", &
                                        fill_ice_thick, 1, DIAG_OP_MEAN, &
                                        "grid_mean_sea_ice_thickness")
         end if
         ! Thickness-tendency rates (cm/day, CICE convention): the SIS2 path's window masses
         ! exist only when the ocean thermodynamics run; the CICE-port scheme's per-step
         ! quantities exist whenever the ice does.
         if (state%dyn%enable_thermodynamics .or. cice_scheme_active(state)) then
            call register_one_canonical(state, specs, dcoord, dtout, "congel", "cm/day", &
                                        fill_ice_congel, 1, DIAG_OP_MEAN, &
                                        "congelation_ice_growth_rate")
            call register_one_canonical(state, specs, dcoord, dtout, "frazil", "cm/day", &
                                        fill_ice_frazil, 1, DIAG_OP_MEAN, &
                                        "frazil_ice_growth_rate")
            call register_one_canonical(state, specs, dcoord, dtout, "snoice", "cm/day", &
                                        fill_ice_snoice, 1, DIAG_OP_MEAN, &
                                        "snow_ice_formation_rate")
            call register_one_canonical(state, specs, dcoord, dtout, "meltt", "cm/day", &
                                        fill_ice_meltt, 1, DIAG_OP_MEAN, &
                                        "top_ice_melt_rate")
            call register_one_canonical(state, specs, dcoord, dtout, "meltb", "cm/day", &
                                        fill_ice_meltb, 1, DIAG_OP_MEAN, &
                                        "basal_ice_melt_rate")
            call register_one_canonical(state, specs, dcoord, dtout, "meltl", "cm/day", &
                                        fill_ice_meltl, 1, DIAG_OP_MEAN, &
                                        "lateral_ice_melt_rate")
            call register_one_canonical(state, specs, dcoord, dtout, "dvidtt", "cm/day", &
                                        fill_ice_dvidtt, 1, DIAG_OP_MEAN, &
                                        "thermodynamic_ice_volume_tendency")
         end if
         ! The CICE-port scheme's own history set (window means of the last ice step's
         ! quantities; definitions in `rdb_ocean_diag_ice_cice`).  Registered ONLY when that scheme
         ! runs, so the SIS2 path's output is unchanged.
         if (cice_scheme_active(state)) then
            call register_one_canonical(state, specs, dcoord, dtout, "dvidtd", "cm/day", &
                                        fill_ice_dvidtd, 1, DIAG_OP_MEAN, "dynamic_ice_volume_tendency")
            call register_one_canonical(state, specs, dcoord, dtout, "daidtt", "%/day", &
                                        fill_ice_daidtt, 1, DIAG_OP_MEAN, "thermodynamic_ice_area_tendency")
            call register_one_canonical(state, specs, dcoord, dtout, "daidtd", "%/day", &
                                        fill_ice_daidtd, 1, DIAG_OP_MEAN, "dynamic_ice_area_tendency")
            call register_one_canonical(state, specs, dcoord, dtout, "albsni", "%", &
                                        fill_ice_albsni, 1, DIAG_OP_MEAN, "ice_area_weighted_snow_ice_albedo")
            call register_one_canonical(state, specs, dcoord, dtout, "fswabs_ai", "W m-2", &
                                        fill_ice_fswabs, 1, DIAG_OP_MEAN, &
                                        "shortwave_absorbed_by_snow_ice_and_ocean_under_ice_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "fswthru_ai", "W m-2", &
                                        fill_ice_fswthru, 1, DIAG_OP_MEAN, &
                                        "shortwave_through_ice_to_ocean_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "flwup_ai", "W m-2", &
                                        fill_ice_flwup, 1, DIAG_OP_MEAN, &
                                        "upward_longwave_flux_positive_downward_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "fsens_ai", "W m-2", &
                                        fill_ice_fsens, 1, DIAG_OP_MEAN, &
                                        "sensible_heat_flux_positive_downward_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "flat_ai", "W m-2", &
                                        fill_ice_flat, 1, DIAG_OP_MEAN, &
                                        "latent_heat_flux_positive_downward_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "fhocn_ai", "W m-2", &
                                        fill_ice_fhocn, 1, DIAG_OP_MEAN, &
                                        "heat_flux_ice_to_ocean_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "fresh_ai", "cm/day", &
                                        fill_ice_fresh, 1, DIAG_OP_MEAN, &
                                        "freshwater_flux_ice_to_ocean_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "fsalt_ai", "kg m-2 s-1", &
                                        fill_ice_fsalt, 1, DIAG_OP_MEAN, &
                                        "salt_flux_ice_to_ocean_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "evap_ai", "cm/day", &
                                        fill_ice_evap, 1, DIAG_OP_MEAN, &
                                        "evaporative_water_flux_positive_condensation_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "evapi_ai", "cm/day", &
                                        fill_ice_evapi, 1, DIAG_OP_MEAN, &
                                        "ice_evaporation_positive_condensation_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "evaps_ai", "cm/day", &
                                        fill_ice_evaps, 1, DIAG_OP_MEAN, &
                                        "snow_evaporation_positive_condensation_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "melts", "cm/day", &
                                        fill_ice_melts, 1, DIAG_OP_MEAN, "top_snow_melt_rate")
            call register_one_canonical(state, specs, dcoord, dtout, "fswdn_ai", "W m-2", &
                                        fill_ice_fswdn, 1, DIAG_OP_MEAN, &
                                        "incoming_shortwave_on_ice_cell_mean")
         end if
         ! Landfast ice (`[ocean.ice_fast]`), each name registered only while the slot it reads is live.
         if (state%icec%fast_ind%is_init) then
            call register_one_canonical(state, specs, dcoord, dtout, "fast_ind", "1", &
                                        fill_fast_ind, 1, DIAG_OP_MEAN, "landfast_ice_indicator")
            call register_one_canonical(state, specs, dcoord, dtout, "fast_prod", "cm/day", &
                                        fill_fast_prod, 1, DIAG_OP_MEAN, "polynya_ice_production_rate")
         end if
         if (state%icec%fast%is_init) then
            call register_one_canonical(state, specs, dcoord, dtout, "fast_taux", "N m-2", &
                                        fill_fast_taux, 1, DIAG_OP_MEAN, "x_force_of_ice_on_solid_earth_cell_mean")
            call register_one_canonical(state, specs, dcoord, dtout, "fast_tauy", "N m-2", &
                                        fill_fast_tauy, 1, DIAG_OP_MEAN, "y_force_of_ice_on_solid_earth_cell_mean")
            if (state%icec%fast%hold) then
               call register_one_canonical(state, specs, dcoord, dtout, "fast_hold", "1", &
                                           fill_fast_hold, 1, DIAG_OP_MEAN, "fraction_of_time_ice_is_stopped")
               call register_one_canonical(state, specs, dcoord, dtout, "fast_hi", "m", &
                                           fill_fast_hi, 1, DIAG_OP_MEAN, "ice_volume_per_area_in_stopped_cells")
            end if
            if (state%icec%fast%map) then
               call register_one_canonical(state, specs, dcoord, dtout, "fast_map", "1", &
                                           fill_fast_map, 1, DIAG_OP_MEAN, "observed_landfast_ice_fraction")
               call register_one_canonical(state, specs, dcoord, dtout, "fast_open", "1", &
                                           fill_fast_open, 1, DIAG_OP_MEAN, "open_water_fraction_of_flagged_cells")
            end if
         end if
      end if
      if (state%surface_flux%fw_mass) then
         call register_one_canonical(state, specs, dcoord, dtout, "net_fw", "kg m-2 s-1", &
                                     fill_fw_net, 1, DIAG_OP_MEAN, &
                                     "net_fresh_water_flux_into_ocean_spent_by_the_mass_step")
         call register_one_canonical(state, specs, dcoord, dtout, "evap", "kg m-2 s-1", &
                                     fill_fw_evap, 1, DIAG_OP_MEAN, &
                                     "evaporative_mass_flux_into_ocean_open_water")
         call register_one_canonical(state, specs, dcoord, dtout, "lprec", "kg m-2 s-1", &
                                     fill_fw_lprec, 1, DIAG_OP_MEAN, &
                                     "liquid_precipitation_mass_flux_open_water")
         call register_one_canonical(state, specs, dcoord, dtout, "fprec", "kg m-2 s-1", &
                                     fill_fw_fprec, 1, DIAG_OP_MEAN, &
                                     "frozen_precipitation_mass_flux_open_water")
         call register_one_canonical(state, specs, dcoord, dtout, "fw_passdown", "1", &
                                     fill_fw_passdown, 1, DIAG_OP_MEAN, &
                                     "layers_below_the_surface_that_supplied_evaporation")
      end if
#ifndef RDB_NO_NETCDF
      if (state%atm%enable) then
         call register_one_canonical(state, specs, dcoord, dtout, "atm_tas", "K", &
                                     fill_atm_tas, 1, DIAG_OP_MEAN, "air_temperature")
         call register_one_canonical(state, specs, dcoord, dtout, "atm_huss", "1", &
                                     fill_atm_huss, 1, DIAG_OP_MEAN, "specific_humidity")
         call register_one_canonical(state, specs, dcoord, dtout, "atm_uas", "m s-1", &
                                     fill_atm_uas, 1, DIAG_OP_MEAN, "eastward_wind")
         call register_one_canonical(state, specs, dcoord, dtout, "atm_vas", "m s-1", &
                                     fill_atm_vas, 1, DIAG_OP_MEAN, "northward_wind")
         call register_one_canonical(state, specs, dcoord, dtout, "atm_psl", "Pa", &
                                     fill_atm_psl, 1, DIAG_OP_MEAN, "air_pressure_at_sea_level")
         call register_one_canonical(state, specs, dcoord, dtout, "atm_rlds", "W m-2", &
                                     fill_atm_rlds, 1, DIAG_OP_MEAN, &
                                     "surface_downwelling_longwave_flux_in_air")
         call register_one_canonical(state, specs, dcoord, dtout, "atm_rsds", "W m-2", &
                                     fill_atm_rsds, 1, DIAG_OP_MEAN, &
                                     "surface_downwelling_shortwave_flux_in_air")
         call register_one_canonical(state, specs, dcoord, dtout, "atm_prra", "kg m-2 s-1", &
                                     fill_atm_prra, 1, DIAG_OP_MEAN, "rainfall_flux")
         call register_one_canonical(state, specs, dcoord, dtout, "atm_prsn", "kg m-2 s-1", &
                                     fill_atm_prsn, 1, DIAG_OP_MEAN, "snowfall_flux")
         ! atm_cosz carries no CF standard_name (not a CF quantity).
         call register_one_canonical(state, specs, dcoord, dtout, "atm_cosz", "1", &
                                     fill_atm_cosz, 1, DIAG_OP_MEAN, &
                                     "cosine_of_solar_zenith_angle")
      end if
#endif
   end subroutine register_default_diags

   subroutine register_one_canonical(state, specs, default_coord, dtout, name, units, &
                                     fill, n3, def_op, long_name, standard_name)
      !! Register one canonical diagnostic: once with the defaults when `specs` does not name it, else once
      !! per entry that names it (never for an `:off` entry), each with that entry's overrides and output
      !! name. `apply_diag_selection` has already refused repeats that share an output name.
      type(ocean_state_t), intent(inout), target :: state
      type(diag_spec_t), intent(in), optional :: specs(:)
      integer, intent(in) :: default_coord, n3, def_op
      real(wp), intent(in) :: dtout
      character(len=*), intent(in) :: name, units, long_name
      character(len=*), intent(in), optional :: standard_name
      procedure(diag_fill_proc) :: fill
      type(diag_spec_t) :: plain
      logical :: named
      integer :: i

      named = .false.
      if (present(specs)) then
         do i = 1, size(specs)
            if (trim(specs(i)%name) /= trim(name)) cycle
            named = .true.
            if (specs(i)%off) cycle
            call register_canonical_entry(state, specs(i), default_coord, dtout, units, fill, n3, def_op, &
                                          long_name, standard_name)
         end do
      end if
      if (named) return
      plain%name = name
      call register_canonical_entry(state, plain, default_coord, dtout, units, fill, n3, def_op, &
                                    long_name, standard_name)
   end subroutine register_one_canonical

   subroutine register_canonical_entry(state, spec, default_coord, dtout, units, fill, n3, def_op, &
                                       long_name, standard_name)
      !! Register one output of a canonical diagnostic, applying `spec`:
      !! override cadence / time-op; pick the output vgrid
      !! (`:coord` override, else `default_coord`, else LAYER) and attach the
      !! matching conservative remap.  2D diagnostics (`n3 <= 1`) ignore any
      !! coord request (no vertical to remap).  All canonical diagnostics are
      !! INTENSIVE (thickness-weighted average on remap).
      type(ocean_state_t), intent(inout), target :: state
      type(diag_spec_t), intent(in) :: spec
      integer, intent(in) :: default_coord, n3, def_op
      real(wp), intent(in) :: dtout
      character(len=*), intent(in) :: units, long_name
      character(len=*), intent(in), optional :: standard_name
      procedure(diag_fill_proc) :: fill
      character(len=64) :: out_name
      integer :: nx, ny, op, coord
      real(wp) :: dto
      procedure(diag_remap_proc), pointer :: remap

      out_name = diag_spec_output_name(spec)
      op = def_op
      dto = dtout
      coord = default_coord
      if (spec%time_op /= DIAG_OP_UNSET) op = spec%time_op
      if (spec%dt_out > 0.0_wp .or. cadence_is_monthly(spec%dt_out)) dto = spec%dt_out
      if (spec%coord /= DIAG_COORD_UNSET) coord = spec%coord
      ! 2D fields have no vertical axis to remap onto.
      if (n3 <= 1) coord = DIAG_VGRID_LAYER
      call coord_remap_proc(coord, remap)
      nx = size(state%barotropic%h, 1)
      ny = size(state%barotropic%h, 2)
      if (associated(remap)) then
         call state%diag%register(trim(out_name), units=units, fill=fill, n1=nx, n2=ny, n3=n3, &
                                  long_name=long_name, standard_name=standard_name, &
                                  time_op=op, dt_out=dto, output_vgrid=coord, &
                                  remap=remap, is_extensive=.false., &
                                  has_missing=(diag_mask_vanished .and. &
                                               coord /= DIAG_VGRID_DENSITY))
      else
         call state%diag%register(trim(out_name), units=units, fill=fill, n1=nx, n2=ny, n3=n3, &
                                  long_name=long_name, standard_name=standard_name, &
                                  time_op=op, dt_out=dto, thermo_paced=diag_is_thermo_paced(spec%name))
      end if
   end subroutine register_canonical_entry

   pure function spec_requested(specs, name) result(yes)
      !! `.true.` when the parsed `diags` list names `name` and does not
      !! turn it off -- the opt-in test for the CICE aliases that are NOT
      !! in the default ice-on set (`ice_conc`/`ice_thick`).
      type(diag_spec_t), intent(in), optional :: specs(:)
      character(len=*), intent(in) :: name
      logical :: yes
      integer :: i

      yes = .false.
      if (.not. present(specs)) return
      do i = 1, size(specs)
         if (trim(specs(i)%name) == trim(name) .and. .not. specs(i)%off) yes = .true.
      end do
   end function spec_requested

   pure function diag_is_thermo_paced(name) result(yes)
      !! `.true.` for a layer field whose inputs only change on thermodynamic steps when tracer
      !! transport, mixing, biology and the remap all close the thermo interval together
      !! (`diabatic_first = .false.`, `dt_tracer_advect_ratio = dt_therm_ratio`): `[ocean.diag]
      !! sample_slow_once` samples it once per interval.
      !!
      !! Add a name only after checking that no cell changes between thermo steps. Temperature and
      !! the densities are left out on purpose: frazil warms the water on every step.
      character(len=*), intent(in) :: name
      logical :: yes

      select case (trim(name))
      case ("salinity", "salinity_sp", "age")
         yes = .true.
      case ("no3", "phy", "phyfe", "o2", "zoo", "zoofe", "det", "detfe", "caco3", "dic", "alk", "fe", "pchl")
         yes = .true.
      case ("npp3d", "zsp3d", "phy_mu", "pchl_mu", "phygrow", "phymorl", "phymorq", "phy_lpar", "phy_lnit", &
            "phy_lfer", "phy_dfeupt", "zooeps", "zoograzphy", "zoograzdet", "detremi", "pic2poc", "fesources", &
            "fesinks", "htotal", "omega_cal", "omega_ara", "radbio", "det_vmove", "caco3_vmove")
         yes = .true.
      case ("Kd_EPBL", "Kd_KSHEAR", "Kd_TIDAL", "Kd_BBL", "Kd_interface", "Kd_bkgnd", "Kd_Itidal_Work", "difvso", &
            "rsdoabsorb", "T_varprod_adv", "S_varprod_adv", "T_varprod_remap", "S_varprod_remap")
         yes = .true.
      case default
         yes = .false.
      end select
   end function diag_is_thermo_paced

   pure function is_canonical_diag_name(name) result(yes)
      !! `.true.` if `name` is one of the canonical default diagnostics
      !! registered by `register_default_diags` (including the
      !! conditionally-registered EPBL / kappa-shear / tracer / sea-ice
      !! diags).  Used by the selection orchestrator to route a spec entry
      !! to either the canonical-override path or the derived-catalog
      !! registration path.
      character(len=*), intent(in) :: name
      logical :: yes
      integer :: i

      yes = .false.
      do i = 1, N_CANONICAL_DIAGS
         if (trim(CANONICAL_DIAG_NAMES(i)) == trim(name)) then
            yes = .true.
            return
         end if
      end do
   end function is_canonical_diag_name

   pure function canonical_diag_catalog_size() result(n)
      !! Number of names in the canonical-diagnostic catalog (the static
      !! set `register_default_diags` MAY register — some entries are
      !! gated, see `canonical_diag_gate_hint`). Bounds for
      !! `canonical_diag_catalog_name`'s index argument. Public for the
      !! P7 discoverability C ABI (`rdb_ocean_canonical_catalog_size`)
      !! and the unit-test suite.
      integer :: n
      n = N_CANONICAL_DIAGS
   end function canonical_diag_catalog_size

   pure function canonical_diag_catalog_name(i) result(name)
      !! Name of canonical-catalog entry `i` (1-based). Public for the P7
      !! discoverability C ABI and the unit-test suite.
      integer, intent(in) :: i
      character(len=16) :: name
      name = CANONICAL_DIAG_NAMES(i)
   end function canonical_diag_catalog_name

   pure function canonical_diag_gate_hint(name) result(hint)
      !! The input gate whose closure suppresses canonical diagnostic `name`, for the "you asked for
      !! this and did not get it" warning. `""` for the four unconditional diagnostics (SSH/u/v/KE):
      !! there it means the diagnostic should have registered (a bug, not a config). MUST stay in
      !! lock-step with the gates in `register_default_diags`: the count of non-empty hints equals
      !! the
      !! number of conditionally-registered canonical diagnostics. The lock is
      !! `test_ocean_diag/diag_gate_hint_covers_every_gate`: a new gated diagnostic needs its hint
      !! here.
      !! Duplicates gate NAMES only, never the gate LOGIC, which stays in the one `if` in
      !! `register_default_diags`.
      character(len=*), intent(in) :: name
      character(len=64) :: hint

      select case (trim(name))
      case ("temperature", "salinity", "SST", "SSS")
         hint = "[ocean.thermo] enable_thermodynamics"
      case ("age")
         hint = "[ocean.tracers] enable_ideal_age"
      case ("MLD_EPBL", "Kd_EPBL")
         hint = "[ocean.epbl] enable"
      case ("Kd_KSHEAR")
         hint = "[ocean.kappa_shear] enable"
      case ("ks_calls", "ks_active_calls", "ks_iters_sum", "ks_iters_max", "ks_substeps_sum", &
            "ks_trials_sum", "ks_cap_hits", "ks_cap_substeps", "ks_minri", "ks_src_ifaces", "ks_weak_ifaces")
         hint = "[ocean.kappa_shear] enable + diag_counters"
      case ("Kd_TIDAL")
         hint = "[ocean.tidal_mixing] enable"
      case ("Kd_BBL")
         hint = "[ocean.bbl_mixing] enable"
      case ("ice_conc", "ice_thick", "aice", "hi", "hs", "Tsfc")
         hint = "[ocean.ice] enable"
      case ("congel", "frazil", "snoice", "meltt", "meltb", "meltl", "dvidtt")
         hint = "[ocean.ice] enable (+ thermodynamics, or scheme = 'cice')"
      case ("dvidtd", "daidtt", "daidtd", "albsni", "fswabs_ai", "fswthru_ai", "flwup_ai", "fsens_ai", &
            "flat_ai", "fhocn_ai", "fresh_ai", "fsalt_ai", "evap_ai", "evapi_ai", "evaps_ai", "melts", "fswdn_ai")
         hint = "[ocean.ice] scheme = 'cice'"
      case ("fast_ind", "fast_prod")
         hint = "[ocean.ice_fast] indicator"
      case ("fast_taux", "fast_tauy")
         hint = "[ocean.ice_fast] enable"
      case ("fast_hold", "fast_hi")
         hint = "[ocean.ice_fast] enable (not berg_method = 'force')"
      case ("fast_map", "fast_open")
         hint = "[ocean.ice_fast] enable + map_file"
      case ("atm_tas", "atm_huss", "atm_uas", "atm_vas", "atm_psl", &
            "atm_rlds", "atm_rsds", "atm_prra", "atm_prsn", "atm_cosz")
         hint = "[ocean.atm_forcing] enable"
      case ("frazil_conc", "supercooling", "frazil_inv", "frazil_rise")
         hint = "[ocean.ice_frazil] enable"
      case ("net_fw", "evap", "lprec", "fprec", "fw_passdown")
         hint = "[ocean.forcing] freshwater = 'mass'"
      case ("npp3d", "zsp3d", "phy_mu", "pchl_mu", "phygrow", "phymorl", "phymorq", "phy_lpar", "phy_lnit", &
            "phy_lfer", "phy_dfeupt", "zooeps", "zoograzphy", "zoograzdet", "detremi", "pic2poc", "fesources", &
            "fesinks", "htotal", "omega_cal", "omega_ara", "radbio", "zeuphot")
         hint = "[ocean.wombatlite] enable + sources"
      case ("no3", "phy", "phyfe", "o2", "zoo", "zoofe", "det", "detfe", "caco3", "dic", "alk", "fe", "pchl")
         hint = "[ocean.wombatlite] enable"
      case ("det_vmove", "caco3_vmove", "det_sediment", "detfe_sediment", "caco3_sediment")
         hint = "[ocean.wombatlite] enable + sources + sinking"
      case ("pco2", "dic_stf", "o2_stf", "dic_csurf")
         hint = "[ocean.wombatlite] enable + sources + gas_exchange"
      case default
         hint = ""
      end select
   end function canonical_diag_gate_hint

#include "rdb_vanished_layer.inc"

end module rdb_ocean_diag_fills
