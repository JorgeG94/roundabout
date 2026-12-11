!! OCEAN consumer of the JRA55-do-style prescribed atmospheric state (`rdb_atm_state`).
module rdb_ocean_bulk_forcing
    !! Turns the nine-field `atm_state_t` into the ocean's own surface forcing slots
    !! (`ocean_surface_stress_t%tau_x/tau_y`, `ocean_surface_flux_t`'s component set): rotate the
    !! prescribed wind onto the model grid axes, form the relative wind against the ocean's own
    !! surface current, run the Large & Yeager bulk-flux column kernel (`rdb_ocean_bulk_flux`)
    !! cell by cell, write the shortwave / longwave / precipitation / pressure-loading components,
    !! apply the sea-ice open-water weighting when a sea-ice component is configured, and finish by
    !! turning the cell-centred stress into the C-grid face pair.
    !!
    !! **No ice seam here.** The atmosphere -> sea-ice forcing dispatcher
    !! (`ice_atm_forcing_from_atm`) is separate; this module only READS the sea-ice state's
    !! `aice0` open-water aggregate to scale the ocean's open-water fraction and never writes into
    !! `ocean_sea_ice_t`.
    !!
    !! **Why a bespoke per-cell kernel instead of `bulk_flux_driver_2d` over the whole
    !! `(nx_total, ny_total)` tile.** Every `atm_state_t` field array is ghosted but only the
    !! PHYSICAL interior is written, so a ghost cell's `tas`/`huss`/`psl` stays at its
    !! `source=0.0_wp` allocation value. The column kernel there would divide by `t_air = 0`
    !! (`rho_air = slp/(R*t_air*(...))`), and with the grid configs this provider requires
    !! (spherical/supergrid/tripolar, the last requiring periodic east/west) ghost cells can be
    !! genuinely WET. `bulk_forcing_core_impl` loops the physical interior only (the
    !! `ii = nghost + i` offset idiom of `atm_state_scatter_impl`) and calls `bulk_flux_column`
    !! (the kernel `bulk_flux_driver_2d` itself calls) directly, so every physical cell's
    !! `q_sens`/`q_lat`/`evap`/stress is bit-for-bit a direct `bulk_flux_column` call. Ghost cells
    !! of every output are left UNTOUCHED, matching `rdb_ocean_data_forcing`'s "ghosts are
    !! EXCHANGED, never extrapolated" contract; the stress pair's ghosts are filled afterwards.
    !!
    !! **Stress: cell-centred, then the halo, then the face average, then the REAL vector seam
    !! refresh.** `bulk_flux_column` produces a CELL-CENTRED stress (same point as `uas`/`vas`).
    !! Averaging it onto the C-grid `tau_x`/`tau_y` FACES needs the neighbour cell on both sides of
    !! every face, including at the tile edge, so this rank's cell-centred ghost ring must hold the
    !! NEIGHBOUR's real value. `ocean_halo_centre` supplies that (MPI exchange or local periodic
    !! wrap of the plain SCALAR field). Under a tripolar fold the north ghost rows are then filled
    !! from the mirror cells (`ocean_fold_wrap_centre_flat`, px-aware) and NEGATED, because the
    !! fold's 180-degree rotation reverses both vector components. The fold-line `tau_y` face (the
    !! north face of the last physical row) is thereby the two-sided average
    !! `0.5*(tauy_c(i) - tauy_c(i'))`, antisymmetric by construction.
    !! `ocean_seam_refresh_surface_stress`, called last, re-does the face pair's own vector
    !! exchange + periodic wrap + fold and the `stress_mag` refresh KPP/EPBL read for u_*.
    !!
    !! **Open-water weighting.** `ocean_sea_ice_t%aice0` (the scheme-neutral aggregate; under SIS2
    !! a copy of `part_size(:,:,0)`) IS the open-water fraction (in the lumped `ncat == 1` mode
    !! `part_size` is not maintained, so `aice0 = 1` even under full cover: lumped ice never
    !! reduces this weight). The category partition sums to 1 (`part_size(:,:,0) = 1 - conc` at
    !! the ITD seed, `rdb_ice_init`), so `1 - Sum_{c=1}^{ncat} part_size(c)` and `part_size(0)`
    !! are the same number; this module reads the aggregate directly. `this%open_water` is seeded
    !! to 1 at configure and is the array `bulk_forcing_core_impl` always multiplies by; it is
    !! refreshed from `ice%aice0` only when `ice%enable`, so a run with no sea-ice component never
    !! names an `ocean_sea_ice_t` array (CLAUDE.md: a host-gated call that hands a state array to
    !! an external subroutine still costs; the guard is at the CALL SITE).
    !!
    !! **Unweighted stress under the CICE-port sea ice (`scheme = "cice"`).** That scheme's
    !! ocean-side stress is `tau = (1 - a) tau_wind - strocn` per face with the UNWEIGHTED wind
    !! stress of the CURRENT step, so a run of that scheme (`this%cice_wind`, latched at configure)
    !! sends `bulk_flux_column`'s stress to the cell centres WITHOUT the open-water weight, runs
    !! the SAME halo / fold / face-average / seam-refresh chain as every other stress (the one
    !! T-to-face average), publishes the face pair as `ice%tau_a_x/y` (the field the blend
    !! `ice_ocean_stress_flux_c` reads), and the blend writes the surface stress. The open-water
    !! fraction is therefore applied exactly ONCE, as the `(1 - a)` of the blend, at the faces,
    !! with the concentration and ice-ocean stress the ice step left at the end of the previous
    !! outer step (the one-step lag of every ice coupler). The turbulent heat, longwave,
    !! shortwave, evaporation and precipitation keep their `aice0` weight. Under `scheme = "sis2"`
    !! none of this runs and the weighted stress is written.
    !!
    !! **Snow on open water (frozen precipitation).** `fprec = ow*prsn` is the snow that lands on
    !! the OPEN-water share `ow` (the ice-covered share is the sea-ice model's). That snow has to
    !! melt, which costs the ocean `L_f` per kilogram: `q_fus = -L_f*fprec` (W/m^2, a cooling),
    !! written as its OWN component (`ocean_surface_flux_t%q_fus`) and summed by the assembler.
    !! `L_f` is `ICE_LAT_FUS`, the value the ice thermodynamics, the frazil paths and the bulk
    !! sublimation latent heat use (frozen precipitation in CORE-forced ocean models: Large &
    !! Yeager 2009; Griffies et al. 2009). The snow is taken at the melting point; the sensible
    !! part is the mass-enthalpy convention (`heat_content_fprec = c_p*SST*fprec`, every
    !! precipitation arrives "at T_s"). With `[ocean.ice] snowfall /= 0` the ice model already
    !! delivers the open-water snow share to the ocean at the full melt + warming enthalpy
    !! (`rdb_ice_snow`), so this term is not charged then (`lfus = 0`): no double count.
    !!
    !! **Component ownership.** Every field this module writes is a component (`q_sens`, `q_lat`,
    !! `q_sw`, `q_lw`, `evap`, `lprec`, `fprec`, `p_surf_atm`), never `Q_heat`/`Q_salt` directly
    !! (`ocean_surface_flux_assemble` rebuilds those every thermo step). `lprec`/`fprec` are
    !! mass-flux components carrying enthalpy, so this module also fills their
    !! `heat_content_<flux>` companions, isothermal at the ocean's own SST ("rain at T_s", as in
    !! `rdb_ocean_surface_flux`'s component contract). No salt component is written (the bulk
    !! fluxes carry no virtual-salt term), so `has_salt` is left untouched.
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use rdb_constants, only: H_VANISHED, NZ_STACK_MAX, wp, H_DIV_EPS
   use rdb_grid, only: hgrid_t
   use rdb_config, only: config_t, ocean_atm_forcing_config_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ice_state, only: ocean_sea_ice_t
   use rdb_ice_ocean_coupler, only: ice_ocean_stress_flux_c
   use rdb_ice_dyn_c, only: ice_dyn_c_face_fraction
   use rdb_ice_cgrid_metrics, only: ice_cgrid_metrics_t
   use rdb_ice_enthalpy, only: ICE_LAT_FUS
   use rdb_atm_state, only: atm_state_t
   use rdb_teos10_convert, only: pt_from_ct
   use rdb_ocean_bulk_flux, only: bulk_flux_config_t, bulk_flux_column, &
                                  bulk_flux_longwave_up, BULK_T0_KELVIN
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_ocean_halo_state, only: ocean_seam_refresh_surface_stress
   use rdb_ocean_halo, only: ocean_halo_centre
   use rdb_ocean_fold_apply, only: ocean_fold_wrap_centre_flat
   use rdb_mem_report, only: arr_bytes
   implicit none
   private

   public :: bulk_forcing_t
   public :: bulk_forcing_configure
   public :: bulk_forcing_apply
   public :: bulk_forcing_wants_cice_wind

   type :: bulk_forcing_t
       !! Persistent per-step scratch for the ocean bulk-flux consumer. `taux_c`/`tauy_c` MUST be
       !! module-/state-level (never a local automatic array in `bulk_forcing_apply`): they are
       !! written by `bulk_forcing_core_impl`, mutated IN PLACE by the halo exchange, then read by
       !! the face-average kernel, three calls sharing one buffer every step, and a per-step
       !! local-allocate of a `(nx_total,ny_total)` array stalls the device on entry/exit.
      logical :: enable = .false.
          !! Mirrors `[ocean.bulk_flux] enable` (`cfg%ocean%bulk_flux%enable`). `.false.`
          !! (default): every procedure below is an immediate no-op.
      logical :: on_device = .false.
      logical :: cons_abs = .false.
          !! Latched `[ocean.eos] ts_convention == "cons_abs"`: the model T/S are CT/SA, so the SST
          !! fed to the bulk formulae is `pt_from_ct(SA, CT)` of the top layer (IOC/SCOR/IAPSO
          !! 2010; McDougall & Barker 2011). `.false.` (default) uses T as is.
      integer :: nx_total = 0, ny_total = 0
      type(ocean_atm_forcing_config_t) :: cfg_atm
          !! Latched copy of `cfg%ocean%atm_forcing` (`wind_relative`/`ocean_albedo`) so
          !! `bulk_forcing_apply` needs no `cfg` argument.
      type(bulk_flux_config_t) :: cfg_bulk
         !! Latched copy of `cfg%ocean%bulk_flux` -- `n_iter`/`z_wind`/
         !! `z_ta`/`emissivity`.
      real(wp), allocatable :: taux_c(:, :), tauy_c(:, :)
         !! Cell-centred stress (T point, same shape as `uas`/`vas`),
         !! `(nx_total, ny_total)`.
      real(wp), allocatable :: open_water(:, :)
          !! Open-water fraction, `(nx_total, ny_total)`. Seeded to 1 at configure; refreshed from
          !! `ice%aice0` once per step only when `ice%enable`, so a run without sea ice never reads
          !! an ice array.
      logical :: cice_wind = .false.
         !! `.true.` only under `[ocean.ice] enable` with `scheme = "cice"`: the stress is
         !! sent to the ice-ocean blend UNWEIGHTED, and exposed each step as `ice%tau_a_x/y`
         !! (module docstring).
   contains
      procedure, non_overridable :: enter_data => bulk_forcing_enter_data
      procedure, non_overridable :: exit_data => bulk_forcing_exit_data
      procedure, non_overridable :: bytes => bulk_forcing_bytes
      procedure, non_overridable :: destroy => bulk_forcing_destroy
   end type bulk_forcing_t

   ! Position-independent sin/cos for the grid-angle rotation in the core
   ! kernel (`rdb_sm_*`): constants once here, bodies at the end of `contains`.
#include "rdb_safe_math_consts.inc"

contains

   ! ======================================================================
   ! Lifecycle
   ! ======================================================================

   pure function bulk_forcing_wants_cice_wind(cfg) result(yes)
      !! The unweighted-stress path is on: bulk forcing under the CICE-port ice.  Also evaluated by the
      !! engine BEFORE the restart read, so the registry knows which tags are required.
      type(config_t), intent(in) :: cfg
      logical :: yes

      yes = cfg%ocean%bulk_flux%enable .and. cfg%ocean%ice%enable .and. &
            trim(adjustl(cfg%ocean%ice%scheme)) == "cice"
   end function bulk_forcing_wants_cice_wind

   subroutine bulk_forcing_enter_data(this)
      class(bulk_forcing_t), intent(inout) :: this
      if (.not. this%enable) return
      !$omp target enter data map(to: this%taux_c, this%tauy_c, this%open_water)
      this%on_device = .true.
   end subroutine bulk_forcing_enter_data

   subroutine bulk_forcing_exit_data(this)
      class(bulk_forcing_t), intent(inout) :: this
      if (.not. this%enable) return
      !$omp target exit data map(delete: this%taux_c, this%tauy_c, this%open_water)
      this%on_device = .false.
   end subroutine bulk_forcing_exit_data

   pure function bulk_forcing_bytes(this) result(nbytes)
      class(bulk_forcing_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = 0_int64
      if (.not. this%enable) return
      nbytes = arr_bytes(this%taux_c) + arr_bytes(this%tauy_c) + arr_bytes(this%open_water)
   end function bulk_forcing_bytes

   subroutine bulk_forcing_destroy(this)
      class(bulk_forcing_t), intent(inout) :: this
      if (this%on_device) call this%exit_data()
      if (allocated(this%taux_c)) deallocate (this%taux_c)
      if (allocated(this%tauy_c)) deallocate (this%tauy_c)
      if (allocated(this%open_water)) deallocate (this%open_water)
      this%cice_wind = .false.
      this%enable = .false.
      this%nx_total = 0
      this%ny_total = 0
   end subroutine bulk_forcing_destroy

   ! ======================================================================
   ! Configure (once, before ocean_state_enter_data)
   ! ======================================================================

   subroutine bulk_forcing_configure(cfg, grid, sf, this)
       !! A no-op when `[ocean.bulk_flux] enable = false` (the default): nothing allocates and
       !! `bulk_forcing_apply` stays a no-op. `validate_config` ties `enable` to
       !! `[ocean.atm_forcing] enable` (each requires the other), so the atm provider is
       !! configured too when this runs with `enable = .true.`.
       !!
       !! Sets the host-side component latches (`has_heat`/`has_mass_flux`/`has_q_sw`) ONCE here,
       !! as `rdb_ocean_data_forcing`'s configure does; `ocean_surface_flux_apply_tracers` only
       !! reads the `Q_heat` the assembler derives from these components if they are set (its
       !! guard is `if (.not. has_heat .and. .not. has_salt) return`).
      type(config_t), intent(in) :: cfg
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(bulk_forcing_t), intent(out) :: this

      this%enable = cfg%ocean%bulk_flux%enable
      if (.not. this%enable) return

      this%cfg_atm = cfg%ocean%atm_forcing
      this%cfg_bulk = cfg%ocean%bulk_flux
      this%cons_abs = trim(adjustl(cfg%ocean%eos%ts_convention)) == "cons_abs"
      this%nx_total = grid%nx_total
      this%ny_total = grid%ny_total
      allocate (this%taux_c(this%nx_total, this%ny_total), source=0.0_wp)
      allocate (this%tauy_c(this%nx_total, this%ny_total), source=0.0_wp)
      allocate (this%open_water(this%nx_total, this%ny_total), source=1.0_wp)
      this%cice_wind = bulk_forcing_wants_cice_wind(cfg)

      sf%has_heat = .true.
      sf%has_mass_flux = .true.
      sf%has_q_sw = .true.
   end subroutine bulk_forcing_configure

   ! ======================================================================
   ! Per-step apply (immediately after atm_state_update)
   ! ======================================================================

   subroutine bulk_forcing_apply(grid, metrics, bc, atm, ms, ice, this, ss, sf, cgrid)
       !! No-op unless both `this%enable` (the bulk-flux consumer) and `atm%enable` (the
       !! atmospheric-state provider) hold (`validate_config` requires one iff the other). Reads
       !! `this%cfg_atm`/`this%cfg_bulk` (latched at `bulk_forcing_configure`) rather than taking a
       !! `cfg` argument; the engine's per-step call site has no `cfg` in scope.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_bc_state_t), intent(in) :: bc
      type(atm_state_t), intent(in) :: atm
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_sea_ice_t), intent(inout) :: ice
         !! Read-only except under `this%cice_wind`, where the blend writes the surface stress and
         !! the `tau_a_x/y` it reads.
      type(bulk_forcing_t), intent(inout) :: this
      type(ocean_surface_stress_t), intent(inout) :: ss
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(ice_cgrid_metrics_t), intent(in), optional :: cgrid
         !! The ice C-grid metric set; REQUIRED under `this%cice_wind` (the face concentrations of the blend
         !! are rebuilt from it).

      integer :: nx, ny, ng, nxp, nyp, nz, idx_T, idx_Sarg
      logical :: cons_abs
      real(wp) :: lfus

      if (.not. this%enable) return
      if (.not. atm%enable) return
      if (.not. allocated(ms%tracers)) return
      idx_T = ms%idx_temperature
      if (idx_T <= 0) return

      ! TEOS-10: export theta = pt_from_ct(SA, CT) to the bulk formulae.
      ! The salinity tracer is the SA source; without one there is nothing
      ! to convert with, so the model T is passed as is.
      cons_abs = this%cons_abs .and. ms%idx_salinity > 0
      idx_Sarg = idx_T
      if (cons_abs) idx_Sarg = ms%idx_salinity

      nx = grid%nx_total
      ny = grid%ny_total
      ng = grid%nghost
      nxp = grid%nx_phys
      nyp = grid%ny_phys
      nz = ms%nz_ml

      ! Open-water fraction: only touch the sea-ice state when it is enabled (module docstring);
      ! `this%open_water` stays at its configure-time 1.0 seed otherwise.
      if (ice%enable) then
         call bulk_forcing_open_water_impl(nx, ny, ng, nxp, nyp, &
                                           ice%aice0, this%open_water)
      end if

      ! Latent heat of fusion charged for snow on open water, unless the sea-ice model books it:
      ! `[ocean.ice] snowfall /= 0` (`has_snowfall`) makes `ice_snowfall_ocean_share` deliver the
      ! same open-water share of `atm_fprec` through `heat_flux_diag` at the full enthalpy
      ! difference (melt + warming), which includes `L_f`; charging it here too would count it
      ! twice. Host-side scalar decision, no ice ARRAY is named.
      lfus = ICE_LAT_FUS
      if (ice%enable) then
         if (ice%has_snowfall) lfus = 0.0_wp
      end if

      call bulk_forcing_core_impl(nx, ny, ng, nxp, nyp, nz, this%cfg_bulk%n_iter, &
                                  this%cfg_atm%wind_relative, this%cfg_atm%ocean_albedo, &
                                  this%cfg_bulk%z_wind, this%cfg_bulk%z_ta, this%cfg_bulk%emissivity, &
                                  metrics%wet_T, metrics%angle_dx, &
                                  atm%uas, atm%vas, atm%tas, atm%huss, atm%psl, &
                                  atm%rlds, atm%rsds, atm%prra, atm%prsn, &
                                  ms%u_face_x_layer, ms%v_face_y_layer, &
                                  ms%tracers(idx_T)%c, ms%tracers(idx_Sarg)%c, ms%h_layer, ms%k_top, &
                                  cons_abs, this%open_water,.not. this%cice_wind, &
                                  this%taux_c, this%tauy_c, &
                                  sf%q_sens, sf%q_lat, sf%q_fus, sf%evap, sf%q_sw, sf%q_lw, &
                                  sf%lprec, sf%fprec, sf%p_surf_atm, &
                                  sf%heat_content_lprec, sf%heat_content_fprec, sf%cp, lfus)

      ! Scalar halo of the cell-centred stress (module docstring): the face average below needs a
      ! real neighbour-cell value in every ghost cell, including at tile/periodic seams.
      call ocean_halo_centre(this%taux_c)
      call ocean_halo_centre(this%tauy_c)

      ! Tripolar fold of the cell-centred pair as a VECTOR: copy the mirror cells into the north
      ! ghost rows (the centre-scalar fold, px-aware) and negate them (the fold's 180-degree
      ! rotation reverses both components). The face average below then forms the fold-line
      ! `tau_y` face from the cell on each side. (The zonal fold only touches ghost-row
      ! `taux_c`/`tau_x`, which the seam refresh below rewrites; kept for symmetry.)
      if (bc%north_fold) then
         call ocean_fold_wrap_centre_flat(grid, bc, this%taux_c, nx, ny, 1)
         call ocean_fold_wrap_centre_flat(grid, bc, this%tauy_c, nx, ny, 1)
         call bulk_forcing_negate_north_ghosts_impl(nx, ny, ng + nyp + 1, this%taux_c, this%tauy_c)
      end if

      call bulk_forcing_stress_face_impl(nx, ny, this%taux_c, this%tauy_c, ss%tau_x, ss%tau_y)

      ! The REAL vector exchange + periodic wrap + tripolar fold, and
      ! the `stress_mag` refresh KPP/EPBL read for u_* -- overwrites
      ! whatever sign the scalar halo above left at a fold row.
      call ocean_seam_refresh_surface_stress(ss, grid, bc)

      ! CICE-port sea ice: `ss` now holds the UNWEIGHTED wind stress.  Publish it as the field the blend
      ! reads (`ice%tau_a_x/y`), rebuild the face concentrations of the blend from the CURRENT aggregate
      ! (the one `aice0`, the open-water weight above, is the complement of), and let the blend write the
      ! surface stress `(1 - a) tau_wind - strocn` with the ice-ocean stress of the last ice step -- the
      ! one place the open-water fraction multiplies the wind stress (module docstring).
      if (this%cice_wind) then
         if (.not. (ice%dync%is_init .and. present(cgrid))) then
            error stop "bulk_forcing_apply: scheme='cice' needs the C-grid ice dynamics slot and its metrics"
         end if
         call bulk_forcing_copy_face_impl(nx, ny, ss%tau_x, ss%tau_y, ice%tau_a_x, ice%tau_a_y)
         call ice_dyn_c_face_fraction(grid, cgrid, ice)
         call ice_ocean_stress_flux_c(metrics, ss, ice, grid, bc)
      end if
   end subroutine bulk_forcing_apply

   pure subroutine bulk_forcing_copy_face_impl(nx, ny, src_x, src_y, dst_x, dst_y)
      !! `dst = src` on the two face arrays, every face (ghosts included).
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: src_x(nx + 1, ny), src_y(nx, ny + 1)
      real(wp), intent(inout) :: dst_x(nx + 1, ny), dst_y(nx, ny + 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx + 1)
         dst_x(i, j) = src_x(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         dst_y(i, j) = src_y(i, j)
      end do
   end subroutine bulk_forcing_copy_face_impl

   pure subroutine bulk_forcing_open_water_impl(nx, ny, ng, nxp, nyp, aice0, open_water)
       !! `open_water(i,j) = aice0(i,j)` over the physical interior: the scheme-neutral open-water
       !! fraction aggregate (`ocean_sea_ice_t%aice0`; category 0 of the SIS2 `part_size`, copied
       !! by `ice_aggregates_fill`). Explicit-shape, integer dims first (decl-order).
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: aice0(nx, ny)
      real(wp), intent(inout) :: open_water(nx, ny)
      integer :: i, j, ii, jj
      do concurrent(j=1:nyp, i=1:nxp) local(ii, jj)
         ii = ng + i
         jj = ng + j
         open_water(ii, jj) = aice0(ii, jj)
      end do
   end subroutine bulk_forcing_open_water_impl

   pure subroutine bulk_forcing_core_impl(nx, ny, ng, nxp, nyp, nz, n_iter, &
                                          wind_relative, ocean_albedo, z_wind, z_ta, emissivity, &
                                          wet_T, angle_dx, uas, vas, tas, huss, psl, &
                                          rlds, rsds, prra, prsn, &
                                          u_face_x_layer, v_face_y_layer, c_T, c_S, h_layer, k_top, &
                                          cons_abs, open_water, weight_stress, &
                                          taux_c, tauy_c, q_sens, q_lat, q_fus, evap, q_sw, q_lw, &
                                          lprec, fprec, p_surf_atm, &
                                          heat_content_lprec, heat_content_fprec, cp, lfus)
      !! One `bulk_flux_column` call per PHYSICAL T-cell (see the
      !! module docstring for why ghost cells are never touched here).
      !! Land / dry cells (`wet_T <= 0.5`) write explicit zero to every
      !! output, matching `bulk_flux_driver_2d`'s own NaN-safe `if`
      !! convention (a multiply by a zero mask would not scrub a NaN
      !! land input). Explicit-shape throughout, integer dims first.
      integer, intent(in) :: nx, ny, ng, nxp, nyp, nz, n_iter
      logical, intent(in) :: wind_relative
      real(wp), intent(in) :: ocean_albedo, z_wind, z_ta, emissivity
      real(wp), intent(in) :: wet_T(nx, ny), angle_dx(nx, ny)
      real(wp), intent(in) :: uas(nx, ny), vas(nx, ny), tas(nx, ny), huss(nx, ny), psl(nx, ny)
      real(wp), intent(in) :: rlds(nx, ny), rsds(nx, ny), prra(nx, ny), prsn(nx, ny)
      real(wp), intent(in) :: u_face_x_layer(nx + 1, ny, nz), v_face_y_layer(nx, ny + 1, nz)
      real(wp), intent(in) :: c_T(nx, ny, nz), c_S(nx, ny, nz), h_layer(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
         !! `ms%k_top`.  The surface layer (u, v, SST) is the first LIVE
         !! layer at or below it (`rdb_vl_first_live`), not a literal `nz`.
      real(wp), intent(in) :: open_water(nx, ny)
      logical, intent(in) :: weight_stress
         !! `.true.` (default scheme): the stress is multiplied by the open-water fraction.
         !! `.false.` (`scheme = "cice"`): the UNWEIGHTED stress; the blend applies `(1 - a)`.
         !! Every other output is weighted either way.
      real(wp), intent(inout) :: taux_c(nx, ny), tauy_c(nx, ny)
      real(wp), intent(inout) :: q_sens(nx, ny), q_lat(nx, ny), q_fus(nx, ny), evap(nx, ny)
      real(wp), intent(inout) :: q_sw(nx, ny), q_lw(nx, ny)
      real(wp), intent(inout) :: lprec(nx, ny), fprec(nx, ny), p_surf_atm(nx, ny)
      real(wp), intent(inout) :: heat_content_lprec(nx, ny), heat_content_fprec(nx, ny)
      logical, intent(in) :: cons_abs
         !! `.true.` under `[ocean.eos] ts_convention = "cons_abs"`
         !! (with a salinity tracer): the SST handed to the bulk formulae
         !! and to the longwave emission is `pt_from_ct(SA, CT)` of the top
         !! layer, SA = `c_S`.  `.false.` takes the model T as is
         !! (bit-identical default).
      real(wp), intent(in) :: cp
         !! Specific heat (J/kg/K) of the heat content of precipitation:
         !! `sf%cp` (`[ocean.eos] c_p`, default 3992).
      real(wp), intent(in) :: lfus
         !! Latent heat of fusion (J/kg) charged to the ocean for the snow
         !! that falls on open water (`q_fus = -lfus*fprec`);
         !! `ICE_LAT_FUS`, or 0 when the sea-ice model books it itself.

      integer :: i, j, ii, jj, kt
      real(wp) :: ow, cosA, sinA, u_g, v_g, u_c, v_c, sst, sst_f, sst_k, lw_up
      real(wp) :: taux, tauy, sens, lat, evp, cd, ch, ce, ustar

      do concurrent(j=1:nyp, i=1:nxp) &
         local(ii, jj, kt, ow, cosA, sinA, u_g, v_g, u_c, v_c, sst, sst_f, sst_k, lw_up, &
               taux, tauy, sens, lat, evp, cd, ch, ce, ustar)
         ii = ng + i
         jj = ng + j
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, ii, jj, k_top(ii, jj))
         if (wet_T(ii, jj) > 0.5_wp) then
            ow = open_water(ii, jj)
            cosA = rdb_sm_cos(angle_dx(ii, jj))
            sinA = rdb_sm_sin(angle_dx(ii, jj))
            u_g = cosA*uas(ii, jj) + sinA*vas(ii, jj)
            v_g = -sinA*uas(ii, jj) + cosA*vas(ii, jj)
            if (wind_relative) then
               ! Plain two-face mean: next to a closed face (velocity 0) the
               ! centre current is biased low by half the open-face speed, so
               ! the wind-relative stress is slightly overestimated there.
               ! Kept as is (changing it would move answers).
               u_c = 0.5_wp*(u_face_x_layer(ii, jj, kt) + u_face_x_layer(ii + 1, jj, kt))
               v_c = 0.5_wp*(v_face_y_layer(ii, jj, kt) + v_face_y_layer(ii, jj + 1, kt))
            else
               u_c = 0.0_wp
               v_c = 0.0_wp
            end if
            sst = c_T(ii, jj, kt)
            ! Bulk formulae and longwave emission take a POTENTIAL
            ! temperature; the model T is CT under cons_abs.  The heat
            ! content of the precipitation below keeps the model T
            ! (ocean-frame enthalpy with c_p).
            sst_f = sst
            if (cons_abs) then
               sst_f = pt_from_ct(c_S(ii, jj, kt), sst)
            end if
            call bulk_flux_column(u_g, v_g, u_c, v_c, tas(ii, jj), huss(ii, jj), psl(ii, jj), sst_f, &
                                  z_wind, z_ta, n_iter, &
                                  taux, tauy, sens, lat, evp, cd, ch, ce, ustar)
            sst_k = sst_f + BULK_T0_KELVIN
            lw_up = bulk_flux_longwave_up(sst_k, emissivity)

            if (weight_stress) then
               taux_c(ii, jj) = ow*taux
               tauy_c(ii, jj) = ow*tauy
            else
               taux_c(ii, jj) = taux
               tauy_c(ii, jj) = tauy
            end if
            q_sens(ii, jj) = ow*sens
            q_lat(ii, jj) = ow*lat
            evap(ii, jj) = -ow*evp
            q_sw(ii, jj) = ow*(1.0_wp - ocean_albedo)*rsds(ii, jj)
            q_lw(ii, jj) = ow*(rlds(ii, jj) - lw_up)
            lprec(ii, jj) = ow*prra(ii, jj)
            fprec(ii, jj) = ow*prsn(ii, jj)
            q_fus(ii, jj) = -lfus*fprec(ii, jj)
            p_surf_atm(ii, jj) = psl(ii, jj)
            heat_content_lprec(ii, jj) = cp*sst*lprec(ii, jj)
            heat_content_fprec(ii, jj) = cp*sst*fprec(ii, jj)
         else
            taux_c(ii, jj) = 0.0_wp
            tauy_c(ii, jj) = 0.0_wp
            q_sens(ii, jj) = 0.0_wp
            q_lat(ii, jj) = 0.0_wp
            evap(ii, jj) = 0.0_wp
            q_sw(ii, jj) = 0.0_wp
            q_lw(ii, jj) = 0.0_wp
            lprec(ii, jj) = 0.0_wp
            fprec(ii, jj) = 0.0_wp
            q_fus(ii, jj) = 0.0_wp
            p_surf_atm(ii, jj) = 0.0_wp
            heat_content_lprec(ii, jj) = 0.0_wp
            heat_content_fprec(ii, jj) = 0.0_wp
         end if
      end do
   end subroutine bulk_forcing_core_impl

   pure subroutine bulk_forcing_negate_north_ghosts_impl(nx, ny, j_lo, taux_c, tauy_c)
      !! Reverse the sign of both stress components in the north ghost
      !! rows `j_lo:ny` (storage) -- the vector part of the tripolar
      !! fold, applied after the scalar-copy fold has filled them.
      integer, intent(in) :: nx, ny, j_lo
      real(wp), intent(inout) :: taux_c(nx, ny), tauy_c(nx, ny)
      integer :: i, j

      do concurrent(j=j_lo:ny, i=1:nx)
         taux_c(i, j) = -taux_c(i, j)
         tauy_c(i, j) = -tauy_c(i, j)
      end do
   end subroutine bulk_forcing_negate_north_ghosts_impl

   pure subroutine bulk_forcing_stress_face_impl(nx, ny, taux_c, tauy_c, tau_x, tau_y)
       !! Cell-centred stress -> C-grid face average, ALL faces (interior and the two tile-edge
       !! faces per axis), inverting `ocean_surfstress_derived_impl`'s face -> centre average
       !! (`rdb_ocean_surface_stress`) so the two round-trip on a uniform field. Edge faces
       !! (`i=1`/`nx+1`, `j=1`/`ny+1`) are one-sided (only one neighbouring cell exists in the
       !! array) and are excluded from the interior loop by RANGE, never by an in-loop
       !! `i==1 .or. i==nx+1` guard (vectoriser edge bug).
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: taux_c(nx, ny), tauy_c(nx, ny)
      real(wp), intent(inout) :: tau_x(nx + 1, ny), tau_y(nx, ny + 1)
      integer :: i, j

      do concurrent(j=1:ny, i=2:nx)
         tau_x(i, j) = 0.5_wp*(taux_c(i - 1, j) + taux_c(i, j))
      end do
      do concurrent(j=1:ny)
         tau_x(1, j) = taux_c(1, j)
         tau_x(nx + 1, j) = taux_c(nx, j)
      end do

      do concurrent(j=2:ny, i=1:nx)
         tau_y(i, j) = 0.5_wp*(tauy_c(i, j - 1) + tauy_c(i, j))
      end do
      do concurrent(i=1:nx)
         tau_y(i, 1) = tauy_c(i, 1)
         tau_y(i, ny + 1) = tauy_c(i, ny)
      end do
   end subroutine bulk_forcing_stress_face_impl

#include "rdb_vanished_layer.inc"
#include "rdb_tracer_conc.inc"

#include "rdb_safe_math_core.inc"

#include "rdb_safe_math_trig.inc"

end module rdb_ocean_bulk_forcing
