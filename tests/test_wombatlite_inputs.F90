!! Adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0, see
!! LICENSES/CC-BY-4.0-WOMBAT-lite.txt).
!! Tests of the WOMBAT-lite external inputs (`rdb_wombatlite_inputs`): runoff loads, virtual fluxes from the salinity
!! restoring, the atmospheric CO2 series and dust iron.
!!
!! No oracle: every expectation is analytical.
!!   * runoff loads: a closed block gains `C R A t` of each tracer (concentration, runoff, area, time) to round-off,
!!     into the first live layer only (a dead top layer, owned cells only), the running mean of a constant runoff is the
!!     constant bitwise, of a varying one the arithmetic mean;
!!   * virtual fluxes: `F_x = (x_global / sal_global) F_restore` bitwise, the area integral of each is zero under the
!!     net-zero scaling (to round-off), `det` is untouched bitwise, the exported restoring flux is the one the deposit
!!     applies;
!!   * the CO2 helpers: exact at the records, linear between them, the leap-year day count, the end clamps, the span
!!     check; and (NetCDF builds) a synthetic series written, read back and refused / held at configure;
!!   * the engine (NetCDF builds): through the production step the carbon inventory of a closed island basin changes by
!!     exactly the time integral of the load fluxes, in-stage at ratio 1 and on the deferred path at ratio 4, with the
!!     runoff alone, the virtual fluxes alone and both; the virtual fluxes integrate to zero; knobs reach the slot;
!!     refusals. Restart: `tests/test_ocean_restart_engine.F90` case `wl_loads*`; decomposition: `wl_loads*` in
!!     `tests/mpi/test_ocean_decomp_bitid_mpi.F90`.
!!   * dust iron (`dust_*`): kernels on a block, the reader module, the engine's iron budget, inertness, refusals;
!!     restart `wl_dust_def`, decomposition `wl_dust`, calendar map in `test_rdb_calendar` / `test_ocean_data_input`.
module test_wombatlite_inputs
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_negative_inf
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_wombatlite_types, only: ocean_wombatlite_t, WL_NO3, WL_DET, WL_DIC, WL_ALK, WL_PHY, WL_ZOO, WL_CACO3, &
                                   WL_FE, WL_PHYFE, WL_ZOOFE, WL_DETFE
   use rdb_wombatlite_inputs, only: wl_loads_accumulate_impl, wl_loads_flux_impl, wl_loads_deposit_impl, &
                                    wl_co2_interp, wl_co2_axis_seconds, wl_co2_span_check, &
                                    wl_dust_accumulate_impl, wl_dust_accumulate_ow_impl, wl_dust_deposit_impl, &
                                    wl_dust_count_nonfinite
   use rdb_ocean_sss_restore, only: sss_export_impl, sss_deposit_impl, sss_cell_flux, sss_net_factors, &
                                    SSS_NET_NONE, SSS_NET_MEAN, SSS_NET_SCALE
   use rdb_wombatlite, only: ocean_wombatlite_loads_accumulate, ocean_wombatlite_step_inputs
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_error_ring, only: error_ring_clear, error_ring_count, error_ring_get
#ifndef RDB_NO_NETCDF
   use netcdf, only: nf90_put_var
   use rdb_io_netcdf, only: nc_create_file, nc_close, nc_def_dim, nc_def_var_3d, nc_enddef, rdb_def_var_1d, &
                            rdb_put_var_1d, nc_put_att
   use rdb_wombatlite_co2_file, only: wombatlite_co2_configure
   use rdb_wombatlite_dust, only: wombatlite_dust_configure, wombatlite_dust_apply
   use rdb_ocean_data_input, only: ocean_data_input_t, ocean_data_input_update_all
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
#endif
   implicit none
   private

   public :: collect_wombatlite_inputs_tests

   real(wp), parameter :: RHO0 = 1035.0_wp
   character(len=*), parameter :: NL = new_line("a")

contains

   subroutine collect_wombatlite_inputs_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("inputs_co2_interp_records_and_midpoints", test_co2_interp), &
                  new_unittest("inputs_co2_axis_leap_years", test_co2_axis), &
                  new_unittest("inputs_co2_span_check", test_co2_span), &
                  new_unittest("inputs_runoff_window_mean", test_runoff_mean), &
                  new_unittest("inputs_runoff_closed_block_gains_c_r_a_t", test_runoff_conserves), &
                  new_unittest("inputs_virtual_flux_exact_and_net_zero", test_virtual_flux), &
                  new_unittest("inputs_restore_export_is_the_deposited_flux", test_export_matches_deposit), &
                  new_unittest("inputs_everything_off_is_bitwise_inert", test_off_inert), &
                  new_unittest("inputs_slot_fields_and_bytes", test_slot), &
                  new_unittest("dust_block_gains_factor_flux_area_time", test_dust_block), &
                  new_unittest("dust_land_nan_never_read_and_window_mean", test_dust_window), &
                  new_unittest("dust_slot_fields_and_bytes", test_dust_slot), &
                  new_unittest("dust_refusals", test_dust_refusals) &
#ifndef RDB_NO_NETCDF
                  , new_unittest("inputs_co2_file_read_refuse_hold", test_co2_file) &
                  , new_unittest("inputs_knobs_reach_the_slot", test_knobs) &
                  , new_unittest("inputs_refusals", test_refusals) &
                  , new_unittest("inputs_engine_closes_carbon_budget", test_engine) &
                  , new_unittest("inputs_engine_co2_series", test_engine_co2) &
                  , new_unittest("inputs_engine_zero_loads_are_inert", test_engine_zero_loads) &
                  , new_unittest("dust_reader_module_calendar_and_open_water", test_dust_module) &
                  , new_unittest("dust_knobs_reach_the_slot", test_dust_knobs) &
                  , new_unittest("dust_engine_closes_iron_budget", test_dust_engine) &
                  , new_unittest("dust_engine_window_mean_of_a_varying_file", test_dust_engine_varying) &
                  , new_unittest("dust_engine_off_and_zero_are_bitwise_inert", test_dust_engine_inert) &
#endif
                  ]
   end subroutine collect_wombatlite_inputs_tests

   ! ------------------------------------------------------------------
   ! CO2 helpers
   ! ------------------------------------------------------------------

   subroutine test_co2_interp(error)
      !! Exact at every record, linear between, the end values outside with the out-of-range flag, one record.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: T(4) = [0.0_wp, 100.0_wp, 250.0_wp, 1000.0_wp]
      real(wp), parameter :: V(4) = [2.8e-4_wp, 3.0e-4_wp, 3.6e-4_wp, 4.2e-4_wp]
      real(wp) :: x
      integer :: oor, k

      do k = 1, 4
         call wl_co2_interp(4, T, V, T(k), x, oor)
         call check(error, x == V(k) .and. oor == 0, "exact at a record (the end records included)")
         if (allocated(error)) return
      end do
      call wl_co2_interp(4, T, V, 50.0_wp, x, oor)
      call check(error, abs(x - 2.9e-4_wp) <= 1.0e-18_wp .and. oor == 0, "mid-interval is the mean of the two records")
      if (allocated(error)) return
      call wl_co2_interp(4, T, V, 175.0_wp, x, oor)
      call check(error, abs(x - (3.0e-4_wp + (75.0_wp/150.0_wp)*6.0e-5_wp)) <= 1.0e-18_wp, "linear in time (unequal spacing)")
      if (allocated(error)) return
      call wl_co2_interp(4, T, V, -5.0_wp, x, oor)
      call check(error, x == V(1) .and. oor == -1, "before the table: the first value, flagged")
      if (allocated(error)) return
      call wl_co2_interp(4, T, V, 1.0e6_wp, x, oor)
      call check(error, x == V(4) .and. oor == 1, "after the table: the last value, flagged")
      if (allocated(error)) return
      call wl_co2_interp(1, T(1:1), V(1:1), 3.0_wp, x, oor)
      call check(error, x == V(1) .and. oor == 1, "a one-record table is held")
   end subroutine test_co2_interp

   subroutine test_co2_axis(error)
      !! The CF axis -> seconds since `start_date` through the calendar: the length of February in a leap year, the
      !! century that is not a leap year, a mid-year stamp, other units, and the refusal of bad units or dates.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t(3)
      logical :: ok

      ! 1999-01-01, 2000-01-01, 2001-01-01 as "days since 1999-01-01": the year 2000 has 366 days.
      call wl_co2_axis_seconds(3, [0.0_wp, 365.0_wp, 731.0_wp], "days since 1999-01-01", "2000-01-01", t, ok)
      call check(error, ok .and. t(1) == -365.0_wp*86400.0_wp .and. t(2) == 0.0_wp .and. t(3) == 366.0_wp*86400.0_wp, &
                 "leap year 2000 has 366 days")
      if (allocated(error)) return
      ! 2000-02-29 and 2000-03-01 from a start on 2000-02-28 (units hours since 1950-01-01 00:00:00).
      call wl_co2_axis_seconds(3, [(18320.0_wp)*24.0_wp, (18321.0_wp)*24.0_wp, (18322.0_wp)*24.0_wp], &
                               "hours since 1950-01-01 00:00:00", "2000-02-28", t, ok)
      call check(error, ok .and. t(1) == 0.0_wp .and. t(2) == 86400.0_wp .and. t(3) == 2.0_wp*86400.0_wp, &
                 "2000-02-28 -> 02-29 -> 03-01: one day each (29 February exists)")
      if (allocated(error)) return
      ! 1900 is not a leap year: 59 days after 1900-01-01 is 1900-03-01.
      call wl_co2_axis_seconds(3, [58.0_wp, 59.0_wp, 60.0_wp], "days since 1900-01-01", "1900-03-01", t, ok)
      call check(error, ok .and. t(1) == -86400.0_wp .and. t(2) == 0.0_wp .and. t(3) == 86400.0_wp, &
                 "1900 is not a leap year")
      if (allocated(error)) return
      ! A mid-year stamp (1 July) against a 1 January start in the same leap year: 182 days = 31+29+31+30+31+30.
      call wl_co2_axis_seconds(3, [0.0_wp, 1.0_wp, 2.0_wp], "days since 2000-07-01", "2000-01-01", t, ok)
      call check(error, ok .and. t(1) == 182.0_wp*86400.0_wp .and. t(2) == 183.0_wp*86400.0_wp, &
                 "a mid-year stamp lands 182 days after 1 January of a leap year")
      if (allocated(error)) return
      call wl_co2_axis_seconds(3, [0.0_wp, 1.0_wp, 2.0_wp], "furlongs since 2000-07-01", "2000-01-01", t, ok)
      call check(error,.not. ok, "an unknown unit is refused")
      if (allocated(error)) return
      call wl_co2_axis_seconds(3, [0.0_wp, 1.0_wp, 2.0_wp], "days since 2000-07-01", "2000-13-01", t, ok)
      call check(error,.not. ok, "an impossible start date is refused")
   end subroutine test_co2_axis

   subroutine test_co2_span(error)
      !! The configure-time span check: inside, before the start, after the end, both, empty.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: T(3) = [-100.0_wp, 50.0_wp, 900.0_wp]
      integer :: st

      call wl_co2_span_check(3, T, 900.0_wp, st)
      call check(error, st == 0, "the span ends exactly on the last record: inside")
      if (allocated(error)) return
      call wl_co2_span_check(3, T, 901.0_wp, st)
      call check(error, st == 1, "the run ends after the table")
      if (allocated(error)) return
      call wl_co2_span_check(2, T(2:3), 800.0_wp, st)
      call check(error, st == -1, "the table starts after the start date")
      if (allocated(error)) return
      call wl_co2_span_check(2, T(2:3), 1.0e5_wp, st)
      call check(error, st == 2, "both ends outside")
      if (allocated(error)) return
      call wl_co2_span_check(0, T(1:0), 10.0_wp, st)
      call check(error, st == -2, "an empty table")
   end subroutine test_co2_span

   ! ------------------------------------------------------------------
   ! Kernels on a small block
   ! ------------------------------------------------------------------

   subroutine fill_block(nx, ny, nz, h, ktop)
      !! `nz` 10 m layers. Column (3,3) is land (no live layer), column (4,3) has a dead top layer.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(out) :: h(nx, ny, nz)
      integer, intent(out) :: ktop(nx, ny)

      h = 10.0_wp
      h(3, 3, :) = 0.0_wp
      h(4, 3, nz) = 0.0_wp
      ktop = nz
   end subroutine fill_block

   function content_change(nx, ny, nz, is, ie, js, je, h, c, c0, area) result(s)
      !! `Rho_0 area sum h (c - c0)` over the owned cells (content gained, mol): the difference is formed per cell, so
      !! the round-off is that of the small change and not of the whole inventory.
      integer, intent(in) :: nx, ny, nz, is, ie, js, je
      real(wp), intent(in) :: h(nx, ny, nz), c(nx, ny, nz), c0(nx, ny, nz), area
      real(wp) :: s
      integer :: i, j, k

      s = 0.0_wp
      do k = 1, nz
         do j = js, je
            do i = is, ie
               s = s + RHO0*area*h(i, j, k)*(c(i, j, k) - c0(i, j, k))
            end do
         end do
      end do
   end function content_change

   subroutine test_runoff_mean(error)
      !! The running mean of the window: the constant bitwise (first step `w = 1` into a zeroed mean), a varying runoff
      !! the arithmetic mean, owned cells only.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 5, NY = 4, N = 4
      real(wp), parameter :: DT = 600.0_wp
      real(wp) :: lr(NX, NY), acc(NX, NY), tacc, w, vals(N), sum_v
      integer :: n_

      lr = 3.0e-5_wp
      acc = 0.0_wp
      tacc = 0.0_wp
      !$omp target data map(to: lr) map(tofrom: acc)
      do n_ = 1, N
         w = DT/(tacc + DT)
         call wl_loads_accumulate_impl(NX, NY, 2, 4, 2, 3, w, lr, acc)
         tacc = tacc + DT
      end do
      !$omp end target data
      call check(error, all(acc(2:4, 2:3) == 3.0e-5_wp), "a constant runoff: the window mean is the constant, bitwise")
      if (allocated(error)) return
      call check(error, acc(1, 1) == 0.0_wp .and. acc(5, 4) == 0.0_wp, "cells outside the owned range are not written")
      if (allocated(error)) return
      vals = [1.0e-5_wp, 4.0e-5_wp, 0.0_wp, 7.0e-5_wp]
      acc = 0.0_wp
      tacc = 0.0_wp
      sum_v = 0.0_wp
      do n_ = 1, N
         lr = vals(n_)
         sum_v = sum_v + vals(n_)
         w = DT/(tacc + DT)
         !$omp target data map(to: lr) map(tofrom: acc)
         call wl_loads_accumulate_impl(NX, NY, 2, 4, 2, 3, w, lr, acc)
         !$omp end target data
         tacc = tacc + DT
      end do
      call check(error, abs(acc(3, 3) - sum_v/real(N, wp)) <= 1.0e-18_wp, "a varying runoff: the window mean is the mean")
   end subroutine test_runoff_mean

   subroutine test_runoff_conserves(error)
      !! A closed block with a constant runoff `R` and concentrations `C`: after `n` source calls of `dt` each tracer's
      !! inventory has changed by exactly `C R A n dt`, into the first live layer of every wet column only (the layer
      !! below a dead top layer; nothing on land, nothing outside the owned range, nothing in `phy`-like other layers).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 7, NY = 6, NZ = 4, NCALL = 5
      real(wp), parameter :: DT = 3600.0_wp, AREA = 1.0e6_wp
      real(wp), parameter :: C(4) = [1.0e-5_wp, 1.0e-6_wp, 1.0e-3_wp, 1.2e-3_wp]
      real(wp) :: h(NX, NY, NZ), c0(4, NX, NY, NZ), tr(4, NX, NY, NZ)
      real(wp) :: no3(NX, NY, NZ), det(NX, NY, NZ), dic(NX, NY, NZ), alk(NX, NY, NZ)
      real(wp) :: lr(NX, NY), acc(NX, NY), fres(NX, NY), f1(NX, NY), f2(NX, NY), f3(NX, NY), f4(NX, NY)
      real(wp) :: d(4), expect, worst, rsum
      integer :: ktop(NX, NY), n, i, j, k
      logical :: only_top, ghosts_ok

      call fill_block(NX, NY, NZ, h, ktop)
      do k = 1, NZ
         no3(:, :, k) = 5.0e-6_wp + 1.0e-7_wp*real(k, wp)
         det(:, :, k) = 2.0e-7_wp
         dic(:, :, k) = 2.0e-3_wp
         alk(:, :, k) = 2.3e-3_wp
      end do
      c0(1, :, :, :) = no3
      c0(2, :, :, :) = det
      c0(3, :, :, :) = dic
      c0(4, :, :, :) = alk
      lr = 0.0_wp
      do j = 2, 5
         do i = 2, 6
            if (i /= 3 .or. j /= 3) lr(i, j) = 2.0e-5_wp*(1.0_wp + 0.1_wp*real(i, wp) + 0.05_wp*real(j, wp))
         end do
      end do
      lr(1, 1) = 9.0_wp         ! a ghost sample: never read into a deposit
      lr(7, 6) = 9.0_wp
      rsum = sum(lr(2:6, 2:5))
      fres = 0.0_wp
      acc = 0.0_wp
      f1 = -1.0_wp
      f2 = -1.0_wp
      f3 = -1.0_wp
      f4 = -1.0_wp
      !$omp target data map(to: h, ktop, lr, fres) map(tofrom: no3, det, dic, alk, acc, f1, f2, f3, f4)
      ! one step per window: `w = 1` into the zeroed mean gives the runoff itself, held over the calls
      call wl_loads_accumulate_impl(NX, NY, 2, 6, 2, 5, 1.0_wp, lr, acc)
      do n = 1, NCALL
         call wl_loads_flux_impl(NX, NY, 2, 6, 2, 5, .true., .false., C(1), C(2), C(3), C(4), 0.0_wp, 0.0_wp, 0.0_wp, &
                                 acc, fres, f1, f2, f3, f4)
         call wl_loads_deposit_impl(NX, NY, NZ, 2, 6, 2, 5, DT, RHO0, .true., h, ktop, f1, f2, f3, f4, no3, det, dic, alk)
      end do
      !$omp end target data
      d(1) = content_change(NX, NY, NZ, 2, 6, 2, 5, h, no3, c0(1, :, :, :), AREA)
      d(2) = content_change(NX, NY, NZ, 2, 6, 2, 5, h, det, c0(2, :, :, :), AREA)
      d(3) = content_change(NX, NY, NZ, 2, 6, 2, 5, h, dic, c0(3, :, :, :), AREA)
      d(4) = content_change(NX, NY, NZ, 2, 6, 2, 5, h, alk, c0(4, :, :, :), AREA)
      worst = 0.0_wp
      do n = 1, 4
         expect = C(n)*rsum*AREA*real(NCALL, wp)*DT
         worst = max(worst, abs(d(n) - expect)/expect)
      end do
      call check(error, worst < 1.0e-12_wp, "each tracer gains C R A n dt (relative error < 1e-12)")
      if (allocated(error)) return
      tr(1, :, :, :) = no3
      tr(2, :, :, :) = det
      tr(3, :, :, :) = dic
      tr(4, :, :, :) = alk
      only_top = .true.
      ghosts_ok = .true.
      do n = 1, 4
         do k = 1, NZ
            do j = 1, NY
               do i = 1, NX
                  if (tr(n, i, j, k) /= c0(n, i, j, k)) then
                     if (i < 2 .or. i > 6 .or. j < 2 .or. j > 5) ghosts_ok = .false.
                     if (i == 3 .and. j == 3) ghosts_ok = .false.
                     if (k /= NZ - merge(1, 0, i == 4 .and. j == 3)) only_top = .false.
                  end if
               end do
            end do
         end do
      end do
      call check(error, only_top, "only the first live layer receives the load (the layer below a dead top layer)")
      if (allocated(error)) return
      call check(error, ghosts_ok, "nothing is deposited on land or outside the owned range")
   end subroutine test_runoff_conserves

   subroutine make_restore_block(nx, ny, nz, h, ktop, c, tgt, wet, cover, flux)
      !! A salinity field and a target that restore in both directions, the owned cells `2:nx-1`, `2:ny-1`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(out) :: h(nx, ny, nz), c(nx, ny, nz), tgt(nx, ny), wet(nx, ny), cover(nx, ny), flux(nx, ny)
      integer, intent(out) :: ktop(nx, ny)
      integer :: i, j

      call fill_block(nx, ny, nz, h, ktop)
      do j = 1, ny
         do i = 1, nx
            c(i, j, :) = 34.0_wp + 0.35_wp*real(i, wp) - 0.1_wp*real(j, wp)
            tgt(i, j) = 34.6_wp + 0.5_wp*sin(0.9_wp*real(i, wp)) + 0.3_wp*cos(1.3_wp*real(j, wp))   ! safe-math-ok: test data
            wet(i, j) = 1.0_wp
            cover(i, j) = 0.0_wp
         end do
      end do
      wet(3, 3) = 0.0_wp
      flux = 0.0_wp
   end subroutine make_restore_block

   subroutine test_virtual_flux(error)
      !! `F_x = (x_global/sal_global) F_restore` bitwise for `no3`, `dic`, `alk`; with the restoring flux net-zero
      !! (`sss_net_factors` scaling over the owned cells) the area integral of each virtual flux is zero to round-off;
      !! `det` is untouched bitwise (no flux, no deposit).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 7, NY = 6, NZ = 4
      real(wp), parameter :: AREA = 1.0e6_wp, DT = 3600.0_wp
      real(wp), parameter :: SALG = 34.6_wp, DICG = 1.90e-3_wp, ALKG = 2.225e-3_wp, NO3G = 4.512e-6_wp
      real(wp) :: h(NX, NY, NZ), c(NX, NY, NZ), tgt(NX, NY), wet(NX, NY), cover(NX, NY), fexp(NX, NY)
      real(wp) :: lr(NX, NY), f1(NX, NY), f2(NX, NY), f3(NX, NY), f4(NX, NY)
      real(wp) :: no3(NX, NY, NZ), det(NX, NY, NZ), dic(NX, NY, NZ), alk(NX, NY, NZ), det0(NX, NY, NZ), no30(NX, NY, NZ)
      real(wp) :: coef, p, nsum, fpos, fneg, f, pw, s1, s3, s4, sabs
      integer :: ktop(NX, NY), i, j
      logical :: exact

      call make_restore_block(NX, NY, NZ, h, ktop, c, tgt, wet, cover, fexp)
      coef = RHO0*0.5_wp/86400.0_wp
      p = 0.0_wp
      nsum = 0.0_wp
      do j = 2, 5
         do i = 2, 6
            call sss_cell_flux(c(i, j, NZ - merge(1, 0, i == 4 .and. j == 3)), tgt(i, j), wet(i, j), coef, &
                               999.0_wp, .false., f, pw)
            p = p + AREA*max(f, 0.0_wp)
            nsum = nsum + AREA*min(f, 0.0_wp)
         end do
      end do
      call check(error, p > 0.0_wp .and. nsum < 0.0_wp, "the restoring flux has both signs")
      if (allocated(error)) return
      call sss_net_factors(p, nsum, fpos, fneg)
      !$omp target data map(to: h, ktop, c, tgt, wet, cover) map(tofrom: fexp)
      call sss_export_impl(NX, NY, NZ, c, h, tgt, wet, cover, .false., ktop, coef, 999.0_wp, .false., SSS_NET_SCALE, &
                           fpos, fneg, 0.0_wp, fexp)
      !$omp end target data
      s1 = 0.0_wp
      sabs = 0.0_wp
      do j = 2, 5
         do i = 2, 6
            s1 = s1 + AREA*fexp(i, j)
            sabs = sabs + AREA*abs(fexp(i, j))
         end do
      end do
      call check(error, abs(s1) <= 1.0e-12_wp*sabs, "the exported restoring flux integrates to zero (net-zero scaling)")
      if (allocated(error)) return

      lr = 0.0_wp
      f1 = 0.0_wp
      f2 = 0.0_wp
      f3 = 0.0_wp
      f4 = 0.0_wp
      no3 = 5.0e-6_wp
      det = 2.0e-7_wp
      dic = 2.0e-3_wp
      alk = 2.3e-3_wp
      det0 = det
      no30 = no3
      !$omp target data map(to: h, ktop, lr, fexp) map(tofrom: f1, f2, f3, f4, no3, det, dic, alk)
      call wl_loads_flux_impl(NX, NY, 2, 6, 2, 5, .false., .true., 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, &
                              1.0_wp*(NO3G/SALG), 1.0_wp*(DICG/SALG), 1.0_wp*(ALKG/SALG), lr, fexp, f1, f2, f3, f4)
      call wl_loads_deposit_impl(NX, NY, NZ, 2, 6, 2, 5, DT, RHO0, .false., h, ktop, f1, f2, f3, f4, no3, det, dic, alk)
      !$omp end target data
      exact = .true.
      do j = 2, 5
         do i = 2, 6
            if (f1(i, j) /= (NO3G/SALG)*fexp(i, j) .or. f3(i, j) /= (DICG/SALG)*fexp(i, j) .or. &
                f4(i, j) /= (ALKG/SALG)*fexp(i, j) .or. f2(i, j) /= 0.0_wp) exact = .false.
         end do
      end do
      call check(error, exact, "F_x = (x_global / sal_global) F_restore, bitwise; det has no virtual flux")
      if (allocated(error)) return
      s1 = 0.0_wp
      s3 = 0.0_wp
      s4 = 0.0_wp
      do j = 2, 5
         do i = 2, 6
            s1 = s1 + AREA*f1(i, j)
            s3 = s3 + AREA*f3(i, j)
            s4 = s4 + AREA*f4(i, j)
         end do
      end do
      call check(error, abs(s1) <= 1.0e-12_wp*(NO3G/SALG)*sabs .and. abs(s3) <= 1.0e-12_wp*(DICG/SALG)*sabs .and. &
                 abs(s4) <= 1.0e-12_wp*(ALKG/SALG)*sabs, "the area integral of each virtual flux is zero (global redistribution)")
      if (allocated(error)) return
      call check(error, all(det == det0), "det is untouched, bitwise")
      if (allocated(error)) return
      call check(error, any(no3 /= no30), "the virtual flux is not vacuous")
   end subroutine test_virtual_flux

   subroutine test_export_matches_deposit(error)
      !! `sss_export_impl` returns the flux `sss_deposit_impl` applies, for each net-adjustment mode: the salinity
      !! change of the deposit times the layer thickness is `dt/Rho_0` times the exported flux.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 7, NY = 6, NZ = 4
      real(wp), parameter :: AREA = 1.0e6_wp, DT = 1800.0_wp
      real(wp) :: h(NX, NY, NZ), c(NX, NY, NZ), c1(NX, NY, NZ), bud(NX, NY, NZ)
      real(wp) :: tgt(NX, NY), wet(NX, NY), cover(NX, NY), fexp(NX, NY)
      real(wp) :: coef, p, nsum, fpos, fneg, shift, aopen, f, pw, worst
      integer :: ktop(NX, NY), i, j, kt, mode, nmode
      integer, parameter :: MODES(3) = [SSS_NET_NONE, SSS_NET_MEAN, SSS_NET_SCALE]

      call make_restore_block(NX, NY, NZ, h, ktop, c, tgt, wet, cover, fexp)
      coef = RHO0*0.5_wp/86400.0_wp
      p = 0.0_wp
      nsum = 0.0_wp
      aopen = 0.0_wp
      do j = 2, 5
         do i = 2, 6
            kt = NZ - merge(1, 0, i == 4 .and. j == 3)
            call sss_cell_flux(c(i, j, kt), tgt(i, j), wet(i, j), coef, 999.0_wp, .false., f, pw)
            p = p + AREA*max(f, 0.0_wp)
            nsum = nsum + AREA*min(f, 0.0_wp)
            aopen = aopen + AREA*pw
         end do
      end do
      worst = 0.0_wp
      do nmode = 1, 3
         mode = MODES(nmode)
         fpos = 1.0_wp
         fneg = 1.0_wp
         shift = 0.0_wp
         if (mode == SSS_NET_SCALE) call sss_net_factors(p, nsum, fpos, fneg)
         if (mode == SSS_NET_MEAN) shift = (p + nsum)/aopen
         c1 = c
         bud = 0.0_wp
         fexp = 0.0_wp
         !$omp target data map(to: h, ktop, tgt, wet, cover) map(tofrom: c1, bud, fexp) map(to: c)
         call sss_export_impl(NX, NY, NZ, c, h, tgt, wet, cover, .false., ktop, coef, 999.0_wp, .false., mode, &
                              fpos, fneg, shift, fexp)
         call sss_deposit_impl(NX, NY, NZ, c1, bud, h, tgt, wet, cover, .false., ktop, coef, 999.0_wp, .false., &
                               mode, fpos, fneg, shift, DT/RHO0)
         !$omp end target data
         do j = 2, 5
            do i = 2, 6
               kt = NZ - merge(1, 0, i == 4 .and. j == 3)
               if (wet(i, j) == 0.0_wp) then
                  call check(error, fexp(i, j) == 0.0_wp .or. mode == SSS_NET_MEAN, "no flux on land")
                  if (allocated(error)) return
                  cycle
               end if
               worst = max(worst, abs((c1(i, j, kt) - c(i, j, kt))*h(i, j, kt) - DT/RHO0*fexp(i, j)) &
                           /max(abs(DT/RHO0*fexp(i, j)), 1.0e-6_wp))
            end do
         end do
      end do
      call check(error, worst < 1.0e-9_wp, "the exported flux is the deposited flux in every net-adjustment mode")
   end subroutine test_export_matches_deposit

   subroutine test_off_inert(error)
      !! Both switches off: every flux is exactly zero and the deposit leaves every tracer bitwise unchanged.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 7, NY = 6, NZ = 4
      real(wp) :: h(NX, NY, NZ), a(NX, NY, NZ), b(NX, NY, NZ), c(NX, NY, NZ), d(NX, NY, NZ), a0(NX, NY, NZ)
      real(wp) :: b0(NX, NY, NZ), c0(NX, NY, NZ), d0(NX, NY, NZ)
      real(wp) :: lr(NX, NY), fr(NX, NY), f1(NX, NY), f2(NX, NY), f3(NX, NY), f4(NX, NY)
      integer :: ktop(NX, NY)

      call fill_block(NX, NY, NZ, h, ktop)
      a = 5.0e-6_wp
      b = 2.0e-7_wp
      c = 2.0e-3_wp
      d = 2.3e-3_wp
      a0 = a
      b0 = b
      c0 = c
      d0 = d
      lr = 3.0e-5_wp
      fr = 4.0e-3_wp
      f1 = 7.0_wp
      f2 = 7.0_wp
      f3 = 7.0_wp
      f4 = 7.0_wp
      !$omp target data map(to: h, ktop, lr, fr) map(tofrom: f1, f2, f3, f4, a, b, c, d)
      call wl_loads_flux_impl(NX, NY, 2, 6, 2, 5, .false., .false., 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, &
                              lr, fr, f1, f2, f3, f4)
      call wl_loads_deposit_impl(NX, NY, NZ, 2, 6, 2, 5, 3600.0_wp, RHO0, .false., h, ktop, f1, f2, f3, f4, a, b, c, d)
      !$omp end target data
      call check(error, all(f1(2:6, 2:5) == 0.0_wp) .and. all(f2(2:6, 2:5) == 0.0_wp) .and. all(f3(2:6, 2:5) == 0.0_wp) &
                 .and. all(f4(2:6, 2:5) == 0.0_wp), "no input: all four fluxes are exactly zero")
      if (allocated(error)) return
      call check(error, all(a == a0) .and. all(b == b0) .and. all(c == c0) .and. all(d == d0), &
                 "no input: the tracers are bitwise unchanged")
   end subroutine test_off_inert

   subroutine test_slot(error)
      !! The slot: with the loads off no field is allocated; with them on the six 2-D fields exist and `bytes` counts
      !! them; the per-call window accumulation of the slot routine follows the kernel; `destroy` releases them.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_wombatlite_t) :: wl
      type(ocean_surface_flux_t) :: sf
      integer(int64) :: b0, b1, n2

      call grid%init(5, 4, 2, 1.0_wp, 1.0_wp)
      call wl%init()
      wl%sources = .true.
      call wl%alloc(grid, 3)
      b0 = wl%bytes()
      call check(error,.not. allocated(wl%ld_no3) .and. .not. allocated(wl%vf_restore) .and. .not. allocated(wl%ld_acc_lr), &
                 "no load fields with the loads off")
      if (allocated(error)) return
      call wl%destroy()
      call wl%init()
      wl%sources = .true.
      wl%runoff_loads = .true.
      wl%virtual_flux = .true.
      call wl%alloc(grid, 3)
      b1 = wl%bytes()
      n2 = int(grid%nx_total*grid%ny_total, int64)
      call check(error, allocated(wl%ld_no3) .and. allocated(wl%ld_det) .and. allocated(wl%ld_dic) .and. &
                 allocated(wl%ld_alk) .and. allocated(wl%ld_acc_lr) .and. allocated(wl%vf_restore), "the six fields exist")
      if (allocated(error)) return
      call check(error, b1 - b0 == int(storage_size(0.0_wp)/8, int64)*6_int64*n2, "bytes() counts the six 2-D load fields")
      if (allocated(error)) return
      allocate (sf%lrunoff(grid%nx_total, grid%ny_total), source=2.0e-5_wp)
      ! The accumulation kernel runs on the device of a GPU build (`mem:separate`): map the two arrays it touches.
      !$omp target enter data map(to: sf%lrunoff, wl%ld_acc_lr)
      call ocean_wombatlite_loads_accumulate(grid, sf, wl, 600.0_wp)
      call ocean_wombatlite_loads_accumulate(grid, sf, wl, 600.0_wp)
      !$omp target update from(wl%ld_acc_lr)
      call check(error, wl%ld_n_acc == 2.0_wp .and. wl%ld_t_acc == 1200.0_wp, "two steps folded into the window")
      if (allocated(error)) return
      call check(error, wl%ld_acc_lr(3, 3) == 2.0e-5_wp .and. wl%ld_acc_lr(1, 1) == 0.0_wp, &
                 "the window mean is the constant on owned cells only")
      if (allocated(error)) return
      call ocean_wombatlite_step_inputs(grid, sf, wl, 1800.0_wp, 600.0_wp)
      !$omp target update from(wl%ld_acc_lr)
      call check(error, wl%t_step_end == 2400.0_wp .and. wl%ld_n_acc == 3.0_wp, "the step input call stamps the time and folds")
      if (allocated(error)) return
      wl%runoff_loads = .false.
      wl%ld_n_acc = 0.0_wp
      call ocean_wombatlite_loads_accumulate(grid, sf, wl, 600.0_wp)
      call check(error, wl%ld_n_acc == 0.0_wp, "runoff_loads off: the accumulation is a no-op")
      !$omp target exit data map(delete: sf%lrunoff, wl%ld_acc_lr)
      if (allocated(error)) return
      call wl%destroy()
      call check(error, wl%bytes() == 0_int64 .and. .not. allocated(wl%ld_no3) .and. .not. wl%runoff_loads, &
                 "destroy releases the fields and resets the knobs")
   end subroutine test_slot

   ! ------------------------------------------------------------------
   ! Dust iron: kernels on a small block
   ! ------------------------------------------------------------------

   subroutine test_dust_block(error)
      !! A closed block with a constant dust flux `F`, factor `K`: after `n` deposits of `dt` the iron inventory has
      !! changed by exactly `K F A_wet n dt` (relative error < 1e-12), into the first live layer of every wet column
      !! only (the layer below a dead top layer), nothing on land (where the file's value is NaN) or outside the owned
      !! range; the kept flux `f_fe` is the window mean, bitwise.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 7, NY = 6, NZ = 4, NCALL = 5
      real(wp), parameter :: DT = 3600.0_wp, AREA = 1.0e6_wp, KF = 2.5_wp
      real(wp) :: h(NX, NY, NZ), fe(NX, NY, NZ), fe0(NX, NY, NZ), raw(NX, NY), wet(NX, NY), acc(NX, NY), f_fe(NX, NY)
      real(wp) :: d, expect, fsum
      integer :: ktop(NX, NY), n, i, j, k
      logical :: only_top, ghosts_ok

      call fill_block(NX, NY, NZ, h, ktop)
      do k = 1, NZ
         fe(:, :, k) = 5.0e-10_wp*(1.0_wp + 0.1_wp*real(k, wp))
      end do
      fe0 = fe
      wet = 1.0_wp
      wet(3, 3) = 0.0_wp
      raw = 3.0e-9_wp
      do j = 1, NY
         do i = 1, NX
            raw(i, j) = raw(i, j)*(1.0_wp + 0.1_wp*real(i, wp) + 0.05_wp*real(j, wp))
         end do
      end do
      raw(3, 3) = ieee_value(0.0_wp, ieee_quiet_nan)   ! a land point holding a fill value
      raw(1, 1) = 9.0_wp                                ! ghost samples: never read into a deposit
      raw(7, 6) = 9.0_wp
      fsum = 0.0_wp
      do j = 2, 5
         do i = 2, 6
            if (wet(i, j) > 0.5_wp) fsum = fsum + KF*raw(i, j)
         end do
      end do
      acc = 0.0_wp
      f_fe = -1.0_wp
      !$omp target data map(to: h, ktop, raw, wet) map(tofrom: fe, acc, f_fe)
      call wl_dust_accumulate_impl(NX, NY, 2, 6, 2, 5, 1.0_wp, KF, raw, wet, acc)
      do n = 1, NCALL
         call wl_dust_deposit_impl(NX, NY, NZ, 2, 6, 2, 5, DT, RHO0, h, ktop, acc, f_fe, fe)
      end do
      !$omp end target data
      d = content_change(NX, NY, NZ, 2, 6, 2, 5, h, fe, fe0, AREA)
      expect = fsum*AREA*real(NCALL, wp)*DT
      call check(error, abs(d - expect) <= 1.0e-12_wp*expect, "iron inventory gains K F A n dt (relative error < 1e-12)")
      if (allocated(error)) return
      call check(error, acc(3, 3) == 0.0_wp .and. f_fe(3, 3) == 0.0_wp, "a NaN on land is never read: the flux there is exactly 0")
      if (allocated(error)) return
      call check(error, all(f_fe(2:6, 2:5) == acc(2:6, 2:5)) .and. f_fe(1, 1) == -1.0_wp .and. acc(1, 1) == 0.0_wp, &
                 "the kept flux is the window mean on the owned cells only")
      if (allocated(error)) return
      call check(error, acc(4, 2) == KF*raw(4, 2), "a constant flux: the window mean is K x the file value, bitwise")
      if (allocated(error)) return
      only_top = .true.
      ghosts_ok = .true.
      do k = 1, NZ
         do j = 1, NY
            do i = 1, NX
               if (fe(i, j, k) /= fe0(i, j, k)) then
                  if (i < 2 .or. i > 6 .or. j < 2 .or. j > 5) ghosts_ok = .false.
                  if (i == 3 .and. j == 3) ghosts_ok = .false.
                  if (k /= NZ - merge(1, 0, i == 4 .and. j == 3)) only_top = .false.
               end if
            end do
         end do
      end do
      call check(error, only_top, "only the first live layer receives the dust (the layer below a dead top layer)")
      if (allocated(error)) return
      call check(error, ghosts_ok, "nothing is deposited on land or outside the owned range")
   end subroutine test_dust_block

   subroutine test_dust_window(error)
      !! The running mean over four steps is the arithmetic mean (times the factor); the open-water twin multiplies
      !! the flux by the open-water fraction; a NaN on land is invisible, a NaN on a wet cell is counted (once per
      !! cell) and a NaN under zero open water of a wet cell is still counted (0 x NaN is NaN).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 5, NY = 4, N = 4
      real(wp), parameter :: DT = 600.0_wp, KF = -1.5_wp
      real(wp) :: raw(NX, NY), wet(NX, NY), ow(NX, NY), acc(NX, NY), acc2(NX, NY), tacc, w, vals(N), sum_v
      integer :: n_, nbad

      wet = 1.0_wp
      wet(4, 3) = 0.0_wp
      ow = 1.0_wp
      ow(2, 2) = 0.25_wp
      ow(3, 2) = 0.0_wp
      vals = [1.0e-9_wp, 4.0e-9_wp, 0.0_wp, 7.0e-9_wp]
      acc = 0.0_wp
      acc2 = 0.0_wp
      tacc = 0.0_wp
      sum_v = 0.0_wp
      do n_ = 1, N
         raw = vals(n_)
         raw(4, 3) = ieee_value(0.0_wp, ieee_quiet_nan)
         sum_v = sum_v + vals(n_)
         w = DT/(tacc + DT)
         !$omp target data map(to: raw, wet, ow) map(tofrom: acc, acc2)
         call wl_dust_accumulate_impl(NX, NY, 2, 4, 2, 3, w, KF, raw, wet, acc)
         call wl_dust_accumulate_ow_impl(NX, NY, 2, 4, 2, 3, w, KF, raw, wet, ow, acc2)
         !$omp end target data
         tacc = tacc + DT
      end do
      call check(error, abs(acc(3, 3) - KF*sum_v/real(N, wp)) <= 1.0e-12_wp*abs(KF*sum_v/real(N, wp)), &
                 "the window mean of a varying flux is K x the mean")
      if (allocated(error)) return
      call check(error, acc(4, 3) == 0.0_wp .and. acc2(4, 3) == 0.0_wp, "the NaN on land leaves a window mean of exactly 0")
      if (allocated(error)) return
      call check(error, acc2(3, 3) == acc(3, 3) .and. abs(acc2(2, 2) - 0.25_wp*acc(2, 2)) <= 1.0e-12_wp*abs(acc(2, 2)) &
                 .and. acc2(3, 2) == 0.0_wp, "open water 1 / 0.25 / 0 multiplies the flux by that fraction")
      if (allocated(error)) return
      call check(error, acc(1, 1) == 0.0_wp .and. acc(5, 4) == 0.0_wp, "cells outside the owned range are not written")
      if (allocated(error)) return
      acc(3, 2) = ieee_value(0.0_wp, ieee_quiet_nan)
      acc(2, 3) = ieee_value(0.0_wp, ieee_negative_inf)
      acc(1, 4) = ieee_value(0.0_wp, ieee_quiet_nan)   ! outside the owned range
      !$omp target data map(to: acc)
      call wl_dust_count_nonfinite(NX, NY, 2, 4, 2, 3, acc, nbad)
      !$omp end target data
      call check(error, nbad == 2, "a NaN and an infinity on owned cells are counted, a NaN outside the range is not")
   end subroutine test_dust_window

   subroutine test_dust_slot(error)
      !! The slot: no dust field without `dust`; with it the three 2-D fields exist and `bytes` counts them; `destroy`
      !! releases them and resets the knobs.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_wombatlite_t) :: wl
      integer(int64) :: b0, b1, n2

      call grid%init(5, 4, 2, 1.0_wp, 1.0_wp)
      call wl%init()
      wl%sources = .true.
      call wl%alloc(grid, 3)
      b0 = wl%bytes()
      call check(error,.not. allocated(wl%dust_raw) .and. .not. allocated(wl%dust_acc) .and. .not. allocated(wl%ld_fe), &
                 "no dust fields with dust off")
      if (allocated(error)) return
      call wl%destroy()
      call wl%init()
      wl%sources = .true.
      wl%dust = .true.
      call wl%alloc(grid, 3)
      b1 = wl%bytes()
      n2 = int(grid%nx_total*grid%ny_total, int64)
      call check(error, allocated(wl%dust_raw) .and. allocated(wl%dust_acc) .and. allocated(wl%ld_fe), "the three fields exist")
      if (allocated(error)) return
      call check(error, b1 - b0 == int(storage_size(0.0_wp)/8, int64)*3_int64*n2, "bytes() counts the three 2-D dust fields")
      if (allocated(error)) return
      call wl%destroy()
      call check(error, wl%bytes() == 0_int64 .and. .not. allocated(wl%dust_acc) .and. .not. wl%dust .and. &
                 wl%dust_factor == 1.0_wp, "destroy releases the fields and resets the knobs")
   end subroutine test_dust_slot

   function dust_nml(wl_extra, extra_groups, start_date) result(nml)
      !! The closed island basin with the source step (dark) and no file input, for the dust tests: `wl_extra` goes
      !! into `[ocean.wombatlite]`, `extra_groups` after everything else, `start_date` into `[time]` (blank: none).
      character(len=*), intent(in) :: wl_extra, extra_groups, start_date
      character(len=:), allocatable :: nml

      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 600.0"//NL
      if (len_trim(start_date) > 0) nml = nml//'start_date = "'//trim(start_date)//'"'//NL
      nml = nml// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.thermo]"//NL// &
            "enable_thermodynamics = true"//NL// &
            'sw_source = "q_sw"'//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            "[ocean.wombatlite]"//NL// &
            "enable = true"//NL// &
            "sources = true"//NL// &
            "do_nitrogen_fixation = false"//NL// &
            'ic_source = "uniform"'//NL// &
            "ic_uniform_no3 = 4.0e-6"//NL// &
            "ic_uniform_phy = 3.0e-7"//NL// &
            "ic_uniform_phyfe = 3.0e-12"//NL// &
            "ic_uniform_o2 = 2.0e-4"//NL// &
            "ic_uniform_zoo = 2.0e-7"//NL// &
            "ic_uniform_zoofe = 2.0e-12"//NL// &
            "ic_uniform_det = 2.0e-7"//NL// &
            "ic_uniform_detfe = 2.0e-12"//NL// &
            "ic_uniform_caco3 = 1.0e-8"//NL// &
            "ic_uniform_dic = 2.0e-3"//NL// &
            "ic_uniform_alk = 2.3e-3"//NL// &
            "ic_uniform_fe = 5.0e-10"//NL// &
            "ic_uniform_pchl = 3.0e-9"//NL// &
            wl_extra// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = 24"//NL// &
            "ny = 16"//NL// &
            "nghost = 3"//NL// &
            "dx = 10000.0"//NL// &
            "dy = 10000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.08"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "island"'//NL// &
            "max_depth = 1000.0"//NL// &
            "slope_scale = 0.15"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL// &
            extra_groups
   end function dust_nml

   subroutine test_dust_refusals(error)
      !! Every dust refusal of `wombatlite_validate` fires on its own trigger and names its reason in the error ring:
      !! `dust_file` without `sources`, with a blank `dust_var`, with an unknown `dust_under_ice`, with `"open_water"`
      !! and no bulk forcing, and in a NetCDF-off build at all (there every case also carries that reason). A plain
      !! `dust_file` is accepted in a NetCDF build.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: base, cfg
      integer, parameter :: NCASE = 4
      character(len=*), parameter :: REASON(NCASE) = [character(len=64) :: &
                                                      "dust_file requires sources = true", &
                                                      "dust_file is set but dust_var is blank", &
                                                      "dust_under_ice must be 'full' or 'open_water'", &
                                                      'dust_under_ice = "open_water" needs the bulk forcing']
      integer :: ierr, ic

      call read_config_from_toml_string(dust_nml('dust_file = "x.nc"'//NL, "", "2000-01-01"), base, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the dust input must parse")
      if (allocated(error)) return
#ifdef RDB_NO_NETCDF
      call check(error, refused_with(base, "dust_file needs a NetCDF build"), &
                 "dust_file in a NetCDF-off build must be refused, naming the reason")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%wombatlite%dust_file = ""
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "without dust_file the same input validates")
      if (allocated(error)) return
#else
      call validate_config(base, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "a plain dust_file validates")
      if (allocated(error)) return
#endif
      do ic = 1, NCASE
         cfg = base
         select case (ic)
         case (1)
            cfg%ocean%wombatlite%sources = .false.
         case (2)
            cfg%ocean%wombatlite%dust_var = ""
         case (3)
            cfg%ocean%wombatlite%dust_under_ice = "bogus"
         case (4)
            cfg%ocean%wombatlite%dust_under_ice = "open_water"
         end select
         call check(error, refused_with(cfg, trim(REASON(ic))), "must be refused, naming the reason: "//trim(REASON(ic)))
         if (allocated(error)) return
      end do
   end subroutine test_dust_refusals

   function refused_with(cfg, reason) result(found)
      !! `validate_config` refuses `cfg` and one entry of the error ring holds `[ocean.wombatlite]` and `reason`.
      type(config_t), intent(in) :: cfg
      character(len=*), intent(in) :: reason
      logical :: found
      integer :: ierr, n

      call error_ring_clear()
      call validate_config(cfg, ierr)
      found = .false.
      if (ierr == OCEAN_STATUS_OK) return
      do n = 0, error_ring_count() - 1
         if (index(error_ring_get(n), "[ocean.wombatlite]") > 0 .and. index(error_ring_get(n), reason) > 0) then
            found = .true.
         end if
      end do
   end function refused_with

#ifndef RDB_NO_NETCDF
   ! ------------------------------------------------------------------
   ! Config + files
   ! ------------------------------------------------------------------

   function base_nml(wl_extra, extra_groups) result(nml)
      !! A closed island basin with the source step (dark), `freshwater = "mass"` with a time-varying liquid-runoff file (record 2 is 3 x record 1 at t = 7200 s) and
      !! file SSS restoring with the net-zero adjustment, the way the decomposition case builds it. `wl_extra` goes
      !! into `[ocean.wombatlite]`, `extra_groups` after everything else.
      character(len=*), intent(in) :: wl_extra, extra_groups
      character(len=:), allocatable :: nml

      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.thermo]"//NL// &
            "enable_thermodynamics = true"//NL// &
            'sw_source = "q_sw"'//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            'freshwater = "mass"'//NL// &
            "[ocean.dataovr]"//NL// &
            "enable = true"//NL// &
            'time_mode = "linear"'//NL// &
            'lrunoff_file = "wl_inputs_runoff.nc"'//NL// &
            'lrunoff_var = "lrunoff"'//NL// &
            "[ocean.restore]"//NL// &
            "enable_restore_salt = true"//NL// &
            "piston_s = 0.5"//NL// &
            'sss_file = "wl_inputs_sss.nc"'//NL// &
            'sss_var = "salt"'//NL// &
            "sss_as_sflux = true"//NL// &
            "sss_adjust_net_zero = true"//NL// &
            "[ocean.wombatlite]"//NL// &
            "enable = true"//NL// &
            "sources = true"//NL// &
            "do_nitrogen_fixation = false"//NL// &
            'ic_source = "uniform"'//NL// &
            "ic_uniform_no3 = 4.0e-6"//NL// &
            "ic_uniform_phy = 3.0e-7"//NL// &
            "ic_uniform_phyfe = 3.0e-12"//NL// &
            "ic_uniform_o2 = 2.0e-4"//NL// &
            "ic_uniform_zoo = 2.0e-7"//NL// &
            "ic_uniform_zoofe = 2.0e-12"//NL// &
            "ic_uniform_det = 2.0e-7"//NL// &
            "ic_uniform_detfe = 2.0e-12"//NL// &
            "ic_uniform_caco3 = 1.0e-8"//NL// &
            "ic_uniform_dic = 2.0e-3"//NL// &
            "ic_uniform_alk = 2.3e-3"//NL// &
            "ic_uniform_fe = 5.0e-10"//NL// &
            "ic_uniform_pchl = 3.0e-9"//NL// &
            wl_extra// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = 24"//NL// &
            "ny = 16"//NL// &
            "nghost = 3"//NL// &
            "dx = 10000.0"//NL// &
            "dy = 10000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.08"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "island"'//NL// &
            "max_depth = 1000.0"//NL// &
            "slope_scale = 0.15"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL// &
            extra_groups
   end function base_nml

   subroutine write_input_files()
      !! `wl_inputs_runoff.nc`: a liquid runoff (record 2 = 3 x record 1, axis [0, 7200] s, linear in time) at five wet cells of the 24 x 16 basin with
      !! different rates; `wl_inputs_sss.nc`: a salinity target varying in both directions (two records), so the
      !! restoring flux has both signs.
      integer, parameter :: NX = 24, NY = 16
      real(wp) :: lr(NX, NY, 2), tt(NX, NY, 2)
      integer :: ncid, dx_, dy_, dt_, v1, v2, i, j

      lr = 0.0_wp
      lr(4, 3, 1) = 4.0e-3_wp
      lr(5, 12, 1) = 2.5e-3_wp
      lr(20, 14, 1) = 6.0e-3_wp
      lr(21, 4, 1) = 3.0e-3_wp
      lr(10, 15, 1) = 1.5e-3_wp
      lr(:, :, 2) = 3.0_wp*lr(:, :, 1)
      call nc_create_file("wl_inputs_runoff.nc", ncid)
      call nc_def_dim(ncid, "x", NX, dx_)
      call nc_def_dim(ncid, "y", NY, dy_)
      call nc_def_dim(ncid, "time", 2, dt_)
      call nc_def_var_3d(ncid, "lrunoff", [dx_, dy_, dt_], v1)
      call rdb_def_var_1d(ncid, "time", dt_, v2)
      call nc_enddef(ncid)
      i = nf90_put_var(ncid, v1, lr)
      call rdb_put_var_1d(ncid, v2, [0.0_wp, 7200.0_wp])
      call nc_close(ncid)
      do j = 1, NY
         do i = 1, NX
            tt(i, j, 1) = 34.0_wp + 1.5_wp*real(j, wp)/real(NY, wp) + 0.4_wp*sin(6.2831853_wp*real(i, wp)/real(NX, wp)) ! safe-math-ok: test data
            tt(i, j, 2) = tt(i, j, 1) + 0.3_wp*real(i, wp)/real(NX, wp)
         end do
      end do
      call nc_create_file("wl_inputs_sss.nc", ncid)
      call nc_def_dim(ncid, "x", NX, dx_)
      call nc_def_dim(ncid, "y", NY, dy_)
      call nc_def_dim(ncid, "time", 2, dt_)
      call nc_def_var_3d(ncid, "salt", [dx_, dy_, dt_], v1)
      call rdb_def_var_1d(ncid, "time", dt_, v2)
      call nc_enddef(ncid)
      i = nf90_put_var(ncid, v1, tt)
      call rdb_put_var_1d(ncid, v2, [0.0_wp, 86400.0_wp])
      call nc_close(ncid)
   end subroutine write_input_files

   subroutine remove_input_files()
      integer :: u, ios
      character(len=*), parameter :: FILES(2) = [character(len=24) :: "wl_inputs_runoff.nc", "wl_inputs_sss.nc"]
      integer :: k

      do k = 1, 2
         open (newunit=u, file=trim(FILES(k)), status="old", iostat=ios)
         if (ios == 0) close (u, status="delete")
      end do
   end subroutine remove_input_files

   subroutine write_co2_file(path, units, raw, ppm, calendar)
      !! A 1-D CO2 series (ppm) on a CF time axis, with the time `calendar` attribute when given.
      character(len=*), intent(in) :: path, units
      real(wp), intent(in) :: raw(:), ppm(:)
      character(len=*), intent(in), optional :: calendar
      integer :: ncid, dt_, v1, v2, ierr

      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "time", size(raw), dt_)
      call rdb_def_var_1d(ncid, "time", dt_, v1)
      call rdb_def_var_1d(ncid, "co2", dt_, v2)
      call nc_put_att(ncid, v1, "units", units)
      if (present(calendar)) call nc_put_att(ncid, v1, "calendar", calendar)
      call nc_enddef(ncid)
      call rdb_put_var_1d(ncid, v1, raw)
      ierr = nf90_put_var(ncid, v2, ppm)
      call nc_close(ncid)
   end subroutine write_co2_file

   subroutine write_co2_file_rec(path, same_dim)
      !! A CO2 series (ppm) over a dimension `rec` that has no coordinate variable, and a `time` variable (days since
      !! 1999-07-01) over `rec` itself (`same_dim`) or over another dimension `t2` of the same length.
      character(len=*), intent(in) :: path
      logical, intent(in) :: same_dim
      integer :: ncid, drec, dt2, v1, v2, ierr

      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "rec", 3, drec)
      call nc_def_dim(ncid, "t2", 3, dt2)
      if (same_dim) then
         call rdb_def_var_1d(ncid, "time", drec, v1)
      else
         call rdb_def_var_1d(ncid, "time", dt2, v1)
      end if
      call rdb_def_var_1d(ncid, "co2", drec, v2)
      call nc_put_att(ncid, v1, "units", "days since 1999-07-01")
      call nc_enddef(ncid)
      call rdb_put_var_1d(ncid, v1, [0.0_wp, 366.0_wp, 731.0_wp])
      ierr = nf90_put_var(ncid, v2, [370.0_wp, 380.0_wp, 392.0_wp])
      call nc_close(ncid)
   end subroutine write_co2_file_rec

   subroutine remove_file(path)
      character(len=*), intent(in) :: path
      integer :: u, ios

      open (newunit=u, file=path, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
   end subroutine remove_file

   subroutine test_co2_file(error)
      !! A synthetic series (days since 1999-07-01, ppm, three records) read at configure: the stored axis is seconds
      !! since the start date (a leap year in between), the values are scaled to mol mol-1; a run inside the table
      !! is accepted, one that leaves it is refused with `co2_oor = "refuse"` and accepted with `"hold"`; a missing
      !! variable, values outside the plausible window after `co2_scale` (ppm read as mol mol-1 and the reverse), a
      !! fallback `time` variable on another dimension, a bad unit and a time calendar that is not proleptic
      !! Gregorian (noleap, 360_day) are refused, an absent calendar is the CF default; without `co2_file` nothing is
      !! read.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ocean_wombatlite_t) :: wl
      character(len=*), parameter :: F = "wl_inputs_co2.nc"
      real(wp) :: x
      integer :: ierr, oor, k
      real(wp), parameter :: DAY = 86400.0_wp

      ! 1999-07-01, 2000-07-01, 2001-07-01 relative to 2000-01-01: -184, 182, 547 days
      call write_co2_file(F, "days since 1999-07-01", [0.0_wp, 366.0_wp, 731.0_wp], [370.0_wp, 380.0_wp, 392.0_wp])
      call read_config_from_toml_string(base_nml("gas_exchange = true"//NL//'co2_file = "'//F//'"'//NL, ""), cfg, ierr=ierr)
      cfg%start_date = "2000-01-01"
      cfg%t_end = 365.0_wp*DAY
      call check(error, ierr == OCEAN_STATUS_OK, "the baseline config must read")
      if (allocated(error)) return
      call wl%init()
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr == OCEAN_STATUS_OK .and. .not. allocated(wl%co2_t), "gas exchange off on the slot: nothing read")
      if (allocated(error)) return
      wl%gas_exchange = .true.
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr == OCEAN_STATUS_OK .and. allocated(wl%co2_t), "the series is read")
      if (allocated(error)) return
      call check(error, size(wl%co2_t) == 3 .and. wl%co2_t(1) == -184.0_wp*DAY .and. wl%co2_t(2) == 182.0_wp*DAY .and. &
                 wl%co2_t(3) == 547.0_wp*DAY, "the axis is seconds since start_date (2000 is a leap year)")
      if (allocated(error)) return
      call check(error, abs(wl%co2_v(2) - 380.0e-6_wp) <= 1.0e-18_wp, "ppm scaled to mol mol-1")
      if (allocated(error)) return
      call wl_co2_interp(3, wl%co2_t, wl%co2_v, 0.0_wp, x, oor)
      call check(error, oor == 0 .and. abs(x - (370.0e-6_wp + (184.0_wp/366.0_wp)*10.0e-6_wp)) <= 1.0e-15_wp, &
                 "linear in absolute time across the records on the start date")
      if (allocated(error)) return
      ! the run leaves the table
      cfg%t_end = 600.0_wp*DAY
      call wl%destroy()
      call wl%init()
      wl%gas_exchange = .true.
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "co2_oor = refuse: a run past the last record is refused")
      if (allocated(error)) return
      cfg%ocean%wombatlite%co2_oor = "hold"
      call wl%destroy()
      call wl%init()
      wl%gas_exchange = .true.
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr == OCEAN_STATUS_OK .and. wl%co2_hold, "co2_oor = hold: accepted, held")
      if (allocated(error)) return
      cfg%ocean%wombatlite%co2_oor = "refuse"
      cfg%t_end = 100.0_wp*DAY
      cfg%start_date = "1999-03-01"
      call wl%destroy()
      call wl%init()
      wl%gas_exchange = .true.
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "co2_oor = refuse: a start before the first record is refused")
      if (allocated(error)) return
      cfg%start_date = "2000-01-01"
      cfg%ocean%wombatlite%co2_var = "nope"
      call wl%destroy()
      call wl%init()
      wl%gas_exchange = .true.
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "a missing variable is refused")
      if (allocated(error)) return
      cfg%ocean%wombatlite%co2_var = "co2"
      cfg%ocean%wombatlite%co2_scale = 1.0_wp
      call wl%destroy()
      call wl%init()
      wl%gas_exchange = .true.
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "a ppm file read with co2_scale = 1 is refused (above 1e-2 mol mol-1)")
      if (allocated(error)) return
      ! The reverse mix-up: a file already in mol mol-1 read with the ppm default 1e-6 lands near 3e-10 mol mol-1.
      cfg%ocean%wombatlite%co2_scale = 1.0e-6_wp
      call remove_file(F)
      call write_co2_file(F, "days since 1999-07-01", [0.0_wp, 366.0_wp, 731.0_wp], [370.0e-6_wp, 380.0e-6_wp, 392.0e-6_wp])
      call wl%destroy()
      call wl%init()
      wl%gas_exchange = .true.
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr /= OCEAN_STATUS_OK .and. .not. allocated(wl%co2_t), &
                 "a mol mol-1 file read with co2_scale = 1e-6 is refused (below 1e-5 mol mol-1)")
      if (allocated(error)) return
      cfg%ocean%wombatlite%co2_scale = 1.0_wp
      call wl%destroy()
      call wl%init()
      wl%gas_exchange = .true.
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr == OCEAN_STATUS_OK .and. allocated(wl%co2_v), "the same file with co2_scale = 1 is accepted")
      if (allocated(error)) return
      call check(error, wl%co2_v(2) == 380.0e-6_wp, "co2_scale = 1 keeps the mol mol-1 values")
      if (allocated(error)) return
      ! The fallback `time` variable: accepted on the dimension of co2_var, refused on another one.
      cfg%ocean%wombatlite%co2_scale = 1.0e-6_wp
      do k = 1, 2
         call remove_file(F)
         call write_co2_file_rec(F, k == 1)
         call wl%destroy()
         call wl%init()
         wl%gas_exchange = .true.
         call wombatlite_co2_configure(cfg, wl, ierr)
         if (k == 1) then
            call check(error, ierr == OCEAN_STATUS_OK .and. allocated(wl%co2_t), &
                       "a fallback time variable on the dimension of co2_var is accepted")
         else
            call check(error, ierr /= OCEAN_STATUS_OK .and. .not. allocated(wl%co2_t), &
                       "a fallback time variable on another dimension is refused")
         end if
         if (allocated(error)) return
      end do
      call remove_file(F)
      call write_co2_file(F, "parsecs since 1999-07-01", [0.0_wp, 366.0_wp, 731.0_wp], [370.0_wp, 380.0_wp, 392.0_wp])
      cfg%ocean%wombatlite%co2_scale = 1.0e-6_wp
      call wl%destroy()
      call wl%init()
      wl%gas_exchange = .true.
      call wombatlite_co2_configure(cfg, wl, ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "an unreadable time unit is refused")
      if (allocated(error)) return
      ! The calendar attribute: noleap / 360_day axes would drift silently, so they are refused; the proleptic-Gregorian
      ! spellings and an absent attribute (the CF default "standard") are accepted.
      do k = 1, 5
         call remove_file(F)
         select case (k)
         case (1)
            call write_co2_file(F, "days since 1999-07-01", [0.0_wp, 366.0_wp, 731.0_wp], [370.0_wp, 380.0_wp, 392.0_wp], "noleap")
         case (2)
            call write_co2_file(F, "days since 1999-07-01", [0.0_wp, 366.0_wp, 731.0_wp], [370.0_wp, 380.0_wp, 392.0_wp], "360_day")
         case (3)
            call write_co2_file(F, "days since 1999-07-01", [0.0_wp, 366.0_wp, 731.0_wp], [370.0_wp, 380.0_wp, 392.0_wp], &
                                "Proleptic_Gregorian")
         case (4)
           call write_co2_file(F, "days since 1999-07-01", [0.0_wp, 366.0_wp, 731.0_wp], [370.0_wp, 380.0_wp, 392.0_wp], "standard")
         case default
            call write_co2_file(F, "days since 1999-07-01", [0.0_wp, 366.0_wp, 731.0_wp], [370.0_wp, 380.0_wp, 392.0_wp])
         end select
         call wl%destroy()
         call wl%init()
         wl%gas_exchange = .true.
         call wombatlite_co2_configure(cfg, wl, ierr)
         if (k <= 2) then
            call check(error, ierr /= OCEAN_STATUS_OK .and. .not. allocated(wl%co2_t), &
                       "a noleap / 360_day time axis is refused, nothing stored")
         else
            call check(error, ierr == OCEAN_STATUS_OK .and. allocated(wl%co2_t), &
                       "a gregorian / standard / proleptic_gregorian / absent calendar is accepted")
         end if
         if (allocated(error)) return
      end do
      call remove_file(F)
      call wl%destroy()
   end subroutine test_co2_file

   subroutine test_knobs(error)
      !! Every knob at a non-default value reaches the slot through the production configure path (the multipliers
      !! `virtual_flux_scale x_global/sal_global`), and the load fields exist.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: ierr

      call write_input_files()
      call read_config_from_toml_string(base_nml("runoff_loads = true"//NL//"runoff_no3 = 2.0e-5"//NL// &
                                                 "runoff_det = 3.0e-6"//NL//"runoff_dic = 2.0e-3"//NL// &
                                                 "runoff_alk = 2.4e-3"//NL//"virtual_flux = true"//NL// &
                                                 "sal_global = 35.0"//NL//"dic_global = 2.0e-3"//NL// &
                                                 "alk_global = 2.3e-3"//NL//"no3_global = 5.0e-6"//NL// &
                                                 "virtual_flux_scale = 0.001"//NL, ""), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the loads input must parse")
      if (allocated(error)) return
      call grid%init(24, 16, 3, 10000.0_wp, 10000.0_wp)
      call state%init_from_config(cfg, grid)
      associate (wl => state%wombatlite)
         call check(error, wl%runoff_loads .and. wl%virtual_flux .and. wl%sources, "runoff_loads and virtual_flux reach the slot")
         if (allocated(error)) return
         call check(error, wl%r_no3 == 2.0e-5_wp .and. wl%r_det == 3.0e-6_wp .and. wl%r_dic == 2.0e-3_wp .and. &
                    wl%r_alk == 2.4e-3_wp, "the runoff concentrations reach the slot")
         if (allocated(error)) return
         call check(error, wl%v_no3 == 0.001_wp*(5.0e-6_wp/35.0_wp) .and. wl%v_dic == 0.001_wp*(2.0e-3_wp/35.0_wp) .and. &
                    wl%v_alk == 0.001_wp*(2.3e-3_wp/35.0_wp), "the virtual-flux multipliers are scale x_global / sal_global")
         if (allocated(error)) return
         call check(error, allocated(wl%ld_no3) .and. allocated(wl%vf_restore) .and. allocated(wl%ld_acc_lr), &
                    "the load fields are allocated")
      end associate
      call remove_input_files()
   end subroutine test_knobs

   subroutine test_refusals(error)
      !! Every refusal of the inputs (`wombatlite_validate`) fires on its own trigger and names its reason in the error
      !! ring: `runoff_loads` without `sources`, without `freshwater = "mass"`, without a runoff file; `virtual_flux`
      !! without `sources`, without the file restoring, with a non-positive `sal_global`; `co2_file` without
      !! `gas_exchange`, without `start_date`, with a blank `co2_var`. The plain loads case and the plain CO2-series
      !! case are accepted.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: base, cfg
      integer, parameter :: NCASE = 9
      character(len=*), parameter :: REASON(NCASE) = [character(len=64) :: &
                                                      "runoff_loads = true requires sources = true", &
                                                      "runoff_loads = true requires [ocean.forcing] freshwater", &
                                                      "runoff_loads = true needs a liquid-runoff source", &
                                                      "virtual_flux = true requires sources = true", &
                                                      "virtual_flux = true needs the file salinity restoring", &
                                                      "sal_global must be positive", &
                                                      "co2_file needs gas_exchange = true", &
                                                      "co2_file needs [time] start_date", &
                                                      "co2_file is set but co2_var is blank"]
      integer :: ierr, n, ic
      logical :: found

      call write_input_files()
      call read_config_from_toml_string(base_nml("runoff_loads = true"//NL//"virtual_flux = true"//NL, ""), base, &
                                        ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "baseline config must read")
      if (allocated(error)) return
      call validate_config(base, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "baseline config must validate")
      if (allocated(error)) return
      ! The CO2-series baseline: a constant wind (no bulk forcing, no ice) and a start date.
      cfg = base
      cfg%ocean%wombatlite%co2_file = "x.nc"
      cfg%ocean%wombatlite%gas_exchange = .true.
      cfg%ocean%wombatlite%wind_const = 5.0_wp
      cfg%start_date = "2000-01-01"
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "co2_file with gas_exchange and start_date validates")
      if (allocated(error)) return

      do ic = 1, NCASE
         cfg = base
         if (ic >= 7) then
            cfg%ocean%wombatlite%co2_file = "x.nc"
            cfg%ocean%wombatlite%gas_exchange = .true.
            cfg%ocean%wombatlite%wind_const = 5.0_wp
            cfg%start_date = "2000-01-01"
         end if
         select case (ic)
         case (1)
            cfg%ocean%wombatlite%virtual_flux = .false.
            cfg%ocean%wombatlite%sources = .false.
         case (2)
            cfg%ocean%forcing%freshwater = "virtual"
         case (3)
            cfg%ocean%dataovr%lrunoff%file = ""
         case (4)
            cfg%ocean%wombatlite%runoff_loads = .false.
            cfg%ocean%wombatlite%sources = .false.
         case (5)
            cfg%ocean%wombatlite%runoff_loads = .false.
            cfg%ocean%restore%sss_file = ""
         case (6)
            cfg%ocean%wombatlite%sal_global = 0.0_wp
         case (7)
            cfg%ocean%wombatlite%gas_exchange = .false.
         case (8)
            cfg%start_date = ""
         case (9)
            cfg%ocean%wombatlite%co2_var = ""
         end select
         call error_ring_clear()
         call validate_config(cfg, ierr)
         call check(error, ierr /= OCEAN_STATUS_OK, "must be refused: "//trim(REASON(ic)))
         if (allocated(error)) return
         found = .false.
         do n = 0, error_ring_count() - 1
            if (index(error_ring_get(n), "[ocean.wombatlite]") > 0 .and. &
                index(error_ring_get(n), trim(REASON(ic))) > 0) then
               found = .true.
            end if
         end do
         call check(error, found, "the refusal must name its reason: "//trim(REASON(ic)))
         if (allocated(error)) return
      end do
      call remove_input_files()
   end subroutine test_refusals

   ! ------------------------------------------------------------------
   ! Engine
   ! ------------------------------------------------------------------

   function loads_nml(therm, dfirst, wl_extra) result(nml)
      integer, intent(in) :: therm
      logical, intent(in) :: dfirst
      character(len=*), intent(in) :: wl_extra
      character(len=:), allocatable :: nml
      character(len=16) :: ts

      write (ts, '(i0)') therm
      nml = base_nml(wl_extra, "[ocean.vmix]"//NL//"dt_therm_ratio = "//trim(ts)//NL// &
                     trim(merge("                       ", "diabatic_first = false"//NL, dfirst)))
   end function loads_nml

   subroutine carbon_total(e, c_tot, other)
      !! Water carbon `dic + phy + zoo + det + caco3` inventory (mol) of the owned cells (`Rho_0` weighted), and
      !! (`other`) the `no3 + alk` inventory.
      type(ocean_engine_t), intent(inout) :: e
      real(wp), intent(out) :: c_tot
      real(wp), intent(out), optional :: other
      integer :: n, i, j, k, ng, nx, ny
      real(wp) :: hh, oth

      associate (ms => e%state%multilayer, wl => e%state%wombatlite)
         do n = 1, size(ms%tracers)
            !$omp target update from(ms%tracers(n)%c)
         end do
         !$omp target update from(ms%h_layer)
         ng = e%grid%nghost
         nx = e%grid%nx_total - 2*ng
         ny = e%grid%ny_total - 2*ng
         c_tot = 0.0_wp
         oth = 0.0_wp
         do j = ng + 1, ng + ny
            do i = ng + 1, ng + nx
               do k = 1, ms%nz_ml
                  hh = ms%h_layer(i, j, k)*RHO0*e%state%metrics%areaT(i, j)
                  oth = oth + hh*(ms%tracers(wl%idx(WL_NO3))%c(i, j, k) + ms%tracers(wl%idx(WL_ALK))%c(i, j, k))
                  c_tot = c_tot + hh*(ms%tracers(wl%idx(WL_DIC))%c(i, j, k) + ms%tracers(wl%idx(WL_PHY))%c(i, j, k) &
                                      + ms%tracers(wl%idx(WL_ZOO))%c(i, j, k) + ms%tracers(wl%idx(WL_DET))%c(i, j, k) &
                                      + ms%tracers(wl%idx(WL_CACO3))%c(i, j, k))
               end do
            end do
         end do
         if (present(other)) other = oth
      end associate
   end subroutine carbon_total

   subroutine run_engine(nml, nsteps, c0, c1, flux_c, net_c, abs_c, ncalls, same_virtual, ok, other1, dcol, dep_abs, &
                         t_read, x_read, vf_abs)
      !! Step the engine; return the carbon inventory before and after, the time integral of the carbon load
      !! (`ld_dic + ld_det`, mol, summed after every source call: flux x area x `therm_dt`), the integral of `ld_dic`
      !! alone and of its absolute value per call (for the net-zero check), the number of source calls, and whether
      !! `ld_dic` equalled `v_dic * vf_restore` bitwise at every call (virtual-only runs).
      character(len=*), intent(in) :: nml
      integer, intent(in) :: nsteps
      real(wp), intent(out) :: c0, c1, flux_c, net_c, abs_c
      integer, intent(out) :: ncalls
      logical, intent(out) :: same_virtual, ok
      real(wp), intent(out), optional :: other1
         !! The `no3 + alk` inventory at the end.
      real(wp), intent(out), optional :: dcol(:, :)
         !! The column-integrated `dic` content (mol per cell, owned cells, `Rho_0` weighted) at the end.
      real(wp), intent(out), optional :: dep_abs
         !! The time integral of `|ld_dic| x area` over the run (mol): the `dic` deposited, counted without sign.
      real(wp), intent(out), optional :: t_read(:), x_read(:)
         !! Per source call: the time the CO2 series was read at, and the value applied (with `co2_file`).
      real(wp), intent(out), optional :: vf_abs
         !! The largest `|vf_restore|` over the owned cells seen at any source call (0 when it is never exported).
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(wp) :: t, sdic, sabs, dsum
      integer :: ierr, n, nprev, ng, nx, ny, i, j, k
      logical, save :: comm_inited = .false.

      ok = .false.
      c0 = 0.0_wp
      c1 = 0.0_wp
      flux_c = 0.0_wp
      net_c = 0.0_wp
      abs_c = 0.0_wp
      ncalls = -1
      same_virtual = .true.
      dsum = 0.0_wp
      if (present(dcol)) dcol = 0.0_wp
      if (present(dep_abs)) dep_abs = 0.0_wp
      if (present(t_read)) t_read = -1.0_wp
      if (present(x_read)) x_read = -1.0_wp
      if (present(vf_abs)) vf_abs = 0.0_wp
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(e, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(e, cfg)
      call carbon_total(e, c0)
      ng = e%grid%nghost
      nx = e%grid%nx_total - 2*ng
      ny = e%grid%ny_total - 2*ng
      nprev = 0
      t = 0.0_wp
      do n = 1, nsteps
         call engine_step(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(e, cfg, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + 600.0_wp
         if (e%state%wombatlite%n_source_calls > nprev) then
            nprev = e%state%wombatlite%n_source_calls
            associate (wl => e%state%wombatlite)
               if (allocated(wl%ld_dic)) then
                  !$omp target update from(wl%ld_dic, wl%ld_det, wl%vf_restore)
                  sdic = 0.0_wp
                  sabs = 0.0_wp
                  do j = ng + 1, ng + ny
                     do i = ng + 1, ng + nx
                        flux_c = flux_c + e%state%metrics%areaT(i, j)*(wl%ld_dic(i, j) + wl%ld_det(i, j))* &
                                 e%state%dyn%therm_dt(600.0_wp)
                        sdic = sdic + e%state%metrics%areaT(i, j)*wl%ld_dic(i, j)
                        sabs = sabs + e%state%metrics%areaT(i, j)*abs(wl%ld_dic(i, j))
                        dsum = dsum + e%state%metrics%areaT(i, j)*abs(wl%ld_dic(i, j))*e%state%dyn%therm_dt(600.0_wp)
                        if (wl%virtual_flux .and. .not. wl%runoff_loads) then
                           if (wl%ld_dic(i, j) /= wl%v_dic*wl%vf_restore(i, j)) same_virtual = .false.
                        end if
                        if (present(vf_abs)) vf_abs = max(vf_abs, abs(wl%vf_restore(i, j)))
                     end do
                  end do
                  net_c = max(net_c, abs(sdic))
                  abs_c = max(abs_c, sabs)
               end if
               if (allocated(wl%co2_t)) then
                  if (present(t_read)) t_read(nprev) = wl%co2_t_read
                  if (present(x_read)) x_read(nprev) = wl%xco2_applied
               end if
               if (allocated(wl%stf_dic)) then
                  !$omp target update from(wl%stf_dic)
                  do j = ng + 1, ng + ny
                     do i = ng + 1, ng + nx
                        flux_c = flux_c + e%state%metrics%areaT(i, j)*wl%stf_dic(i, j)*e%state%dyn%therm_dt(600.0_wp)
                     end do
                  end do
               end if
            end associate
         end if
      end do
      call carbon_total(e, c1, other1)
      if (present(dep_abs)) dep_abs = dsum
      if (present(dcol)) then
         associate (ms => e%state%multilayer, wl => e%state%wombatlite)
            !$omp target update from(ms%tracers(wl%idx(WL_DIC))%c, ms%h_layer)
            do j = ng + 1, ng + ny
               do i = ng + 1, ng + nx
                  do k = 1, ms%nz_ml
                     dcol(i - ng, j - ng) = dcol(i - ng, j - ng) + ms%h_layer(i, j, k)*RHO0*e%state%metrics%areaT(i, j)* &
                                            ms%tracers(wl%idx(WL_DIC))%c(i, j, k)
                  end do
               end do
            end do
         end associate
      end if
      ncalls = e%state%wombatlite%n_source_calls
      call engine_exit_data(e)
      call engine_teardown(e)
      ok = .true.
   end subroutine run_engine

   subroutine test_engine(error)
      !! Through the production engine (island basin, sigma, pred_corr, `freshwater = "mass"`, file runoff and file
      !! SSS restoring with the net-zero adjustment): the water carbon inventory changes by exactly the time integral of
      !! the carbon loads (transport, remap, diffusion, the fresh-water mass step and the ecosystem conserve content),
      !! in-stage at ratio 1 and on the deferred path at ratio 4; runoff alone, virtual fluxes alone and both. The
      !! virtual `dic` flux of the virtual-only run integrates to zero at every call and is bitwise the restoring flux
      !! times its multiplier; one source call per thermo interval. With runoff loads alone the (active) file restoring
      !! exports nothing: `vf_restore` stays 0; with `virtual_flux` it is written.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: c0, c1, fc, netc, absc, c1b, fb, netb, absb, dep_on, dl1, vfa
      real(wp) :: dcol_on(24, 16), dcol_off(24, 16)
      integer :: nc, pass, ncb
      logical :: ok, same, sameb, okb
      character(len=*), parameter :: RUN = "runoff_loads = true"//NL, VIR = "virtual_flux = true"//NL

      call write_input_files()
      do pass = 1, 6
         select case (pass)
         case (1)
            call run_engine(loads_nml(1, .true., RUN), 12, c0, c1, fc, netc, absc, nc, same, ok, vf_abs=vfa)
         case (2)
            call run_engine(loads_nml(4, .false., RUN), 12, c0, c1, fc, netc, absc, nc, same, ok, vf_abs=vfa)
         case (3)
            call run_engine(loads_nml(1, .true., VIR), 12, c0, c1, fc, netc, absc, nc, same, ok, dcol=dcol_on, dep_abs=dep_on, &
                            vf_abs=vfa)
         case (4)
            call run_engine(loads_nml(4, .false., VIR), 12, c0, c1, fc, netc, absc, nc, same, ok, dcol=dcol_on, dep_abs=dep_on, &
                            vf_abs=vfa)
         case (5)
            call run_engine(loads_nml(1, .true., RUN//VIR), 12, c0, c1, fc, netc, absc, nc, same, ok, vf_abs=vfa)
         case default
            call run_engine(loads_nml(4, .false., RUN//VIR), 12, c0, c1, fc, netc, absc, nc, same, ok, vf_abs=vfa)
         end select
         call check(error, ok, "engine run failed")
         if (allocated(error)) exit
         call check(error, nc, merge(12, 3, mod(pass, 2) == 1), "one source call per thermo interval")
         if (allocated(error)) exit
         if (pass <= 2) then
            call check(error, vfa == 0.0_wp, "runoff loads alone: the restoring flux is not exported")
         else
            call check(error, vfa > 0.0_wp, "virtual_flux: the restoring flux is exported")
         end if
         if (allocated(error)) exit
         if (pass <= 2 .or. pass >= 5) then
            call check(error, fc > 0.0_wp .and. abs(fc) > 1.0e-9_wp*abs(c0), "the runoff carbon load is not vacuous")
            if (allocated(error)) exit
         end if
         if (pass == 3 .or. pass == 4) then
            call check(error, absc > 0.0_wp, "the virtual carbon flux is not vacuous")
            if (allocated(error)) exit
            call check(error, netc <= 1.0e-9_wp*absc, "the virtual carbon flux integrates to zero at every call")
            if (allocated(error)) exit
            call check(error, same, "ld_dic is bitwise v_dic x the exported restoring flux")
            if (allocated(error)) exit
            ! The integral of the virtual flux is zero, so the totals cannot tell a deposit from none: compare the
            ! column content cell by cell with the same run without the loads (the passive tracers do not feed back on
            ! the flow, so the difference is the deposit, moved by a little mixing and transport).
            call run_engine(loads_nml(merge(1, 4, pass == 3), pass == 3, ""), 12, c0, c1b, fb, netb, absb, ncb, sameb, okb, &
                            dcol=dcol_off)
            call check(error, okb, "engine run without loads failed")
            if (allocated(error)) exit
            dl1 = sum(abs(dcol_on - dcol_off))
            call check(error, dep_on > 0.0_wp .and. dl1 > 0.2_wp*dep_on .and. dl1 < 1.05_wp*dep_on, &
                       "the virtual dic flux changes the column content by about what it deposits")
            if (allocated(error)) exit
         end if
         ! the inventory sums carry round-off of 1e-15 of themselves: the floor is 1e-13 of the inventory
         call check(error, abs((c1 - c0) - fc) <= 1.0e-6_wp*abs(fc) + 1.0e-13_wp*abs(c0), &
                    "carbon content changes by the integrated carbon loads")
         if (allocated(error)) exit
      end do
      call remove_input_files()
   end subroutine test_engine

   subroutine test_engine_co2(error)
      !! The CO2 series through the source call: a constant series equal to the constant `xco2` gives the constant
      !! run bit for bit (so the series is read, interpolated at the middle of each interval and used, and nothing else
      !! changes), a ramp that starts well below it takes up less carbon, and each run's carbon inventory changes by
      !! the integrated air-sea flux. In-stage at ratio 1 and 4 and on the deferred path at ratio 4,
      !! with the time of every read pinned.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: F_CONST = "wl_inputs_co2_const.nc", F_RAMP = "wl_inputs_co2_ramp.nc"
      character(len=*), parameter :: GAS = "gas_exchange = true"//NL//"wind_const = 9.0"//NL
      real(wp) :: c0, c1, fa, fb, fc, ca, cb, cc, net, absc, tr(12), xr(12), want(3), xwant
      integer :: nc, pass, ratio, k
      logical :: ok, same, dfirst
      character(len=:), allocatable :: nml_a, nml_b, nml_c

      call write_input_files()
      ! values in mol mol-1 (co2_scale = 1): 1.2e-3 constant; 6e-4 -> 1.8e-3 over two days
      call write_co2_file(F_CONST, "days since 2000-01-01", [0.0_wp, 2.0_wp], [1.2e-3_wp, 1.2e-3_wp])
      call write_co2_file(F_RAMP, "days since 2000-01-01", [0.0_wp, 2.0_wp], [6.0e-4_wp, 1.8e-3_wp])
      ! Both tables start exactly at the start date (t = 0): a read before t = 0 is refused at run time.
      ! pass 1: in-stage, ratio 1; pass 2: deferred, ratio 4; pass 3: in-stage, ratio 4 (the source call is on the first
      ! step of the interval, so its window holds only the steps since the previous call).
      do pass = 1, 3
         ratio = merge(1, 4, pass == 1)
         dfirst = pass /= 2
         nml_a = loads_nml(ratio, dfirst, GAS//"xco2 = 1.2e-3"//NL)
         nml_b = loads_nml(ratio, dfirst, GAS//"co2_scale = 1.0"//NL//'co2_file = "'//F_CONST//'"'//NL)
         nml_c = loads_nml(ratio, dfirst, GAS//"co2_scale = 1.0"//NL//'co2_file = "'//F_RAMP//'"'//NL)
         nml_b = with_start_date(nml_b)
         nml_c = with_start_date(nml_c)
         call run_engine(nml_a, 12, c0, ca, fa, net, absc, nc, same, ok)
         call check(error, ok, "constant-xco2 run failed")
         if (allocated(error)) exit
         call run_engine(nml_b, 12, c0, cb, fb, net, absc, nc, same, ok)
         call check(error, ok, "constant-series run failed")
         if (allocated(error)) exit
         call run_engine(nml_c, 12, c0, cc, fc, net, absc, nc, same, ok, t_read=tr, x_read=xr)
         call check(error, ok, "ramp-series run failed")
         if (allocated(error)) exit
         ! The time the series is read at is the middle of the forcing window the call consumes, `t_step_end - window/2`.
         select case (pass)
         case (1)
            ! every step: window one step (600 s), call k at the end of step k
            want = [300.0_wp, 900.0_wp, 1500.0_wp]
         case (2)
            ! deferred: calls at the end of steps 4, 8, 12, window 4 steps (2400 s)
            want = [1200.0_wp, 3600.0_wp, 6000.0_wp]
         case default
            ! in-stage ratio 4: calls on steps 1, 5, 9 (ends 600, 3000, 5400 s), windows 1, 4, 4 steps
            want = [300.0_wp, 1800.0_wp, 4200.0_wp]
         end select
         do k = 1, 3
            if (pass == 1 .and. k > 1) exit
            xwant = 6.0e-4_wp + (1.8e-3_wp - 6.0e-4_wp)*want(k)/(2.0_wp*86400.0_wp)
            call check(error, abs(tr(k) - want(k)) <= 1.0e-9_wp .and. abs(xr(k) - xwant) <= 1.0e-15_wp, &
                       "the CO2 series is read at the middle of the forcing window of the call")
            if (allocated(error)) exit
         end do
         if (allocated(error)) exit
         call check(error, fa > 0.0_wp .and. fa == fb .and. ca == cb, "a constant series is the constant xco2, bitwise")
         if (allocated(error)) exit
         call check(error, fc > 0.0_wp .and. fc < 0.8_wp*fa, "a ramp starting at half the value takes up much less carbon")
         if (allocated(error)) exit
         call check(error, abs((cc - c0) - fc) <= 1.0e-6_wp*abs(fc), "the carbon content changes by the integrated flux")
         if (allocated(error)) exit
      end do
      call remove_file(F_CONST)
      call remove_file(F_RAMP)
      call remove_input_files()
   end subroutine test_engine_co2

   subroutine test_engine_zero_loads(error)
      !! The load machinery with nothing to load changes nothing: runoff concentrations of zero and a virtual-flux
      !! scale of zero (the restoring flux is exported, the runoff window is accumulated, the deposit runs) leave the
      !! carbon and the `no3 + alk` inventories of the run bitwise equal to the run without the loads, in-stage at
      !! ratio 1 and deferred at ratio 4.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: ZERO = "runoff_loads = true"//NL//"runoff_no3 = 0.0"//NL//"runoff_det = 0.0"//NL// &
                                     "runoff_dic = 0.0"//NL//"runoff_alk = 0.0"//NL//"virtual_flux = true"//NL// &
                                     "virtual_flux_scale = 0.0"//NL
      real(wp) :: c0, ca, cb, fa, fb, net, absc, oa, ob
      integer :: nc, pass
      logical :: ok, same

      call write_input_files()
      do pass = 1, 2
         call run_engine(loads_nml(merge(1, 4, pass == 1), pass == 1, ""), 12, c0, ca, fa, net, absc, nc, same, ok, oa)
         call check(error, ok, "run without loads failed")
         if (allocated(error)) exit
         call run_engine(loads_nml(merge(1, 4, pass == 1), pass == 1, ZERO), 12, c0, cb, fb, net, absc, nc, same, ok, ob)
         call check(error, ok, "run with zero loads failed")
         if (allocated(error)) exit
         call check(error, ca == cb .and. oa == ob, "zero loads leave the inventories bitwise unchanged")
         if (allocated(error)) exit
      end do
      call remove_input_files()
   end subroutine test_engine_zero_loads

   ! ------------------------------------------------------------------
   ! Dust iron: files, the reader module, the engine
   ! ------------------------------------------------------------------

   subroutine write_dust_file(path, nx, ny, nt, t_axis, v, nan_mask)
      !! `SFe(x, y, time)` on a time axis in seconds. `nan_mask(x, y)` (when given) marks the cells that hold a NaN in
      !! every record (land fill values).
      character(len=*), intent(in) :: path
      integer, intent(in) :: nx, ny, nt
      real(wp), intent(in) :: t_axis(nt), v(nx, ny, nt)
      logical, intent(in), optional :: nan_mask(nx, ny)
      real(wp) :: w(nx, ny, nt)
      integer :: ncid, dx_, dy_, dt_, v1, v2, ierr, k

      w = v
      if (present(nan_mask)) then
         do k = 1, nt
            where (nan_mask) w(:, :, k) = ieee_value(0.0_wp, ieee_quiet_nan)
         end do
      end if
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", nx, dx_)
      call nc_def_dim(ncid, "y", ny, dy_)
      call nc_def_dim(ncid, "time", nt, dt_)
      call nc_def_var_3d(ncid, "SFe", [dx_, dy_, dt_], v1)
      call rdb_def_var_1d(ncid, "time", dt_, v2)
      call nc_put_att(ncid, v2, "units", "seconds since 0001-01-01 00:00:00")
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, w)
      call rdb_put_var_1d(ncid, v2, t_axis)
      call nc_close(ncid)
   end subroutine write_dust_file

   subroutine month_stamps(t_axis)
      !! The middle of each month of a 365-day year, in seconds.
      real(wp), intent(out) :: t_axis(12)
      integer, parameter :: MD(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
      integer :: m

      do m = 1, 12
         t_axis(m) = (real(sum(MD(1:m - 1)), wp) + 0.5_wp*real(MD(m), wp))*86400.0_wp
      end do
   end subroutine month_stamps

   subroutine test_dust_module(error)
      !! The reading half on its own (`wombatlite_dust_configure` + `wombatlite_dust_apply`, a 6 x 5 block with a land
      !! cell and a NaN fill value on it): a 12-record monthly file read in calendar-year mode on a clock starting
      !! 1 January 2000 (leap): at the middle of January and of February the records 1 and 2, the window mean of the two
      !! steps is their mean (times the factor), the land cell is exactly 0 although `dust_raw` holds the NaN there, ghost
      !! cells are not written; with `dust_under_ice = "open_water"` the same times the open-water fraction;
      !! a missing file or variable is refused by configure.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 6, NY = 5, NG = 2
      character(len=*), parameter :: FN = "wl_dust_module.nc"
      real(wp), parameter :: DAY = 86400.0_wp, KF = 2.5_wp
      type(config_t) :: cfg, cfg2
      type(hgrid_t) :: grid
      type(ocean_data_input_t) :: reader
      type(ocean_wombatlite_t) :: wl, wl2
      real(wp) :: v(NX, NY, 12), t_axis(12), t1, t2, want, f1, f2
      real(wp), allocatable :: wet(:, :), openw(:, :)
      logical :: nanm(NX, NY)
      integer :: i, j, m, ierr
      logical :: ok

      call month_stamps(t_axis)
      do m = 1, 12
         do j = 1, NY
            do i = 1, NX
               v(i, j, m) = 1.0e-9_wp*(real(m, wp) + 0.1_wp*real(i, wp) + 0.01_wp*real(j, wp))
            end do
         end do
      end do
      nanm = .false.
      nanm(3, 2) = .true.
      call write_dust_file(FN, NX, NY, 12, t_axis, v, nanm)
      call read_config_from_toml_string(dust_nml('dust_file = "'//FN//'"'//NL//"dust_factor = 2.5"//NL, "", "2000-01-01"), &
                                        cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the dust input must parse")
      if (allocated(error)) return
      cfg2 = cfg
      cfg2%ocean%wombatlite%dust_under_ice = "open_water"

      call grid%init(NX, NY, NG, 1.0_wp, 1.0_wp)
      allocate (wet(grid%nx_total, grid%ny_total), source=1.0_wp)
      allocate (openw(grid%nx_total, grid%ny_total), source=1.0_wp)
      wet(NG + 3, NG + 2) = 0.0_wp
      do j = 1, grid%ny_total
         do i = 1, grid%nx_total
            openw(i, j) = 0.5_wp + 0.05_wp*real(i, wp)
         end do
      end do
      call wl%init()
      wl%sources = .true.
      wl%dust = .true.
      call wl%alloc(grid, 3)
      call wl2%init()
      wl2%sources = .true.
      wl2%dust = .true.
      call wl2%alloc(grid, 3)
      call reader%init()
      call wombatlite_dust_configure(cfg, reader, grid, wl, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK .and. wl%dust_id > 0 .and. wl%dust_factor == KF .and. .not. wl%dust_open_water, &
                 "configure registers the field and latches factor and mode")
      if (allocated(error)) return
      call wombatlite_dust_configure(cfg2, reader, grid, wl2, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK .and. wl2%dust_id == wl%dust_id + 1 .and. wl2%dust_open_water, &
                 "a second slot registers its own field")
      if (allocated(error)) return

      !$omp target enter data map(to: reader)
      call reader%enter_data()
      call wl%enter_data()
      call wl2%enter_data()
      !$omp target enter data map(to: wet, openw)
      t1 = 15.5_wp*DAY                 ! the middle of January: record 1 exactly
      t2 = (31.0_wp + 14.5_wp)*DAY     ! the middle of a 29-day February: record 2 (clim day 45)
      call ocean_data_input_update_all(reader, t1)
      call wombatlite_dust_apply(wl, reader, grid, wet, t=t1, dt=600.0_wp)
      call wombatlite_dust_apply(wl2, reader, grid, wet, openw, t=t1, dt=600.0_wp)
      call ocean_data_input_update_all(reader, t2)
      call wombatlite_dust_apply(wl, reader, grid, wet, t=t2, dt=600.0_wp)
      call wombatlite_dust_apply(wl2, reader, grid, wet, openw, t=t2, dt=600.0_wp)
      !$omp target update from(wl%dust_acc, wl%dust_raw, wl2%dust_acc)
      ok = .true.
      do j = 1, NY
         do i = 1, NX
            f1 = v(i, j, 1)
            f2 = v(i, j, 2)
            want = KF*0.5_wp*(f1 + f2)
            if (nanm(i, j)) then
               if (wl%dust_acc(i + NG, j + NG) /= 0.0_wp .or. wl2%dust_acc(i + NG, j + NG) /= 0.0_wp) ok = .false.
            else
               if (abs(wl%dust_acc(i + NG, j + NG) - want) > 1.0e-12_wp*want) ok = .false.
               if (abs(wl2%dust_acc(i + NG, j + NG) - want*openw(i + NG, j + NG)) > 1.0e-12_wp*want) ok = .false.
            end if
         end do
      end do
      call check(error, ok, "the window mean is factor x the mean of the two month records (x open water), 0 on land")
      if (allocated(error)) return
      call check(error,.not. ieee_is_finite(wl%dust_raw(NG + 3, NG + 2)), "the NaN the file holds on land stays in the raw field")
      if (allocated(error)) return
      call check(error, all(wl%dust_acc(1:NG, :) == 0.0_wp) .and. all(wl%dust_acc(:, grid%ny_total - NG + 1:) == 0.0_wp), &
                 "ghost cells are not written")
      if (allocated(error)) return
      call check(error, wl%dust_n_acc == 2.0_wp .and. wl%dust_t_acc == 1200.0_wp, "two steps folded into the window")
      if (allocated(error)) return
      !$omp target exit data map(delete: wet, openw)
      call wl2%exit_data()
      call wl%exit_data()
      call reader%exit_data()
      !$omp target exit data map(delete: reader)
      call reader%destroy()

      ! A missing file and a missing variable are refused by configure (ierr set, nothing registered).
      call reader%init()
      call wl%init()
      wl%sources = .true.
      wl%dust = .true.
      call wl%alloc(grid, 3)
      cfg%ocean%wombatlite%dust_file = "wl_dust_nonexistent.nc"
      call wombatlite_dust_configure(cfg, reader, grid, wl, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK .and. reader%nfields == 0, "a missing dust file is refused")
      if (allocated(error)) return
      cfg%ocean%wombatlite%dust_file = FN
      cfg%ocean%wombatlite%dust_var = "nope"
      call wombatlite_dust_configure(cfg, reader, grid, wl, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK .and. reader%nfields == 0, "a missing dust variable is refused")
      call reader%destroy()
      call remove_file(FN)
   end subroutine test_dust_module

   subroutine test_dust_knobs(error)
      !! Every dust knob reaches the slot through the production configure path; the dust fields exist.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: ierr

      call read_config_from_toml_string(dust_nml('dust_file = "d.nc"'//NL//'dust_var = "Fe_dep"'//NL// &
                                                 "dust_factor = -1.0"//NL//'dust_under_ice = "open_water"'//NL, "", ""), &
                                        cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the dust input must parse")
      if (allocated(error)) return
      call check(error, trim(cfg%ocean%wombatlite%dust_var) == "Fe_dep" .and. cfg%ocean%wombatlite%dust_factor == -1.0_wp &
                 .and. trim(cfg%ocean%wombatlite%dust_under_ice) == "open_water", "the knobs parse")
      if (allocated(error)) return
      call grid%init(24, 16, 3, 10000.0_wp, 10000.0_wp)
      call state%init_from_config(cfg, grid)
      associate (wl => state%wombatlite)
         call check(error, wl%dust .and. wl%sources .and. wl%dust_open_water .and. wl%dust_factor == -1.0_wp, &
                    "dust, the factor and the open-water mode reach the slot")
         if (allocated(error)) return
         call check(error, allocated(wl%dust_raw) .and. allocated(wl%dust_acc) .and. allocated(wl%ld_fe), &
                    "the dust fields are allocated")
         if (allocated(error)) return
      end associate
      call read_config_from_toml_string(dust_nml("", "", ""), cfg, ierr=ierr)
      call check(error, cfg%ocean%wombatlite%dust_factor == 1.0_wp .and. trim(cfg%ocean%wombatlite%dust_var) == "SFe" &
                 .and. trim(cfg%ocean%wombatlite%dust_under_ice) == "full" .and. len_trim(cfg%ocean%wombatlite%dust_file) == 0, &
                 "defaults: factor +1, SFe, full, no file")
   end subroutine test_dust_knobs

   subroutine run_dust(nml, nsteps, fe0, fe1, flux, ncalls, ld_first, ld_last, fe_field, wet, ok)
      !! Step the engine on the dust basin; return the iron inventory (`fe + phyfe + zoofe + detfe`, mol, owned cells,
      !! `Rho_0` weighted) before and after, the time integral of the dust flux (`ld_fe` x area x thermo dt, summed
      !! after every source call), the number of source calls, `ld_fe` of the first and the last call (owned cells,
      !! 24 x 16), the final `fe` field of the owned cells (24 x 16 x 4) and the wet mask.
      character(len=*), intent(in) :: nml
      integer, intent(in) :: nsteps
      real(wp), intent(out) :: fe0, fe1, flux
      integer, intent(out) :: ncalls
      real(wp), intent(out), optional :: ld_first(24, 16), ld_last(24, 16), fe_field(24, 16, 4), wet(24, 16)
      logical, intent(out) :: ok
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(wp) :: t
      integer :: ierr, n, nprev, ng, nx, ny, i, j, k
      logical, save :: comm_inited = .false.

      ok = .false.
      fe0 = 0.0_wp
      fe1 = 0.0_wp
      flux = 0.0_wp
      ncalls = -1
      if (present(ld_first)) ld_first = -1.0_wp
      if (present(ld_last)) ld_last = -1.0_wp
      if (present(fe_field)) fe_field = 0.0_wp
      if (present(wet)) wet = 0.0_wp
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(e, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(e, cfg)
      ng = e%grid%nghost
      nx = e%grid%nx_total - 2*ng
      ny = e%grid%ny_total - 2*ng
      if (present(wet)) wet = e%state%multilayer%wet_mask(ng + 1:ng + nx, ng + 1:ng + ny)
      call iron_total(e, fe0)
      nprev = 0
      t = 0.0_wp
      do n = 1, nsteps
         call engine_step(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(e, cfg, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + 600.0_wp
         if (e%state%wombatlite%n_source_calls > nprev) then
            nprev = e%state%wombatlite%n_source_calls
            associate (wl => e%state%wombatlite)
               if (allocated(wl%ld_fe)) then
                  !$omp target update from(wl%ld_fe)
                  do j = 1, ny
                     do i = 1, nx
                        flux = flux + e%state%metrics%areaT(i + ng, j + ng)*wl%ld_fe(i + ng, j + ng)* &
                               e%state%dyn%therm_dt(600.0_wp)
                     end do
                  end do
                  if (nprev == 1 .and. present(ld_first)) ld_first = wl%ld_fe(ng + 1:ng + nx, ng + 1:ng + ny)
                  if (present(ld_last)) ld_last = wl%ld_fe(ng + 1:ng + nx, ng + 1:ng + ny)
               end if
            end associate
         end if
      end do
      call iron_total(e, fe1)
      if (present(fe_field)) then
         associate (ms => e%state%multilayer, wl => e%state%wombatlite)
            !$omp target update from(ms%tracers(wl%idx(WL_FE))%c)
            do k = 1, 4
               fe_field(:, :, k) = ms%tracers(wl%idx(WL_FE))%c(ng + 1:ng + nx, ng + 1:ng + ny, k)
            end do
         end associate
      end if
      ncalls = e%state%wombatlite%n_source_calls
      call engine_exit_data(e)
      call engine_teardown(e)
      ok = .true.
   end subroutine run_dust

   subroutine iron_total(e, fe_tot)
      !! Iron inventory `fe + phyfe + zoofe + detfe` (mol) of the owned cells (`Rho_0` weighted).
      type(ocean_engine_t), intent(inout) :: e
      real(wp), intent(out) :: fe_tot
      integer :: n, i, j, k, ng, nx, ny
      real(wp) :: hh

      associate (ms => e%state%multilayer, wl => e%state%wombatlite)
         do n = 1, size(ms%tracers)
            !$omp target update from(ms%tracers(n)%c)
         end do
         !$omp target update from(ms%h_layer)
         ng = e%grid%nghost
         nx = e%grid%nx_total - 2*ng
         ny = e%grid%ny_total - 2*ng
         fe_tot = 0.0_wp
         do j = ng + 1, ng + ny
            do i = ng + 1, ng + nx
               do k = 1, ms%nz_ml
                  hh = ms%h_layer(i, j, k)*RHO0*e%state%metrics%areaT(i, j)
                  fe_tot = fe_tot + hh*(ms%tracers(wl%idx(WL_FE))%c(i, j, k) + ms%tracers(wl%idx(WL_PHYFE))%c(i, j, k) &
                                        + ms%tracers(wl%idx(WL_ZOOFE))%c(i, j, k) + ms%tracers(wl%idx(WL_DETFE))%c(i, j, k))
               end do
            end do
         end do
      end associate
   end subroutine iron_total

   subroutine dust_wet_mask(wet)
      !! The wet mask of the 24 x 16 island basin (from a run without dust).
      real(wp), intent(out) :: wet(24, 16)
      real(wp) :: a, b, c
      integer :: nc
      logical :: ok

      call run_dust(dust_nml("", "", ""), 1, a, b, c, nc, wet=wet, ok=ok)
   end subroutine dust_wet_mask

   subroutine dust_spatial(f0, v)
      !! A positive flux varying in both directions, `f0 (1 + 0.5 sin ... )`, on the 24 x 16 basin.
      real(wp), intent(in) :: f0
      real(wp), intent(out) :: v(24, 16)
      integer :: i, j

      do j = 1, 16
         do i = 1, 24
            v(i, j) = f0*(1.0_wp + 0.5_wp*real(mod(3*i + 5*j, 7), wp)/7.0_wp)
         end do
      end do
   end subroutine dust_spatial

   subroutine test_dust_engine(error)
      !! Through the production engine (closed island basin, sigma, pred_corr): a constant-in-time dust file with NaN
      !! on land raises the iron inventory by the integrated flux (the flux of the source call is `factor x SFe`
      !! to round-off on wet cells and exactly 0 on land at every call), in-stage at ratio 1, deferred at ratio 4 and with the
      !! plain 365-day cyclic read (no `start_date`); one source call per thermo interval. The ecosystem leaks iron in
      !! the reference's own way (scavenging onto CaCO3), so the inventory closes to the leak (< 1e-4 of the flux).
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: FN = "wl_dust_const.nc"
      real(wp) :: sfe(24, 16), v(24, 16, 12), t_axis(12), wet(24, 16), ld1(24, 16), ldl(24, 16), fe0, fe1, flux
      real(wp) :: expect
      logical :: nanm(24, 16), ok, wet_ok
      integer :: nc, pass, m, i, j
      character(len=:), allocatable :: nml

      call dust_wet_mask(wet)
      nanm = wet < 0.5_wp
      call check(error, any(nanm) .and. any(.not. nanm), "the basin has land and water")
      if (allocated(error)) return
      call dust_spatial(2.0e-8_wp, sfe)
      call month_stamps(t_axis)
      do m = 1, 12
         v(:, :, m) = sfe
      end do
      call write_dust_file(FN, 24, 16, 12, t_axis, v, nanm)
      do pass = 1, 3
         select case (pass)
         case (1)
            nml = dust_nml('dust_file = "'//FN//'"'//NL//"dust_factor = 2.5"//NL, &
                           "[ocean.vmix]"//NL//"dt_therm_ratio = 1"//NL, "2000-01-01")
         case (2)
            nml = dust_nml('dust_file = "'//FN//'"'//NL//"dust_factor = 2.5"//NL, &
                           "[ocean.vmix]"//NL//"dt_therm_ratio = 4"//NL//"diabatic_first = false"//NL, "2000-01-01")
         case default
            nml = dust_nml('dust_file = "'//FN//'"'//NL//"dust_factor = 2.5"//NL, &
                           "[ocean.vmix]"//NL//"dt_therm_ratio = 4"//NL//"diabatic_first = false"//NL, "")
         end select
         call run_dust(nml, 12, fe0, fe1, flux, nc, ld1, ldl, wet=wet, ok=ok)
         call check(error, ok, "engine run failed")
         if (allocated(error)) exit
         call check(error, nc == merge(12, 3, pass == 1), "one source call per thermo interval")
         if (allocated(error)) exit
         wet_ok = .true.
         do j = 1, 16
            do i = 1, 24
               if (wet(i, j) > 0.5_wp) then
                  ! the reader blends two equal records, `(1 - w) f + w f`: equal to the value to round-off
                  if (abs(ld1(i, j) - 2.5_wp*sfe(i, j)) > 1.0e-14_wp*2.5_wp*sfe(i, j) .or. &
                      abs(ldl(i, j) - 2.5_wp*sfe(i, j)) > 1.0e-14_wp*2.5_wp*sfe(i, j)) wet_ok = .false.
               else
                  if (ld1(i, j) /= 0.0_wp .or. ldl(i, j) /= 0.0_wp) wet_ok = .false.
               end if
            end do
         end do
         call check(error, wet_ok, "the dust flux is factor x SFe on wet cells (1e-14) and exactly 0 on land")
         if (allocated(error)) exit
         expect = 0.0_wp
         do j = 1, 16
            do i = 1, 24
               if (wet(i, j) > 0.5_wp) expect = expect + 2.5_wp*sfe(i, j)
            end do
         end do
         ! 12 steps of 600 s, every cell has the same area on the Cartesian basin
         call check(error, flux > 0.0_wp .and. abs(flux - expect*1.0e8_wp*7200.0_wp) <= 1.0e-9_wp*flux, &
                    "the integrated flux is factor x SFe x area x t")
         if (allocated(error)) exit
         call check(error, abs((fe1 - fe0) - flux) <= 1.0e-4_wp*flux, "the iron inventory gains the integrated dust flux")
         if (allocated(error)) exit
      end do
      call remove_file(FN)
   end subroutine test_dust_engine

   subroutine test_dust_engine_varying(error)
      !! A file that varies in time (records at 0 and 10 days, record 2 = 3 x record 1, `start_date` set so the first
      !! days of January map onto themselves) at `dt_therm_ratio = 4`, deferred: the flux of the first source call is
      !! the mean over the four steps of the flux read at the step START times (0, 600, 1200, 1800 s) -- the window
      !! mean, not the closing sample -- and the time-varying flux closes the iron budget as the constant one.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: FN = "wl_dust_ramp.nc"
      real(wp) :: sfe(24, 16), v(24, 16, 2), wet(24, 16), ld1(24, 16), ldl(24, 16), fe0, fe1, flux, want, closing
      logical :: ok, mean_ok
      integer :: nc, i, j

      call dust_wet_mask(wet)
      call dust_spatial(2.0e-8_wp, sfe)
      v(:, :, 1) = sfe
      v(:, :, 2) = 3.0_wp*sfe
      call write_dust_file(FN, 24, 16, 2, [0.0_wp, 10.0_wp*86400.0_wp], v, wet < 0.5_wp)
      call run_dust(dust_nml('dust_file = "'//FN//'"'//NL, "[ocean.vmix]"//NL//"dt_therm_ratio = 4"//NL// &
                             "diabatic_first = false"//NL, "2000-01-01"), 12, fe0, fe1, flux, nc, ld1, ldl, ok=ok)
      call check(error, ok .and. nc == 3, "engine run failed")
      if (allocated(error)) return
      mean_ok = .true.
      do j = 1, 16
         do i = 1, 24
            if (wet(i, j) > 0.5_wp) then
               ! mean of the step-start times 0, 600, 1200, 1800 s = 900 s of 10 days; the closing sample (1800 s) differs
               want = sfe(i, j)*(1.0_wp + 2.0_wp*900.0_wp/864000.0_wp)
               closing = sfe(i, j)*(1.0_wp + 2.0_wp*1800.0_wp/864000.0_wp)
               if (abs(ld1(i, j) - want) > 1.0e-12_wp*want .or. abs(want - closing) < 1.0e-4_wp*want) mean_ok = .false.
            else
               if (ld1(i, j) /= 0.0_wp) mean_ok = .false.
            end if
         end do
      end do
      call check(error, mean_ok, "the first source call deposits the mean of the four step flux samples")
      if (allocated(error)) return
      call check(error, abs((fe1 - fe0) - flux) <= 1.0e-4_wp*flux .and. flux > 0.0_wp, &
                 "the iron inventory gains the integrated dust flux")
      call remove_file(FN)
   end subroutine test_dust_engine_varying

   subroutine test_dust_engine_inert(error)
      !! Dust that deposits nothing changes nothing: no `dust_file` (the other dust knobs set), and a file with
      !! `dust_factor = 0`, both leave the `fe` field of the whole run bitwise equal to the run without any dust input,
      !! in-stage at ratio 1 and deferred at ratio 4. A file with a NaN on a WET cell stops the run (the engine call fails
      !! only by `error stop`, so that is not run here; the count is covered by `dust_land_nan_never_read_and_window_mean`).
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: FN = "wl_dust_zero.nc"
      real(wp) :: sfe(24, 16), v(24, 16, 12), t_axis(12), wet(24, 16), a0, a1, af, f_a(24, 16, 4), f_b(24, 16, 4), f_c(24, 16, 4)
      real(wp) :: b0, b1, bf, c0, c1, cf
      integer :: nc, pass, m
      logical :: ok
      character(len=:), allocatable :: tail

      call dust_wet_mask(wet)
      call dust_spatial(2.0e-8_wp, sfe)
      call month_stamps(t_axis)
      do m = 1, 12
         v(:, :, m) = sfe
      end do
      call write_dust_file(FN, 24, 16, 12, t_axis, v, wet < 0.5_wp)
      do pass = 1, 2
         tail = "[ocean.vmix]"//NL//"dt_therm_ratio = 1"//NL
         if (pass == 2) tail = "[ocean.vmix]"//NL//"dt_therm_ratio = 4"//NL//"diabatic_first = false"//NL
         call run_dust(dust_nml("", tail, "2000-01-01"), 12, a0, a1, af, nc, fe_field=f_a, ok=ok)
         call check(error, ok, "the run without dust failed")
         if (allocated(error)) exit
         call run_dust(dust_nml('dust_var = "other"'//NL//"dust_factor = 3.0"//NL//'dust_under_ice = "full"'//NL, tail, &
                                "2000-01-01"), 12, b0, b1, bf, nc, fe_field=f_b, ok=ok)
         call check(error, ok, "the run with the dust knobs but no file failed")
         if (allocated(error)) exit
         call check(error, all(f_a == f_b) .and. a1 == b1, "no dust_file: bitwise the run without dust")
         if (allocated(error)) exit
         call run_dust(dust_nml('dust_file = "'//FN//'"'//NL//"dust_factor = 0.0"//NL, tail, "2000-01-01"), 12, c0, c1, cf, &
                       nc, fe_field=f_c, ok=ok)
         call check(error, ok, "the run with a zero factor failed")
         if (allocated(error)) exit
         call check(error, all(f_a == f_c) .and. a1 == c1, "dust_factor = 0: bitwise the run without dust")
         if (allocated(error)) exit
      end do
      call remove_file(FN)
   end subroutine test_dust_engine_inert

   function with_start_date(nml) result(r)
      !! `nml` with `start_date = "2000-01-01"` in `[time]`.
      character(len=*), intent(in) :: nml
      character(len=:), allocatable :: r
      integer :: p

      p = index(nml, "[time]"//NL)
      r = nml(1:p + 6)//'start_date = "2000-01-01"'//NL//nml(p + 7:)
   end function with_start_date
#endif

end module test_wombatlite_inputs
