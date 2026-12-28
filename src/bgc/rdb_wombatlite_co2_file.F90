!! WOMBAT-lite atmospheric CO2 series: the host-side NetCDF read and the configure-time span check.
module rdb_wombatlite_co2_file
   !! Reads `[ocean.wombatlite] co2_file` (a 1-D series, CF time axis "<unit> since <date>") on the host at
   !! configure, converts the axis to seconds since `[time] start_date` through `rdb_calendar` (stamp-agnostic: the
   !! records may sit on 1 January or mid-year, `rdb_wombatlite_inputs :: wl_co2_interp` interpolates linearly in
   !! absolute time), scales the values by `co2_scale` to a mole fraction, refuses any record outside the plausible
   !! atmospheric window `[XCO2_FILE_MIN, XCO2_FILE_MAX]` (10 to 10 000 ppm, which catches `co2_scale` set for the
   !! wrong unit) and stores both in the WOMBAT-lite slot (`co2_t`, `co2_v`). Every rank reads the same small file.
   !! The run span is `[0, t_end]` seconds since `start_date`: the driver's clock starts at the restart time and stops
   !! at the ABSOLUTE `t_end`, so a restarted run stays inside the span checked here. `co2_oor = "refuse"` fails when
   !! the span leaves the table, `"hold"` clamps.
   !! NetCDF builds only (`RDB_ENABLE_NETCDF`).
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use netcdf, only: nf90_noerr, nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_types, only: dp
   use rdb_calendar, only: calendar_name_is_implemented
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_error_ring, only: fail
   use rdb_io_netcdf, only: nc_open_read, nc_close, nc_get_var_1d, nc_get_time_axis, nc_get_att_text
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_ERR_IO
   use rdb_wombatlite_inputs, only: wl_co2_axis_seconds, wl_co2_span_check
   use rdb_wombatlite_types, only: ocean_wombatlite_t
   implicit none
   private

   public :: wombatlite_co2_configure

   real(wp), parameter :: XCO2_FILE_MIN = 1.0e-5_wp
      !! Smallest plausible atmospheric CO2 mole fraction of a `co2_file` record after `co2_scale` (mol mol-1,
      !! 10 ppm). A file already in mol mol-1 read with the ppm default `co2_scale = 1e-6` lands near 3e-10 and is
      !! refused here instead of running with an atmosphere that has almost no CO2.
   real(wp), parameter :: XCO2_FILE_MAX = 1.0e-2_wp
      !! Largest plausible atmospheric CO2 mole fraction of a `co2_file` record after `co2_scale` (mol mol-1,
      !! 10 000 ppm). A ppm file read with `co2_scale = 1` lands near 400 and is refused here.

contains

   subroutine wombatlite_co2_configure(cfg, wl, ierr)
      !! Read the series into `wl%co2_t` / `wl%co2_v` and check the run span. No-op without `co2_file` or without
      !! `gas_exchange` on the slot. `ierr` is set (and the message logged) on a missing file or variable, a bad time
      !! axis (none, or not 1-D over the dimension of `co2_var`), a value outside the plausible atmospheric window
      !! `[XCO2_FILE_MIN, XCO2_FILE_MAX]` after scaling (the usual `co2_scale` mistake, ppm against mol mol-1, in
      !! either direction), or a span outside the table with `co2_oor = "refuse"`.
      type(config_t), intent(in) :: cfg
      type(ocean_wombatlite_t), intent(inout) :: wl
      integer, intent(out), optional :: ierr
      integer, parameter :: MAXDIM = 8
      integer :: dimids(MAXDIM), tdimids(MAXDIM)
      integer :: ncid, varid, tvarid, nd, tnd, n, st, k, nerr
      character(len=64) :: dname
      character(len=:), allocatable :: units, calname
      real(dp), allocatable :: raw(:), tt(:)
      real(wp), allocatable :: vv(:)
      logical :: ok, ok_cal
      integer :: span

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (len_trim(cfg%ocean%wombatlite%co2_file) == 0 .or. .not. wl%gas_exchange) return

      call nc_open_read(trim(cfg%ocean%wombatlite%co2_file), ncid, nerr)
      if (nerr /= nf90_noerr) then
         call fail("wombatlite_co2_configure: cannot open co2_file '"//trim(cfg%ocean%wombatlite%co2_file)//"'", &
                   ierr, OCEAN_STATUS_ERR_IO)
         return
      end if
      st = nf90_inq_varid(ncid, trim(cfg%ocean%wombatlite%co2_var), varid)
      if (st /= nf90_noerr) then
         call nc_close(ncid)
         call fail("wombatlite_co2_configure: no variable '"//trim(cfg%ocean%wombatlite%co2_var)//"' in co2_file", &
                   ierr, OCEAN_STATUS_ERR_IO)
         return
      end if
      st = nf90_inquire_variable(ncid, varid, ndims=nd, dimids=dimids)
      if (st /= nf90_noerr .or. nd /= 1) then
         call nc_close(ncid)
         call fail("wombatlite_co2_configure: co2_var must be a 1-D series over the time dimension", &
                   ierr, OCEAN_STATUS_ERR_IO)
         return
      end if
      st = nf90_inquire_dimension(ncid, dimids(1), name=dname, len=n)
      if (st == nf90_noerr) st = nf90_inq_varid(ncid, trim(dname), tvarid)
      if (st /= nf90_noerr) st = nf90_inq_varid(ncid, "time", tvarid)
      if (st /= nf90_noerr .or. n < 1) then
         call nc_close(ncid)
         call fail("wombatlite_co2_configure: co2_file has no time coordinate variable for co2_var", &
                   ierr, OCEAN_STATUS_ERR_IO)
         return
      end if
      ! The fallback `time` variable must lie on the dimension of `co2_var`: one on another dimension would be read
      ! silently as the first `n` values of the wrong axis.
      st = nf90_inquire_variable(ncid, tvarid, ndims=tnd, dimids=tdimids)
      ok = st == nf90_noerr .and. tnd == 1
      if (ok) ok = tdimids(1) == dimids(1)
      if (.not. ok) then
         call nc_close(ncid)
         call fail("wombatlite_co2_configure: the time variable of co2_file must be 1-D over the dimension '"// &
                   trim(dname)//"' of co2_var", ierr, OCEAN_STATUS_ERR_IO)
         return
      end if
      call nc_get_att_text(ncid, tvarid, "units", units, ok)
      if (.not. ok) then
         call nc_close(ncid)
         call fail("wombatlite_co2_configure: the time axis of co2_file has no CF 'units' attribute", &
                   ierr, OCEAN_STATUS_ERR_IO)
         return
      end if
      ! CF `calendar` (absent = the CF default "standard"): only the proleptic-Gregorian spellings are implemented, a
      ! noleap / 360_day axis would otherwise drift silently (about 66 days over 1750-2024).
      call nc_get_att_text(ncid, tvarid, "calendar", calname, ok_cal)
      if (ok_cal) then
         if (.not. calendar_name_is_implemented(calname)) then
            call nc_close(ncid)
            call fail("wombatlite_co2_configure: the time axis of co2_file has calendar '"//trim(calname)// &
                      "'; only gregorian / standard / proleptic_gregorian are implemented", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end if
      allocate (raw(n), tt(n), vv(n))
      call nc_get_time_axis(ncid, tvarid, raw, nerr)
      if (nerr == 0) call nc_get_var_1d(ncid, varid, vv, nerr)
      call nc_close(ncid)
      if (nerr /= 0) then
         call fail("wombatlite_co2_configure: cannot read the time axis or the values of co2_file", &
                   ierr, OCEAN_STATUS_ERR_IO)
         return
      end if

      call wl_co2_axis_seconds(n, raw, trim(units), trim(cfg%start_date), tt, ok)
      if (.not. ok) then
         call fail("wombatlite_co2_configure: cannot read the time units '"//trim(units)//"' of co2_file against "// &
                   "[time] start_date", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      do k = 2, n
         if (.not. tt(k) > tt(k - 1)) then
            call fail("wombatlite_co2_configure: the time axis of co2_file is not strictly increasing", &
                      ierr, OCEAN_STATUS_ERR_IO)
            return
         end if
      end do
      vv = vv*cfg%ocean%wombatlite%co2_scale
      do k = 1, n
         if (.not. (ieee_is_finite(vv(k)) .and. vv(k) >= XCO2_FILE_MIN .and. vv(k) <= XCO2_FILE_MAX)) then
            call fail("wombatlite_co2_configure: record "//to_string(k)//" of co2_var is "//to_string(vv(k))// &
                      " mol mol-1 after co2_scale = "//to_string(cfg%ocean%wombatlite%co2_scale)// &
                      ", outside the plausible atmospheric window ["//to_string(XCO2_FILE_MIN)//", "// &
                      to_string(XCO2_FILE_MAX)//"] mol mol-1 (10 to 10000 ppm): check co2_scale "// &
                      "(1e-6 for a file in ppm, 1 for a file in mol mol-1)", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end do

      wl%co2_hold = trim(cfg%ocean%wombatlite%co2_oor) == "hold"
      if (.not. wl%co2_hold) then
         call wl_co2_span_check(n, tt, real(cfg%t_end, dp), span)
         if (span /= 0) then
            call fail("wombatlite_co2_configure: the run span [start_date, start_date + t_end] = [0, "// &
                      to_string(cfg%t_end)//"] s leaves the co2_file table ["//to_string(tt(1))//", "// &
                      to_string(tt(n))//"] s (seconds since start_date); extend the table or set co2_oor = 'hold'", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end if
      if (allocated(wl%co2_t)) deallocate (wl%co2_t)
      if (allocated(wl%co2_v)) deallocate (wl%co2_v)
      call move_alloc(tt, wl%co2_t)
      call move_alloc(vv, wl%co2_v)
      call global_logger%info("WOMBATlite:       atmospheric CO2 series from "//trim(cfg%ocean%wombatlite%co2_file)// &
                              ": "//to_string(n)//" records")
   end subroutine wombatlite_co2_configure

end module rdb_wombatlite_co2_file
