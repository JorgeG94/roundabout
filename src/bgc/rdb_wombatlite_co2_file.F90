!! WOMBAT-lite atmospheric CO2 series: the host-side NetCDF read and the configure-time span check.
module rdb_wombatlite_co2_file
   !! Reads `[ocean.wombatlite] co2_file` (a 1-D series, CF time axis "<unit> since <date>") on the host at
   !! configure, converts the axis to seconds since `[time] start_date` through `rdb_calendar` (stamp-agnostic: the
   !! records may sit on 1 January or mid-year, `rdb_wombatlite_inputs :: wl_co2_interp` interpolates linearly in
   !! absolute time), scales the values by `co2_scale` to a mole fraction and stores both in the WOMBAT-lite slot
   !! (`co2_t`, `co2_v`). Every rank reads the same small file. The run span is `[0, t_end]` seconds since
   !! `start_date`: the driver's clock starts at the restart time and stops at the ABSOLUTE `t_end`, so a restarted run
   !! stays inside the span checked here. `co2_oor = "refuse"` fails when the span leaves the table, `"hold"` clamps.
   !! NetCDF builds only (`RDB_ENABLE_NETCDF`).
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp
   use rdb_config, only: config_t
   use rdb_calendar, only: calendar_name_is_implemented
   use rdb_wombatlite_types, only: ocean_wombatlite_t
   use rdb_wombatlite_inputs, only: wl_co2_axis_seconds, wl_co2_span_check
   use rdb_io_netcdf, only: nc_open_read, nc_close, nc_get_var_1d, nc_get_att_text
   use netcdf, only: nf90_noerr, nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_ERR_IO
   use rdb_error_ring, only: fail
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   implicit none
   private

   public :: wombatlite_co2_configure

contains

   subroutine wombatlite_co2_configure(cfg, wl, ierr)
      !! Read the series into `wl%co2_t` / `wl%co2_v` and check the run span. No-op without `co2_file` or without
      !! `gas_exchange` on the slot. `ierr` is set (and the message logged) on a missing file or variable, a bad time
      !! axis, a value outside [0, 1] after scaling, or a span outside the table with `co2_oor = "refuse"`.
      type(config_t), intent(in) :: cfg
      type(ocean_wombatlite_t), intent(inout) :: wl
      integer, intent(out), optional :: ierr
      integer, parameter :: MAXDIM = 8
      integer :: dimids(MAXDIM)
      integer :: ncid, varid, tvarid, nd, n, st, k, nerr
      character(len=64) :: dname
      character(len=:), allocatable :: units, calname
      real(wp), allocatable :: raw(:), tt(:), vv(:)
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
      call nc_get_var_1d(ncid, tvarid, raw, nerr)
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
         if (.not. (ieee_is_finite(vv(k)) .and. vv(k) >= 0.0_wp .and. vv(k) <= 1.0_wp)) then
            call fail("wombatlite_co2_configure: record "//to_string(k)//" of co2_var is not a mole fraction in "// &
                      "[0, 1] after co2_scale (check co2_scale: 1e-6 for ppm)", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end do

      wl%co2_hold = trim(cfg%ocean%wombatlite%co2_oor) == "hold"
      if (.not. wl%co2_hold) then
         call wl_co2_span_check(n, tt, cfg%t_end, span)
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
