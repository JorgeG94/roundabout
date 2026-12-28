!! Calendar-month diagnostic output (`:monthly`, `[ocean.diag] default_cadence = "monthly"`).
module test_ocean_diag_calendar
   !! The registry is stepped alone, without an ocean: the fill writes the mid-step time, so a
   !! correct window mean equals the window centre, which is also its time stamp. A recording emit
   !! hook collects (variable, stamp, value) of every fire.
   use pic_types, only: dp
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_calendar, only: date_t, parse_date, next_month_start, date_to_seconds_since, date_to_string
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup
   use rdb_ocean_diag, only: ocean_diag_t, diag_spec_t, parse_diag_spec, DIAG_DT_MONTHLY, &
                             DIAG_OP_INSTANT, DIAG_OP_MEAN, DIAG_OP_UNSET, cadence_is_monthly
   use rdb_ocean_diag_netcdf, only: open_stream, close_stream
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   use rdb_io_netcdf, only: nc_open_read, nc_close, nc_get_varid
   use netcdf, only: nf90_get_att, nf90_global, nf90_noerr
   use testdrive, only: error_type, check, new_unittest, unittest_type
   implicit none
   private

   public :: collect_ocean_diag_calendar_tests

   real(wp), parameter :: DAY = 86400.0_wp
   integer, parameter :: MAX_FIRES = 1000
   integer, parameter :: IV_INSTANT = 1, IV_MEAN = 2, IV_FIXED = 3
   character(len=*), parameter :: NL = new_line("a")

   integer :: n_fires = 0
      !! Fires recorded since `start_run`.
   integer :: fire_var(MAX_FIRES)
   real(wp) :: fire_time(MAX_FIRES), fire_value(MAX_FIRES)
   real(wp) :: t_mid = 0.0_wp
      !! Mid-step time (s) the fill writes.

contains

   subroutine collect_ocean_diag_calendar_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("next_month_start", test_next_month_start), &
                  new_unittest("monthly_attribute_parsed", test_parse), &
                  new_unittest("february_and_leap_february", test_february), &
                  new_unittest("mid_month_start_no_drift", test_mid_month_no_drift), &
                  new_unittest("resume_stays_on_calendar", test_resume), &
                  new_unittest("monthly_needs_start_date", test_needs_start_date), &
                  new_unittest("start_date_in_file", test_file_metadata) &
                  ]
   end subroutine collect_ocean_diag_calendar_tests

   subroutine fill_mid_time(state_handle, buf)
      !! Fill with the mid-step time (host only: these registries are never device-mapped).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state_handle)
      class default
         buf = t_mid
      end select
   end subroutine fill_mid_time

   subroutine record_fire(diag, ivar, t)
      class(*), intent(inout) :: diag
      integer, intent(in) :: ivar
      real(dp), intent(in) :: t
      select type (diag)
      type is (ocean_diag_t)
         n_fires = n_fires + 1
         fire_var(n_fires) = ivar
         fire_time(n_fires) = t
         fire_value(n_fires) = diag%vars(ivar)%output_buffer(1, 1, 1)
      end select
   end subroutine record_fire

   subroutine start_run(diag, start_date)
      !! A registry with a monthly snapshot, a monthly mean and a fixed 10-day snapshot.
      type(ocean_diag_t), intent(inout) :: diag
      character(len=*), intent(in) :: start_date
      type(hgrid_t) :: grid

      call grid%init(2, 2, 1, 1000.0_wp, 1000.0_wp)
      call diag%init(grid)
      if (len_trim(start_date) > 0) call parse_date(start_date, diag%start_date, diag%has_start_date)
      call diag%register("snap", units="s", fill=fill_mid_time, n1=2, n2=2, n3=1, &
                         time_op=DIAG_OP_INSTANT, dt_out=DIAG_DT_MONTHLY)
      call diag%register("mean", units="s", fill=fill_mid_time, n1=2, n2=2, n3=1, &
                         time_op=DIAG_OP_MEAN, dt_out=DIAG_DT_MONTHLY)
      call diag%register("fixed", units="s", fill=fill_mid_time, n1=2, n2=2, n3=1, &
                         time_op=DIAG_OP_INSTANT, dt_out=10.0_wp*DAY)
      diag%emit_post_fire => record_fire
      n_fires = 0
   end subroutine start_run

   subroutine advance(diag, dt, first_step, last_step)
      !! Steps `first_step`..`last_step` of length `dt`; step 1 starts at model time 0.
      type(ocean_diag_t), intent(inout) :: diag
      real(wp), intent(in) :: dt
      integer, intent(in) :: first_step, last_step
      integer :: n
      real(dp) :: t
      do n = first_step, last_step
         t = real(n, wp)*dt
         t_mid = t - 0.5_wp*dt
         call diag%step(0, dt, t)
      end do
   end subroutine advance

   pure function times_of(ivar) result(times)
      !! Stamps recorded for variable `ivar`, in order.
      integer, intent(in) :: ivar
      real(wp), allocatable :: times(:)
      times = pack(fire_time(1:n_fires), fire_var(1:n_fires) == ivar)
   end function times_of

   subroutine test_next_month_start(error)
      type(error_type), allocatable, intent(out) :: error
      type(date_t) :: epoch
      logical :: ok
      call parse_date("1900-02-10", epoch, ok)
      call check(error, next_month_start(0.0_dp, epoch), real(19.0_wp*DAY, dp), thr=1.0e-6_dp)     ! 28 days in 1900
      if (allocated(error)) return
      call parse_date("2000-02-10 06:00:00", epoch, ok)
      call check(error, next_month_start(0.0_dp, epoch), real(19.75_wp*DAY, dp), thr=1.0e-6_dp)    ! 29 days in 2000
      if (allocated(error)) return
      call parse_date("2023-12-01", epoch, ok)
      call check(error, next_month_start(0.0_dp, epoch), real(31.0_wp*DAY, dp), thr=1.0e-6_dp)     ! into January
      if (allocated(error)) return
      call check(error, next_month_start(real(31.0_wp*DAY, dp), epoch), real(62.0_wp*DAY, dp), thr=1.0e-6_dp, &
                 more="a time on a boundary belongs to the month it starts")
      if (allocated(error)) return
      call parse_date("0958-01-02 03:04:05", epoch, ok)
      call check(error, date_to_string(epoch) == "0958-01-02 03:04:05", "date_to_string")
   end subroutine test_next_month_start

   subroutine test_parse(error)
      type(error_type), allocatable, intent(out) :: error
      type(diag_spec_t), allocatable :: s(:)
      s = parse_diag_spec("SST:monthly:mean  SSH:max:MONTHLY  KE:mean u:30d")
      call check(error, cadence_is_monthly(s(1)%dt_out) .and. s(1)%time_op == DIAG_OP_MEAN, "SST:monthly:mean")
      if (allocated(error)) return
      call check(error, cadence_is_monthly(s(2)%dt_out), "attributes are order-free, case-insensitive")
      if (allocated(error)) return
      call check(error,.not. any(cadence_is_monthly(s(3:4)%dt_out)), "unset and fixed cadences are not monthly")
      if (allocated(error)) return
      call check(error, abs(s(4)%dt_out - 30.0_wp*DAY) < 1.0e-9_wp .and. s(4)%time_op == DIAG_OP_UNSET, "30d is fixed")
   end subroutine test_parse

   subroutine check_february(error, start_date, ends)
      !! January to March, 1 h steps: snapshots at the month `ends` (days), means over whole months,
      !! and the fixed 10-day variable every 10 days in any year.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: start_date
      real(wp), intent(in) :: ends(3)
      type(ocean_diag_t) :: diag
      real(wp) :: centres(3)
      integer :: k

      centres = 0.5_wp*(ends + [0.0_wp, ends(1), ends(2)])
      call start_run(diag, start_date)
      call advance(diag, 3600.0_wp, 1, 24*92)
      checks: block
         call check(error, size(times_of(IV_INSTANT)) == 3 .and. size(times_of(IV_MEAN)) == 3, &
                    start_date//": three months, three frames")
         if (allocated(error)) exit checks
         call check(error, all(abs(times_of(IV_INSTANT) - ends*DAY) < 1.0e-3_wp), start_date//": month ends")
         if (allocated(error)) exit checks
         call check(error, all(abs(times_of(IV_MEAN) - centres*DAY) < 1.0e-3_wp), start_date//": window centres")
         if (allocated(error)) exit checks
         call check(error, all(abs(pack(fire_value(1:n_fires), fire_var(1:n_fires) == IV_MEAN) &
                                   - centres*DAY) < 1.0e-3_wp), start_date//": means cover their month only")
         if (allocated(error)) exit checks
         call check(error, size(times_of(IV_FIXED)) == 9, start_date//": fixed cadence frame count")
         if (allocated(error)) exit checks
         call check(error, all(abs(times_of(IV_FIXED) - [(10.0_wp*DAY*real(k, wp), k=1, 9)]) < 1.0e-3_wp), &
                    start_date//": fixed cadence unchanged")
      end block checks
      call diag%destroy()
   end subroutine check_february

   subroutine test_february(error)
      type(error_type), allocatable, intent(out) :: error
      call check_february(error, "2023-01-01", [31.0_wp, 59.0_wp, 90.0_wp])
      if (allocated(error)) return
      call check_february(error, "2024-01-01", [31.0_wp, 60.0_wp, 91.0_wp])
   end subroutine test_february

   subroutine test_mid_month_no_drift(error)
      !! A mid-month start and a 7000 s step that divides no month: over ten years every snapshot
      !! overshoots its boundary by less than one step.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: DT = 7000.0_wp
      integer, parameter :: N_MONTHS = 120
      type(ocean_diag_t) :: diag
      type(date_t) :: epoch, first
      logical :: ok
      real(wp) :: late(N_MONTHS)
      integer :: k

      call start_run(diag, "2019-01-15 12:00:00")
      call parse_date("2019-01-15 12:00:00", epoch, ok)
      call advance(diag, DT, 1, int(3640.0_wp*DAY/DT))     ! into early January 2029
      call check(error, size(times_of(IV_INSTANT)) == N_MONTHS, "one frame per month end")
      if (.not. allocated(error)) then
         late = times_of(IV_INSTANT)
         do k = 1, N_MONTHS
            first%y = 2019 + k/12
            first%m = mod(k, 12) + 1
            first%d = 1
            late(k) = late(k) - date_to_seconds_since(first, epoch)
         end do
         call check(error, minval(late) > -1.0e-3_wp .and. maxval(late) < DT, "overshoot must be in [0, dt)")
      end if
      call diag%destroy()
   end subroutine test_mid_month_no_drift

   subroutine test_resume(error)
      !! A fresh registry that starts mid-month at a later model time (a warm restart) fires at the
      !! straight run's times. Its first mean covers only the rest of that month.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: DT = 7000.0_wp
      integer, parameter :: N_RESUME = 1000, N_END = 4000
      type(ocean_diag_t) :: straight, resumed
      real(wp), allocatable :: want_snap(:), want_mean(:), got_mean(:)
      real(wp) :: t_resume, first_end

      t_resume = real(N_RESUME, wp)*DT                     ! 22 March 2020
      call start_run(straight, "2020-01-01")
      call advance(straight, DT, 1, N_END)
      want_snap = pack(times_of(IV_INSTANT), times_of(IV_INSTANT) > t_resume)
      want_mean = pack(times_of(IV_MEAN), times_of(IV_INSTANT) > t_resume)
      call straight%destroy()

      call start_run(resumed, "2020-01-01")
      call advance(resumed, DT, N_RESUME + 1, N_END)
      got_mean = times_of(IV_MEAN)
      checks: block
         call check(error, size(want_snap) >= 7 .and. size(times_of(IV_INSTANT)) == size(want_snap), &
                    "resumed run: frame count")
         if (allocated(error)) exit checks
         call check(error, all(abs(times_of(IV_INSTANT) - want_snap) < 1.0e-3_wp), "resumed run: month ends moved")
         if (allocated(error)) exit checks
         call check(error, all(abs(got_mean(2:) - want_mean(2:)) < 1.0e-3_wp), "resumed run: later means moved")
         if (allocated(error)) exit checks
         first_end = want_snap(1)
         call check(error, abs(got_mean(1) - 0.5_wp*(t_resume + first_end)) < 1.0e-3_wp, &
                    "resumed run: first mean covers the rest of the month")
      end block checks
      call resumed%destroy()
   end subroutine test_resume

   subroutine test_needs_start_date(error)
      !! Monthly output without `start_date` is refused by `validate_config` and, for a caller that
      !! skips it, by `engine_setup`; with a date, or with only fixed cadences, it is accepted.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: DEFAULT_MONTHLY = 'default_cadence = "monthly"'
      character(len=*), parameter :: FIELD_MONTHLY = 'diags = "SSH:Monthly:mean"'
      character(len=*), parameter :: DATE = 'start_date = "2001-02-03"'//NL

      call check_setup(error, DEFAULT_MONTHLY, "", .false.)
      if (allocated(error)) return
      call check_setup(error, FIELD_MONTHLY, "", .false.)
      if (allocated(error)) return
      call check_setup(error, DEFAULT_MONTHLY, DATE, .true.)
      if (allocated(error)) return
      call check_setup(error, FIELD_MONTHLY, DATE, .true.)
      if (allocated(error)) return
      call check_setup(error, 'diags = "SSH:30d:mean"', "", .true.)
      if (allocated(error)) return
      call check_setup(error, "enabled = false"//NL//DEFAULT_MONTHLY, "", .true.)
   end subroutine test_needs_start_date

   subroutine check_setup(error, diag_lines, date_line, accepted)
      !! `validate_config` and a validate-only `engine_setup` both agree with `accepted`; the
      !! accepted registry has the cadences the input asks for.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: diag_lines, date_line
      logical, intent(in) :: accepted
      type(config_t) :: cfg
      type(ocean_engine_t) :: engine
      integer :: ierr, ierr_setup, iv
      logical :: want

      call comm_env_init()
      call comm_env_setup_roles(.false.)
      call read_config_from_toml_string("[grid]"//NL//"nx = 6"//NL//"ny = 4"//NL//"dx = 1000.0"//NL// &
                                        "dy = 1000.0"//NL//"nghost = 2"//NL//"[time]"//NL// &
                                        "dt_fixed = 100.0"//NL//"t_end = 8000.0"//NL//date_line// &
                                        "[nonhydrostatic]"//NL//"nz_layers = 4"//NL// &
                                        "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
                                        "[ocean.topo]"//NL//"max_depth = 100.0"//NL// &
                                        "[ocean.diag]"//NL//diag_lines//NL, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "input did not parse: "//diag_lines)
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, (ierr == OCEAN_STATUS_OK) .eqv. accepted, "validate_config verdict: "//diag_lines)
      if (allocated(error)) return
      call engine_setup(engine, cfg, ierr_setup, validate_only=.true.)
      call check(error, ierr_setup == merge(OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP, accepted), &
                 "engine_setup verdict: "//diag_lines)
      if (allocated(error)) return
      if (accepted) then
         do iv = 1, engine%state%diag%nvars
            want = index(diag_lines, "default_cadence") > 0
            if (index(diag_lines, "Monthly") > 0) want = trim(engine%state%diag%vars(iv)%name) == "SSH"
            call check(error, cadence_is_monthly(engine%state%diag%vars(iv)%dt_out) .eqv. want, &
                       "wrong cadence on "//trim(engine%state%diag%vars(iv)%name)//" with "//diag_lines)
            if (allocated(error)) exit
         end do
      end if
      call engine%state%destroy()
   end subroutine check_setup

   subroutine test_file_metadata(error)
      !! The file carries `start_date` and `calendar` when a start date is set, and neither
      !! otherwise; the time `units` string does not change.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: FN = "test_ocean_diag_calendar.nc"
      type(ocean_diag_t) :: diag
      character(len=64) :: att
      integer :: ncid, varid, ios, unit

      checks: block
         call start_run(diag, "1958-01-15 12:00:00")
         call open_stream(diag, FN)
         call close_stream(diag)
         call diag%destroy()
         call nc_open_read(FN, ncid)
         att = ""
         ios = nf90_get_att(ncid, nf90_global, "start_date", att)
         call check(error, trim(att) == "1958-01-15 12:00:00", "start_date attribute: "//trim(att))
         if (allocated(error)) exit checks
         att = ""
         ios = nf90_get_att(ncid, nf90_global, "calendar", att)
         call check(error, trim(att) == "proleptic_gregorian", "calendar attribute")
         if (allocated(error)) exit checks
         call nc_get_varid(ncid, "time_mean", varid)
         att = ""
         ios = nf90_get_att(ncid, varid, "units", att)
         call check(error, trim(att) == "seconds since simulation start", "time units changed")
         if (allocated(error)) exit checks
         call nc_get_varid(ncid, "mean", varid)
         att = ""
         ios = nf90_get_att(ncid, varid, "output_cadence", att)
         call check(error, trim(att) == "calendar month", "output_cadence attribute")
         if (allocated(error)) exit checks
         call nc_get_varid(ncid, "fixed", varid)
         call check(error, nf90_get_att(ncid, varid, "output_cadence", att) /= nf90_noerr, "fixed cadence: no attribute")
         if (allocated(error)) exit checks
         call nc_close(ncid)

         call start_run(diag, "")
         call open_stream(diag, FN)
         call close_stream(diag)
         call diag%destroy()
         call nc_open_read(FN, ncid)
         call check(error, nf90_get_att(ncid, nf90_global, "start_date", att) /= nf90_noerr, "no start date, no attribute")
      end block checks
      call nc_close(ncid)
      open (newunit=unit, file=FN, status="old", iostat=ios)
      if (ios == 0) close (unit, status="delete")
   end subroutine test_file_metadata

end module test_ocean_diag_calendar
