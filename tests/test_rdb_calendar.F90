!! Unit tests for `rdb_calendar` (proleptic-Gregorian calendar arithmetic for
!! the absolute-date / multi-file time axis).
!!
!!   * `calendar_day_roundtrip` — `gregorian_day_number` <-> `day_number_to_date`,
!!     incl. a leap day (2000-02-29) and the century rule (1900 is not a leap year).
!!   * `calendar_parse_date` — "YYYY-MM-DD" and "YYYY-MM-DD hh:mm:ss"; malformed
!!     input reports `ok = .false.`.
!!   * `calendar_parse_time_units` — CF `units` ("days since ...", "hours since
!!     ..."); an unrecognised leading word or a missing "since" reports `ok = .false.`.
!!   * `calendar_seconds_date_roundtrip` — `date_to_seconds_since` <->
!!     `seconds_to_date`, exact to round-off over a multi-decade span (a 67-year
!!     record, about 2.1e9 s).
!!   * `calendar_name_implemented` — gregorian, standard and proleptic_gregorian
!!     are accepted; noleap and 360_day are refused.
!!   * `calendar_ryf_wrap` — `calendar_ryf_wrap_time`: an in-window query is
!!     unchanged; one full period later wraps back to the same value; several
!!     periods and a negative offset land in `[ryf_start_t, ryf_start_t + period)`.
!!   * `calendar_clim365_map` -- `calendar_clim365_time`, the month-anchored map of a model time onto a 365-day
!!     climatological year: 1 March is day 59.0 in leap and non-leap years alike (also 1900 and 2100, which are not
!!     leap years, and 2000, which is), 29 February lies inside the February-March bracket, the 31 December ->
!!     1 January seam, a mid-month value exact, a non-leap year is the identity bitwise, and over a whole leap
!!     year the map is monotone inside [0, 365 d).
!!   * `model_clock_multi_year`: five years of `t = t + dt` at 450 s land on the exact time and date.
module test_rdb_calendar
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use rdb_constants, only: wp
   use rdb_sim_clock, only: sim_clock_t
   use rdb_calendar, only: date_t, gregorian_day_number, day_number_to_date, &
                           date_to_seconds_since, seconds_to_date, &
                           parse_date, parse_time_units, &
                           calendar_name_is_implemented, calendar_ryf_wrap_time, calendar_ryf_start_slip, &
                           calendar_clim365_time, CLIM365_YEAR_SECONDS
   implicit none
   private

   public :: collect_rdb_calendar_tests

contains

   subroutine collect_rdb_calendar_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("calendar_day_roundtrip", test_day_roundtrip), &
                  new_unittest("calendar_parse_date", test_parse_date), &
                  new_unittest("calendar_parse_time_units", test_parse_time_units), &
                  new_unittest("calendar_seconds_date_roundtrip", test_seconds_date_roundtrip), &
                  new_unittest("calendar_name_implemented", test_name_implemented), &
                  new_unittest("calendar_ryf_wrap", test_ryf_wrap), &
                  new_unittest("calendar_ryf_start_slip", test_ryf_start_slip), &
                  new_unittest("calendar_clim365_map", test_clim365_map), &
                  new_unittest("model_clock_multi_year", test_clock_multi_year) &
                  ]
   end subroutine collect_rdb_calendar_tests

   subroutine test_day_roundtrip(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NCASE = 4
      integer :: y0(NCASE), m0(NCASE), d0(NCASE)
      integer :: y, m, d, k

      ! 1958-01-01 (JRA55-do IAF epoch), 2000-02-29 (leap day), 1900-03-01
      ! (the Gregorian century rule: 1900 is NOT a leap year, so this is
      ! day 60 of 1900, not day 61), 2024-01-01 (a recent leap year's
      ! start).
      y0 = [1958, 2000, 1900, 2024]
      m0 = [1, 2, 3, 1]
      d0 = [1, 29, 1, 1]

      do k = 1, NCASE
         call day_number_to_date(gregorian_day_number(y0(k), m0(k), d0(k)), y, m, d)
         call check(error, y == y0(k), "day roundtrip: year mismatch")
         if (allocated(error)) return
         call check(error, m == m0(k), "day roundtrip: month mismatch")
         if (allocated(error)) return
         call check(error, d == d0(k), "day roundtrip: day mismatch")
         if (allocated(error)) return
      end do

      ! Century rule, checked directly: 1900-03-01 is day number
      ! 1900-01-01 + 59 (31 Jan + 28 Feb, NOT 29 — 1900 is not a leap
      ! year under the proleptic-Gregorian rule this tree implements).
      call check(error, gregorian_day_number(1900, 3, 1) - gregorian_day_number(1900, 1, 1) == 59, &
                 "century rule: 1900 must not be treated as a leap year")
      if (allocated(error)) return

      ! 2000 IS a leap year (divisible by 400): Feb has 29 days.
      call check(error, gregorian_day_number(2000, 3, 1) - gregorian_day_number(2000, 1, 1) == 60, &
                 "2000 must be treated as a leap year (divisible by 400)")
      if (allocated(error)) return
   end subroutine test_day_roundtrip

   subroutine test_parse_date(error)
      type(error_type), allocatable, intent(out) :: error
      type(date_t) :: date
      logical :: ok

      call parse_date("1958-01-01", date, ok)
      call check(error, ok, "parse_date: plain date should parse")
      if (allocated(error)) return
      call check(error, date%y == 1958 .and. date%m == 1 .and. date%d == 1, &
                 "parse_date: plain date fields wrong")
      if (allocated(error)) return

      call parse_date("1990-05-01 12:30:45", date, ok)
      call check(error, ok, "parse_date: date+time should parse")
      if (allocated(error)) return
      call check(error, date%y == 1990 .and. date%m == 5 .and. date%d == 1 .and. &
                 date%h == 12 .and. date%mi == 30 .and. abs(date%s - 45.0_wp) < 1.0e-10_wp, &
                 "parse_date: date+time fields wrong")
      if (allocated(error)) return

      call parse_date("not-a-date", date, ok)
      call check(error,.not. ok, "parse_date: malformed date must report ok=false")
      if (allocated(error)) return

      call parse_date("", date, ok)
      call check(error,.not. ok, "parse_date: empty string must report ok=false")
      if (allocated(error)) return

      ! Impossible days must be refused, not rolled into the next month.
      call parse_date("2023-02-29", date, ok)
      call check(error,.not. ok, "parse_date: 2023-02-29 (not a leap year) must be refused")
      if (allocated(error)) return
      call parse_date("2024-04-31", date, ok)
      call check(error,.not. ok, "parse_date: 2024-04-31 (April has 30 days) must be refused")
      if (allocated(error)) return
      call parse_date("1900-02-29", date, ok)
      call check(error,.not. ok, "parse_date: 1900-02-29 (century, not /400) must be refused")
      if (allocated(error)) return
      call parse_date("2024-02-29", date, ok)
      call check(error, ok, "parse_date: 2024-02-29 (leap year) must be accepted")
      if (allocated(error)) return
      call parse_date("2000-02-29", date, ok)
      call check(error, ok, "parse_date: 2000-02-29 (divisible by 400) must be accepted")
      if (allocated(error)) return
   end subroutine test_parse_date

   subroutine test_parse_time_units(error)
      type(error_type), allocatable, intent(out) :: error
      type(date_t) :: epoch
      real(dp) :: scale
      logical :: ok

      call parse_time_units("days since 1958-01-01 00:00:00", scale, epoch, ok)
      call check(error, ok, "parse_time_units: 'days since ...' should parse")
      if (allocated(error)) return
      call check(error, abs(scale - 86400.0_wp) < 1.0e-10_wp, "parse_time_units: day scale wrong")
      if (allocated(error)) return
      call check(error, epoch%y == 1958 .and. epoch%m == 1 .and. epoch%d == 1, &
                 "parse_time_units: epoch date wrong")
      if (allocated(error)) return

      call parse_time_units("hours since 1900-01-01", scale, epoch, ok)
      call check(error, ok, "parse_time_units: 'hours since ...' (no time-of-day) should parse")
      if (allocated(error)) return
      call check(error, abs(scale - 3600.0_wp) < 1.0e-10_wp, "parse_time_units: hour scale wrong")
      if (allocated(error)) return

      ! JRA55-do under gfortran: the units attribute carries a trailing NUL.
      call parse_time_units("days since 1900-01-01 00:00:00"//achar(0), scale, epoch, ok)
      call check(error, ok, "parse_time_units: trailing NUL must be tolerated")
      if (allocated(error)) return
      call check(error, epoch%y == 1900 .and. epoch%m == 1 .and. epoch%d == 1 .and. &
                 epoch%h == 0 .and. abs(scale - 86400.0_wp) < 1.0e-10_wp, &
                 "parse_time_units: NUL-terminated units parsed to the wrong epoch/scale")
      if (allocated(error)) return
      call parse_time_units("hours since 1958-01-01 06:00:00"//achar(0)//achar(0)//" ", &
                            scale, epoch, ok)
      call check(error, ok .and. epoch%h == 6 .and. abs(scale - 3600.0_wp) < 1.0e-10_wp, &
                 "parse_time_units: several trailing NULs/blanks must be tolerated")
      if (allocated(error)) return

      call parse_time_units("furlongs since 1900-01-01", scale, epoch, ok)
      call check(error,.not. ok, "parse_time_units: unrecognised unit must report ok=false")
      if (allocated(error)) return

      call parse_time_units("days 1958-01-01", scale, epoch, ok)
      call check(error,.not. ok, "parse_time_units: missing 'since' must report ok=false")
      if (allocated(error)) return
   end subroutine test_parse_time_units

   subroutine test_seconds_date_roundtrip(error)
      type(error_type), allocatable, intent(out) :: error
      type(date_t) :: epoch, mid_date, date_out
      real(wp) :: t_out
      real(dp) :: t
      integer :: k
      real(wp) :: offsets(5)
      logical :: ok_discard

      epoch%y = 1958; epoch%m = 1; epoch%d = 1; epoch%h = 0; epoch%mi = 0; epoch%s = 0.0_wp

      ! Spans the ~67-year JRA55-do IAF record (1958..2024), incl. a
      ! negative offset (before the epoch).
      offsets = [-86400.0_wp, 0.0_wp, 12345.5_wp, 365.0_wp*86400.0_wp, &
                 67.0_wp*365.25_wp*86400.0_wp]

      do k = 1, size(offsets)
         t = offsets(k)
         call seconds_to_date(t, epoch, mid_date)
         t_out = date_to_seconds_since(mid_date, epoch)
         call check(error, abs(t_out - t) < 1.0e-6_wp, "seconds<->date roundtrip not exact")
         if (allocated(error)) return
      end do

      ! Date -> seconds -> date roundtrip, anchored on a date far from
      ! the epoch (exercises the day-number inverse on a large JDN).
      call parse_date("2024-01-01 06:00:00", mid_date, ok_discard)
      t = date_to_seconds_since(mid_date, epoch)
      call seconds_to_date(t, epoch, date_out)
      call check(error, date_out%y == 2024 .and. date_out%m == 1 .and. date_out%d == 1 .and. &
                 date_out%h == 6, "date->seconds->date roundtrip wrong")
      if (allocated(error)) return
   end subroutine test_seconds_date_roundtrip

   subroutine test_name_implemented(error)
      type(error_type), allocatable, intent(out) :: error

      call check(error, calendar_name_is_implemented("gregorian"), "gregorian must be implemented")
      if (allocated(error)) return
      call check(error, calendar_name_is_implemented("STANDARD"), "standard (any case) must be implemented")
      if (allocated(error)) return
      call check(error, calendar_name_is_implemented("proleptic_gregorian"), &
                 "proleptic_gregorian must be implemented")
      if (allocated(error)) return
      call check(error,.not. calendar_name_is_implemented("noleap"), &
                 "noleap must NOT be implemented (different day-count rule)")
      if (allocated(error)) return
      call check(error,.not. calendar_name_is_implemented("360_day"), &
                 "360_day must NOT be implemented (different day-count rule)")
      if (allocated(error)) return
   end subroutine test_name_implemented

   subroutine test_ryf_wrap(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: RYF_START = 1000.0_dp, PERIOD = 400.0_dp*86400.0_dp
      real(dp) :: t_in, t_wrapped

      ! Inside the window: unchanged.
      t_in = RYF_START + 50.0_wp*86400.0_wp
      call calendar_ryf_wrap_time(t_in, RYF_START, PERIOD, t_wrapped)
      call check(error, abs(t_wrapped - t_in) < 1.0e-9_wp, "ryf_wrap: in-window query must be unchanged")
      if (allocated(error)) return

      ! Exactly one period later -> wraps back to the same in-window value.
      call calendar_ryf_wrap_time(real(t_in + PERIOD, dp), RYF_START, PERIOD, t_wrapped)
      call check(error, abs(t_wrapped - t_in) < 1.0e-6_wp, &
                 "ryf_wrap: one period later must wrap to the same value")
      if (allocated(error)) return

      ! Several periods later, and a negative multiple-of-period offset,
      ! both land in [RYF_START, RYF_START + PERIOD).
      call calendar_ryf_wrap_time(real(t_in + 7.0_wp*PERIOD, dp), RYF_START, PERIOD, t_wrapped)
      call check(error, abs(t_wrapped - t_in) < 1.0e-6_wp, "ryf_wrap: 7 periods later must wrap identically")
      if (allocated(error)) return
      call check(error, t_wrapped >= RYF_START .and. t_wrapped < RYF_START + PERIOD, &
                 "ryf_wrap: result must land inside the window")
      if (allocated(error)) return

      call calendar_ryf_wrap_time(real(t_in - 3.0_wp*PERIOD, dp), RYF_START, PERIOD, t_wrapped)
      call check(error, abs(t_wrapped - t_in) < 1.0e-6_wp, &
                 "ryf_wrap: negative multiple-of-period offset must wrap identically")
      if (allocated(error)) return
   end subroutine test_ryf_wrap

   subroutine test_ryf_start_slip(error)
      !! Eight leap days lie between 1958 and 1991: the forcing starts on 24 December. The same year,
      !! or a window that starts in the previous May, gives no slip.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: YEAR = 365.0_dp*86400.0_dp
      type(date_t) :: epoch, ryf, forcing
      integer :: slip

      epoch = mk_date(1958, 1, 1, 0, 0, 0.0_wp)
      ryf = mk_date(1991, 1, 1, 0, 0, 0.0_wp)
      call calendar_ryf_start_slip(epoch, date_to_seconds_since(ryf, epoch), YEAR, forcing, slip)
      call check(error, slip == -8 .and. forcing%m == 12 .and. forcing%d == 24, "1958 against 1991: 8 days behind")
      if (allocated(error)) return

      ! The other way round the leap days put the forcing ahead.
      call calendar_ryf_start_slip(ryf, date_to_seconds_since(epoch, ryf), YEAR, forcing, slip)
      call check(error, slip == 8 .and. forcing%m == 1 .and. forcing%d == 9, "1991 against 1958: 8 days ahead")
      if (allocated(error)) return

      call calendar_ryf_start_slip(epoch, 0.0_dp, YEAR, forcing, slip)
      call check(error, slip == 0 .and. forcing%y == 1958, "the same date must not slip")
      if (allocated(error)) return

      epoch = mk_date(1991, 1, 1, 0, 0, 0.0_wp)
      ryf = mk_date(1990, 5, 1, 0, 0, 0.0_wp)
      call calendar_ryf_start_slip(epoch, date_to_seconds_since(ryf, epoch), YEAR, forcing, slip)
      call check(error, slip == 0 .and. forcing%y == 1991, "a May 1990 window reaches January 1991 in step")
   end subroutine test_ryf_start_slip

   function mk_date(y, m, d, h, mi, s) result(dt)
      !! A `date_t` by component assignment (no structure constructor: the derived type carries default initialisers).
      integer, intent(in) :: y, m, d, h, mi
      real(wp), intent(in) :: s
      type(date_t) :: dt

      dt%y = y
      dt%m = m
      dt%d = d
      dt%h = h
      dt%mi = mi
      dt%s = s
   end function mk_date

   function clim_at(y0, y, m, d, h, mi) result(tc)
      !! The 365-day climatology time of the date `y-m-d h:mi` for a model clock that starts on 1 January `y0`.
      integer, intent(in) :: y0, y, m, d, h, mi
      real(dp) :: tc
      type(date_t) :: epoch, dt
      real(dp) :: t

      epoch = mk_date(y0, 1, 1, 0, 0, 0.0_wp)
      dt = mk_date(y, m, d, h, mi, 0.0_wp)
      t = date_to_seconds_since(dt, epoch)
      call calendar_clim365_time(t, epoch, tc)
   end function clim_at

   subroutine test_clim365_map(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: DAY = 86400.0_wp
      real(wp) :: prev, t_hi
      real(dp) :: tc, t
      type(date_t) :: epoch
      integer :: k, ys(5), n
      logical :: mono, in_range, ident

      ! 1 March 00:00 is day 59.0 in EVERY year: 2000 (leap), 2001, 1900 and 2100 (centuries, not leap), 2024 (leap).
      ys = [2000, 2001, 1900, 2100, 2024]
      do k = 1, 5
         call check(error, clim_at(ys(k), ys(k), 3, 1, 0, 0) == 59.0_wp*DAY, "1 March is day 59.0 of the climatology")
         if (allocated(error)) return
      end do
      ! The same date from two different clock starts (a restart-style epoch a year earlier): identical.
      call check(error, clim_at(1999, 2000, 3, 1, 0, 0) == clim_at(2000, 2000, 3, 1, 0, 0), &
                 "1 March maps the same whatever the clock start")
      if (allocated(error)) return
      ! 1 February 00:00 is day 31.0, the last minute of February (leap) is just under 59 d.
      call check(error, clim_at(2000, 2000, 2, 1, 0, 0) == 31.0_wp*DAY, "1 February is day 31.0")
      if (allocated(error)) return
      tc = clim_at(2000, 2000, 2, 29, 23, 59)
      call check(error, tc > 58.9_wp*DAY .and. tc < 59.0_wp*DAY, "the last minute of 29 February stays in February")
      if (allocated(error)) return
      ! 29 February 12:00: 28.5 days into a 29-day month, stretched onto 28 days.
      tc = clim_at(2000, 2000, 2, 29, 12, 0)
      call check(error, abs(tc - (31.0_dp + 28.5_dp*28.0_dp/29.0_dp)*real(DAY, dp)) <= 1.0e-6_dp, &
                 "29 February 12:00 sits 28.5 * 28/29 days into February")
      if (allocated(error)) return
      ! mid-month: 16 June 00:00 -> 151 + 15 days; 15 June 12:00 -> 151 + 14.5; the middle of a leap February
      ! (14.5 of 29 days) is the middle of the 28-day one: day 31 + 14.
      call check(error, clim_at(2001, 2001, 6, 16, 0, 0) == 166.0_wp*DAY, "16 June is day 166.0")
      if (allocated(error)) return
      call check(error, clim_at(2001, 2001, 6, 15, 12, 0) == 165.5_wp*DAY, "15 June 12:00 is day 165.5")
      if (allocated(error)) return
      call check(error, abs(clim_at(2000, 2000, 2, 15, 12, 0) - 45.0_wp*DAY) <= 1.0e-6_wp, &
                 "the middle of a leap February is the middle of the 28-day one (day 45)")
      if (allocated(error)) return
      ! The year seam: the last minute of 31 December is just under 365 d, 1 January of the next year is 0.
      tc = clim_at(2000, 2000, 12, 31, 23, 59)
      call check(error, tc > 364.99_wp*DAY .and. tc < CLIM365_YEAR_SECONDS, "31 December 23:59 is just under 365 d")
      if (allocated(error)) return
      call check(error, clim_at(2000, 2001, 1, 1, 0, 0) == 0.0_wp, "1 January of the next year is 0")
      if (allocated(error)) return
      ! A non-leap year is the identity (every month maps with the ratio 1), bitwise.
      epoch = mk_date(2001, 1, 1, 0, 0, 0.0_wp)
      ident = .true.
      do k = 0, 365*24 - 1
         t = real(k, wp)*3600.0_wp
         call calendar_clim365_time(t, epoch, tc)
         if (tc /= t) ident = .false.
      end do
      call check(error, ident, "a non-leap year maps onto itself bitwise")
      if (allocated(error)) return
      ! Over a leap year (hourly): in [0, 365 d), non-decreasing, the last hour is at the end of the 365-day year.
      epoch = mk_date(2000, 1, 1, 0, 0, 0.0_wp)
      prev = -1.0_wp
      mono = .true.
      in_range = .true.
      n = 366*24
      do k = 0, n - 1
         t = real(k, wp)*3600.0_wp
         call calendar_clim365_time(t, epoch, tc)
         if (tc < prev) mono = .false.
         if (tc < 0.0_wp .or. tc >= CLIM365_YEAR_SECONDS) in_range = .false.
         prev = tc
      end do
      t_hi = prev
      call check(error, mono .and. in_range, "a leap year maps monotonically inside [0, 365 d)")
      if (allocated(error)) return
      call check(error, t_hi > 364.9_wp*DAY, "the last hour of the leap year is at the end of the 365-day year")
   end subroutine test_clim365_map

   subroutine test_clock_multi_year(error)
      !! The model clock adds the step to a growing time. In single precision a 450 s step is lost
      !! to rounding within two years (6 days behind after five), so the clock is double precision.
      type(error_type), allocatable, intent(out) :: error
      type(sim_clock_t) :: clock
      type(date_t) :: now
      integer, parameter :: NSTEP = 1826*192   ! 2001-01-01 to 2006-01-01, one leap day
      integer :: k

      clock%dt = 450.0_wp
      do k = 1, NSTEP
         clock%t = clock%t + clock%dt
      end do
      call check(error, clock%t == 450.0_dp*real(NSTEP, dp), "five years of 450 s steps must add up exactly")
      if (allocated(error)) return
      call seconds_to_date(clock%t, date_t(2001, 1, 1, 0, 0, 0.0_dp), now)
      call check(error, now%y == 2006 .and. now%m == 1 .and. now%d == 1 .and. now%h == 0, &
                 "five years from 2001-01-01 must be 2006-01-01")
   end subroutine test_clock_multi_year

end module test_rdb_calendar
