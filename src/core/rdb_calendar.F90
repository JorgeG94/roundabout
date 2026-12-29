!! Proleptic-Gregorian calendar arithmetic (date<->seconds-since-epoch,
!! CF time-units parsing, repeat-year date-arithmetic wrap).
module rdb_calendar
   !! Pure calendar primitives shared by the astronomical-tide generator
   !! (`rdb_ocean_tide_astro`, which re-exports `gregorian_day_number`/`days_since_1900`) and
   !! the absolute-date / multi-file time axis of the data-input reader
   !! (`rdb_ocean_data_input`).
   !!
   !! Proleptic Gregorian only: the CF `calendar` values "gregorian"/"standard" and
   !! "proleptic_gregorian" map onto ONE day-count rule, `gregorian_day_number`'s.
   !! `noleap`/`360_day` use a different day count and fail loud
   !! (`calendar_name_is_implemented`), never silently alias here.
   !!
   !! References: Fliegel & Van Flandern (1968), Comm. ACM 11(10) (the
   !! Julian-day-number <-> (y,m,d) algorithm, both directions); CF
   !! Conventions §4.4 (the "<unit> since <reference-date>" time-units
   !! syntax parsed by `parse_time_units`).
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_ascii, only: to_lower
   use rdb_constants, only: wp
   implicit none
   private

   public :: date_t
   public :: gregorian_day_number, day_number_to_date, days_since_1900
   public :: date_to_seconds_since, seconds_to_date
   public :: next_month_start, date_to_string
   public :: parse_date, parse_time_units
   public :: calendar_name_is_implemented
   public :: calendar_ryf_wrap_time, calendar_ryf_start_slip
   public :: calendar_clim365_time, calendar_noleap_clim365_time, CLIM365_YEAR_SECONDS

   real(wp), parameter :: SEC_PER_DAY = 86400.0_wp
      !! Seconds per day (s day-1), for the climatology maps.
   real(wp), parameter :: SEC_PER_HOUR = 3600.0_wp
      !! Seconds per hour (s h-1).
   real(wp), parameter :: SEC_PER_MIN = 60.0_wp
      !! Seconds per minute (s min-1).
   real(wp), parameter :: CLIM365_YEAR_SECONDS = 365.0_wp*SEC_PER_DAY
      !! Length of the climatological year `calendar_clim365_time` maps onto (a 365-day, no-leap year, s).

   integer, parameter :: N_MONTHS = 12
   integer, parameter :: MDAYS_365(N_MONTHS) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
      !! Month lengths of the 365-day (no-leap) year; the one table `days_in_month` and the climatology maps share.

   type :: date_t
      !! Proleptic-Gregorian calendar timestamp. `s` carries fractional
      !! seconds so a CF "seconds since ..." axis round-trips exactly.
      integer :: y = 1970, m = 1, d = 1, h = 0, mi = 0
      real(wp) :: s = 0.0_wp
   end type date_t

contains

   pure function gregorian_day_number(y, m, d) result(jdn)
      !! Proleptic-Gregorian Julian Day Number (integer, at 00:00 UT).
      !! Fliegel & Van Flandern algorithm.
      integer, intent(in) :: y, m, d
      integer(int64) :: jdn
      integer(int64) :: a, yy, mm
      a = int((14 - m)/12, int64)
      yy = int(y, int64) + 4800_int64 - a
      mm = int(m, int64) + 12_int64*a - 3_int64
      jdn = int(d, int64) + (153_int64*mm + 2_int64)/5_int64 + 365_int64*yy &
            + yy/4_int64 - yy/100_int64 + yy/400_int64 - 32045_int64
   end function gregorian_day_number

   pure subroutine day_number_to_date(jdn, y, m, d)
      !! Inverse of `gregorian_day_number` (Fliegel & Van Flandern's integer-arithmetic
      !! inverse); used by `seconds_to_date`.
      integer(int64), intent(in) :: jdn
      integer, intent(out) :: y, m, d
      integer(int64) :: l, n, i, j, k
      l = jdn + 68569_int64
      n = (4_int64*l)/146097_int64
      l = l - (146097_int64*n + 3_int64)/4_int64
      i = (4000_int64*(l + 1_int64))/1461001_int64
      l = l - (1461_int64*i)/4_int64 + 31_int64
      j = (80_int64*l)/2447_int64
      d = int(l - (2447_int64*j)/80_int64)
      k = j/11_int64
      m = int(j + 2_int64 - 12_int64*k)
      y = int(100_int64*(n - 49_int64) + i + k)
   end subroutine day_number_to_date

   pure function days_since_1900(y, m, d) result(dnum)
      !! Days since the astronomical origin 1900-01-01 00:00 UT.
      integer, intent(in) :: y, m, d
      real(wp) :: dnum
      dnum = real(gregorian_day_number(y, m, d) &
                  - gregorian_day_number(1900, 1, 1), wp)
   end function days_since_1900

   pure function date_to_seconds_since(date, epoch) result(t)
      !! Seconds from `epoch` to `date` (negative if `date` precedes
      !! `epoch`). Pure calendar-day arithmetic -- no leap seconds,
      !! matching every CF/UDUNITS clock this tree reads.
      type(date_t), intent(in) :: date, epoch
      real(wp) :: t
      integer(int64) :: ddiff
      ddiff = gregorian_day_number(date%y, date%m, date%d) &
              - gregorian_day_number(epoch%y, epoch%m, epoch%d)
      t = real(ddiff, wp)*86400.0_wp &
          + real(date%h - epoch%h, wp)*3600.0_wp &
          + real(date%mi - epoch%mi, wp)*60.0_wp &
          + (date%s - epoch%s)
   end function date_to_seconds_since

   pure subroutine seconds_to_date(t, epoch, date)
      !! Inverse of `date_to_seconds_since`: `epoch + t` seconds -> date.
      real(wp), intent(in) :: t
      type(date_t), intent(in) :: epoch
      type(date_t), intent(out) :: date
      integer(int64) :: epoch_jdn, day_offset, jdn
      real(wp) :: epoch_sec_of_day, total_sec, sec_of_day

      epoch_jdn = gregorian_day_number(epoch%y, epoch%m, epoch%d)
      epoch_sec_of_day = real(epoch%h, wp)*3600.0_wp + real(epoch%mi, wp)*60.0_wp + epoch%s
      total_sec = epoch_sec_of_day + t
      day_offset = int(floor(total_sec/86400.0_wp), int64)
      sec_of_day = total_sec - real(day_offset, wp)*86400.0_wp
      ! A total a round-off below midnight leaves exactly 86400 s: that is the next day.
      if (sec_of_day >= 86400.0_wp) then
         day_offset = day_offset + 1_int64
         sec_of_day = 0.0_wp
      end if
      jdn = epoch_jdn + day_offset

      call day_number_to_date(jdn, date%y, date%m, date%d)
      date%h = int(sec_of_day/3600.0_wp)
      date%mi = int((sec_of_day - real(date%h, wp)*3600.0_wp)/60.0_wp)
      date%s = sec_of_day - real(date%h, wp)*3600.0_wp - real(date%mi, wp)*60.0_wp
   end subroutine seconds_to_date

   pure function next_month_start(t, epoch) result(t_next)
      !! Seconds from `epoch` to the first calendar-month boundary (day 1, 00:00:00) strictly after `t`.
      real(wp), intent(in) :: t
      type(date_t), intent(in) :: epoch
      real(wp) :: t_next
      type(date_t) :: now, first

      call seconds_to_date(t, epoch, now)
      first%y = now%y + now%m/N_MONTHS
      first%m = mod(now%m, N_MONTHS) + 1
      first%d = 1
      t_next = date_to_seconds_since(first, epoch)
   end function next_month_start

   pure function date_to_string(date) result(str)
      !! "YYYY-MM-DD hh:mm:ss" (whole seconds, the fraction is dropped).
      type(date_t), intent(in) :: date
      character(len=19) :: str
      write (str, "(I4.4,A,I2.2,A,I2.2,A,I2.2,A,I2.2,A,I2.2)") &
         date%y, "-", date%m, "-", date%d, " ", date%h, ":", date%mi, ":", int(date%s)
   end function date_to_string

   pure subroutine parse_date(str, date, ok)
      !! Parse "YYYY-MM-DD" or "YYYY-MM-DD hh:mm:ss[.sss]" (CF reference-date
      !! syntax), the time optionally followed by a zone that means UTC ("UTC",
      !! "GMT", "Z", "+00:00"). Every other zone is refused: the model clock has
      !! none, so an offset would be lost. `ok = .false.` on any malformed field;
      !! `date` is left at the `date_t` default (1970-01-01 00:00:00) in that case.
      character(len=*), intent(in) :: str
      type(date_t), intent(out) :: date
      logical, intent(out) :: ok
      character(len=:), allocatable :: t, time_part
      type(date_t) :: got
      integer :: p1, p2, psp

      date%y = 1970
      date%m = 1
      date%d = 1
      date%h = 0
      date%mi = 0
      date%s = 0.0_wp
      got = date
      ok = .false.
      t = trim(adjustl(str))
      if (len(t) == 0) return

      psp = index(t, " ")
      if (psp > 0) then
         time_part = trim(adjustl(t(psp + 1:)))
         t = t(1:psp - 1)
      else
         time_part = ""
      end if

      p1 = index(t, "-")
      if (p1 <= 1) return
      p2 = index(t(p1 + 1:), "-")
      if (p2 <= 1) return
      p2 = p1 + p2
      call parse_digits(t(1:p1 - 1), got%y, ok)
      if (ok) call parse_digits(t(p1 + 1:p2 - 1), got%m, ok)
      if (ok) call parse_digits(t(p2 + 1:), got%d, ok)
      if (ok) ok = got%m >= 1 .and. got%m <= 12
      if (ok) ok = got%d >= 1 .and. got%d <= days_in_month(got%y, got%m)

      if (ok .and. len(time_part) > 0) then
         psp = index(time_part, " ")
         if (psp > 0) then
            ok = zone_is_utc(trim(adjustl(time_part(psp + 1:))))
            time_part = time_part(1:psp - 1)
         end if
         if (ok) call parse_time_of_day(time_part, got%h, got%mi, got%s, ok)
      end if
      if (ok) date = got
   end subroutine parse_date

   pure subroutine parse_digits(str, val, ok)
      !! Read an unsigned integer of 1 to 9 digits and nothing else. A
      !! list-directed read alone would also take "2*3", "5,9" and ",".
      character(len=*), intent(in) :: str
      integer, intent(out) :: val
      logical, intent(out) :: ok
      integer :: ios
      character(len=256) :: emsg
      val = 0
      ok = len(str) >= 1 .and. len(str) <= 9 .and. verify(str, "0123456789") == 0
      if (.not. ok) return
      read (str, *, iostat=ios, iomsg=emsg) val
      ok = ios == 0
   end subroutine parse_digits

   pure logical function zone_is_utc(zone) result(utc)
      !! `.true.` for a zone that shifts nothing: a UTC name or a zero offset.
      character(len=*), intent(in) :: zone
      select case (to_lower(zone))
      case ("utc", "gmt", "z")
         utc = .true.
      case default
         utc = verify(zone, "+-0:") == 0 .and. index(zone, "0") > 0
      end select
   end function zone_is_utc

   pure integer function days_in_month(y, m) result(nd)
      !! Days in month `m` of proleptic-Gregorian year `y` (leap year:
      !! divisible by 4, except centuries not divisible by 400), so
      !! `parse_date` refuses impossible dates such as 2023-02-29 or
      !! 2024-04-31 instead of rolling them into the next month.
      integer, intent(in) :: y, m
      nd = MDAYS_365(m)
      if (m == 2) then
         if ((mod(y, 4) == 0 .and. mod(y, 100) /= 0) .or. mod(y, 400) == 0) nd = 29
      end if
   end function days_in_month

   pure subroutine parse_time_of_day(str, h, mi, s, ok)
      !! "hh:mm:ss[.sss]" -> (h, mi, s). Helper for `parse_date`.
      character(len=*), intent(in) :: str
      integer, intent(out) :: h, mi
      real(wp), intent(out) :: s
      logical, intent(out) :: ok
      integer :: p1, p2, ios
      character(len=256) :: emsg
      h = 0
      mi = 0
      s = 0.0_wp
      ok = .false.
      p1 = index(str, ":")
      if (p1 <= 1) return
      p2 = index(str(p1 + 1:), ":")
      if (p2 <= 1) return
      p2 = p1 + p2
      call parse_digits(str(1:p1 - 1), h, ok)
      if (ok) call parse_digits(str(p1 + 1:p2 - 1), mi, ok)
      if (.not. ok) return
      ok = .false.
      if (verify(str(p2 + 1:), "0123456789.") > 0 .or. scan(str(p2 + 1:), "0123456789") == 0) return
      read (str(p2 + 1:), *, iostat=ios, iomsg=emsg) s
      if (ios /= 0) return
      if (h > 23 .or. mi > 59 .or. s >= 60.0_wp) return
      ok = .true.
   end subroutine parse_time_of_day

   pure subroutine parse_time_units(units, scale, epoch, ok)
      !! CF `units` attribute ("<second|minute|hour|day>[s] since
      !! <reference-date>") -> the SI-second multiplier for the raw file
      !! axis + the reference date as a `date_t`. `ok = .false.` on an
      !! unrecognised leading unit word, a missing " since ", or an
      !! unparsable reference date; `scale = 1`, `epoch` left at its
      !! 1970-01-01 default in that case.
      character(len=*), intent(in) :: units
      real(wp), intent(out) :: scale
      type(date_t), intent(out) :: epoch
      logical, intent(out) :: ok
      character(len=:), allocatable :: s, u
      integer :: p, n

      scale = 1.0_wp
      epoch%y = 1970
      epoch%m = 1
      epoch%d = 1
      epoch%h = 0
      epoch%mi = 0
      epoch%s = 0.0_wp
      ok = .true.

      ! A text attribute read through the C library can carry a trailing NUL
      ! (JRA55-do: 'days since 1900-01-01 00:00:00' + char(0)); `trim` removes
      ! blanks only, so strip every trailing control character / blank here.
      n = len_trim(units)
      do while (n > 0)
         if (units(n:n) > " ") exit
         n = n - 1
      end do
      s = trim(adjustl(units(1:n)))
      u = to_lower(s)
      if (index(u, "second") == 1 .or. index(u, "sec") == 1) then
         scale = 1.0_wp
      else if (index(u, "minute") == 1 .or. index(u, "min") == 1) then
         scale = 60.0_wp
      else if (index(u, "hour") == 1) then
         scale = 3600.0_wp
      else if (index(u, "day") == 1) then
         scale = 86400.0_wp
      else
         ok = .false.
         return
      end if

      p = index(u, " since ")
      if (p <= 0) then
         ok = .false.
         return
      end if
      call parse_date(trim(adjustl(s(p + 7:))), epoch, ok)
   end subroutine parse_time_units

   pure logical function calendar_name_is_implemented(tag) result(ok)
      !! `.true.` iff `tag` (case-insensitive) names the one calendar
      !! this tree implements -- proleptic Gregorian, under any of its
      !! three CF spellings. `noleap`/`360_day` are a different
      !! day-count rule and must fail loud, never silently alias here.
      character(len=*), intent(in) :: tag
      select case (to_lower(trim(tag)))
      case ("gregorian", "standard", "proleptic_gregorian")
         ok = .true.
      case default
         ok = .false.
      end select
   end function calendar_name_is_implemented

   pure subroutine calendar_ryf_wrap_time(t_query, ryf_start_t, period_seconds, t_wrapped)
      !! Repeat-year-forcing date arithmetic: fold an absolute query time `t_query` (seconds
      !! since the model epoch) into the window `[ryf_start_t, ryf_start_t + period_seconds)`.
      !! `ryf_start_t` comes from `date_to_seconds_since` on the RYF start date. The cyclic
      !! bracket search across the seam between the last and first record is the reader's job
      !! (`rdb_ocean_data_input`), not this helper's.
      real(wp), intent(in) :: t_query, ryf_start_t, period_seconds
      real(wp), intent(out) :: t_wrapped
      t_wrapped = ryf_start_t + modulo(t_query - ryf_start_t, period_seconds)
   end subroutine calendar_ryf_wrap_time

   pure subroutine calendar_ryf_start_slip(epoch, ryf_start_t, period_seconds, forcing_date, slip_days)
      !! The forcing date a repeat-year run reads at time 0, and how many days of the year it is ahead of
      !! `epoch` (negative: behind). The wrap counts whole periods, so with a 365-day period every leap day
      !! between `epoch` and the RYF start shifts the forcing by one day.
      type(date_t), intent(in) :: epoch
      real(wp), intent(in) :: ryf_start_t, period_seconds
      type(date_t), intent(out) :: forcing_date
      integer, intent(out) :: slip_days
         !! In [-182, 182], counted in a 365-day year.
      real(wp) :: t_forcing

      call calendar_ryf_wrap_time(0.0_wp, ryf_start_t, period_seconds, t_forcing)
      call seconds_to_date(t_forcing, epoch, forcing_date)
      slip_days = sum(MDAYS_365(1:forcing_date%m - 1)) + forcing_date%d &
                  - sum(MDAYS_365(1:epoch%m - 1)) - epoch%d
      slip_days = modulo(slip_days + 182, 365) - 182
   end subroutine calendar_ryf_start_slip

   pure subroutine calendar_clim365_time(t, epoch, t_clim)
      !! Map a model time `t` (seconds since `epoch`, a proleptic-Gregorian date) onto the axis of a climatological
      !! 365-day year, month by month: `t_clim = start365(m) + secs_into_month * len365(m) / len_model(m)`, with `m`
      !! the calendar month `t` falls in, `start365(m)` the seconds from 1 January to the start of month `m` in a
      !! 365-day year, `len365(m)` the length of month `m` in it, and `len_model(m)` its length in the model's year.
      !! The two lengths agree in every month but February of a leap year, so only that month is stretched (29 days
      !! onto 28): 1 March 00:00 is day 59.0 of the climatology in EVERY year, and a monthly climatology stamped at
      !! mid-month keeps its months aligned with the calendar across leap years. The result lies in
      !! `[0, CLIM365_YEAR_SECONDS)`, and the cyclic bracket search of the data-input reader (period
      !! `CLIM365_YEAR_SECONDS`) takes it from there. Months other than a leap February map exactly (the ratio is 1).
      real(wp), intent(in) :: t
      type(date_t), intent(in) :: epoch
      real(wp), intent(out) :: t_clim
      type(date_t) :: dt
      integer :: m, start_days
      real(wp) :: into, len_model, len365

      call seconds_to_date(t, epoch, dt)
      m = dt%m
      start_days = sum(MDAYS_365(1:m - 1))
      into = real(dt%d - 1, wp)*SEC_PER_DAY + real(dt%h, wp)*SEC_PER_HOUR + real(dt%mi, wp)*SEC_PER_MIN + dt%s
      len_model = real(days_in_month(dt%y, m), wp)*SEC_PER_DAY
      len365 = real(MDAYS_365(m), wp)*SEC_PER_DAY
      t_clim = real(start_days, wp)*SEC_PER_DAY + into*(len365/len_model)
   end subroutine calendar_clim365_time

   pure subroutine calendar_noleap_clim365_time(t, epoch, t_clim)
      !! The `noleap` / `365_day` twin of `calendar_clim365_time`: a file stamped in a calendar with no leap years
      !! needs no month stretching, only the day of the 365-day year `epoch` falls on added to `t` and the result
      !! folded into `[0, CLIM365_YEAR_SECONDS)` (`modulo`, so a stamp before `epoch` lands in the previous year).
      real(wp), intent(in) :: t
      type(date_t), intent(in) :: epoch
      real(wp), intent(out) :: t_clim
      real(wp) :: start

      start = real(sum(MDAYS_365(1:epoch%m - 1)) + epoch%d - 1, wp)*SEC_PER_DAY &
              + real(epoch%h, wp)*SEC_PER_HOUR + real(epoch%mi, wp)*SEC_PER_MIN + epoch%s
      t_clim = modulo(start + t, CLIM365_YEAR_SECONDS)
      ! `modulo` of a tiny negative number rounds to the period itself.
      if (t_clim >= CLIM365_YEAR_SECONDS) t_clim = 0.0_wp
   end subroutine calendar_noleap_clim365_time

end module rdb_calendar
