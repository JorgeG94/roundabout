!! Sea ice of a larger model or a reanalysis -> the ice along one open edge of the model grid (offline helper).
program ice_edge_to_model
   !! Offline preprocessing helper for `[ocean.ice_obc] <edge>_file`. Not part of the model, which reads the line only
   !! from a file already on the cells of its edge row.
   !!
   !! Input: `conc(x, y, time)`, ice and snow volume per cell area [m] and surface temperature [degC], on any grid with
   !! 1-D or 2-D cell coordinates. The default names are those of CICE output (`aice hi hs Tsfc TLAT TLON`). A cell
   !! whose concentration is missing in the first record is land.
   !!
   !! Each cell of the edge row takes the mean of the 4 nearest sea cells of the source, weighted with the inverse square
   !! of the distance: no land value enters and a line finer than the source stays smooth. The volumes are averaged, not
   !! the thickness; the temperature is weighted with the concentration too. The largest distance to the nearest source
   !! cell and the largest thickness are printed: look at them. Values on model land are filled the same way and never used.
   !!
   !! The time axis is copied with its units and calendar, and the model reads the records at their dates when the run has
   !! a `[time] start_date`. All files must count from the same date. Cover the whole run, both ends included.
   !!
   !! Arguments (positional): hgrid.nc filelist.txt out.nc
   !!    `filelist.txt`: one source file per line, in time order.
   !! Required: --edge west|east|south|north
   !! Options:  --conc NAME --vice NAME --vsno NAME --tsfc NAME (`none`: not in the source, left out of the file)
   !!           --lat-var NAME --lon-var NAME --time-name NAME
   !!           --percent yes (concentration in per cent) --floe yes (`vice` and `vsno` are thicknesses on the ice, not
   !!           per cell area) --kelvin yes
   !!           --selftest (no other argument)
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
   use netcdf, only: nf90_open, nf90_close, nf90_create, nf90_enddef, nf90_noerr, nf90_nowrite, nf90_clobber, &
                     nf90_64bit_offset, nf90_double, nf90_global, nf90_unlimited, nf90_inq_varid, nf90_inq_dimid, &
                     nf90_inquire_dimension, nf90_inquire_variable, nf90_inquire_attribute, nf90_get_var, &
                     nf90_put_var, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_get_att, nf90_strerror
   implicit none

   integer, parameter :: dp = real64
   real(dp), parameter :: PI = acos(-1.0_dp)
   real(dp), parameter :: DEG = PI/180.0_dp
   real(dp), parameter :: R_EARTH = 6.378e6_dp
   real(dp), parameter :: T_OPEN = -1.8_dp       !! temperature written where the source has no ice [degC]
   integer, parameter :: NEAR = 4                !! source cells per edge cell
   integer, parameter :: NVAR = 4                !! conc, vice, vsno, tsfc
   character(len=4), parameter :: OUT_NAME(NVAR) = [character(len=4) :: "aice", "hi", "hs", "Tsfc"]
   character(len=40), parameter :: OUT_LONG(NVAR) = [character(len=40) :: "ice concentration", &
                                                                          "ice volume per cell area", "snow volume per cell area", &
                                                                                                   "surface temperature of the ice"]
   character(len=4), parameter :: OUT_UNITS(NVAR) = [character(len=4) :: "1", "m", "m", "degC"]

   type :: opts_t
      character(len=8) :: edge = ""
      character(len=64) :: var(NVAR) = [character(len=64) :: "aice", "hi", "hs", "Tsfc"]
      character(len=64) :: lat = "TLAT", lon = "TLON", time = "time"
      logical :: percent = .false., floe = .false., kelvin = .false.
   end type opts_t

   character(len=1024) :: arg, val, p_hgrid, p_list, p_out
   type(opts_t) :: opt
   integer :: iarg, nargs

   nargs = command_argument_count()
   if (nargs == 1) then
      call get_command_argument(1, arg)
      if (trim(arg) == "--selftest") then
         call selftest()
         stop 0
      end if
   end if
   if (nargs < 5) then
      write (error_unit, "(a)") "usage: ice_edge_to_model hgrid.nc filelist.txt out.nc --edge west|east|south|north "// &
         "[--conc NAME] [--vice NAME] [--vsno NAME|none] [--tsfc NAME|none] [--lat-var NAME] [--lon-var NAME] "// &
         "[--time-name NAME] [--percent yes] [--floe yes] [--kelvin yes] | --selftest"
      stop 1
   end if
   call get_command_argument(1, p_hgrid)
   call get_command_argument(2, p_list)
   call get_command_argument(3, p_out)
   do iarg = 4, nargs, 2
      call get_command_argument(iarg, arg)
      if (iarg + 1 > nargs) call fail("option "//trim(arg)//" needs a value")
      call get_command_argument(iarg + 1, val)
      select case (trim(arg))
      case ("--edge")
         opt%edge = trim(val)
      case ("--conc")
         opt%var(1) = trim(val)
      case ("--vice")
         opt%var(2) = trim(val)
      case ("--vsno")
         opt%var(3) = trim(val)
      case ("--tsfc")
         opt%var(4) = trim(val)
      case ("--lat-var")
         opt%lat = trim(val)
      case ("--lon-var")
         opt%lon = trim(val)
      case ("--time-name")
         opt%time = trim(val)
      case ("--percent")
         opt%percent = yes(val)
      case ("--floe")
         opt%floe = yes(val)
      case ("--kelvin")
         opt%kelvin = yes(val)
      case default
         call fail("unknown option: "//trim(arg))
      end select
   end do
   call convert(trim(p_hgrid), trim(p_list), trim(p_out), opt)

contains

   subroutine check(status, what)
      integer, intent(in) :: status
      character(len=*), intent(in) :: what
      if (status /= nf90_noerr) call fail(what//": "//trim(nf90_strerror(status)))
   end subroutine check

   subroutine fail(msg)
      character(len=*), intent(in) :: msg
      write (error_unit, "(a)") "ice_edge_to_model: "//msg
      stop 1
   end subroutine fail

   function yes(str) result(on)
      character(len=*), intent(in) :: str
      logical :: on
      on = trim(str) == "yes"
      if (.not. on .and. trim(str) /= "no") call fail("expected yes or no, got "//trim(str))
   end function yes

   pure function unit_vec(lon, lat) result(v)
      !! Point of the unit sphere for degrees.
      real(dp), intent(in) :: lon, lat
      real(dp) :: v(3)
      v = [cos(lat*DEG)*cos(lon*DEG), cos(lat*DEG)*sin(lon*DEG), sin(lat*DEG)]
   end function unit_vec

   subroutine read_list(path, files)
      !! The non-blank lines of a text file.
      character(len=*), intent(in) :: path
      character(len=1024), allocatable, intent(out) :: files(:)
      character(len=1024) :: line
      integer :: u, ios
      character(len=256) :: msg

      allocate (files(0))
      open (newunit=u, file=path, status="old", action="read", iostat=ios, iomsg=msg)
      if (ios /= 0) call fail("cannot open "//path//": "//trim(msg))
      do
         read (u, "(a)", iostat=ios, iomsg=msg) line
         if (ios /= 0) exit
         if (len_trim(line) > 0) files = [files, [adjustl(line)]]
      end do
      close (u)
      if (size(files) == 0) call fail(path//" lists no file")
   end subroutine read_list

   subroutine edge_points(path, edge, lon, lat)
      !! T-cell centres of the edge row, from the supergrid (`x`, `y` in degrees at twice the resolution).
      character(len=*), intent(in) :: path, edge
      real(dp), allocatable, intent(out) :: lon(:), lat(:)
      real(dp), allocatable :: x(:, :), y(:, :)
      integer :: nc, v, nxp, nyp, nx, ny
      integer :: d(2)

      call check(nf90_open(path, nf90_nowrite, nc), path)
      call check(nf90_inq_varid(nc, "x", v), "variable x of "//path)
      call check(nf90_inquire_variable(nc, v, dimids=d), "x")
      call check(nf90_inquire_dimension(nc, d(1), len=nxp), "x extent")
      call check(nf90_inquire_dimension(nc, d(2), len=nyp), "y extent")
      allocate (x(nxp, nyp), y(nxp, nyp))
      call check(nf90_get_var(nc, v, x), "read x")
      call check(nf90_inq_varid(nc, "y", v), "variable y of "//path)
      call check(nf90_get_var(nc, v, y), "read y")
      call check(nf90_close(nc), "close "//path)
      nx = (nxp - 1)/2
      ny = (nyp - 1)/2
      select case (edge)
      case ("west")
         lon = x(2, 2:2*ny:2)
         lat = y(2, 2:2*ny:2)
      case ("east")
         lon = x(2*nx, 2:2*ny:2)
         lat = y(2*nx, 2:2*ny:2)
      case ("south")
         lon = x(2:2*nx:2, 2)
         lat = y(2:2*nx:2, 2)
      case ("north")
         lon = x(2:2*nx:2, 2*ny)
         lat = y(2:2*nx:2, 2*ny)
      case default
         call fail("--edge must be west, east, south or north")
      end select
   end subroutine edge_points

   subroutine source_grid(nc, opt, nx, ny, lon, lat)
      !! Extents of the source fields and the coordinates of their cells.
      integer, intent(in) :: nc
      type(opts_t), intent(in) :: opt
      integer, intent(out) :: nx, ny
      real(dp), allocatable, intent(out) :: lon(:, :), lat(:, :)
      integer :: v, nd
      integer :: d(3)

      call check(nf90_inq_varid(nc, trim(opt%var(1)), v), "variable "//trim(opt%var(1)))
      call check(nf90_inquire_variable(nc, v, ndims=nd), trim(opt%var(1)))
      if (nd /= 3) call fail(trim(opt%var(1))//" must be (x, y, time)")
      call check(nf90_inquire_variable(nc, v, dimids=d), trim(opt%var(1)))
      call check(nf90_inquire_dimension(nc, d(1), len=nx), "x extent")
      call check(nf90_inquire_dimension(nc, d(2), len=ny), "y extent")
      allocate (lon(nx, ny), lat(nx, ny))
      call read_coord(nc, trim(opt%lon), 1, nx, ny, lon)
      call read_coord(nc, trim(opt%lat), 2, nx, ny, lat)
   end subroutine source_grid

   subroutine read_coord(nc, name, axis, nx, ny, f)
      !! A 2-D coordinate, or a 1-D one spread along the other axis; NaN where the source has a fill value.
      integer, intent(in) :: nc, axis, nx, ny
      character(len=*), intent(in) :: name
      real(dp), intent(out) :: f(nx, ny)
      real(dp), allocatable :: g(:)
      integer :: v, nd

      call check(nf90_inq_varid(nc, name, v), "coordinate "//name)
      call check(nf90_inquire_variable(nc, v, ndims=nd), name)
      if (nd == 2) then
         call check(nf90_get_var(nc, v, f), "read "//name)
      else if (nd == 1) then
         allocate (g(merge(nx, ny, axis == 1)))
         call check(nf90_get_var(nc, v, g), "read "//name)
         if (axis == 1) then
            f = spread(g, 2, ny)
         else
            f = spread(g, 1, nx)
         end if
      else
         call fail(name//" must have one or two dimensions")
      end if
      where (.not. abs(f) <= 720.0_dp) f = ieee_value(1.0_dp, ieee_quiet_nan)
   end subroutine read_coord

   subroutine read_window(nc, name, rec, i0, j0, f)
      !! Record `rec` of a field from `(i0, j0)`, unpacked; NaN where it is missing.
      integer, intent(in) :: nc, rec, i0, j0
      character(len=*), intent(in) :: name
      real(dp), intent(inout) :: f(:, :)
      real(dp) :: miss, factor, offset
      character(len=13), parameter :: MISS_NAME(2) = [character(len=13) :: "_FillValue", "missing_value"]
      integer :: v, k

      call check(nf90_inq_varid(nc, name, v), "variable "//name)
      call check(nf90_get_var(nc, v, f, start=[i0, j0, rec], count=[size(f, 1), size(f, 2), 1]), "read "//name)
      do k = 1, 2
         if (nf90_get_att(nc, v, trim(MISS_NAME(k)), miss) /= nf90_noerr) cycle
         where (f == miss) f = ieee_value(1.0_dp, ieee_quiet_nan)
      end do
      where (.not. abs(f) < 1.0e10_dp) f = ieee_value(1.0_dp, ieee_quiet_nan)
      factor = 1.0_dp
      offset = 0.0_dp
      if (nf90_get_att(nc, v, "scale_factor", factor) /= nf90_noerr) factor = 1.0_dp
      if (nf90_get_att(nc, v, "add_offset", offset) /= nf90_noerr) offset = 0.0_dp
      f = factor*f + offset
   end subroutine read_window

   subroutine find_near(lon, lat, conc, lon_e, lat_e, inear, jnear, wnear, far)
      !! The `NEAR` nearest sea cells of every edge point and their weights; `far`: largest distance used [m].
      real(dp), intent(in) :: lon(:, :), lat(:, :), conc(:, :), lon_e(:), lat_e(:)
      integer, intent(out) :: inear(:, :), jnear(:, :)
      real(dp), intent(out) :: far
      real(dp), intent(out) :: wnear(:, :)
      real(dp), allocatable :: q(:, :)
      integer, allocatable :: ic(:), jc(:)
      real(dp) :: d2, lat_lo, lat_hi
      real(dp) :: p(3), best(NEAR)
      integer :: i, j, l, m, n, k
      logical :: sea

      ! sea cells within 5 degrees of latitude of the edge
      lat_lo = minval(lat_e) - 5.0_dp
      lat_hi = maxval(lat_e) + 5.0_dp
      n = 0
      allocate (q(3, size(lon)), ic(size(lon)), jc(size(lon)))
      do j = 1, size(lon, 2)
         do i = 1, size(lon, 1)
            sea = ieee_is_finite(conc(i, j)) .and. ieee_is_finite(lon(i, j)) .and. ieee_is_finite(lat(i, j))
            if (.not. sea) cycle
            if (lat(i, j) < lat_lo .or. lat(i, j) > lat_hi) cycle
            n = n + 1
            q(:, n) = unit_vec(lon(i, j), lat(i, j))
            ic(n) = i
            jc(n) = j
         end do
      end do
      if (n < NEAR) call fail("the source has no sea cells within 5 degrees of latitude of the edge")
      far = 0.0_dp
      do l = 1, size(lon_e)
         p = unit_vec(lon_e(l), lat_e(l))
         best = huge(1.0_dp)
         do m = 1, n
            d2 = (q(1, m) - p(1))**2 + (q(2, m) - p(2))**2 + (q(3, m) - p(3))**2
            if (d2 >= best(NEAR)) cycle
            k = NEAR
            do while (k > 1)
               if (best(k - 1) <= d2) exit
               best(k) = best(k - 1)
               inear(k, l) = inear(k - 1, l)
               jnear(k, l) = jnear(k - 1, l)
               k = k - 1
            end do
            best(k) = d2
            inear(k, l) = ic(m)
            jnear(k, l) = jc(m)
         end do
         far = max(far, 2.0_dp*R_EARTH*asin(min(1.0_dp, 0.5_dp*sqrt(best(1)))))
         wnear(:, l) = 1.0_dp/max(best, 1.0e-10_dp)      ! a source cell within 64 m takes it all
         wnear(:, l) = wnear(:, l)/sum(wnear(:, l))
      end do
   end subroutine find_near

   function text_att(nc, v, name) result(s)
      !! A text attribute, `""` when absent.
      integer, intent(in) :: nc, v
      character(len=*), intent(in) :: name
      character(len=:), allocatable :: s
      integer :: n

      s = ""
      if (nf90_inquire_attribute(nc, v, name, len=n) /= nf90_noerr) return
      deallocate (s)
      allocate (character(len=n) :: s)
      call check(nf90_get_att(nc, v, name, s), "attribute "//name)
   end function text_att

   subroutine convert(p_hgrid, p_list, p_out, opt)
      character(len=*), intent(in) :: p_hgrid, p_list, p_out
      type(opts_t), intent(in) :: opt
      character(len=1024), allocatable :: files(:)
      character(len=:), allocatable :: units, calendar
      real(dp), allocatable :: lon_e(:), lat_e(:), lon(:, :), lat(:, :), first(:, :), f(:, :, :), line(:, :), wnear(:, :)
      integer, allocatable :: inear(:, :), jnear(:, :)
      logical :: have(NVAR)
      real(dp) :: far, time, t_last, a, w, wa, mean_a, h_max
      real(dp) :: g(NVAR)
      integer :: nc, no, nx, ny, nx2, ny2, n, ifile, irec, nrec, vt, dt_, k, l, m, i0, i1, j0, j1, i, j
      integer :: vto, nout, n1, n2, dx, dy, dto
      integer :: vo(NVAR)

      call read_list(p_list, files)
      call edge_points(p_hgrid, trim(opt%edge), lon_e, lat_e)
      n = size(lon_e)
      have = opt%var /= "none"
      if (.not. (have(1) .and. have(2))) call fail("the concentration and the ice volume are required")

      call check(nf90_open(trim(files(1)), nf90_nowrite, nc), trim(files(1)))
      call source_grid(nc, opt, nx, ny, lon, lat)
      allocate (first(nx, ny))
      call read_window(nc, trim(opt%var(1)), 1, 1, 1, first)
      allocate (inear(NEAR, n), jnear(NEAR, n), wnear(NEAR, n))
      call find_near(lon, lat, first, lon_e, lat_e, inear, jnear, wnear, far)
      call check(nf90_inq_varid(nc, trim(opt%time), vt), "variable "//trim(opt%time))
      units = text_att(nc, vt, "units")
      calendar = text_att(nc, vt, "calendar")
      call check(nf90_close(nc), "close")
      if (index(units, " since ") == 0) call fail("the time axis has no '<unit> since <date>'")
      if (index("|noleap|no_leap|365_day|360_day|all_leap|366_day|julian|", "|"//trim(calendar)//"|") > 0) then
         write (error_unit, "(a)") "ice_edge_to_model: warning: the model refuses the calendar '"//trim(calendar)// &
            "' in a run with a start_date"
      end if
      deallocate (first)
      i0 = minval(inear)
      i1 = maxval(inear)
      j0 = minval(jnear)
      j1 = maxval(jnear)
      allocate (f(i0:i1, j0:j1, NVAR), source=0.0_dp)
      allocate (line(n, NVAR))

      n1 = n
      n2 = 1
      if (opt%edge == "west" .or. opt%edge == "east") then
         n1 = 1
         n2 = n
      end if
      call check(nf90_create(p_out, ior(nf90_clobber, nf90_64bit_offset), no), p_out)
      call check(nf90_def_dim(no, "x", n1, dx), "x")
      call check(nf90_def_dim(no, "y", n2, dy), "y")
      call check(nf90_def_dim(no, "time", nf90_unlimited, dto), "time")
      call check(nf90_def_var(no, "time", nf90_double, [dto], vto), "time")
      call check(nf90_put_att(no, vto, "units", units), "units")
      if (len_trim(calendar) > 0) call check(nf90_put_att(no, vto, "calendar", calendar), "calendar")
      do k = 1, NVAR
         if (.not. have(k)) cycle
         call check(nf90_def_var(no, trim(OUT_NAME(k)), nf90_double, [dx, dy, dto], vo(k)), "define")
         call check(nf90_put_att(no, vo(k), "long_name", trim(OUT_LONG(k))), "long_name")
         call check(nf90_put_att(no, vo(k), "units", trim(OUT_UNITS(k))), "units")
      end do
      call check(nf90_put_att(no, nf90_global, "title", "sea ice along the "//trim(opt%edge)//" edge, tools/ice_edge_to_model"), &
                 "title")
      call check(nf90_enddef(no), "enddef")

      nout = 0
      mean_a = 0.0_dp
      h_max = 0.0_dp
      t_last = -huge(1.0_dp)
      do ifile = 1, size(files)
         call check(nf90_open(trim(files(ifile)), nf90_nowrite, nc), trim(files(ifile)))
         call source_extent(nc, opt, nx2, ny2)
         if (nx2 /= nx .or. ny2 /= ny) call fail(trim(files(ifile))//" is on another grid than the first file")
         call check(nf90_inq_varid(nc, trim(opt%time), vt), "variable "//trim(opt%time))
         if (text_att(nc, vt, "units") /= units .or. text_att(nc, vt, "calendar") /= calendar) then
            call fail(trim(files(ifile))//" counts its time from another date or calendar than the first file")
         end if
         call check(nf90_inq_dimid(nc, trim(opt%time), dt_), "dimension "//trim(opt%time))
         call check(nf90_inquire_dimension(nc, dt_, len=nrec), "records")
         do irec = 1, nrec
            call check(nf90_get_var(nc, vt, time, start=[irec]), "read time")
            if (time <= t_last) call fail(trim(files(ifile))//": the time does not increase")
            t_last = time
            do k = 1, NVAR
               if (have(k)) call read_window(nc, trim(opt%var(k)), irec, i0, j0, f(:, :, k))
            end do
            do l = 1, n
               g = 0.0_dp
               wa = 0.0_dp
               do m = 1, NEAR
                  i = inear(m, l)
                  j = jnear(m, l)
                  w = wnear(m, l)
                  a = f(i, j, 1)
                  if (.not. ieee_is_finite(a)) call fail(trim(files(ifile))//": the concentration is missing in a "// &
                                                         "cell that was sea in the first record")
                  if (opt%percent) a = 0.01_dp*a
                  if (a < -1.0e-3_dp .or. a > 1.001_dp) call fail(trim(files(ifile))//": a concentration outside "// &
                                                                  "[0, 1]; is it in per cent (--percent yes)?")
                  a = min(max(a, 0.0_dp), 1.0_dp)
                  g(1) = g(1) + w*a
                  g(2) = g(2) + w*volume(f(i, j, 2), a, opt%floe)
                  g(3) = g(3) + w*volume(f(i, j, 3), a, opt%floe)
                  if (ieee_is_finite(f(i, j, 4)) .and. a > 0.0_dp) then
                     g(4) = g(4) + w*a*(f(i, j, 4) - merge(273.15_dp, 0.0_dp, opt%kelvin))
                     wa = wa + w*a
                  end if
               end do
               g(4) = merge(g(4)/max(wa, tiny(1.0_dp)), T_OPEN, wa > 0.0_dp)
               if (have(4) .and. (g(4) < -90.0_dp .or. g(4) > 5.0_dp)) then
                  call fail(trim(files(ifile))//": a surface temperature outside [-90, 5] degC; is it in kelvins "// &
                            "(--kelvin yes)?")
               end if
               if (g(1) > 1.0e-3_dp) h_max = max(h_max, g(2)/g(1))
               line(l, :) = g
            end do
            nout = nout + 1
            mean_a = mean_a + sum(line(:, 1))/real(n, dp)
            call check(nf90_put_var(no, vto, [time], start=[nout], count=[1]), "write time")
            do k = 1, NVAR
               if (have(k)) call check(nf90_put_var(no, vo(k), reshape(line(:, k), [n1, n2, 1]), start=[1, 1, nout], &
                                                    count=[n1, n2, 1]), "write "//trim(OUT_NAME(k)))
            end do
         end do
         call check(nf90_close(nc), "close")
      end do
      call check(nf90_close(no), "close "//p_out)
      if (nout == 0) call fail("the source files hold no record")
      write (output_unit, "(a,i0,a,i0,a)") "ice_edge_to_model: "//trim(opt%edge)//" edge, ", n, " cells, ", nout, " records"
      write (output_unit, "(a,f0.1,a)") "  largest distance to the nearest sea cell of the source: ", far/1000.0_dp, " km"
      write (output_unit, "(a,f0.4)") "  mean concentration along the line: ", mean_a/real(nout, dp)
      write (output_unit, "(a,f0.2,a)") "  largest ice thickness: ", h_max, " m"
   end subroutine convert

   subroutine source_extent(nc, opt, nx, ny)
      !! Horizontal extents of the concentration of one file.
      integer, intent(in) :: nc
      type(opts_t), intent(in) :: opt
      integer, intent(out) :: nx, ny
      integer :: v
      integer :: d(3)

      call check(nf90_inq_varid(nc, trim(opt%var(1)), v), "variable "//trim(opt%var(1)))
      call check(nf90_inquire_variable(nc, v, dimids=d), trim(opt%var(1)))
      call check(nf90_inquire_dimension(nc, d(1), len=nx), "x extent")
      call check(nf90_inquire_dimension(nc, d(2), len=ny), "y extent")
   end subroutine source_extent

   pure function volume(x, a, floe) result(v)
      !! Volume per cell area of one source value: 0 where it is missing or there is no ice.
      real(dp), intent(in) :: x, a
      logical, intent(in) :: floe
      real(dp) :: v

      v = 0.0_dp
      if (.not. ieee_is_finite(x) .or. .not. a > 0.0_dp) return
      v = max(x, 0.0_dp)
      if (floe) v = v*a
   end function volume

   ! ------------------------------------------------------------------
   ! self-test: synthetic source, no data needed
   ! ------------------------------------------------------------------

   subroutine expect(ok, what)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: what
      if (.not. ok) call fail("selftest: "//what)
   end subroutine expect

   subroutine selftest()
      !! A 0.25 degree grid beside a 1 degree source across the date line, whose fields are linear in longitude and
      !! latitude, in two files, with land in its corner, in per cent, floe thickness and kelvins.
      integer, parameter :: NX = 12, NY = 8, SX = 20, SY = 16
      type(opts_t) :: o
      real(dp) :: x(2*NX + 1, 2*NY + 1), y(2*NX + 1, 2*NY + 1), a(1, NY, 3), h(1, NY, 3), t(1, NY, 3), tt(3)
      real(dp) :: a_n(NX, 1, 3)
      character(len=:), allocatable :: units
      integer :: i, j, u, nc, v
      integer :: d(2)

      do j = 1, 2*NY + 1
         do i = 1, 2*NX + 1
            x(i, j) = 178.0_dp + 0.125_dp*real(i - 1, dp)
            y(i, j) = -66.0_dp + 0.125_dp*real(j - 1, dp)
         end do
      end do
      call check(nf90_create("edge_selftest_hgrid.nc", nf90_clobber, nc), "create")
      call check(nf90_def_dim(nc, "nxp", 2*NX + 1, d(1)), "nxp")
      call check(nf90_def_dim(nc, "nyp", 2*NY + 1, d(2)), "nyp")
      call check(nf90_def_var(nc, "x", nf90_double, d, v), "x")
      call check(nf90_def_var(nc, "y", nf90_double, d, i), "y")
      call check(nf90_enddef(nc), "enddef")
      call check(nf90_put_var(nc, v, x), "x")
      call check(nf90_put_var(nc, i, y), "y")
      call check(nf90_close(nc), "close")
      call write_source("edge_selftest_1.nc", SX, SY, [10.0_dp, 11.0_dp])
      call write_source("edge_selftest_2.nc", SX, SY, [12.0_dp])
      open (newunit=u, file="edge_selftest.txt", status="replace", action="write")
      write (u, "(a)") "edge_selftest_1.nc", "edge_selftest_2.nc"
      close (u)
      o%edge = "west"
      o%var = [character(len=64) :: "siconc", "sithick", "none", "sitemptop"]
      o%lat = "lat"
      o%lon = "lon"
      o%percent = .true.
      o%floe = .true.
      o%kelvin = .true.
      call convert("edge_selftest_hgrid.nc", "edge_selftest.txt", "edge_selftest_w.nc", o)
      call check(nf90_open("edge_selftest_w.nc", nf90_nowrite, nc), "open")
      call check(nf90_inq_varid(nc, "time", v), "time")
      units = text_att(nc, v, "units")
      call check(nf90_get_var(nc, v, tt), "time")
      call check(nf90_inq_varid(nc, "aice", v), "aice")
      call check(nf90_get_var(nc, v, a), "aice")
      call check(nf90_inq_varid(nc, "hi", v), "hi")
      call check(nf90_get_var(nc, v, h), "hi")
      call check(nf90_inq_varid(nc, "Tsfc", v), "Tsfc")
      call check(nf90_get_var(nc, v, t), "Tsfc")
      call expect(nf90_inq_varid(nc, "hs", v) /= nf90_noerr, "a variable the source lacks is left out")
      call check(nf90_close(nc), "close")
      call expect(units == "days since 2010-01-01" .and. all(tt == [10.0_dp, 11.0_dp, 12.0_dp]), "the time axis is copied")
      do j = 1, NY
         ! the source: 0.5 + 0.02 (lat + 66) + 0.01 (day - 10), within half a source cell
         call expect(all(abs(a(1, j, :) - (0.5_dp + 0.02_dp*(y(2, 2*j) + 66.0_dp) + 0.01_dp*(tt - 10.0_dp))) < 0.011_dp), &
                     "the concentration follows the source")
      end do
      call expect(all(abs(h - 2.0_dp*a) < 1.0e-12_dp), "a thickness on the ice becomes a volume per cell area")
      call expect(all(abs(t + 12.0_dp) < 1.0e-9_dp), "kelvins become degC")
      call expect(all(a > 0.45_dp), "no land value enters")

      o%edge = "north"
      call convert("edge_selftest_hgrid.nc", "edge_selftest.txt", "edge_selftest_n.nc", o)
      call check(nf90_open("edge_selftest_n.nc", nf90_nowrite, nc), "open")
      call check(nf90_inq_varid(nc, "aice", v), "aice")
      call check(nf90_get_var(nc, v, a_n), "aice")
      call check(nf90_close(nc), "close")
      call expect(all(abs(a_n(:, 1, 1) - (0.5_dp + 0.02_dp*(y(2, 2*NY) + 66.0_dp))) < 0.011_dp), &
                  "a line along x across the date line")
      write (output_unit, "(a)") "ice_edge_to_model: selftest passed"
   end subroutine selftest

   subroutine write_source(path, sx, sy, days)
      !! 1 degree source with 1-D coordinates; the cells west of 176 E are land.
      character(len=*), intent(in) :: path
      integer, intent(in) :: sx, sy
      real(dp), intent(in) :: days(:)
      real(dp) :: lon(sx), lat(sy), a(sx, sy, size(days)), h(sx, sy, size(days)), t(sx, sy, size(days))
      integer :: nc, i, j, m
      integer, parameter :: NV = 6
      integer :: d(3), v(NV)

      do i = 1, sx
         lon(i) = 170.5_dp + real(i - 1, dp)
         if (lon(i) > 180.0_dp) lon(i) = lon(i) - 360.0_dp
      end do
      do j = 1, sy
         lat(j) = -72.5_dp + real(j - 1, dp)
      end do
      do m = 1, size(days)
         do j = 1, sy
            a(:, j, m) = 100.0_dp*(0.5_dp + 0.02_dp*(lat(j) + 66.0_dp) + 0.01_dp*(days(m) - 10.0_dp))
         end do
      end do
      h = 2.0_dp
      t = 261.15_dp
      a(1:6, :, :) = 1.0e20_dp
      h(1:6, :, :) = 1.0e20_dp
      t(1:6, :, :) = 1.0e20_dp
      call check(nf90_create(path, nf90_clobber, nc), "create")
      call check(nf90_def_dim(nc, "lon", sx, d(1)), "lon")
      call check(nf90_def_dim(nc, "lat", sy, d(2)), "lat")
      call check(nf90_def_dim(nc, "time", size(days), d(3)), "time")
      call check(nf90_def_var(nc, "lon", nf90_double, [d(1)], v(1)), "lon")
      call check(nf90_def_var(nc, "lat", nf90_double, [d(2)], v(2)), "lat")
      call check(nf90_def_var(nc, "time", nf90_double, [d(3)], v(3)), "time")
      call check(nf90_put_att(nc, v(3), "units", "days since 2010-01-01"), "units")
      call check(nf90_def_var(nc, "siconc", nf90_double, d, v(4)), "siconc")
      call check(nf90_def_var(nc, "sithick", nf90_double, d, v(5)), "sithick")
      call check(nf90_def_var(nc, "sitemptop", nf90_double, d, v(6)), "sitemptop")
      do m = 4, 6
         call check(nf90_put_att(nc, v(m), "_FillValue", 1.0e20_dp), "_FillValue")
      end do
      call check(nf90_enddef(nc), "enddef")
      call check(nf90_put_var(nc, v(1), lon), "lon")
      call check(nf90_put_var(nc, v(2), lat), "lat")
      call check(nf90_put_var(nc, v(3), days), "time")
      call check(nf90_put_var(nc, v(4), a), "siconc")
      call check(nf90_put_var(nc, v(5), h), "sithick")
      call check(nf90_put_var(nc, v(6), t), "sitemptop")
      call check(nf90_close(nc), "close")
   end subroutine write_source

end program ice_edge_to_model
