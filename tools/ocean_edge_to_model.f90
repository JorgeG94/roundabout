!! The ocean of a larger model or a reanalysis -> the water along one open edge of the model grid (offline helper).
! allow(S901)
program ocean_edge_to_model
   !! Offline preprocessing helper for `[ocean.obc_data] <edge>_file`. Not part of the model, which reads the line only
   !! from a file already on the cells of its edge row. Guide: `docs/howto/prepare_ocean_edge_files.md`.
   !!
   !! Input: temperature, salinity, eastward and northward velocity `(x, y, z, time)` and sea level `(x, y, time)` on
   !! fixed depth levels, all in each file, on any grid with 1-D or 2-D cell coordinates; the default names are those
   !! of the GLORYS12 reanalysis. A cell without a value on the first level of the first record is land.
   !!
   !! Each edge cell takes a mean of the 8 nearest sea columns of the source, weighted with the inverse square of the
   !! distance and exact for fields linear in space, except where land leaves sea cells on one side only. A column is
   !! first continued below its bottom with its deepest value, so the line is complete where the model is deeper. The
   !! velocity is turned to the normal of the edge at its faces, positive along +x or +y of the model
   !! grid. The largest distance to a source cell, the mean sea level and the largest speed are printed: look at them.
   !!
   !! Nothing is converted: potential temperature stays potential, practical salinity practical.
   !!
   !! The time axis is copied with its units and calendar. All files must count from the same date. Cover the whole run.
   !!
   !! Arguments (positional): hgrid.nc filelist.txt out.nc
   !!    `filelist.txt`: one source file per line, in time order.
   !! Required: --edge west|east|south|north
   !! Options:  --temp NAME --salt NAME --east NAME --north NAME --ssh NAME (`none`: left out of the file; the two
   !!           velocities go together)  --depth-var NAME --lat-var NAME --lon-var NAME --time-name NAME
   !!           --lat-u NAME --lon-u NAME --lat-v NAME --lon-v NAME (the velocities on points of their own)
   !!           --kelvin yes
   !!           --selftest (no other argument)
   use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use netcdf, only: nf90_open, nf90_close, nf90_create, nf90_enddef, nf90_noerr, nf90_nowrite, nf90_clobber, &
                     nf90_64bit_offset, nf90_double, nf90_global, nf90_unlimited, nf90_inq_varid, nf90_inq_dimid, &
                     nf90_inquire_dimension, nf90_inquire_variable, nf90_inquire_attribute, nf90_get_var, &
                     nf90_put_var, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_get_att, nf90_strerror
   implicit none

   integer, parameter :: dp = real64
   real(dp), parameter :: PI = acos(-1.0_dp)
   real(dp), parameter :: DEG = PI/180.0_dp
   real(dp), parameter :: R_EARTH = 6.378e6_dp
   integer, parameter :: NEAR = 8                !! source columns per edge cell
   integer, parameter :: NVAR = 5                !! temperature, salinity, east, north, sea level
   integer, parameter :: V_T = 1, V_S = 2, V_E = 3, V_N = 4, V_H = 5

   type :: opts_t
      character(len=8) :: edge = ""
      character(len=64) :: var(NVAR) = [character(len=64) :: "thetao", "so", "uo", "vo", "zos"]
      character(len=64) :: lat(NVAR) = "", lon(NVAR) = ""
         !! Of each variable; `""`: `lat_all`, `lon_all`.
      character(len=64) :: lat_all = "latitude", lon_all = "longitude"
      character(len=64) :: depth = "depth", time = "time"
      logical :: kelvin = .false.
   end type opts_t

   type :: near_t
      !! Where one variable comes from: the source columns of every edge point and their weights.
      integer, allocatable :: i(:, :), j(:, :)
      real(dp), allocatable :: w(:, :)
      integer :: i0 = 0, i1 = 0, j0 = 0, j1 = 0
         !! The window that holds them.
   end type near_t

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
      write (error_unit, "(a)") "usage: ocean_edge_to_model hgrid.nc filelist.txt out.nc --edge west|east|south|north "// &
         "[--temp NAME|none] [--salt NAME|none] [--east NAME|none --north NAME|none] [--ssh NAME|none] "// &
         "[--depth-var NAME] [--lat-var NAME] [--lon-var NAME] [--lat-u NAME --lon-u NAME] [--lat-v NAME --lon-v NAME] "// &
         "[--time-name NAME] [--kelvin yes] | --selftest"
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
      case ("--temp")
         opt%var(V_T) = trim(val)
      case ("--salt")
         opt%var(V_S) = trim(val)
      case ("--east")
         opt%var(V_E) = trim(val)
      case ("--north")
         opt%var(V_N) = trim(val)
      case ("--ssh")
         opt%var(V_H) = trim(val)
      case ("--depth-var")
         opt%depth = trim(val)
      case ("--lat-var")
         opt%lat_all = trim(val)
      case ("--lon-var")
         opt%lon_all = trim(val)
      case ("--lat-u")
         opt%lat(V_E) = trim(val)
      case ("--lon-u")
         opt%lon(V_E) = trim(val)
      case ("--lat-v")
         opt%lat(V_N) = trim(val)
      case ("--lon-v")
         opt%lon(V_N) = trim(val)
      case ("--time-name")
         opt%time = trim(val)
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
      write (error_unit, "(a)") "ocean_edge_to_model: "//msg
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

   subroutine edge_points(path, edge, lon, lat, lon_f, lat_f, c_east, c_north)
      !! Of the edge row, from the supergrid (`x`, `y` in degrees at twice the resolution): the T-cell centres, the
      !! middles of the edge faces, and the east and north component of the +x or +y direction of the grid there.
      character(len=*), intent(in) :: path, edge
      real(dp), allocatable, intent(out) :: lon(:), lat(:), lon_f(:), lat_f(:), c_east(:), c_north(:)
      real(dp), allocatable :: x(:, :), y(:, :)
      real(dp) :: d(3)
      integer :: nc, v, nxp, nyp, l
      integer :: dd(2)

      call check(nf90_open(path, nf90_nowrite, nc), path)
      call check(nf90_inq_varid(nc, "x", v), "variable x of "//path)
      call check(nf90_inquire_variable(nc, v, dimids=dd), "x")
      call check(nf90_inquire_dimension(nc, dd(1), len=nxp), "x extent")
      call check(nf90_inquire_dimension(nc, dd(2), len=nyp), "y extent")
      allocate (x(nxp, nyp), y(nxp, nyp))
      call check(nf90_get_var(nc, v, x), "read x")
      call check(nf90_inq_varid(nc, "y", v), "variable y of "//path)
      call check(nf90_get_var(nc, v, y), "read y")
      call check(nf90_close(nc), "close "//path)
      select case (edge)
      case ("west")
         lon_f = x(1, 2:nyp - 1:2)
         lat_f = y(1, 2:nyp - 1:2)
         lon = x(2, 2:nyp - 1:2)
         lat = y(2, 2:nyp - 1:2)
      case ("east")
         lon_f = x(nxp, 2:nyp - 1:2)
         lat_f = y(nxp, 2:nyp - 1:2)
         lon = x(nxp - 1, 2:nyp - 1:2)
         lat = y(nxp - 1, 2:nyp - 1:2)
      case ("south")
         lon_f = x(2:nxp - 1:2, 1)
         lat_f = y(2:nxp - 1:2, 1)
         lon = x(2:nxp - 1:2, 2)
         lat = y(2:nxp - 1:2, 2)
      case ("north")
         lon_f = x(2:nxp - 1:2, nyp)
         lat_f = y(2:nxp - 1:2, nyp)
         lon = x(2:nxp - 1:2, nyp - 1)
         lat = y(2:nxp - 1:2, nyp - 1)
      case default
         call fail("--edge must be west, east, south or north")
      end select
      allocate (c_east(size(lon)), c_north(size(lon)))
      do l = 1, size(lon)
         d = unit_vec(lon(l), lat(l)) - unit_vec(lon_f(l), lat_f(l))
         if (edge == "east" .or. edge == "north") d = -d
         c_east(l) = -d(1)*sin(lon_f(l)*DEG) + d(2)*cos(lon_f(l)*DEG)
         c_north(l) = -d(1)*sin(lat_f(l)*DEG)*cos(lon_f(l)*DEG) - d(2)*sin(lat_f(l)*DEG)*sin(lon_f(l)*DEG) + &
                      d(3)*cos(lat_f(l)*DEG)
         d(1) = hypot(c_east(l), c_north(l))
         if (.not. d(1) > 0.0_dp) call fail("two points of the supergrid coincide at the edge")
         c_east(l) = c_east(l)/d(1)
         c_north(l) = c_north(l)/d(1)
      end do
   end subroutine edge_points

   subroutine extents(nc, name, levels, nx, ny, nz)
      !! Extents of a source variable: `(x, y, z, time)` with `levels`, else `(x, y, time)` and `nz = 1`.
      integer, intent(in) :: nc
      character(len=*), intent(in) :: name
      logical, intent(in) :: levels
      integer, intent(out) :: nx, ny, nz
      integer :: v, nd
      integer :: d(4)

      call check(nf90_inq_varid(nc, name, v), "variable "//name)
      call check(nf90_inquire_variable(nc, v, ndims=nd), name)
      if (levels .and. nd /= 4) call fail(name//" must be (x, y, z, time)")
      if (.not. levels .and. nd /= 3) call fail(name//" must be (x, y, time)")
      call check(nf90_inquire_variable(nc, v, dimids=d(1:nd)), name)
      call check(nf90_inquire_dimension(nc, d(1), len=nx), "x extent")
      call check(nf90_inquire_dimension(nc, d(2), len=ny), "y extent")
      nz = 1
      if (levels) call check(nf90_inquire_dimension(nc, d(3), len=nz), "z extent")
   end subroutine extents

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

   subroutine read_window(nc, name, levels, rec, i0, j0, f)
      !! Record `rec` of a field from `(i0, j0)`, its first `size(f, 3)` levels, unpacked; NaN where it is missing.
      integer, intent(in) :: nc, rec, i0, j0
      character(len=*), intent(in) :: name
      logical, intent(in) :: levels
      real(dp), intent(inout) :: f(:, :, :)
      real(dp) :: miss, factor, offset
      character(len=13), parameter :: MISS_NAME(2) = [character(len=13) :: "_FillValue", "missing_value"]
      integer :: v, k

      call check(nf90_inq_varid(nc, name, v), "variable "//name)
      if (levels) then
         call check(nf90_get_var(nc, v, f, start=[i0, j0, 1, rec], count=[size(f, 1), size(f, 2), size(f, 3), 1]), &
                    "read "//name)
      else
         call check(nf90_get_var(nc, v, f, start=[i0, j0, rec], count=[size(f, 1), size(f, 2), 1]), "read "//name)
      end if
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
      !! The `NEAR` nearest sea columns of every edge point and their weights; `far`: largest distance used [m].
      real(dp), intent(in) :: lon(:, :), lat(:, :), conc(:, :), lon_e(:), lat_e(:)
      integer, intent(out) :: inear(:, :), jnear(:, :)
      real(dp), intent(out) :: far
      real(dp), intent(out) :: wnear(:, :)
      real(dp), allocatable :: q(:, :)
      integer, allocatable :: ic(:), jc(:)
      real(dp) :: d2, lat_lo, lat_hi
      real(dp) :: p(3), best(NEAR)
      integer :: i, j, l, m, n, k
      integer :: mnear(NEAR)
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
               mnear(k) = mnear(k - 1)
               k = k - 1
            end do
            best(k) = d2
            inear(k, l) = ic(m)
            jnear(k, l) = jc(m)
            mnear(k) = m
         end do
         far = max(far, 2.0_dp*R_EARTH*asin(min(1.0_dp, 0.5_dp*sqrt(best(1)))))
         wnear(:, l) = 1.0_dp/max(best, 1.0e-10_dp)      ! a source cell within 64 m takes it all
         call keep_slopes(lon_e(l), lat_e(l), p, q, mnear, wnear(:, l))
      end do
   end subroutine find_near

   subroutine keep_slopes(lon_p, lat_p, p, q, m, w)
      !! Normalise the weights, after tilting them so that they reproduce a field linear in space exactly: without it
      !! the line is flat near each source point and steep between two. Where the sea cells lie to one side of the
      !! point this would need a negative weight, and the weights stay as they are.
      real(dp), intent(in) :: lon_p, lat_p
      real(dp), intent(in) :: p(3), q(:, :)
      integer, intent(in) :: m(NEAR)
      real(dp), intent(inout) :: w(NEAR)
      real(dp) :: sx, sy, sxx, sxy, syy, det
      real(dp) :: e(3), n(3), dx(NEAR), dy(NEAR), tilt(NEAR)
      integer :: k

      e = [-sin(lon_p*DEG), cos(lon_p*DEG), 0.0_dp]
      n = [-sin(lat_p*DEG)*cos(lon_p*DEG), -sin(lat_p*DEG)*sin(lon_p*DEG), cos(lat_p*DEG)]
      do k = 1, NEAR
         dx(k) = dot_product(q(:, m(k)) - p, e)
         dy(k) = dot_product(q(:, m(k)) - p, n)
      end do
      w = w/sum(w)
      sx = sum(w*dx)
      sy = sum(w*dy)
      sxx = sum(w*dx*dx)
      sxy = sum(w*dx*dy)
      syy = sum(w*dy*dy)
      det = sxx*syy - sxy*sxy
      if (.not. det > 1.0e-6_dp*sxx*syy) return
      tilt = 1.0_dp - ((syy*sx - sxy*sy)*dx + (sxx*sy - sxy*sx)*dy)/det
      if (any(tilt < 0.0_dp)) return
      w = w*tilt/sum(w*tilt)
   end subroutine keep_slopes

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

   subroutine locate(nc, opt, k, lon_e, lat_e, nr, far)
      !! The source columns of variable `k` for the edge points; `far` grows to the largest distance used [m].
      integer, intent(in) :: nc, k
      type(opts_t), intent(in) :: opt
      real(dp), intent(in) :: lon_e(:), lat_e(:)
      type(near_t), intent(inout) :: nr
      real(dp), intent(inout) :: far
      real(dp), allocatable :: lon(:, :), lat(:, :), first(:, :, :)
      real(dp) :: d
      integer :: nx, ny, nz

      call extents(nc, trim(opt%var(k)), k /= V_H, nx, ny, nz)
      allocate (lon(nx, ny), lat(nx, ny), first(nx, ny, 1))
      call read_coord(nc, trim(merge(opt%lon_all, opt%lon(k), len_trim(opt%lon(k)) == 0)), 1, nx, ny, lon)
      call read_coord(nc, trim(merge(opt%lat_all, opt%lat(k), len_trim(opt%lat(k)) == 0)), 2, nx, ny, lat)
      call read_window(nc, trim(opt%var(k)), k /= V_H, 1, 1, 1, first)
      allocate (nr%i(NEAR, size(lon_e)), nr%j(NEAR, size(lon_e)), nr%w(NEAR, size(lon_e)))
      call find_near(lon, lat, first(:, :, 1), lon_e, lat_e, nr%i, nr%j, nr%w, d)
      far = max(far, d)
      nr%i0 = minval(nr%i)
      nr%i1 = maxval(nr%i)
      nr%j0 = minval(nr%j)
      nr%j1 = maxval(nr%j)
   end subroutine locate

   subroutine line_of(nc, name, levels, rec, nr, file, g)
      !! `g(l, k)`: the weighted mean of the source columns, each continued below its bottom.
      integer, intent(in) :: nc, rec
      character(len=*), intent(in) :: name, file
      logical, intent(in) :: levels
      type(near_t), intent(in) :: nr
      real(dp), intent(out) :: g(:, :)
      real(dp), allocatable :: f(:, :, :)
      real(dp) :: x, y
      integer :: k, l, m

      allocate (f(nr%i0:nr%i1, nr%j0:nr%j1, size(g, 2)))
      call read_window(nc, name, levels, rec, nr%i0, nr%j0, f)
      g = 0.0_dp
      do l = 1, size(g, 1)
         do m = 1, NEAR
            x = f(nr%i(m, l), nr%j(m, l), 1)
            if (.not. ieee_is_finite(x)) call fail(file//": "//name//" is missing in a cell that was sea in the first record")
            do k = 1, size(g, 2)
               y = f(nr%i(m, l), nr%j(m, l), k)
               if (ieee_is_finite(y)) x = y
               g(l, k) = g(l, k) + nr%w(m, l)*x
            end do
         end do
      end do
   end subroutine line_of

   subroutine need_range(g, lo, hi, what)
      !! Stop on a value outside `[lo, hi]`.
      real(dp), intent(in) :: lo, hi
      real(dp), intent(in) :: g(:, :)
      character(len=*), intent(in) :: what
      if (.not. (minval(g) >= lo .and. maxval(g) <= hi)) call fail(what)
   end subroutine need_range

   subroutine convert(p_hgrid, p_list, p_out, opt)
      character(len=*), intent(in) :: p_hgrid, p_list, p_out
      type(opts_t), intent(in) :: opt
      character(len=1024), allocatable :: files(:)
      character(len=:), allocatable :: units, calendar, vel, fname
      real(dp), allocatable :: lon_e(:), lat_e(:), lon_f(:), lat_f(:), c_east(:), c_north(:), z(:), g(:, :), g2(:, :)
      type(near_t) :: nr(NVAR)
      logical :: have(NVAR)
      real(dp) :: far, time, t_last, mean_h, u_max
      integer :: nc, no, n, nz, nzk, ifile, irec, nrec, vt, vz, dt_, k, nx, ny
      integer :: nx0(NVAR), ny0(NVAR)
      integer :: vto, vzo, nout, n1, n2
      integer :: vo(NVAR), d(4)

      call read_list(p_list, files)
      call edge_points(p_hgrid, trim(opt%edge), lon_e, lat_e, lon_f, lat_f, c_east, c_north)
      n = size(lon_e)
      have = opt%var /= "none"
      if (have(V_E) .neqv. have(V_N)) call fail("the eastward and the northward velocity go together")
      if (.not. any(have)) call fail("every variable is 'none'")

      call check(nf90_open(trim(files(1)), nf90_nowrite, nc), trim(files(1)))
      nz = 0
      far = 0.0_dp
      do k = 1, NVAR
         if (.not. have(k)) cycle
         call extents(nc, trim(opt%var(k)), k /= V_H, nx0(k), ny0(k), nzk)
         if (k /= V_H) then
            if (nz > 0 .and. nzk /= nz) call fail(trim(opt%var(k))//" has another number of levels")
            nz = nzk
         end if
         if (k == V_E .or. k == V_N) then
            call locate(nc, opt, k, lon_f, lat_f, nr(k), far)
         else
            call locate(nc, opt, k, lon_e, lat_e, nr(k), far)
         end if
      end do
      if (nz > 0) then
         allocate (z(nz))
         call check(nf90_inq_varid(nc, trim(opt%depth), vz), "variable "//trim(opt%depth))
         call check(nf90_get_var(nc, vz, z), "read "//trim(opt%depth))
         if (z(1) < 0.0_dp .or. .not. all(z(2:) > z(:nz - 1))) then
            call fail(trim(opt%depth)//" must be a depth in m, positive down and increasing")
         end if
      end if
      call check(nf90_inq_varid(nc, trim(opt%time), vt), "variable "//trim(opt%time))
      units = text_att(nc, vt, "units")
      calendar = text_att(nc, vt, "calendar")
      call check(nf90_close(nc), "close")
      if (index(units, " since ") == 0) call fail("the time axis has no '<unit> since <date>'")
      if (index("|noleap|no_leap|365_day|360_day|all_leap|366_day|julian|", "|"//trim(calendar)//"|") > 0) then
         write (error_unit, "(a)") "ocean_edge_to_model: warning: the model refuses the calendar '"//trim(calendar)// &
            "' in a run with a start_date"
      end if

      n1 = n
      n2 = 1
      vel = "v"
      if (opt%edge == "west" .or. opt%edge == "east") then
         n1 = 1
         n2 = n
         vel = "u"
      end if
      call check(nf90_create(p_out, ior(nf90_clobber, nf90_64bit_offset), no), p_out)
      call check(nf90_def_dim(no, "x", n1, d(1)), "x")
      call check(nf90_def_dim(no, "y", n2, d(2)), "y")
      if (nz > 0) then
         call check(nf90_def_dim(no, "depth", nz, d(3)), "depth")
         call check(nf90_def_var(no, "depth", nf90_double, [d(3)], vzo), "depth")
         call check(nf90_put_att(no, vzo, "units", "m"), "units")
         call check(nf90_put_att(no, vzo, "positive", "down"), "positive")
      end if
      call check(nf90_def_dim(no, "time", nf90_unlimited, d(4)), "time")
      call check(nf90_def_var(no, "time", nf90_double, [d(4)], vto), "time")
      call check(nf90_put_att(no, vto, "units", units), "units")
      if (len_trim(calendar) > 0) call check(nf90_put_att(no, vto, "calendar", calendar), "calendar")
      if (have(V_T)) call define(no, "temp", d, "temperature", "degC", vo(V_T))
      if (have(V_S)) call define(no, "salt", d, "salinity", "g kg-1", vo(V_S))
      if (have(V_E)) call define(no, vel, d, "velocity across the edge, along +"//merge("x", "y", vel == "u")// &
                                 " of the model grid", "m s-1", vo(V_E))
      if (have(V_H)) call define(no, "ssh", [d(1), d(2), d(4)], "sea level", "m", vo(V_H))
      call check(nf90_put_att(no, nf90_global, "title", "ocean along the "//trim(opt%edge)// &
                              " edge, tools/ocean_edge_to_model"), "title")
      call check(nf90_enddef(no), "enddef")
      if (nz > 0) call check(nf90_put_var(no, vzo, z), "write depth")

      allocate (g(n, max(nz, 1)), g2(n, max(nz, 1)))
      nout = 0
      mean_h = 0.0_dp
      u_max = 0.0_dp
      t_last = -huge(1.0_dp)
      do ifile = 1, size(files)
         fname = trim(files(ifile))
         call check(nf90_open(fname, nf90_nowrite, nc), fname)
         do k = 1, NVAR
            if (.not. have(k)) cycle
            call extents(nc, trim(opt%var(k)), k /= V_H, nx, ny, nzk)
            if (nx /= nx0(k) .or. ny /= ny0(k) .or. (k /= V_H .and. nzk /= nz)) then
               call fail(fname//" is on another grid than the first file")
            end if
         end do
         call check(nf90_inq_varid(nc, trim(opt%time), vt), "variable "//trim(opt%time))
         if (text_att(nc, vt, "units") /= units .or. text_att(nc, vt, "calendar") /= calendar) then
            call fail(fname//" counts its time from another date or calendar than the first file")
         end if
         call check(nf90_inq_dimid(nc, trim(opt%time), dt_), "dimension "//trim(opt%time))
         call check(nf90_inquire_dimension(nc, dt_, len=nrec), "records")
         do irec = 1, nrec
            call check(nf90_get_var(nc, vt, time, start=[irec]), "read time")
            if (time <= t_last) call fail(fname//": the time does not increase")
            t_last = time
            nout = nout + 1
            call check(nf90_put_var(no, vto, [time], start=[nout], count=[1]), "write time")
            if (have(V_T)) then
               call line_of(nc, trim(opt%var(V_T)), .true., irec, nr(V_T), fname, g)
               if (opt%kelvin) g = g - 273.15_dp
               call need_range(g, -5.0_dp, 45.0_dp, fname//": a temperature outside [-5, 45] degC; is it in "// &
                               "kelvins (--kelvin yes)?")
               call put(no, vo(V_T), nout, vel == "v", g)
            end if
            if (have(V_S)) then
               call line_of(nc, trim(opt%var(V_S)), .true., irec, nr(V_S), fname, g)
               call need_range(g, 0.0_dp, 50.0_dp, fname//": a salinity outside [0, 50] g/kg")
               call put(no, vo(V_S), nout, vel == "v", g)
            end if
            if (have(V_E)) then
               call line_of(nc, trim(opt%var(V_E)), .true., irec, nr(V_E), fname, g)
               call line_of(nc, trim(opt%var(V_N)), .true., irec, nr(V_N), fname, g2)
               do k = 1, nz
                  g(:, k) = c_east*g(:, k) + c_north*g2(:, k)
               end do
               call need_range(g, -5.0_dp, 5.0_dp, fname//": a velocity above 5 m/s; is it in m/s?")
               u_max = max(u_max, maxval(abs(g)))
               call put(no, vo(V_E), nout, vel == "v", g)
            end if
            if (have(V_H)) then
               call line_of(nc, trim(opt%var(V_H)), .false., irec, nr(V_H), fname, g2(:, 1:1))
               call need_range(g2(:, 1:1), -20.0_dp, 20.0_dp, fname//": a sea level beyond 20 m; is it in m?")
               mean_h = mean_h + sum(g2(:, 1))/real(n, dp)
               call check(nf90_put_var(no, vo(V_H), reshape(g2(:, 1), [n1, n2, 1]), start=[1, 1, nout], &
                                       count=[n1, n2, 1]), "write ssh")
            end if
         end do
         call check(nf90_close(nc), "close")
      end do
      call check(nf90_close(no), "close "//p_out)
      if (nout == 0) call fail("the source files hold no record")
      write (output_unit, "(a,i0,a,i0,a,i0,a)") "ocean_edge_to_model: "//trim(opt%edge)//" edge, ", n, " cells, ", nz, &
         " levels, ", nout, " records"
      write (output_unit, "(a,f0.1,a)") "  largest distance to the nearest sea cell of the source: ", far/1000.0_dp, " km"
      if (have(V_H)) write (output_unit, "(a,f0.3,a)") "  mean sea level along the line: ", mean_h/real(nout, dp), &
         " m (the model rests at 0: see [ocean.obc_data] ssh_offset)"
      if (have(V_E)) write (output_unit, "(a,f0.3,a)") "  largest velocity across the edge: ", u_max, " m/s"
   end subroutine convert

   subroutine put(no, v, rec, along_x, g)
      !! Record `rec` of a variable on the levels, from `g(cell, level)`.
      integer, intent(in) :: no, v, rec
      logical, intent(in) :: along_x
      real(dp), intent(in) :: g(:, :)
      integer :: c(4)

      c = [size(g, 1), 1, size(g, 2), 1]
      if (.not. along_x) c(1:2) = [1, size(g, 1)]
      call check(nf90_put_var(no, v, reshape(g, c), start=[1, 1, 1, rec], count=c), "write")
   end subroutine put

   subroutine define(no, name, d, long, units, v)
      !! One output variable.
      integer, intent(in) :: no
      integer, intent(in) :: d(:)
      character(len=*), intent(in) :: name, long, units
      integer, intent(out) :: v
      call check(nf90_def_var(no, name, nf90_double, d, v), "define "//name)
      call check(nf90_put_att(no, v, "long_name", long), "long_name")
      call check(nf90_put_att(no, v, "units", units), "units")
   end subroutine define

   ! ------------------------------------------------------------------
   ! self-test: synthetic source, no data needed
   ! ------------------------------------------------------------------

   subroutine expect(ok, what)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: what
      if (.not. ok) call fail("selftest: "//what)
   end subroutine expect

   subroutine selftest()
      !! A grid turned by 30 degrees beside a 1 degree source across the date line, whose fields are linear in latitude
      !! and depth, in two files, with land in its corner and rock on the last level.
      integer, parameter :: NX = 12, NY = 8, SX = 20, SY = 16
      real(dp), parameter :: TURN = 30.0_dp*DEG
      type(opts_t) :: o
      real(dp) :: x(2*NX + 1, 2*NY + 1), y(2*NX + 1, 2*NY + 1), t(1, NY, 4, 3), s(1, NY, 4, 3), u(1, NY, 4, 3)
      real(dp) :: a, b, clat, w
      real(dp) :: h(1, NY, 3), vel_n(NX, 1, 4, 3), z(4), tt(3)
      character(len=:), allocatable :: units
      integer :: i, j, un, nc, v, v2
      integer :: d(2)

      clat = cos(66.0_dp*DEG)
      do j = 1, 2*NY + 1
         do i = 1, 2*NX + 1
            a = 0.05_dp*real(i - 1, dp)
            b = 0.05_dp*real(j - 1, dp)
            x(i, j) = 179.5_dp + (a*cos(TURN) - b*sin(TURN))/clat
            y(i, j) = -66.0_dp + a*sin(TURN) + b*cos(TURN)
         end do
      end do
      call check(nf90_create("sea_selftest_hgrid.nc", nf90_clobber, nc), "create")
      call check(nf90_def_dim(nc, "nxp", 2*NX + 1, d(1)), "nxp")
      call check(nf90_def_dim(nc, "nyp", 2*NY + 1, d(2)), "nyp")
      call check(nf90_def_var(nc, "x", nf90_double, d, v), "x")
      call check(nf90_def_var(nc, "y", nf90_double, d, v2), "y")
      call check(nf90_enddef(nc), "enddef")
      call check(nf90_put_var(nc, v, x), "x")
      call check(nf90_put_var(nc, v2, y), "y")
      call check(nf90_close(nc), "close")
      call write_source("sea_selftest_1.nc", SX, SY, [10.0_dp, 11.0_dp])
      call write_source("sea_selftest_2.nc", SX, SY, [12.0_dp])
      open (newunit=un, file="sea_selftest.txt", status="replace", action="write")
      write (un, "(a)") "sea_selftest_1.nc", "sea_selftest_2.nc"
      close (un)

      o%edge = "west"
      o%kelvin = .true.
      call convert("sea_selftest_hgrid.nc", "sea_selftest.txt", "sea_selftest_w.nc", o)
      call check(nf90_open("sea_selftest_w.nc", nf90_nowrite, nc), "open")
      call check(nf90_inq_varid(nc, "time", v), "time")
      units = text_att(nc, v, "units")
      call check(nf90_get_var(nc, v, tt), "time")
      call check(nf90_inq_varid(nc, "depth", v), "depth")
      call check(nf90_get_var(nc, v, z), "depth")
      call check(nf90_inq_varid(nc, "temp", v), "temp")
      call check(nf90_get_var(nc, v, t), "temp")
      call check(nf90_inq_varid(nc, "salt", v), "salt")
      call check(nf90_get_var(nc, v, s), "salt")
      call check(nf90_inq_varid(nc, "u", v), "u")
      call check(nf90_get_var(nc, v, u), "u")
      call check(nf90_inq_varid(nc, "ssh", v), "ssh")
      call check(nf90_get_var(nc, v, h), "ssh")
      call check(nf90_close(nc), "close")
      call expect(units == "days since 2010-01-01" .and. all(tt == [10.0_dp, 11.0_dp, 12.0_dp]), "the time axis is copied")
      call expect(all(z == [0.5_dp, 50.0_dp, 200.0_dp, 1000.0_dp]), "the depths are copied")
      do j = 1, NY
         ! the source: 2 + 0.5 (lat + 66) + 0.1 (day - 10) degC less 1 K per level
         call expect(all(abs(t(1, j, 1, :) - (2.0_dp + 0.5_dp*(y(2, 2*j) + 66.0_dp) + 0.1_dp*(tt - 10.0_dp))) < 1.0e-2_dp), &
                     "the temperature follows the source")
      end do
      call expect(all(abs(t(1, :, 1, :) - t(1, :, 2, :) - 1.0_dp) < 1.0e-9_dp), "and its levels")
      call expect(all(abs(t(1, :, 4, :) - t(1, :, 3, :)) < 1.0e-9_dp), "below the bottom the deepest value")
      call expect(all(abs(s - 34.5_dp) < 1.0e-9_dp) .and. all(abs(h + 1.5_dp) < 1.0e-9_dp), "no land value enters")
      ! 0.2 m/s to the east and 0.1 m/s to the north, on a grid turned by 30 degrees
      w = 0.2_dp*cos(TURN) + 0.1_dp*sin(TURN)
      call expect(all(abs(u - w) < 2.0e-3_dp), "the velocity across a west edge")

      o%edge = "north"
      o%var(V_H) = "none"
      o%var(V_T) = "none"
      call convert("sea_selftest_hgrid.nc", "sea_selftest.txt", "sea_selftest_n.nc", o)
      call check(nf90_open("sea_selftest_n.nc", nf90_nowrite, nc), "open")
      call expect(nf90_inq_varid(nc, "ssh", v) /= nf90_noerr .and. nf90_inq_varid(nc, "temp", v) /= nf90_noerr, &
                  "a variable that is 'none' is left out")
      call check(nf90_inq_varid(nc, "v", v), "v")
      call check(nf90_get_var(nc, v, vel_n), "v")
      call check(nf90_close(nc), "close")
      ! -0.013 m/s; the grid is turned a degree more at its north end, where the parallels are longer
      w = 0.1_dp*cos(TURN) - 0.2_dp*sin(TURN)
      call expect(all(abs(vel_n - w) < 6.0e-3_dp), "the velocity across a north edge")

      ! the opposite edges have the same positive direction
      o%edge = "south"
      call convert("sea_selftest_hgrid.nc", "sea_selftest.txt", "sea_selftest_s.nc", o)
      call check(nf90_open("sea_selftest_s.nc", nf90_nowrite, nc), "open")
      call check(nf90_inq_varid(nc, "v", v), "v")
      call check(nf90_get_var(nc, v, vel_n), "v")
      call check(nf90_close(nc), "close")
      call expect(all(abs(vel_n - w) < 6.0e-3_dp), "the velocity across a south edge")
      o%edge = "east"
      call convert("sea_selftest_hgrid.nc", "sea_selftest.txt", "sea_selftest_e.nc", o)
      call check(nf90_open("sea_selftest_e.nc", nf90_nowrite, nc), "open")
      call check(nf90_inq_varid(nc, "u", v), "u")
      call check(nf90_get_var(nc, v, u), "u")
      call check(nf90_close(nc), "close")
      w = 0.2_dp*cos(TURN) + 0.1_dp*sin(TURN)
      call expect(all(abs(u - w) < 6.0e-3_dp), "the velocity across an east edge")
      write (output_unit, "(a)") "ocean_edge_to_model: selftest passed"
   end subroutine selftest

   subroutine write_source(path, sx, sy, days)
      !! 1 degree source with 1-D coordinates and the names of GLORYS12; the cells west of 174 E are land, the last
      !! level is rock.
      character(len=*), intent(in) :: path
      integer, intent(in) :: sx, sy
      real(dp), intent(in) :: days(:)
      real(dp) :: lon(sx), lat(sy), f(sx, sy, 4, size(days), 4), h(sx, sy, size(days))
      character(len=6), parameter :: NAMES(4) = [character(len=6) :: "thetao", "so", "uo", "vo"]
      integer :: nc, i, j, k, m
      integer, parameter :: NV = 9
      integer :: d(4), v(NV)

      do i = 1, sx
         lon(i) = 170.5_dp + real(i - 1, dp)
         if (lon(i) > 180.0_dp) lon(i) = lon(i) - 360.0_dp
      end do
      do j = 1, sy
         lat(j) = -72.5_dp + real(j - 1, dp)
      end do
      f(:, :, :, :, 2) = 34.5_dp
      f(:, :, :, :, 3) = 0.2_dp
      f(:, :, :, :, 4) = 0.1_dp
      do m = 1, size(days)
         do k = 1, 4
            do j = 1, sy
               f(:, j, k, m, 1) = 275.15_dp + 0.5_dp*(lat(j) + 66.0_dp) + 0.1_dp*(days(m) - 10.0_dp) - real(k - 1, dp)
            end do
         end do
      end do
      h = -1.5_dp
      f(1:4, :, :, :, :) = 1.0e20_dp
      f(:, :, 4, :, :) = 1.0e20_dp
      h(1:4, :, :) = 1.0e20_dp
      call check(nf90_create(path, nf90_clobber, nc), "create")
      call check(nf90_def_dim(nc, "longitude", sx, d(1)), "longitude")
      call check(nf90_def_dim(nc, "latitude", sy, d(2)), "latitude")
      call check(nf90_def_dim(nc, "depth", 4, d(3)), "depth")
      call check(nf90_def_dim(nc, "time", size(days), d(4)), "time")
      call check(nf90_def_var(nc, "longitude", nf90_double, [d(1)], v(1)), "longitude")
      call check(nf90_def_var(nc, "latitude", nf90_double, [d(2)], v(2)), "latitude")
      call check(nf90_def_var(nc, "depth", nf90_double, [d(3)], v(3)), "depth")
      call check(nf90_def_var(nc, "time", nf90_double, [d(4)], v(4)), "time")
      call check(nf90_put_att(nc, v(4), "units", "days since 2010-01-01"), "units")
      do k = 1, 4
         call check(nf90_def_var(nc, trim(NAMES(k)), nf90_double, d, v(4 + k)), trim(NAMES(k)))
      end do
      call check(nf90_def_var(nc, "zos", nf90_double, [d(1), d(2), d(4)], v(9)), "zos")
      do k = 5, 9
         call check(nf90_put_att(nc, v(k), "_FillValue", 1.0e20_dp), "_FillValue")
      end do
      call check(nf90_enddef(nc), "enddef")
      call check(nf90_put_var(nc, v(1), lon), "longitude")
      call check(nf90_put_var(nc, v(2), lat), "latitude")
      call check(nf90_put_var(nc, v(3), [0.5_dp, 50.0_dp, 200.0_dp, 1000.0_dp]), "depth")
      call check(nf90_put_var(nc, v(4), days), "time")
      do k = 1, 4
         call check(nf90_put_var(nc, v(4 + k), f(:, :, :, :, k)), trim(NAMES(k)))
      end do
      call check(nf90_put_var(nc, v(9), h), "zos")
      call check(nf90_close(nc), "close")
   end subroutine write_source

end program ocean_edge_to_model
