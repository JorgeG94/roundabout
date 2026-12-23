!! Satellite landfast-ice maps -> landfast fraction on the model grid (offline helper).
! allow(S901)
program ice_fastmap_to_model
   !! Offline preprocessing helper for `[ocean.ice_fast] map_file`. Not part of the model, which reads the map only
   !! from a file already on its grid with a value in [0, 1] on every cell.
   !!
   !! Input: classified maps `class(x, y, time)` with 2-D pixel latitudes and longitudes, such as the 1 km, 15-day maps
   !! of Fraser et al. (2020), https://doi.org/10.26179/5d267d1ceb60c. Variable names and class values have NO default:
   !! read them off the file (`ncdump -h`); a wrong guess gives a plausible map.
   !!
   !! Each pixel goes to the model T cell that holds its centre. The fraction of a cell is its `--fast` pixels over its
   !! pixels not in `--land`, weighted by `--area-var` if given. A cell without a sea pixel takes the mean of its
   !! neighbours that have one (`--fill` passes), else 0. The output axis is `seconds since --start-date`, the
   !! `[time] start_date` of the run, from the CF units of the source, or from `--first-date` and `--step-days`:
   !! record n is then at `first-date + n*step-days` through ALL files, so give the mean spacing (24 maps a year
   !! are 15.21875 days apart, not 15). A date may carry a time of day, `"YYYY-MM-DD hh:mm:ss"`.
   !! It prints the mean landfast area per sector as mapped, on the model grid, and at or above `--threshold`, all
   !! three over the SEA area of the cells that hold a sea pixel (land and filled cells are not in them).
   !!
   !! Arguments (positional): hgrid.nc filelist.txt out.nc
   !!    `filelist.txt`: one source file per line, in time order.
   !! Required: --var NAME --lat-var NAME --lon-var NAME --fast V[,V...] --land V[,V...] --start-date YYYY-MM-DD
   !! Options:  --time-name NAME (default time) --area-var NAME (pixel areas in m2) --threshold F (default 0.5) --fill N (default 2)
   !!           --first-date YYYY-MM-DD --step-days D --out-var NAME (default fast_frac)
   !!           --selftest (no other argument)
   use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
   use netcdf, only: nf90_open, nf90_close, nf90_create, nf90_enddef, nf90_noerr, nf90_nowrite, nf90_clobber, &
                     nf90_64bit_offset, nf90_double, nf90_float, nf90_int, nf90_global, nf90_unlimited, nf90_inq_varid, &
                     nf90_inq_dimid, nf90_inquire_dimension, nf90_inquire_variable, nf90_get_var, nf90_put_var, &
                     nf90_def_dim, nf90_def_var, nf90_put_att, nf90_get_att, nf90_strerror
   implicit none

   integer, parameter :: dp = real64
   real(dp), parameter :: PI = acos(-1.0_dp)
   real(dp), parameter :: DEG = PI/180.0_dp
   real(dp), parameter :: R_EARTH = 6.378e6_dp
   integer, parameter :: NSECT = 5
   integer, parameter :: MAX_DIMS = 8          !! most dimensions a map variable may have
   integer, parameter :: MSG_LEN = 256
   character(len=24), parameter :: SECT(NSECT) = [character(len=24) :: "Weddell 60W-20E", "Indian 20E-90E", &
                                                                     "West Pacific 90E-160E", "Ross 160E-130W", "Amundsen 130W-60W"]

   type :: point_index_t
      !! Nearest-neighbour index over unit vectors: a cubic bin grid, CSR bin lists.
      integer :: nb = 0
      integer :: n = 0
      integer, allocatable :: bstart(:), ids(:)
      real(dp), allocatable :: v(:, :)
      real(dp) :: rmax = huge(1.0_dp)
         !! Chord beyond which the nearest point is of no interest (no cell reaches that far).
   end type point_index_t

   type :: opts_t
      character(len=64) :: var = "", lat = "", lon = "", area = "", time = "time", out = "fast_frac"
      character(len=32) :: start_date = "", first_date = ""
      integer, allocatable :: fast(:), land(:)
      real(dp) :: threshold = 0.5_dp
      real(dp) :: step_days = 0.0_dp
      integer :: fill = 2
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
   if (nargs < 3) then
      write (error_unit, "(a)") "usage: ice_fastmap_to_model hgrid.nc filelist.txt out.nc --var NAME --lat-var NAME "// &
         "--lon-var NAME --fast V[,V] --land V[,V] --start-date YYYY-MM-DD [--time-name NAME] [--area-var NAME] "// &
         "[--threshold F] [--fill N] [--first-date YYYY-MM-DD --step-days D] [--out-var NAME] | --selftest"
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
      case ("--var")
         opt%var = trim(val)
      case ("--lat-var")
         opt%lat = trim(val)
      case ("--lon-var")
         opt%lon = trim(val)
      case ("--area-var")
         opt%area = trim(val)
      case ("--time-name")
         opt%time = trim(val)
      case ("--out-var")
         opt%out = trim(val)
      case ("--fast")
         opt%fast = int_list(trim(val))
      case ("--land")
         opt%land = int_list(trim(val))
      case ("--start-date")
         opt%start_date = trim(val)
      case ("--first-date")
         opt%first_date = trim(val)
      case ("--step-days")
         read (val, *) opt%step_days
      case ("--threshold")
         read (val, *) opt%threshold
      case ("--fill")
         read (val, *) opt%fill
      case default
         call fail("unknown option: "//trim(arg))
      end select
   end do
   if (opt%var == "" .or. opt%lat == "" .or. opt%lon == "" .or. .not. allocated(opt%fast) .or. &
       .not. allocated(opt%land) .or. opt%start_date == "") then
      call fail("--var, --lat-var, --lon-var, --fast, --land and --start-date are required (see ncdump -h of a source file)")
   end if
   call convert(trim(p_hgrid), trim(p_list), trim(p_out), opt)

contains

   subroutine check(status, what)
      integer, intent(in) :: status
      character(len=*), intent(in) :: what
      if (status /= nf90_noerr) call fail(what//": "//trim(nf90_strerror(status)))
   end subroutine check

   subroutine fail(msg)
      character(len=*), intent(in) :: msg
      write (error_unit, "(a)") "ice_fastmap_to_model: "//msg
      stop 1
   end subroutine fail

   function int_list(str) result(v)
      !! "4,5,6" as integers.
      character(len=*), intent(in) :: str
      integer, allocatable :: v(:)
      integer :: n, k, ios
      character(len=MSG_LEN) :: msg
      n = 1
      do k = 1, len(str)
         if (str(k:k) == ",") n = n + 1
      end do
      allocate (v(n))
      read (str, *, iostat=ios, iomsg=msg) v
      if (ios /= 0) call fail("not a list of integers: "//str//" ("//trim(msg)//")")
   end function int_list

   function civil_day(date) result(d)
      !! Days since 1970-01-01 (proleptic Gregorian) of the leading `YYYY-MM-DD` of `date`.
      character(len=*), intent(in) :: date
      integer :: d
      integer :: y, m, dd, era, yoe, doy, p1, p2, ios1, ios2, ios3
      character(len=MSG_LEN) :: msg
      p1 = index(date, "-")
      p2 = p1 + index(date(p1 + 1:), "-")
      if (p1 < 2 .or. p2 <= p1) call fail("not a date (YYYY-MM-DD): "//trim(date))
      read (date(1:p1 - 1), *, iostat=ios1, iomsg=msg) y
      read (date(p1 + 1:p2 - 1), *, iostat=ios2, iomsg=msg) m
      read (date(p2 + 1:min(p2 + 2, len(date))), *, iostat=ios3, iomsg=msg) dd
      if (ios1 /= 0 .or. ios2 /= 0 .or. ios3 /= 0) call fail("not a date (YYYY-MM-DD): "//trim(date))
      if (.not. valid_date(y, m, dd)) call fail("no such day: "//trim(date))
      if (m <= 2) y = y - 1
      era = merge(y, y - 399, y >= 0)/400
      yoe = y - era*400
      doy = (153*(m + merge(-3, 9, m > 2)) + 2)/5 + dd - 1
      d = era*146097 + yoe*365 + yoe/4 - yoe/100 + doy - 719468
   end function civil_day

   pure function valid_date(y, m, d) result(ok)
      !! `y-m-d` is a day of the proleptic Gregorian calendar.
      integer, intent(in) :: y, m, d
      logical :: ok
      integer, parameter :: NMONTH = 12
      integer, parameter :: MDAYS(NMONTH) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
      integer :: last
      ok = .false.
      if (m < 1 .or. m > NMONTH) return
      last = MDAYS(m)
      if (m == 2 .and. modulo(y, 4) == 0 .and. (modulo(y, 100) /= 0 .or. modulo(y, 400) == 0)) last = 29
      ok = d >= 1 .and. d <= last
   end function valid_date

   function day_of(date) result(day)
      !! Days since 1970-01-01 of `YYYY-MM-DD[ hh:mm[:ss]]`, the time of day included.
      character(len=*), intent(in) :: date
      real(dp) :: day
      integer :: c, i0, i1, k, h, mi, ios
      real(dp) :: s
      character(len=len(date)) :: tod
      character(len=MSG_LEN) :: msg
      day = real(civil_day(date), dp)
      c = index(date, ":")
      if (c == 0) return
      i0 = c
      do while (i0 > 1)
         if (verify(date(i0 - 1:i0 - 1), "0123456789") /= 0) exit
         i0 = i0 - 1
      end do
      i1 = c
      do while (i1 < len(date))
         if (verify(date(i1 + 1:i1 + 1), "0123456789:.") /= 0) exit
         i1 = i1 + 1
      end do
      tod = date(i0:i1)
      do k = 1, len(tod)
         if (tod(k:k) == ":") tod(k:k) = " "
      end do
      s = 0.0_dp
      if (index(date(c + 1:i1), ":") > 0) then
         read (tod, *, iostat=ios, iomsg=msg) h, mi, s
      else
         read (tod, *, iostat=ios, iomsg=msg) h, mi
      end if
      if (ios /= 0) call fail("unreadable time of day: "//trim(date)//" ("//trim(msg)//")")
      if (h < 0 .or. h > 24 .or. mi > 59 .or. s >= 60.0_dp) call fail("no such time of day: "//trim(date))
      day = day + real(h, dp)/24.0_dp + real(mi, dp)/1440.0_dp + s/86400.0_dp
   end function day_of

   subroutine time_units(units, scale, day0)
      !! CF `units` as seconds per unit and the reference day (since 1970-01-01, with its time of day).
      character(len=*), intent(in) :: units
      real(dp), intent(out) :: scale, day0
      integer :: k
      k = index(units, " since ")
      if (k == 0) call fail("time units without 'since' ('"//trim(units)//"'): give --first-date and --step-days")
      select case (units(1:min(3, k - 1)))
      case ("day")
         scale = 86400.0_dp
      case ("hou")
         scale = 3600.0_dp
      case ("min")
         scale = 60.0_dp
      case ("sec")
         scale = 1.0_dp
      case default
         call fail("unknown time units '"//trim(units)//"': give --first-date and --step-days")
      end select
      day0 = day_of(trim(adjustl(units(k + 7:))))
   end subroutine time_units

   ! ====================================================================
   ! geometry (the point location of tools/om_runoff_to_model.f90)
   ! ====================================================================

   pure function unit_vec(lon, lat) result(v)
      !! Unit vector of a (lon, lat) in degrees.
      real(dp), intent(in) :: lon, lat
      real(dp) :: v(3)
      v = [cos(lat*DEG)*cos(lon*DEG), cos(lat*DEG)*sin(lon*DEG), sin(lat*DEG)]
   end function unit_vec

   pure function cross3(a, b) result(c)
      real(dp), intent(in) :: a(3), b(3)
      real(dp) :: c(3)
      c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
   end function cross3

   pure function bin_of(x, nb) result(b)
      real(dp), intent(in) :: x
      integer, intent(in) :: nb
      integer :: b
      b = min(nb, max(1, int(floor((x + 1.0_dp)*0.5_dp*real(nb, dp))) + 1))
   end function bin_of

   subroutine build_index(idx, n, v)
      !! Index `n` unit vectors `v(3, n)`.
      type(point_index_t), intent(out) :: idx
      integer, intent(in) :: n
      real(dp), intent(in) :: v(3, n)
      integer :: nb, k, b, ix, iy, iz
      integer, allocatable :: cnt(:), pos(:)

      idx%n = n
      nb = max(2, min(200, nint((real(max(n, 1), dp)/4.0_dp)**(1.0_dp/3.0_dp)) + 1))
      idx%nb = nb
      allocate (idx%v(3, n), idx%bstart(nb*nb*nb + 1), idx%ids(n), cnt(nb*nb*nb), pos(nb*nb*nb))
      idx%v = v
      cnt = 0
      do k = 1, n
         ix = bin_of(v(1, k), nb)
         iy = bin_of(v(2, k), nb)
         iz = bin_of(v(3, k), nb)
         b = ix + (iy - 1)*nb + (iz - 1)*nb*nb
         cnt(b) = cnt(b) + 1
      end do
      idx%bstart(1) = 1
      do b = 1, nb*nb*nb
         idx%bstart(b + 1) = idx%bstart(b) + cnt(b)
      end do
      pos = idx%bstart(1:nb*nb*nb)
      do k = 1, n
         ix = bin_of(v(1, k), nb)
         iy = bin_of(v(2, k), nb)
         iz = bin_of(v(3, k), nb)
         b = ix + (iy - 1)*nb + (iz - 1)*nb*nb
         idx%ids(pos(b)) = k
         pos(b) = pos(b) + 1
      end do
   end subroutine build_index

   function nearest_point(idx, q) result(ibest)
      !! Index (into the points handed to `build_index`) of the point nearest to unit vector `q`, 0 when the search
      !! passes the chord `idx%rmax` without one.
      type(point_index_t), intent(in) :: idx
      real(dp), intent(in) :: q(3)
      integer :: ibest
      integer :: nb, bx, by, bz, r, dx, dy, dz, ix, iy, iz, b, m, k
      real(dp) :: best, d2, binw

      nb = idx%nb
      binw = 2.0_dp/real(nb, dp)
      bx = bin_of(q(1), nb)
      by = bin_of(q(2), nb)
      bz = bin_of(q(3), nb)
      ibest = 0
      best = huge(1.0_dp)
      do r = 0, nb
         if (ibest > 0) then
            if (real(r - 1, dp)*binw > sqrt(best)) exit
         end if
         if (real(r - 1, dp)*binw > idx%rmax) exit
         do dz = -r, r
            iz = bz + dz
            if (iz < 1 .or. iz > nb) cycle
            do dy = -r, r
               iy = by + dy
               if (iy < 1 .or. iy > nb) cycle
               do dx = -r, r
                  if (max(abs(dx), abs(dy), abs(dz)) /= r) cycle
                  ix = bx + dx
                  if (ix < 1 .or. ix > nb) cycle
                  b = ix + (iy - 1)*nb + (iz - 1)*nb*nb
                  do m = idx%bstart(b), idx%bstart(b + 1) - 1
                     k = idx%ids(m)
                     d2 = sum((idx%v(:, k) - q)**2)
                     if (d2 < best) then
                        best = d2
                        ibest = k
                     end if
                  end do
               end do
            end do
         end do
      end do
   end function nearest_point

   function quad_contains(c4, q) result(inside)
      !! `.true.` when unit vector `q` lies inside the quadrilateral of the four unit-vector corners
      !! `c4(:, 1:4)` (in order around the cell), judged in the gnomonic projection onto the tangent
      !! plane at the corners' mean direction.
      real(dp), intent(in) :: c4(3, 4), q(3)
      logical :: inside
      real(dp) :: c(3), e1(3), e2(3), p(2), a(2, 4), ref(3)
      real(dp) :: s, cr
      integer :: k, k2, npos, nneg

      c = sum(c4, dim=2)
      c = c/sqrt(sum(c**2))
      inside = .false.
      s = dot_product(q, c)
      if (s <= 0.0_dp) return
      if (abs(c(3)) < 0.9_dp) then
         ref = [0.0_dp, 0.0_dp, 1.0_dp]
      else
         ref = [1.0_dp, 0.0_dp, 0.0_dp]
      end if
      e1 = cross3(ref, c)
      e1 = e1/sqrt(sum(e1**2))
      e2 = cross3(c, e1)
      do k = 1, 4
         s = dot_product(c4(:, k), c)
         a(1, k) = dot_product(c4(:, k), e1)/s
         a(2, k) = dot_product(c4(:, k), e2)/s
      end do
      s = dot_product(q, c)
      p(1) = dot_product(q, e1)/s
      p(2) = dot_product(q, e2)/s
      npos = 0
      nneg = 0
      do k = 1, 4
         k2 = mod(k, 4) + 1
         cr = (a(1, k2) - a(1, k))*(p(2) - a(2, k)) - (a(2, k2) - a(2, k))*(p(1) - a(1, k))
         if (cr > 0.0_dp) npos = npos + 1
         if (cr < 0.0_dp) nneg = nneg + 1
      end do
      inside = (npos == 0 .or. nneg == 0)
   end function quad_contains

   subroutine cell_corners(sg_x, sg_y, nx, ny, i, j, c4)
      !! The four corners (SW, SE, NE, NW) of T cell `(i, j)` as unit vectors, from the supergrid
      !! nodes `(2i - 1 .. 2i + 1, 2j - 1 .. 2j + 1)`.
      integer, intent(in) :: nx, ny, i, j
      real(dp), intent(in) :: sg_x(2*nx + 1, 2*ny + 1), sg_y(2*nx + 1, 2*ny + 1)
      real(dp), intent(out) :: c4(3, 4)
      c4(:, 1) = unit_vec(sg_x(2*i - 1, 2*j - 1), sg_y(2*i - 1, 2*j - 1))
      c4(:, 2) = unit_vec(sg_x(2*i + 1, 2*j - 1), sg_y(2*i + 1, 2*j - 1))
      c4(:, 3) = unit_vec(sg_x(2*i + 1, 2*j + 1), sg_y(2*i + 1, 2*j + 1))
      c4(:, 4) = unit_vec(sg_x(2*i - 1, 2*j + 1), sg_y(2*i - 1, 2*j + 1))
   end subroutine cell_corners

   function locate(idx, sg_x, sg_y, nx, ny, q, periodic) result(cell)
      !! Flat index (`i + (j - 1) nx`) of the model T cell holding unit vector `q`: the nearest
      !! centre's quadrilateral, then its eight grid neighbours' (wrapping in i when `periodic`),
      !! else that nearest centre if `q` is within two cell radii of it; `0` (OUTSIDE the domain)
      !! beyond that.  The radius test, not the quadrilateral test, decides "outside", so a point
      !! the planar quadrilaterals miss near a fold, a pole or a seam is still placed.
      type(point_index_t), intent(in) :: idx
      integer, intent(in) :: nx, ny
      real(dp), intent(in) :: sg_x(2*nx + 1, 2*ny + 1), sg_y(2*nx + 1, 2*ny + 1)
      real(dp), intent(in) :: q(3)
      logical, intent(in) :: periodic
      integer :: cell
      integer :: k0, i0, j0, di, dj, i, j, k
      real(dp) :: rfar2, d2
      real(dp) :: c4(3, 4), ctr(3)

      k0 = nearest_point(idx, q)
      cell = k0
      if (k0 == 0) return
      i0 = mod(k0 - 1, nx) + 1
      j0 = (k0 - 1)/nx + 1
      call cell_corners(sg_x, sg_y, nx, ny, i0, j0, c4)
      if (quad_contains(c4, q)) return
      do dj = -1, 1
         do di = -1, 1
            if (di == 0 .and. dj == 0) cycle
            i = i0 + di
            j = j0 + dj
            if (periodic) i = modulo(i - 1, nx) + 1
            if (i < 1 .or. i > nx .or. j < 1 .or. j > ny) cycle
            call cell_corners(sg_x, sg_y, nx, ny, i, j, c4)
            if (quad_contains(c4, q)) then
               cell = i + (j - 1)*nx
               return
            end if
         end do
      end do
      call cell_corners(sg_x, sg_y, nx, ny, i0, j0, c4)
      ctr = unit_vec(sg_x(2*i0, 2*j0), sg_y(2*i0, 2*j0))
      rfar2 = 0.0_dp
      do k = 1, 4
         rfar2 = max(rfar2, sum((c4(:, k) - ctr)**2))
      end do
      d2 = sum((q - ctr)**2)
      if (d2 > 4.0_dp*rfar2) cell = 0
   end function locate

   function grid_is_periodic(sg_x, sg_y, nxp, nyp) result(per)
      !! The mosaic closes on itself in i (first and last node columns coincide on the sphere).
      integer, intent(in) :: nxp, nyp
      real(dp), intent(in) :: sg_x(nxp, nyp), sg_y(nxp, nyp)
      logical :: per
      integer :: j
      per = .true.
      do j = 1, nyp
         if (sum((unit_vec(sg_x(1, j), sg_y(1, j)) - unit_vec(sg_x(nxp, j), sg_y(nxp, j)))**2) > 1.0e-18_dp) per = .false.
      end do
   end function grid_is_periodic

   subroutine read_supergrid(path, nx, ny, sg_x, sg_y, area_sg)
      character(len=*), intent(in) :: path
      integer, intent(out) :: nx, ny
      real(dp), allocatable, intent(out) :: sg_x(:, :), sg_y(:, :), area_sg(:, :)
      integer :: nc, vid, did, nxp, nyp

      call check(nf90_open(path, nf90_nowrite, nc), "open "//path)
      call check(nf90_inq_dimid(nc, "nxp", did), "nxp")
      call check(nf90_inquire_dimension(nc, did, len=nxp), "nxp len")
      call check(nf90_inq_dimid(nc, "nyp", did), "nyp")
      call check(nf90_inquire_dimension(nc, did, len=nyp), "nyp len")
      nx = (nxp - 1)/2
      ny = (nyp - 1)/2
      allocate (sg_x(nxp, nyp), sg_y(nxp, nyp), area_sg(2*nx, 2*ny))
      call check(nf90_inq_varid(nc, "x", vid), "x")
      call check(nf90_get_var(nc, vid, sg_x), "read x")
      call check(nf90_inq_varid(nc, "y", vid), "y")
      call check(nf90_get_var(nc, vid, sg_y), "read y")
      call check(nf90_inq_varid(nc, "area", vid), "area (the supergrid cell areas, m2)")
      call check(nf90_get_var(nc, vid, area_sg), "read area")
      call check(nf90_close(nc), "close hgrid")
   end subroutine read_supergrid

   ! ====================================================================
   ! the conversion
   ! ====================================================================

   subroutine read_list(path, files)
      character(len=*), intent(in) :: path
      character(len=1024), allocatable, intent(out) :: files(:)
      character(len=1024) :: line
      character(len=MSG_LEN) :: msg
      integer :: u, ios, n, pass

      do pass = 1, 2
         open (newunit=u, file=path, status="old", action="read", iostat=ios, iomsg=msg)
         if (ios /= 0) call fail("cannot open "//path//" ("//trim(msg)//")")
         n = 0
         do
            read (u, "(a)", iostat=ios, iomsg=msg) line
            if (ios /= 0) exit
            if (len_trim(line) == 0) cycle
            n = n + 1
            if (pass == 2) files(n) = adjustl(line)
         end do
         close (u)
         if (n == 0) call fail(path//" lists no file")
         if (pass == 1) allocate (files(n))
      end do
   end subroutine read_list

   subroutine source_shape(path, opt, npx, npy, nt)
      character(len=*), intent(in) :: path
      type(opts_t), intent(in) :: opt
      integer, intent(out) :: npx, npy, nt
      integer :: nc, vid, nd
      integer :: dims(MAX_DIMS)

      call check(nf90_open(path, nf90_nowrite, nc), "open "//path)
      call check(nf90_inq_varid(nc, trim(opt%var), vid), "variable "//trim(opt%var)//" in "//path)
      call check(nf90_inquire_variable(nc, vid, ndims=nd, dimids=dims), "inquire "//trim(opt%var))
      if (nd /= 2 .and. nd /= 3) call fail(trim(opt%var)//" must be (x, y) or (x, y, time)")
      call check(nf90_inquire_dimension(nc, dims(1), len=npx), "dim")
      call check(nf90_inquire_dimension(nc, dims(2), len=npy), "dim")
      nt = 1
      if (nd == 3) call check(nf90_inquire_dimension(nc, dims(3), len=nt), "dim")
      call check(nf90_close(nc), "close")
   end subroutine source_shape

   subroutine read_pixel_field(nc, name, npx, npy, f)
      !! A field `(x, y)` on the pixels of the map; any other shape stops the run (1-D coordinates would be read
      !! into one column and leave the rest undefined).
      integer, intent(in) :: nc, npx, npy
      character(len=*), intent(in) :: name
      real(dp), intent(out) :: f(npx, npy)
      integer :: vid, nd, n1, n2
      integer :: dims(MAX_DIMS)

      call check(nf90_inq_varid(nc, name, vid), "variable "//name)
      call check(nf90_inquire_variable(nc, vid, ndims=nd), "inquire "//name)
      if (nd /= 2) call fail(name//" must be 2-D, one value per pixel of the map")
      call check(nf90_inquire_variable(nc, vid, dimids=dims(1:2)), "inquire "//name)
      call check(nf90_inquire_dimension(nc, dims(1), len=n1), "dim")
      call check(nf90_inquire_dimension(nc, dims(2), len=n2), "dim")
      if (n1 /= npx .or. n2 /= npy) call fail(name//" does not have the shape of the map")
      call check(nf90_get_var(nc, vid, f), "read "//name)
   end subroutine read_pixel_field

   subroutine pixel_cells(path, opt, npx, npy, idx, sg_x, sg_y, nx, ny, periodic, cell, weight)
      !! The model cell of every pixel (0 outside the domain) and its weight.
      character(len=*), intent(in) :: path
      type(opts_t), intent(in) :: opt
      integer, intent(in) :: npx, npy, nx, ny
      type(point_index_t), intent(in) :: idx
      real(dp), intent(in) :: sg_x(2*nx + 1, 2*ny + 1), sg_y(2*nx + 1, 2*ny + 1)
      logical, intent(in) :: periodic
      integer, intent(out) :: cell(npx, npy)
      real(dp), intent(out) :: weight(npx, npy)
      real(dp), allocatable :: lat(:, :), lon(:, :)
      integer :: nc, i, j

      allocate (lat(npx, npy), lon(npx, npy))
      call check(nf90_open(path, nf90_nowrite, nc), "open "//path)
      call read_pixel_field(nc, trim(opt%lat), npx, npy, lat)
      call read_pixel_field(nc, trim(opt%lon), npx, npy, lon)
      weight = 1.0_dp
      if (opt%area /= "") call read_pixel_field(nc, trim(opt%area), npx, npy, weight)
      call check(nf90_close(nc), "close")
      if (any(abs(lat) > 90.0_dp) .or. any(abs(lon) > 360.0_dp)) then
         call fail(trim(opt%lat)//" or "//trim(opt%lon)//" is not in degrees everywhere")
      end if
      do j = 1, npy
         do i = 1, npx
            cell(i, j) = locate(idx, sg_x, sg_y, nx, ny, unit_vec(lon(i, j), lat(i, j)), periodic)
         end do
      end do
   end subroutine pixel_cells

   subroutine fill_empty(frac, seen, nx, ny, periodic, npass)
      !! Cells without a sea pixel take the mean of their edge neighbours that have a value, `npass` times.
      integer, intent(in) :: nx, ny, npass
      real(dp), intent(inout) :: frac(nx, ny)
      logical, intent(in) :: seen(nx, ny)
      logical, intent(in) :: periodic
      logical :: have(nx, ny), next(nx, ny)
      real(dp) :: s
      integer :: p, i, j, k, ii, jj, n
      integer, parameter :: DI(4) = [1, -1, 0, 0], DJ(4) = [0, 0, 1, -1]

      have = seen
      do p = 1, npass
         next = have
         do j = 1, ny
            do i = 1, nx
               if (have(i, j)) cycle
               s = 0.0_dp
               n = 0
               do k = 1, 4
                  ii = i + DI(k)
                  jj = j + DJ(k)
                  if (periodic) ii = modulo(ii - 1, nx) + 1
                  if (ii < 1 .or. ii > nx .or. jj < 1 .or. jj > ny) cycle
                  if (.not. have(ii, jj)) cycle
                  s = s + frac(ii, jj)
                  n = n + 1
               end do
               if (n > 0) then
                  frac(i, j) = s/real(n, dp)
                  next(i, j) = .true.
               end if
            end do
         end do
         have = next
      end do
   end subroutine fill_empty

   pure function sector(lon) result(isect)
      !! Antarctic sector (the usual five) of a longitude in degrees.
      real(dp), intent(in) :: lon
      integer :: isect
      real(dp) :: l
      l = modulo(lon + 60.0_dp, 360.0_dp)
      if (l < 80.0_dp) then
         isect = 1
      else if (l < 150.0_dp) then
         isect = 2
      else if (l < 220.0_dp) then
         isect = 3
      else if (l < 290.0_dp) then
         isect = 4
      else
         isect = 5
      end if
   end function sector

   subroutine convert(p_hgrid, p_list, p_out, opt, report)
      !! The whole conversion. `report(sector, column)`, sector 0 the total, is the printed table [km2].
      character(len=*), intent(in) :: p_hgrid, p_list, p_out
      type(opts_t), intent(in) :: opt
      real(dp), intent(out), optional :: report(0:NSECT, 3)
      character(len=1024), allocatable :: files(:)
      real(dp), allocatable :: sg_x(:, :), sg_y(:, :), area_sg(:, :), v(:, :), weight(:, :), area_t(:, :)
      real(dp), allocatable :: wsea(:, :), wfast(:, :), wall(:, :), frac(:, :), ts(:)
      integer, allocatable :: cell(:, :), cls(:, :)
      logical, allocatable :: is_fast(:, :), is_land(:, :), seen(:, :)
      type(point_index_t) :: idx
      real(dp) :: c4(3, 4), rep(0:NSECT, 3)
      real(dp) :: scale, day0, day_start, t, tprev, pix_total, a
      integer :: nx, ny, npx, npy, qx, qy, nt, f, r, i, j, k, c, nc, vid, vt, ncout, d1, d2, d3, v_t, v_f, nout, st, s
      integer :: nempty
      logical :: periodic, by_step
      character(len=256) :: units

      call read_supergrid(p_hgrid, nx, ny, sg_x, sg_y, area_sg)
      periodic = grid_is_periodic(sg_x, sg_y, 2*nx + 1, 2*ny + 1)
      allocate (v(3, nx*ny), area_t(nx, ny), wsea(nx, ny), wfast(nx, ny), wall(nx, ny), frac(nx, ny), seen(nx, ny))
      do j = 1, ny
         do i = 1, nx
            v(:, i + (j - 1)*nx) = unit_vec(sg_x(2*i, 2*j), sg_y(2*i, 2*j))
            area_t(i, j) = sum(area_sg(2*i - 1:2*i, 2*j - 1:2*j))
         end do
      end do
      call build_index(idx, nx*ny, v)
      a = 0.0_dp
      do j = 1, ny
         do i = 1, nx
            call cell_corners(sg_x, sg_y, nx, ny, i, j, c4)
            do k = 1, 4
               a = max(a, sum((c4(:, k) - v(:, i + (j - 1)*nx))**2))
            end do
         end do
      end do
      idx%rmax = 2.0_dp*sqrt(a)      ! `locate` drops a pixel beyond two radii of its cell
      call read_list(p_list, files)
      call source_shape(trim(files(1)), opt, npx, npy, nt)
      allocate (cell(npx, npy), weight(npx, npy), cls(npx, npy), is_fast(npx, npy), is_land(npx, npy))
      call pixel_cells(trim(files(1)), opt, npx, npy, idx, sg_x, sg_y, nx, ny, periodic, cell, weight)
      if (all(cell == 0)) call fail("no pixel of the map falls in the model domain")
      wall = 0.0_dp
      do j = 1, npy
         do i = 1, npx
            c = cell(i, j)
            if (c > 0) wall(mod(c - 1, nx) + 1, (c - 1)/nx + 1) = wall(mod(c - 1, nx) + 1, (c - 1)/nx + 1) + weight(i, j)
         end do
      end do
      day_start = day_of(trim(opt%start_date))

      call check(nf90_create(p_out, ior(nf90_clobber, nf90_64bit_offset), ncout), "create "//p_out)
      call check(nf90_def_dim(ncout, "x", nx, d1), "def x")
      call check(nf90_def_dim(ncout, "y", ny, d2), "def y")
      call check(nf90_def_dim(ncout, "time", nf90_unlimited, d3), "def time")
      call check(nf90_def_var(ncout, "time", nf90_double, [d3], v_t), "def time var")
      call check(nf90_put_att(ncout, v_t, "units", "seconds since "//trim(opt%start_date)// &
                              trim(merge(" 00:00:00", "         ", index(opt%start_date, ":") == 0))), "att")
      call check(nf90_def_var(ncout, trim(opt%out), nf90_float, [d1, d2, d3], v_f), "def "//trim(opt%out))
      call check(nf90_put_att(ncout, v_f, "units", "1"), "att")
      call check(nf90_put_att(ncout, v_f, "long_name", "landfast fraction of the sea area of the cell"), "att")
      call check(nf90_put_att(ncout, nf90_global, "source", trim(files(1))//" (first of the list)"), "att")
      call check(nf90_put_att(ncout, nf90_global, "generated_by", "roundabout tools/ice_fastmap_to_model.f90"), "att")
      call check(nf90_enddef(ncout), "enddef")

      by_step = opt%first_date /= ""
      if (by_step .and. .not. (opt%step_days > 0.0_dp)) call fail("--first-date needs --step-days > 0")
      rep = 0.0_dp
      nout = 0
      tprev = -huge(1.0_dp)
      nempty = 0
      do f = 1, size(files)
         call source_shape(trim(files(f)), opt, qx, qy, nt)
         if (qx /= npx .or. qy /= npy) call fail("the grid of "//trim(files(f))//" differs from the first file's")
         call check(nf90_open(trim(files(f)), nf90_nowrite, nc), "open "//trim(files(f)))
         call check(nf90_inq_varid(nc, trim(opt%var), vid), "variable")
         allocate (ts(nt))
         if (.not. by_step) then
            call check(nf90_inq_varid(nc, trim(opt%time), vt), "time variable "//trim(opt%time)// &
                       " (or give --first-date and --step-days)")
            call check(nf90_get_var(nc, vt, ts), "read time")
            units = ""
            st = nf90_get_att(nc, vt, "units", units)
            call time_units(units, scale, day0)
            ts = ts*scale + (day0 - day_start)*86400.0_dp
         end if
         do r = 1, nt
            if (by_step) then
               t = (day_of(trim(opt%first_date)) - day_start + real(nout, dp)*opt%step_days)*86400.0_dp
            else
               t = ts(r)
            end if
            if (.not. (t > tprev)) call fail("the time axis does not increase at "//trim(files(f)))
            tprev = t
            call check(nf90_get_var(nc, vid, cls, start=[1, 1, r], count=[npx, npy, 1]), "read record")
            is_fast = .false.
            is_land = .false.
            do k = 1, size(opt%fast)
               is_fast = is_fast .or. cls == opt%fast(k)
            end do
            do k = 1, size(opt%land)
               is_land = is_land .or. cls == opt%land(k)
            end do
            wsea = 0.0_dp
            wfast = 0.0_dp
            do j = 1, npy
               do i = 1, npx
                  c = cell(i, j)
                  if (c == 0 .or. is_land(i, j)) cycle
                  associate (ic => mod(c - 1, nx) + 1, jc => (c - 1)/nx + 1)
                     wsea(ic, jc) = wsea(ic, jc) + weight(i, j)
                     if (is_fast(i, j)) wfast(ic, jc) = wfast(ic, jc) + weight(i, j)
                  end associate
               end do
            end do
            seen = wsea > 0.0_dp
            frac = 0.0_dp
            where (seen) frac = wfast/wsea
            call fill_empty(frac, seen, nx, ny, periodic, opt%fill)
            nout = nout + 1
            call check(nf90_put_var(ncout, v_t, [t], start=[nout], count=[1]), "put time")
            call check(nf90_put_var(ncout, v_f, frac, start=[1, 1, nout], count=[nx, ny, 1]), "put "//trim(opt%out))
            do j = 1, ny
               do i = 1, nx
                  if (frac(i, j) <= 0.0_dp) cycle
                  if (wsea(i, j) <= 0.0_dp) then      ! a value for the model's coast, not mapped ice
                     nempty = nempty + 1
                     cycle
                  end if
                  s = sector(sg_x(2*i, 2*j))
                  if (opt%area /= "") then
                     a = wsea(i, j)
                  else
                     a = area_t(i, j)*wsea(i, j)/wall(i, j)
                  end if
                  if (opt%area /= "") rep(s, 1) = rep(s, 1) + wfast(i, j)
                  rep(s, 2) = rep(s, 2) + a*frac(i, j)
                  if (real(frac(i, j), kind(1.0)) >= opt%threshold) rep(s, 3) = rep(s, 3) + a
               end do
            end do
         end do
         deallocate (ts)
         call check(nf90_close(nc), "close")
      end do
      call check(nf90_close(ncout), "close "//p_out)

      rep(0, :) = sum(rep(1:NSECT, :), dim=1)
      rep = rep/real(nout, dp)*1.0e-6_dp
      if (present(report)) report = rep
      pix_total = real(count(cell > 0), dp)
      write (output_unit, "(a,i0,a,i0,a,i0,a)") "ice_fastmap_to_model: ", nout, " records on ", nx, " x ", ny, " cells"
      write (output_unit, "(a,f7.2,a)") "pixels in the model domain: ", 100.0_dp*pix_total/real(npx, dp)/real(npy, dp), " %"
      write (output_unit, "(a,f10.1)") "cells without a sea pixel filled from neighbours with landfast ice, mean per record: ", &
         real(nempty, dp)/real(nout, dp)
      write (output_unit, "(a)") "mean landfast area [km2], over the sea area of the cells"// &
         trim(merge(" (no --area-var: map column 0)", "                              ", opt%area == ""))
      write (output_unit, "(a24,3a16)") "sector", "map (area-var)", "model fraction", "thresholded"
      do s = 1, NSECT
         write (output_unit, "(a24,3f16.0)") SECT(s), rep(s, :)
      end do
      write (output_unit, "(a24,3f16.0)") "total", rep(0, :)
      if (rep(0, 2) > 0.0_dp) write (output_unit, "(a,f6.2,a,f8.3)") "threshold ", opt%threshold, &
         ": thresholded area / fraction area = ", rep(0, 3)/rep(0, 2)
   end subroutine convert

   ! ====================================================================
   ! self-test
   ! ====================================================================

   subroutine write_mosaic(path, nx, ny, lon0, lat0, dl)
      !! A lon-lat supergrid of `nx x ny` T cells of `dl` degrees from `(lon0, lat0)`.
      character(len=*), intent(in) :: path
      integer, intent(in) :: nx, ny
      real(dp), intent(in) :: lon0, lat0, dl
      real(dp), allocatable :: sg_x(:, :), sg_y(:, :), area(:, :)
      real(dp) :: sn, ss, hd
      integer :: i, j, nc, d1, d2, d3, v1, v2, v3

      allocate (sg_x(2*nx + 1, 2*ny + 1), sg_y(2*nx + 1, 2*ny + 1), area(2*nx, 2*ny))
      hd = 0.5_dp*dl
      do j = 1, 2*ny + 1
         do i = 1, 2*nx + 1
            sg_x(i, j) = lon0 + real(i - 1, dp)*hd
            sg_y(i, j) = lat0 + real(j - 1, dp)*hd
         end do
      end do
      do j = 1, 2*ny
         ss = sin(sg_y(1, j)*DEG)
         sn = sin(sg_y(1, j + 1)*DEG)
         do i = 1, 2*nx
            area(i, j) = R_EARTH**2*hd*DEG*(sn - ss)
         end do
      end do
      call check(nf90_create(path, ior(nf90_clobber, nf90_64bit_offset), nc), "create hgrid")
      call check(nf90_def_dim(nc, "nxp", 2*nx + 1, d1), "d")
      call check(nf90_def_dim(nc, "nyp", 2*ny + 1, d2), "d")
      call check(nf90_def_dim(nc, "nx", 2*nx, d3), "d")
      call check(nf90_def_var(nc, "x", nf90_double, [d1, d2], v1), "v")
      call check(nf90_def_var(nc, "y", nf90_double, [d1, d2], v2), "v")
      call check(nf90_def_dim(nc, "ny", 2*ny, d1), "d")
      call check(nf90_def_var(nc, "area", nf90_double, [d3, d1], v3), "v")
      call check(nf90_enddef(nc), "e")
      call check(nf90_put_var(nc, v1, sg_x), "p")
      call check(nf90_put_var(nc, v2, sg_y), "p")
      call check(nf90_put_var(nc, v3, area), "p")
      call check(nf90_close(nc), "c")
   end subroutine write_mosaic

   subroutine write_map(path, npx, npy, lon0, lat0, dpix, nt, t0, cls, units)
      !! A synthetic classified map on a regular lon-lat pixel grid.
      character(len=*), intent(in) :: path, units
      integer, intent(in) :: npx, npy, nt
      integer, intent(in) :: cls(npx, npy, nt)
      real(dp), intent(in) :: lon0, lat0, dpix, t0
      real(dp) :: lon(npx, npy), lat(npx, npy), area(npx, npy)
      integer :: nc, d1, d2, d3, v1, v2, v3, v4, v5, i, j

      do j = 1, npy
         do i = 1, npx
            lon(i, j) = lon0 + (real(i, dp) - 0.5_dp)*dpix
            lat(i, j) = lat0 + (real(j, dp) - 0.5_dp)*dpix
         end do
      end do
      call check(nf90_create(path, nf90_clobber, nc), "create")
      call check(nf90_def_dim(nc, "px", npx, d1), "d")
      call check(nf90_def_dim(nc, "py", npy, d2), "d")
      call check(nf90_def_dim(nc, "time", nt, d3), "d")
      call check(nf90_def_var(nc, "plon", nf90_double, [d1, d2], v1), "v")
      call check(nf90_def_var(nc, "plat", nf90_double, [d1, d2], v2), "v")
      call check(nf90_def_var(nc, "class", nf90_int, [d1, d2, d3], v3), "v")
      call check(nf90_def_var(nc, "time", nf90_double, [d3], v4), "v")
      call check(nf90_def_var(nc, "parea", nf90_double, [d1, d2], v5), "v")
      call check(nf90_put_att(nc, v4, "units", units), "a")
      call check(nf90_enddef(nc), "e")
      call check(nf90_put_var(nc, v1, lon), "p")
      call check(nf90_put_var(nc, v2, lat), "p")
      call check(nf90_put_var(nc, v3, cls), "p")
      area = 1.0e8_dp
      call check(nf90_put_var(nc, v5, area), "p")
      call check(nf90_put_var(nc, v4, [(t0 + real(i, dp), i=0, nt - 1)]), "p")
      call check(nf90_close(nc), "c")
   end subroutine write_map

   subroutine expect(ok, what)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: what
      if (.not. ok) call fail("selftest: "//what)
   end subroutine expect

   subroutine selftest()
      !! A 12 x 8 mosaic of 1 degree over 178E-190E (across the dateline), pixels of 0.1 degree, two files.
      integer, parameter :: NX = 12, NY = 8
      integer, parameter :: PX = 120, PY = 80
      integer :: cls(PX, PY, 2)
      integer :: nc, vid, u, i
      real(dp) :: f(NX, NY, 4), t(4), rep(0:NSECT, 3)
      real(dp) :: a2, a5
      type(opts_t) :: o

      call expect(civil_day("1970-01-01") == 0 .and. civil_day("2000-03-01") == 11017 .and. &
                  civil_day("1958-01-01") == -4383, "calendar")
      call expect(valid_date(2000, 2, 29) .and. .not. valid_date(2005, 2, 29) .and. .not. valid_date(1900, 2, 29) .and. &
                  .not. valid_date(2005, 13, 1) .and. .not. valid_date(2005, 4, 31), "days that do not exist")
      call expect(abs(day_of("1970-01-02 06:30:36") - (1.0_dp + 23436.0_dp/86400.0_dp)) < 1.0e-9_dp .and. &
                  day_of("1970-01-02") == 1.0_dp .and. day_of("1970-1-2 0:0:0.0") == 1.0_dp .and. &
                  day_of("1970-01-01T12:00") == 0.5_dp, "time of day")
      call write_mosaic("fastmap_hgrid.nc", NX, NY, 178.0_dp, -70.0_dp, 1.0_dp)
      cls = 0
      cls(11:20, 11:20, :) = 4                  ! cell (2,2): all landfast
      cls(31:33, 11:20, :) = 5                  ! cell (4,2): 30 %
      cls(51:55, 11:20, :) = 1                  ! cell (6,2): half land, 20 of its 50 sea pixels landfast
      cls(56:57, 11:20, :) = 6
      cls(71:80, 11:20, :) = 1                  ! cell (8,2): all land, one landfast neighbour at (9,2)
      cls(81:90, 11:20, :) = 4
      cls(11:20, 41:50, 2) = 4                  ! cell (2,5): in the second record of each file only
      ! longitudes up to 190 in the first file, from -182 in the second
      call write_map("fastmap_a.nc", PX, PY, 178.0_dp, -70.0_dp, 0.1_dp, 2, 31.0_dp, cls, "days since 2000-01-01 12:00:00")
      call write_map("fastmap_b.nc", PX, PY, -182.0_dp, -70.0_dp, 0.1_dp, 2, 33.0_dp, cls, "days since 2000-01-01 12:00:00")
      open (newunit=u, file="fastmap_list.txt", status="replace", action="write")
      write (u, "(a)") "fastmap_a.nc", "", "fastmap_b.nc"
      close (u)
      o%var = "class"
      o%lat = "plat"
      o%lon = "plon"
      o%fast = int_list("4,5,6")
      o%land = int_list("1")
      o%start_date = "2000-02-01"
      call convert("fastmap_hgrid.nc", "fastmap_list.txt", "fastmap_out.nc", o, rep)
      ! sea area of the landfast cells of one record: (2,2) 1, (4,2) 0.3, (6,2) 0.4 of half a cell, (9,2) 1, and (2,5) 1 in
      ! every other record; (8,2) has no sea pixel and does not count
      a2 = R_EARTH**2*DEG*(sin(-68.0_dp*DEG) - sin(-69.0_dp*DEG))*1.0e-6_dp
      a5 = R_EARTH**2*DEG*(sin(-65.0_dp*DEG) - sin(-66.0_dp*DEG))*1.0e-6_dp
      call expect(abs(rep(0, 2) - (2.5_dp*a2 + 0.5_dp*a5)) < 1.0e-6_dp*a2, "reported area of the fraction")
      call expect(abs(rep(0, 3) - (2.0_dp*a2 + 0.5_dp*a5)) < 1.0e-6_dp*a2, "reported area at the threshold")
      call expect(all(rep(0, :) == rep(4, :)) .and. rep(0, 1) == 0.0_dp, "sector of the report")
      call check(nf90_open("fastmap_out.nc", nf90_nowrite, nc), "open")
      call check(nf90_inq_varid(nc, "fast_frac", vid), "v")
      call check(nf90_get_var(nc, vid, f), "g")
      call check(nf90_inq_varid(nc, "time", vid), "v")
      call check(nf90_get_var(nc, vid, t), "g")
      call check(nf90_close(nc), "c")
      call expect(all(abs(t - [(43200.0_dp + 86400.0_dp*i, i=0, 3)]) < 1.0e-6_dp), "time axis")
      call expect(all(abs(f(2, 2, :) - 1.0_dp) < 1.0e-6_dp), "a landfast cell")
      call expect(all(abs(f(4, 2, :) - 0.3_dp) < 1.0e-6_dp), "a partly landfast cell")
      call expect(all(abs(f(6, 2, :) - 0.4_dp) < 1.0e-6_dp), "land pixels do not count")
      ! neighbours of (8,2) with a value: (7,2) = 0, (9,2) = 1, (8,1) = 0, (8,3) = 0
      call expect(all(abs(f(8, 2, :) - 0.25_dp) < 1.0e-6_dp), "a cell without a sea pixel")
      call expect(all(f(2, 5, [1, 3]) == 0.0_dp) .and. all(abs(f(2, 5, [2, 4]) - 1.0_dp) < 1.0e-6_dp), "records")
      call expect(minval(f) >= 0.0_dp .and. maxval(f) <= 1.0_dp .and. count(f > 0.0_dp) == 4*5 + 2, "nothing else")
      call expect(sector(-61.0_dp) == 5 .and. sector(0.0_dp) == 1 .and. sector(140.0_dp) == 3 .and. &
                  sector(182.0_dp) == 4 .and. sector(-178.0_dp) == 4 .and. sector(20.0_dp) == 2, "sectors")
      ! pixel areas, a start date with a time of day, and an axis from a first date and a step
      o%area = "parea"
      o%start_date = "2000-02-01 12:00:00"
      o%first_date = "2000-02-02"
      o%step_days = 15.21875_dp
      call convert("fastmap_hgrid.nc", "fastmap_list.txt", "fastmap_out.nc", o, rep)
      call check(nf90_open("fastmap_out.nc", nf90_nowrite, nc), "open")
      call check(nf90_inq_varid(nc, "time", vid), "v")
      call check(nf90_get_var(nc, vid, t), "g")
      call check(nf90_close(nc), "c")
      call expect(all(abs(t - [(43200.0_dp + 15.21875_dp*86400.0_dp*i, i=0, 3)]) < 1.0e-3_dp), "time axis by step")
      ! landfast pixels of 100 km2 per record: 100 + 30 + 20 + 100 + 50
      call expect(all(abs(rep(0, 1:2) - 3.0e4_dp) < 1.0e-6_dp), "reported area with pixel areas")
      write (output_unit, "(a)") "ice_fastmap_to_model selftest: PASSED"
   end subroutine selftest

end program ice_fastmap_to_model
