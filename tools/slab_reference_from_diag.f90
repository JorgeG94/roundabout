!! Diagnostics of a paired run -> the reference surface fluxes of the slab atmosphere (offline helper).
program slab_reference_from_diag
   !! Offline helper for `[ocean.atm_slab] flux_reference = "file"`. Not part of the model.
   !!
   !! Input: the diagnostic files of a run that wrote `aslab_shf` and `aslab_evap` as time means (`:mean`): one file per
   !! rank, and more when the run was resumed. Output: both variables on the whole model grid, one time axis
   !! `seconds since <start_date>`, ready for `shf_ref_file` and `evap_ref_file`.
   !!
   !! What it does: drops the ghost cells, stitches the ranks, joins the segments in time order. Every record must be
   !! covered exactly once by the files. The values and the stamps (the centre of each mean) are not changed.
   !!
   !! The model does not extrapolate, and the first centre lies after the start of the run. So the first record is
   !! repeated at the start of its interval and the last at the end of its own. The end follows from the centres when
   !! the intervals are contiguous from `--begin`; else give `--end`. For `ref_time_mode = "cyclic"` use `--ends no`.
   !!
   !! Arguments (positional): filelist.txt out.nc
   !!    `filelist.txt`: one diagnostic file per line, in any order.
   !! Options:  --nghost N  ghost width, needed for the output of ONE rank, which does not record it
   !!           --ends yes|no  --begin S  --end S  (seconds of model time; begin defaults to 0)
   !!           --shf NAME --evap NAME  (names in the diagnostic files)
   !!           --selftest (no other argument)
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
   use netcdf, only: nf90_open, nf90_close, nf90_create, nf90_enddef, nf90_noerr, nf90_nowrite, nf90_clobber, &
                     nf90_64bit_offset, nf90_double, nf90_global, nf90_unlimited, nf90_inq_varid, &
                     nf90_inquire_dimension, nf90_inquire_variable, nf90_inquire_attribute, nf90_get_var, &
                     nf90_put_var, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_get_att, nf90_strerror
   implicit none

   integer, parameter :: dp = real64
   integer, parameter :: PATH_LEN = 1024
   character(len=10), parameter :: OUT_NAME(2) = [character(len=10) :: "aslab_shf", "aslab_evap"]
   character(len=10), parameter :: OUT_UNITS(2) = [character(len=10) :: "W m-2", "kg m-2 s-1"]
   character(len=*), parameter :: DIAG_UNITS = "seconds since simulation start"
   real(dp), parameter :: T_TOL = 1.0e-3_dp      !! two stamps closer than this are the same record [s]

   type :: opts_t
      character(len=64) :: var(2) = [character(len=64) :: "aslab_shf", "aslab_evap"]
      integer :: nghost = -1
      logical :: ends = .true., have_end = .false.
      real(dp) :: t_begin = 0.0_dp, t_end = 0.0_dp
   end type opts_t

   type :: tile_t
      !! One diagnostic file: the window of the global grid it holds and its records.
      character(len=PATH_LEN) :: path = ""
      integer :: i0 = 1, j0 = 1, nx = 0, ny = 0, ng = 0, nxg = 0, nyg = 0
      character(len=:), allocatable :: start_date
      real(dp), allocatable :: t(:)
   end type tile_t

   character(len=PATH_LEN) :: arg, val, p_list, p_out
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
   if (nargs < 2) then
      write (error_unit, "(a)") "usage: slab_reference_from_diag filelist.txt out.nc [--nghost N] [--ends yes|no] "// &
         "[--begin S] [--end S] [--shf NAME] [--evap NAME] | --selftest"
      stop 1
   end if
   call get_command_argument(1, p_list)
   call get_command_argument(2, p_out)
   do iarg = 3, nargs, 2
      call get_command_argument(iarg, arg)
      if (iarg + 1 > nargs) call fail("option "//trim(arg)//" needs a value")
      call get_command_argument(iarg + 1, val)
      select case (trim(arg))
      case ("--shf")
         opt%var(1) = trim(val)
      case ("--evap")
         opt%var(2) = trim(val)
      case ("--nghost")
         opt%nghost = nint(number(val))
      case ("--begin")
         opt%t_begin = number(val)
      case ("--end")
         opt%t_end = number(val)
         opt%have_end = .true.
      case ("--ends")
         if (trim(val) /= "yes" .and. trim(val) /= "no") call fail("--ends takes yes or no")
         opt%ends = trim(val) == "yes"
      case default
         call fail("unknown option: "//trim(arg))
      end select
   end do
   call convert(trim(p_list), trim(p_out), opt)

contains

   subroutine check(status, what)
      integer, intent(in) :: status
      character(len=*), intent(in) :: what
      if (status /= nf90_noerr) call fail(what//": "//trim(nf90_strerror(status)))
   end subroutine check

   subroutine fail(msg)
      character(len=*), intent(in) :: msg
      write (error_unit, "(a)") "slab_reference_from_diag: "//msg
      stop 1
   end subroutine fail

   function number(str) result(x)
      character(len=*), intent(in) :: str
      real(dp) :: x
      integer :: ios
      character(len=256) :: msg
      read (str, *, iostat=ios, iomsg=msg) x
      if (ios /= 0) call fail("not a number: "//trim(str))
   end function number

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

   subroutine read_list(path, tiles)
      !! One tile per non-blank line of a text file.
      character(len=*), intent(in) :: path
      type(tile_t), allocatable, intent(out) :: tiles(:)
      character(len=PATH_LEN) :: line
      character(len=256) :: msg
      integer :: u, ios, n, pass

      do pass = 1, 2
         open (newunit=u, file=path, status="old", action="read", iostat=ios, iomsg=msg)
         if (ios /= 0) call fail("cannot open "//path//": "//trim(msg))
         n = 0
         do
            read (u, "(a)", iostat=ios, iomsg=msg) line
            if (ios /= 0) exit
            if (len_trim(line) == 0) cycle
            n = n + 1
            if (pass == 2) tiles(n)%path = adjustl(line)
         end do
         close (u)
         if (n == 0) call fail(path//" lists no file")
         if (pass == 1) allocate (tiles(n))
      end do
   end subroutine read_list

   subroutine read_tile(opt, tile)
      !! The window and the time axis of one file.
      type(opts_t), intent(in) :: opt
      type(tile_t), intent(inout) :: tile
      real(dp), allocatable :: t2(:)
      character(len=:), allocatable :: path
      integer :: nc, v, d(3), n1, n2

      path = trim(tile%path)
      call check(nf90_open(path, nf90_nowrite, nc), path)
      call check(nf90_inq_varid(nc, trim(opt%var(1)), v), path//": variable "//trim(opt%var(1)))
      call check(nf90_inquire_variable(nc, v, dimids=d), trim(opt%var(1)))
      call check(nf90_inquire_dimension(nc, d(1), len=n1), "x extent")
      call check(nf90_inquire_dimension(nc, d(2), len=n2), "y extent")
      if (nf90_get_att(nc, nf90_global, "nghost", tile%ng) == nf90_noerr) then
         call check(nf90_get_att(nc, nf90_global, "i_start", tile%i0), "i_start")
         call check(nf90_get_att(nc, nf90_global, "j_start", tile%j0), "j_start")
         call check(nf90_get_att(nc, nf90_global, "nx_local", tile%nx), "nx_local")
         call check(nf90_get_att(nc, nf90_global, "ny_local", tile%ny), "ny_local")
         call check(nf90_get_att(nc, nf90_global, "nx_global", tile%nxg), "nx_global")
         call check(nf90_get_att(nc, nf90_global, "ny_global", tile%nyg), "ny_global")
         if (n1 /= tile%nx + 2*tile%ng .or. n2 /= tile%ny + 2*tile%ng) then
            call fail(path//": the extents do not fit nx_local, ny_local and nghost")
         end if
      else
         if (opt%nghost < 0) call fail(path//" is the output of one rank, which does not record the ghost width: "// &
                                       "give --nghost ([grid] nghost of the run)")
         tile%ng = opt%nghost
         tile%nx = n1 - 2*tile%ng
         tile%ny = n2 - 2*tile%ng
         tile%nxg = tile%nx
         tile%nyg = tile%ny
      end if
      if (tile%nx < 1 .or. tile%ny < 1) call fail(path//": nghost is too large for the file")
      tile%start_date = text_att(nc, nf90_global, "start_date")
      if (len_trim(tile%start_date) == 0) call fail(path//" has no start_date: the run needs [time] start_date")
      call read_axis(nc, path, trim(opt%var(1)), tile%t)
      call read_axis(nc, path, trim(opt%var(2)), t2)
      if (size(t2) /= size(tile%t)) call fail(path//": the two variables have different numbers of records")
      if (any(abs(t2 - tile%t) > T_TOL)) call fail(path//": the two variables have different time stamps")
      call check(nf90_close(nc), "close "//path)
   end subroutine read_tile

   subroutine read_axis(nc, path, name, t)
      !! The time stamps of one diagnostic, `time_<name>` [s of model time].
      integer, intent(in) :: nc
      character(len=*), intent(in) :: path, name
      real(dp), allocatable, intent(out) :: t(:)
      integer :: v, d(3), n

      call check(nf90_inq_varid(nc, name, v), path//": variable "//name)
      call check(nf90_inquire_variable(nc, v, dimids=d), name)
      call check(nf90_inquire_dimension(nc, d(3), len=n), "records")
      call check(nf90_inq_varid(nc, "time_"//name, v), path//": variable time_"//name)
      if (text_att(nc, v, "units") /= DIAG_UNITS) call fail(path//": time_"//name//" is not in '"//DIAG_UNITS//"'")
      allocate (t(n))
      if (n > 0) call check(nf90_get_var(nc, v, t), "read time_"//name)
   end subroutine read_axis

   subroutine merge_axes(tiles, t)
      !! The distinct time stamps of all files, increasing.
      type(tile_t), intent(in) :: tiles(:)
      real(dp), allocatable, intent(out) :: t(:)
      real(dp), allocatable :: buf(:)
      real(dp) :: t_next
      integer :: k, n, ntot

      ntot = 0
      do k = 1, size(tiles)
         ntot = ntot + size(tiles(k)%t)
      end do
      if (ntot == 0) call fail("the files hold no record")
      allocate (buf(ntot))
      n = 0
      do
         t_next = huge(1.0_dp)
         do k = 1, size(tiles)
            if (n == 0) then
               t_next = min(t_next, minval(tiles(k)%t))
            else
               t_next = min(t_next, minval(tiles(k)%t, mask=tiles(k)%t > buf(n) + T_TOL))
            end if
         end do
         if (t_next >= huge(1.0_dp)) exit
         n = n + 1
         buf(n) = t_next
      end do
      t = buf(1:n)
   end subroutine merge_axes

   function interval_end(t, t_begin) result(t_end)
      !! End of the last interval, the intervals being contiguous from `t_begin` and `t` their centres.
      real(dp), intent(in) :: t(:), t_begin
      real(dp) :: t_end
      integer :: k

      t_end = t_begin
      do k = 1, size(t)
         t_end = 2.0_dp*t(k) - t_end
         if (.not. t_end > t(k)) exit
         if (k < size(t)) then
            if (.not. t_end < t(k + 1)) exit
         end if
      end do
      if (k <= size(t)) call fail("the records are not contiguous means from --begin: give --begin (the start of the "// &
                                  "first interval) and --end (the end of the last), or --ends no")
   end function interval_end

   subroutine read_record(tiles, name, t, f)
      !! One record of one variable on the whole grid. Every cell must come from exactly one file.
      type(tile_t), intent(in) :: tiles(:)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: t
      real(dp), intent(out) :: f(:, :)
      integer, allocatable :: hits(:, :)
      real(dp), allocatable :: g(:, :)
      character(len=24) :: ts
      integer :: k, r, nc, v

      allocate (hits(size(f, 1), size(f, 2)), source=0)
      f = 0.0_dp
      write (ts, "(f0.1)") t
      do k = 1, size(tiles)
         associate (tl => tiles(k))
            do r = 1, size(tl%t)
               if (abs(tl%t(r) - t) > T_TOL) cycle
               allocate (g(tl%nx, tl%ny))
               call check(nf90_open(trim(tl%path), nf90_nowrite, nc), trim(tl%path))
               call check(nf90_inq_varid(nc, name, v), "variable "//name)
               call check(nf90_get_var(nc, v, g, start=[tl%ng + 1, tl%ng + 1, r], count=[tl%nx, tl%ny, 1]), "read "//name)
               call check(nf90_close(nc), "close")
               f(tl%i0:tl%i0 + tl%nx - 1, tl%j0:tl%j0 + tl%ny - 1) = g
               hits(tl%i0:tl%i0 + tl%nx - 1, tl%j0:tl%j0 + tl%ny - 1) = &
                  hits(tl%i0:tl%i0 + tl%nx - 1, tl%j0:tl%j0 + tl%ny - 1) + 1
               deallocate (g)
            end do
         end associate
      end do
      if (any(hits == 0)) call fail("the record at "//trim(ts)//" s does not cover the grid: is a rank file missing?")
      if (any(hits > 1)) call fail("the record at "//trim(ts)//" s is in two files: do two run segments overlap?")
      if (.not. all(ieee_is_finite(f))) call fail(name//" is not finite at "//trim(ts)//" s")
   end subroutine read_record

   subroutine convert(p_list, p_out, opt)
      character(len=*), intent(in) :: p_list, p_out
      type(opts_t), intent(in) :: opt
      type(tile_t), allocatable :: tiles(:)
      real(dp), allocatable :: t(:), f(:, :, :)
      real(dp) :: t_end, mean_f(2)
      integer :: k, m, no, dx, dy, dt_, vt, vo(2), nx, ny, nout

      call read_list(p_list, tiles)
      do k = 1, size(tiles)
         call read_tile(opt, tiles(k))
         if (tiles(k)%nxg /= tiles(1)%nxg .or. tiles(k)%nyg /= tiles(1)%nyg) call fail(trim(tiles(k)%path)//" is on another grid")
         if (tiles(k)%start_date /= tiles(1)%start_date) call fail(trim(tiles(k)%path)//" has another start_date")
      end do
      call merge_axes(tiles, t)
      nx = tiles(1)%nxg
      ny = tiles(1)%nyg
      if (opt%ends) then
         if (.not. opt%t_begin < t(1)) call fail("--begin is not before the first record")
         if (opt%have_end) then
            t_end = opt%t_end
            if (.not. t_end > t(size(t))) call fail("--end is not after the last record")
         else
            t_end = interval_end(t, opt%t_begin)
         end if
      end if

      call check(nf90_create(p_out, ior(nf90_clobber, nf90_64bit_offset), no), p_out)
      call check(nf90_def_dim(no, "x", nx, dx), "x")
      call check(nf90_def_dim(no, "y", ny, dy), "y")
      call check(nf90_def_dim(no, "time", nf90_unlimited, dt_), "time")
      call check(nf90_def_var(no, "time", nf90_double, [dt_], vt), "time")
      call check(nf90_put_att(no, vt, "units", "seconds since "//tiles(1)%start_date), "units")
      call check(nf90_put_att(no, vt, "calendar", "proleptic_gregorian"), "calendar")
      do m = 1, 2
         call check(nf90_def_var(no, trim(OUT_NAME(m)), nf90_double, [dx, dy, dt_], vo(m)), "define")
         call check(nf90_put_att(no, vo(m), "units", trim(OUT_UNITS(m))), "units")
      end do
      call check(nf90_put_att(no, nf90_global, "title", &
                              "reference surface fluxes of the slab atmosphere, tools/slab_reference_from_diag"), "title")
      call check(nf90_enddef(no), "enddef")

      allocate (f(nx, ny, 2))
      nout = 0
      mean_f = 0.0_dp
      do k = 1, size(t)
         do m = 1, 2
            call read_record(tiles, trim(opt%var(m)), t(k), f(:, :, m))
            mean_f(m) = mean_f(m) + sum(f(:, :, m))/real(nx*ny, dp)/real(size(t), dp)
         end do
         if (k == 1 .and. opt%ends) call write_record(no, vt, vo, opt%t_begin, f, nout)
         call write_record(no, vt, vo, t(k), f, nout)
         if (k == size(t) .and. opt%ends) call write_record(no, vt, vo, t_end, f, nout)
      end do
      call check(nf90_close(no), "close "//p_out)
      write (output_unit, "(a,i0,a,i0,a,i0,a,i0,a)") "slab_reference_from_diag: ", nx, " x ", ny, " cells, ", size(t), &
         " means, ", nout, " records written"
      write (output_unit, "(a,es11.3,a,es11.3,a)") "  plain mean over all cells, land included: ", mean_f(1), " W/m2, ", &
         mean_f(2), " kg/m2/s"
      write (output_unit, "(a,f0.1,a,f0.1,a)") "  centres of the first and last mean: ", t(1), " s, ", t(size(t)), " s"
   end subroutine convert

   subroutine write_record(no, vt, vo, t, f, nout)
      !! Append one record of both variables.
      integer, intent(in) :: no, vt, vo(2)
      real(dp), intent(in) :: t, f(:, :, :)
      integer, intent(inout) :: nout
      integer :: m

      nout = nout + 1
      call check(nf90_put_var(no, vt, [t], start=[nout], count=[1]), "write time")
      do m = 1, 2
         call check(nf90_put_var(no, vo(m), f(:, :, m), start=[1, 1, nout], count=[size(f, 1), size(f, 2), 1]), &
                    "write "//trim(OUT_NAME(m)))
      end do
   end subroutine write_record

   ! ------------------------------------------------------------------
   ! self-test: synthetic diagnostics, no data needed
   ! ------------------------------------------------------------------

   subroutine expect(ok, what)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: what
      if (.not. ok) call fail("selftest: "//what)
   end subroutine expect

   pure function truth(i, j, day, m) result(x)
      !! The synthetic flux of a global cell.
      integer, intent(in) :: i, j, day, m
      real(dp) :: x
      x = real(100*i + j, dp) + 0.25_dp*real(day, dp)
      if (m == 2) x = 1.0e-7_dp*x
   end function truth

   subroutine write_diag(path, i0, nxl, nxg, ny, ng, days, attrs)
      !! A diagnostic file of daily means with garbage in its ghost cells.
      character(len=*), intent(in) :: path
      integer, intent(in) :: i0, nxl, nxg, ny, ng, days(:)
      logical, intent(in) :: attrs
      real(dp) :: f(nxl + 2*ng, ny + 2*ng, size(days), 2)
      integer :: nc, dx, dy, dt_(2), vt(2), v(2), m, i, j, k

      f = -1.0e30_dp
      do m = 1, 2
         do k = 1, size(days)
            do j = 1, ny
               do i = 1, nxl
                  f(ng + i, ng + j, k, m) = truth(i0 + i - 1, j, days(k), m)
               end do
            end do
         end do
      end do
      call check(nf90_create(path, nf90_clobber, nc), "create")
      call check(nf90_def_dim(nc, "x", nxl + 2*ng, dx), "x")
      call check(nf90_def_dim(nc, "y", ny + 2*ng, dy), "y")
      call check(nf90_put_att(nc, nf90_global, "start_date", "2000-02-01 00:00:00"), "start_date")
      if (attrs) then
         call check(nf90_put_att(nc, nf90_global, "i_start", i0), "att")
         call check(nf90_put_att(nc, nf90_global, "j_start", 1), "att")
         call check(nf90_put_att(nc, nf90_global, "nx_local", nxl), "att")
         call check(nf90_put_att(nc, nf90_global, "ny_local", ny), "att")
         call check(nf90_put_att(nc, nf90_global, "nx_global", nxg), "att")
         call check(nf90_put_att(nc, nf90_global, "ny_global", ny), "att")
         call check(nf90_put_att(nc, nf90_global, "nghost", ng), "att")
      end if
      do m = 1, 2
         call check(nf90_def_dim(nc, "time_"//trim(OUT_NAME(m)), size(days), dt_(m)), "time")
         call check(nf90_def_var(nc, "time_"//trim(OUT_NAME(m)), nf90_double, [dt_(m)], vt(m)), "time")
         call check(nf90_put_att(nc, vt(m), "units", DIAG_UNITS), "units")
         call check(nf90_def_var(nc, trim(OUT_NAME(m)), nf90_double, [dx, dy, dt_(m)], v(m)), "define")
      end do
      call check(nf90_enddef(nc), "enddef")
      do m = 1, 2
         call check(nf90_put_var(nc, vt(m), 86400.0_dp*(real(days, dp) - 0.5_dp)), "time")
         call check(nf90_put_var(nc, v(m), f(:, :, :, m)), "field")
      end do
      call check(nf90_close(nc), "close")
   end subroutine write_diag

   subroutine check_output(path, nx, ny, days, stamps)
      !! The records `days` at the stamps `stamps` [days], bit for bit.
      character(len=*), intent(in) :: path
      integer, intent(in) :: nx, ny, days(:)
      real(dp), intent(in) :: stamps(:)
      real(dp) :: f(nx, ny, size(days)), t(size(days))
      character(len=:), allocatable :: units
      integer :: nc, v, m, k, i, j, d(3), n

      call check(nf90_open(path, nf90_nowrite, nc), path)
      call check(nf90_inq_varid(nc, "time", v), "time")
      call check(nf90_inquire_variable(nc, v, dimids=d(1:1)), "time")
      call check(nf90_inquire_dimension(nc, d(1), len=n), "records")
      call expect(n == size(days), "the number of records")
      units = text_att(nc, v, "units")
      call expect(units == "seconds since 2000-02-01 00:00:00", "the dated time axis")
      call check(nf90_get_var(nc, v, t), "time")
      call expect(all(t == 86400.0_dp*stamps), "the time stamps")
      do m = 1, 2
         call check(nf90_inq_varid(nc, trim(OUT_NAME(m)), v), "variable")
         call check(nf90_get_var(nc, v, f), "field")
         do k = 1, size(days)
            do j = 1, ny
               do i = 1, nx
                  call expect(f(i, j, k) == truth(i, j, days(k), m), "the values")
               end do
            end do
         end do
      end do
      call check(nf90_close(nc), "close")
   end subroutine check_output

   subroutine list_files(path, files)
      character(len=*), intent(in) :: path, files(:)
      integer :: u, k
      open (newunit=u, file=path, status="replace", action="write")
      do k = 1, size(files)
         write (u, "(a)") trim(files(k))
      end do
      close (u)
   end subroutine list_files

   subroutine selftest()
      !! Two ranks and a resumed segment, then the output of one rank.
      integer, parameter :: NX = 7, NY = 4, NG = 2
      type(opts_t) :: o

      call write_diag("slabref_a_0.nc", 1, 4, NX, NY, NG, [1, 2], .true.)
      call write_diag("slabref_a_1.nc", 5, 3, NX, NY, NG, [1, 2], .true.)
      call write_diag("slabref_b_0.nc", 1, 4, NX, NY, NG, [3], .true.)
      call write_diag("slabref_b_1.nc", 5, 3, NX, NY, NG, [3], .true.)
      call list_files("slabref.txt", [character(len=16) :: "slabref_b_1.nc", "slabref_a_0.nc", "slabref_b_0.nc", &
                                      "slabref_a_1.nc"])
      call convert("slabref.txt", "slabref_out.nc", o)
      call check_output("slabref_out.nc", NX, NY, [1, 1, 2, 3, 3], [0.0_dp, 0.5_dp, 1.5_dp, 2.5_dp, 3.0_dp])
      o%ends = .false.
      call convert("slabref.txt", "slabref_out.nc", o)
      call check_output("slabref_out.nc", NX, NY, [1, 2, 3], [0.5_dp, 1.5_dp, 2.5_dp])
      ! one rank, and a record missing in between: the end must be given
      call write_diag("slabref_c.nc", 1, NX, NX, NY, NG, [1, 3], .false.)
      call list_files("slabref.txt", ["slabref_c.nc"])
      o%ends = .true.
      o%nghost = NG
      o%have_end = .true.
      o%t_end = 3.0_dp*86400.0_dp
      call convert("slabref.txt", "slabref_out.nc", o)
      call check_output("slabref_out.nc", NX, NY, [1, 1, 3, 3], [0.0_dp, 0.5_dp, 2.5_dp, 3.0_dp])
      write (output_unit, "(a)") "slab_reference_from_diag: selftest passed"
   end subroutine selftest

end program slab_reference_from_diag
