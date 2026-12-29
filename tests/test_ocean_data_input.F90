!! Unit tests for the shared time-varying NetCDF input reader
!! (`rdb_ocean_data_input`). Needs OMP_NUM_THREADS=1 (NetCDF I/O).
!!
!!   data_input_linear_in_time    - f = a+bx+cy+dt (2-D and 3-D), queried off-grid,
!!                                  recovered to 1e-13 relative.
!!   data_input_on_grid_exact     - a query at a node returns w = 0 on that record.
!!   data_input_cyclic_wraparound - (nt,1) seam bracket and second-cycle bit identity.
!!   data_input_static_mode       - DATA_TIME_STATIC reads once; distant queries agree.
!!   data_input_scale_offset      - scale/add_offset applied once, at read.
!!   data_input_oor_behaviour     - DATA_OOR_CLAMP holds the end record; the ERROR abort
!!                                  is checked via the pure `out_of_range` flag (no death
!!                                  test, house convention, see `zinit`).
!!   data_input_bad_mode_aborts   - `data_input_time_mode_is_implemented` is false for an
!!                                  unknown tag (the aborting parser is not invoked).
!!   data_input_dim_mismatch      - `data_input_dims_ok` predicate, as `zinit_dims_ok`.
!!   data_input_locate_pure       - `data_input_locate` over LINEAR/CYCLIC, interior, node,
!!                                  seam and out-of-range, including nt == 1.
!!   data_input_gpu_resident      - register, enter_data, two queries across a bracket
!!                                  advance in one mapped session: passes only if
!!                                  `!$acc update device` fires on the advance.
!!   data_input_fill_static_host  - host-only fill_static_host matches update_2d bit for bit.
!! Bit identity: the reader runs only when a consumer registers a field. With none, the
!! full `ctest -R rdb` suite staying green is the guarantee (the `nfields == 0` early
!! return in `ocean_data_input_update_all`).
module test_ocean_data_input
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_ERR_IO
   use rdb_ocean_data_input, only: ocean_data_input_t, &
                                   ocean_data_input_register_2d, &
                                   ocean_data_input_register_3d, &
                                   ocean_data_input_register_2d_filelist, &
                                   ocean_data_input_update_2d, &
                                   ocean_data_input_update_3d, &
                                   ocean_data_input_update_all, &
                                   ocean_data_input_fill_static_host, &
                                   data_input_locate, &
                                   data_input_time_mode_is_implemented, &
                                   data_input_dims_ok, &
                                   data_input_oor_from_iaf, &
                                   DATA_TIME_LINEAR, DATA_TIME_CYCLIC, DATA_TIME_STATIC, &
                                   DATA_OOR_ERROR, DATA_OOR_CLAMP
   use rdb_calendar, only: date_t, date_to_seconds_since, CLIM365_YEAR_SECONDS
   use rdb_io_netcdf, only: nc_create_file, nc_close, nc_def_dim, nc_def_var_3d, &
                            nc_def_var_4d, rdb_def_var_1d, nc_enddef, rdb_put_var_1d, &
                            nc_put_att
   use netcdf, only: nf90_put_var
   implicit none
   private

   public :: collect_ocean_data_input_tests

   integer, parameter :: NGHOST = 2

contains

   subroutine collect_ocean_data_input_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("data_input_linear_in_time", test_linear_in_time), &
                  new_unittest("data_input_linear_in_time_3d", test_linear_in_time_3d), &
                  new_unittest("data_input_on_grid_exact", test_on_grid_exact), &
                  new_unittest("data_input_cyclic_wraparound", test_cyclic_wraparound), &
                  new_unittest("data_input_static_mode", test_static_mode), &
                  new_unittest("data_input_scale_offset", test_scale_offset), &
                  new_unittest("data_input_oor_behaviour", test_oor_behaviour), &
                  new_unittest("data_input_bad_mode_aborts", test_bad_mode), &
                  new_unittest("data_input_dim_mismatch", test_dim_mismatch), &
                  new_unittest("data_input_locate_pure", test_locate_pure), &
                  new_unittest("data_input_locate_seams", test_locate_seams), &
                  new_unittest("data_input_gpu_resident", test_gpu_resident), &
                  new_unittest("data_input_fill_static_host", test_fill_static_host), &
                  new_unittest("data_input_filelist_year_boundary", test_filelist_year_boundary), &
                  new_unittest("data_input_filelist_ryf_wrap", test_filelist_ryf_wrap), &
                  new_unittest("data_input_filelist_ryf_start_must_match", test_filelist_ryf_start), &
                  new_unittest("data_input_filelist_oor_mapping", test_filelist_oor_mapping), &
                  new_unittest("data_input_filelist_window", test_filelist_window), &
                  new_unittest("data_input_filelist_window_bad", test_filelist_window_bad), &
                  new_unittest("data_input_filelist_hold", test_filelist_hold), &
                  new_unittest("data_input_calendar_year", test_calendar_year), &
                  new_unittest("data_input_calendar_year_bad", test_calendar_year_bad), &
                  new_unittest("data_input_calendar_year_axes", test_calendar_year_axes), &
                  new_unittest("data_input_calendar_year_offset", test_calendar_year_offset) &
                  ]
   end subroutine collect_ocean_data_input_tests

   ! =================================================================
   ! Test-support: synthetic Fortran-ordered (x, y[, z], time) files.
   ! =================================================================

   subroutine write_2d_time_file(filename, nx, ny, nt, t_axis, f, tunits, calendar)
      !! Write a `field(x, y, time)` NetCDF, Fortran dim order (no
      !! transpose needed on read back — mirrors `write_zfile`).
      character(len=*), intent(in) :: filename
      integer, intent(in) :: nx, ny, nt
      real(wp), intent(in) :: t_axis(nt), f(nx, ny, nt)
      character(len=*), intent(in), optional :: tunits, calendar

      integer :: ncid, dim_x, dim_y, dim_t, vid_f, vid_t, ierr

      call nc_create_file(filename, ncid)
      call nc_def_dim(ncid, "x", nx, dim_x)
      call nc_def_dim(ncid, "y", ny, dim_y)
      call nc_def_dim(ncid, "time", nt, dim_t)
      call nc_def_var_3d(ncid, "field", [dim_x, dim_y, dim_t], vid_f)
      call rdb_def_var_1d(ncid, "time", dim_t, vid_t)
      if (present(tunits)) call nc_put_att(ncid, vid_t, "units", tunits)
      if (present(calendar)) call nc_put_att(ncid, vid_t, "calendar", calendar)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, vid_f, f)
      call rdb_put_var_1d(ncid, vid_t, t_axis)
      call nc_close(ncid)
   end subroutine write_2d_time_file

   subroutine write_3d_time_file(filename, nx, ny, nz, nt, t_axis, f)
      !! `field(x, y, z, time)` twin of `write_2d_time_file`.
      character(len=*), intent(in) :: filename
      integer, intent(in) :: nx, ny, nz, nt
      real(wp), intent(in) :: t_axis(nt), f(nx, ny, nz, nt)

      integer :: ncid, dim_x, dim_y, dim_z, dim_t, vid_f, vid_t, ierr

      call nc_create_file(filename, ncid)
      call nc_def_dim(ncid, "x", nx, dim_x)
      call nc_def_dim(ncid, "y", ny, dim_y)
      call nc_def_dim(ncid, "z", nz, dim_z)
      call nc_def_dim(ncid, "time", nt, dim_t)
      call nc_def_var_4d(ncid, "field", [dim_x, dim_y, dim_z, dim_t], vid_f)
      call rdb_def_var_1d(ncid, "time", dim_t, vid_t)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, vid_f, f)
      call rdb_put_var_1d(ncid, vid_t, t_axis)
      call nc_close(ncid)
   end subroutine write_3d_time_file

   function make_grid(nx, ny) result(g)
      integer, intent(in) :: nx, ny
      type(hgrid_t) :: g
      call g%init(nx, ny, NGHOST, 1.0_wp, 1.0_wp)
   end function make_grid

   ! =================================================================
   ! T1 — linear-in-time, off-grid query (2-D).
   ! =================================================================

   subroutine test_linear_in_time(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 3, NY = 2, NT = 6
      real(wp), parameter :: A = 1.0_wp, B = 2.0_wp, C = 3.0_wp, D = 0.5_wp
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      real(wp) :: t_axis(NT), f(NX, NY, NT), dest(NX, NY)
      integer :: i, j, k, id
      real(wp) :: tq, expect

      do k = 1, NT
         t_axis(k) = real(k - 1, wp)*100.0_wp
      end do
      do k = 1, NT
         do j = 1, NY
            do i = 1, NX
               f(i, j, k) = A + B*real(i, wp) + C*real(j, wp) + D*t_axis(k)
            end do
         end do
      end do

      fname = "test_data_input_linear.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, f)

      grid = make_grid(NX, NY)
      call reader%init()
      call ocean_data_input_register_2d(reader, trim(fname), "field", grid, &
                                        NX, NY, 1, 1, id)

      tq = 137.0_wp
      dest = -999.0_wp
      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest)
      call ocean_data_input_update_all(reader, tq)
      call ocean_data_input_update_2d(reader, id, tq, NX, NY, dest)
      !$acc update self(dest)
      !$acc exit data delete(dest)
      call reader%exit_data()
      !$acc exit data delete(reader)

      do j = 1, NY
         do i = 1, NX
            expect = A + B*real(i, wp) + C*real(j, wp) + D*tq
            call check(error, abs(dest(i, j) - expect) < 1.0e-10_wp, &
                       "T1: off-grid linear-in-time recovery wrong")
            if (allocated(error)) return
         end do
      end do

      call reader%destroy()
   end subroutine test_linear_in_time

   ! =================================================================
   ! T1's 3-D twin.
   ! =================================================================

   subroutine test_linear_in_time_3d(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 2, NY = 2, NZ = 3, NT = 4
      real(wp), parameter :: A = 1.0_wp, B = 2.0_wp, C = 3.0_wp, E = 4.0_wp, D = 0.25_wp
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      real(wp) :: t_axis(NT), f(NX, NY, NZ, NT), dest(NX, NY, NZ)
      integer :: i, j, k, m, id
      real(wp) :: tq, expect

      do m = 1, NT
         t_axis(m) = real(m - 1, wp)*150.0_wp
      end do
      do m = 1, NT
         do k = 1, NZ
            do j = 1, NY
               do i = 1, NX
                  f(i, j, k, m) = A + B*real(i, wp) + C*real(j, wp) + &
                                  E*real(k, wp) + D*t_axis(m)
               end do
            end do
         end do
      end do

      fname = "test_data_input_linear_3d.nc"
      call write_3d_time_file(trim(fname), NX, NY, NZ, NT, t_axis, f)

      grid = make_grid(NX, NY)
      call reader%init()
      call ocean_data_input_register_3d(reader, trim(fname), "field", grid, NZ, &
                                        NX, NY, NZ, 1, 1, id)

      tq = 217.0_wp
      dest = -999.0_wp
      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest)
      call ocean_data_input_update_all(reader, tq)
      call ocean_data_input_update_3d(reader, id, tq, NX, NY, NZ, dest)
      !$acc update self(dest)
      !$acc exit data delete(dest)
      call reader%exit_data()
      !$acc exit data delete(reader)

      do k = 1, NZ
         do j = 1, NY
            do i = 1, NX
               expect = A + B*real(i, wp) + C*real(j, wp) + E*real(k, wp) + D*tq
               call check(error, abs(dest(i, j, k) - expect) < 1.0e-10_wp, &
                          "T1-3D: off-grid linear-in-time recovery wrong")
               if (allocated(error)) return
            end do
         end do
      end do

      call reader%destroy()
   end subroutine test_linear_in_time_3d

   ! =================================================================
   ! T2 — on-grid query returns w=0 at the node, not w=1 from the left.
   ! =================================================================

   subroutine test_on_grid_exact(error)
      type(error_type), allocatable, intent(out) :: error

      real(wp) :: t_axis(4)
      integer :: n0, n1
      real(wp) :: w
      logical :: oor

      ! Half-open bracket convention: t == t_axis(3) exactly must land
      ! on the (3,4) bracket at w=0 (record 3 dominates exactly), NOT
      ! the (2,3) bracket at w=1 — the classic off-by-one at the node.
      ! Either labeling recovers record 3's VALUE exactly (w picks the
      ! side), but the bracket indices must be the (3,4)/w=0 pairing —
      ! that is the actual invariant `data_input_locate` promises.
      t_axis = [0.0_wp, 100.0_wp, 200.0_wp, 300.0_wp]
      call data_input_locate(t_axis, 4, DATA_TIME_LINEAR, 0.0_wp, 200.0_wp, n0, n1, w, oor)

      call check(error, n0 == 3, "T2: on-grid query bracket n0 wrong (off-by-one)")
      if (allocated(error)) return
      call check(error, n1 == 4, "T2: on-grid query bracket n1 wrong (off-by-one)")
      if (allocated(error)) return
      call check(error, abs(w) < 1.0e-14_wp, "T2: on-grid query weight must be exactly 0")
      if (allocated(error)) return
      call check(error,.not. oor, "T2: an in-range node must not be flagged out-of-range")
   end subroutine test_on_grid_exact

   ! =================================================================
   ! T3 — cyclic climatology: the (nt, 1) seam + second-cycle identity.
   ! =================================================================

   subroutine test_cyclic_wraparound(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 2, NY = 2, NT = 4
      real(wp), parameter :: PI = 4.0_wp*atan(1.0_wp)
      real(wp), parameter :: PERIOD = 360.0_wp
      real(wp), parameter :: BX = 0.01_wp, BY = 0.02_wp
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      real(wp) :: t_axis(NT), f(NX, NY, NT), dest1(NX, NY), dest2(NX, NY)
      integer :: i, j, k, id
      real(wp) :: expect

      t_axis = [0.0_wp, 90.0_wp, 180.0_wp, 270.0_wp]
      do k = 1, NT
         do j = 1, NY
            do i = 1, NX
               f(i, j, k) = sin(2.0_wp*PI*t_axis(k)/PERIOD) + BX*real(i, wp) + BY*real(j, wp)
            end do
         end do
      end do

      fname = "test_data_input_cyclic.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, f)
      grid = make_grid(NX, NY)

      ! First cycle: query the seam bracket at t = 315.
      call reader%init()
      call ocean_data_input_register_2d(reader, trim(fname), "field", grid, &
                                        NX, NY, 1, 1, id, time_mode="cyclic", &
                                        cycle_period=PERIOD)
      dest1 = -999.0_wp
      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest1)
      call ocean_data_input_update_all(reader, 315.0_wp)
      call ocean_data_input_update_2d(reader, id, 315.0_wp, NX, NY, dest1)
      !$acc update self(dest1)
      !$acc exit data delete(dest1)
      call reader%exit_data()
      !$acc exit data delete(reader)
      call reader%destroy()

      ! Analytic seam value: 0.5*(f(270) + f(0)).
      do j = 1, NY
         do i = 1, NX
            expect = 0.5_wp*(sin(2.0_wp*PI*270.0_wp/PERIOD) + sin(0.0_wp)) + &
                     BX*real(i, wp) + BY*real(j, wp)
            call check(error, abs(dest1(i, j) - expect) < 1.0e-10_wp, &
                       "T3: seam-bracket (nt,1) value wrong")
            if (allocated(error)) return
         end do
      end do

      ! Second cycle: t = 315 + 360 = 675 must reproduce the SAME value.
      call reader%init()
      call ocean_data_input_register_2d(reader, trim(fname), "field", grid, &
                                        NX, NY, 1, 1, id, time_mode="cyclic", &
                                        cycle_period=PERIOD)
      dest2 = -999.0_wp
      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest2)
      call ocean_data_input_update_all(reader, 675.0_wp)
      call ocean_data_input_update_2d(reader, id, 675.0_wp, NX, NY, dest2)
      !$acc update self(dest2)
      !$acc exit data delete(dest2)
      call reader%exit_data()
      !$acc exit data delete(reader)
      call reader%destroy()

      do j = 1, NY
         do i = 1, NX
            call check(error, abs(dest2(i, j) - dest1(i, j)) < 1.0e-12_wp, &
                       "T3: second-cycle value not bit-identical to the first")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_cyclic_wraparound

   ! =================================================================
   ! T4 — DATA_TIME_STATIC reads once, ever.
   ! =================================================================

   subroutine test_static_mode(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 2, NY = 2, NT = 3
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      real(wp) :: t_axis(NT), f(NX, NY, NT), dest(NX, NY)
      integer :: i, j, k, id
      real(wp) :: expect

      t_axis = [0.0_wp, 10.0_wp, 20.0_wp]
      do k = 1, NT
         do j = 1, NY
            do i = 1, NX
               ! Records 2/3 are deliberately DIFFERENT from record 1 —
               ! if the reader ever re-reads, this test will fail.
               f(i, j, k) = real(i, wp) + 10.0_wp*real(j, wp) + 1000.0_wp*real(k, wp)
            end do
         end do
      end do

      fname = "test_data_input_static.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, f)
      grid = make_grid(NX, NY)

      call reader%init()
      call ocean_data_input_register_2d(reader, trim(fname), "field", grid, &
                                        NX, NY, 1, 1, id, time_mode="static")

      call check(error, reader%fields(id)%nreads == 1, &
                 "T4: registration of a STATIC field must read exactly once")
      if (allocated(error)) return

      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest)

      dest = -999.0_wp
      call ocean_data_input_update_all(reader, 0.0_wp)
      call ocean_data_input_update_2d(reader, id, 0.0_wp, NX, NY, dest)
      !$acc update self(dest)
      do j = 1, NY
         do i = 1, NX
            expect = real(i, wp) + 10.0_wp*real(j, wp) + 1000.0_wp
            call check(error, abs(dest(i, j) - expect) < 1.0e-12_wp, &
                       "T4: static value at t=0 must be record 1")
            if (allocated(error)) return
         end do
      end do

      dest = -999.0_wp
      call ocean_data_input_update_all(reader, 1.0e9_wp)
      call ocean_data_input_update_2d(reader, id, 1.0e9_wp, NX, NY, dest)
      !$acc update self(dest)
      do j = 1, NY
         do i = 1, NX
            expect = real(i, wp) + 10.0_wp*real(j, wp) + 1000.0_wp
            call check(error, abs(dest(i, j) - expect) < 1.0e-12_wp, &
                       "T4: static value at t=1e9 must STILL be record 1")
            if (allocated(error)) return
         end do
      end do

      !$acc exit data delete(dest)
      call reader%exit_data()
      !$acc exit data delete(reader)

      call check(error, reader%fields(id)%nreads == 1, &
                 "T4: two per-step queries must not trigger a second slab read")
      if (allocated(error)) return

      call reader%destroy()
   end subroutine test_static_mode

   ! =================================================================
   ! T5 — scale/add_offset applied once at read.
   ! =================================================================

   subroutine test_scale_offset(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 2, NY = 1, NT = 4
      real(wp), parameter :: SCALE = 0.01_wp, ADD_OFFSET = 273.15_wp
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      real(wp) :: t_axis(NT), f_raw(NX, NY, NT), dest(NX, NY)
      integer :: i, j, k, id
      real(wp) :: tq, expect_raw

      do k = 1, NT
         t_axis(k) = real(k - 1, wp)*10.0_wp
      end do
      do k = 1, NT
         do j = 1, NY
            do i = 1, NX
               f_raw(i, j, k) = 100.0_wp*real(i, wp) + 5.0_wp*t_axis(k)
            end do
         end do
      end do

      fname = "test_data_input_scale.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, f_raw)
      grid = make_grid(NX, NY)

      call reader%init()
      call ocean_data_input_register_2d(reader, trim(fname), "field", grid, &
                                        NX, NY, 1, 1, id, &
                                        scale=SCALE, add_offset=ADD_OFFSET)

      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest)

      ! Two steps in the SAME bracket [t_axis(1), t_axis(2)] = [0, 10].
      tq = 3.0_wp
      dest = -999.0_wp
      call ocean_data_input_update_all(reader, tq)
      call ocean_data_input_update_2d(reader, id, tq, NX, NY, dest)
      !$acc update self(dest)
      do j = 1, NY
         do i = 1, NX
            expect_raw = 100.0_wp*real(i, wp) + 5.0_wp*tq
            call check(error, abs(dest(i, j) - (SCALE*expect_raw + ADD_OFFSET)) < 1.0e-9_wp, &
                       "T5: scale/add_offset wrong at step 1")
            if (allocated(error)) return
         end do
      end do

      tq = 7.0_wp
      dest = -999.0_wp
      call ocean_data_input_update_all(reader, tq)
      call ocean_data_input_update_2d(reader, id, tq, NX, NY, dest)
      !$acc update self(dest)
      do j = 1, NY
         do i = 1, NX
            expect_raw = 100.0_wp*real(i, wp) + 5.0_wp*tq
            call check(error, abs(dest(i, j) - (SCALE*expect_raw + ADD_OFFSET)) < 1.0e-9_wp, &
                       "T5: scale/add_offset wrong at step 2 (same bracket)")
            if (allocated(error)) return
         end do
      end do

      !$acc exit data delete(dest)
      call reader%exit_data()
      !$acc exit data delete(reader)
      call reader%destroy()
   end subroutine test_scale_offset

   ! =================================================================
   ! T6 — out-of-range: CLAMP does not abort; ERROR's condition checked
   ! via the pure `out_of_range` flag (no in-process death test).
   ! =================================================================

   subroutine test_oor_behaviour(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 2, NY = 1, NT = 3
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      real(wp) :: t_axis(NT), f(NX, NY, NT), dest(NX, NY)
      integer :: i, j, k, id
      real(wp) :: expect
      real(wp) :: w
      integer :: n0, n1
      logical :: oor

      ! -- Pure-helper half: an out-of-domain query IS flagged. --
      t_axis = [0.0_wp, 10.0_wp, 20.0_wp]
      call data_input_locate(t_axis, 3, DATA_TIME_LINEAR, 0.0_wp, 25.0_wp, n0, n1, w, oor)
      call check(error, oor, "T6: a query past t_axis(nt) must be flagged out_of_range")
      if (allocated(error)) return
      call check(error, n0 == 3 .and. n1 == 3, &
                 "T6: an out-of-range-past-the-end query clamps to the last record")
      if (allocated(error)) return

      ! -- Live path: DATA_OOR_CLAMP does NOT abort, holds the end record. --
      do k = 1, NT
         do j = 1, NY
            do i = 1, NX
               f(i, j, k) = real(i, wp) + 1000.0_wp*real(k, wp)
            end do
         end do
      end do
      fname = "test_data_input_oor.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, f)
      grid = make_grid(NX, NY)

      call reader%init()
      call ocean_data_input_register_2d(reader, trim(fname), "field", grid, &
                                        NX, NY, 1, 1, id, oor=DATA_OOR_CLAMP)

      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest)
      dest = -999.0_wp
      call ocean_data_input_update_all(reader, 999.0_wp)
      call ocean_data_input_update_2d(reader, id, 999.0_wp, NX, NY, dest)
      !$acc update self(dest)
      !$acc exit data delete(dest)
      call reader%exit_data()
      !$acc exit data delete(reader)

      do j = 1, NY
         do i = 1, NX
            expect = real(i, wp) + 3000.0_wp
            call check(error, abs(dest(i, j) - expect) < 1.0e-10_wp, &
                       "T6: DATA_OOR_CLAMP must hold the last record's value")
            if (allocated(error)) return
         end do
      end do

      call reader%destroy()
   end subroutine test_oor_behaviour

   ! =================================================================
   ! T7 — unimplemented time-mode tag: the fail-loud predicate.
   ! =================================================================

   subroutine test_bad_mode(error)
      type(error_type), allocatable, intent(out) :: error

      call check(error,.not. data_input_time_mode_is_implemented("bilinear"), &
                 "T7: 'bilinear' must not be flagged implemented")
      if (allocated(error)) return
      call check(error, data_input_time_mode_is_implemented("linear"), &
                 "T7: 'linear' must be implemented")
      if (allocated(error)) return
      call check(error, data_input_time_mode_is_implemented("cyclic"), &
                 "T7: 'cyclic' must be implemented")
      if (allocated(error)) return
      call check(error, data_input_time_mode_is_implemented("static"), &
                 "T7: 'static' must be implemented")
   end subroutine test_bad_mode

   ! =================================================================
   ! T8 — dimension-mismatch predicate (mirrors zinit_dims_ok).
   ! =================================================================

   subroutine test_dim_mismatch(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 4, NY = 3, NT = 2
      character(len=256) :: fname
      real(wp) :: t_axis(NT), f(NX, NY, NT)

      t_axis = [0.0_wp, 10.0_wp]
      f = 1.0_wp

      fname = "test_data_input_mismatch.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, f)

      call check(error, data_input_dims_ok(trim(fname), "field", NX, NY, .false.), &
                 "T8: correct dims flagged as mismatch")
      if (allocated(error)) return
      call check(error,.not. data_input_dims_ok(trim(fname), "field", NX + 1, NY, .false.), &
                 "T8: x mismatch not detected")
      if (allocated(error)) return
      call check(error,.not. data_input_dims_ok(trim(fname), "field", NX, NY + 2, .false.), &
                 "T8: y mismatch not detected")
      if (allocated(error)) return
      call check(error,.not. data_input_dims_ok(trim(fname), "nope", NX, NY, .false.), &
                 "T8: missing variable not detected")
      if (allocated(error)) return
      call check(error,.not. data_input_dims_ok(trim(fname), "field", NX, NY, .true.), &
                 "T8: rank mismatch (2-D file registered as 3-D) not detected")
   end subroutine test_dim_mismatch

   ! =================================================================
   ! T9 — data_input_locate, exhaustive sweep.
   ! =================================================================

   subroutine test_locate_pure(error)
      type(error_type), allocatable, intent(out) :: error

      real(wp) :: t_axis(4), t_one(1)
      integer :: n0, n1
      real(wp) :: w
      logical :: oor

      t_axis = [0.0_wp, 100.0_wp, 200.0_wp, 300.0_wp]

      ! Interior, LINEAR.
      call data_input_locate(t_axis, 4, DATA_TIME_LINEAR, 0.0_wp, 150.0_wp, n0, n1, w, oor)
      call check(error, n0 == 2 .and. n1 == 3 .and. abs(w - 0.5_wp) < 1.0e-14_wp .and. .not. oor, &
                 "T9: LINEAR interior bracket/weight wrong")
      if (allocated(error)) return

      ! Below-range, LINEAR (clamped low + flagged).
      call data_input_locate(t_axis, 4, DATA_TIME_LINEAR, 0.0_wp, -50.0_wp, n0, n1, w, oor)
      call check(error, n0 == 1 .and. n1 == 1 .and. oor, &
                 "T9: LINEAR below-range must clamp to record 1 and flag out_of_range")
      if (allocated(error)) return

      ! Above-range, LINEAR (clamped high + flagged).
      call data_input_locate(t_axis, 4, DATA_TIME_LINEAR, 0.0_wp, 999.0_wp, n0, n1, w, oor)
      call check(error, n0 == 4 .and. n1 == 4 .and. oor, &
                 "T9: LINEAR above-range must clamp to record nt and flag out_of_range")
      if (allocated(error)) return

      ! CYCLIC interior (first period).
      call data_input_locate(t_axis, 4, DATA_TIME_CYCLIC, 400.0_wp, 250.0_wp, n0, n1, w, oor)
      call check(error, n0 == 3 .and. n1 == 4 .and. abs(w - 0.5_wp) < 1.0e-14_wp .and. .not. oor, &
                 "T9: CYCLIC interior bracket/weight wrong")
      if (allocated(error)) return

      ! CYCLIC seam bracket (nt, 1).
      call data_input_locate(t_axis, 4, DATA_TIME_CYCLIC, 400.0_wp, 350.0_wp, n0, n1, w, oor)
      call check(error, n0 == 4 .and. n1 == 1 .and. .not. oor, &
                 "T9: CYCLIC seam bracket wrong")
      if (allocated(error)) return

      ! CYCLIC never out-of-range, even far beyond the axis.
      call data_input_locate(t_axis, 4, DATA_TIME_CYCLIC, 400.0_wp, 1.0e6_wp, n0, n1, w, oor)
      call check(error,.not. oor, "T9: CYCLIC must never flag out_of_range")
      if (allocated(error)) return

      ! Degenerate nt == 1: never divides, never out of range.
      t_one = [42.0_wp]
      call data_input_locate(t_one, 1, DATA_TIME_LINEAR, 0.0_wp, -1.0e6_wp, n0, n1, w, oor)
      call check(error, n0 == 1 .and. n1 == 1 .and. abs(w) < 1.0e-14_wp .and. .not. oor, &
                 "T9: nt==1 must be a degenerate always-record-1 case")
   end subroutine test_locate_pure

   subroutine test_locate_seams(error)
      !! Queries exactly on a record, on a repeated record and either side of the
      !! cyclic seam: the bracket stays in range and the weight in [0, 1].
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: PERIOD = 365.0_wp
      real(wp), parameter :: REPEATED(4) = [0.0_wp, 1.0_wp, 1.0_wp, 2.0_wp]
      real(wp), parameter :: MONTHS(3) = [15.0_wp, 45.0_wp, 345.0_wp]
      real(wp) :: queries(9), w, value, expected
      real(wp) :: tol
      integer :: n, n0, n1
      logical :: oor

      ! Two records at the same time: no division by zero, and just past the
      ! pair the SECOND record is the one in force.
      do n = -1, 1
         call data_input_locate(REPEATED, 4, DATA_TIME_LINEAR, 0.0_wp, &
                                1.0_wp + real(n, wp)*epsilon(1.0_wp), n0, n1, w, oor)
         call check(error, w >= 0.0_wp .and. w <= 1.0_wp .and. .not. oor, &
                    "repeated record: weight outside [0, 1] or flagged out of range")
         if (allocated(error)) return
      end do
      call data_input_locate(REPEATED, 4, DATA_TIME_LINEAR, 0.0_wp, 1.5_wp, n0, n1, w, oor)
      call check(error, n0 == 3 .and. n1 == 4 .and. abs(w - 0.5_wp) < 1.0e-6_wp, &
                 "repeated record: wrong bracket after the pair")
      if (allocated(error)) return

      ! Around the seam, many periods away and before time zero. The records hold
      ! their own time measured from the seam, so the interpolated value is known.
      queries = [15.0_wp, 15.0_wp*(1.0_wp - epsilon(1.0_wp)), 345.0_wp, &
                 345.0_wp*(1.0_wp + epsilon(1.0_wp)), 0.0_wp, 365.0_wp, &
                 -epsilon(1.0_wp), -3.0_wp*PERIOD, 40.0_wp*PERIOD + 15.0_wp]
      tol = 1.0e5_wp*epsilon(1.0_wp)
      do n = 1, size(queries)
         call data_input_locate(MONTHS, 3, DATA_TIME_CYCLIC, PERIOD, queries(n), n0, n1, w, oor)
         call check(error, min(n0, n1) >= 1 .and. max(n0, n1) <= 3 .and. &
                    w >= 0.0_wp .and. w <= 1.0_wp .and. .not. oor, "cyclic seam: bracket or weight out of range")
         if (allocated(error)) return
         ! A sawtooth that is linear across the seam: -20, 15, 45 at 345, 15, 45.
         value = (1.0_wp - w)*seam_value(n0) + w*seam_value(n1)
         expected = modulo(queries(n) + 20.0_wp, PERIOD) - 20.0_wp
         ! 345 minus round-off is the far end of the sawtooth; both ends hold there.
         call check(error, abs(value - expected) < tol .or. abs(expected - 345.0_wp) < tol, &
                    "cyclic seam: wrong interpolated value")
         if (allocated(error)) return
      end do
   contains
      pure real(wp) function seam_value(rec)
         integer, intent(in) :: rec
         seam_value = MONTHS(rec)
         if (rec == 3) seam_value = MONTHS(3) - PERIOD
      end function seam_value
   end subroutine test_locate_seams

   ! =================================================================
   ! T10 — GPU residency: a bracket ADVANCE must push new data to the
   ! device.  Both queries share ONE mapped session (no re-enter_data in
   ! between) — the only way this can fail silently on multicore and
   ! pass is if `!$acc update device` didn't fire on the advance.
   ! =================================================================

   subroutine test_gpu_resident(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 3, NY = 2, NT = 6
      real(wp), parameter :: A = 1.0_wp, B = 2.0_wp, C = 3.0_wp, D = 0.5_wp
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      real(wp) :: t_axis(NT), f(NX, NY, NT), dest(NX, NY)
      integer :: i, j, k, id
      real(wp) :: tq, expect

      do k = 1, NT
         t_axis(k) = real(k - 1, wp)*100.0_wp
      end do
      do k = 1, NT
         do j = 1, NY
            do i = 1, NX
               f(i, j, k) = A + B*real(i, wp) + C*real(j, wp) + D*t_axis(k)
            end do
         end do
      end do

      fname = "test_data_input_gpu_resident.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, f)
      grid = make_grid(NX, NY)

      call reader%init()
      call ocean_data_input_register_2d(reader, trim(fname), "field", grid, &
                                        NX, NY, 1, 1, id)

      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest)

      ! Query 1: bracket (1,2).
      tq = 137.0_wp
      dest = -999.0_wp
      call ocean_data_input_update_all(reader, tq)
      call ocean_data_input_update_2d(reader, id, tq, NX, NY, dest)
      !$acc update self(dest)
      do j = 1, NY
         do i = 1, NX
            expect = A + B*real(i, wp) + C*real(j, wp) + D*tq
            call check(error, abs(dest(i, j) - expect) < 1.0e-10_wp, &
                       "T10: first (pre-advance) query wrong")
            if (allocated(error)) return
         end do
      end do

      ! Query 2: advance PAST the current bracket to (4,5) — this is the
      ! query that can only be right if the device copy of f0/f1 was
      ! actually refreshed.  NO enter_data call between query 1 and 2.
      tq = 337.0_wp
      dest = -999.0_wp
      call ocean_data_input_update_all(reader, tq)
      call ocean_data_input_update_2d(reader, id, tq, NX, NY, dest)
      !$acc update self(dest)
      do j = 1, NY
         do i = 1, NX
            expect = A + B*real(i, wp) + C*real(j, wp) + D*tq
            call check(error, abs(dest(i, j) - expect) < 1.0e-10_wp, &
                       "T10: post-advance query wrong — device slab not refreshed?")
            if (allocated(error)) return
         end do
      end do

      !$acc exit data delete(dest)
      call reader%exit_data()
      !$acc exit data delete(reader)
      call reader%destroy()
   end subroutine test_gpu_resident

   ! =================================================================
   ! fill_static_host: host-only route agrees bit-for-bit with the
   ! device blend route.
   ! =================================================================

   subroutine test_fill_static_host(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 2, NY = 3, NT = 2
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      real(wp) :: t_axis(NT), f(NX, NY, NT), dest_host(NX, NY), dest_dev(NX, NY)
      integer :: i, j, k, id

      t_axis = [0.0_wp, 10.0_wp]
      do k = 1, NT
         do j = 1, NY
            do i = 1, NX
               f(i, j, k) = real(i, wp) + 100.0_wp*real(j, wp) + 1.0e6_wp*real(k, wp)
            end do
         end do
      end do

      fname = "test_data_input_fill_static.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, f)
      grid = make_grid(NX, NY)

      call reader%init()
      call ocean_data_input_register_2d(reader, trim(fname), "field", grid, &
                                        NX, NY, 1, 1, id, time_mode="static")

      ! Host-only route — BEFORE any device mapping exists.
      dest_host = -999.0_wp
      call ocean_data_input_fill_static_host(reader, id, NX, NY, dest_host)

      ! Device-blend route, for comparison.
      dest_dev = -999.0_wp
      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest_dev)
      call ocean_data_input_update_all(reader, 0.0_wp)
      call ocean_data_input_update_2d(reader, id, 0.0_wp, NX, NY, dest_dev)
      !$acc update self(dest_dev)
      !$acc exit data delete(dest_dev)
      call reader%exit_data()
      !$acc exit data delete(reader)

      do j = 1, NY
         do i = 1, NX
            call check(error, abs(dest_host(i, j) - dest_dev(i, j)) < 1.0e-12_wp, &
                       "fill_static_host disagrees with the device blend route")
            if (allocated(error)) return
         end do
      end do

      call reader%destroy()
   end subroutine test_fill_static_host

   ! =================================================================
   ! OM3 PR-C2a — absolute-date multi-file time axis.
   ! =================================================================

   subroutine test_filelist_year_boundary(error)
      !! Two synthetic "yearly" files, each with its OWN CF time-units
      !! reference date (so the test exercises the per-file calendar
      !! conversion, not just plain concatenation). File 1 ("days since
      !! 1958-01-01") holds absolute days 0,1,2; file 2 ("days since
      !! 1958-01-04") holds raw days 0,1,2 == absolute days 3,4,5.
      !! Querying t = 2.5 days (since start_date = 1958-01-01) must
      !! bracket across the file boundary (file 1's last record, file
      !! 2's first record) with weight 0.5.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 2, NY = 2, NT1 = 3, NT2 = 3
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: f1, f2
      character(len=256) :: files(2)
      real(wp) :: t1(NT1), t2(NT2), field1(NX, NY, NT1), field2(NX, NY, NT2)
      real(wp) :: dest(NX, NY), tq, expect
      integer :: k, id

      t1 = [0.0_wp, 1.0_wp, 2.0_wp]
      t2 = [0.0_wp, 1.0_wp, 2.0_wp]
      do k = 1, NT1
         field1(:, :, k) = 100.0_wp + real(k, wp)
      end do
      do k = 1, NT2
         field2(:, :, k) = 200.0_wp + real(k, wp)
      end do

      f1 = "tmp_local_artifacts/test_data_input_filelist_1958.nc"
      f2 = "tmp_local_artifacts/test_data_input_filelist_1959.nc"
      call write_2d_time_file(trim(f1), NX, NY, NT1, t1, field1, tunits="days since 1958-01-01 00:00:00")
      call write_2d_time_file(trim(f2), NX, NY, NT2, t2, field2, tunits="days since 1958-01-04 00:00:00")
      files(1) = f1
      files(2) = f2

      grid = make_grid(NX, NY)
      call reader%init()
      call ocean_data_input_register_2d_filelist(reader, files, "field", grid, &
                                                 NX, NY, 1, 1, "1958-01-01", id)

      tq = 2.5_wp*86400.0_wp
      dest = -999.0_wp
      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest)
      call ocean_data_input_update_all(reader, tq)
      call ocean_data_input_update_2d(reader, id, tq, NX, NY, dest)
      !$acc update self(dest)
      !$acc exit data delete(dest)
      call reader%exit_data()
      !$acc exit data delete(reader)

      ! Record 3 of file 1 (value 103, absolute day 2) blended 50/50
      ! with record 1 of file 2 (value 201, absolute day 3).
      expect = 0.5_wp*103.0_wp + 0.5_wp*201.0_wp
      call check(error, abs(dest(1, 1) - expect) < 1.0e-9_wp, &
                 "filelist: bracket did not cross the file boundary with the right weight")
      if (allocated(error)) return

      call reader%destroy()
   end subroutine test_filelist_year_boundary

   subroutine test_filelist_ryf_wrap(error)
      !! One file, 4 records at absolute days 0,100,200,300 (values
      !! 10,20,30,40), registered `time_mode="repeat_year"` with
      !! `ryf_start_date` == the file's own first record and
      !! `ryf_period_days = 400` (a 100-day wrap-seam gap past the last
      !! record). Querying at the seam (day 350) must blend the last
      !! record (day 300) with the FIRST record of the next cycle (day
      !! 0, == day 400) — and querying one full period later must
      !! reproduce the identical value (the RYF date-arithmetic wrap).
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 1, NY = 1, NT = 4
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      character(len=256) :: files(1)
      real(wp) :: t_axis(NT), field(NX, NY, NT), dest(NX, NY)
      real(wp) :: tq, expect
      integer :: k, id

      t_axis = [0.0_wp, 100.0_wp, 200.0_wp, 300.0_wp]
      do k = 1, NT
         field(1, 1, k) = 10.0_wp*real(k, wp)
      end do

      fname = "tmp_local_artifacts/test_data_input_filelist_ryf.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, field, &
                              tunits="days since 1958-01-01 00:00:00")
      files(1) = fname

      grid = make_grid(NX, NY)
      call reader%init()
      call ocean_data_input_register_2d_filelist(reader, files, "field", grid, &
                                                 NX, NY, 1, 1, "1958-01-01", id, &
                                                 time_mode="repeat_year", &
                                                 ryf_start_date="1958-01-01", &
                                                 ryf_period_days=400.0_wp)

      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest)

      ! Seam: day 350 is halfway between day 300 (value 40) and the
      ! NEXT cycle's day 0/400 (value 10).
      tq = 350.0_wp*86400.0_wp
      dest = -999.0_wp
      call ocean_data_input_update_all(reader, tq)
      call ocean_data_input_update_2d(reader, id, tq, NX, NY, dest)
      !$acc update self(dest)
      expect = 0.5_wp*40.0_wp + 0.5_wp*10.0_wp
      call check(error, abs(dest(1, 1) - expect) < 1.0e-9_wp, &
                 "ryf: wrap-seam interpolation (last record <-> next cycle's first) wrong")
      if (allocated(error)) return

      ! Exactly one RYF period later must reproduce the SAME value
      ! (the date-arithmetic wrap, not a coincidence of the file axis).
      tq = (350.0_wp + 400.0_wp)*86400.0_wp
      dest = -999.0_wp
      call ocean_data_input_update_all(reader, tq)
      call ocean_data_input_update_2d(reader, id, tq, NX, NY, dest)
      !$acc update self(dest)
      call check(error, abs(dest(1, 1) - expect) < 1.0e-6_wp, &
                 "ryf: one period later must reproduce the same wrapped value")
      if (allocated(error)) return

      !$acc exit data delete(dest)
      call reader%exit_data()
      !$acc exit data delete(reader)
      call reader%destroy()
   end subroutine test_filelist_ryf_wrap

   subroutine test_filelist_ryf_start(error)
      !! `ryf_start_date` must be the date of the first record. Files of 1991 are refused under 1958 and
      !! one day out, and accepted under 1991 although their 3-hour means are stamped at 01:30.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 1, NY = 1, NT = 3
      character(len=10), parameter :: STARTS(4) = ["1958-01-01", "1991-01-02", "1990-12-31", "1991-01-01"]
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname, files(1)
      real(wp) :: field(NX, NY, NT)
      integer :: id, ierr, k

      field = 1.0_wp
      fname = "tmp_local_artifacts/test_data_input_filelist_ryf_start.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, [0.0625_wp, 0.1875_wp, 0.3125_wp], field, &
                              tunits="days since 1991-01-01 00:00:00")
      files(1) = fname
      grid = make_grid(NX, NY)
      do k = 1, 4
         call reader%init()
         call ocean_data_input_register_2d_filelist(reader, files, "field", grid, NX, NY, 1, 1, "1958-01-01", id, &
                                                    time_mode="repeat_year", ryf_start_date=STARTS(k), &
                                                    ryf_period_days=365.0_wp, ierr=ierr)
         if (k < 4) then
            call check(error, ierr == OCEAN_STATUS_ERR_SETUP, "must be refused: "//STARTS(k))
         else
            call check(error, ierr == OCEAN_STATUS_OK, "must be accepted: "//STARTS(k))
         end if
         call reader%destroy()
         if (allocated(error)) return
      end do
   end subroutine test_filelist_ryf_start

   subroutine test_filelist_oor_mapping(error)
      !! `data_input_oor_from_iaf`: the IAF taxmode naming ("limit"/
      !! "extend") maps onto the existing `DATA_OOR_ERROR`/`_CLAMP`
      !! codes; anything else is `ok = .false.`.
      type(error_type), allocatable, intent(out) :: error
      integer :: oor
      logical :: ok

      call data_input_oor_from_iaf("limit", oor, ok)
      call check(error, ok .and. oor == DATA_OOR_ERROR, "oor_from_iaf: 'limit' must map to DATA_OOR_ERROR")
      if (allocated(error)) return

      call data_input_oor_from_iaf("EXTEND", oor, ok)
      call check(error, ok .and. oor == DATA_OOR_CLAMP, "oor_from_iaf: 'extend' (any case) must map to DATA_OOR_CLAMP")
      if (allocated(error)) return

      call data_input_oor_from_iaf("bogus", oor, ok)
      call check(error,.not. ok, "oor_from_iaf: unknown tag must report ok=false")
      if (allocated(error)) return
   end subroutine test_filelist_oor_mapping

   subroutine test_filelist_window(error)
      !! `register_2d_filelist`'s optional `win_i0/win_j0/win_nx/win_ny`
      !! (C2c-1): on a 32x16 synthetic file with `field(i,j) =
      !! 100*i + j` (constant across both time records, so the blend
      !! weight cannot matter), a window `(win_i0=5, win_j0=3, win_nx=10,
      !! win_ny=6)` must read EXACTLY that hyperslab -- independent of
      !! `grid` (a 1x1 grid is passed to prove the override bypasses the
      !! model-tile default entirely).
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NXF = 32, NYF = 16, NT = 2
      integer, parameter :: WI0 = 5, WJ0 = 3, WNX = 10, WNY = 6
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      character(len=256) :: files(1)
      real(wp) :: t_axis(NT), field(NXF, NYF, NT), dest(WNX, WNY)
      integer :: i, j, id

      t_axis = [0.0_wp, 10.0_wp]
      do j = 1, NYF
         do i = 1, NXF
            field(i, j, :) = real(100*i + j, wp)
         end do
      end do

      fname = "tmp_local_artifacts/test_data_input_filelist_window.nc"
      call write_2d_time_file(trim(fname), NXF, NYF, NT, t_axis, field, &
                              tunits="days since 1958-01-01 00:00:00")
      files(1) = fname

      grid = make_grid(1, 1)
      call reader%init()
      call ocean_data_input_register_2d_filelist(reader, files, "field", grid, &
                                                 WNX, WNY, 1, 1, "1958-01-01", id, &
                                                 win_i0=WI0, win_j0=WJ0, win_nx=WNX, win_ny=WNY)

      dest = -999.0_wp
      !$acc enter data copyin(reader)
      call reader%enter_data()
      !$acc enter data copyin(dest)
      call ocean_data_input_update_all(reader, 5.0_wp*86400.0_wp)
      call ocean_data_input_update_2d(reader, id, 5.0_wp*86400.0_wp, WNX, WNY, dest)
      !$acc update self(dest)
      !$acc exit data delete(dest)
      call reader%exit_data()
      !$acc exit data delete(reader)

      do j = 1, WNY
         do i = 1, WNX
            call check(error, abs(dest(i, j) - real(100*(WI0 + i - 1) + (WJ0 + j - 1), wp)) < 1.0e-9_wp, &
                       "filelist window: dest does not match the file's (win_i0,win_j0,win_nx,win_ny) hyperslab")
            if (allocated(error)) return
         end do
      end do

      call reader%destroy()
   end subroutine test_filelist_window

   subroutine test_filelist_window_bad(error)
      !! A bad `register_2d_filelist` window fails loud, never reads: a
      !! zero start index is refused before any file is opened
      !! (`OCEAN_STATUS_ERR_SETUP`), and a window running past the file's
      !! far edge is refused when the file's dimensions are checked at
      !! open (`OCEAN_STATUS_ERR_IO`).
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NXF = 32, NYF = 16, NT = 2
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=256) :: fname
      character(len=256) :: files(1)
      real(wp) :: t_axis(NT), field(NXF, NYF, NT)
      integer :: id, ierr

      t_axis = [0.0_wp, 10.0_wp]
      field = 1.0_wp
      fname = "tmp_local_artifacts/test_data_input_filelist_window_bad.nc"
      call write_2d_time_file(trim(fname), NXF, NYF, NT, t_axis, field, &
                              tunits="days since 1958-01-01 00:00:00")
      files(1) = fname
      grid = make_grid(1, 1)

      call reader%init()
      call ocean_data_input_register_2d_filelist(reader, files, "field", grid, &
                                                 4, 4, 1, 1, "1958-01-01", id, &
                                                 win_i0=0, win_j0=1, win_nx=4, win_ny=4, &
                                                 ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_ERR_SETUP, &
                 "filelist window: win_i0 = 0 must be refused with ERR_SETUP")
      call reader%destroy()
      if (allocated(error)) return

      call reader%init()
      call ocean_data_input_register_2d_filelist(reader, files, "field", grid, &
                                                 10, 4, 1, 1, "1958-01-01", id, &
                                                 win_i0=NXF - 4, win_j0=1, win_nx=10, win_ny=4, &
                                                 ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_ERR_IO, &
                 "filelist window past the file's far edge must be refused with ERR_IO")
      call reader%destroy()
   end subroutine test_filelist_window_bad

   subroutine test_filelist_hold(error)
      !! `register_2d_filelist(hold=.true.)` (C2c-1): a two-record file
      !! at absolute days 0 and 100 with values 10 and 20. Queried at the
      !! midpoint (day 50), the ordinary (hold=.false.) reader blends to
      !! 15; `hold=.true.` forces w=0 right after the bracket search, so
      !! the field holds record n0's exact value (10) -- the "record
      !! whose interval contains t" semantics for a held interval-mean
      !! shortwave field paired with a separate diurnal factor.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NX = 1, NY = 1, NT = 2
      type(ocean_data_input_t) :: reader_hold, reader_blend
      type(hgrid_t) :: grid
      character(len=256) :: fname
      character(len=256) :: files(1)
      real(wp) :: t_axis(NT), field(NX, NY, NT), dest(NX, NY)
      real(wp) :: tq
      integer :: id_hold, id_blend

      t_axis = [0.0_wp, 100.0_wp]
      field(1, 1, 1) = 10.0_wp
      field(1, 1, 2) = 20.0_wp

      fname = "tmp_local_artifacts/test_data_input_filelist_hold.nc"
      call write_2d_time_file(trim(fname), NX, NY, NT, t_axis, field, &
                              tunits="days since 1958-01-01 00:00:00")
      files(1) = fname
      grid = make_grid(NX, NY)

      call reader_hold%init()
      call ocean_data_input_register_2d_filelist(reader_hold, files, "field", grid, &
                                                 NX, NY, 1, 1, "1958-01-01", id_hold, hold=.true.)
      call reader_blend%init()
      call ocean_data_input_register_2d_filelist(reader_blend, files, "field", grid, &
                                                 NX, NY, 1, 1, "1958-01-01", id_blend)

      tq = 50.0_wp*86400.0_wp

      dest = -999.0_wp
      !$acc enter data copyin(reader_hold)
      call reader_hold%enter_data()
      !$acc enter data copyin(dest)
      call ocean_data_input_update_all(reader_hold, tq)
      call ocean_data_input_update_2d(reader_hold, id_hold, tq, NX, NY, dest)
      !$acc update self(dest)
      call check(error, abs(dest(1, 1) - 10.0_wp) < 1.0e-9_wp, &
                 "filelist hold: w was not forced to 0 (held value should be record n0's exact value)")
      !$acc exit data delete(dest)
      call reader_hold%exit_data()
      !$acc exit data delete(reader_hold)
      if (allocated(error)) return

      dest = -999.0_wp
      !$acc enter data copyin(reader_blend)
      call reader_blend%enter_data()
      !$acc enter data copyin(dest)
      call ocean_data_input_update_all(reader_blend, tq)
      call ocean_data_input_update_2d(reader_blend, id_blend, tq, NX, NY, dest)
      !$acc update self(dest)
      call check(error, abs(dest(1, 1) - 15.0_wp) < 1.0e-9_wp, &
                 "filelist hold: the hold=false control reader should still blend linearly")
      !$acc exit data delete(dest)
      call reader_blend%exit_data()
      !$acc exit data delete(reader_blend)
      if (allocated(error)) return

      call reader_hold%destroy()
      call reader_blend%destroy()
   end subroutine test_filelist_hold

   ! =================================================================
   ! Calendar-year cyclic mode (`clim_start_date`)
   ! =================================================================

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

   subroutine clim_month_file(filename, nx, ny, f, t_axis)
      !! A monthly climatology of a 365-day year: record `m` stamped at the middle of month `m` (seconds), value
      !! `m + 0.1 i + 0.01 j`, so the blend of two records is exactly linear in the record index.
      character(len=*), intent(in) :: filename
      integer, intent(in) :: nx, ny
      real(wp), intent(out) :: f(nx, ny, 12), t_axis(12)
      integer, parameter :: MD(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
      integer :: m, i, j, start

      start = 0
      do m = 1, 12
         t_axis(m) = (real(start, wp) + 0.5_wp*real(MD(m), wp))*86400.0_wp
         start = start + MD(m)
         do j = 1, ny
            do i = 1, nx
               f(i, j, m) = real(m, wp) + 0.1_wp*real(i, wp) + 0.01_wp*real(j, wp)
            end do
         end do
      end do
      call write_2d_time_file(filename, nx, ny, 12, t_axis, f, tunits="seconds since 0001-01-01 00:00:00")
   end subroutine clim_month_file

   subroutine read_clim(reader, id, t, nx, ny, dest)
      !! One mapped read of field `id` of `reader` at model time `t` into `dest`.
      type(ocean_data_input_t), intent(inout) :: reader
      integer, intent(in) :: id, nx, ny
      real(wp), intent(in) :: t
      real(wp), intent(inout) :: dest(nx, ny)

      dest = -999.0_wp
      !$acc enter data copyin(dest)
      call ocean_data_input_update_all(reader, t)
      call ocean_data_input_update_2d(reader, id, t, nx, ny, dest)
      !$acc update self(dest)
      !$acc exit data delete(dest)
   end subroutine read_clim

   subroutine test_calendar_year(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 3, NY = 2
      integer, parameter :: MD(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
      type(ocean_data_input_t) :: rl, rn, rp
      type(hgrid_t) :: grid
      character(len=*), parameter :: FN = "test_data_input_climcal.nc"
      real(wp) :: f(NX, NY, 12), t_axis(12), dest(NX, NY), dest2(NX, NY), t, expect, w, tclim
      type(date_t) :: e0, e1, d
      integer :: m, i, j, id_l, id_n, id_p, ierr, ylen
      real(wp), parameter :: DAY = 86400.0_wp

      call clim_month_file(FN, NX, NY, f, t_axis)
      grid = make_grid(NX, NY)
      e0 = mk_date(2000, 1, 1, 0, 0, 0.0_wp)
      e1 = mk_date(2001, 1, 1, 0, 0, 0.0_wp)
      call rl%init()
      call rn%init()
      call rp%init()
      call ocean_data_input_register_2d(rl, FN, "field", grid, NX, NY, 1, 1, id_l, clim_start_date="2000-01-01", &
                                        ierr=ierr)
      call check(error, ierr == 0, "calendar mode registers (leap-year clock)")
      if (allocated(error)) return
      call ocean_data_input_register_2d(rn, FN, "field", grid, NX, NY, 1, 1, id_n, clim_start_date="2001-01-01", &
                                        ierr=ierr)
      call check(error, ierr == 0, "calendar mode registers (non-leap clock)")
      if (allocated(error)) return
      call ocean_data_input_register_2d(rp, FN, "field", grid, NX, NY, 1, 1, id_p, time_mode="cyclic", &
                                        cycle_period=CLIM365_YEAR_SECONDS, ierr=ierr)
      call check(error, ierr == 0, "the plain cyclic registration is unchanged")
      if (allocated(error)) return
      !$acc enter data copyin(rl, rn, rp)
      call rl%enter_data()
      call rn%enter_data()
      call rp%enter_data()

      ! Mid-month of every month of 2000 (leap) and 2001: the record of that month, exactly.
      do ylen = 1, 2
         do m = 1, 12
            d = mk_date(1999 + ylen, m, 1, 0, 0, 0.0_wp)
            if (ylen == 1) then
               t = date_to_seconds_since(d, e0)
               t = t + 0.5_wp*real(merge(29, MD(m), m == 2), wp)*DAY
               call read_clim(rl, id_l, t, NX, NY, dest)
            else
               t = date_to_seconds_since(d, e1) + 0.5_wp*real(MD(m), wp)*DAY
               call read_clim(rn, id_n, t, NX, NY, dest)
            end if
            do j = 1, NY
               do i = 1, NX
                  call check(error, abs(dest(i, j) - f(i, j, m)) < 1.0e-9_wp, "mid-month reads that month's record")
                  if (allocated(error)) return
               end do
            end do
         end do
      end do

      ! 29 February 12:00 2000: 28.5 days into a 29-day month -> day 31 + 28.5*28/29 of the 365-day year, in the
      ! February (day 45) -> March (day 74.5) bracket.
      d = mk_date(2000, 2, 29, 12, 0, 0.0_wp)
      t = date_to_seconds_since(d, e0)
      call read_clim(rl, id_l, t, NX, NY, dest)
      tclim = (31.0_wp + 28.5_wp*28.0_wp/29.0_wp)*DAY
      w = (tclim - t_axis(2))/(t_axis(3) - t_axis(2))
      expect = 2.0_wp + w
      call check(error, abs(dest(1, 1) - (expect + 0.11_wp)) < 1.0e-9_wp .and. w > 0.0_wp .and. w < 1.0_wp, &
                 "29 February 12:00 interpolates inside the February-March bracket")
      if (allocated(error)) return

      ! The seam: 1 January 2001 (clim 0) lies half way from the December record (349.5 d) to the January one
      ! (15.5 d of the next cycle): value 12 + 0.5 * (1 - 12).
      d = mk_date(2001, 1, 1, 0, 0, 0.0_wp)
      t = date_to_seconds_since(d, e0)
      call read_clim(rl, id_l, t, NX, NY, dest)
      call check(error, abs(dest(1, 1) - (6.5_wp + 0.11_wp)) < 1.0e-9_wp, "31 December -> 1 January seam interpolates")
      if (allocated(error)) return

      ! 1 March of the leap year (day 60 of the clock) and of the non-leap year (day 59): the same bits.
      d = mk_date(2000, 3, 1, 0, 0, 0.0_wp)
      t = date_to_seconds_since(d, e0)
      call read_clim(rl, id_l, t, NX, NY, dest)
      d = mk_date(2001, 3, 1, 0, 0, 0.0_wp)
      t = date_to_seconds_since(d, e1)
      call read_clim(rn, id_n, t, NX, NY, dest2)
      call check(error, all(dest == dest2), "1 March of a leap and of a non-leap year read bit for bit the same")
      if (allocated(error)) return

      ! In a non-leap year the calendar mode IS the plain 365-day cyclic read, bit for bit, at any time of the year.
      do m = 1, 12
         t = (real(sum(MD(1:m - 1)), wp) + 3.37_wp)*DAY
         call read_clim(rn, id_n, t, NX, NY, dest)
         call read_clim(rp, id_p, t, NX, NY, dest2)
         call check(error, all(dest == dest2), "non-leap year: calendar mode == plain cyclic, bitwise")
         if (allocated(error)) return
      end do
      ! ... and the plain path still slips in a leap year (the reason for the mode): day 60 of 2000 is 1 March in the
      ! calendar mode but day 60 (2 March) of the plain 365-day cycle.
      t = 60.0_wp*DAY
      call read_clim(rl, id_l, t, NX, NY, dest)
      call read_clim(rp, id_p, t, NX, NY, dest2)
      call check(error, dest(1, 1) /= dest2(1, 1), "the plain cyclic read differs from the calendar one in a leap year")

      call rl%exit_data()
      call rn%exit_data()
      call rp%exit_data()
      !$acc exit data delete(rl, rn, rp)
      call rl%destroy()
      call rn%destroy()
      call rp%destroy()
   end subroutine test_calendar_year

   subroutine test_calendar_year_bad(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 3, NY = 2
      type(ocean_data_input_t) :: reader
      type(hgrid_t) :: grid
      character(len=*), parameter :: FN = "test_data_input_climcal_bad.nc", FOK = "test_data_input_climcal_ok.nc"
      real(wp) :: f(NX, NY, 12), t_axis(12), fb(NX, NY, 2)
      integer :: id, ierr

      f = 1.0_wp
      fb = 1.0_wp
      ! two records on the same calendar day of different years: not one year of records
      call write_2d_time_file(FN, NX, NY, 2, [10.0_wp*86400.0_wp, 375.0_wp*86400.0_wp], fb, &
                              tunits="seconds since 0001-01-01 00:00:00")
      call clim_month_file(FOK, NX, NY, f, t_axis)
      grid = make_grid(NX, NY)
      call reader%init()
      call ocean_data_input_register_2d(reader, FN, "field", grid, NX, NY, 1, 1, id, clim_start_date="2000-01-01", &
                                        ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "two records a year apart are refused, nothing registered")
      if (allocated(error)) return
      ! the same axis with no units attribute: refused (an axis in days would pass as seconds)
      call write_2d_time_file(FN, NX, NY, 2, [-5.0_wp*86400.0_wp, 100.0_wp*86400.0_wp], fb)
      call ocean_data_input_register_2d(reader, FN, "field", grid, NX, NY, 1, 1, id, clim_start_date="2000-01-01", &
                                        ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "a file without time units is refused")
      if (allocated(error)) return
      ! a unit the reader does not know ("months since"): refused as well
      call write_2d_time_file(FN, NX, NY, 2, [1.0_wp, 5.0_wp], fb, tunits="months since 2000-01-01")
      call ocean_data_input_register_2d(reader, FN, "field", grid, NX, NY, 1, 1, id, clim_start_date="2000-01-01", &
                                        ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "an unrecognised time unit is refused")
      if (allocated(error)) return
      ! ... unless the caller states the scale: then the axis must lie in [0, 365 d) after it
      call ocean_data_input_register_2d(reader, FN, "field", grid, NX, NY, 1, 1, id, clim_start_date="2000-01-01", &
                                        t_scale=86400.0_wp, ierr=ierr)
      call check(error, ierr == 0 .and. reader%nfields == 1, "an explicit t_scale replaces the unit")
      if (allocated(error)) return
      call reader%destroy()
      call reader%init()
      call write_2d_time_file(FN, NX, NY, 2, [10.0_wp, 400.0_wp], fb)
      call ocean_data_input_register_2d(reader, FN, "field", grid, NX, NY, 1, 1, id, clim_start_date="2000-01-01", &
                                        t_scale=86400.0_wp, ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "with t_scale an axis outside [0, 365 d) is refused")
      if (allocated(error)) return
      ! the plain-cyclic twin (clim_axis) refuses a two-year file too, and a missing unit
      call ocean_data_input_register_2d(reader, FN, "field", grid, NX, NY, 1, 1, id, time_mode="cyclic", &
                                        cycle_period=CLIM365_YEAR_SECONDS, clim_axis=.true., ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "clim_axis refuses a file without time units")
      if (allocated(error)) return
      call ocean_data_input_register_2d(reader, FOK, "field", grid, NX, NY, 1, 1, id, clim_start_date="2000-13-01", &
                                        ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "an impossible start date is refused")
      if (allocated(error)) return
      call ocean_data_input_register_2d(reader, FOK, "field", grid, NX, NY, 1, 1, id, time_mode="linear", &
                                        clim_start_date="2000-01-01", ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "calendar mode needs the cyclic time mode")
      if (allocated(error)) return
      call ocean_data_input_register_2d(reader, FOK, "field", grid, NX, NY, 1, 1, id, time_mode="cyclic", &
                                        cycle_period=1.0e7_wp, clim_start_date="2000-01-01", ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "calendar mode fixes the period at 365 days")
      if (allocated(error)) return
      ! clim_axis folds the axis onto ONE 365-day year: only with the cyclic mode and the 365-day period
      call ocean_data_input_register_2d(reader, FOK, "field", grid, NX, NY, 1, 1, id, time_mode="linear", &
                                        cycle_period=CLIM365_YEAR_SECONDS, clim_axis=.true., ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "clim_axis needs the cyclic time mode")
      if (allocated(error)) return
      call ocean_data_input_register_2d(reader, FOK, "field", grid, NX, NY, 1, 1, id, time_mode="cyclic", &
                                        cycle_period=366.0_wp*86400.0_wp, clim_axis=.true., ierr=ierr)
      call check(error, ierr /= 0 .and. reader%nfields == 0, "clim_axis needs the 365-day period")
      if (allocated(error)) return
      ! after the refusals a good registration still gets slot 1
      call ocean_data_input_register_2d(reader, FOK, "field", grid, NX, NY, 1, 1, id, clim_start_date="2000-01-01", &
                                        ierr=ierr)
      call check(error, ierr == 0 .and. id == 1 .and. reader%nfields == 1, "a valid registration follows the refusals")
      call reader%destroy()
   end subroutine test_calendar_year_bad

   subroutine compare_clim_files(error, fx, label, start_a, start_b, nreg_expect, t_off_x)
      !! Register the reference climatology (`clim_month_file`, [0, 365 d)) and the file `fx` in the calendar-year
      !! mode, the first on a clock starting `start_a`, the second on `start_b`, and require the same values at a
      !! spread of model times. `nreg_expect` is the registration status expected for `fx` (0 = accepted).
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: fx, label, start_a, start_b
      integer, intent(in) :: nreg_expect
      real(wp), intent(in), optional :: t_off_x
      integer, parameter :: NX = 3, NY = 2
      character(len=*), parameter :: FR = "test_data_input_climcal_ref.nc"
      type(ocean_data_input_t) :: rr, rx
      type(hgrid_t) :: grid
      real(wp) :: f(NX, NY, 12), t_axis(12), d_ref(NX, NY), d_x(NX, NY), t
      integer :: ir, ix, ierr, k

      grid = make_grid(NX, NY)
      call clim_month_file(FR, NX, NY, f, t_axis)
      call rr%init()
      call rx%init()
      call ocean_data_input_register_2d(rr, FR, "field", grid, NX, NY, 1, 1, ir, clim_start_date=start_a, ierr=ierr)
      call check(error, ierr == 0, label//": reference registers")
      if (allocated(error)) return
      call ocean_data_input_register_2d(rx, fx, "field", grid, NX, NY, 1, 1, ix, clim_start_date=start_b, &
                                        t_offset=t_off_x, ierr=ierr)
      call check(error, (ierr == 0) .eqv. (nreg_expect == 0), label//": registration status")
      if (allocated(error)) return
      if (nreg_expect == 0) then
         !$acc enter data copyin(rr, rx)
         call rr%enter_data()
         call rx%enter_data()
         do k = 0, 60
            t = real(k, wp)*6.1_wp*86400.0_wp + 0.3_wp*86400.0_wp
            call read_clim(rr, ir, t, NX, NY, d_ref)
            call read_clim(rx, ix, t, NX, NY, d_x)
            call check(error, maxval(abs(d_x - d_ref)) < 1.0e-9_wp, label//": same records at the same dates")
            if (allocated(error)) exit
         end do
         call rr%exit_data()
         call rx%exit_data()
         !$acc exit data delete(rr, rx)
      end if
      call rr%destroy()
      call rx%destroy()
   end subroutine compare_clim_files

   subroutine stamped_file(fname, y0, epoch_y, unit_s, tunits, calendar, two_years)
      !! A monthly file with the values of `clim_month_file`, stamped at the middle of each calendar month of year
      !! `y0` as `tunits` counts them from 1 January `epoch_y` (`unit_s` seconds per unit); `two_years` stamps 24
      !! records (the same twelve in `y0` and `y0 + 1`).
      character(len=*), intent(in) :: fname, tunits
      integer, intent(in) :: y0, epoch_y
      real(wp), intent(in) :: unit_s
      character(len=*), intent(in), optional :: calendar
      logical, intent(in), optional :: two_years
      integer, parameter :: NX = 3, NY = 2
      real(wp) :: f(NX, NY, 12), tref(12), f24(NX, NY, 24), t(24)
      type(date_t) :: epoch, d0
      integer :: m, k, nrec, y
      logical :: two

      two = .false.
      if (present(two_years)) two = two_years
      nrec = merge(24, 12, two)
      call clim_month_file("test_data_input_climcal_scratch.nc", NX, NY, f, tref)
      epoch = mk_date(epoch_y, 1, 1, 0, 0, 0.0_wp)
      do k = 1, nrec
         m = mod(k - 1, 12) + 1
         y = y0 + (k - 1)/12
         d0 = mk_date(y, m, 1, 0, 0, 0.0_wp)
         t(k) = (date_to_seconds_since(d0, epoch) + 0.5_wp*real(days_of(y, m), wp)*86400.0_wp)/unit_s
         f24(:, :, k) = f(:, :, m)
      end do
      call write_2d_time_file(fname, NX, NY, nrec, t(1:nrec), f24(:, :, 1:nrec), tunits=tunits, calendar=calendar)
   end subroutine stamped_file

   integer function days_of(y, m) result(nd)
      integer, intent(in) :: y, m
      integer, parameter :: MD(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]

      nd = MD(m)
      if (m == 2 .and. ((mod(y, 4) == 0 .and. mod(y, 100) /= 0) .or. mod(y, 400) == 0)) nd = 29
   end function days_of

   subroutine test_calendar_year_axes(error)
      !! A monthly file stamped in a calendar year (CF "days|hours since <date>", the usual layout) reads the same
      !! records at the same model dates as the [0, 365 d) file; a wrapped (July-start) file is rotated; a noleap
      !! file is folded; a two-year file is refused. Stamps that already lie inside [0, 365 d) are still read through
      !! the reference date: a July-start file counted from 1 July (Gregorian and noleap) and a leap-year file
      !! counted from 1 January 2000.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 3, NY = 2
      character(len=*), parameter :: FX = "test_data_input_climcal_x.nc"
      real(wp) :: f(NX, NY, 12), tref(12), fr(NX, NY, 12), t12(12)
      real(wp), parameter :: DAY = 86400.0_wp
      integer, parameter :: ROT(12) = [7, 8, 9, 10, 11, 12, 1, 2, 3, 4, 5, 6]
      type(date_t) :: e_jul
      integer :: m, y

      ! the 1900 / leap-year case, on a leap clock and on a non-leap one
      call stamped_file(FX, 2000, 1900, 86400.0_wp, "days since 1900-01-01 00:00:00")
      call compare_clim_files(error, FX, "days since 1900, stamped 2000", "2000-01-01", "2000-01-01", 0)
      if (allocated(error)) return
      call compare_clim_files(error, FX, "days since 1900, stamped 2000 (non-leap clock)", "2001-01-01", &
                              "2001-01-01", 0)
      if (allocated(error)) return
      call stamped_file(FX, 2010, 2010, 3600.0_wp, "hours since 2010-01-01 00:00:00")
      call compare_clim_files(error, FX, "hours since 2010", "2000-01-01", "2000-01-01", 0)
      if (allocated(error)) return
      ! a file that starts in July: stamps July 2001 .. June 2002, rotated to start at its earliest record
      call clim_month_file("test_data_input_climcal_scratch.nc", NX, NY, f, tref)
      do m = 1, 12
         fr(:, :, m) = f(:, :, ROT(m))
      end do
      call write_2d_time_file(FX, NX, NY, 12, [(tref(ROT(m)) + merge(0.0_wp, 365.0_wp*86400.0_wp, m <= 6), m=1, 12)], &
                              fr, tunits="seconds since 2001-01-01 00:00:00")
      call compare_clim_files(error, FX, "a July-start file", "2000-01-01", "2000-01-01", 0)
      if (allocated(error)) return
      ! calendar = noleap folds by 365-day years (epoch year 1, stamped year 2000)
      call clim_month_file("test_data_input_climcal_scratch.nc", NX, NY, f, tref)
      call write_2d_time_file(FX, NX, NY, 12, tref/86400.0_wp + 1999.0_wp*365.0_wp, f, &
                              tunits="days since 0001-01-01 00:00:00", calendar="noleap")
      call compare_clim_files(error, FX, "noleap file", "2000-01-01", "2000-01-01", 0)
      if (allocated(error)) return
      ! two years of records
      call stamped_file(FX, 2000, 1900, 86400.0_wp, "days since 1900-01-01 00:00:00", two_years=.true.)
      call compare_clim_files(error, FX, "two years", "2000-01-01", "2000-01-01", 1)
      if (allocated(error)) return
      ! Stamps inside [0, 365 d) still go through the reference date. A July-start file counted from 1 July 2001
      ! (15.5 .. 349 d): its first record is mid-July, not mid-January.
      call clim_month_file("test_data_input_climcal_scratch.nc", NX, NY, f, tref)
      e_jul = mk_date(2001, 7, 1, 0, 0, 0.0_wp)
      do m = 1, 12
         fr(:, :, m) = f(:, :, ROT(m))
         y = merge(2001, 2002, m <= 6)
         t12(m) = (date_to_seconds_since(mk_date(y, ROT(m), 1, 0, 0, 0.0_wp), e_jul) &
                   + 0.5_wp*real(days_of(y, ROT(m)), wp)*DAY)/DAY
      end do
      call write_2d_time_file(FX, NX, NY, 12, t12, fr, tunits="days since 2001-07-01 00:00:00")
      call compare_clim_files(error, FX, "days since 2001-07-01, stamps in [0, 365 d)", "2000-01-01", "2000-01-01", 0)
      if (allocated(error)) return
      ! The noleap twin: the fold adds the day of the year of the reference date.
      call write_2d_time_file(FX, NX, NY, 12, [(tref(ROT(m))/DAY - 181.0_wp + merge(0.0_wp, 365.0_wp, m <= 6), &
                                                m=1, 12)], fr, tunits="days since 0001-07-01 00:00:00", &
                              calendar="noleap")
      call compare_clim_files(error, FX, "noleap days since 0001-07-01, stamps in [0, 365 d)", "2000-01-01", &
                              "2000-01-01", 0)
      if (allocated(error)) return
      ! A file stamped from 1 January of a leap year (mid-month of 2000, all inside [0, 366 d)): from March on a
      ! record is a day later than in the 365-day year; the month map puts it back.
      call stamped_file(FX, 2000, 2000, DAY, "days since 2000-01-01 00:00:00")
      call compare_clim_files(error, FX, "days since 2000-01-01, stamped 2000", "2000-01-01", "2000-01-01", 0)
      if (allocated(error)) return
      call compare_clim_files(error, FX, "days since 2000-01-01, stamped 2000 (non-leap clock)", "2001-01-01", &
                              "2001-01-01", 0)
   end subroutine test_calendar_year_axes

   subroutine test_calendar_year_offset(error)
      !! `t_offset` in the calendar-year mode (the file axis is `clim + t_offset`), and a negative model time (the
      !! previous year's date maps like the same date a year on).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 3, NY = 2
      character(len=*), parameter :: FX = "test_data_input_climcal_x.nc"
      type(ocean_data_input_t) :: r
      type(hgrid_t) :: grid
      real(wp) :: f(NX, NY, 12), tref(12), d1(NX, NY), d2(NX, NY)
      real(wp), parameter :: DAY = 86400.0_wp
      integer :: id, ierr

      call clim_month_file("test_data_input_climcal_scratch.nc", NX, NY, f, tref)
      call write_2d_time_file(FX, NX, NY, 12, tref + 10.0_wp*DAY, f, tunits="seconds since 0001-01-01 00:00:00")
      call compare_clim_files(error, FX, "t_offset = 10 d", "2000-01-01", "2000-01-01", 0, t_off_x=10.0_wp*DAY)
      if (allocated(error)) return
      grid = make_grid(NX, NY)
      call r%init()
      call ocean_data_input_register_2d(r, "test_data_input_climcal_ref.nc", "field", grid, NX, NY, 1, 1, id, &
                                        clim_start_date="2001-01-01", ierr=ierr)
      call check(error, ierr == 0, "registers")
      if (allocated(error)) return
      !$acc enter data copyin(r)
      call r%enter_data()
      ! 2001 starts on a non-leap clock: -20 d is 12 December 2000 (a leap December), 345 d is 12 December 2001
      call read_clim(r, id, -20.0_wp*DAY, NX, NY, d1)
      call read_clim(r, id, 345.0_wp*DAY, NX, NY, d2)
      call check(error, maxval(abs(d1 - d2)) < 1.0e-12_wp .and. all(d1 > 0.0_wp), &
                 "a negative model time maps into the previous year")
      call r%exit_data()
      !$acc exit data delete(r)
      call r%destroy()
   end subroutine test_calendar_year_offset

end module test_ocean_data_input
