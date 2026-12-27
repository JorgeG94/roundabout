!! MPI test of the I/O server (`[output] use_io_server`): one file per run, the same numbers.
!! Run with 5 ranks: mpirun -np 5 ./test_io_server_mpi (4 compute ranks and the server).
!!
!! 1. A field of a closed form of the global index goes through the server in slabs of 1 MiB, with
!!    ghosts, a closing face and an edge-held array. Compute rank 0 reads the file back.
!! 2. `driver_run` writes one diagnostics file and one restart. The same run with the server hidden
!!    (`comm_env_push_compute_comm`) writes one of each per rank. Every rank compares its own.
!! 3. A run of half the length writes a checkpoint through the server. It is resumed on ONE rank,
!!    with neither the server nor the decomposition that wrote it, and must end on the state of the
!!    uninterrupted run, every array and ghost.
#ifdef RDB_ENABLE_MPI
program test_io_server_mpi
   use, intrinsic :: iso_fortran_env, only: int64, real64
   use netcdf, only: nf90_double, nf90_get_att, nf90_get_var, nf90_global, nf90_inq_varid, nf90_inquire, &
                     nf90_inquire_dimension, nf90_inquire_variable, nf90_max_name, nf90_noerr
   use pic_mpi_lib, only: allreduce, comm_t
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles, comm_env_finalize, comm_env_rank, &
                           comm_env_size, comm_env_is_io_server, comm_env_compute_comm, comm_env_compute_rank, &
                           comm_env_global_comm, comm_env_push_compute_comm, comm_env_pop_compute_comm
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_decomp, only: decomp_t, decomp_init
   use rdb_driver, only: driver_run, configure_log_level
   use rdb_io_netcdf, only: ensure_directory_exists, nc_close, nc_open_read, output_filename, output_rank_filename
   use rdb_io_schema, only: io_schema_t, io_stream_t, IO_AXIS_X, IO_AXIS_Y, IO_HOLD_EAST
   use rdb_io_server, only: io_client_close, io_client_finish, io_client_open, io_client_put, &
                            io_client_put_values, io_configure, io_server_run, IO_LANE_DIAG, trace
   implicit none

   integer, parameter :: NX = 22, NY = 18, NG = 3
   integer, parameter :: BIG = 200, NLEV = 9
      !! 200 x 200 x 9 doubles: 2.7 MiB, so three slabs.
   integer, parameter :: PXY = 2
   integer, parameter :: N_STEPS = 8
   real(wp), parameter :: DT = 300.0_wp
   character(len=*), parameter :: OUT = "tmp_local_artifacts/io_server"
   type(comm_t) :: compute_comm, self_comm, world
   integer :: nfail

   call comm_env_init()
   call comm_env_setup_roles(.true.)
      call trace('T after call comm_env_setup_roles  true')
   world = comm_env_global_comm()
   if (comm_env_size() /= PXY*PXY + 1) error stop "test_io_server_mpi: run with 5 ranks on one node"
   call configure_log_level("warning")
   call io_configure(1)
   if (comm_env_rank() == 0) then
      call ensure_directory_exists("tmp_local_artifacts")
      call ensure_directory_exists(OUT)
   end if
   call world%barrier()
   nfail = 0

   if (comm_env_is_io_server()) then
      call io_server_run()
      call trace('T after call io_server_run')
   else
      call write_closed_form()
      call trace('T after call write_closed_form')
      call run_model("full", N_STEPS, PXY)
      call trace('T after call run_model  full   N_STEPS  PXY')
      call run_model("half", N_STEPS/2, PXY)
      call trace('T after call run_model  half   N_STEPS    PXY')
      call io_client_finish()
   end if
   ! The server returns once its files are closed.
   call world%barrier()

   if (.not. comm_env_is_io_server()) then
      compute_comm = comm_env_compute_comm()
      if (comm_env_compute_rank() == 0) call check_closed_form()
      call trace('T after if  comm_env_compute_rank         call c')

      call comm_env_push_compute_comm(compute_comm)
      call run_model("ranks", N_STEPS, PXY)
      call trace('T after call run_model  ranks   N_STEPS  PXY')
      call comm_env_pop_compute_comm()
      call compare_diag()
      call trace('T after call compare_diag')
      call compare_restart(run_dir("ranks"), comm_env_rank(), PXY)
      call trace('T after call compare_restart run_dir  ranks    c')

      self_comm = compute_comm%split_by(comm_env_compute_rank())
      call trace('T after self_comm   compute_comm split_by comm_e')
      call comm_env_push_compute_comm(self_comm)
      if (comm_env_rank() == 0) then
         ! A resume refuses to overwrite the output of an earlier one (a previous run of this test).
         call remove_file(trim(output_rank_filename(run_dir("one_rank"), "ocean_diag_from_step00000004", 0)))
         call run_model("one_rank", N_STEPS, 1, restart_from=run_dir("half"))
         call compare_restart(run_dir("one_rank"), 0, 1)
      end if
      call comm_env_pop_compute_comm()
      call self_comm%finalize()
      call trace('T after call self_comm finalize')
   end if

   call allreduce(world, nfail)
      call trace('T after call allreduce world  nfail')
   if (comm_env_rank() == 0) write (*, "(A,I0,A)") "io_server_mpi: ", nfail, " failures"
   call comm_env_finalize()
   if (nfail > 0) error stop 1

contains

   subroutine report(ok, what)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: what

      if (ok) return
      nfail = nfail + 1
      write (*, "(A,I0,2A)") "FAIL rank ", comm_env_rank(), ": ", what
   end subroutine report

   subroutine remove_file(path)
      character(len=*), intent(in) :: path
      integer :: u, ios

      open (newunit=u, file=path, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
   end subroutine remove_file

   ! ---- 1. Closed form ----

   elemental function closed_form(i, j, k) result(r)
      integer, intent(in) :: i, j, k
      real(wp) :: r

      r = real(i, wp) + 1.0e3_wp*real(j, wp) + 1.0e6_wp*real(k, wp)
   end function closed_form

   subroutine write_closed_form()
      !! Arrays indexed by the file index; what a rank must not send (its seam ghosts) is poisoned.
      type(io_schema_t) :: schema
      type(io_stream_t) :: stream
      type(decomp_t) :: d
      real(wp), allocatable :: face(:, :, :), edge(:, :), cells(:, :)
      integer :: ax_x, ax_y, ax_k, ax_t, ax_cx, ax_cy, iv_face, iv_edge, iv_cells, iv_step, i, j, k, g

      call decomp_init(d, BIG, BIG, PXY, PXY, comm_env_compute_rank())
      schema%filename = OUT//"/closed_form.nc.tmp"
      schema%final_name = OUT//"/closed_form.nc"
      call schema%add_axis("xf", BIG + 2*NG + 1, ax_x, split=IO_AXIS_X, pad_lo=NG, pad_hi=NG + 1)
      call schema%add_axis("yh", BIG + 2*NG, ax_y, split=IO_AXIS_Y, pad_lo=NG, pad_hi=NG)
      call schema%add_axis("x", BIG, ax_cx, split=IO_AXIS_X)
      call schema%add_axis("y", BIG, ax_cy, split=IO_AXIS_Y)
      call schema%add_axis("k", NLEV, ax_k)
      call schema%add_axis("time", 0, ax_t)
      call schema%add_var("face", nf90_double, [ax_x, ax_y, ax_k], iv_face)
      call schema%add_var("edge", nf90_double, [ax_y, ax_k], iv_edge, holder=IO_HOLD_EAST)
      call schema%add_var("cells", nf90_double, [ax_cx, ax_cy, ax_t], iv_cells)
#ifdef FIX_SCALAR
      call schema%add_var("step", nf90_double, index=iv_step)
#else
      call schema%add_var("step", nf90_double, [integer ::], iv_step)
#endif

      allocate (face(d%nx_local + 2*NG + 1, d%ny_local + 2*NG, NLEV), source=-1.0_wp)
      allocate (edge(d%ny_local + 2*NG, NLEV), source=-1.0_wp)
      allocate (cells(d%nx_local + 2*NG, d%ny_local + 2*NG), source=-1.0_wp)
      do k = 1, NLEV
         do j = 1, size(face, 2)
            if (.not. owned(j, d%ny_local, d%has_south, d%has_north)) cycle
            g = j + d%j_start - 1
            edge(j, k) = closed_form(0, g, k)
            do i = 1, size(face, 1)
               if (owned(i, d%nx_local, d%has_west, d%has_east)) face(i, j, k) = closed_form(i + d%i_start - 1, g, k)
            end do
         end do
      end do
      do j = 1, d%ny_local
         do i = 1, d%nx_local
            cells(NG + i, NG + j) = closed_form(i + d%i_start - 1, j + d%j_start - 1, 0)
         end do
      end do

      call io_client_open(stream, schema, d, IO_LANE_DIAG)
      call io_client_put(stream, iv_face, 0, face, shift=0)
      call io_client_put(stream, iv_edge, 0, edge, shift=0)
      do k = 1, 2
         call io_client_put(stream, iv_cells, k, cells*k, shift=NG)
      end do
      call io_client_put_values(stream, iv_step, 0, [42.0_real64])
      ! The copies are ours to reuse.
      face = -2.0_wp
      cells = -2.0_wp
      call io_client_close(stream)
   end subroutine write_closed_form

   pure function owned(i, n, first, last) result(yes)
      !! Whether local index `i` of an array with ghosts is this rank's to send.
      integer, intent(in) :: i, n
      logical, intent(in) :: first, last
      logical :: yes

      yes = (i > NG .or. first) .and. (i <= NG + n .or. last)
   end function owned

   subroutine check_closed_form()
      real(wp), allocatable :: face(:, :, :), edge(:, :), cells(:, :, :)
      real(wp) :: step
      integer :: ncid, i, j, k
      logical :: ok, left

      allocate (face(BIG + 2*NG + 1, BIG + 2*NG, NLEV), edge(BIG + 2*NG, NLEV), cells(BIG, BIG, 2))
      inquire (file=OUT//"/closed_form.nc.tmp", exist=left)
      call report(.not. left, "the .tmp file was not renamed")
      call nc_open_read(OUT//"/closed_form.nc", ncid)
      call report(nf90_get_var(ncid, var_of(ncid, "face"), face) == nf90_noerr, "reading face")
      call report(nf90_get_var(ncid, var_of(ncid, "edge"), edge) == nf90_noerr, "reading edge")
      call report(nf90_get_var(ncid, var_of(ncid, "cells"), cells) == nf90_noerr, "reading cells")
      call report(nf90_get_var(ncid, var_of(ncid, "step"), step) == nf90_noerr, "reading step")
      call nc_close(ncid)
      ok = .true.
      do k = 1, NLEV
         do j = 1, size(face, 2)
            ok = ok .and. bits_equal([edge(j, k)], [closed_form(0, j, k)])
            ok = ok .and. bits_equal(face(:, j, k), closed_form([(i, i=1, size(face, 1))], j, k))
         end do
      end do
      call report(ok, "the ghosted field or the edge array changed on its way to the file")
      ok = .true.
      do k = 1, 2
         do j = 1, BIG
            ok = ok .and. bits_equal(cells(:, j, k), k*closed_form([(i, i=1, BIG)], j, 0))
         end do
      end do
      call report(ok, "the physical cells or their records are wrong")
      call report(bits_equal([step], [42.0_wp]), "the scalar is wrong")
   end subroutine check_closed_form

   ! ---- 2 and 3. The model ----

   function run_dir(name) result(dir)
      character(len=*), intent(in) :: name
      character(len=:), allocatable :: dir

      dir = OUT//"/"//name
   end function run_dir

   subroutine run_model(name, n_steps, p, restart_from)
      !! A small closed basin under wind.
      character(len=*), intent(in) :: name
      integer, intent(in) :: n_steps, p
      character(len=*), intent(in), optional :: restart_from
      type(config_t) :: cfg

      cfg%sim_type = "ocean"
      cfg%nx = NX
      cfg%ny = NY
      cfg%nghost = NG
      cfg%dx = 5000.0_wp
      cfg%dy = 5000.0_wp
      cfg%nz_layers = 4
      cfg%px = p
      cfg%py = p
      cfg%ocean%topo%max_depth = 200.0_wp
      cfg%ocean%bt%bt_halo = 0
      cfg%ocean%bt%n_inner = 20
      cfg%initial_temperature = 15.0_wp
      cfg%initial_salinity = 35.0_wp
      cfg%wind_stress_x = 0.2_wp
      cfg%wind_stress_y = 0.1_wp
      cfg%coriolis_f = 1.0e-4_wp
      cfg%ocean%hvisc%nu_h = 100.0_wp
      cfg%ocean%diag%enabled = .true.
      cfg%ocean%diag%dt_out = 2.0_wp*DT
      cfg%dt_fixed = DT
      cfg%t_end = real(n_steps, wp)*DT
      cfg%restart_interval = 1.0e9_wp
      cfg%output_dir = run_dir(name)
      if (present(restart_from)) cfg%restart_file = restart_from
      call trace('T run_model '//name)
      call driver_run(cfg)
   end subroutine run_model

   subroutine compare_diag()
      !! This rank's diagnostics against its cells in the file of the run.
      integer :: run, mine, iv, n_vars, n_run, xt, nd, dimids(4), dimids_run(4), len(4), n_cells(2), first(2), d
      character(len=nf90_max_name) :: name
      real(wp), allocatable :: a(:, :, :, :), b(:, :, :, :)
      logical :: is_map

      call nc_open_read(trim(output_filename(run_dir("full"), "ocean_diag")), run)
      call nc_open_read(trim(output_rank_filename(run_dir("ranks"), "ocean_diag", comm_env_rank())), mine)
      call report(nf90_inquire(mine, nVariables=n_vars) == nf90_noerr, "counting the variables")
      call report(nf90_inquire(run, nVariables=n_run) == nf90_noerr, "counting the variables")
      call report(n_vars == n_run .and. n_vars > 6, "the two files differ in their variables")
      n_cells = [int_att(mine, "nx_local"), int_att(mine, "ny_local")]
      first = [int_att(mine, "i_start"), int_att(mine, "j_start")]
      do iv = 1, n_vars
         call report(nf90_inquire_variable(mine, iv, name=name, xtype=xt, ndims=nd, dimids=dimids) == nf90_noerr, "a variable")
         len = 1
         do d = 1, nd
            call report(nf90_inquire_dimension(mine, dimids(d), len=len(d)) == nf90_noerr, "a dimension")
         end do
         is_map = nd >= 3
         if (is_map) then
            allocate (a(n_cells(1), n_cells(2), len(3), len(4)), b(n_cells(1), n_cells(2), len(3), len(4)))
            call report(nf90_get_var(mine, iv, a, start=[NG + 1, NG + 1, 1, 1], count=shape(a)) == nf90_noerr, &
                        "reading "//trim(name))
            call report(nf90_get_var(run, var_of(run, name), b, start=[first, 1, 1], count=shape(b)) == nf90_noerr, &
                        "reading "//trim(name))
         else
            call report(nf90_inquire_variable(run, var_of(run, name), dimids=dimids_run) == nf90_noerr, "a variable")
            do d = 1, nd
               call report(nf90_inquire_dimension(run, dimids_run(d), len=xt) == nf90_noerr, "a dimension")
               call report(xt == len(d), "another number of records or levels in "//trim(name))
            end do
            allocate (a(len(1), len(2), 1, 1), b(len(1), len(2), 1, 1))
            call report(nf90_get_var(mine, iv, a, count=len(1:max(1, nd))) == nf90_noerr, "reading "//trim(name))
            call report(nf90_get_var(run, var_of(run, name), b, count=len(1:max(1, nd))) == nf90_noerr, "reading "//trim(name))
         end if
         call report(size(a) > 0 .and. bits_equal(reshape(a, [size(a)]), reshape(b, [size(b)])), &
                     "diagnostic "//trim(name)//" differs")
         deallocate (a, b)
      end do
      call nc_close(run)
      call nc_close(mine)
   end subroutine compare_diag

   subroutine compare_restart(dir, rank, p)
      !! The restart of `rank` in `dir`, written on a `p` x `p` decomposition, against its part of the
      !! uninterrupted run's `restart.nc`, but for its seam ghosts: the neighbour owns those.
      character(len=*), intent(in) :: dir
      integer, intent(in) :: rank, p
      type(decomp_t) :: d
      real(wp), allocatable :: a(:, :, :), b(:, :, :)
      character(len=nf90_max_name) :: name
      integer :: run, mine, iv, n_vars, nd, dimids(3), len(3), lo(2), hi(2), k
      logical :: moving

      call decomp_init(d, NX, NY, p, p, rank)
      call nc_open_read(trim(output_filename(run_dir("full"), "restart")), run)
      call nc_open_read(trim(output_rank_filename(dir, "restart", rank)), mine)
      call report(nf90_inquire(mine, nVariables=n_vars) == nf90_noerr, "counting the variables")
      moving = .false.
      do iv = 1, n_vars
         call report(nf90_inquire_variable(mine, iv, name=name, ndims=nd, dimids=dimids) == nf90_noerr, "a variable")
         len = 1
         do k = 1, nd
            call report(nf90_inquire_dimension(mine, dimids(k), len=len(k)) == nf90_noerr, "a dimension")
         end do
         allocate (a(len(1), len(2), len(3)), b(len(1), len(2), len(3)))
         lo = [1, 1]
         hi = len(1:2)
         if (nd == 0) then
            call report(nf90_get_var(mine, iv, a(1, 1, 1)) == nf90_noerr, "reading "//trim(name))
            call report(nf90_get_var(run, var_of(run, name), b(1, 1, 1)) == nf90_noerr, "reading "//trim(name))
         else
            call report(nf90_get_var(mine, iv, a) == nf90_noerr, "reading "//trim(name))
            call report(nf90_get_var(run, var_of(run, name), b, start=[d%i_start, d%j_start, 1], count=len) == nf90_noerr, &
                        "reading "//trim(name))
            if (.not. d%has_west) lo(1) = 1 + (len(1) - d%nx_local)/2
            if (.not. d%has_east) hi(1) = (len(1) - d%nx_local)/2 + d%nx_local
            if (.not. d%has_south) lo(2) = 1 + (len(2) - d%ny_local)/2
            if (.not. d%has_north) hi(2) = (len(2) - d%ny_local)/2 + d%ny_local
            if (name == "ml_u_face_x_layer") moving = maxval(abs(a)) > 0.0_wp
         end if
         do k = 1, len(3)
            call report(bits_equal(reshape(a(lo(1):hi(1), lo(2):hi(2), k), [product(hi - lo + 1)]), &
                                   reshape(b(lo(1):hi(1), lo(2):hi(2), k), [product(hi - lo + 1)])), &
                        "restart field "//trim(name)//" differs")
         end do
         deallocate (a, b)
      end do
      call report(moving, "the run is at rest, so it proves nothing")
      call nc_close(run)
      call nc_close(mine)
   end subroutine compare_restart

   ! ---- NetCDF helpers ----

   function var_of(ncid, name) result(varid)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer :: varid

      varid = -1
      if (nf90_inq_varid(ncid, trim(name), varid) /= nf90_noerr) call report(.false., "no variable "//trim(name))
   end function var_of

   function int_att(ncid, name) result(v)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer :: v

      v = -1
      call report(nf90_get_att(ncid, nf90_global, name, v) == nf90_noerr, "no attribute "//name)
   end function int_att

   pure function bits_equal(a, b) result(equal)
      real(wp), intent(in) :: a(:), b(:)
      logical :: equal

      equal = size(a) == size(b)
      if (equal) equal = all(transfer(real(a, real64), [0_int64]) == transfer(real(b, real64), [0_int64]))
   end function bits_equal

end program test_io_server_mpi
#else
program test_io_server_mpi
   implicit none
   print *, "MPI not enabled, skipping"
end program test_io_server_mpi
#endif
