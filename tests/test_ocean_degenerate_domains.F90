!! Engine-driven runs on the smallest and oddest domains an input can ask for.
!!
!! Kernels are usually tested on comfortable grids, where the stencils of
!! opposite edges never meet. Here they do: one cell, one row, one column, one
!! layer, a periodic axis exactly as wide as the ghost band and a ghost band
!! wider than the domain. Every case goes input text -> `validate_config` ->
!! `engine_setup` -> `engine_step`, with wind, rotation and (except where
!! stated) a stratified water column, and takes milliseconds.
module test_ocean_degenerate_domains
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_ocean_degenerate_domains_tests

   character(len=*), parameter :: NL = new_line("a")
   integer, parameter :: N_STEPS = 8
   real(wp), parameter :: DT = 600.0_wp          ! s
   real(wp), parameter :: S_UNIFORM = 35.0_wp    ! psu
   real(wp), parameter :: SUM_RTOL = 5.0e3_wp*epsilon(1.0_wp)
      !! Relative drift allowed in volume, heat and salt over the run: about
      !! 1e-12 in double precision.
   real(wp), parameter :: S_TOL = 5.0e3_wp*epsilon(1.0_wp)*S_UNIFORM
      !! Departure allowed from a uniform salinity (psu).

   type :: case_t
      !! One domain. The defaults are a small closed basin.
      character(len=24) :: label = "basin"
      integer :: nx = 6, ny = 5, nz = 4, nghost = 3
      logical :: periodic_x = .false., periodic_y = .false.
      character(len=8) :: vcoord = "sigma"
      real(wp) :: t_surface = 15.0_wp, t_bottom = 5.0_wp   ! degC
      real(wp) :: salinity = S_UNIFORM                      ! psu
      real(wp) :: f = 1.0e-4_wp                             ! s-1
      real(wp) :: tau_x = 0.1_wp                            ! Pa
   end type case_t

   type :: result_t
      !! The interior (ghost cells removed) after the run, and the sums before it.
      real(wp), allocatable :: h(:, :, :), u(:, :, :), v(:, :, :), t(:, :, :), s(:, :, :)
      real(wp) :: volume0 = 0.0_wp, heat0 = 0.0_wp, salt0 = 0.0_wp
   end type result_t

   logical :: comm_inited = .false.

contains

   subroutine collect_ocean_degenerate_domains_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("degenerate_tiny_basins", test_tiny_basins), &
                  new_unittest("degenerate_tiny_periodic", test_tiny_periodic), &
                  new_unittest("degenerate_few_layers", test_few_layers), &
                  new_unittest("degenerate_odd_water", test_odd_water), &
                  new_unittest("degenerate_one_closed_cell_is_still", test_one_closed_cell), &
                  new_unittest("degenerate_periodic_size_invariant", test_periodic_size_invariant), &
                  new_unittest("degenerate_ghost_band_wider_than_domain", test_wide_ghost_band) &
                  ]
   end subroutine collect_ocean_degenerate_domains_tests

   subroutine test_tiny_basins(error)
      !! Closed basins one or two cells across keep their volume, heat and salt.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: SHAPES(2, 7) = reshape([1, 1, 1, 6, 6, 1, 1, 2, 2, 1, 2, 2, 3, 2], [2, 7])
      type(case_t) :: c
      type(result_t) :: r
      integer :: n

      do n = 1, size(SHAPES, 2)
         c%nx = SHAPES(1, n)
         c%ny = SHAPES(2, n)
         write (c%label, '(a,i0,a,i0)') "closed ", c%nx, "x", c%ny
         call run_case(c, r, error)
         if (.not. allocated(error)) call check_budgets(c, r, error)
         if (allocated(error)) return
      end do
   end subroutine test_tiny_basins

   subroutine test_tiny_periodic(error)
      !! Channels and doubly periodic boxes as narrow as the ghost band, crossed
      !! with a closed axis of one cell.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: SHAPES(2, 4) = reshape([3, 1, 3, 4, 3, 3, 4, 3], [2, 4])
      type(case_t) :: c
      type(result_t) :: r
      integer :: n

      do n = 1, size(SHAPES, 2)
         c%nx = SHAPES(1, n)
         c%ny = SHAPES(2, n)
         c%periodic_x = .true.
         c%periodic_y = c%ny >= c%nghost
         write (c%label, '(a,i0,a,i0)') "periodic ", c%nx, "x", c%ny
         call run_case(c, r, error)
         if (.not. allocated(error)) call check_budgets(c, r, error)
         if (allocated(error)) return
         call check(error, maxval(abs(r%u)) > 0.0_wp, trim(c%label)//": the wind moved nothing")
         if (allocated(error)) return
      end do
   end subroutine test_tiny_periodic

   subroutine test_few_layers(error)
      !! One, two and three layers under each coordinate that accepts them.
      type(error_type), allocatable, intent(out) :: error
      character(len=8), parameter :: COORDS(3) = [character(len=8) :: "sigma", "zstar", "z_fixed"]
      type(case_t) :: c
      type(result_t) :: r
      integer :: n, nz

      do n = 1, size(COORDS)
         do nz = 1, 3
            c%vcoord = COORDS(n)
            c%nz = nz
            write (c%label, '(a,a,i0)') trim(COORDS(n)), " nz=", nz
            call run_case(c, r, error)
            if (.not. allocated(error)) call check_budgets(c, r, error)
            if (allocated(error)) return
         end do
      end do
   end subroutine test_few_layers

   subroutine test_odd_water(error)
      !! Fresh, freezing, upside-down and unrotated water.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c(5)
      type(result_t) :: r
      integer :: n

      c(1)%label = "fresh"
      c(1)%salinity = 0.0_wp
      c(2)%label = "freezing"
      c(2)%t_surface = -1.9_wp
      c(2)%t_bottom = -1.9_wp
      c(3)%label = "warm below cold"
      c(3)%t_surface = 2.0_wp
      c(3)%t_bottom = 20.0_wp
      c(4)%label = "no rotation"
      c(4)%f = 0.0_wp
      c(5)%label = "southern, wind reversed"
      c(5)%f = -1.0e-4_wp
      c(5)%tau_x = -0.1_wp
      do n = 1, size(c)
         call run_case(c(n), r, error)
         if (.not. allocated(error)) call check_budgets(c(n), r, error)
         if (allocated(error)) return
      end do
   end subroutine test_odd_water

   subroutine test_one_closed_cell(error)
      !! A single closed cell has no open face, so no wind can move it: every
      !! velocity is exactly zero and the layers keep their thickness exactly.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      type(result_t) :: r, r0

      c%label = "one closed cell"
      c%nx = 1
      c%ny = 1
      call run_case(c, r, error)
      if (allocated(error)) return
      call run_case(c, r0, error, n_steps_in=0)
      if (allocated(error)) return
      call check(error,.not. any(abs(r%u) > 0.0_wp) .and. .not. any(abs(r%v) > 0.0_wp), &
                 "a closed cell has a moving face")
      if (allocated(error)) return
      call check(error,.not. any(abs(r%h - r0%h) > 0.0_wp), "a closed cell changed its layers")
   end subroutine test_one_closed_cell

   subroutine test_periodic_size_invariant(error)
      !! Uniform forcing on a doubly periodic f-plane is a one-column problem.
      !! Every column must match every other bit for bit, and the answer must not
      !! depend on how many copies of the column the grid holds. The 3x3 grid is
      !! exactly as wide as the ghost band, so each wrap copies the whole domain.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      type(result_t) :: small, large

      c%periodic_x = .true.
      c%periodic_y = .true.
      c%label = "periodic 3x3"
      c%nx = 3
      c%ny = 3
      call run_case(c, small, error)
      if (allocated(error)) return
      c%label = "periodic 8x5"
      c%nx = 8
      c%ny = 5
      call run_case(c, large, error)
      if (allocated(error)) return

      call check(error, maxval(abs(small%u)) > 1.0e-4_wp .and. maxval(abs(small%v)) > 1.0e-6_wp, &
                 "the case is at rest, so it checks nothing")
      if (allocated(error)) return
      call check_columns(small%u(1, 1, :), small%u, "3x3 u", error)
      if (.not. allocated(error)) call check_columns(small%v(1, 1, :), small%v, "3x3 v", error)
      if (.not. allocated(error)) call check_columns(small%h(1, 1, :), small%h, "3x3 h", error)
      if (.not. allocated(error)) call check_columns(small%t(1, 1, :), small%t, "3x3 T", error)
      if (.not. allocated(error)) call check_columns(small%u(1, 1, :), large%u, "8x5 u", error)
      if (.not. allocated(error)) call check_columns(small%v(1, 1, :), large%v, "8x5 v", error)
      if (.not. allocated(error)) call check_columns(small%h(1, 1, :), large%h, "8x5 h", error)
      if (.not. allocated(error)) call check_columns(small%t(1, 1, :), large%t, "8x5 T", error)
   end subroutine test_periodic_size_invariant

   subroutine test_wide_ghost_band(error)
      !! Behind closed walls the ghost cells carry no information, so a band
      !! twice as wide as the basin gives the answer of the normal band.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      type(result_t) :: normal, wide

      c%label = "nghost = 3"
      call run_case(c, normal, error)
      if (allocated(error)) return
      c%label = "nghost = 12"
      c%nghost = 12
      call run_case(c, wide, error)
      if (allocated(error)) return
      call check(error, maxval(abs(normal%u)) > 1.0e-4_wp, "the case is at rest, so it checks nothing")
      if (allocated(error)) return
      call check(error,.not. any(abs(normal%u - wide%u) > 0.0_wp) .and. &
                 .not. any(abs(normal%v - wide%v) > 0.0_wp) .and. &
                 .not. any(abs(normal%h - wide%h) > 0.0_wp) .and. &
                 .not. any(abs(normal%t - wide%t) > 0.0_wp), &
                 "the answer depends on the width of the ghost band")
   end subroutine test_wide_ghost_band

   subroutine check_columns(ref, field, label, error)
      !! Every column of `field` equals `ref` bit for bit.
      real(wp), intent(in) :: ref(:), field(:, :, :)
      character(len=*), intent(in) :: label
      type(error_type), allocatable, intent(out) :: error
      integer :: k
      logical :: same

      same = size(ref) == size(field, 3)
      do k = 1, size(ref)
         if (same) same = .not. any(abs(field(:, :, k) - ref(k)) > 0.0_wp)
      end do
      call check(error, same, label//": a column differs from the first 3x3 column")
   end subroutine check_columns

   subroutine check_budgets(c, r, error)
      !! Finite everywhere, layers not negative, volume, heat and salt kept, and
      !! a uniform salinity still uniform.
      type(case_t), intent(in) :: c
      type(result_t), intent(in) :: r
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: heat_scale

      call check(error, all(ieee_is_finite(r%h)) .and. all(ieee_is_finite(r%u)) .and. &
                 all(ieee_is_finite(r%v)) .and. all(ieee_is_finite(r%t)) .and. &
                 all(ieee_is_finite(r%s)), trim(c%label)//": non-finite state")
      if (allocated(error)) return
      call check(error, minval(r%h) >= 0.0_wp, trim(c%label)//": negative layer")
      if (allocated(error)) return
      call check(error, abs(sum(r%h) - r%volume0) <= SUM_RTOL*r%volume0, trim(c%label)//": volume drifted")
      if (allocated(error)) return
      heat_scale = r%volume0*max(abs(c%t_surface), abs(c%t_bottom))
      call check(error, abs(sum(r%h*r%t) - r%heat0) <= SUM_RTOL*heat_scale, trim(c%label)//": heat drifted")
      if (allocated(error)) return
      call check(error, abs(sum(r%h*r%s) - r%salt0) <= SUM_RTOL*r%volume0*S_UNIFORM, &
                 trim(c%label)//": salt drifted")
      if (allocated(error)) return
      call check(error, maxval(abs(r%s - c%salinity)) <= S_TOL, &
                 trim(c%label)//": uniform salinity did not stay uniform")
   end subroutine check_budgets

   function case_text(c) result(txt)
      !! The input text of one case.
      type(case_t), intent(in) :: c
      character(len=:), allocatable :: txt

      txt = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[grid]"//NL//"nx = "//itoa(c%nx)//NL//"ny = "//itoa(c%ny)//NL// &
            "nghost = "//itoa(c%nghost)//NL//"dx = 5000.0"//NL//"dy = 5000.0"//NL// &
            "[time]"//NL//"t_end = 86400.0"//NL//"dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = "//itoa(c%nz)//NL// &
            "[vcoord]"//NL//'vcoord_type = "'//trim(c%vcoord)//'"'//NL// &
            "[physics]"//NL//"coriolis_f = "//rtoa(c%f)//NL// &
            "wind_stress_x = "//rtoa(c%tau_x)//NL// &
            "[tracer]"//NL//"initial_temperature = "//rtoa(c%t_surface)//NL// &
            "T_init_surface = "//rtoa(c%t_surface)//NL// &
            "T_init_bottom = "//rtoa(c%t_bottom)//NL// &
            "initial_salinity = "//rtoa(c%salinity)//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = 500.0"//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 100.0"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[ocean.bc]"//NL// &
            'west = "'//trim(edge(c%periodic_x))//'"'//NL//'east = "'//trim(edge(c%periodic_x))//'"'//NL// &
            'south = "'//trim(edge(c%periodic_y))//'"'//NL//'north = "'//trim(edge(c%periodic_y))//'"'//NL// &
            "[output]"//NL//"output_to_file = false"//NL
   end function case_text

   pure function edge(periodic) result(name)
      logical, intent(in) :: periodic
      character(len=8) :: name
      name = "wall"
      if (periodic) name = "periodic"
   end function edge

   pure function itoa(n) result(txt)
      integer, intent(in) :: n
      character(len=:), allocatable :: txt
      character(len=16) :: buf
      write (buf, '(i0)') n
      txt = trim(buf)
   end function itoa

   pure function rtoa(x) result(txt)
      real(wp), intent(in) :: x
      character(len=:), allocatable :: txt
      character(len=24) :: buf
      write (buf, '(es14.6)') x
      txt = trim(adjustl(buf))
   end function rtoa

   subroutine run_case(c, r, error, n_steps_in)
      !! Set up one case, step it and copy the interior out.
      type(case_t), intent(in) :: c
      type(result_t), intent(out) :: r
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in), optional :: n_steps_in
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      integer :: ierr, n, nsteps, it, is
      real(wp) :: t

      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      nsteps = N_STEPS
      if (present(n_steps_in)) nsteps = n_steps_in

      call read_config_from_toml_string(case_text(c), cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, trim(c%label)//": input refused")
      if (allocated(error)) return
      call engine_setup(engine, cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, trim(c%label)//": engine_setup failed")
      if (allocated(error)) return

      call copy_interior(engine, c, r)
      r%volume0 = sum(r%h)
      r%heat0 = sum(r%h*r%t)
      r%salt0 = sum(r%h*r%s)

      call engine_enter_data(engine, cfg)
      t = 0.0_wp
      do n = 1, nsteps
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT
      end do
      it = engine%state%multilayer%idx_temperature
      is = engine%state%multilayer%idx_salinity
      !$acc update self(engine%state%multilayer%h_layer)
      !$acc update self(engine%state%multilayer%u_face_x_layer)
      !$acc update self(engine%state%multilayer%v_face_y_layer)
      !$acc update self(engine%state%multilayer%tracers(it)%c)
      !$acc update self(engine%state%multilayer%tracers(is)%c)
      call copy_interior(engine, c, r)
      call engine_exit_data(engine)
      call engine_teardown(engine)
      call check(error, ierr == OCEAN_STATUS_OK, trim(c%label)//": a step failed")
   end subroutine run_case

   subroutine copy_interior(engine, c, r)
      !! Copy the host state without its ghost cells.
      type(ocean_engine_t), intent(in) :: engine
      type(case_t), intent(in) :: c
      type(result_t), intent(inout) :: r
      integer :: i0, i1, j0, j1, it, is

      i0 = c%nghost + 1
      i1 = c%nghost + c%nx
      j0 = c%nghost + 1
      j1 = c%nghost + c%ny
      it = engine%state%multilayer%idx_temperature
      is = engine%state%multilayer%idx_salinity
      r%h = engine%state%multilayer%h_layer(i0:i1, j0:j1, :)
      r%u = engine%state%multilayer%u_face_x_layer(i0:i1 + 1, j0:j1, :)
      r%v = engine%state%multilayer%v_face_y_layer(i0:i1, j0:j1 + 1, :)
      r%t = engine%state%multilayer%tracers(it)%c(i0:i1, j0:j1, :)
      r%s = engine%state%multilayer%tracers(is)%c(i0:i1, j0:j1, :)
   end subroutine copy_interior

end module test_ocean_degenerate_domains
