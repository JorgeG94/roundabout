!! The ice-ocean 2-dt sea-surface-height flip, through the PRODUCTION engine path, and the two
!! couplings that remove it (`[ocean.ice_dyn] implicit_ocean_drag`, `tilt_ssh = "bt_mean"`).
!!
!! A closed 24 x 16 basin, 20 m deep, 20 layers, dx = 6.5 km, dt = 900 s, f = -1.4e-4, a free-drifting
!! pack (0.7 x 5.5 m, the rheology dropped) under a 3 N/m2 wind, the C-grid EVP under the SIS2-derived
!! state (`dyn_scheme = "cice_c"`).  The ice-ocean drag acts on a ~1 m top layer, and the ice tilt reads
!! the end-of-step height: with the stress handed over explicitly and the tilt read from the snapshot
!! the coupled step amplifies a grid-scale, period-2-dt height oscillation (the 0.25 degree Southern
!! Ocean + CICE6 run died of it at day 222).  The measure is the rms over the owned cells of
!! `(eta^{n+1} - 2 eta^n + eta^{n-1})/4`, `eta = sum_k h - b`, which is `A` for `eta = A (-1)^n`,
!! maximised over the last `TAIL` steps.
!!
!! Cases:
!!   * `both_on_is_quiet`      drag implicit + time-mean tilt: the measure stays below 1e-2 m.
!!   * `both_off_flips`        the explicit pre-fix coupling (negative control): above 0.1 m.
!!   * `drag_alone_not_enough` / `tilt_alone_not_enough`  each knob alone does not pass: both removals
!!                             are needed.
module test_cice_ice_ocean_flip
   use, intrinsic :: iso_fortran_env, only: int32
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_cice_ice_ocean_flip_tests

   real(wp), parameter :: DT = 900.0_wp
   integer, parameter :: NSTEPS = 96
      !! One day.  The explicit coupling's oscillation has grown to ~2 m by then (it is fatal for the ice
      !! velocity guard a little later, so the window cannot be longer), the quiet case is below 1e-3 m.
   integer, parameter :: TAIL = 24
      !! The measure is the worst of the last `TAIL` steps (the flip is a growth, the quiet case a plateau).
   logical :: comm_inited = .false.

contains

   subroutine collect_cice_ice_ocean_flip_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("both_on_is_quiet", test_both_on), &
                  new_unittest("both_off_flips", test_both_off), &
                  new_unittest("drag_alone_not_enough", test_drag_alone), &
                  new_unittest("tilt_alone_not_enough", test_tilt_alone) &
                  ]
   end subroutine collect_cice_ice_ocean_flip_tests

   function flip_nml(implicit_drag, tilt) result(nml)
      logical, intent(in) :: implicit_drag
      character(len=*), intent(in) :: tilt
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=5) :: ld

      ld = "false"
      if (implicit_drag) ld = "true "
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 172800.0"//NL// &
            "dt_fixed = 900.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 20"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = -1.83"//NL// &
            "initial_salinity = 34.0"//NL// &
            "T_init_surface = -1.82"//NL// &
            "T_init_bottom = -1.835"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = 24"//NL// &
            "ny = 16"//NL// &
            "nghost = 3"//NL// &
            "dx = 6500.0"//NL// &
            "dy = 6500.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = -1.4e-4"//NL// &
            "wind_stress_x = 3.0"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "flat"'//NL// &
            "max_depth = 20.0"//NL// &
            "[ocean.ice]"//NL// &
            "enable = true"//NL// &
            "ncat = 5"//NL// &
            "nk_ice = 2"//NL// &
            "dynamics = true"//NL// &
            "evp_sub_steps = 20"//NL// &
            "a_face_stress = true"//NL// &
            "cdw = 5.36e-3"//NL// &
            "rho_ocean = 1026.0"//NL// &
            "[ocean.ice_ic]"//NL// &
            'conc_config = "uniform"'//NL// &
            "h_ice = 5.5"//NL// &
            "conc = 0.7"//NL// &
            "[ocean.ice_dyn]"//NL// &
            'dyn_scheme = "cice_c"'//NL// &
            "ndte = 120"//NL// &
            "rheo_area_min = 1.1"//NL// &
            "implicit_ocean_drag = "//trim(ld)//NL// &
            'tilt_ssh = "'//trim(tilt)//'"'//NL// &
            "[ocean.ice_ridge]"//NL// &
            "kstrength = 0"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function flip_nml

   subroutine run_flip(implicit_drag, tilt, measure, ok)
      !! Run `NSTEPS` coupled steps and return the worst rms second difference of the surface height over the
      !! last `TAIL` steps.
      logical, intent(in) :: implicit_drag
      character(len=*), intent(in) :: tilt
      real(wp), intent(out) :: measure
      logical, intent(out) :: ok
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp), allocatable :: eta_m1(:, :), eta_0(:, :), eta_1(:, :)
      real(wp) :: acc
      real(dp) :: t
      integer :: ierr, n, i, j, ng, is, ie, js, je, cnt

      ok = .false.
      measure = huge(1.0_wp)
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(flip_nml(implicit_drag, tilt), cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(engine, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      ng = engine%grid%nghost
      is = ng + 1
      ie = ng + engine%grid%nx_phys
      js = ng + 1
      je = ng + engine%grid%ny_phys
      allocate (eta_m1(engine%grid%nx_total, engine%grid%ny_total), eta_0(engine%grid%nx_total, engine%grid%ny_total), &
                eta_1(engine%grid%nx_total, engine%grid%ny_total))
      call surface_height(engine, eta_0)
      eta_m1 = eta_0
      measure = 0.0_wp
      t = 0.0_wp
      do n = 1, NSTEPS
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT
         call surface_height(engine, eta_1)
         if (n > NSTEPS - TAIL) then
            acc = 0.0_wp
            cnt = 0
            do j = js, je
               do i = is, ie
                  acc = acc + ((eta_1(i, j) - 2.0_wp*eta_0(i, j) + eta_m1(i, j))/4.0_wp)**2
                  cnt = cnt + 1
               end do
            end do
            measure = max(measure, sqrt(acc/real(cnt, wp)))
         end if
         eta_m1 = eta_0
         eta_0 = eta_1
      end do
      ok = (ierr == OCEAN_STATUS_OK)
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine run_flip

   subroutine surface_height(engine, eta)
      !! `eta = sum_k h_layer - b` (device -> host of the two component arrays first).
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), intent(out) :: eta(:, :)
      integer :: i, j, k
      !$acc update self(engine%state%multilayer%h_layer, engine%state%barotropic%b)
      do j = 1, engine%grid%ny_total
         do i = 1, engine%grid%nx_total
            eta(i, j) = -engine%state%barotropic%b(i, j)
            do k = 1, engine%state%multilayer%nz_ml
               eta(i, j) = eta(i, j) + engine%state%multilayer%h_layer(i, j, k)
            end do
         end do
      end do
   end subroutine surface_height

   subroutine test_both_on(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: m
      logical :: ok
      call run_flip(.true., "bt_mean", m, ok)
      call check(error, ok, "the coupled run failed")
      if (allocated(error)) return
      print "(a,es10.3)", "flip measure, both on:    ", m
      call check(error, m < 1.0e-2_wp, "drag implicit + time-mean tilt: the 2-dt height oscillation is not removed")
   end subroutine test_both_on

   subroutine test_both_off(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: m
      logical :: ok
      call run_flip(.false., "snapshot", m, ok)
      call check(error, ok, "the coupled run failed")
      if (allocated(error)) return
      print "(a,es10.3)", "flip measure, both off:   ", m
      call check(error, m > 0.1_wp, "negative control: the explicit coupling must show the 2-dt height oscillation")
   end subroutine test_both_off

   subroutine test_drag_alone(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: m
      logical :: ok
      call run_flip(.true., "snapshot", m, ok)
      call check(error, ok, "the coupled run failed")
      if (allocated(error)) return
      print "(a,es10.3)", "flip measure, drag only:  ", m
      call check(error, m > 1.0e-2_wp, "the implicit drag alone must not remove the oscillation (the tilt feedback remains)")
   end subroutine test_drag_alone

   subroutine test_tilt_alone(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: m
      logical :: ok
      call run_flip(.false., "bt_mean", m, ok)
      call check(error, ok, "the coupled run failed")
      if (allocated(error)) return
      print "(a,es10.3)", "flip measure, tilt only:  ", m
      call check(error, m > 1.0e-2_wp, "the time-mean tilt alone must not remove the oscillation (the explicit drag remains)")
   end subroutine test_tilt_alone

end module test_cice_ice_ocean_flip
