!! Engine-driven (input) dynamic wet/dry case on ONE rank: an emergent
!! Gaussian shoal whose wetting/drying front sweeps across the lines
!! `i = nx/2 | nx/2+1` and `j = ny/2 | ny/2+1` -- the seams of the 2x1, 1x2 and
!! 2x2 decompositions of `tests/mpi/test_ocean_decomp_bitid_mpi.F90`, whose
!! grid size (26 x 18), `dt` (900 s) and step count (48) this case reuses so
!! it drops into that gate unchanged.
!!
!! Every other wet/dry test builds its state by hand; this is the first that
!! goes `read_config_from_toml_string` -> `validate_config` -> `engine_setup` ->
!! `engine_step`.  The test asserts
!!   (a) every prognostic stays finite,
!!   (b) the layer volume is conserved to round-off and no column goes
!!       negative (the gates of the sibling `test_ocean_wetdry*` suites),
!!   (c) the hysteresis mask `wd_wet_dyn` FLIPS in each seam band, on each
!!       side of each centre line and in the 2x2 corner block, in BOTH
!!       directions (wet->dry and dry->wet): the non-vacuity evidence a
!!       later multi-rank bit-identity case relies on.  The counts are printed.
!! Flips are sampled once per outer step (substep flips that revert within a
!! step are not seen, so the counts are a lower bound).
module test_ocean_wetdry_engine
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_types, only: dp
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_error_ring, only: error_ring_clear, error_ring_get, ERROR_RING_MSG_LEN
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_ocean_wetdry_engine_tests

   integer, parameter :: NX_G = 26
   integer, parameter :: NY_G = 18
   integer, parameter :: N_STEPS = 48
   real(wp), parameter :: DT = 900.0_wp
   real(wp), parameter :: VOL_RTOL = 1.0e-12_wp
      !! Relative layer-volume drift: the round-off gate of the sibling
      !! `test_ocean_wetdry` / `test_ocean_wetdry_driver` conservation
      !! checks (closed walls, no sources; measured drift here ~2e-16).
   real(wp), parameter :: COL_FLOOR = -1.0e-9_wp
      !! Most negative column depth tolerated (sibling positivity gate).
   integer, parameter :: NBANDS = 9
   character(len=*), parameter :: BAND_NAME(NBANDS) = [character(len=14) :: &
                                                       "i-line west", "i-line east", &
                                                       "j-line south", "j-line north", &
                                                       "corner 4x4", &
                                                       "i west lower", "i west upper", &
                                                       "i east lower", "i east upper"]

   logical :: comm_inited = .false.

contains

   subroutine collect_ocean_wetdry_engine_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("wetdry_shoal_engine_front_crosses_seams", test_shoal), &
                  new_unittest("wetdry_shoal_engine_pred_corr", test_shoal_pred_corr), &
                  new_unittest("wetdry_open_edge_shallow_column_refused", test_open_edge_depth), &
                  new_unittest("wetdry_coriolis_counted_once", test_inertial_rotation), &
                  new_unittest("wetdry_heat_full_depth", test_heat_full_depth), &
                  new_unittest("wetdry_heat_full_depth_refusals", test_heat_refusals) &
                  ]
   end subroutine collect_ocean_wetdry_engine_tests

   subroutine ensure_comm()
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   function shoal_nml() result(nml)
      !! The case text (shared verbatim with the decomp gate).
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: snx, sny

      write (snx, '(i0)') NX_G
      write (sny, '(i0)') NY_G
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 900.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "ssp_rk2"'//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = "//trim(snx)//NL// &
            "ny = "//trim(sny)//NL// &
            "nghost = 3"//NL// &
            "dx = 4000.0"//NL// &
            "dy = 4000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.015"//NL// &
            "wind_stress_y = 0.015"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "seamount"'//NL// &
            "max_depth = 2.0"//NL// &
            "edge_depth = 0.0"//NL// &
            "slope_scale = 28000.0"//NL// &
            'wind_config = "constant"'//NL// &
            "[ocean.continuity]"//NL// &
            "ppm_limit_pos = true"//NL// &
            "[ocean.wetdry]"//NL// &
            "enable = true"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function shoal_nml

   subroutine test_open_edge_depth(error)
      !! A wet column shallower than `WETDRY_OPEN_EDGE_MIN_FACTOR * dry_depth` on
      !! an OPEN or TIDAL edge is refused at configure (naming the edge, the
      !! depth and the threshold); a deep enough edge, or a wall edge over the
      !! same shallow bed, is accepted.
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: nml_shallow, nml_deep, nml_wall, nml_tidal
      character(len=ERROR_RING_MSG_LEN) :: got
      integer :: ierr

      call ensure_comm()
      ! A flat 0.3 m bed (wet, below 10 x dry_depth = 0.5 m) with an open east edge.
      nml_shallow = replace_text(replace_text(shoal_nml(), 'east = "wall"', 'east = "open"'), &
                                 'topo_config = "seamount"'//new_line("a")//"max_depth = 2.0", &
                                 'topo_config = "flat"'//new_line("a")//"max_depth = 0.3")
      nml_tidal = replace_text(replace_text(shoal_nml(), 'south = "wall"', &
                                            'south = "tidal"'//new_line("a")//"south_n_tidal = 1"//new_line("a")// &
                                            "south_tidal_amp = [0.1]"), &
                               'topo_config = "seamount"'//new_line("a")//"max_depth = 2.0", &
                               'topo_config = "flat"'//new_line("a")//"max_depth = 0.3")
      nml_deep = replace_text(nml_shallow, "max_depth = 0.3", "max_depth = 2.0")
      nml_wall = replace_text(shoal_nml(), 'topo_config = "seamount"'//new_line("a")//"max_depth = 2.0", &
                              'topo_config = "flat"'//new_line("a")//"max_depth = 0.3")

      call error_ring_clear()
      call setup_only(nml_shallow, ierr)
      got = error_ring_get(0)
      call check(error, ierr /= OCEAN_STATUS_OK, "shallow OPEN edge under wet/dry was accepted")
      if (allocated(error)) return
      call check(error, index(got, "east edge 'open'") > 0 .and. index(got, "resting depth of") > 0 &
                 .and. index(got, "below the minimum") > 0, "refusal message does not name edge/depth/threshold: "// &
                 trim(got(1:min(len_trim(got), 200))))
      if (allocated(error)) return

      call error_ring_clear()
      call setup_only(nml_tidal, ierr)
      got = error_ring_get(0)
      call check(error, ierr /= OCEAN_STATUS_OK .and. index(got, "south edge 'tidal'") > 0, &
                 "shallow TIDAL edge under wet/dry was not refused by name")
      if (allocated(error)) return

      call setup_only(nml_deep, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "deep OPEN edge under wet/dry was refused")
      if (allocated(error)) return
      call setup_only(nml_wall, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "wall edges over the shallow bed were refused")
   end subroutine test_open_edge_depth

   subroutine test_inertial_rotation(error)
      !! A uniform current on a doubly periodic f-plane turns clockwise at `f`
      !! (f > 0), wet/dry on or off.  The bed is flat and 10 m deep, so nothing
      !! dries: the test isolates the barotropic Coriolis reference
      !! (`subtract_fast_cor_ref`).  Without it the fast loop integrates the
      !! Coriolis term twice and the current turns at 2f.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: ANGLE_RTOL = 0.01_wp
         !! Relative error of the angle after one hour (measured 0.3 %).

      call ensure_comm()
      call check_rotation("ssp_rk2", .false., ANGLE_RTOL, error)
      if (allocated(error)) return
      call check_rotation("ssp_rk2", .true., ANGLE_RTOL, error)
      if (allocated(error)) return
      call check_rotation("pred_corr", .false., ANGLE_RTOL, error)
      if (allocated(error)) return
      call check_rotation("pred_corr", .true., ANGLE_RTOL, error)
   end subroutine test_inertial_rotation

   subroutine check_rotation(scheme, wetdry, rtol, error)
      !! Run the inertial case for one hour and compare the turning angle with `f*t`.
      character(len=*), intent(in) :: scheme
      logical, intent(in) :: wetdry
      real(wp), intent(in) :: rtol
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      character(len=:), allocatable :: nml, label
      character(len=120) :: msg
      character(len=*), parameter :: NL = new_line("a")
      integer, parameter :: N_ROT = 12
      real(wp), parameter :: DT_ROT = 300.0_wp
      real(wp), parameter :: F_ROT = 1.0e-4_wp
      real(wp), parameter :: U0 = 0.01_wp
      integer :: ierr, n, ic, jc
      real(wp) :: um, vm, angle, exact
      real(dp) :: t

      nml = replace_text(shoal_nml(), 'west = "wall"', 'west = "periodic"')
      nml = replace_text(nml, 'east = "wall"', 'east = "periodic"')
      nml = replace_text(nml, 'south = "wall"', 'south = "periodic"')
      nml = replace_text(nml, 'north = "wall"', 'north = "periodic"')
      nml = replace_text(nml, "wind_stress_x = 0.015", "wind_stress_x = 0.0")
      nml = replace_text(nml, "wind_stress_y = 0.015", "wind_stress_y = 0.0")
      nml = replace_text(nml, "dt_fixed = 900.0", "dt_fixed = 300.0")
      nml = replace_text(nml, 'topo_config = "seamount"'//NL//"max_depth = 2.0", &
                         'topo_config = "flat"'//NL//"max_depth = 10.0")
      nml = replace_text(nml, 'split_scheme = "ssp_rk2"', 'split_scheme = "'//scheme//'"')
      nml = nml//"[ocean.bdrag]"//NL//"cd = 0.0"//NL
      if (.not. wetdry) nml = replace_text(nml, "enable = true", "enable = false")
      label = scheme//merge(" wet/dry on ", " wet/dry off", wetdry)

      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, label//": inertial case refused")
      if (allocated(error)) return
      call engine_setup(engine, cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, label//": engine_setup failed")
      if (allocated(error)) return
      engine%state%multilayer%u_face_x_layer = U0
      call engine_enter_data(engine, cfg)

      t = 0.0_wp
      do n = 1, N_ROT
         call engine_step(engine, DT_ROT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(engine, DT_ROT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT_ROT
      end do
      !$acc update self(engine%state%multilayer%u_face_x_layer)
      !$acc update self(engine%state%multilayer%v_face_y_layer)
      ic = engine%grid%nghost + NX_G/2
      jc = engine%grid%nghost + NY_G/2
      um = sum(engine%state%multilayer%u_face_x_layer(ic, jc, :))
      vm = sum(engine%state%multilayer%v_face_y_layer(ic, jc, :))
      call engine_exit_data(engine)
      call engine_teardown(engine)

      call check(error, ierr == OCEAN_STATUS_OK, label//": inertial run failed")
      if (allocated(error)) return
      angle = -atan2(vm, um)
      exact = F_ROT*DT_ROT*real(N_ROT, wp)
      write (msg, '(a,f8.5,a,f8.5)') label//": turned ", angle, " rad, expected ", exact
      print '(a)', "wetdry_rotation: "//trim(msg)
      call check(error, abs(angle - exact) <= rtol*exact, trim(msg))
   end subroutine check_rotation

   function heated_flat_nml(scheme, extra) result(nml)
      !! A closed, flat, unforced 0.5 m basin under a steady 200 W/m2; `extra` goes into `[ocean.wetdry]`.
      character(len=*), intent(in) :: scheme, extra
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")

      nml = replace_text(shoal_nml(), "wind_stress_x = 0.015", "wind_stress_x = 0.0")
      nml = replace_text(nml, "wind_stress_y = 0.015", "wind_stress_y = 0.0")
      nml = replace_text(nml, 'topo_config = "seamount"'//NL//"max_depth = 2.0", &
                         'topo_config = "flat"'//NL//"max_depth = 0.5")
      nml = replace_text(nml, "T_init_surface = 20.0"//NL//"T_init_bottom = 4.0"//NL, "")
      nml = replace_text(nml, 'split_scheme = "ssp_rk2"', 'split_scheme = "'//scheme//'"')
      nml = replace_text(nml, "enable = true", "enable = true"//NL//extra)
      nml = nml//"[ocean.thermo]"//NL//"q_heat = 200.0"//NL
   end function heated_flat_nml

   subroutine test_heat_full_depth(error)
      !! `heat_full_depth` through the engine: half a metre of water with the ramp at 1 m
      !! must warm at half the unscaled rate, under both split schemes and with the
      !! thermodynamics deferred to the interval end (`diabatic_first = false`).
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: NL = new_line("a")

      call ensure_comm()
      call check_heating("ssp_rk2", "", "", 1.0_wp, error)
      if (allocated(error)) return
      call check_heating("ssp_rk2", "heat_full_depth = 1.0", "", 0.5_wp, error)
      if (allocated(error)) return
      call check_heating("pred_corr", "heat_full_depth = 1.0", "", 0.5_wp, error)
      if (allocated(error)) return
      call check_heating("pred_corr", "heat_full_depth = 1.0", "[ocean.vmix]"//NL// &
                         "diabatic_first = false"//NL//"dt_therm_ratio = 2"//NL, 0.5_wp, error)
   end subroutine test_heat_full_depth

   subroutine check_heating(scheme, extra, tail, frac, error)
      !! Heat the basin for 12 steps and compare its warming with `frac Q t/(rho0 cp D)`.
      character(len=*), intent(in) :: scheme, extra, tail
      real(wp), intent(in) :: frac
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      character(len=120) :: msg
      integer, parameter :: N_HEAT = 12
      real(wp), parameter :: DEPTH = 0.5_wp, Q = 200.0_wp
      integer :: ierr, n, ic, jc, idx
      real(wp) :: warm, want
      real(dp) :: t

      call read_config_from_toml_string(heated_flat_nml(scheme, extra)//tail, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, scheme//": heated basin refused")
      if (allocated(error)) return
      call engine_setup(engine, cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, scheme//": engine_setup failed")
      if (allocated(error)) return
      idx = engine%state%multilayer%idx_temperature
      ic = engine%grid%nghost + NX_G/2
      jc = engine%grid%nghost + NY_G/2
      warm = -sum(engine%state%multilayer%tracers(idx)%c(ic, jc, :))
      call engine_enter_data(engine, cfg)
      t = 0.0_wp
      do n = 1, N_HEAT
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT
      end do
      associate (temp => engine%state%multilayer%tracers(idx)%c)
         !$acc update self(temp)
      end associate
      warm = (warm + sum(engine%state%multilayer%tracers(idx)%c(ic, jc, :)))/ &
             real(engine%state%multilayer%nz_ml, wp)
      want = frac*Q*DT*real(N_HEAT, wp)/ &
             (engine%state%surface_flux%rho0*engine%state%surface_flux%cp*DEPTH)
      call engine_exit_data(engine)
      call engine_teardown(engine)

      call check(error, ierr == OCEAN_STATUS_OK, scheme//": heated run failed")
      if (allocated(error)) return
      write (msg, '(a,f9.5,a,f9.5)') scheme//" ["//extra//"]: warmed ", warm, " K, expected ", want
      print '(a)', "wetdry_heating: "//trim(msg)
      call check(error, abs(warm - want) <= 1.0e-6_wp*want, trim(msg))
   end subroutine check_heating

   subroutine test_heat_refusals(error)
      !! `heat_full_depth` is refused at or below `dry_depth`, with wet/dry off and with sea ice.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: base, cfg
      integer :: ierr, k

      call ensure_comm()
      call read_config_from_toml_string(heated_flat_nml("pred_corr", "heat_full_depth = 1.0"), base, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(base, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "heat_full_depth baseline refused")
      if (allocated(error)) return
      do k = 1, 3
         cfg = base
         select case (k)
         case (1); cfg%ocean%wetdry%heat_full_depth = cfg%ocean%wetdry%dry_depth
         case (2); cfg%ocean%wetdry%enable = .false.
         case (3); cfg%ocean%ice%enable = .true.
         end select
         call validate_config(cfg, ierr)
         call check(error, ierr /= OCEAN_STATUS_OK, "heat_full_depth outside its envelope was accepted")
         if (allocated(error)) return
         ! Control: the same input without the knob is accepted, so the knob caused the refusal.
         cfg%ocean%wetdry%heat_full_depth = 0.0_wp
         call validate_config(cfg, ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the control without heat_full_depth was refused")
         if (allocated(error)) return
      end do
   end subroutine test_heat_refusals

   function replace_text(txt, old, new) result(out)
      character(len=*), intent(in) :: txt, old, new
      character(len=:), allocatable :: out
      integer :: k
      k = index(txt, old)
      if (k < 1) error stop "test_ocean_wetdry_engine: replace_text found nothing"
      out = txt(1:k - 1)//new//txt(k + len(old):)
   end function replace_text

   subroutine setup_only(nml, ierr)
      character(len=*), intent(in) :: nml
      integer, intent(out) :: ierr
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) error stop "test_ocean_wetdry_engine: config rejected before the engine gate"
      call engine_setup(engine, cfg, ierr)
      call engine_teardown(engine)
   end subroutine setup_only

   subroutine test_shoal(error)
      type(error_type), allocatable, intent(out) :: error
      call run_shoal("ssp_rk2", error)
   end subroutine test_shoal

   subroutine test_shoal_pred_corr(error)
      type(error_type), allocatable, intent(out) :: error
      call run_shoal("pred_corr", error)
   end subroutine test_shoal_pred_corr

   subroutine run_shoal(scheme, error)
      !! The shoal case under one outer scheme (see the module header for the gates).
      character(len=*), intent(in) :: scheme
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      integer :: ierr, n, i, j, k, ng, nx, ny, nz, b
      integer :: ilo(NBANDS), ihi(NBANDS), jlo(NBANDS), jhi(NBANDS)
      integer :: w2d(NBANDS), d2w(NBANDS)
      real(wp), allocatable :: prev(:, :)
      real(wp) :: vol, vol0, mind, mincol, col, emin, emax, dxy, drift
      real(dp) :: t
      logical :: finite_ok

      call ensure_comm()
      call read_config_from_toml_string(replace_text(shoal_nml(), 'split_scheme = "ssp_rk2"', &
                                                     'split_scheme = "'//scheme//'"'), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "read_config_from_toml_string failed")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "validate_config refused the shoal case")
      if (allocated(error)) return
      call engine_setup(engine, cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "engine_setup failed")
      if (allocated(error)) return
      call engine_enter_data(engine, cfg)

      ng = engine%grid%nghost
      nx = NX_G
      ny = NY_G
      nz = size(engine%state%multilayer%h_layer, 3)
      dxy = engine%grid%dx*engine%grid%dy
      ! Bands in GLOBAL physical indices (serial: local = global + ng).
      ilo = 1; ihi = nx; jlo = 1; jhi = ny
      ilo(1) = nx/2 - 1; ihi(1) = nx/2          ! west of the i seam
      ilo(2) = nx/2 + 1; ihi(2) = nx/2 + 2      ! east of the i seam
      jlo(3) = ny/2 - 1; jhi(3) = ny/2          ! south of the j seam
      jlo(4) = ny/2 + 1; jhi(4) = ny/2 + 2      ! north of the j seam
      ilo(5) = nx/2 - 1; ihi(5) = nx/2 + 2; jlo(5) = ny/2 - 1; jhi(5) = ny/2 + 2
      ! i-seam bands split by the j seam (so each quadrant is seen).
      ilo(6) = nx/2 - 1; ihi(6) = nx/2; jhi(6) = ny/2
      ilo(7) = nx/2 - 1; ihi(7) = nx/2; jlo(7) = ny/2 + 1
      ilo(8) = nx/2 + 1; ihi(8) = nx/2 + 2; jhi(8) = ny/2
      ilo(9) = nx/2 + 1; ihi(9) = nx/2 + 2; jlo(9) = ny/2 + 1
      w2d = 0
      d2w = 0

      allocate (prev(size(engine%state%dyn%bt_work%wd_wet_dyn, 1), &
                     size(engine%state%dyn%bt_work%wd_wet_dyn, 2)))
      prev = engine%state%dyn%bt_work%wd_wet_dyn
      vol0 = volume()
      mincol = huge(1.0_wp)
      emin = huge(1.0_wp)
      emax = -huge(1.0_wp)
      finite_ok = .true.
      t = 0.0_wp
      ierr = OCEAN_STATUS_OK
      do n = 1, N_STEPS
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT
         !$acc update self(engine%state%multilayer%h_layer)
         !$acc update self(engine%state%dyn%bt_work%wd_wet_dyn)
         !$acc update self(engine%state%multilayer%u_face_x_layer)
         !$acc update self(engine%state%multilayer%v_face_y_layer)
         if (.not. all(ieee_is_finite(engine%state%multilayer%h_layer)) .or. &
             .not. all(ieee_is_finite(engine%state%multilayer%u_face_x_layer)) .or. &
             .not. all(ieee_is_finite(engine%state%multilayer%v_face_y_layer))) then
            finite_ok = .false.
            exit
         end if
         do j = ng + 1, ng + ny
            do i = ng + 1, ng + nx
               col = 0.0_wp
               do k = 1, nz
                  col = col + engine%state%multilayer%h_layer(i, j, k)
               end do
               mincol = min(mincol, col)
               emin = min(emin, col - engine%state%barotropic%b(i, j))
               emax = max(emax, col - engine%state%barotropic%b(i, j))
            end do
         end do
         do b = 1, NBANDS
            do j = jlo(b), jhi(b)
               do i = ilo(b), ihi(b)
                  associate (now => engine%state%dyn%bt_work%wd_wet_dyn(i + ng, j + ng), &
                             was => prev(i + ng, j + ng))
                     if (was > 0.5_wp .and. now < 0.5_wp) w2d(b) = w2d(b) + 1
                     if (was < 0.5_wp .and. now > 0.5_wp) d2w(b) = d2w(b) + 1
                  end associate
               end do
            end do
         end do
         prev = engine%state%dyn%bt_work%wd_wet_dyn
      end do
      call check(error, ierr == OCEAN_STATUS_OK .and. finite_ok, &
                 "shoal run failed or produced non-finite prognostics")
      if (.not. allocated(error)) then
         vol = volume()
         drift = abs(vol - vol0)/abs(vol0)
         mind = mincol
         print '(a,es10.3,a,es10.3,a,es10.3)', "wetdry_shoal: vol drift ", drift, &
            "  min column depth ", mind, "  eta range [col-b] ", emin
         print '(a,es10.3)', "wetdry_shoal: max (col-b) ", emax
         do b = 1, NBANDS
            print '(a,a14,a,i5,a,i5)', "wetdry_shoal: band ", BAND_NAME(b), &
               "  wet->dry ", w2d(b), "  dry->wet ", d2w(b)
         end do
         call check(error, drift <= VOL_RTOL, "layer volume not conserved")
         if (.not. allocated(error)) call check(error, mind >= COL_FLOOR, "negative column depth")
         do b = 1, NBANDS
            if (allocated(error)) exit
            call check(error, w2d(b) > 0 .and. d2w(b) > 0, &
                       "seam band '"//trim(BAND_NAME(b))//"' saw no wet<->dry flip in one direction")
         end do
      end if
      call engine_exit_data(engine)
      call engine_teardown(engine)

   contains

      function volume() result(v)
         real(wp) :: v
         integer :: ii, jj, kk
         v = 0.0_wp
         do kk = 1, nz
            do jj = ng + 1, ng + ny
               do ii = ng + 1, ng + nx
                  v = v + engine%state%multilayer%h_layer(ii, jj, kk)*dxy
               end do
            end do
         end do
      end function volume

   end subroutine run_shoal

end module test_ocean_wetdry_engine
