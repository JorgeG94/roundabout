!! Quarter-turn rotation test of the production engine (MOM6's `test.rotate`).
!!
!! Each case runs twice through `engine_setup` / `engine_step`: once as written, and once with the
!! whole problem turned a quarter turn anticlockwise (grid lengths, Coriolis, bathymetry, initial
!! state, wind, edge types) and `[ocean.bt] first_direction` swapped. Turning the second answer
!! back must give the first one bit for bit, at every step. Nothing in the physics knows which way
!! `i` points, so a difference means that a kernel treats x and y differently: a wrong index or
!! sign, a sweep order that is not the turned one, or a sum whose rounding depends on the axis.
!!
!! The turn maps the cell `(i, j)` of an `nx` by `ny` grid to `(ny + 1 - j, i)` of an `ny` by `nx`
!! grid, and the vector `(u, v)` to `(-v, u)`.
!!
!! `RDB_ROTATE_TRACE=1` prints every compared field of the first step that differs.
module test_ocean_rotation
   use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, &
                               engine_step_ice, engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_bathymetry_inject, only: BATHY_CONVENTION_DEPTH_POSITIVE_DOWN
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_ocean_rotation_tests

   integer, parameter :: NX = 20, NY = 14, NZ = 5
      !! Unequal, so that a swapped extent cannot pass.
   integer, parameter :: N_STEPS = 6
   real(wp), parameter :: DT = 600.0_wp
   integer, parameter :: MAXF = 60
   integer, parameter :: STAG_T = 1, STAG_Q = 2
   character(len=*), parameter :: NL = new_line("a")
   integer, parameter :: LEN_TOML = 800
   ! Tables that several cases share (`toml` turns `;` into a new line).
   character(len=*), parameter :: DRAG = "[ocean.bdrag]; cd = 3.0e-3; hbbl = 10.0; bg_vel = 0.1; "
   character(len=*), parameter :: GM = "[ocean.slopes]; enable = true; [ocean.gm]; enable = true; khth = 600.0; "
   character(len=*), parameter :: REDI = "[ocean.redi]; enable = true; khtr = 600.0; "

   logical :: comm_inited = .false.

   type :: field_t
      character(len=32) :: tag = ""
      real(wp), allocatable :: a(:, :, :)
         !! Owned points only, turned back to the orientation of the case.
   end type field_t

   type :: snap_t
      integer :: n = 0
      type(field_t) :: f(MAXF)
   end type snap_t

   type :: case_t
      character(len=16) :: scheme = "pred_corr"
      logical :: channel = .false.
         !! Periodic along the first direction (x, turned y) instead of a closed basin.
      character(len=LEN_TOML) :: bt = "", extra = ""
         !! More `[ocean.bt]` keys, and more tables.
      logical :: turn_sweeps = .true.
         !! Sweep y first in the turned run.
      integer :: nghost = 3
      logical :: at_rest = .false.
         !! Start with u = v = 0, so that every velocity tie is met.
      logical :: uniform = .false.
         !! Square cells and one f, for closures that take the grid scale of one neighbour.
   end type case_t

contains

   subroutine collect_ocean_rotation_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("rotate_basin_pred_corr", test_basin_pc), &
                  new_unittest("rotate_basin_ssp_rk2", test_basin_ssp), &
                  new_unittest("rotate_basin_rk3", test_basin_rk3), &
                  new_unittest("rotate_basin_ab3", test_basin_ab3), &
                  new_unittest("rotate_needs_turned_sweeps", test_needs_turned_sweeps), &
                  new_unittest("rotate_channel_alternate_rest", test_layouts), &
                  new_unittest("rotate_coriolis_forms", test_coriolis), &
                  new_unittest("rotate_pressure_forms", test_pressure), &
                  new_unittest("rotate_viscosity", test_viscosity), &
                  new_unittest("rotate_drag", test_drag), &
                  new_unittest("rotate_tracer_window", test_window), &
                  new_unittest("rotate_eddies", test_eddies), &
                  new_unittest("rotate_vertical_mixing", test_mixing), &
                  new_unittest("rotate_vertical_coordinates", test_vcoord), &
                  new_unittest("rotate_combined_rk3_ab3", test_combined) &
                  ]
   end subroutine collect_ocean_rotation_tests

   subroutine test_basin_pc(error)
      type(error_type), allocatable, intent(out) :: error
      call check_rotation(error, case_t(scheme="pred_corr"))
   end subroutine test_basin_pc

   subroutine test_basin_ssp(error)
      type(error_type), allocatable, intent(out) :: error
      call check_rotation(error, case_t(scheme="ssp_rk2"))
   end subroutine test_basin_ssp

   subroutine test_basin_rk3(error)
      type(error_type), allocatable, intent(out) :: error
      call check_rotation(error, case_t(scheme="rk3"))
   end subroutine test_basin_rk3

   subroutine test_basin_ab3(error)
      type(error_type), allocatable, intent(out) :: error
      call check_rotation(error, case_t(scheme="ab3"))
   end subroutine test_basin_ab3

   subroutine test_needs_turned_sweeps(error)
      !! The comparison can fail: with x first in both runs the turned one must differ.
      type(error_type), allocatable, intent(out) :: error
      type(error_type), allocatable :: differs
      character(len=:), allocatable :: why
      call check_rotation(differs, case_t(turn_sweeps=.false.))
      call check(error, allocated(differs), "x first in both runs still compared equal")
      if (allocated(error)) return
      why = differs%message
      ! test-drive stops the program when an error with a non-zero `stat` is finalised.
      differs%stat = 0
      call check(error, index(why, "the turned run differs") > 0, "failed for another reason: "//why)
   end subroutine test_needs_turned_sweeps

   subroutine test_layouts(error)
      !! A periodic channel, the sweep order swapped every substep, and a start from rest.
      type(error_type), allocatable, intent(out) :: error
      call check_all(error, [ &
                     case_t(channel=.true.), &
                     case_t(channel=.true., scheme="ab3", bt=toml("alternate_direction = true")), &
                     case_t(bt=toml("alternate_direction = true")), &
                     case_t(at_rest=.true.), &
                     case_t(at_rest=.true., scheme="rk3")])
   end subroutine test_layouts

   subroutine test_coriolis(error)
      type(error_type), allocatable, intent(out) :: error
      call check_all(error, [ &
                     case_t(extra=toml('[ocean.coriolis]; form = "sadourny_energy"; bound_coriolis = true; '// &
                                       'corner_h = "mom6_area"')), &
                     case_t(extra=toml('[ocean.coriolis]; form = "sadourny_energy"')), &
                     case_t(extra=toml('[ocean.coriolis]; form = "sadourny_hk"')), &
                     case_t(extra=toml('[ocean.coriolis]; form = "sadourny_hk"; [vcoord]; vcoord_type = "zstar"; '// &
                                       'zfixed_closed_faces = true')), &
                     case_t(nghost=5, extra=toml('[ocean.coriolis]; pv_adv_scheme = "weno7"'))])
   end subroutine test_coriolis

   subroutine test_pressure(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: FV = '[ocean.pgf]; form = "fv_mom6"; mass_weight = true; '
      character(len=*), parameter :: RECON = 'reconstruct_for_pressure = true; '
      call check_all(error, [ &
                     case_t(extra=toml(FV//'linear_eos_exact_face = true')), &
                     case_t(extra=toml(FV//'[ocean.eos]; eos = "wright"')), &
                     case_t(extra=toml(FV//'[ocean.eos]; eos = "roquet_rho"')), &
                     case_t(extra=toml(FV//'[ocean.eos]; eos = "roquet_spv"')), &
                     case_t(extra=toml(FV//RECON//'[ocean.eos]; eos = "wright"')), &
                     case_t(extra=toml(FV//RECON//'[ocean.eos]; eos = "roquet_rho"')), &
                     case_t(extra=toml(FV//RECON//'[ocean.eos]; eos = "roquet_spv"'))])
   end subroutine test_pressure

   subroutine test_viscosity(error)
      !! The backgrounds are small, so that the closures and not their floors set the viscosity.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: LAP = '[ocean.hvisc]; nu_h = 1.0e-3; lateral_closure = '
      character(len=*), parameter :: BIH = '[ocean.hvisc]; nu_h = 200.0; '
      call check_all(error, [ &
                     case_t(extra=toml('[ocean.hvisc]; nu_h = 500.0; nu_4 = 1.0e10; no_slip = true')), &
                     case_t(extra=toml(LAP//'"smagorinsky"; bound_kh = true')), &
                     case_t(extra=toml(LAP//'"leith"')), &
                     case_t(extra=toml(LAP//'"none"; kh_vel_scale_live = 0.01')), &
                     case_t(extra=toml(BIH//'smag_ah = true')), &
                     case_t(extra=toml(BIH//'smag_ah = true; bound_coriolis_biharm = true; bound_coriolis_vel = 0.1')), &
                     case_t(extra=toml(BIH//'smag_ah = true; ah_vel_scale = 0.01')), &
                     case_t(extra=toml(BIH//'lateral_closure = "leith_biharm"; c_leith_bi = 100.0')), &
                     case_t(nghost=4, extra=toml(BIH//'lateral_closure = "smagorinsky"; '// &
                                                 'nu_4 = 1.0e10; stress_tensor = true; biharm_stress = true; '// &
                                                 'bound_thin_layer = true'))])
   end subroutine test_viscosity

   subroutine test_drag(error)
      type(error_type), allocatable, intent(out) :: error
      call check_all(error, [ &
                     case_t(extra=toml(DRAG)), &
                     case_t(extra=toml(DRAG//'channel_drag = true')), &
                     case_t(extra=toml(DRAG//'[ocean.vdiff]; implicit_stress = true; implicit_drag = true')), &
                     case_t(extra=toml('[ocean.porous]; enable = true')), &
                     case_t(bt=toml('use_cont_type = true; wave_drag = true; wave_drag_form = "roughness_proxy"'), &
                            extra=toml(DRAG))])
   end subroutine test_drag

   subroutine test_window(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: WINDOW = '[ocean.vmix]; dt_therm_ratio = 2; dt_tracer_advect_ratio = 2; '
      call check_all(error, [ &
                     case_t(extra=toml(WINDOW)), &
                     case_t(extra=toml(WINDOW//'tracer_advection_scheme = "ppm_h3"')), &
                     case_t(extra=toml(WINDOW//'tracer_recon = "weno5"')), &
                     case_t(channel=.true., extra=toml(WINDOW//GM)), &
                     case_t(extra=toml('[ocean.continuity]; ppm_limit_pos = true; vol_cfl = true; '// &
                                       'positive_definite = true'))])
   end subroutine test_window

   subroutine test_eddies(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: EPBL = '[ocean.vmix]; use_kpp = false; interior_closure = "none"; '// &
                                     '[ocean.epbl]; enable = true; '
      call check_all(error, [ &
                     case_t(extra=toml(GM//'use_fgnv = true; [ocean.wavespeed]; enable = true')), &
                     case_t(extra=toml(GM//REDI//'[ocean.hdiff]; kappa_h = 200.0')), &
                     case_t(extra=toml(GM//'[ocean.wavespeed]; enable = true; [ocean.varmix]; enable = true; '// &
                                       'use_visbeck = true; khth_slope_cff = 0.05; khth_max = 900.0; '// &
                                       'visbeck_l_scale = 3.0e4')), &
                     case_t(extra=toml(GM//'[ocean.meke]; enable = true; gmcoeff = 1.0; khth_fac = 1.0; '// &
                                       'damping = 1.0e-7; advection_factor = 1.0')), &
                     case_t(extra=toml(EPBL//'[ocean.foxkemper]; enable = true')), &
                     case_t(extra=toml(EPBL//'[ocean.foxkemper]; enable = true; use_bodner = true; cr = 0.1'))])
   end subroutine test_eddies

   subroutine test_mixing(error)
      !! KPP over PP81 is the default closure, so every other case already runs it.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: NO_KPP = '[ocean.vmix]; use_kpp = false; interior_closure = "none"; '
      call check_all(error, [ &
                     case_t(extra=toml(NO_KPP//DRAG//'[ocean.epbl]; enable = true; use_lt = true; '// &
                                       'lt_scheme = "additive"; [ocean.kappa_shear]; enable = true')), &
                     case_t(extra=toml(NO_KPP//'[ocean.kappa_shear]; enable = true; at_vertex = true')), &
                     case_t(extra=toml('[ocean.vmix]; kd_smooth_iterations = 2')), &
                     case_t(extra=toml(DRAG//'[ocean.bbl_mixing]; enable = true; [ocean.conv]; enable = true')), &
                     case_t(extra=toml('[ocean.tidal_mixing]; enable = true; e_uniform = 0.001; [ocean.ddiff]; '// &
                                       'enable = true; [ocean.geothermal]; enable = true; q_geo = 0.1'))])
   end subroutine test_mixing

   subroutine test_vcoord(error)
      type(error_type), allocatable, intent(out) :: error
      call check_all(error, [ &
                     case_t(extra=toml('[vcoord]; vcoord_type = "zstar"')), &
                     case_t(extra=toml('[vcoord]; vcoord_type = "zstar"; zfixed_closed_faces = true')), &
                     case_t(extra=toml('[vcoord]; vcoord_type = "rho"')), &
                     case_t(extra=toml('[vcoord]; vcoord_type = "hycom"')), &
                     case_t(extra=toml('[vcoord]; vcoord_type = "lagrangian"'))])
   end subroutine test_vcoord

   subroutine test_combined(error)
      !! Much of a global set-up at once, under the two newest steppers.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: ALL = GM//REDI//DRAG//'[ocean.coriolis]; form = "sadourny_energy"; '// &
                                     '[ocean.pgf]; form = "fv_mom6"; [ocean.eos]; eos = "wright"; '// &
                                     '[vcoord]; vcoord_type = "zstar"; '// &
                                     '[ocean.hvisc]; nu_h = 200.0; lateral_closure = "smagorinsky"'
      call check_all(error, [ &
                     case_t(scheme="rk3", extra=toml(ALL)), &
                     case_t(scheme="ab3", bt=toml("alternate_direction = true"), extra=toml(ALL))])
   end subroutine test_combined

   pure function toml(rows) result(txt)
      !! `a; b; c` as lines of input.
      character(len=*), intent(in) :: rows
      character(len=LEN_TOML) :: txt
      integer :: i
      txt = rows//NL
      do i = 1, len(txt)
         if (txt(i:i) == ";") txt(i:i) = NL
      end do
   end function toml

   subroutine check_all(error, cases)
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: cases(:)
      integer :: i
      do i = 1, size(cases)
         call check_rotation(error, cases(i))
         if (.not. allocated(error)) cycle
         error%message = error%message//" ["//trim(cases(i)%scheme)//" "//one_line(trim(cases(i)%bt)//trim(cases(i)%extra))//"]"
         return
      end do
   end subroutine check_all

   pure function one_line(txt) result(r)
      character(len=*), intent(in) :: txt
      character(len=len(txt)) :: r
      integer :: i
      r = txt
      do i = 1, len(r)
         if (r(i:i) == NL) r(i:i) = ";"
      end do
   end function one_line

   subroutine check_rotation(error, c)
      !! Run the case `c` in both orientations and compare every step.
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: c
      type(snap_t), allocatable :: ref(:), rot(:)
      logical :: ok, trace
      integer :: n, m, nbad
      character(len=8) :: env
      character(len=200) :: msg

      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call get_environment_variable("RDB_ROTATE_TRACE", env)
      trace = trim(env) == "1"

      allocate (ref(0:N_STEPS), rot(0:N_STEPS))
      call run_case(c, .false., ref, ok)
      call check(error, ok, "the case did not run")
      if (allocated(error)) return
      call run_case(c, .true., rot, ok)
      call check(error, ok, "the turned case did not run")
      if (allocated(error)) return
      call check(error, maxval(abs(ref(N_STEPS)%f(2)%a - ref(0)%f(2)%a)) > 1.0e-4_wp, &
                 "the flow did not change: the case tests nothing")
      if (allocated(error)) return

      do n = 0, N_STEPS
         nbad = 0
         do m = 1, ref(n)%n
            if (any(ref(n)%f(m)%a /= rot(n)%f(m)%a)) then
               nbad = nbad + 1
               if (nbad == 1) write (msg, '(a,i0,2a,es9.2)') "step ", n, ": ", trim(ref(n)%f(m)%tag), &
                  maxval(abs(ref(n)%f(m)%a - rot(n)%f(m)%a))
               if (trace) write (*, '(a,i0,1x,a,1x,a16,i6,2es10.2,3i4)') "ROT ", n, trim(c%scheme), ref(n)%f(m)%tag, &
                  count(ref(n)%f(m)%a /= rot(n)%f(m)%a), maxval(abs(ref(n)%f(m)%a - rot(n)%f(m)%a)), &
                  maxval(abs(ref(n)%f(m)%a)), maxloc(abs(ref(n)%f(m)%a - rot(n)%f(m)%a))
            end if
         end do
         if (nbad > 0) then
            call test_failed(error, "the turned run differs, first at "//trim(msg))
            return
         end if
      end do
   end subroutine check_rotation

   function case_toml(c, turned) result(txt)
      !! The input. Everything that has a direction is turned here or staged by `stage_case`.
      type(case_t), intent(in) :: c
      logical, intent(in) :: turned
      character(len=:), allocatable :: txt
      character(len=8) :: cx, cy
      character(len=:), allocatable :: wx, wy, bc
      write (cx, '(i0)') merge(NY, NX, turned)
      write (cy, '(i0)') merge(NX, NY, turned)
      ! The wind (0.1, 0.04) turned is (-0.04, 0.1).
      wx = "0.1"
      wy = "0.04"
      if (turned) then
         wx = "-0.04"
         wy = "0.1"
      end if
      bc = ""
      if (c%channel .and. .not. turned) bc = "[ocean.bc]"//NL//'west = "periodic"'//NL//'east = "periodic"'//NL
      if (c%channel .and. turned) bc = "[ocean.bc]"//NL//'south = "periodic"'//NL//'north = "periodic"'//NL
      txt = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[time]"//NL//"t_end = 864000.0"//NL//"dt_fixed = 600.0"//NL// &
            "[grid]"//NL//"nx = "//trim(cx)//NL//"ny = "//trim(cy)//NL//"nghost = "//achar(48 + c%nghost)//NL// &
            "dx = 10000.0"//NL//"dy = 10000.0"//NL// &
            "[ocean.grid]"//NL//'coriolis_scheme = "planetary"'//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 5"//NL// &
            "[physics]"//NL//"wind_stress_x = "//wx//NL//"wind_stress_y = "//wy//NL// &
            "[ocean.topo]"//NL//"max_depth = 1000.0"//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL//'split_scheme = "'//trim(c%scheme)//'"'//NL// &
            'first_direction = "'//merge("y", "x", turned .and. c%turn_sweeps)//'"'//NL//trim(c%bt)// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[output]"//NL//"output_to_file = false"//NL//bc//trim(c%extra)
   end function case_toml

   subroutine stage_case(engine, turned, uniform, at_rest)
      !! Stage the grid, the bathymetry and the initial state. The turned arrays are copies of the
      !! original ones, never recomputed, so they hold the same bits.
      type(ocean_engine_t), intent(inout) :: engine
      logical, intent(in) :: turned, uniform, at_rest
      real(wp), parameter :: DEG = 3.14159265358979323846_wp/180.0_wp, R_EARTH = 6.371e6_wp
      real(wp), parameter :: LAT0 = -62.0_wp, DLON = 0.1_wp, DLAT = 0.05_wp
         !! Supergrid spacing: a lon-lat sector, so lengths and f vary along one axis.
      real(wp) :: x(2*NX + 1, 2*NY + 1), y(2*NX + 1, 2*NY + 1)
      real(wp) :: sdx(2*NX, 2*NY + 1), sdy(2*NX + 1, 2*NY), sarea(2*NX, 2*NY)
      real(wp) :: b(NX, NY), u(NX + 1, NY, NZ), v(NX, NY + 1, NZ), t(NX, NY, NZ), s(NX, NY, NZ)
      real(wp) :: xi, yj, bowl
      integer :: i, j, k

      do j = 1, 2*NY + 1
         do i = 1, 2*NX + 1
            x(i, j) = DLON*real(i - 1, wp)
            y(i, j) = LAT0 + DLAT*real(j - 1, wp)
         end do
      end do
      do j = 1, 2*NY + 1
         sdx(:, j) = R_EARTH*DEG*DLON*cos(DEG*y(1, j))
      end do
      sdy = R_EARTH*DEG*DLAT
      if (uniform) then
         sdx = sdy(1, 1)
         y = LAT0
      end if
      do j = 1, 2*NY
         sarea(:, j) = 0.5_wp*(sdx(1, j) + sdx(1, j + 1))*sdy(1, j)
      end do

      ! Smooth fields with no symmetry of their own: a bump off the centre, land in one corner.
      do j = 1, NY
         do i = 1, NX
            xi = real(i, wp)/real(NX, wp)
            yj = real(j, wp)/real(NY, wp)
            bowl = exp(-((xi - 0.37_wp)/0.18_wp)**2 - ((yj - 0.61_wp)/0.23_wp)**2)
            b(i, j) = 900.0_wp - 520.0_wp*bowl - 130.0_wp*xi*yj
            if (i + 2*j <= 9) b(i, j) = 0.0_wp
            do k = 1, NZ
               t(i, j, k) = 2.0_wp + 2.3_wp*real(k, wp) + 0.9_wp*sin(5.1_wp*xi + 0.7_wp*real(k, wp))*cos(3.7_wp*yj)
               s(i, j, k) = 35.0_wp - 0.1_wp*real(k, wp) + 0.07_wp*cos(4.3_wp*xi - 2.9_wp*yj)
            end do
         end do
      end do
      do k = 1, NZ
         do j = 1, NY
            do i = 1, NX + 1
               u(i, j, k) = 0.11_wp*sin(0.41_wp*real(i, wp) + 0.23_wp*real(j, wp) + 0.3_wp*real(k, wp))
            end do
         end do
         do j = 1, NY + 1
            do i = 1, NX
               v(i, j, k) = 0.09_wp*cos(0.33_wp*real(i, wp) - 0.52_wp*real(j, wp) + 0.2_wp*real(k, wp))
            end do
         end do
      end do

      if (at_rest) then
         u = 0.0_wp
         v = 0.0_wp
      end if

      allocate (engine%staged_tracers(2))
      engine%staged_tracers(1)%name = "temperature"
      engine%staged_tracers(2)%name = "salinity"
      engine%staged_bathymetry_convention = BATHY_CONVENTION_DEPTH_POSITIVE_DOWN
      if (turned) then
         engine%staged_metrics_x = turn_2d(x)
         engine%staged_metrics_y = turn_2d(y)
         engine%staged_metrics_dx = turn_2d(sdy)
         engine%staged_metrics_dy = turn_2d(sdx)
         engine%staged_metrics_area = turn_2d(sarea)
         engine%staged_bathymetry = turn_2d(b)
         engine%staged_u = -turn_3d(v)
         engine%staged_v = turn_3d(u)
         engine%staged_tracers(1)%conc = turn_3d(t)
         engine%staged_tracers(2)%conc = turn_3d(s)
      else
         engine%staged_metrics_x = x
         engine%staged_metrics_y = y
         engine%staged_metrics_dx = sdx
         engine%staged_metrics_dy = sdy
         engine%staged_metrics_area = sarea
         engine%staged_bathymetry = b
         engine%staged_u = u
         engine%staged_v = v
         engine%staged_tracers(1)%conc = t
         engine%staged_tracers(2)%conc = s
      end if
   end subroutine stage_case

   pure function turn_2d(a) result(r)
      !! `a` turned a quarter turn anticlockwise: `r(size(a, 2) + 1 - j, i) = a(i, j)`.
      real(wp), intent(in) :: a(:, :)
      real(wp) :: r(size(a, 2), size(a, 1))
      integer :: i, j
      do j = 1, size(a, 2)
         do i = 1, size(a, 1)
            r(size(a, 2) + 1 - j, i) = a(i, j)
         end do
      end do
   end function turn_2d

   pure function turn_3d(a) result(r)
      real(wp), intent(in) :: a(:, :, :)
      real(wp) :: r(size(a, 2), size(a, 1), size(a, 3))
      integer :: k
      do k = 1, size(a, 3)
         r(:, :, k) = turn_2d(a(:, :, k))
      end do
   end function turn_3d

   pure function turn_back(a) result(r)
      !! Inverse of `turn_3d`.
      real(wp), intent(in) :: a(:, :, :)
      real(wp) :: r(size(a, 2), size(a, 1), size(a, 3))
      integer :: i, j
      do j = 1, size(a, 1)
         do i = 1, size(a, 2)
            r(i, j, :) = a(size(a, 1) + 1 - j, i, :)
         end do
      end do
   end function turn_back

   subroutine run_case(c, turned, snap, ok)
      type(case_t), intent(in) :: c
      logical, intent(in) :: turned
      type(snap_t), intent(inout) :: snap(0:)
      logical, intent(out) :: ok
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t
      integer :: ierr, n

      ok = .false.
      call read_config_from_toml_string(case_toml(c, turned), cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call stage_case(engine, turned, c%uniform, c%at_rest)
      call engine_setup(engine, cfg, ierr, compute_rank=0, compute_size=1)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      t = 0.0_wp
      call take_snap(engine, turned, snap(0))
      do n = 1, N_STEPS
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT
         call take_snap(engine, turned, snap(n))
      end do
      ok = ierr == OCEAN_STATUS_OK
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine run_case

   subroutine take_snap(engine, turned, s)
      type(ocean_engine_t), intent(inout), target :: engine
      logical, intent(in) :: turned
      type(snap_t), intent(inout) :: s
      integer :: ng, it, nxl, nyl

      ng = engine%grid%nghost
      nxl = engine%grid%nx_phys
      nyl = engine%grid%ny_phys
      s%n = 0
      associate (ms => engine%state%multilayer, bt => engine%state%dyn%bt_work)
         !$acc update self(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer)
         call put_vec3("vel", ms%u_face_x_layer, ms%v_face_y_layer)
         call put3("h", ms%h_layer)
         do it = 1, size(ms%tracers)
            !$acc update self(ms%tracers(it)%c)
            call put3(ms%tracers(it)%name, ms%tracers(it)%c)
         end do
         !$acc update self(bt%bt_eta_end, bt%bt_ubt_end, bt%bt_vbt_end, bt%bt_uhbt, bt%bt_vhbt)
         call put2("bt_eta_end", bt%bt_eta_end)
         call put_vec2("bt_end", bt%bt_ubt_end, bt%bt_vbt_end)
         call put_vec2("bt_transport", bt%bt_uhbt, bt%bt_vhbt)
         call put2("bt_H_ref", bt%bt_H_ref)
         call put_vec2("bt_rem", bt%bt_rem_u, bt%bt_rem_v, sgn=1.0_wp)
         call put_vec2("F_bt", bt%F_bt_u, bt%F_bt_v)
         call put_vec2("F_bt_fast", bt%F_bt_u_fast, bt%F_bt_v_fast)
         call put_vec2("cor_ref", bt%cor_ref_u, bt%cor_ref_v)
         call put_vec3("F_slow", bt%F_slow_u, bt%F_slow_v)
         call put_vec3("pgf", engine%state%pressure_force%dpdx_face%data, engine%state%pressure_force%dpdy_face%data)
         call put_vec3("coradv", engine%state%coriolis_adv%pv_flux_x%data, engine%state%coriolis_adv%pv_flux_y%data)
         call put_vec3("hvisc", engine%state%hvisc%du_visc%data, engine%state%hvisc%dv_visc%data)
         call put3("f", spread(engine%state%coriolis_adv%f_corner, 3, 1))
         call put2("iareaT", engine%state%metrics%iareaT)
         call put2("iareaBu", engine%state%metrics%iareaBu)
      end associate
   contains
      subroutine put(tag, a)
         character(len=*), intent(in) :: tag
         real(wp), intent(in) :: a(:, :, :)
         s%n = s%n + 1
         if (s%n > MAXF) error stop "test_ocean_rotation: raise MAXF"
         s%f(s%n)%tag = tag
         if (turned) then
            s%f(s%n)%a = turn_back(a)
         else
            s%f(s%n)%a = a
         end if
      end subroutine put

      subroutine put3(tag, a)
         !! A scalar at cell centres or corners.
         character(len=*), intent(in) :: tag
         real(wp), intent(in) :: a(:, :, :)
         integer :: ex
         ex = size(a, 1) - (nxl + 2*ng)
         if (size(a, 1) < nxl) return
         call put(tag, a(ng + 1:ng + nxl + ex, ng + 1:ng + nyl + ex, :))
      end subroutine put3

      subroutine put2(tag, a)
         character(len=*), intent(in) :: tag
         real(wp), intent(in) :: a(:, :)
         call put3(tag, reshape(a, [size(a, 1), size(a, 2), 1]))
      end subroutine put2

      subroutine put_vec3(tag, u, v, sgn)
         !! A vector at the faces: turned, `(u', v') = (-v, u)`. A face scalar passes `sgn = 1`.
         character(len=*), intent(in) :: tag
         real(wp), intent(in) :: u(:, :, :), v(:, :, :)
         real(wp), intent(in), optional :: sgn
         real(wp) :: sg
         sg = -1.0_wp
         if (present(sgn)) sg = sgn
         if (size(u, 1) < nxl) return
         if (turned) then
            call put(tag//"_u", v(ng + 1:ng + nxl, ng + 1:ng + nyl + 1, :))
            call put(tag//"_v", sg*u(ng + 1:ng + nxl + 1, ng + 1:ng + nyl, :))
         else
            call put(tag//"_u", u(ng + 1:ng + nxl + 1, ng + 1:ng + nyl, :))
            call put(tag//"_v", v(ng + 1:ng + nxl, ng + 1:ng + nyl + 1, :))
         end if
      end subroutine put_vec3

      subroutine put_vec2(tag, u, v, sgn)
         character(len=*), intent(in) :: tag
         real(wp), intent(in) :: u(:, :), v(:, :)
         real(wp), intent(in), optional :: sgn
         call put_vec3(tag, reshape(u, [size(u, 1), size(u, 2), 1]), &
                       reshape(v, [size(v, 1), size(v, 2), 1]), sgn)
      end subroutine put_vec2
   end subroutine take_snap

end module test_ocean_rotation
