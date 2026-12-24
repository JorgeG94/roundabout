!! Landfast ice (`[ocean.ice_fast]`, `rdb_ice_fast`) through the production engine and the production EVP step.
!!
!! Cases:
!!   * `refusals`              every configure-time refusal names its cause, an accepted input has none.
!!   * `empty_mask_identity`   on with no iceberg above the threshold: every registry field has the bits of the run
!!                             with the option off; off allocates nothing.
!!   * `stopped_faces`         the stopped faces are exactly 0; after one subcycle all others have their old bits.
!!   * `known_stresses`        a still ocean under stopped ice gets `(1-a) tau_a`, a current `-a rho_w Cw |u_o| u_o`.
!!   * `force_balance`         the force on the solid earth is the sum of the outside forces on all the ice.
!!   * `bad_files`             an iceberg file of another grid size or with a fill value is refused at setup.
!!   * `no_leak_*`             a stopped cell beside moving ice keeps its volume; the plain corner mask leaks.
!!   * `tensile_length`        a sheet pulled off a stopped column holds up to the length its tensile strength gives.
!!   * `arch`                  ice held by two islands stands a wind that grows with `Ktens`, shrinks with `e`.
!!   * `holding_force`         ice holds below the holding force and breaks out above it, along x and along y.
!!   * `resolution_channel`    one iceberg list on four grids: the holding force gives one drift, the mask does not.
!!   * `observed_map`          a map that changes in time flags and releases cells; the icebergs are ignored.
!!   * `map_values`            bad values are counted on wet cells; a file of one record needs the static mode.
!!   * `indicator`             day rule, window and polynya production on synthetic days; a history of a longer window.
!!   * `indicator_engine`      the open-day means after engine steps equal means formed by hand.
!!   * `diagnostics`           every `fast_*` history fill against the slot arrays, and the total force.
!!   * `restart_*`             a checkpoint inside a day resumes bit for bit, with every way to hold the ice.
module test_ice_fast
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use netcdf, only: nf90_create, nf90_def_dim, nf90_def_var, nf90_enddef, nf90_put_var, nf90_close, nf90_clobber, &
                     nf90_double, nf90_noerr
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string
   use rdb_grid, only: hgrid_t
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_state, only: ocean_state_restart_write, ocean_state_build_restart_registry
   use rdb_ocean_restart, only: restart_registry_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ice_config, only: ice_config_check, ICE_CONFIG_MSG_LEN, ICE_CONFIG_MAX_MSGS
   use rdb_ice_cice_hooks, only: ice_cice_post_enter
   use rdb_ice_dyn_c, only: ice_dyn_c_step, ice_dyn_c_cat_t
   use rdb_ocean_diag_ice_fast, only: fast_fill, FD_IND, FD_HOLD, FD_HI, FD_MAP, FD_OPEN, FD_TAUX, FD_TAUY, FD_PROD
   use rdb_ice_fast, only: fast_flag_map_impl
   use rdb_ice_fast_ind, only: ice_fast_ind_t, ice_fast_ind_step, fast_count_days
   implicit none
   private

   public :: collect_ice_fast_tests

   character(len=1), parameter :: NL = new_line("a")
   character(len=*), parameter :: F_BERG = "test_ice_fast_berg.nc", F_MAP = "test_ice_fast_map.nc"
   character(len=*), parameter :: F_RST = "test_ice_fast_rt.nc"
   real(wp), parameter :: DT = 600.0_wp
   logical :: comm_inited = .false.

   type :: field_t
      character(len=64) :: tag = ""
      real(wp), allocatable :: a(:, :, :)
   end type field_t

   type :: case_t
      !! One input: a flat ocean with uniform ice under a uniform wind.
      integer :: nx = 24, ny = 16
      real(wp) :: dx = 20000.0_wp
      logical :: px = .false., py = .false.
         !! Periodic in x, in y (walls otherwise).
      real(wp) :: conc = 0.9_wp, taux = 0.1_wp, tauy = 0.03_wp, f0 = 1.0e-4_wp
      real(wp) :: tw = -1.0_wp
         !! Water temperature [degC]; the freezing point is near -1.85.
      integer :: ndte = 40
      character(len=8) :: advection = "remap"
      character(len=:), allocatable :: dyn, fast
         !! Extra lines of `[ocean.ice_dyn]`; the lines of `[ocean.ice_fast]`.
   end type case_t

contains

   subroutine collect_ice_fast_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("refusals", test_refusals), &
                  new_unittest("empty_mask_identity", test_identity), &
                  new_unittest("stopped_faces", test_stopped_faces), &
                  new_unittest("known_stresses", test_stresses), &
                  new_unittest("force_balance", test_balance), &
                  new_unittest("bad_files", test_bad_files), &
                  new_unittest("no_leak_remap", test_no_leak_remap), &
                  new_unittest("no_leak_upwind", test_no_leak_upwind), &
                  new_unittest("tensile_length", test_tensile), &
                  new_unittest("arch", test_arch), &
                  new_unittest("holding_force", test_force), &
                  new_unittest("resolution_channel", test_resolution), &
                  new_unittest("observed_map", test_map), &
                  new_unittest("map_values", test_map_values), &
                  new_unittest("indicator", test_indicator), &
                  new_unittest("indicator_engine", test_indicator_engine), &
                  new_unittest("diagnostics", test_diagnostics), &
                  new_unittest("restart_mask", test_restart_mask), &
                  new_unittest("restart_map", test_restart_map), &
                  new_unittest("restart_force", test_restart_force) &
                  ]
   end subroutine collect_ice_fast_tests

   ! ------------------------------------------------------------------
   ! inputs and plumbing
   ! ------------------------------------------------------------------

   function num(x) result(s)
      real(wp), intent(in) :: x
      character(len=:), allocatable :: s
      character(len=32) :: b
      write (b, "(es24.16)") x
      s = trim(adjustl(b))
   end function num

   function inum(k) result(s)
      integer, intent(in) :: k
      character(len=:), allocatable :: s
      character(len=16) :: b
      write (b, "(i0)") k
      s = trim(b)
   end function inum

   function edge(periodic) result(s)
      logical, intent(in) :: periodic
      character(len=:), allocatable :: s
      s = '"wall"'
      if (periodic) s = '"periodic"'
   end function edge

   function nml_of(c) result(nml)
      type(case_t), intent(in) :: c
      character(len=:), allocatable :: nml

      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[time]"//NL//"t_end = 864000.0"//NL//"dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 3"//NL// &
            "[tracer]"//NL//"initial_temperature = "//num(c%tw)//NL//"initial_salinity = 34.0"//NL// &
            "T_init_surface = "//num(c%tw)//NL//"T_init_bottom = "//num(c%tw)//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[grid]"//NL//"nx = "//inum(c%nx)//NL//"ny = "//inum(c%ny)//NL//"nghost = 3"//NL// &
            "dx = "//num(c%dx)//NL//"dy = "//num(c%dx)//NL// &
            "[physics]"//NL//"coriolis_f = "//num(c%f0)//NL// &
            "wind_stress_x = "//num(c%taux)//NL//"wind_stress_y = "//num(c%tauy)//NL// &
            "[vcoord]"//NL//'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = 100.0"//NL// &
            "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL//"enable_components = true"//NL// &
            "[ocean.vmix]"//NL//"dt_therm_ratio = 2"//NL// &
            "[ocean.ice]"//NL//"enable = true"//NL//'scheme = "cice"'//NL//"ncat = 5"//NL//"nilyr = 4"//NL// &
            "hfreeze = 10.0"//NL//"dynamics = true"//NL//"transport = true"//NL// &
            "[ocean.ice_thermo]"//NL//"update_ocn_f = true"//NL// &
            "[ocean.ice_ridge]"//NL//"kstrength = 0"//NL// &
            "[ocean.ice_dyn]"//NL//'advection = "'//trim(c%advection)//'"'//NL//"ndte = "//inum(c%ndte)//NL
      if (allocated(c%dyn)) nml = nml//c%dyn
      nml = nml//"[ocean.ice_ic]"//NL//'conc_config = "uniform"'//NL//"h_ice = 1.0"//NL// &
            "conc = "//num(c%conc)//NL//"h_snow = 0.0"//NL//"t_ice = -8.0"//NL// &
            "[ocean.ice_atm]"//NL//"uni_tas = 255.0"//NL//"uni_rlds = 180.0"//NL//"uni_uas = 12.0"//NL// &
            "uni_vas = 3.0"//NL// &
            "[ocean.bc]"//NL//"west = "//edge(c%px)//NL//"east = "//edge(c%px)//NL// &
            "south = "//edge(c%py)//NL//"north = "//edge(c%py)//NL// &
            "[output]"//NL//"output_to_file = false"//NL
      if (allocated(c%fast)) nml = nml//"[ocean.ice_fast]"//NL//c%fast
   end function nml_of

   subroutine write_file(name, var, times, f)
      !! `var(x, y, time)` with a time coordinate variable, the shared reader's file contract.
      character(len=*), intent(in) :: name, var
      real(wp), intent(in) :: times(:), f(:, :, :)
      integer :: nc, dx, dy, dt_, vt, vf, e

      e = nf90_create(name, nf90_clobber, nc)
      if (e /= nf90_noerr) error stop "test_ice_fast: cannot create the input file"
      e = nf90_def_dim(nc, "x", size(f, 1), dx)
      e = nf90_def_dim(nc, "y", size(f, 2), dy)
      e = nf90_def_dim(nc, "time", size(f, 3), dt_)
      e = nf90_def_var(nc, "time", nf90_double, [dt_], vt)
      e = nf90_def_var(nc, var, nf90_double, [dx, dy, dt_], vf)
      e = nf90_enddef(nc)
      e = nf90_put_var(nc, vt, times)
      e = nf90_put_var(nc, vf, f)
      if (e /= nf90_noerr) error stop "test_ice_fast: cannot write the input file"
      e = nf90_close(nc)
   end subroutine write_file

   subroutine write_berg_patch(c, i0, i1, j0, j1, blocked)
      !! Icebergs that block the fraction `blocked` of each cell of a patch (`lambda = blocked/dx`).
      type(case_t), intent(in) :: c
      integer, intent(in) :: i0, i1, j0, j1
      real(wp), intent(in) :: blocked
      real(wp), allocatable :: f(:, :, :)

      allocate (f(c%nx, c%ny, 1), source=0.0_wp)
      f(i0:i1, j0:j1, 1) = blocked/c%dx
      call write_file(F_BERG, "berg_lambda", [0.0_wp], f)
   end subroutine write_berg_patch

   subroutine make_engine(engine, cfg, nml, ok, restart_file, t0)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      character(len=*), intent(in) :: nml
      logical, intent(out) :: ok
      character(len=*), intent(in), optional :: restart_file
      real(wp), intent(out), optional :: t0
      integer :: ierr, step0

      ok = .false.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      if (present(restart_file)) then
         call engine_setup(engine, cfg, ierr, restart_file=restart_file, t_restart=t0, step_restart=step0)
      else
         call engine_setup(engine, cfg, ierr)
      end if
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      ok = .true.
   end subroutine make_engine

   subroutine finish_engine(engine)
      type(ocean_engine_t), intent(inout) :: engine
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine finish_engine

   subroutine advance(engine, cfg, t, nsteps, ok)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      real(wp), intent(inout) :: t
      integer, intent(in) :: nsteps
      logical, intent(out) :: ok
      integer :: n, ierr

      ok = .false.
      do n = 1, nsteps
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + DT
      end do
      ok = .true.
   end subroutine advance

   subroutine take_snapshot(engine, snap)
      !! Every restart-registry field, pulled from the device.
      type(ocean_engine_t), intent(inout), target :: engine
      type(field_t), allocatable, intent(out) :: snap(:)
      type(restart_registry_t) :: reg
      integer :: e

      call ocean_state_build_restart_registry(engine%state, engine%grid, reg)
      allocate (snap(reg%n))
      do e = 1, reg%n
         associate (en => reg%entries(e))
            if (en%device_mapped .and. en%rank == 2) then
               !$omp target update from(en%p2)
            else if (en%device_mapped .and. en%rank == 3) then
               !$omp target update from(en%p3)
            end if
            snap(e)%tag = en%tag
            select case (en%rank)
            case (0)
               snap(e)%a = reshape([en%p0], [1, 1, 1])
            case (2)
               snap(e)%a = reshape(en%p2, [size(en%p2, 1), size(en%p2, 2), 1])
            case default
               snap(e)%a = en%p3
            end select
         end associate
      end do
   end subroutine take_snapshot

   subroutine compare(error, a, b, when)
      !! Bitwise equality of two snapshots with the same tags.
      type(error_type), allocatable, intent(out) :: error
      type(field_t), intent(in) :: a(:), b(:)
      character(len=*), intent(in) :: when
      integer :: e, i, j, k
      logical :: same

      call check(error, size(a) == size(b), "registry sizes differ "//when)
      if (allocated(error)) return
      do e = 1, size(a)
         call check(error, a(e)%tag == b(e)%tag .and. all(shape(a(e)%a) == shape(b(e)%a)), "registry order "//when)
         if (allocated(error)) return
         same = .true.
         do k = 1, size(a(e)%a, 3)
            do j = 1, size(a(e)%a, 2)
               do i = 1, size(a(e)%a, 1)
                  if (transfer(a(e)%a(i, j, k), 0_int64) /= transfer(b(e)%a(i, j, k), 0_int64)) same = .false.
               end do
            end do
         end do
         call check(error, same, trim(a(e)%tag)//" differs "//when)
         if (allocated(error)) return
      end do
   end subroutine compare

   subroutine clear_ice(engine, i0, i1)
      !! Open water in the columns `i0:i1` (owned index), every row and its ghosts; aggregates and masks rebuilt.
      type(ocean_engine_t), intent(inout), target :: engine
      integer, intent(in) :: i0, i1
      integer :: ng

      ng = engine%grid%nghost
      associate (c => engine%state%ice%cice)
         c%aicen(ng + i0:ng + i1, :, :) = 0.0_wp
         c%vicen(ng + i0:ng + i1, :, :) = 0.0_wp
         c%vsnon(ng + i0:ng + i1, :, :) = 0.0_wp
         !$omp target update to(c%aicen, c%vicen, c%vsnon)
      end associate
      call ice_cice_post_enter(engine%state, engine%grid)
   end subroutine clear_ice

   subroutine solve_ice(engine, nsteps, taux, tauy, uocn)
      !! `nsteps` of the ice dynamics alone (production `ice_dyn_c_step`) over a frozen ocean, with the wind stress
      !! `(taux, tauy)` per cell area on the ice; `uocn` sets a uniform x current in the surface layer first.
      type(ocean_engine_t), intent(inout), target :: engine
      integer, intent(in) :: nsteps
      real(wp), intent(in) :: taux, tauy
      real(wp), intent(in), optional :: uocn
      type(ice_dyn_c_cat_t) :: cat
      integer :: n

      associate (s => engine%state)
         s%ice%dync%strairxE = taux
         s%ice%dync%strairyN = tauy
         !$omp target update from(s%ice%cice%aice)
         s%ice%cice%aice_init = s%ice%cice%aice
         !$omp target update to(s%ice%dync%strairxE, s%ice%dync%strairyN, s%ice%cice%aice_init)
         if (present(uocn)) then
            s%multilayer%u_face_x_layer = uocn
            !$omp target update to(s%multilayer%u_face_x_layer)
         end if
         cat%ncat = s%ice%cice%ncat
         cat%wind_on_faces = .true.
         cat%aice_init => s%ice%cice%aice_init
         cat%aicen => s%ice%cice%aicen
         cat%vicen => s%ice%cice%vicen
         do n = 1, nsteps
            call ice_dyn_c_step(engine%grid, s%metrics, s%coriolis_adv%f_corner, s%barotropic%b, s%ice_cgrid, s%ice, &
                                s%multilayer, s%bc, DT, cat=cat, fast=s%icec%fast)
         end do
         !$omp target update from(s%ice%u_ice, s%ice%v_ice, s%ice%dync%w%strocnxE, s%ice%dync%w%aiE)
         if (s%icec%fast%is_init) then
            !$omp target update from(s%icec%fast%groundE, s%icec%fast%groundN, s%icec%fast%fast_T)
         end if
      end associate
   end subroutine solve_ice

   function cell_speed(engine, i, j) result(s)
      !! Ice speed at the owned cell `(i, j)`, the RMS of the opposite faces.
      type(ocean_engine_t), intent(in) :: engine
      integer, intent(in) :: i, j
      real(wp) :: s
      integer :: ig, jg

      ig = i + engine%grid%nghost
      jg = j + engine%grid%nghost
      associate (u => engine%state%ice%u_ice, v => engine%state%ice%v_ice)
         s = sqrt(0.5_wp*(u(ig, jg)**2 + u(ig + 1, jg)**2 + v(ig, jg)**2 + v(ig, jg + 1)**2))
      end associate
   end function cell_speed

   ! ------------------------------------------------------------------
   ! configuration
   ! ------------------------------------------------------------------

   subroutine expect_refusal(error, c, needle)
      !! The input `c` is refused with a message that holds `needle` (`""`: accepted, no message on the group).
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: needle
      type(config_t) :: cfg
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      integer :: n, k, ierr
      logical :: found

      call read_config_from_toml_string(nml_of(c), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "parse: "//c%fast)
      if (allocated(error)) return
      call ice_config_check(cfg, msgs, n)
      found = .false.
      do k = 1, n
         if (len(needle) == 0 .and. index(msgs(k), "[ocean.ice_fast]") > 0) found = .true.
         if (len(needle) > 0 .and. index(msgs(k), needle) > 0) found = .true.
      end do
      if (len(needle) == 0) then
         call check(error,.not. found, "accepted input refused: "//c%fast)
      else
         call check(error, found, "not refused ("//needle//"): "//c%fast)
      end if
   end subroutine expect_refusal

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: ON = "enable = true"//NL, BERG = 'berg_file = "b.nc"'//NL
      character(len=*), parameter :: MAPF = 'map_file = "m.nc"'//NL, IND = "indicator = true"//NL
      type(case_t) :: c
      type(config_t) :: cfg
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      integer :: k, n
      character(len=96) :: bad(16), why(16)

      bad(1) = ON
      why(1) = "needs berg_file or map_file"
      bad(2) = ON//BERG//"berg_block = 0.0"//NL
      why(2) = "berg_block must be"
      bad(3) = ON//BERG//"berg_block = 1.5"//NL
      why(3) = "berg_block must be"
      bad(4) = ON//BERG//'berg_method = "force"'//NL//"berg_k = 0.0"//NL
      why(4) = "berg_k and berg_u0"
      bad(5) = ON//BERG//'berg_method = "force"'//NL//"berg_u0 = 0.0"//NL
      why(5) = "berg_k and berg_u0"
      bad(6) = ON//MAPF//"map_threshold = 0.0"//NL
      why(6) = "map_threshold must be"
      bad(7) = ON//MAPF//'map_time_mode = "cyclic"'//NL
      why(7) = "needs map_cycle_period > 0"
      bad(8) = IND//"indicator_speed_max = 0.0"//NL
      why(8) = "indicator_speed_max"
      bad(9) = IND//"indicator_aice_min = 1.0"//NL
      why(9) = "indicator_aice_min"
      bad(10) = IND//"indicator_window = 25"//NL
      why(10) = "indicator_window"
      bad(11) = IND//"indicator_days = 12"//NL
      why(11) = "indicator_days"
      bad(12) = IND//"polynya_aice_max = 0.0"//NL
      why(12) = "polynya_aice_max"
      bad(13) = ON//BERG
      why(13) = ""
      bad(14) = ON//MAPF//IND
      why(14) = ""
      bad(15) = IND
      why(15) = ""
      bad(16) = ON//MAPF//'berg_method = "force"'//NL
      why(16) = "cannot act under map_file"
      do k = 1, size(bad)
         c%fast = trim(bad(k))
         call expect_refusal(error, c, trim(why(k)))
         if (allocated(error)) return
      end do
      ! the SIS2 ice, with either solver, cannot carry it
      cfg%ocean%ice%enable = .true.
      cfg%ocean%ice%dynamics = .true.
      cfg%ocean%ice_fast%enable = .true.
      cfg%ocean%ice_fast%indicator = .true.
      cfg%ocean%ice_fast%berg_file = "b.nc"
      call ice_config_check(cfg, msgs, n)
      call check(error, any(index(msgs(1:n), "enable=true needs [ocean.ice] scheme='cice'") > 0) .and. &
                 any(index(msgs(1:n), "indicator=true needs [ocean.ice] scheme='cice'") > 0), "SIS2 refused")
   end subroutine test_refusals

   ! ------------------------------------------------------------------
   ! mask
   ! ------------------------------------------------------------------

   subroutine test_identity(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg
      type(case_t) :: c
      type(field_t), allocatable :: sa(:), sb(:)
      real(wp) :: t
      logical :: ok

      call make_engine(ea, cfg, nml_of(c), ok)
      call check(error, ok, "setup, off")
      if (allocated(error)) return
      call check(error,.not. ea%state%icec%fast%is_init .and. ea%state%icec%fast%bytes() == 0_int64 .and. &
                 .not. ea%state%icec%fast_ind%is_init .and. ea%state%icec%fast_ind%bytes() == 0_int64, &
                 "off: nothing allocated")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(ea, cfg, t, 6, ok)
      call check(error, ok, "steps, off")
      if (allocated(error)) return
      call take_snapshot(ea, sa)
      call finish_engine(ea)

      call write_berg_patch(c, 5, 9, 5, 9, 0.2_wp)      ! below berg_block = 0.25
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL
      call make_engine(eb, cfg, nml_of(c), ok)
      call check(error, ok, "setup, on")
      if (allocated(error)) return
      call check(error, eb%state%icec%fast%is_init .and. eb%state%icec%fast%n_flagged == 0_int64, "no cell flagged")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(eb, cfg, t, 6, ok)
      call check(error, ok, "steps, on")
      if (allocated(error)) return
      call take_snapshot(eb, sb)
      call finish_engine(eb)
      call compare(error, sa, sb, "with an empty mask")
   end subroutine test_identity

   pure logical function flagged(i, j)
      !! The patch of the mask cases, owned index.
      integer, intent(in) :: i, j
      flagged = i >= 8 .and. i <= 11 .and. j >= 6 .and. j <= 9
   end function flagged

   subroutine test_stopped_faces(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg
      type(case_t) :: c
      integer :: i, j, ng, nheld, nwrong, nmoved, pass
      logical :: ok, he, hn

      c%px = .true.
      c%ndte = 1
      call write_berg_patch(c, 8, 11, 6, 9, 0.5_wp)
      do pass = 1, 2
         c%ndte = merge(1, 40, pass == 1)
         c%fast = "enable = false"//NL
         call make_engine(ea, cfg, nml_of(c), ok)
         call check(error, ok, "setup, off")
         if (allocated(error)) return
         call solve_ice(ea, merge(1, 5, pass == 1), 0.1_wp, 0.03_wp)
         c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL
         call make_engine(eb, cfg, nml_of(c), ok)
         call check(error, ok, "setup, on")
         if (allocated(error)) return
         call check(error, eb%state%icec%fast%n_flagged == 16_int64, "16 cells flagged")
         if (allocated(error)) return
         call solve_ice(eb, merge(1, 5, pass == 1), 0.1_wp, 0.03_wp)
         ng = ea%grid%nghost
         nheld = 0
         nwrong = 0
         nmoved = 0
         do j = 1, c%ny
            do i = 1, c%nx
               he = flagged(i, j) .or. flagged(i + 1, j)
               hn = flagged(i, j) .or. flagged(i, j + 1)
               associate (ua => ea%state%ice%u_ice(ng + i + 1, ng + j), ub => eb%state%ice%u_ice(ng + i + 1, ng + j), &
                          va => ea%state%ice%v_ice(ng + i, ng + j + 1), vb => eb%state%ice%v_ice(ng + i, ng + j + 1))
                  if (he) then
                     nheld = nheld + 1
                     if (ub /= 0.0_wp) nwrong = nwrong + 1
                  else
                     if (abs(ub) > 1.0e-6_wp) nmoved = nmoved + 1
                     if (pass == 1 .and. transfer(ua, 0_int64) /= transfer(ub, 0_int64)) nwrong = nwrong + 1
                  end if
                  if (hn) then
                     nheld = nheld + 1
                     if (vb /= 0.0_wp) nwrong = nwrong + 1
                  else
                     if (pass == 1 .and. transfer(va, 0_int64) /= transfer(vb, 0_int64)) nwrong = nwrong + 1
                  end if
               end associate
            end do
         end do
         call finish_engine(ea)
         call finish_engine(eb)
         call check(error, nheld == 40, "4x5 faces stopped in each direction")
         if (allocated(error)) return
         call check(error, nwrong, 0, "faces neither exactly 0 nor at their reference value")
         if (allocated(error)) return
         call check(error, nmoved > 300, "the ice around the patch moves")
         if (allocated(error)) return
      end do
   end subroutine test_stopped_faces

   subroutine test_stresses(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp) :: t, a, want, worst, rhow, cw
      integer :: i, j, ng
      logical :: ok
      real(wp), parameter :: UO = 0.2_wp

      c%nx = 8
      c%ny = 8
      c%px = .true.
      c%py = .true.
      c%conc = 0.8_wp
      c%tauy = 0.0_wp
      c%f0 = 0.0_wp
      call write_berg_patch(c, 1, 8, 1, 8, 0.5_wp)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      ng = e%grid%nghost
      t = 0.0_wp
      call advance(e, cfg, t, 1, ok)
      call check(error, ok, "one step")
      if (allocated(error)) return
      ! the ocean has barely moved: the stress it gets is the open-water share of the wind less a drag
      ! the closed form gives from the velocity the solver read
      associate (s => e%state)
         !$omp target update from(s%surface_stress%tau_x, s%ice%dync%w%aiE, s%ice%dync%uocnE, s%ice%dync%w%strocnxE)
         rhow = s%ice%cice%p%c%rhow
         cw = s%ice%dync%p%dyn%cdn_ocn
         worst = 0.0_wp
         do j = ng + 1, ng + c%ny
            do i = ng + 1, ng + c%nx
               a = s%ice%dync%w%aiE(i, j)
               want = (1.0_wp - a)*0.1_wp - a*rhow*cw*abs(s%ice%dync%uocnE(i, j))*s%ice%dync%uocnE(i, j)
               worst = max(worst, abs(s%surface_stress%tau_x(i + 1, j) - want))
            end do
         end do
         call check(error, a > 0.7_wp .and. a < 0.95_wp, "partial cover")
         if (allocated(error)) return
         call check(error, worst <= 1.0e-12_wp, "ocean stress = (1-a) tau_a - a rho_w Cw |u_o| u_o")
         if (allocated(error)) return
         ! a current under the stopped ice, wind on the ice: the earth takes both
         call solve_ice(e, 3, 0.07_wp, 0.0_wp, uocn=UO)
         worst = 0.0_wp
         do j = ng + 1, ng + c%ny
            do i = ng + 1, ng + c%nx
               a = s%ice%dync%w%aiE(i, j)
               want = a*rhow*cw*UO*UO
               worst = max(worst, abs(s%ice%dync%w%strocnxE(i, j) - want)/want)
               worst = max(worst, abs(s%icec%fast%groundE(i, j) - (0.07_wp + want))/want)
               worst = max(worst, abs(s%ice%u_ice(i + 1, j)))
            end do
         end do
         call check(error, worst <= 1.0e-10_wp, "drag of stationary ice and the force on the solid earth")
      end associate
      call finish_engine(e)
   end subroutine test_stresses

   subroutine test_balance(error)
      !! Doubly periodic and all ice, so the internal stress sums to zero and only the outside forces are left.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp) :: fx, fy, gx, gy
      integer :: ng, i0, i1, j0, j1
      logical :: ok

      c%nx = 12
      c%ny = 10
      c%dx = 10000.0_wp
      c%px = .true.
      c%py = .true.
      c%conc = 1.0_wp
      c%f0 = -1.4e-4_wp
      c%ndte = 400
      c%dyn = dyn_lines(0.2_wp, 1.2_wp)
      call write_berg_patch(c, 4, 6, 5, 6, 0.5_wp)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      call solve_ice(e, 120, 0.3_wp, 0.2_wp)
      ng = e%grid%nghost
      i0 = ng + 1
      i1 = ng + c%nx
      j0 = ng + 1
      j1 = ng + c%ny
      associate (w => e%state%ice%dync%w, f => e%state%icec%fast)
         !$omp target update from(w%forcexE, w%forceyN, w%strocnyN, w%fmE, w%fmN, w%vvelE, w%uvelN)
         fx = sum(w%forcexE(i0:i1, j0:j1) + w%strocnxE(i0:i1, j0:j1) + w%fmE(i0:i1, j0:j1)*w%vvelE(i0:i1, j0:j1))
         fy = sum(w%forceyN(i0:i1, j0:j1) + w%strocnyN(i0:i1, j0:j1) - w%fmN(i0:i1, j0:j1)*w%uvelN(i0:i1, j0:j1))
         gx = sum(f%groundE(i0:i1, j0:j1))
         gy = sum(f%groundN(i0:i1, j0:j1))
      end associate
      call finish_engine(e)
      write (*, '(a,4es13.5)') "ice_fast balance: outside force x, y; on the solid earth x, y ", fx, fy, gx, gy
      call check(error, gx > 5.0_wp*0.3_wp .and. gy > 5.0_wp*0.2_wp, "the patch carries more than its own wind")
      if (allocated(error)) return
      call check(error, abs(gx - fx) < 0.01_wp*abs(fx), "x force on the solid earth")
      if (allocated(error)) return
      call check(error, abs(gy - fy) < 0.01_wp*abs(fy), "y force on the solid earth")
   end subroutine test_balance

   subroutine test_bad_files(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c, big
      integer :: k, nx, ny
      logical :: ok

      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL
      nx = c%nx
      ny = c%ny
      do k = 1, 4
         big = c
         if (k == 2) big%nx = nx + 1
         if (k == 3) big%ny = 2*ny
         call write_berg_patch(big, 2, 3, 2, 3, merge(-1.0e20_wp, 0.5_wp, k == 4))
         call make_engine(e, cfg, nml_of(c), ok)
         call check(error, ok .eqv. k == 1, "iceberg file "//inum(k)//" (good, wider, taller, fill value)")
         if (ok) call finish_engine(e)
         if (.not. ok) call engine_teardown(e)
         if (allocated(error)) return
      end do
   end subroutine test_bad_files

   subroutine leak_case(error, advection, plain_corners, worst, moved)
      !! Largest relative volume change of a flagged cell in the transport and ridging of 12 steps (`vice` after the
      !! step against the volume after the thermodynamics), and the largest of the cells around the patch.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: advection
      logical, intent(in) :: plain_corners
      real(wp), intent(out) :: worst, moved
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp) :: t, d
      integer :: n, i, j, ng
      logical :: ok

      worst = 0.0_wp
      moved = 0.0_wp
      c%advection = advection
      c%px = .true.
      call write_berg_patch(c, 8, 11, 6, 9, 0.5_wp)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      ng = e%grid%nghost
      associate (s => e%state)
         if (plain_corners) then
            !$omp target update from(s%ice_cgrid%uvm)
            s%icec%fast%uvm_fast = s%ice_cgrid%uvm
            !$omp target update to(s%icec%fast%uvm_fast)
         end if
         t = 0.0_wp
         do n = 1, 12
            call advance(e, cfg, t, 1, ok)
            call check(error, ok, "step")
            if (allocated(error)) return
            !$omp target update from(s%ice%cice%vice, s%icec%flux%vice_th)
            do j = 2, c%ny - 1
               do i = 1, c%nx
                  d = abs(s%ice%cice%vice(ng + i, ng + j) - s%icec%flux%vice_th(ng + i, ng + j))
                  if (flagged(i, j)) then
                     worst = max(worst, d)
                  else if (flagged(i - 1, j) .or. flagged(i + 1, j)) then
                     moved = max(moved, d)
                  end if
               end do
            end do
         end do
      end associate
      call finish_engine(e)
      write (*, '(a,2es12.3)') "ice_fast leak "//advection//merge(" plain corners: ", " closed corners:", plain_corners), &
         worst, moved
   end subroutine leak_case

   subroutine test_no_leak_remap(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: worst, moved

      call leak_case(error, "remap", .false., worst, moved)
      if (allocated(error)) return
      call check(error, worst <= 1.0e-13_wp, "remap: a stopped cell keeps its ice")
      if (allocated(error)) return
      call check(error, moved > 1.0e-6_wp, "remap: the ice beside it moves")
      if (allocated(error)) return
      call leak_case(error, "remap", .true., worst, moved)
      if (allocated(error)) return
      call check(error, worst > 1.0e-9_wp, "remap: without the closed corners a stopped face leaks")
   end subroutine test_no_leak_remap

   subroutine test_no_leak_upwind(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: worst, moved

      call leak_case(error, "upwind", .false., worst, moved)
      if (allocated(error)) return
      call check(error, worst <= 1.0e-13_wp .and. moved > 1.0e-6_wp, "upwind: a stopped cell keeps its ice")
   end subroutine test_no_leak_upwind

   ! ------------------------------------------------------------------
   ! landfast ice that forms by itself
   ! ------------------------------------------------------------------

   function dyn_lines(ktens, e) result(s)
      !! The strength knobs under a solver that converges: with the classic EVP, or with the revised one at
      !! `arlx = brlx = 300`, ice that should be still jitters at 1e-3 to 1e-2 m/s on these grids.
      real(wp), intent(in) :: ktens, e
      character(len=:), allocatable :: s
      s = "Ktens = "//num(ktens)//NL//"e_yieldcurve = "//num(e)//NL//"e_plasticpot = "//num(e)//NL// &
          "revised_evp = true"//NL//"arlx = 3000.0"//NL//"brlx = 3000.0"//NL
   end function dyn_lines

   subroutine sheet_speed(error, width, ktens, e, tau, umax)
      !! Largest speed of an ice sheet of `width` cells (10 km) attached to one stopped column, wind `tau` offshore.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: width
      real(wp), intent(in) :: ktens, e, tau
      real(wp), intent(out) :: umax
      type(ocean_engine_t), target :: en
      type(config_t) :: cfg
      type(case_t) :: c
      integer :: i, j
      logical :: ok

      umax = 0.0_wp
      c%nx = 20
      c%ny = 4
      c%dx = 10000.0_wp
      c%py = .true.
      c%conc = 1.0_wp
      c%f0 = 0.0_wp
      c%ndte = 400
      c%dyn = dyn_lines(ktens, e)
      call write_berg_patch(c, 4, 4, 1, 4, 0.5_wp)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL
      call make_engine(en, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      call clear_ice(en, 1, 3)
      call clear_ice(en, 5 + width, c%nx)
      call solve_ice(en, 90, tau, 0.0_wp)
      do j = 1, c%ny
         do i = 4, 4 + width
            umax = max(umax, cell_speed(en, i, j))
         end do
      end do
      call finish_engine(en)
   end subroutine sheet_speed

   subroutine test_tensile(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: KT = 0.2_wp, E = 1.2_wp, TAU = 0.1_wp, P = 2.75e4_wp
      real(wp) :: length, u
      integer :: n

      length = P/(2.0_wp*TAU)*((1.0_wp + KT)*sqrt(1.0_wp + 1.0_wp/E**2) - (1.0_wp - KT))
      call check(error, abs(length - 104.8e3_wp) < 0.5e3_wp, "the length of the design, 105 km")
      if (allocated(error)) return
      do n = 8, 13
         call sheet_speed(error, n, KT, E, TAU, u)
         if (allocated(error)) return
         write (*, '(a,i4,a,es11.3)') "ice_fast sheet of ", 10*n, " km: max speed ", u
         if (n == 8) then
            call check(error, u < 5.0e-4_wp, "a sheet well below L is landfast")
         else if (n*1.0e4_wp < length) then
            call check(error, u < 5.0e-3_wp, "a sheet just below L does not tear off")
         else
            call check(error, u > 2.0e-2_wp, "a sheet longer than L tears off")
         end if
         if (allocated(error)) return
      end do
      call sheet_speed(error, 5, 0.0_wp, 2.0_wp, TAU, u)
      if (allocated(error)) return
      call check(error, u > 1.0e-2_wp, "without tensile strength even half the length tears off")
   end subroutine test_tensile

   subroutine arch_area(error, tau, ktens, e, area)
      !! Landfast cells outside the islands: a band of ice 100 km wide with open water on both sides, held only by two
      !! stopped islands 80 km apart (140 km the other way round the periodic y), wind across the band.
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: tau, ktens, e
      integer, intent(out) :: area
      type(ocean_engine_t), target :: en
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp), allocatable :: f(:, :, :)
      integer :: i, j
      logical :: ok

      area = 0
      c%nx = 18
      c%ny = 24
      c%dx = 10000.0_wp
      c%py = .true.
      c%conc = 1.0_wp
      c%f0 = 0.0_wp
      c%ndte = 400
      c%dyn = dyn_lines(ktens, e)
      allocate (f(c%nx, c%ny, 1), source=0.0_wp)
      f(8:9, 8, 1) = 0.5_wp/c%dx
      f(8:9, 17, 1) = 0.5_wp/c%dx
      call write_file(F_BERG, "berg_lambda", [0.0_wp], f)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL
      call make_engine(en, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      call clear_ice(en, 1, 3)
      call clear_ice(en, 14, c%nx)
      call solve_ice(en, 90, tau, 0.0_wp)
      do j = 1, c%ny
         do i = 4, 13
            if (f(i, j, 1) <= 0.0_wp .and. cell_speed(en, i, j) < 1.0e-3_wp) area = area + 1
         end do
      end do
      call finish_engine(en)
      write (*, '(a,3f6.2,i6)') "ice_fast arch: wind stress, Ktens, e, landfast cells ", tau, ktens, e, area
   end subroutine arch_area

   subroutine test_arch(error)
      !! The band is landfast as a whole or drifts as a whole; the wind it stands grows with `Ktens`, shrinks with `e`.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: TAU(6) = [0.08_wp, 0.08_wp, 0.10_wp, 0.10_wp, 0.06_wp, 0.08_wp]
      real(wp), parameter :: KTENS(6) = [0.0_wp, 0.1_wp, 0.1_wp, 0.2_wp, 0.2_wp, 0.2_wp]
      real(wp), parameter :: E(6) = [1.2_wp, 1.2_wp, 1.2_wp, 1.2_wp, 2.0_wp, 2.0_wp]
      logical, parameter :: HOLDS(6) = [.false., .true., .false., .true., .true., .false.]
      integer :: k, area

      do k = 1, 6
         call arch_area(error, TAU(k), KTENS(k), E(k), area)
         if (allocated(error)) return
         call check(error, area, merge(236, 0, HOLDS(k)), "landfast cells of case "//inum(k))
         if (allocated(error)) return
      end do
   end subroutine test_arch

   ! ------------------------------------------------------------------
   ! holding force
   ! ------------------------------------------------------------------

   subroutine test_force(error)
      !! Uniform icebergs under uniform ice: `T_hold = berg_k P lambda`. Wind at half of it leaves the ice landfast
      !! with the earth taking the wind; wind at twice it breaks the ice out with the earth taking `T_hold`.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp) :: thold, tau, u, g, bal, across
      integer :: k, i, leg
      logical :: ok

      c%nx = 8
      c%ny = 8
      c%px = .true.
      c%py = .true.
      c%conc = 1.0_wp
      c%f0 = 0.0_wp
      c%ndte = 240
      call write_berg_patch(c, 1, 8, 1, 8, 0.1_wp)      ! lambda = 5e-6 1/m
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL//'berg_method = "force"'//NL// &
               "berg_k = 1.5"//NL
      thold = 1.5_wp*2.75e4_wp*5.0e-6_wp
      do leg = 1, 4      ! below and above the force, wind along x, then along y
         k = 2 - mod(leg, 2)
         tau = merge(0.5_wp, 2.0_wp, k == 1)*thold
         call make_engine(e, cfg, nml_of(c), ok)
         call check(error, ok, "setup")
         if (allocated(error)) return
         call solve_ice(e, 60, merge(tau, 0.0_wp, leg <= 2), merge(tau, 0.0_wp, leg > 2))
         i = e%grid%nghost + 3
         associate (s => e%state)
            !$omp target update from(s%ice%dync%w%strocnyN)
            if (leg <= 2) then
               u = s%ice%u_ice(i + 1, i)
               g = s%icec%fast%groundE(i, i)
               bal = tau + s%ice%dync%w%strocnxE(i, i) - g
               across = maxval(abs(s%icec%fast%groundN)) + maxval(abs(s%ice%v_ice))
            else
               u = s%ice%v_ice(i, i + 1)
               g = s%icec%fast%groundN(i, i)
               bal = tau + s%ice%dync%w%strocnyN(i, i) - g
               across = maxval(abs(s%icec%fast%groundE)) + maxval(abs(s%ice%u_ice))
            end if
         end associate
         call check(error,.not. e%state%icec%fast%hold .and. e%state%icec%fast%n_flagged > 0_int64 .and. &
                    maxval(e%state%icec%fast%fast_T) == 0.0_wp, "icebergs counted, no cell stopped")
         call finish_engine(e)
         if (allocated(error)) return
         write (*, '(a,f7.4,3es12.4)') "ice_fast holding force: tau/T_hold, u, ground/T_hold, balance ", tau/thold, u, &
            g/thold, bal
         call check(error, across < 1.0e-12_wp, "nothing across the wind")
         if (allocated(error)) return
         call check(error, abs(bal) < 1.0e-3_wp*tau, "wind + drag = force on the solid earth")
         if (allocated(error)) return
         if (k == 1) then
            call check(error, u > 0.0_wp .and. u < 1.0e-4_wp, "below the holding force the ice is landfast")
         else
            call check(error, u > 0.05_wp .and. abs(g/thold - 1.0_wp) < 2.0e-3_wp, "above it the ice breaks out")
         end if
         if (allocated(error)) return
      end do
   end subroutine test_force

   subroutine channel_run(error, nr, method, tau, speed)
      !! Mean ice speed on a 320 km x 160 km doubly periodic domain with one list of 100 icebergs in its middle, on a
      !! grid of `40 km/nr`, wind `tau`.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: nr
      character(len=*), intent(in) :: method
      real(wp), intent(in) :: tau
      real(wp), intent(out) :: speed
      integer, parameter :: NB = 100
      real(wp), parameter :: LX = 320.0e3_wp
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp), allocatable :: f(:, :, :)
      real(wp) :: xb, yb, wb
      integer :: b, i, j
      logical :: ok

      speed = 0.0_wp
      c%nx = 8*nr
      c%ny = 4*nr
      c%dx = LX/(8*nr)
      c%px = .true.
      c%py = .true.
      c%conc = 1.0_wp
      c%f0 = 0.0_wp
      c%ndte = 400
      c%dyn = dyn_lines(0.2_wp, 1.2_wp)
      allocate (f(c%nx, c%ny, 1), source=0.0_wp)
      do b = 1, NB
         xb = LX*(3.0_wp + 2.0_wp*modulo(b*0.6180339887_wp, 1.0_wp))/8.0_wp      ! low-discrepancy positions
         yb = 0.5_wp*LX*modulo(b*0.7548776662_wp, 1.0_wp)
         wb = 300.0_wp + 900.0_wp*modulo(b*0.5698402910_wp, 1.0_wp)
         i = min(int(xb/c%dx) + 1, c%nx)
         j = min(int(yb/c%dx) + 1, c%ny)
         f(i, j, 1) = f(i, j, 1) + wb/c%dx**2
      end do
      call write_file(F_BERG, "berg_lambda", [0.0_wp], f)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL//'berg_method = "'//method//'"'//NL
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      call solve_ice(e, 60, tau, 0.0_wp)
      do j = 1, c%ny
         do i = 1, c%nx
            speed = speed + cell_speed(e, i, j)/(c%nx*c%ny)
         end do
      end do
      call finish_engine(e)
      write (*, '(a,f6.1,f7.3,f10.5)') "ice_fast channel "//method//": dx [km], wind stress, mean speed ", &
         c%dx*1.0e-3_wp, tau, speed
   end subroutine channel_run

   subroutine test_resolution(error)
      !! The icebergs hold `P sum(w)/A = 0.04 N/m2`. Wind below that leaves the ice landfast on every grid with the
      !! holding force, wind above it gives the same drift on every grid; the mask is locked at 40 km (one cell passes
      !! the threshold) and drifts freely on the finer grids (none does).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NR(4) = [1, 2, 4, 8]
      real(wp) :: lo(4), hi(4), mask(4)
      integer :: k

      do k = 1, 4
         call channel_run(error, NR(k), "force", 0.03_wp, lo(k))
         if (allocated(error)) return
         call channel_run(error, NR(k), "force", 0.08_wp, hi(k))
         if (allocated(error)) return
         call channel_run(error, NR(k), "mask", 0.03_wp, mask(k))
         if (allocated(error)) return
      end do
      call check(error, all(lo < 5.0e-4_wp), "holding force: landfast on every grid under the weak wind")
      if (allocated(error)) return
      call check(error, minval(hi) > 0.05_wp .and. maxval(hi) - minval(hi) < 0.002_wp*maxval(hi), &
                 "holding force: the same drift on every grid under the strong wind")
      if (allocated(error)) return
      call check(error, mask(1) < 5.0e-4_wp .and. all(mask(2:4) > 0.05_wp), "the mask depends on the grid")
   end subroutine test_resolution

   ! ------------------------------------------------------------------
   ! observed map
   ! ------------------------------------------------------------------

   subroutine write_map(c)
      !! Landfast fraction 1 on the patch at t = 0, 0 at 2 h; 0 then 0.6 on a second patch; a constant 0.4 (below the
      !! threshold) on a third.
      type(case_t), intent(in) :: c
      real(wp), allocatable :: f(:, :, :)
      allocate (f(c%nx, c%ny, 3), source=0.0_wp)
      f(8:11, 6:9, 1) = 1.0_wp
      f(16:18, 6:9, 2:3) = 0.6_wp
      f(2:3, 2:3, :) = 0.4_wp
      call write_file(F_MAP, "fast_frac", [0.0_wp, 7200.0_wp, 86400.0_wp], f)
   end subroutine write_map

   subroutine test_map(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp) :: t
      integer :: ng, n, n1, n2, n3, want1, want2
      logical :: ok

      c%px = .true.
      call write_map(c)
      c%fast = "enable = true"//NL//'map_file = "'//F_MAP//'"'//NL//'berg_file = "not_there.nc"'//NL
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup: the iceberg file is not read under a map")
      if (allocated(error)) return
      ng = e%grid%nghost
      t = 0.0_wp
      do n = 0, 14
         call advance(e, cfg, t, 1, ok)
         call check(error, ok, "step")
         if (allocated(error)) return
         !$omp target update from(e%state%icec%fast%fast_T, e%state%ice%u_ice)
         associate (ft => e%state%icec%fast%fast_T, u => e%state%ice%u_ice)
            n1 = count(ft(ng + 8:ng + 11, ng + 6:ng + 9) > 0.5_wp)
            n2 = count(ft(ng + 16:ng + 18, ng + 6:ng + 9) > 0.5_wp)
            n3 = count(ft(ng + 1:ng + c%nx, ng + 1:ng + c%ny) > 0.5_wp) - n1 - n2
            ! at the start of step n the time is n*600 s: fraction 1 - n/12, and 0.6 n/12
            want1 = merge(16, 0, 1.0_wp - n/12.0_wp >= 0.5_wp)
            want2 = merge(12, 0, 0.6_wp*min(n/12.0_wp, 1.0_wp) >= 0.5_wp)
            call check(error, n1 == want1 .and. n2 == want2 .and. n3 == 0, "cells flagged at step "//inum(n))
            if (allocated(error)) return
            if (n == 6) then
               call check(error, all(u(ng + 8:ng + 12, ng + 6:ng + 9) == 0.0_wp), "stopped under the map")
            else if (n == 9) then
               call check(error, any(abs(u(ng + 8:ng + 12, ng + 6:ng + 9)) > 1.0e-5_wp), "released after it")
            end if
            if (allocated(error)) return
         end associate
      end do
      call finish_engine(e)
   end subroutine test_map

   subroutine test_map_values(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N = 6
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp) :: frac(N, N), hm(N, N), ft(N, N), one(24, 16, 1)
      integer(int64) :: nbad
      integer :: k
      logical :: ok

      hm = 1.0_wp
      hm(5, 5) = 0.0_wp
      frac = 0.0_wp
      frac(2, 2) = 0.6_wp - 1.0e-9_wp      ! the threshold less the round-off of a blend
      frac(3, 2) = 0.59_wp
      frac(1, 1) = -999.0_wp               ! a ghost
      frac(5, 5) = -999.0_wp               ! land
      ft = 0.0_wp
      !$omp target enter data map(to: frac, hm, ft)
      call fast_flag_map_impl(N, N, 2, N - 1, 2, N - 1, 0.6_wp, frac, hm, ft, nbad)
      !$omp target update from(ft)
      call check(error, nbad == 0_int64 .and. ft(2, 2) == 1.0_wp .and. sum(ft) == 1.0_wp, "good values")
      if (.not. allocated(error)) then
         frac(2, 3) = 1.0e20_wp
         frac(3, 3) = -0.1_wp
         frac(4, 4) = ieee_value(1.0_wp, ieee_quiet_nan)
         !$omp target update to(frac)
         call fast_flag_map_impl(N, N, 2, N - 1, 2, N - 1, 0.6_wp, frac, hm, ft, nbad)
         !$omp target update from(ft)
         call check(error, nbad == 3_int64 .and. sum(ft) == 1.0_wp, "three bad values")
      end if
      !$omp target exit data map(delete: frac, hm, ft)
      if (allocated(error)) return
      one = 0.0_wp
      call check(error, c%nx == size(one, 1) .and. c%ny == size(one, 2), "the default grid")
      if (allocated(error)) return
      call write_file(F_MAP, "fast_frac", [0.0_wp], one)
      do k = 1, 2
         c%fast = "enable = true"//NL//'map_file = "'//F_MAP//'"'//NL//'map_time_mode = "'// &
                  trim(merge("linear", "static", k == 1))//'"'//NL
         call make_engine(e, cfg, nml_of(c), ok)
         call check(error, ok .eqv. k == 2, "a file of one record: refused as linear, taken as static")
         if (ok) call finish_engine(e)
         if (.not. ok) call engine_teardown(e)
         if (allocated(error)) return
      end do
   end subroutine test_map_values

   ! ------------------------------------------------------------------
   ! indicator
   ! ------------------------------------------------------------------

   subroutine test_indicator(error)
      type(error_type), allocatable, intent(out) :: error
      type(ice_fast_ind_t) :: ind
      type(hgrid_t) :: grid
      type(config_t) :: cfg
      real(wp), allocatable :: u(:, :), v(:, :), a(:, :), g(:, :), z(:, :)
      integer :: day, k, n, slow(20), want
      real(wp) :: want_prod

      call grid%init(4, 4, 3, 1000.0_wp, 1000.0_wp)
      cfg%ocean%ice_fast%indicator = .true.
      call ind%init(grid, cfg)
      call ind%enter_data()
      allocate (u(11, 10), v(10, 11), a(10, 10), g(10, 10), z(10, 10), source=0.0_wp)
      !$omp target enter data map(to: u, v, a, g, z)
      slow = 1
      slow([3, 7, 8]) = 0
      do day = 1, 20
         do k = 1, 96
            ! cell (4,4): landfast on the slow days, a day of 0.6 mean speed ratio otherwise; (5,5): slow, no ice
            u = 0.0_wp
            u(4:5, 4) = merge(3.0e-4_wp, 8.0e-4_wp, slow(day) == 1)
            a = 0.9_wp
            a(5, 5) = 0.1_wp
            g = 1.0e-3_wp*day      ! m per step
            !$omp target update to(u, a, g)
            call ice_fast_ind_step(ind, u, v, a, g, z, 900.0_wp)
         end do
         !$omp target update from(ind%hist, ind%prod)
         want = sum(slow(max(1, day - 10):day))
         n = fast_count_days(ind%hist(4, 4), ind%window)
         call check(error, n == want, "qualifying days of the last 11 on day "//inum(day))
         if (allocated(error)) return
         call check(error, fast_count_days(ind%hist(5, 5), ind%window) == 0, "no ice is not landfast")
         if (allocated(error)) return
         call check(error, fast_count_days(ind%hist(6, 6), ind%window) == min(day, 11), "still ice counts every day")
         if (allocated(error)) return
         want_prod = 1.0e-3_wp*day/900.0_wp
         call check(error, abs(ind%prod(5, 5) - want_prod) < 1.0e-12_wp .and. ind%prod(4, 4) == 0.0_wp, &
                    "production counts below the polynya concentration only")
         if (allocated(error)) return
      end do
      ! a step that does not divide the day: 7000 s closes 10 days in 864000 s, not 9 or 11
      call ind%init(grid, cfg)
      call ind%enter_data()
      do k = 1, 124
         call ice_fast_ind_step(ind, u, v, a, g, z, 7000.0_wp)
      end do
      !$omp target update from(ind%hist)
      call check(error, fast_count_days(ind%hist(6, 6), ind%window) == 10, "days do not drift with the step")
      if (allocated(error)) return
      ! 24 still days kept with the longest window, then 12 moving and 11 still days counted with a window of 11
      ind%window = 24
      a = 0.9_wp
      !$omp target update to(a)
      do k = 1, 24 + 23
         if (k == 25) ind%window = 11
         u = merge(1.0e-2_wp, 0.0_wp, k > 24 .and. k <= 36)
         !$omp target update to(u)
         call ice_fast_ind_step(ind, u, v, a, g, z, 86400.0_wp)
         !$omp target update from(ind%hist)
         if (k <= 24) then
            want = min(24, k + 10)      ! with the ten days before
         else
            want = max(0, 35 - k)
            if (k > 36) want = k - 36
         end if
         call check(error, fast_count_days(ind%hist(6, 6), ind%window) == want .and. &
                    ind%hist(6, 6) < 2.0_wp**24, "history after a shorter window, day "//inum(k))
         if (allocated(error)) return
      end do
      !$omp target exit data map(delete: u, v, a, g, z)
      call ind%destroy()
   end subroutine test_indicator

   subroutine test_indicator_engine(error)
      !! Eight engine steps: the slot's open means against means of the ice state after each step.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      integer, parameter :: NSTEP = 8
      real(wp), allocatable :: ms(:, :), ma(:, :), mg(:, :)
      real(wp) :: t
      integer :: i, j, n, i0, i1, j0, j1
      logical :: ok

      c%px = .true.
      c%tw = -1.84_wp
      call write_berg_patch(c, 8, 11, 6, 9, 0.5_wp)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL//"indicator = true"//NL
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      i0 = e%grid%nghost + 1
      i1 = e%grid%nghost + c%nx
      j0 = e%grid%nghost + 1
      j1 = e%grid%nghost + c%ny
      allocate (ms(c%nx, c%ny), ma(c%nx, c%ny), mg(c%nx, c%ny), source=0.0_wp)
      t = 0.0_wp
      do n = 1, NSTEP
         call advance(e, cfg, t, 1, ok)
         call check(error, ok, "step")
         if (allocated(error)) return
         !$omp target update from(e%state%ice%u_ice, e%state%ice%v_ice, e%state%ice%cice%aice)
         !$omp target update from(e%state%icec%flux%congel, e%state%icec%flux%frazil_vol)
         do j = 1, c%ny
            do i = 1, c%nx
               ms(i, j) = ms(i, j) + cell_speed(e, i, j)/NSTEP
            end do
         end do
         ma = ma + e%state%ice%cice%aice(i0:i1, j0:j1)/NSTEP
         mg = mg + (e%state%icec%flux%congel(i0:i1, j0:j1) + e%state%icec%flux%frazil_vol(i0:i1, j0:j1))/(NSTEP*DT)
      end do
      associate (ind => e%state%icec%fast_ind)
         !$omp target update from(ind%speed, ind%aice, ind%grow)
         write (*, '(a,3es11.3)') "ice_fast indicator: largest mean speed, concentration, growth ", maxval(ms), &
            maxval(ma), maxval(mg)
         call check(error, maxval(ms) > 1.0e-2_wp .and. maxval(ma) > 0.5_wp .and. maxval(mg) > 0.0_wp, &
                    "the ice moves and grows")
         if (allocated(error)) return
         call check(error, maxval(abs(ind%speed(i0:i1, j0:j1) - ms)) < 1.0e-6_wp*maxval(ms) .and. &
                    maxval(abs(ind%aice(i0:i1, j0:j1) - ma)) < 1.0e-6_wp .and. &
                    maxval(abs(ind%grow(i0:i1, j0:j1) - mg)) < 1.0e-6_wp*maxval(mg), "open-day means")
         if (allocated(error)) return
         call check(error, abs(ind%t_day - NSTEP*DT) < 1.0e-3_wp, "clock of the day")
      end associate
      call finish_engine(e)
   end subroutine test_indicator_engine

   subroutine fill_checked(e, id, buf)
      !! One history fill on the device, copied back.
      type(ocean_engine_t), intent(in) :: e
      integer, intent(in) :: id
      real(wp), intent(inout) :: buf(:, :, :)

      buf = -999.0_wp
      !$omp target enter data map(to: buf)
      call fast_fill(e%state, id, buf)
      !$omp target exit data map(always, from: buf)
   end subroutine fill_checked

   subroutine test_diagnostics(error)
      !! One day and one step of thin-concentration ice (0.6: a polynya day) around a stopped patch, then the fills;
      !! the two map fills from a run of one step.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp), allocatable :: b(:, :, :)
      real(wp) :: t, sx, sy, fx, fy
      integer :: i0, i1, j0, j1, p0, p1, q0, q1
      logical :: ok

      c%px = .true.
      c%tw = -1.84_wp
      c%conc = 0.6_wp
      call write_berg_patch(c, 8, 11, 6, 9, 0.5_wp)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL//"indicator = true"//NL// &
               "indicator_days = 1"//NL//"polynya_aice_max = 1.0"//NL
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      i0 = e%grid%nghost + 1
      i1 = e%grid%nghost + c%nx
      j0 = e%grid%nghost + 1
      j1 = e%grid%nghost + c%ny
      p0 = i0 + 7
      p1 = i0 + 10
      q0 = j0 + 5
      q1 = j0 + 8
      t = 0.0_wp
      call advance(e, cfg, t, 145, ok)
      call check(error, ok, "a day of steps")
      if (allocated(error)) return
      !$omp target update from(e%state%icec%fast%groundE, e%state%icec%fast%groundN, e%state%ice%cice%vice)
      !$omp target update from(e%state%icec%fast_ind%prod, e%state%ice_cgrid%tarea, e%state%ice_cgrid%earea)
      !$omp target update from(e%state%ice_cgrid%narea)
      allocate (b(e%grid%nx_total, e%grid%ny_total, 1))
      associate (f => e%state%icec%fast, cg => e%state%ice_cgrid, vice => e%state%ice%cice%vice, &
                 prod => e%state%icec%fast_ind%prod)
         call fill_checked(e, FD_HOLD, b)
         call check(error, all(b(p0:p1, q0:q1, 1) == 1.0_wp) .and. sum(b(i0:i1, j0:j1, 1)) == 16.0_wp, "fast_hold")
         if (allocated(error)) return
         call fill_checked(e, FD_HI, b)
         call check(error, all(b(p0:p1, q0:q1, 1) == vice(p0:p1, q0:q1)) .and. b(p0 - 1, q0, 1) == 0.0_wp .and. &
                    b(p0, q0, 1) > 0.5_wp, "fast_hi")
         if (allocated(error)) return
         call fill_checked(e, FD_IND, b)
         call check(error, all(b(p0:p1, q0:q1, 1) == 1.0_wp) .and. b(p1 + 6, q0, 1) == 0.0_wp, "fast_ind")
         if (allocated(error)) return
         call fill_checked(e, FD_PROD, b)
         call check(error, maxval(prod(i0:i1, j0:j1)) > 0.0_wp .and. &
                    maxval(abs(b(i0:i1, j0:j1, 1) - 8.64e6_wp*prod(i0:i1, j0:j1))) < 1.0e-6_wp, "fast_prod")
         if (allocated(error)) return
         call fill_checked(e, FD_TAUX, b)
         sx = sum(b(i0:i1, j0:j1, 1)*cg%tarea(i0:i1, j0:j1))
         fx = sum(cg%earea(i0:i1, j0:j1)*f%groundE(i0:i1, j0:j1))
         call check(error, b(p0 - 1, q0, 1) == 0.5_wp*cg%earea(p0 - 1, q0)*f%groundE(p0 - 1, q0)/cg%tarea(p0 - 1, q0) &
                    .and. b(p0 - 1, q0, 1) /= 0.0_wp .and. b(p1 + 2, q0, 1) == 0.0_wp, "fast_taux beside the patch")
         if (allocated(error)) return
         call fill_checked(e, FD_TAUY, b)
         sy = sum(b(i0:i1, j0:j1, 1)*cg%tarea(i0:i1, j0:j1))
         fy = sum(cg%narea(i0:i1, j0:j1)*f%groundN(i0:i1, j0:j1))
         call check(error, b(p0, q0 - 1, 1) == 0.5_wp*cg%narea(p0, q0 - 1)*f%groundN(p0, q0 - 1)/cg%tarea(p0, q0 - 1) &
                    .and. b(p0, q0 - 1, 1) /= 0.0_wp .and. b(p0, q1 + 2, 1) == 0.0_wp, "fast_tauy beside the patch")
         if (allocated(error)) return
         write (*, '(a,4es12.4)') "ice_fast force on the solid earth [N], cells and faces, x then y ", sx, fx, sy, fy
         call check(error, fx > 0.0_wp .and. abs(sx - fx) < 1.0e-5_wp*abs(fx) .and. abs(sy - fy) < 1.0e-5_wp*abs(fx), &
                    "the area sum over the cells is the total over the faces, along the wind")
         if (allocated(error)) return
      end associate
      call finish_engine(e)

      call write_map(c)
      c%fast = "enable = true"//NL//'map_file = "'//F_MAP//'"'//NL
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup, map")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(e, cfg, t, 1, ok)
      call check(error, ok, "step, map")
      if (allocated(error)) return
      !$omp target update from(e%state%ice%cice%aice)
      call fill_checked(e, FD_MAP, b)
      call check(error, all(b(p0:p1, q0:q1, 1) == 1.0_wp) .and. abs(b(i0 + 1, j0 + 1, 1) - 0.4_wp) < 1.0e-6_wp, "fast_map")
      if (allocated(error)) return
      call fill_checked(e, FD_OPEN, b)
      call check(error, all(b(p0:p1, q0:q1, 1) == 1.0_wp - e%state%ice%cice%aice(p0:p1, q0:q1)) .and. &
                 b(i0 + 1, j0 + 1, 1) == 0.0_wp .and. b(p0, q0, 1) > 0.1_wp, "fast_open")
      call finish_engine(e)
   end subroutine test_diagnostics

   ! ------------------------------------------------------------------
   ! restart
   ! ------------------------------------------------------------------

   subroutine restart_case(error, c, n1, n2)
      !! `n1` steps, checkpoint, `n2` steps against a warm restart and `n2` steps: every registry field bit for bit.
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: c
      integer, intent(in) :: n1, n2
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: ca, cb
      type(field_t), allocatable :: sa(:), sb(:)
      real(wp) :: t, tb
      integer :: ierr, k, n
      logical :: ok

      call make_engine(ea, ca, nml_of(c), ok)
      call check(error, ok, "setup A")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(ea, ca, t, n1, ok)
      call check(error, ok, "steps before the checkpoint")
      if (allocated(error)) return
      call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, F_RST, t, n1, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "checkpoint")
      if (allocated(error)) return
      call advance(ea, ca, t, n2, ok)
      call take_snapshot(ea, sa)
      call finish_engine(ea)
      call make_engine(eb, cb, nml_of(c), ok, restart_file=F_RST, t0=tb)
      call check(error, ok, "warm restart")
      if (allocated(error)) return
      call advance(eb, cb, tb, n2, ok)
      call check(error, ok .and. tb == t, "steps after the restart")
      if (allocated(error)) return
      call take_snapshot(eb, sb)
      call finish_engine(eb)
      n = 0
      do k = 1, size(sa)
         if (index(sa(k)%tag, "ice_fast_") == 1) n = n + 1
         if (sa(k)%tag == "ice_fast_hist" .and. n1 + n2 >= 144) then
            call check(error, maxval(sa(k)%a) == 1.0_wp, "one day closed, and the stopped ice qualified")
            if (allocated(error)) return
         end if
      end do
      call check(error, n == 7, "the indicator's seven entries are in the comparison")
      if (allocated(error)) return
      call compare(error, sa, sb, "after the restart")
   end subroutine restart_case

   subroutine test_restart_mask(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      c%px = .true.
      call write_berg_patch(c, 8, 11, 6, 9, 0.5_wp)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL//"indicator = true"//NL
      call restart_case(error, c, 146, 6)
   end subroutine test_restart_mask

   subroutine test_restart_map(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      c%px = .true.
      call write_map(c)
      c%fast = "enable = true"//NL//'map_file = "'//F_MAP//'"'//NL//"indicator = true"//NL
      call restart_case(error, c, 5, 8)
   end subroutine test_restart_map

   subroutine test_restart_force(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      c%px = .true.
      call write_berg_patch(c, 8, 11, 6, 9, 0.2_wp)
      c%fast = "enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL//'berg_method = "force"'//NL// &
               "indicator = true"//NL//"indicator_speed_max = 10.0"//NL
      call restart_case(error, c, 140, 6)
   end subroutine test_restart_force

end module test_ice_fast
