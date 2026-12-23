!! Moving sea ice at open ocean edges (`[ocean.ice_obc]`, `rdb_ice_obc`) through the production engine.
!!
!! Cases:
!!   * `refusals`             every configure-time refusal names its cause, an accepted input has none.
!!   * `mask_and_ghosts`      the ghosts beyond an open edge are wet and hold the edge cell or the prescribed column,
!!                            corners included; a closed edge stays land.
!!   * `uniform_as_periodic`  a uniform pack between two open edges drifts like the same pack on a periodic domain.
!!   * `closed_piles_up`      with 'closed' edges no ice crosses, the same pack with open edges is carried out.
!!   * `ledger_outflow`       ice blown out: the ledger closes with the ice that left booked as its own term.
!!   * `ledger_inflow`        prescribed ice blown into ice-free water: the four edges mirror each other.
!!   * `landfast_edge`        cells held by icebergs at the edge close it for the ice.
!!   * `load_at_rest`         heavy ice on a resting ocean between open edges: the inverse barometer at the edges
!!                            keeps it at rest, without it water pours in.
!!   * `restart`              a checkpoint resumes bit for bit, with constant and with file ice beyond the edges.
!!   * `file_as_prescribed`   a file that holds the constant column gives the same run bit for bit.
!!   * `file_in_time`         ice that varies along the edge and in time is read at its dates, cell by cell.
!!   * `file_refusals`        a file that cannot be meant is refused, and a value that is no ice state is counted.
module test_ice_obc
   use, intrinsic :: iso_fortran_env, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use netcdf, only: nf90_create, nf90_def_dim, nf90_def_var, nf90_enddef, nf90_put_var, nf90_close, nf90_clobber, &
                     nf90_double, nf90_noerr, nf90_put_att
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_state, only: ocean_state_restart_write, ocean_state_build_restart_registry
   use rdb_ocean_restart, only: restart_registry_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ice_config, only: ice_config_check, ICE_CONFIG_MSG_LEN, ICE_CONFIG_MAX_MSGS
   use rdb_ice_obc, only: ice_obc_line_build
   use rdb_ice_dyn_c, only: ice_dyn_c_step, ice_dyn_c_cat_t
   use rdb_ice_ledger_terms, only: ICE_LT_WATER, ICE_LT_SALT, ICE_LT_HEAT
   implicit none
   private

   public :: collect_ice_obc_tests

   character(len=1), parameter :: NL = new_line("a")
   character(len=*), parameter :: F_RST = "test_ice_obc_rt.nc", F_BERG = "test_ice_obc_berg.nc"
   character(len=*), parameter :: F_W = "test_ice_obc_w.nc", F_N = "test_ice_obc_n.nc", F_E = "test_ice_obc_e.nc"
   real(wp), parameter :: DT = 600.0_wp
   logical :: comm_inited = .false.

   type :: field_t
      character(len=64) :: tag = ""
      real(wp), allocatable :: a(:, :, :)
   end type field_t

   type :: case_t
      !! One input: a flat ocean with uniform ice under a uniform wind.
      integer :: nx = 16, ny = 16
      character(len=8) :: west = "wall", east = "wall", south = "wall", north = "wall"
      character(len=:), allocatable :: obc
         !! The lines of `[ocean.ice_obc]`.
      character(len=:), allocatable :: more
         !! Further tables.
      character(len=8) :: advection = "remap"
      real(wp) :: t_end = 86400.0_wp
      real(wp) :: conc = 0.6_wp, taux = 0.1_wp, tauy = 0.0_wp, f0 = 0.0_wp
      logical :: ledger = .false.
      logical :: load = .false.
         !! Real fresh-water mass with the weight of the ice, `obc_inverse_barometer` on.
      real(wp) :: p_const = 0.0_wp
         !! `[ocean.psurf] p_surf_const`.
      character(len=6) :: flather = "legacy"
      character(len=:), allocatable :: start_date
         !! `[time] start_date`.
   end type case_t

contains

   pure function new_case() result(c)
      !! A `case_t` with its defaults. nvfortran 26.9 refuses the empty constructor `case_t()` of a
      !! type with deferred-length components (F-0155).
      type(case_t) :: c
   end function new_case

   subroutine collect_ice_obc_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("refusals", test_refusals), &
                  new_unittest("mask_and_ghosts", test_ghosts), &
                  new_unittest("uniform_as_periodic", test_periodic), &
                  new_unittest("closed_piles_up", test_closed), &
                  new_unittest("ledger_outflow", test_outflow), &
                  new_unittest("ledger_inflow", test_inflow), &
                  new_unittest("landfast_edge", test_landfast), &
                  new_unittest("load_at_rest", test_load), &
                  new_unittest("restart", test_restart), &
                  new_unittest("file_as_prescribed", test_file_constant), &
                  new_unittest("file_in_time", test_file_time), &
                  new_unittest("file_refusals", test_file_refusals) &
                  ]
   end subroutine collect_ice_obc_tests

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

   function wind(tau) result(u)
      !! A wind [m/s] for the ice, about the one that puts the stress `tau` on the water.
      real(wp), intent(in) :: tau
      real(wp) :: u
      u = sign(sqrt(abs(tau)/2.0e-3_wp), tau)
   end function wind

   function nml_of(c) result(nml)
      type(case_t), intent(in) :: c
      character(len=:), allocatable :: nml

      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[time]"//NL//"t_end = "//num(c%t_end)//NL//"dt_fixed = 600.0"//NL
      if (allocated(c%start_date)) nml = nml//'start_date = "'//c%start_date//'"'//NL
      nml = nml// &
            "[nonhydrostatic]"//NL//"nz_layers = 3"//NL// &
            "[tracer]"//NL//"initial_temperature = -1.5"//NL//"initial_salinity = 34.0"//NL// &
            "T_init_surface = -1.5"//NL//"T_init_bottom = -1.5"//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[grid]"//NL//"nx = "//inum(c%nx)//NL//"ny = "//inum(c%ny)//NL//"nghost = 3"//NL// &
            "dx = 10000.0"//NL//"dy = 10000.0"//NL// &
            "[physics]"//NL//"coriolis_f = "//num(c%f0)//NL// &
            "wind_stress_x = "//num(c%taux)//NL//"wind_stress_y = "//num(c%tauy)//NL// &
            "[vcoord]"//NL//'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = 100.0"//NL// &
            "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL//"enable_components = true"//NL// &
            'freshwater = "'//merge("mass", "none", c%load)//'"'//NL// &
            "[ocean.vmix]"//NL//"dt_therm_ratio = 2"//NL// &
            "[ocean.ice]"//NL//"enable = true"//NL//'scheme = "cice"'//NL//"ncat = 5"//NL//"nilyr = 4"//NL// &
            "hfreeze = 10.0"//NL//"dynamics = true"//NL//"transport = true"//NL
      if (c%ledger) nml = nml//"ledger = true"//NL
      nml = nml//"[ocean.ice_thermo]"//NL//"update_ocn_f = true"//NL// &
            "[ocean.ice_dyn]"//NL//'advection = "'//trim(c%advection)//'"'//NL//"ndte = 60"//NL// &
            "[ocean.ice_ic]"//NL//'conc_config = "uniform"'//NL//"h_ice = 1.0"//NL// &
            "conc = "//num(c%conc)//NL//"h_snow = 0.1"//NL//"t_ice = -8.0"//NL// &
            "[ocean.ice_atm]"//NL//"uni_tas = 268.0"//NL//"uni_rlds = 220.0"//NL// &
            "uni_uas = "//num(wind(c%taux))//NL//"uni_vas = "//num(wind(c%tauy))//NL// &
            "[ocean.bc]"//NL//'west = "'//trim(c%west)//'"'//NL//'east = "'//trim(c%east)//'"'//NL// &
            'south = "'//trim(c%south)//'"'//NL//'north = "'//trim(c%north)//'"'//NL// &
            'flather_form = "'//trim(c%flather)//'"'//NL// &
            "[output]"//NL//"output_to_file = false"//NL
      if (allocated(c%obc)) nml = nml//"[ocean.ice_obc]"//NL//c%obc
      if (c%load) nml = nml//"[ocean.psurf]"//NL//"enable = true"//NL//"ice_load = true"//NL// &
                        "obc_inverse_barometer = true"//NL//"p_surf_const = "//num(c%p_const)//NL
      if (allocated(c%more)) nml = nml//c%more
   end function nml_of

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

   subroutine run_case(error, engine, c, nsteps)
      !! Set up, step and pull the ice to the host.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), intent(inout), target :: engine
      type(case_t), intent(in) :: c
      integer, intent(in) :: nsteps
      type(config_t) :: cfg
      real(wp) :: t
      logical :: ok

      call make_engine(engine, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(engine, cfg, t, nsteps, ok)
      call check(error, ok, "steps")
      if (allocated(error)) return
      call pull_ice(engine)
   end subroutine run_case

   subroutine pull_ice(engine)
      type(ocean_engine_t), intent(inout), target :: engine

      associate (s => engine%state)
         !$acc update self(s%ice%cice%aicen, s%ice%cice%vicen, s%ice%cice%aice, s%ice%cice%vice)
         !$acc update self(s%ice%cice%vsnon, s%ice%cice%Tsfcn, s%ice%cice%aice0)
         !$acc update self(s%ice%u_ice, s%ice%v_ice)
      end associate
   end subroutine pull_ice

   function ice_volume(engine) result(v)
      !! Mean ice thickness over the owned cells [m].
      type(ocean_engine_t), intent(in) :: engine
      real(wp) :: v
      integer :: ng, nx, ny

      ng = engine%grid%nghost
      nx = engine%grid%nx_phys
      ny = engine%grid%ny_phys
      v = sum(engine%state%ice%cice%vicen(ng + 1:ng + nx, ng + 1:ng + ny, :))/real(nx*ny, wp)
   end function ice_volume

   subroutine check_closure(error, engine)
      !! The cumulative ledger: water and salt to round-off, heat to the solver tolerance.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), intent(in) :: engine

      associate (l => engine%state%icec%ledger)
         call check(error, l%nsteps > 0.0_wp, "the ledger ran")
         if (allocated(error)) return
         call check(error, l%cum_rel(ICE_LT_WATER) < 1.0e-11_wp, "the water line closes")
         if (allocated(error)) return
         call check(error, l%cum_rel(ICE_LT_SALT) < 1.0e-11_wp, "the salt line closes")
         if (allocated(error)) return
         call check(error, l%cum_rel(ICE_LT_HEAT) < 1.0e-6_wp, "the heat line closes")
      end associate
   end subroutine check_closure

   ! ------------------------------------------------------------------
   ! configuration
   ! ------------------------------------------------------------------

   subroutine expect(error, c, needle)
      !! The configure-time check reports `needle`, or nothing at all for an empty one.
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: needle
      type(config_t) :: cfg
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      integer :: n, ierr

      call read_config_from_toml_string(nml_of(c), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the input parses")
      if (allocated(error)) return
      call ice_config_check(cfg, msgs, n)
      if (len(needle) == 0) then
         call check(error, n, 0, "accepted input refused: "//trim(msgs(1)))
      else
         call check(error, any(index(msgs(1:n), needle) > 0), "no refusal with: "//needle)
      end if
   end subroutine expect

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      type(config_t) :: cfg
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      integer :: n

      c%east = "open"
      call expect(error, c, "needs [ocean.ice_obc] east")
      if (allocated(error)) return
      c%obc = 'east = "closed"'//NL
      call expect(error, c, "")
      if (allocated(error)) return
      c%obc = 'east = "zero_gradient"'//NL
      call expect(error, c, "")
      if (allocated(error)) return
      c%obc = 'east = "prescribed"'//NL//"east_conc = 0.9"//NL//"east_h_ice = 1.2"//NL
      call expect(error, c, "")
      if (allocated(error)) return
      c%obc = 'east = "prescribed"'//NL//"east_conc = 1.1"//NL
      call expect(error, c, "east_conc must lie in")
      if (allocated(error)) return
      c%obc = 'east = "prescribed"'//NL//"east_h_ice = 0.0"//NL
      call expect(error, c, "east_h_ice must be > 0")
      if (allocated(error)) return
      c%obc = 'east = "prescribed"'//NL//"east_h_snow = -0.1"//NL
      call expect(error, c, "east_h_snow must be >= 0")
      if (allocated(error)) return
      c%obc = 'east = "prescribed"'//NL//"east_t_ice = 1.0"//NL
      call expect(error, c, "east_t_ice must lie in")
      if (allocated(error)) return
      c%obc = 'east = "prescribed"'//NL//"east_conc = 0.9"//NL
      call read_config_from_toml_string(nml_of(c), cfg)
      cfg%wind_stress_x = 0.0_wp
      call ice_config_check(cfg, msgs, n)
      call check(error, any(index(msgs(1:n), "needs [physics] wind_stress_x") > 0), "prescribed ice without its wind")
      if (allocated(error)) return
      c%obc = 'east = "zero_gradient"'//NL//'west = "zero_gradient"'//NL
      call expect(error, c, "[ocean.ice_obc] west is set but")
      if (allocated(error)) return
      c%east = "sponge"
      c%obc = 'east = "zero_gradient"'//NL
      call expect(error, c, "the outer face of a sponge is a wall")
      if (allocated(error)) return
      c%east = "open"
      c%ledger = .true.
      call read_config_from_toml_string(nml_of(c), cfg)
      cfg%ocean%ice_dyn%advection = "upwind"
      call ice_config_check(cfg, msgs, n)
      call check(error, any(index(msgs(1:n), "needs [ocean.ice_dyn] advection='remap'") > 0), "ledger with upwind")
      if (allocated(error)) return
      cfg%ocean%ice%ledger = .false.
      call ice_config_check(cfg, msgs, n)
      call check(error, n, 0, "upwind without the ledger is accepted")
      if (allocated(error)) return
      cfg%ocean%ice%scheme = "sis2"
      call ice_config_check(cfg, msgs, n)
      call check(error, any(index(msgs(1:n), "the SIS2 ice has no open edge") > 0), "SIS2 refused")
   end subroutine test_refusals

   ! ------------------------------------------------------------------
   ! ghosts and dynamics
   ! ------------------------------------------------------------------

   subroutine test_ghosts(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      real(wp) :: a_edge, worst_copy, worst_col
      integer :: ng, is, ie, js, je, i, j, n
      logical :: wet_open, dry_closed

      c%west = "open"
      c%north = "open"
      c%south = "open"
      c%tauy = 0.05_wp
      c%obc = 'west = "prescribed"'//NL//"west_conc = 0.3"//NL//"west_h_ice = 0.5"//NL// &
              'north = "zero_gradient"'//NL//'south = "closed"'//NL
      call run_case(error, e, c, 3)
      if (allocated(error)) return
      ng = e%grid%nghost
      is = ng + 1
      ie = ng + c%nx
      js = ng + 1
      je = ng + c%ny
      associate (s => e%state, ci => e%state%ice%cice)
         !$acc update self(s%ice_cgrid%hm)
         wet_open = all(s%ice_cgrid%hm(1:ng, js:je) == 1.0_wp) .and. all(s%ice_cgrid%hm(is:ie, je + 1:) == 1.0_wp)
         dry_closed = all(s%ice_cgrid%hm(is:ie, 1:ng) == 0.0_wp) .and. all(s%ice_cgrid%hm(ie + 1:, js:je) == 0.0_wp)
         call check(error, wet_open, "ghosts beyond the open edges are wet for the ice")
         if (allocated(error)) return
         call check(error, dry_closed, "ghosts beyond the closed and the wall edges are land")
         if (allocated(error)) return
         call ice_cice_refill(e)
         worst_copy = 0.0_wp
         do n = 1, ci%ncat
            do j = je + 1, je + ng
               do i = 1, ie
                  worst_copy = max(worst_copy, abs(ci%vicen(i, j, n) - ci%vicen(i, je, n)), &
                                   abs(ci%aicen(i, j, n) - ci%aicen(i, je, n)))
               end do
            end do
         end do
         call check(error, worst_copy == 0.0_wp, "north ghosts copy the edge row, the corner included")
         if (allocated(error)) return
         worst_col = 0.0_wp
         do j = js, je
            do i = 1, ng
               a_edge = sum(ci%aicen(i, j, :))
               worst_col = max(worst_col, abs(a_edge - 0.3_wp), abs(sum(ci%vicen(i, j, :)) - 0.15_wp), &
                               abs(ci%aice0(i, j) - 0.7_wp))
            end do
         end do
         call check(error, worst_col < 1.0e-14_wp, "west ghosts hold the prescribed column")
      end associate
      call finish_engine(e)
   end subroutine test_ghosts

   subroutine ice_cice_refill(engine)
      !! The production seam exchange and edge fill of the category state, pulled to the host.
      use rdb_ice_cice_hooks, only: ice_cice_post_enter
      type(ocean_engine_t), intent(inout), target :: engine

      call ice_cice_post_enter(engine%state, engine%grid)
      call pull_ice(engine)
   end subroutine ice_cice_refill

   subroutine solve_case(error, engine, c)
      !! The production ice dynamics alone, over an ocean at rest.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), intent(inout), target :: engine
      type(case_t), intent(in) :: c
      type(ice_dyn_c_cat_t) :: cat
      type(config_t) :: cfg
      integer :: n
      logical :: ok

      call make_engine(engine, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      associate (s => engine%state)
         s%ice%dync%strairxE = c%taux
         s%ice%dync%strairyN = c%tauy
         !$acc update self(s%ice%cice%aice)
         s%ice%cice%aice_init = s%ice%cice%aice
         !$acc update device(s%ice%dync%strairxE, s%ice%dync%strairyN, s%ice%cice%aice_init)
         cat%ncat = s%ice%cice%ncat
         cat%wind_on_faces = .true.
         cat%aice_init => s%ice%cice%aice_init
         cat%aicen => s%ice%cice%aicen
         cat%vicen => s%ice%cice%vicen
         do n = 1, 5
            call ice_dyn_c_step(engine%grid, s%metrics, s%coriolis_adv%f_corner, s%barotropic%b, s%ice_cgrid, s%ice, &
                                s%multilayer, s%bc, DT, cat=cat, fast=s%icec%fast)
         end do
      end associate
      call pull_ice(engine)
   end subroutine solve_case

   subroutine test_periodic(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ep, eo
      type(case_t) :: c
      real(wp) :: d_u, d_v, umax
      integer :: ng, k

      do k = 1, 2
         c = new_case()
         c%f0 = -1.4e-4_wp
         c%west = "periodic"
         c%east = "periodic"
         c%south = "periodic"
         c%north = "periodic"
         if (k == 2) then
            c%taux = 0.0_wp
            c%tauy = -0.1_wp
         end if
         call solve_case(error, ep, c)
         if (allocated(error)) return
         if (k == 1) then
            c%west = "open"
            c%east = "open"
            c%obc = 'west = "zero_gradient"'//NL//'east = "zero_gradient"'//NL
         else
            c%south = "open"
            c%north = "open"
            c%obc = 'south = "zero_gradient"'//NL//'north = "zero_gradient"'//NL
         end if
         call solve_case(error, eo, c)
         if (allocated(error)) return
         ng = ep%grid%nghost
         associate (a => ep%state%ice, b => eo%state%ice, i0 => ng + 1, i1 => ng + c%nx, j1 => ng + c%ny)
            umax = maxval(abs(a%u_ice(i0:i1 + 1, i0:j1))) + maxval(abs(a%v_ice(i0:i1, i0:j1 + 1)))
            d_u = maxval(abs(a%u_ice(i0:i1 + 1, i0:j1) - b%u_ice(i0:i1 + 1, i0:j1)))
            d_v = maxval(abs(a%v_ice(i0:i1, i0:j1 + 1) - b%v_ice(i0:i1, i0:j1 + 1)))
         end associate
         write (*, "(a,4es12.4)") "  periodic vs open: speed, du, dv", umax, d_u, d_v
         call finish_engine(ep)
         call finish_engine(eo)
         call check(error, umax > 0.02_wp, "the pack moves")
         if (allocated(error)) return
         call check(error, max(d_u, d_v) < 1.0e-13_wp, "open edges drift like the periodic pack")
         if (allocated(error)) return
      end do
   end subroutine test_periodic

   subroutine test_closed(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ec, eo, eu
      type(case_t) :: c
      real(wp) :: vc, vo, vu
      integer :: ng

      c%west = "open"
      c%east = "open"
      c%south = "periodic"
      c%north = "periodic"
      c%obc = 'west = "closed"'//NL//'east = "closed"'//NL
      call run_case(error, ec, c, 24)
      if (allocated(error)) return
      ng = ec%grid%nghost
      call check(error, all(ec%state%ice%u_ice(ng + 1, :) == 0.0_wp) .and. &
                 all(ec%state%ice%u_ice(ng + c%nx + 1, :) == 0.0_wp), "no ice crosses a closed edge")
      if (allocated(error)) return
      vc = ice_volume(ec)
      call check(error, sum(ec%state%ice%cice%vicen(ng + c%nx, ng + 4, :)) > &
                 1.05_wp*sum(ec%state%ice%cice%vicen(ng + 1, ng + 4, :)), "ice piles up at the closed edge")
      if (allocated(error)) return
      c%obc = 'west = "prescribed"'//NL//'east = "zero_gradient"'//NL
      call run_case(error, eo, c, 24)
      if (allocated(error)) return
      vo = ice_volume(eo)
      write (*, "(a,2es12.4)") "  mean thickness, closed and open:", vc, vo
      call check(error, vo < 0.992_wp*vc, "ice leaves through the open edge")
      if (allocated(error)) return
      c%advection = "upwind"
      call run_case(error, eu, c, 24)
      if (allocated(error)) return
      vu = ice_volume(eu)
      call finish_engine(eu)
      write (*, "(a,es12.4)") "  with the upwind advection:", vu
      call check(error, abs(vu - vo) < 0.1_wp*(vc - vo), "and as much of it with the upwind advection")
      call finish_engine(ec)
      call finish_engine(eo)
   end subroutine test_closed

   ! ------------------------------------------------------------------
   ! budget
   ! ------------------------------------------------------------------

   subroutine test_outflow(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c

      c%west = "open"
      c%east = "open"
      c%north = "open"
      c%tauy = 0.06_wp
      c%f0 = -1.4e-4_wp
      c%ledger = .true.
      c%obc = 'west = "prescribed"'//NL//'east = "zero_gradient"'//NL//'north = "zero_gradient"'//NL
      call run_case(error, e, c, 24)
      if (allocated(error)) return
      write (*, "(a,4es12.4)") "  left through the edges:", e%state%icec%ledger%cum_clip(7:10)
      call check_closure(error, e)
      if (allocated(error)) return
      call check(error, e%state%icec%ledger%cum_clip(7) > 0.0_wp .and. e%state%icec%ledger%cum_clip(8) > 0.0_wp, &
                 "ice and snow left through the open edges")
      call finish_engine(e)
   end subroutine test_outflow

   subroutine test_inflow(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e(4)
      type(case_t) :: c
      real(wp) :: prof(16, 4), left(4), scale
      integer :: k, m, ng, mid

      mid = 8
      do k = 1, 4
         c = new_case()
         c%conc = 0.0_wp
         c%taux = 0.0_wp
         c%tauy = 0.0_wp
         c%ledger = .true.
         c%south = "periodic"
         c%north = "periodic"
         c%west = "open"
         c%east = "open"
         if (k > 2) then
            c%south = "open"
            c%north = "open"
            c%west = "periodic"
            c%east = "periodic"
         end if
         select case (k)
         case (1)
            c%taux = 0.2_wp
            c%obc = col("west")//'east = "zero_gradient"'//NL
         case (2)
            c%taux = -0.2_wp
            c%obc = col("east")//'west = "zero_gradient"'//NL
         case (3)
            c%tauy = 0.2_wp
            c%obc = col("south")//'north = "zero_gradient"'//NL
         case (4)
            c%tauy = -0.2_wp
            c%obc = col("north")//'south = "zero_gradient"'//NL
         end select
         call run_case(error, e(k), c, 48)
         if (allocated(error)) return
         call check_closure(error, e(k))
         if (allocated(error)) return
         left(k) = e(k)%state%icec%ledger%cum_clip(7)
         ng = e(k)%grid%nghost
         do m = 1, 16
            select case (k)
            case (1)
               prof(m, k) = sum(e(k)%state%ice%cice%vicen(ng + m, ng + mid, :))
            case (2)
               prof(m, k) = sum(e(k)%state%ice%cice%vicen(ng + 17 - m, ng + mid, :))
            case (3)
               prof(m, k) = sum(e(k)%state%ice%cice%vicen(ng + mid, ng + m, :))
            case (4)
               prof(m, k) = sum(e(k)%state%ice%cice%vicen(ng + mid, ng + 17 - m, :))
            end select
         end do
         call finish_engine(e(k))
      end do
      write (*, "(a,4es12.4)") "  volume that left (negative: entered):", left
      write (*, "(a,8f8.4)") "  thickness from the edge inwards:", prof(1:8, 1)
      call check(error, all(left < 0.0_wp), "ice entered through every edge")
      if (allocated(error)) return
      call check(error, prof(1, 1) > 0.2_wp .and. prof(1, 1) > prof(6, 1), "a tongue of ice behind the edge")
      if (allocated(error)) return
      scale = maxval(prof(:, 1))
      do k = 2, 4
         call check(error, maxval(abs(prof(:, k) - prof(:, 1))) < 1.0e-9_wp*scale, "the four edges mirror each other")
         if (allocated(error)) return
         call check(error, abs(left(k) - left(1)) < 1.0e-9_wp*abs(left(1)), "with the same inflow")
         if (allocated(error)) return
      end do
   contains
      function col(edge) result(s)
         character(len=*), intent(in) :: edge
         character(len=:), allocatable :: s
         s = edge//' = "prescribed"'//NL//edge//"_conc = 0.8"//NL//edge//"_h_ice = 1.0"//NL//edge//"_h_snow = 0.1"//NL
      end function col
   end subroutine test_inflow

   subroutine test_landfast(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      integer :: ng

      c%west = "open"
      c%east = "open"
      c%obc = 'west = "prescribed"'//NL//"west_conc = 0.9"//NL//'east = "zero_gradient"'//NL
      c%more = "[ocean.ice_fast]"//NL//"enable = true"//NL//'berg_file = "'//F_BERG//'"'//NL
      call write_bergs(c)
      call run_case(error, e, c, 4)
      if (allocated(error)) return
      ng = e%grid%nghost
      associate (u => e%state%ice%u_ice)
         call check(error, all(u(ng + 1, ng + 5:ng + 8) == 0.0_wp) .and. &
                    all(u(ng + c%nx + 1, ng + 5:ng + 8) == 0.0_wp), "stopped cells close the edge")
         if (allocated(error)) return
         call check(error, all(u(ng + 1, ng + 11:ng + 14) > 1.0e-3_wp) .and. &
                    all(u(ng + c%nx + 1, ng + 11:ng + 14) > 1.0e-3_wp), "the rest of the edge stays open")
      end associate
      call finish_engine(e)
   end subroutine test_landfast

   subroutine write_bergs(c)
      !! Icebergs that hold the rows 5 to 8 of the two columns next to the west and the east edge.
      type(case_t), intent(in) :: c
      real(wp), allocatable :: f(:, :, :)
      integer :: nc, dx, dy, dt_, vt, vf, e

      allocate (f(c%nx, c%ny, 1), source=0.0_wp)
      f(1:2, 5:8, 1) = 0.5_wp/10000.0_wp
      f(c%nx - 1:c%nx, 5:8, 1) = 0.5_wp/10000.0_wp
      e = nf90_create(F_BERG, nf90_clobber, nc)
      if (e /= nf90_noerr) error stop "test_ice_obc: cannot create the input file"
      e = nf90_def_dim(nc, "x", c%nx, dx)
      e = nf90_def_dim(nc, "y", c%ny, dy)
      e = nf90_def_dim(nc, "time", 1, dt_)
      e = nf90_def_var(nc, "time", nf90_double, [dt_], vt)
      e = nf90_def_var(nc, "berg_lambda", nf90_double, [dx, dy, dt_], vf)
      e = nf90_enddef(nc)
      e = nf90_put_var(nc, vt, [0.0_wp])
      e = nf90_put_var(nc, vf, f)
      if (e /= nf90_noerr) error stop "test_ice_obc: cannot write the input file"
      e = nf90_close(nc)
   end subroutine write_bergs

   subroutine test_load(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e(7)
      type(config_t) :: cfg
      type(case_t) :: c
      real(wp) :: umax(7), t
      integer :: k, ng
      logical :: ok

      do k = 1, 7
         ! 1 to 4: the two radiation forms on each pair of edges; 5, 6: 1 and 2 with the edges at the unloaded level;
         ! 7: 1 with the atmosphere's pressure in the load, at the default `obc_p_ref` on the
         ! owned cells and zero in the ghosts, as the bulk forcing leaves it (set by hand: it needs forcing files)
         c = new_case()
         c%load = .true.
         c%conc = 0.95_wp
         c%taux = 0.0_wp
         if (mod(k, 2) == 1) then
            c%west = "open"
            c%east = "tidal"
            c%obc = 'west = "zero_gradient"'//NL//'east = "zero_gradient"'//NL
         else
            c%south = "open"
            c%north = "tidal"
            c%obc = 'south = "zero_gradient"'//NL//'north = "zero_gradient"'//NL
         end if
         if (k == 3 .or. k == 4) c%flather = "full"
         ! a uniform pressure under the ice moves nothing: the edges see the load above it
         c%p_const = merge(101325.0_wp, 0.0_wp, k == 3 .or. k == 4)
         if (k == 7) c%more = "atm_load = true"//NL
         call make_engine(e(k), cfg, nml_of(c), ok)
         call check(error, ok, "setup")
         if (allocated(error)) return
         if (k == 5 .or. k == 6) e(k)%state%bc%inverse_barometer = .false.
         if (k == 7) then
            associate (sf => e(k)%state%surface_flux)
               ng = e(k)%grid%nghost
               sf%p_surf_atm = 0.0_wp
               sf%p_surf_atm(ng + 1:ng + c%nx, ng + 1:ng + c%ny) = 101325.0_wp
               !$acc update device(sf%p_surf_atm)
            end associate
         end if
         t = 0.0_wp
         call advance(e(k), cfg, t, 6, ok)
         call check(error, ok, "steps")
         if (allocated(error)) return
         associate (ms => e(k)%state%multilayer)
            !$acc update self(ms%u_face_x_layer, ms%v_face_y_layer)
            ng = e(k)%grid%nghost
            umax(k) = max(maxval(abs(ms%u_face_x_layer(ng + 1:ng + c%nx + 1, ng + 1:ng + c%ny, :))), &
                          maxval(abs(ms%v_face_y_layer(ng + 1:ng + c%nx, ng + 1:ng + c%ny + 1, :))))
         end associate
         call finish_engine(e(k))
      end do
      write (*, "(a,7es12.4)") "  largest current, with and without the inverse barometer:", umax
      call check(error, all(umax(1:4) < 1.0e-3_wp), "the loaded ocean stays at rest")
      if (allocated(error)) return
      call check(error, umax(7) < 1.0e-3_wp, "the pressure of the atmosphere moves no water")
      if (allocated(error)) return
      call check(error, all(umax(5:6) > 50.0_wp*umax(1:2)), "without it the edges pour water in under the ice")
   end subroutine test_load

   ! ------------------------------------------------------------------
   ! restart
   ! ------------------------------------------------------------------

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
               !$acc update self(en%p2)
            else if (en%device_mapped .and. en%rank == 3) then
               !$acc update self(en%p3)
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

   subroutine test_restart(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: pass

      do pass = 1, 2
         call resume_case(error, pass == 2)
         if (allocated(error)) return
      end do
   end subroutine test_restart

   subroutine resume_case(error, from_file)
      !! 7 + 6 steps in one run and across a checkpoint; `from_file`: the prescribed ice varies in time.
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: from_file
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg
      type(case_t) :: c
      type(field_t), allocatable :: sa(:), sb(:)
      real(wp) :: t
      integer :: ierr
      logical :: ok

      c%west = "open"
      c%east = "open"
      c%north = "open"
      c%tauy = 0.06_wp
      c%f0 = -1.4e-4_wp
      c%ledger = .true.
      c%obc = 'west = "prescribed"'//NL//"west_conc = 0.8"//NL//'east = "zero_gradient"'//NL// &
              'north = "zero_gradient"'//NL
      if (from_file) then
         c%start_date = "2010-07-01"
         call write_edge(F_W, 1, c%ny, [0.0_wp, 5000.0_wp, 90000.0_wp], "seconds since 2010-07-01", varying=.true.)
         call write_edge(F_N, c%nx, 1, [4343.0_wp, 4345.0_wp, 4400.0_wp], "hours since 2010-01-01 00:00:00", varying=.true.)
         c%obc = 'west = "file"'//NL//'west_file = "'//F_W//'"'//NL//'east = "zero_gradient"'//NL// &
                 'north = "file"'//NL//'north_file = "'//F_N//'"'//NL
      end if
      call make_engine(ea, cfg, nml_of(c), ok)
      call check(error, ok, "setup, straight run")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(ea, cfg, t, 7, ok)
      call check(error, ok, "steps to the checkpoint")
      if (allocated(error)) return
      call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, F_RST, t, 7, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "checkpoint write")
      if (allocated(error)) return
      call advance(ea, cfg, t, 6, ok)
      call check(error, ok, "steps after the checkpoint")
      if (allocated(error)) return
      call take_snapshot(ea, sa)
      call finish_engine(ea)
      call make_engine(eb, cfg, nml_of(c), ok, restart_file=F_RST, t0=t)
      call check(error, ok, "setup, resumed run")
      if (allocated(error)) return
      call advance(eb, cfg, t, 6, ok)
      call check(error, ok, "steps, resumed run")
      if (allocated(error)) return
      call take_snapshot(eb, sb)
      call finish_engine(eb)
      call check_same(error, sa, sb, "the restart")
   end subroutine resume_case

   subroutine check_same(error, sa, sb, what)
      !! Two snapshots are equal bit for bit.
      type(error_type), allocatable, intent(out) :: error
      type(field_t), intent(in) :: sa(:), sb(:)
      character(len=*), intent(in) :: what
      integer :: e, i, j, k
      logical :: same

      call check(error, size(sa) == size(sb), "registry sizes")
      if (allocated(error)) return
      do e = 1, size(sa)
         same = .true.
         do k = 1, size(sa(e)%a, 3)
            do j = 1, size(sa(e)%a, 2)
               do i = 1, size(sa(e)%a, 1)
                  if (transfer(sa(e)%a(i, j, k), 0_int64) /= transfer(sb(e)%a(i, j, k), 0_int64)) same = .false.
               end do
            end do
         end do
         call check(error, same, trim(sa(e)%tag)//" differs after "//what)
         if (allocated(error)) return
      end do
   end subroutine check_same

   ! ------------------------------------------------------------------
   ! ice from files
   ! ------------------------------------------------------------------

   pure function edge_conc(l, m) result(a)
      !! Concentration of the varying file in cell `l` at record `m`: two gaps in the ice, moving with the record.
      integer, intent(in) :: l, m
      real(wp) :: a

      a = 0.1_wp*real(modulo(l + 2*m, 8), wp)
   end function edge_conc

   pure function edge_thick(l, m) result(h)
      !! Its thickness [m]: through three categories along the edge.
      integer, intent(in) :: l, m
      real(wp) :: h

      h = 0.3_wp + 0.15_wp*real(l, wp) + 0.1_wp*real(m, wp)
   end function edge_thick

   pure function edge_tsfc(l, m) result(t)
      !! Its surface temperature [degC].
      integer, intent(in) :: l, m
      real(wp) :: t

      t = -5.0_wp - 0.2_wp*real(l, wp) - real(m, wp)
   end function edge_tsfc

   subroutine write_edge(path, n1, n2, time, units, varying, calendar)
      !! An edge file: the varying ice, or concentration 0.5, thickness 1 m, snow 0.25 m, -10 degC.
      character(len=*), intent(in) :: path, units
      integer, intent(in) :: n1, n2
      real(wp), intent(in) :: time(:)
      logical, intent(in) :: varying
      character(len=*), intent(in), optional :: calendar
      real(wp), allocatable :: f(:, :, :, :)
      integer :: nc, dx, dy, dt_, vt, v(4), e, l, m, i, j

      allocate (f(n1, n2, size(time), 4))
      do m = 1, size(time)
         do j = 1, n2
            do i = 1, n1
               l = max(i, j)
               f(i, j, m, 1) = 0.5_wp
               f(i, j, m, 2) = 0.5_wp
               f(i, j, m, 3) = 0.125_wp
               f(i, j, m, 4) = -10.0_wp
               if (.not. varying) cycle
               f(i, j, m, 1) = edge_conc(l, m)
               f(i, j, m, 2) = edge_conc(l, m)*edge_thick(l, m)
               f(i, j, m, 3) = 0.1_wp*edge_conc(l, m)
               f(i, j, m, 4) = edge_tsfc(l, m)
            end do
         end do
      end do
      e = nf90_create(path, nf90_clobber, nc)
      if (e /= nf90_noerr) error stop "test_ice_obc: cannot create an edge file"
      e = nf90_def_dim(nc, "x", n1, dx)
      e = nf90_def_dim(nc, "y", n2, dy)
      e = nf90_def_dim(nc, "time", size(time), dt_)
      e = nf90_def_var(nc, "time", nf90_double, [dt_], vt)
      e = nf90_put_att(nc, vt, "units", units)
      if (present(calendar)) e = nf90_put_att(nc, vt, "calendar", calendar)
      e = nf90_def_var(nc, "aice", nf90_double, [dx, dy, dt_], v(1))
      e = nf90_def_var(nc, "hi", nf90_double, [dx, dy, dt_], v(2))
      e = nf90_def_var(nc, "hs", nf90_double, [dx, dy, dt_], v(3))
      e = nf90_def_var(nc, "Tsfc", nf90_double, [dx, dy, dt_], v(4))
      e = nf90_enddef(nc)
      e = nf90_put_var(nc, vt, time)
      do m = 1, 4
         e = nf90_put_var(nc, v(m), f(:, :, :, m))
         if (e /= nf90_noerr) error stop "test_ice_obc: cannot write an edge file"
      end do
      e = nf90_close(nc)
   end subroutine write_edge

   subroutine test_file_constant(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb, ec
      type(case_t) :: c
      type(field_t), allocatable :: sa(:), sb(:)
      character(len=:), allocatable :: head

      c%west = "open"
      c%north = "open"
      c%east = "open"
      c%taux = 0.1_wp
      c%tauy = -0.06_wp
      c%ledger = .true.
      head = 'east = "zero_gradient"'//NL
      c%obc = head//'west = "prescribed"'//NL//"west_conc = 0.5"//NL//"west_h_ice = 1.0"//NL//"west_h_snow = 0.25"//NL// &
              "west_t_ice = -10.0"//NL//'north = "prescribed"'//NL//"north_conc = 0.5"//NL//"north_h_ice = 1.0"//NL// &
              "north_h_snow = 0.25"//NL//"north_t_ice = -10.0"//NL
      call run_case(error, ea, c, 8)
      if (allocated(error)) return
      call take_snapshot(ea, sa)
      call finish_engine(ea)

      call write_edge(F_W, 1, c%ny, [0.0_wp, 86400.0_wp], "seconds", varying=.false.)
      call write_edge(F_N, c%nx, 1, [0.0_wp, 86400.0_wp], "seconds", varying=.false.)
      c%obc = head//'west = "file"'//NL//'west_file = "'//F_W//'"'//NL//'north = "file"'//NL//'north_file = "'//F_N//'"'//NL
      call run_case(error, eb, c, 8)
      if (allocated(error)) return
      call take_snapshot(eb, sb)
      call finish_engine(eb)
      call check_same(error, sa, sb, "reading the constant column from a file")
      if (allocated(error)) return

      ! one record, and the snow and the temperature from the keys of the edge
      deallocate (sb)
      call write_edge(F_W, 1, c%ny, [0.0_wp], "seconds", varying=.false.)
      call write_edge(F_N, c%nx, 1, [0.0_wp], "seconds", varying=.false.)
      c%obc = c%obc//'time_mode = "static"'//NL//'var_vsno = ""'//NL//'var_tsfc = ""'//NL// &
              "west_h_snow = 0.25"//NL//"west_t_ice = -10.0"//NL//"north_h_snow = 0.25"//NL//"north_t_ice = -10.0"//NL
      call run_case(error, ec, c, 8)
      if (allocated(error)) return
      call take_snapshot(ec, sb)
      call finish_engine(ec)
      call check_same(error, sa, sb, "a static file without snow and temperature")
   end subroutine test_file_constant

   subroutine test_file_time(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      real(wp) :: w, we, a, v, s, ts, worst
      integer :: ng, i, j, l, n
      logical :: one_slab

      ! t = 0 is noon of 1 January, half way between the records of 1 and 2 January 00:00
      c%start_date = "2010-01-01 12:00:00"
      c%west = "open"
      c%south = "open"
      c%east = "open"
      call write_edge(F_E, 1, c%ny, [-1.0_wp, 1.5_wp], "days since 2010-01-01", varying=.true.)
      call write_edge(F_W, 1, c%ny, [14609.0_wp, 14610.0_wp, 14611.0_wp], "days since 1970-01-01 00:00:00", varying=.true.)
      call write_edge(F_N, c%nx, 1, [350640.0_wp, 350664.0_wp], "hours since 1970-01-01", varying=.true., calendar="GREGORIAN")
      c%obc = 'west = "file"'//NL//'west_file = "'//F_W//'"'//NL//'south = "file"'//NL//'south_file = "'//F_N//'"'//NL// &
              'east = "file"'//NL//'east_file = "'//F_E//'"'//NL
      c%t_end = 43200.0_wp
      call run_case(error, e, c, 4)
      if (allocated(error)) return
      ng = e%grid%nghost
      worst = 0.0_wp
      one_slab = .true.
      associate (ci => e%state%ice%cice)
         ! the ghosts hold the ice of the start of the last step
         w = (43200.0_wp + 3.0_wp*DT)/86400.0_wp
         we = (1.5_wp + 3.0_wp*DT/86400.0_wp)/2.5_wp
         do j = ng + 1, ng + c%ny
            l = j - ng
            a = (1.0_wp - w)*edge_conc(l, 2) + w*edge_conc(l, 3)
            v = (1.0_wp - w)*edge_conc(l, 2)*edge_thick(l, 2) + w*edge_conc(l, 3)*edge_thick(l, 3)
            do i = 1, ng
               worst = max(worst, abs(sum(ci%aicen(i, j, :)) - a), abs(sum(ci%vicen(i, j, :)) - v), &
                           abs(ci%aice0(i, j) - (1.0_wp - a)))
               ts = (1.0_wp - w)*edge_tsfc(l, 2) + w*edge_tsfc(l, 3)
               s = 0.1_wp*a
               do n = 1, ci%ncat
                  if (ci%aicen(i, j, n) > 0.0_wp) worst = max(worst, abs(ci%Tsfcn(i, j, n) - ts), &
                                                              abs(ci%vsnon(i, j, n) - s))
                  if (ci%aicen(i, j, n) > 0.0_wp) one_slab = one_slab .and. &
                                                             ci%vicen(i, j, n) >= ci%hin_max(n - 1)*ci%aicen(i, j, n) .and. &
                                                             ci%vicen(i, j, n) < ci%hin_max(n)*ci%aicen(i, j, n)
               end do
            end do
            a = (1.0_wp - we)*edge_conc(l, 1) + we*edge_conc(l, 2)
            do i = ng + c%nx + 1, 2*ng + c%nx
               worst = max(worst, abs(sum(ci%aicen(i, j, :)) - a))
            end do
         end do
         do j = 1, ng
            do i = ng + 1, ng + c%nx
               l = i - ng
               a = (1.0_wp - w)*edge_conc(l, 1) + w*edge_conc(l, 2)
               worst = max(worst, abs(sum(ci%aicen(i, j, :)) - a))
            end do
            worst = max(worst, abs(sum(ci%aicen(ng, j, :)) - sum(ci%aicen(ng + 1, j, :))))
         end do
      end associate
      call finish_engine(e)
      call check(error, worst < 1.0e-9_wp, "the ghosts hold the ice of the file at the time of the step")
      if (allocated(error)) return
      call check(error, one_slab, "each slab is in the category of its thickness")
      if (allocated(error)) return

      ! cyclic: records at 300 s and 900 s of a cycle of 1200 s, so 1800 s is 600 s, half way between them
      c = new_case()
      c%west = "open"
      c%obc = 'west = "file"'//NL//'west_file = "'//F_W//'"'//NL//'time_mode = "cyclic"'//NL//"cycle_period = 1200.0"//NL
      call write_edge(F_W, 1, c%ny, [300.0_wp, 900.0_wp], "seconds", varying=.true.)
      call run_case(error, e, c, 4)
      if (allocated(error)) return
      worst = 0.0_wp
      do l = 1, c%ny
         worst = max(worst, abs(sum(e%state%ice%cice%aicen(1, ng + l, :)) - 0.5_wp*(edge_conc(l, 1) + edge_conc(l, 2))))
      end do
      call finish_engine(e)
      call check(error, worst < 1.0e-9_wp, "a cyclic file repeats")
   end subroutine test_file_time

   subroutine test_file_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      type(config_t) :: cfg
      character(len=:), allocatable :: file_line
      integer(int64) :: nbad
      integer :: ierr, k
      logical :: ok

      c%west = "open"
      file_line = 'west = "file"'//NL//'west_file = "'//F_W//'"'//NL
      c%obc = 'west = "file"'//NL
      call expect(error, c, "west = 'file' needs west_file")
      if (allocated(error)) return
      c%obc = 'west = "prescribed"'//NL//'west_file = "x.nc"'//NL
      call expect(error, c, "west_file is set but west is not 'file'")
      if (allocated(error)) return
      c%obc = file_line//'time_mode = "cyclic"'//NL
      call expect(error, c, "needs cycle_period > 0")
      if (allocated(error)) return
      c%obc = file_line//'var_vice = ""'//NL
      call expect(error, c, "must name variables")
      if (allocated(error)) return
      c%obc = file_line
      call expect(error, c, "")
      if (allocated(error)) return
      do k = 1, 6
         select case (k)
         case (1)      ! another grid
            call write_edge(F_W, 1, c%ny + 1, [0.0_wp, 86400.0_wp], "seconds", varying=.false.)
         case (2)      ! one record, not declared static
            call write_edge(F_W, 1, c%ny, [0.0_wp], "seconds", varying=.false.)
         case (3)      ! a dated axis of another calendar
            c%start_date = "2010-01-01"
            call write_edge(F_W, 1, c%ny, [0.0_wp, 1.0_wp], "days since 2010-01-01", varying=.false., calendar="noleap")
         case (4)      ! a reference date that cannot be read
            call write_edge(F_W, 1, c%ny, [0.0_wp, 9.0_wp], "days since 2010-01-01T00:00:00", varying=.false.)
         case (5)      ! ends before the run
            call write_edge(F_W, 1, c%ny, [0.0_wp, 0.5_wp], "days since 2010-01-01", varying=.false.)
         case default  ! the axis across the edge is not 1 cell
            call write_edge(F_W, c%nx, c%ny, [0.0_wp, 86400.0_wp], "seconds", varying=.false.)
         end select
         call read_config_from_toml_string(nml_of(c), cfg, ierr=ierr)
         call engine_setup(e, cfg, ierr)
         call check(error, ierr /= OCEAN_STATUS_OK, "an unusable edge file was accepted")
         if (allocated(error)) return
         call engine_teardown(e)
      end do

      c = new_case()
      c%west = "open"
      c%obc = file_line
      call write_edge(F_W, 1, c%ny, [0.0_wp, 86400.0_wp], "seconds", varying=.false.)
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      associate (s => e%state, l => e%state%icec%obc%line(1))
         l%a = 0.5_wp
         l%v = 0.5_wp
         l%s = 0.1_wp
         l%t = -10.0_wp
         l%a(3) = 50.0_wp       ! per cent
         l%t(5) = 263.0_wp      ! kelvins
         l%v(7) = 1.0e30_wp     ! a fill value
         l%s(9) = -0.5_wp
         !$acc update device(l%a, l%v, l%s, l%t)
         call ice_obc_line_build(s%icec%obc, e%grid, s%ice%cice, s%ice_cgrid%hm, nbad)
         !$acc update self(l%aicen, l%qicen, l%aice0)
         call check(error, nbad == 4_int64, "the values that are no ice state are counted")
         if (.not. allocated(error)) then
            call check(error, all(l%aicen(3, :) == 0.0_wp) .and. l%aice0(3, 1) == 1.0_wp, "a bad cell is open water")
         end if
         if (.not. allocated(error)) then
            call check(error, abs(sum(l%aicen(4, :)) - 0.5_wp) < 1.0e-15_wp, "the neighbours of a bad cell keep their ice")
         end if
         if (.not. allocated(error)) call check(error, all(l%qicen < 0.0_wp), "the ice enthalpy is negative")
      end associate
      call finish_engine(e)
   end subroutine test_file_refusals

end module test_ice_obc
