!! SERIAL (single-rank, no MPI) engine drives for the two default-off tidal
!! forcing paths, neither of which any serial engine test reaches today:
!!
!!   * Equilibrium body-force tide, `[ocean.tides] enable = true`: the full
!!     configure path (`configure_ocean_tides` -> `parse_constituent_list` ->
!!     `tides_configure_astronomy` -> `tides_build_struct`) and the per-step
!!     `tides_update_eta_eq` call in the dyn. It needs lat/lon (cartesian is
!!     refused), so it runs a small spherical box (the CICE engine tests'
!!     `[ocean.grid]` recipe) with scalar SAL, 18.6-yr nodal corrections and
!!     a comma-separated constituent list (the comma normalizer). All edges
!!     are walls, so the closed mass budget must balance.
!!   * Open-boundary tidal edge, `[ocean.bc] west = "tidal"`: two
!!     constituents at the exact catalog M2/S2 `west_tidal_omega` (nodal
!!     matching is by omega within 1e-4 relative and fails loud on a miss),
!!     `east = "open"`, `obc_tidal_nodal = true` (`configure_obc_edge_nodal`
!!     in `rdb_ocean_setup_bc`), `radiation_scheme = "orlanski"` and
!!     `flather_form = "full"`. The edge PUMPS real mass, so the case checks
!!     every console total is finite but not the closed-budget ceiling.
!!
!! Both are completes-and-finite smokes on the budget-sponge exemplar's run
!! idiom (`test_ocean_budget_periodic_sponge_serial.F90`): 3 outer steps,
!! then a finite reproducing-sum console snapshot. The kernel math is
!! unit-tested in `test_ocean_tidal_forcing.F90`; these cases cover the
!! wiring, configure-time parsing and per-step consumption at engine scale.
module test_ocean_tides_serial
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_console_stats, only: console_stats_t, console_snapshot_t
   use rdb_ocean_console_stats, only: ocean_console_stats_report
   use rdb_ocean_budgets, only: ocean_budget_stage_weight
   use rdb_ocean_dyn, only: SPLIT_SCHEME_PRED_CORR
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_ocean_tides_serial_tests

   integer, parameter :: NX_G = 12
   integer, parameter :: NY_G = 10
   integer, parameter :: N_STEPS = 3
   real(wp), parameter :: DT = 900.0_wp
   real(wp), parameter :: MASS_OUT_CEILING = 1.0e-2_wp
      !! Same toolchain-portable smoke ceiling as the budget-sponge exemplar
      !! (two-plus orders of magnitude above its measured noise floor).  Only
      !! the all-wall body-tide case is held to it.

   logical :: comm_inited = .false.

contains

   subroutine collect_ocean_tides_serial_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("body_tide_spherical_completes_finite", &
                               test_body_tide_spherical), &
                  new_unittest("obc_tidal_orlanski_completes_finite", &
                               test_obc_tidal_orlanski), &
                  new_unittest("tide_constituent_list_refusals", test_list_refusals) &
                  ]
   end subroutine collect_ocean_tides_serial_tests

   subroutine ensure_comm()
      !! Same reasoning as the budget-sponge exemplar: on an
      !! `RDB_ENABLE_MPI=ON` build the first collective in `engine_setup` /
      !! `ocean_console_stats_report` hits `MPI_Comm_f2c` before `MPI_Init`
      !! without this.  No-op-equivalent on the single-rank backend.
      !! Finalised by the shared per-test main.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   function body_tide_nml() result(nml)
      !! Small spherical box (the CICE engine tests' `[ocean.grid]`
      !! recipe: dx/dy in degrees, planetary Coriolis from latitude) with
      !! the equilibrium body tide on: scalar SAL, nodal corrections, a
      !! comma-separated 3-constituent list and explicit reference dates.
      !! All four edges are walls and the wind is off, so the tide is the
      !! only forcing and no boundary flux can unbalance the mass budget.
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: snx, sny

      write (snx, '(i0)') NX_G
      write (sny, '(i0)') NY_G
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 2700.0"//NL// &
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
            'split_scheme = "pred_corr"'//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.tides]"//NL// &
            "enable = true"//NL// &
            "use_sal = true"//NL// &
            "beta_sal = 0.1"//NL// &
            "add_nodal = true"//NL// &
            'constituents = "M2, S2, K1"'//NL// &
            'ref_date = "2000-01-01"'//NL// &
            'nodal_ref_date = "2001-06-01"'//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = "//trim(snx)//NL// &
            "ny = "//trim(sny)//NL// &
            "nghost = 3"//NL// &
            "dx = 0.25"//NL// &
            "dy = 0.25"//NL// &
            "[ocean.grid]"//NL// &
            'grid_config = "spherical"'//NL// &
            "lon_west = 20.0"//NL// &
            "lat_south = -30.0"//NL// &
            "rad_earth = 6.371e6"//NL// &
            'coriolis_scheme = "planetary"'//NL// &
            "[physics]"//NL// &
            "wind_stress_x = 0.0"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "flat"'//NL// &
            "max_depth = 500.0"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function body_tide_nml

   function obc_tidal_nml() result(nml)
      !! Cartesian channel with a tidal west edge and an open east edge:
      !! two constituents at the exact catalog M2/S2 omegas (the nodal
      !! correction resolves constituents by omega, rel tol 1e-4), the
      !! nodal/astronomical correction baked into the edge phases, and the
      !! default-off Orlanski radiation scheme + full Flather form riding
      !! along (both are plain `[ocean.bc]` branches no serial engine case
      !! reaches).  A tidal edge pumps real mass through the boundary, so
      !! this case is NOT held to the closed-budget ceiling.
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: snx, sny

      write (snx, '(i0)') NX_G
      write (sny, '(i0)') NY_G
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 2700.0"//NL// &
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
            'split_scheme = "pred_corr"'//NL// &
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
            "dx = 20000.0"//NL// &
            "dy = 20000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.05"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "seamount"'//NL// &
            "max_depth = 2000.0"//NL// &
            "edge_depth = 1500.0"//NL// &
            "slope_scale = 60000.0"//NL// &
            "[ocean.bc]"//NL// &
            'west = "tidal"'//NL// &
            "west_n_tidal = 2"//NL// &
            "west_tidal_amp = [0.4, 0.2]"//NL// &
            "west_tidal_phase = [0.0, 1.57]"//NL// &
            "west_tidal_omega = [1.4051890e-4, 1.4544410e-4]"//NL// &
            'east = "open"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "obc_tidal_nodal = true"//NL// &
            'radiation_scheme = "orlanski"'//NL// &
            'flather_form = "full"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function obc_tidal_nml

   subroutine test_list_refusals(error)
      !! A repeated constituent would count twice in the forcing, and a list longer
      !! than the catalog would run off the end of its array. Both are refused, as
      !! is an unknown name that starts like a known one.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: GOOD = '"M2, S2, K1"'
      character(len=40), parameter :: BAD(3) = [character(len=40) :: &
                                                "M2, S2, m2", "M2, MFM", "M2 M2 M2 M2 M2 M2 M2 M2 M2 M2 M2 M2"]
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      character(len=:), allocatable :: nml
      integer :: n, at, ierr

      call ensure_comm()
      do n = 1, size(BAD)
         nml = body_tide_nml()
         at = index(nml, GOOD)
         nml = nml(1:at - 1)//'"'//trim(BAD(n))//'"'//nml(at + len(GOOD):)
         call read_config_from_toml_string(nml, cfg, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
         call check(error, at > 0 .and. ierr == OCEAN_STATUS_OK, "refused before the list is read")
         if (allocated(error)) return
         call engine_setup(engine, cfg, ierr)
         call check(error, ierr /= OCEAN_STATUS_OK, "accepted: "//trim(BAD(n)))
         call engine_teardown(engine)
         if (allocated(error)) return
      end do
   end subroutine test_list_refusals

   subroutine run_case(nml, ok, snap)
      !! Configure a real single-rank engine from a TOML case, step
      !! N_STEPS, and capture the EFP-reduced console snapshot exactly as
      !! the console does.  `ok` folds completion AND finiteness of every
      !! console total: the reproducing sums read back any NaN that leaked
      !! into a prognostic field.
      character(len=*), intent(in) :: nml
      logical, intent(out) :: ok
      type(console_snapshot_t), intent(out) :: snap
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      type(console_stats_t) :: cstats
      integer :: ierr, n
      real(wp) :: t

      ok = .false.
      call ensure_comm()
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(engine, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)

      t = 0.0_wp
      ierr = OCEAN_STATUS_OK
      do n = 1, N_STEPS
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT
      end do
      if (ierr == OCEAN_STATUS_OK) then
         call ocean_console_stats_report(cstats, engine%grid, engine%state%metrics, &
                                         engine%state%multilayer, t, DT, N_STEPS, &
                                         compute_rank=0, reproducing_sums=.true., &
                                         budget_stage_weight=ocean_budget_stage_weight( &
                                         engine%state%dyn%split_scheme == SPLIT_SCHEME_PRED_CORR), &
                                         snapshot=snap)
         ok = ieee_is_finite(snap%total_mass) .and. ieee_is_finite(snap%total_ke) .and. &
              ieee_is_finite(snap%total_salt) .and. ieee_is_finite(snap%total_heat) .and. &
              ieee_is_finite(snap%budget%mass_out)
      end if
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine run_case

   subroutine assert_snapshot(error, ok, snap, label, budget_closed)
      !! Shared completes-and-finite assertions.  `budget_closed` selects
      !! the closed-budget `mass_out` ceiling: only all-wall cases are held
      !! to it -- an open/tidal boundary's raw out term is physical flux.
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: ok
      type(console_snapshot_t), intent(in) :: snap
      character(len=*), intent(in) :: label
      logical, intent(in) :: budget_closed

      call check(error, ok, &
                 label//" run failed to complete, or a console total is non-finite")
      if (allocated(error)) return
      if (budget_closed) then
         call check(error, abs(snap%budget%mass_out) <= MASS_OUT_CEILING, &
                    label//" mass_out exceeded the toolchain-portable smoke ceiling")
         if (allocated(error)) return
      end if
      call check(error, snap%total_ke >= 0.0_wp, &
                 label//" total_ke must be finite and non-negative")
   end subroutine assert_snapshot

   subroutine test_body_tide_spherical(error)
      type(error_type), allocatable, intent(out) :: error
      type(console_snapshot_t) :: snap
      logical :: ok

      call run_case(body_tide_nml(), ok, snap)
      call assert_snapshot(error, ok, snap, "body-tide spherical box:", .true.)
   end subroutine test_body_tide_spherical

   subroutine test_obc_tidal_orlanski(error)
      type(error_type), allocatable, intent(out) :: error
      type(console_snapshot_t) :: snap
      logical :: ok

      call run_case(obc_tidal_nml(), ok, snap)
      call assert_snapshot(error, ok, snap, "tidal-OBC orlanski channel:", .false.)
   end subroutine test_obc_tidal_orlanski

end module test_ocean_tides_serial
