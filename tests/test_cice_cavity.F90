!! CICE-port sea ice beside an ice-shelf cavity (`[ocean.ice] scheme = "cice"` with `[ocean.cavity_dyn]` and
!! `[ocean.cavity_melt]`), stepped through the production `engine_*` sequence on one rank.
!!
!! The rule under test: the shelf is ocean to the ocean model and LAND to the sea ice.
!!
!! Geometry: a closed 24 x 16 box (400 m, 20 km cells) with a flat 100 m draft over its south-west 8 x 10 cells
!! (an x-face front, a y-face front, one convex corner). The wind presses the sea ice onto both.
!!
!! Cases (each names the mutation that trips it):
!!   * `mask_closes_shelf`   the ice masks are the ocean's times the shelf: drop the cover from `hm`.
!!   * `drift_*`             after ice has piled up on the front nothing of the ice (state, velocity, exchange
!!                           fields, implicit drag) and no wind is under the shelf: drop the cover from the
!!                           ice mask, from the melt potential, from the import or from the stress hand-off.
!!   * `periodic_seam`       a shelf across the seam runs as one inside the domain: leave the mask's ghosts
!!                           open (neither filled from the cover nor wrapped).
!!   * `budgets_*`           heat, salt and mass close over ocean + sea ice + shelf: any hand-over counted
!!                           twice, lost, or delivered under the shelf. `_frazil` starts supercooled;
!!                           `_mass*` give the meltwater as volume, without and with the sea-level sink.
!!   * `supercooled_*`       supercooled water under the shelf fills no frazil bank and is not clamped; the melt
!!                           solve freezes it: hand the frazil kernel the ocean's wet mask.
!!   * `bulk_atmosphere*`    prescribed atmosphere + bulk formulae everywhere: the ocean under the shelf gets
!!                           the shelf's heat and salt only: drop the cover from the stress blend, from
!!                           `sw_net` (formed every step under `_ratio1`) or from the flux assembler.
!!   * `restart_*`           stop and restart equals the continuous run bit for bit; a file with ice under the shelf fails.
!!   * `config`              CICE + cavity is accepted, SIS2 + cavity and more than one rank are refused.
module test_cice_cavity
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_state, only: ocean_state_restart_write, ocean_state_build_restart_registry
   use rdb_ocean_restart, only: restart_registry_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_error_ring, only: error_ring_clear, error_ring_count, error_ring_get
   use rdb_ocean_budgets, only: ocean_budget_stage_weight
   use rdb_ocean_dyn, only: SPLIT_SCHEME_PRED_CORR
   use rdb_io_netcdf, only: nc_create_file, nc_close, nc_def_dim, nc_def_var_3d, rdb_def_var_1d, nc_enddef, &
                            rdb_put_var_1d
   use netcdf, only: nf90_put_var
   use rdb_ocean_console_stats, only: compute_total_h, compute_total_tracer
   use rdb_eos, only: eos_freezing_point
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ice_ledger, only: ice_ledger_mirror_t, ICE_LEDGER_WATER, ICE_LEDGER_SALT, ICE_LEDGER_HEAT
   use rdb_ice_thickness, only: ICE_FERRMAX
   use test_cice_synth_atm, only: write_synth_atm, remove_synth_atm
   implicit none
   private

   public :: collect_cice_cavity_tests

   real(wp), parameter :: DT = 600.0_wp
   integer, parameter :: RATIO = 2
      !! `[ocean.vmix] dt_therm_ratio` of every case but `bulk_atmosphere_ratio1`.
   real(wp), parameter :: FLW_UNI = 180.0_wp
      !! Uniform downward longwave [W/m2] of the atmosphere over the ice.
   character(len=*), parameter :: FN = "test_cice_cavity_rt.nc", FN_DRAFT = "test_cice_cavity_draft.nc"
   character(len=*), parameter :: FN_ATM = "test_cice_cavity_atm.nc", FN_LST = "test_cice_cavity_atm.lst"
   integer, parameter :: MAXF = 300
   logical, save :: comm_inited = .false.
      !! One-shot guard for the comm env bring-up (shared per-test main finalises it).

   type :: field_t
      character(len=64) :: tag = ""
      real(wp), allocatable :: a(:, :, :)
   end type field_t

   type :: snapshot_t
      integer :: n = 0
      type(field_t) :: f(MAXF)
   end type snapshot_t

contains

   subroutine collect_cice_cavity_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("config", test_config), &
                  new_unittest("mask_closes_shelf", test_mask), &
                  new_unittest("drift_remap", test_drift_remap), &
                  new_unittest("drift_upwind", test_drift_upwind), &
                  new_unittest("periodic_seam", test_periodic_seam), &
                  new_unittest("budgets_remap", test_budgets_remap), &
                  new_unittest("budgets_upwind", test_budgets_upwind), &
                  new_unittest("budgets_frazil", test_budgets_frazil), &
                  new_unittest("budgets_mass", test_budgets_mass), &
                  new_unittest("budgets_mass_compensated", test_budgets_mass_comp), &
                  new_unittest("supercooled_surface", test_supercooled_surface), &
                  new_unittest("supercooled_column", test_supercooled_column), &
                  new_unittest("bulk_atmosphere", test_bulk_atmosphere), &
                  new_unittest("bulk_atmosphere_ratio1", test_bulk_atmosphere_ratio1), &
                  new_unittest("restart_round_trip", test_restart), &
                  new_unittest("restart_ice_refused", test_restart_ice_refused) &
                  ]
   end subroutine collect_cice_cavity_tests

   ! ------------------------------------------------------------------
   ! input and engine plumbing
   ! ------------------------------------------------------------------

   function case_nml(adv, temp, conc, ice_keys, scheme, cavity, melt) result(nml)
      !! The case text. `scheme` "cice" (default) or "sis2"; `cavity`, `melt` default `.true.`.
      character(len=*), intent(in) :: adv
         !! `[ocean.ice_dyn] advection`.
      character(len=*), intent(in) :: temp
         !! Uniform initial ocean temperature [degC].
      character(len=*), intent(in) :: conc
         !! Initial ice concentration outside the shelf ("0.0": no ice).
      character(len=*), intent(in), optional :: ice_keys
         !! Extra `[ocean.ice]` lines.
      character(len=*), intent(in), optional :: scheme
      logical, intent(in), optional :: cavity, melt
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=:), allocatable :: ice
      logical :: sis2, with_cavity, with_melt

      sis2 = .false.
      if (present(scheme)) sis2 = scheme == "sis2"
      with_cavity = .true.
      if (present(cavity)) with_cavity = cavity
      with_melt = with_cavity
      if (present(melt)) with_melt = melt

      if (sis2) then
         ice = "[ocean.ice]"//NL//"enable = true"//NL//'scheme = "sis2"'//NL// &
               "ncat = 5"//NL//"nk_ice = 2"//NL
      else
         ice = "[ocean.ice]"//NL//"enable = true"//NL//'scheme = "cice"'//NL// &
               "ncat = 5"//NL//"nilyr = 4"//NL//"hfreeze = 10.0"//NL// &
               "dynamics = true"//NL//"transport = true"//NL
         if (present(ice_keys)) ice = ice//ice_keys
         ice = ice//"[ocean.ice_thermo]"//NL//"update_ocn_f = true"//NL// &
               "[ocean.ice_dyn]"//NL//'advection = "'//adv//'"'//NL//"ndte = 40"//NL// &
               "[ocean.ice_atm]"//NL//"uni_tas = 255.0"//NL//"uni_rlds = 180.0"//NL// &
               "uni_uas = -14.0"//NL//"uni_vas = -10.0"//NL
      end if
      ice = ice//"[ocean.ice_ic]"//NL
      if (conc == "0.0") then
         ice = ice//'conc_config = "zero"'//NL
      else
         ice = ice//'conc_config = "uniform"'//NL
      end if
      ice = ice//"h_ice = 1.0"//NL//"conc = "//conc//NL//"h_snow = 0.1"//NL//"t_ice = -8.0"//NL

      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[time]"//NL//"t_end = 864000.0"//NL//"dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 4"//NL// &
            "[tracer]"//NL//"initial_temperature = "//temp//NL//"initial_salinity = 34.0"//NL// &
            "T_init_surface = "//temp//NL//"T_init_bottom = "//temp//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[grid]"//NL//"nx = 24"//NL//"ny = 16"//NL//"nghost = 3"//NL// &
            "dx = 20000.0"//NL//"dy = 20000.0"//NL// &
            "[physics]"//NL//"coriolis_f = -1.4e-4"//NL// &
            "wind_stress_x = -0.1"//NL//"wind_stress_y = -0.06"//NL// &
            "[vcoord]"//NL//'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = 400.0"//NL// &
            "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL//"enable_components = true"//NL// &
            "[ocean.vmix]"//NL//"dt_therm_ratio = 2"//NL// &
            "[ocean.pgf]"//NL//'form = "fv_mom6"'//NL//"p_top_in_bc = true"//NL// &
            "[ocean.eos]"//NL//'eos = "linear"'//NL//'tfreeze_set = "isomip"'//NL// &
            "[ocean.bc]"//NL//'west = "wall"'//NL//'east = "wall"'//NL// &
            'south = "wall"'//NL//'north = "wall"'//NL// &
            "[output]"//NL//"output_to_file = false"//NL//ice
      if (with_cavity) nml = nml// &
                             "[ocean.cavity_dyn]"//NL//"enable = true"//NL//'draft_config = "linear"'//NL// &
                             "draft_depth = 100.0"//NL//"draft_slope = 0.0"//NL//"draft_x0 = 0.0"//NL// &
                             "draft_x1 = 160000.0"//NL//"draft_y1 = 200000.0"//NL//"h_min_cavity = 50.0"//NL// &
                             "[ocean.tdrag]"//NL//"enable = true"//NL//'form = "quadratic"'//NL//"cd = 2.5e-3"//NL
      if (with_melt) nml = nml// &
                           "[ocean.cavity_melt]"//NL//"enable = true"//NL//'exchange_law = "const_gamma"'//NL// &
                           "gamma_t = 2.2e-2"//NL//"gamma_s = -1.0"//NL//"cdrag_top = 2.5e-3"//NL// &
                           "s_ice = 0.0"//NL//"far_field_depth = 10.0"//NL
   end function case_nml

   subroutine remove_file(path)
      character(len=*), intent(in) :: path
      integer :: u, stat
      open (newunit=u, file=path, status="old", iostat=stat)
      if (stat == 0) close (u, status="delete")
   end subroutine remove_file

   subroutine ensure_comm()
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   subroutine make_engine(engine, cfg, nml, ok, restart_file, t0, step0)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      character(len=*), intent(in) :: nml
      logical, intent(out) :: ok
      character(len=*), intent(in), optional :: restart_file
      real(wp), intent(out), optional :: t0
      integer, intent(out), optional :: step0
      integer :: ierr

      ok = .false.
      call ensure_comm()
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr=ierr)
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

   ! ------------------------------------------------------------------
   ! nothing under the shelf
   ! ------------------------------------------------------------------

   pure function abs_or_huge(x) result(r)
      !! `|x|`, or `huge` when `x` is not finite, so a NaN cannot pass a `max`.
      real(wp), intent(in) :: x
      real(wp) :: r
      if (ieee_is_finite(x)) then
         r = abs(x)
      else
         r = huge(1.0_wp)
      end if
   end function abs_or_huge

   pure function covered_max_2d(cover, a) result(m)
      !! Largest `|a|` over the covered cells, ghosts included.
      real(wp), intent(in) :: cover(:, :), a(:, :)
      real(wp) :: m
      integer :: i, j
      m = 0.0_wp
      do j = 1, size(cover, 2)
         do i = 1, size(cover, 1)
            if (cover(i, j) > 0.5_wp) m = max(m, abs_or_huge(a(i, j)))
         end do
      end do
   end function covered_max_2d

   pure function covered_max_3d(cover, a) result(m)
      real(wp), intent(in) :: cover(:, :), a(:, :, :)
      real(wp) :: m
      integer :: k
      m = 0.0_wp
      do k = 1, size(a, 3)
         m = max(m, covered_max_2d(cover, a(:, :, k)))
      end do
   end function covered_max_3d

   pure subroutine covered_face_max(cover, fx, fy, m)
      !! Largest `|fx|`, `|fy|` over the interior faces that touch a covered cell.
      real(wp), intent(in) :: cover(:, :), fx(:, :), fy(:, :)
      real(wp), intent(out) :: m
      integer :: i, j
      m = 0.0_wp
      do j = 1, size(cover, 2)
         do i = 2, size(cover, 1)
            if (max(cover(i - 1, j), cover(i, j)) > 0.5_wp) m = max(m, abs_or_huge(fx(i, j)))
         end do
      end do
      do j = 2, size(cover, 2)
         do i = 1, size(cover, 1)
            if (max(cover(i, j - 1), cover(i, j)) > 0.5_wp) m = max(m, abs_or_huge(fy(i, j)))
         end do
      end do
   end subroutine covered_face_max

   subroutine check_shelf_empty(error, engine, when)
      !! Exactly zero of every sea-ice field under the shelf, and no wind or ice stress on its faces.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), intent(inout), target :: engine
      character(len=*), intent(in) :: when
      real(wp) :: m
      integer :: ng

      !$acc update self(engine%state%ice%cice%aicen, engine%state%ice%cice%vicen, engine%state%ice%cice%vsnon)
      !$acc update self(engine%state%ice%cice%aice, engine%state%ice%cice%vice)
      !$acc update self(engine%state%ice%aice, engine%state%ice%vice, engine%state%ice%vsno)
      !$acc update self(engine%state%ice%u_ice, engine%state%ice%v_ice)
      !$acc update self(engine%state%ice%dync%lam_u, engine%state%ice%dync%lam_v)
      !$acc update self(engine%state%ice%frazil_heat, engine%state%ice%frzmlt, engine%state%ice%melt_potential)
      !$acc update self(engine%state%icec%oin%sst, engine%state%icec%oin%sss, engine%state%icec%oin%frzmlt)
      !$acc update self(engine%state%icec%flux%fresh, engine%state%icec%flux%fsalt)
      !$acc update self(engine%state%icec%flux%fhocn, engine%state%icec%flux%fswthru)
      !$acc update self(engine%state%surface_flux%heat_ice, engine%state%surface_flux%salt_ice)
      !$acc update self(engine%state%surface_flux%sw_ice)
      !$acc update self(engine%state%surface_stress%tau_x, engine%state%surface_stress%tau_y)
      !$acc update self(engine%state%surface_stress%stress_mag)
      associate (c => engine%state%ice%cice, s => engine%state%ice, cov => engine%state%metrics%cover_frac, &
                 f => engine%state%icec%flux, o => engine%state%icec%oin, sf => engine%state%surface_flux, &
                 ss => engine%state%surface_stress)
         m = max(covered_max_3d(cov, c%aicen), covered_max_2d(cov, c%aice), covered_max_2d(cov, s%aice))
         call check(error, m == 0.0_wp, when//": no ice area under the shelf")
         if (allocated(error)) return
         m = max(covered_max_3d(cov, c%vicen), covered_max_2d(cov, c%vice), covered_max_2d(cov, s%vice))
         call check(error, m == 0.0_wp, when//": no ice volume under the shelf")
         if (allocated(error)) return
         m = max(covered_max_3d(cov, c%vsnon), covered_max_2d(cov, s%vsno))
         call check(error, m == 0.0_wp, when//": no snow under the shelf")
         if (allocated(error)) return
         ! (the tracers of an ice-free cell keep filler values with zero weight, on land and here)
         call covered_face_max(cov, s%u_ice, s%v_ice, m)
         call check(error, m == 0.0_wp, when//": no ice velocity on a face touching the shelf")
         if (allocated(error)) return
         call covered_face_max(cov, s%dync%lam_u, s%dync%lam_v, m)
         call check(error, m == 0.0_wp, when//": no implicit ice-ocean drag on a face touching the shelf")
         if (allocated(error)) return
         m = max(covered_max_2d(cov, s%frazil_heat), covered_max_2d(cov, s%frzmlt), &
                 covered_max_2d(cov, s%melt_potential))
         call check(error, m == 0.0_wp, when//": no frazil bank or melt potential under the shelf")
         if (allocated(error)) return
         m = max(covered_max_2d(cov, o%sst), covered_max_2d(cov, o%sss), covered_max_2d(cov, o%frzmlt))
         call check(error, m == 0.0_wp, when//": no ocean state imported under the shelf")
         if (allocated(error)) return
         m = max(covered_max_2d(cov, f%fresh), covered_max_2d(cov, f%fsalt), covered_max_2d(cov, f%fhocn), &
                 covered_max_2d(cov, f%fswthru), covered_max_2d(cov, sf%heat_ice), covered_max_2d(cov, sf%salt_ice), &
                 covered_max_2d(cov, sf%sw_ice))
         call check(error, m == 0.0_wp, when//": no ice-to-ocean flux under the shelf")
         if (allocated(error)) return
         call covered_face_max(cov, ss%tau_x, ss%tau_y, m)
         ! owned cells: the outermost ghost ring keeps the rim faces of the wind (`ocean_surfstress_cover_impl`)
         ng = engine%grid%nghost
         m = max(m, covered_max_2d(cov(ng + 1:ng + engine%grid%nx_phys, ng + 1:ng + engine%grid%ny_phys), &
                                   ss%stress_mag(ng + 1:ng + engine%grid%nx_phys, ng + 1:ng + engine%grid%ny_phys)))
         call check(error, m == 0.0_wp, when//": no wind or sea-ice stress on a face touching the shelf")
      end associate
   end subroutine check_shelf_empty

   subroutine front_stats(engine, cells, vice_front, vice_open, speed)
      !! Open cells sharing a face with the shelf: their number and mean ice volume, the mean over the other
      !! open cells, and the largest ice speed on the first faces off the front that point at it.
      type(ocean_engine_t), intent(inout) :: engine
      integer, intent(out) :: cells
      real(wp), intent(out) :: vice_front, vice_open, speed
      integer :: i, j, ng, others

      !$acc update self(engine%state%ice%cice%vice, engine%state%ice%u_ice, engine%state%ice%v_ice)
      cells = 0
      others = 0
      vice_front = 0.0_wp
      vice_open = 0.0_wp
      speed = 0.0_wp
      ng = engine%grid%nghost
      associate (cov => engine%state%metrics%cover_frac, v => engine%state%ice%cice%vice, s => engine%state%ice)
         do j = ng + 1, ng + engine%grid%ny_phys
            do i = ng + 1, ng + engine%grid%nx_phys
               if (cov(i, j) > 0.5_wp) cycle
               if (max(cov(i - 1, j), cov(i, j - 1)) > 0.5_wp) then
                  cells = cells + 1
                  vice_front = vice_front + v(i, j)
                  if (cov(i - 1, j) > 0.5_wp) speed = max(speed, -s%u_ice(i + 1, j))
                  if (cov(i, j - 1) > 0.5_wp) speed = max(speed, -s%v_ice(i, j + 1))
               else
                  others = others + 1
                  vice_open = vice_open + v(i, j)
               end if
            end do
         end do
      end associate
      if (cells > 0) vice_front = vice_front/real(cells, wp)
      if (others > 0) vice_open = vice_open/real(others, wp)
   end subroutine front_stats

   ! ------------------------------------------------------------------
   ! tests
   ! ------------------------------------------------------------------

   function verdict(nml) result(accepted)
      character(len=*), intent(in) :: nml
      logical :: accepted
      type(config_t) :: cfg
      integer :: ierr
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr=ierr)
      accepted = ierr == OCEAN_STATUS_OK
   end function verdict

   subroutine test_config(error)
      !! Every pair differs in one thing, so the refusal is the cavity's and not another key's. The engine
      !! refuses the pair on two ranks before it builds anything, so one process can ask for them.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      integer :: ierr, m
      logical :: named
      call ensure_comm()
      call check(error, verdict(case_nml("remap", "-1.5", "0.9")), "CICE + cavity + melt accepted")
      if (allocated(error)) return
      call check(error, verdict(case_nml("remap", "-1.5", "0.9", melt=.false.)), "CICE + cavity accepted")
      if (allocated(error)) return
      call check(error, verdict(case_nml("remap", "-1.5", "0.9", scheme="sis2", cavity=.false.)), &
                 "SIS2 without a cavity accepted")
      if (allocated(error)) return
      call check(error,.not. verdict(case_nml("remap", "-1.5", "0.9", scheme="sis2", melt=.false.)), &
                 "SIS2 + cavity refused")
      if (allocated(error)) return
      call check(error,.not. verdict(case_nml("remap", "-1.5", "0.9", scheme="sis2")), &
                 "SIS2 + cavity + melt refused")
      if (allocated(error)) return
      call read_config_from_toml_string(case_nml("remap", "-1.5", "0.9"), cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the pair validates")
      if (allocated(error)) return
      call error_ring_clear()
      call engine_setup(engine, cfg, ierr, compute_rank=0, compute_size=2)
      named = .false.
      do m = 0, error_ring_count() - 1
         if (index(error_ring_get(m), "scheme = 'cice' is unproven on a decomposed domain") > 0) named = .true.
      end do
      call engine_teardown(engine)
      call check(error, ierr /= OCEAN_STATUS_OK .and. named, "CICE + cavity refused on two ranks, by name")
   end subroutine test_config

   subroutine test_mask(error)
      !! `hm` = wet and not covered on every owned cell; a face or corner is open for the ice only when every
      !! cell it touches is.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      logical :: ok
      integer :: i, j, ng, ncov, nfront, nbad
      real(wp) :: want

      call make_engine(engine, cfg, case_nml("remap", "-1.5", "0.9"), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      ng = engine%grid%nghost
      ncov = 0
      nfront = 0
      nbad = 0
      associate (cm => engine%state%ice_cgrid, m => engine%state%metrics)
         do j = ng + 1, ng + engine%grid%ny_phys
            do i = ng + 1, ng + engine%grid%nx_phys
               want = m%wet_T(i, j)*(1.0_wp - m%cover_frac(i, j))
               if (m%cover_frac(i, j) > 0.5_wp .and. m%wet_T(i, j) > 0.5_wp) ncov = ncov + 1
               if (cm%hm(i, j) /= want) nbad = nbad + 1
               if (cm%epm(i, j) /= m%wet_u(i + 1, j)*cm%hm(i, j)*cm%hm(i + 1, j)) nbad = nbad + 1
               if (cm%npm(i, j) /= m%wet_v(i, j + 1)*cm%hm(i, j)*cm%hm(i, j + 1)) nbad = nbad + 1
               if (cm%uvm(i, j) /= m%wet_q(i + 1, j + 1)*cm%hm(i, j)*cm%hm(i + 1, j)*cm%hm(i, j + 1)* &
                   cm%hm(i + 1, j + 1)) nbad = nbad + 1
               ! faces open to the ocean and shut to the ice: the front and the faces under the shelf
               if (m%wet_u(i + 1, j) > 0.5_wp .and. cm%epm(i, j) < 0.5_wp) nfront = nfront + 1
            end do
         end do
      end associate
      call check(error, ncov == 80, "the shelf covers 8 x 10 wet cells")
      if (.not. allocated(error)) call check(error, nfront >= 80, "ocean faces shut to the ice")
      if (.not. allocated(error)) call check(error, nbad == 0, "the ice masks are the ocean's times the shelf")
      call finish_engine(engine)
   end subroutine test_mask

   subroutine drift_case(error, adv)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: adv
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, vf0, vo0, vf, vo, speed, tau_a_max, dmax, expect
      integer :: cells, i, j, ng
      logical :: ok

      call make_engine(engine, cfg, case_nml(adv, "-1.5", "0.9"), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      run: block
         call check_shelf_empty(error, engine, "initial state")
         if (allocated(error)) exit run
         call front_stats(engine, cells, vf0, vo0, speed)
         call check(error, cells == 18 .and. abs(vf0 - 0.9_wp) < 1.0e-12_wp, "ice is seeded up to the front")
         if (allocated(error)) exit run
         t = 0.0_wp
         call advance(engine, cfg, t, 144, ok)
         call check(error, ok, "144 steps ran")
         if (allocated(error)) exit run
         call front_stats(engine, cells, vf, vo, speed)
         write (*, '(a,a,4(a,es11.4))') "  drift ", adv, ": mean ice volume at the front ", vf, " elsewhere ", vo, &
            ", start ", vf0, ", speed towards the front ", speed
         call check(error, speed > 0.01_wp, "the ice moves towards the front")
         if (allocated(error)) exit run
         call check(error, vf > 1.1_wp*vo, "and piles up on it")
         if (allocated(error)) exit run
         call check_shelf_empty(error, engine, "after the drift")
         if (allocated(error)) exit run
         call check(error, maxval(engine%state%ice%dync%lam_u) > 0.0_wp, "open water has an implicit ice-ocean drag")
         if (allocated(error)) exit run

         ! The open-water hand-off is untouched, and the snapshot the ice feels is NOT masked under the shelf:
         ! the zero above is the hand-off's doing.
         !$acc update self(engine%state%ice%tau_a_x, engine%state%ice%dync%w%strocnxE, engine%state%ice%dync%w%aiE)
         ng = engine%grid%nghost
         tau_a_max = 0.0_wp
         dmax = 0.0_wp
         associate (cov => engine%state%metrics%cover_frac, w => engine%state%ice%dync%w, &
                    ta => engine%state%ice%tau_a_x, tau => engine%state%surface_stress%tau_x)
            do j = ng + 1, ng + engine%grid%ny_phys
               do i = ng + 2, ng + engine%grid%nx_phys
                  if (max(cov(i - 1, j), cov(i, j)) > 0.5_wp) then
                     tau_a_max = max(tau_a_max, abs(ta(i, j)))
                  else
                     expect = (1.0_wp - w%aiE(i - 1, j))*ta(i, j) - w%strocnxE(i - 1, j)
                     dmax = max(dmax, abs(tau(i, j) - expect))
                  end if
               end do
            end do
         end associate
         call check(error, tau_a_max > 0.05_wp, "there is a wind to keep off the shelf")
         if (allocated(error)) exit run
         call check(error, dmax <= 1.0e-12_wp, "open water: tau = (1 - a) tau_a - strocn")
      end block run
      call finish_engine(engine)
   end subroutine drift_case

   subroutine test_drift_remap(error)
      type(error_type), allocatable, intent(out) :: error
      call drift_case(error, "remap")
   end subroutine test_drift_remap

   subroutine test_drift_upwind(error)
      type(error_type), allocatable, intent(out) :: error
      call drift_case(error, "upwind")
   end subroutine test_drift_upwind

   subroutine write_shifted_draft(shift)
      !! A 100 m draft in a zonally periodic box, moved east by `shift` columns: rows 1-5 cover columns 21-24
      !! and 1-4 (across the seam), rows 6-10 columns 1-8 (the front ON the seam); 80 cells.
      integer, intent(in) :: shift
      real(wp) :: draft(24, 16, 1)
      integer :: ncid, dim_x, dim_y, dim_t, vid_d, vid_t, ierr

      draft = 0.0_wp
      draft(1:4, 1:5, 1) = 100.0_wp
      draft(21:24, 1:5, 1) = 100.0_wp
      draft(1:8, 6:10, 1) = 100.0_wp
      draft = cshift(draft, -shift, dim=1)
      call nc_create_file(FN_DRAFT, ncid)
      call nc_def_dim(ncid, "x", 24, dim_x)
      call nc_def_dim(ncid, "y", 16, dim_y)
      call nc_def_dim(ncid, "time", 1, dim_t)
      call nc_def_var_3d(ncid, "draft", [dim_x, dim_y, dim_t], vid_d)
      call rdb_def_var_1d(ncid, "time", dim_t, vid_t)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, vid_d, draft)
      call rdb_put_var_1d(ncid, vid_t, [0.0_wp])
      call nc_close(ncid)
   end subroutine write_shifted_draft

   subroutine seam_run(error, shift, f)
      !! 48 steps with the draft of `write_shifted_draft(shift)`; `f` returns owned fields moved back west.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: shift
      real(wp), intent(out) :: f(24, 16, 5)
      character(len=*), parameter :: NL = new_line("a")
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      character(len=:), allocatable :: nml
      real(wp) :: t
      integer :: i, j, ii, ng, ncov, nbad
      logical :: ok

      f = 0.0_wp
      nml = replace(case_nml("remap", "-1.5", "0.9"), 'west = "wall"'//NL//'east = "wall"', &
                    'west = "periodic"'//NL//'east = "periodic"')
      nml = replace(nml, 'draft_config = "linear"', &
                    'draft_config = "file"'//NL//'draft_file = "'//FN_DRAFT//'"'//NL//'draft_var = "draft"')
      call write_shifted_draft(shift)
      call make_engine(engine, cfg, nml, ok)
      call remove_file(FN_DRAFT)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      run: block
         ng = engine%grid%nghost
         ncov = 0
         nbad = 0
         associate (cm => engine%state%ice_cgrid, m => engine%state%metrics)
            do j = ng + 1, ng + engine%grid%ny_phys
               do i = 1, size(cm%hm, 1)
                  ii = ng + 1 + modulo(i - ng - 1, engine%grid%nx_phys)
                  if (ii == i .and. m%cover_frac(i, j) > 0.5_wp) ncov = ncov + 1
                  if (cm%hm(i, j) /= 1.0_wp - m%cover_frac(ii, j)) nbad = nbad + 1
               end do
            end do
         end associate
         call check(error, ncov == 80 .and. nbad == 0, "the ice mask is the shelf's, ghost columns included")
         if (allocated(error)) exit run
         t = 0.0_wp
         call advance(engine, cfg, t, 48, ok)
         call check(error, ok, "48 steps ran")
         if (allocated(error)) exit run
         call check_shelf_empty(error, engine, "shelf in a periodic channel")
         if (allocated(error)) exit run
         !$acc update self(engine%state%surface_flux%heat_cavity)
         associate (idx_T => engine%state%multilayer%idx_temperature)
            !$acc update self(engine%state%multilayer%tracers(idx_T)%c)
         end associate
         associate (s => engine%state, ms => engine%state%multilayer)
            do j = 1, 16
               do i = 1, 24
                  ii = ng + 1 + modulo(i - 1 + shift, 24)
                  f(i, j, 1) = s%ice%cice%vice(ii, ng + j)
                  f(i, j, 2) = s%ice%u_ice(ii, ng + j)
                  f(i, j, 3) = s%ice%v_ice(ii, ng + j)
                  f(i, j, 4) = ms%tracers(ms%idx_temperature)%c(ii, ng + j, ms%nz_ml)
                  f(i, j, 5) = s%surface_flux%heat_cavity(ii, ng + j)
               end do
            end do
         end associate
      end block run
      call finish_engine(engine)
   end subroutine seam_run

   subroutine test_periodic_seam(error)
      !! The wind, the depth and the Coriolis parameter are uniform, so the shelf across the seam and the same
      !! shelf 12 columns further east are one problem.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: a(24, 16, 5), b(24, 16, 5), d(5), scl(5)
      integer :: n

      call seam_run(error, 0, a)
      if (allocated(error)) return
      call seam_run(error, 12, b)
      if (allocated(error)) return
      do n = 1, 5
         scl(n) = maxval(abs(b(:, :, n)))
         d(n) = maxval(abs(a(:, :, n) - b(:, :, n)))/scl(n)
      end do
      write (*, '(a,5(1x,es10.3))') "  seam, relative difference (ice volume, u, v, SST, shelf heat):", d
      call check(error, scl(2) > 0.01_wp .and. scl(5) > 0.1_wp, "the ice drifts and the shelf melts")
      if (allocated(error)) return
      call check(error, all(d <= 1.0e-10_wp), "a shelf across the seam runs as one inside the domain")
   end subroutine test_periodic_seam

   subroutine ocean_totals(engine, heat, salt, vol)
      !! Ocean heat [J], salt [kg of salinity-mass] and volume [m3] over the owned cells.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), intent(out) :: heat, salt, vol
      associate (ms => engine%state%multilayer, area => engine%state%metrics%areaT, ng => engine%grid%nghost, &
                 eos => engine%state%eos)
         heat = eos%rho0*eos%c_p*compute_total_tracer(ms%tracers(ms%idx_temperature)%c, ms%h_layer, area, ng)
         salt = eos%rho0*compute_total_tracer(ms%tracers(ms%idx_salinity)%c, ms%h_layer, area, ng)
         vol = compute_total_h(ms%h_layer, area, ng)
      end associate
   end subroutine ocean_totals

   subroutine open_surface_range(engine, t_lo, t_hi, s_lo, s_hi)
      !! Widen the ranges by the T and S of the top layer over the open cells.
      type(ocean_engine_t), intent(inout), target :: engine
      real(wp), intent(inout) :: t_lo, t_hi, s_lo, s_hi
      integer :: i, j, ng
      associate (idx_T => engine%state%multilayer%idx_temperature, idx_S => engine%state%multilayer%idx_salinity)
         !$acc update self(engine%state%multilayer%tracers(idx_T)%c, engine%state%multilayer%tracers(idx_S)%c)
         ng = engine%grid%nghost
         associate (c_T => engine%state%multilayer%tracers(idx_T)%c, c_S => engine%state%multilayer%tracers(idx_S)%c, &
                    nz => engine%state%multilayer%nz_ml)
            do j = ng + 1, ng + engine%grid%ny_phys
               do i = ng + 1, ng + engine%grid%nx_phys
                  if (engine%state%metrics%cover_frac(i, j) > 0.5_wp) cycle
                  t_lo = min(t_lo, c_T(i, j, nz))
                  t_hi = max(t_hi, c_T(i, j, nz))
                  s_lo = min(s_lo, c_S(i, j, nz))
                  s_hi = max(s_hi, c_S(i, j, nz))
               end do
            end do
         end associate
      end associate
   end subroutine open_surface_range

   subroutine open_surface_budget(engine, heat, salt)
      !! Area integral of the ocean's own surface budgets over the open cells [degC m3, ppt m3].
      type(ocean_engine_t), intent(inout), target :: engine
      real(wp), intent(out) :: heat, salt
      integer :: i, j, ng
      !$acc update self(engine%state%multilayer%heat_budget_surface, engine%state%multilayer%salt_budget_surface)
      heat = 0.0_wp
      salt = 0.0_wp
      ng = engine%grid%nghost
      do j = ng + 1, ng + engine%grid%ny_phys
         do i = ng + 1, ng + engine%grid%nx_phys
            if (engine%state%metrics%cover_frac(i, j) > 0.5_wp) cycle
            heat = heat + engine%state%metrics%areaT(i, j)*sum(engine%state%multilayer%heat_budget_surface(i, j, :))
            salt = salt + engine%state%metrics%areaT(i, j)*sum(engine%state%multilayer%salt_budget_surface(i, j, :))
         end do
      end do
   end subroutine open_surface_budget

   subroutine budgets_case(error, adv, temp, melt_keys, label)
      !! Ocean + sea ice + shelf. The ocean's change over the run must equal what the ice handed over (heat
      !! `fhocn + fswthru`, virtual salt `1000 fsalt - S fresh`) plus what the shelf gave (`heat_cavity`,
      !! `salt_cavity`) plus the latent heat of the frazil clamp. Each window's fluxes reach the ocean in the
      !! NEXT window, so the last window is left out. Virtual fresh water: the ocean's volume is constant.
      type(error_type), allocatable, intent(out) :: error
      ! `freshwater = "mass"`: the melt volume V arrives at the interface temperature and with no salt, in place
      ! of `salt_cavity`. `"uniform_open_ocean"` takes V out of open water at its own T and S: what the open
      ! cells' surface budgets hold beyond the ice's hand-over, and V times a T and S of the open surface.
      character(len=*), intent(in) :: adv, temp
      character(len=*), intent(in) :: melt_keys
         !! Extra `[ocean.cavity_melt]` lines.
      character(len=*), intent(in) :: label
      ! Tolerances. The ocean totals are ~4e20 J and ~2e15 kg summed exactly, so their DIFFERENCE carries
      ! ~1e-16 of that per step in rounding, a few 1e-11 of the ~1e17 J exchanged: 1e-8 leaves room and
      ! still sees 1e-8 of any one-sided flux. The ice ledger bounds are those of `test_cice_engine`; its heat
      ! line is held to the ice solver's own energy error `0.9 ICE_FERRMAX dt sum(A a)`.
      integer, parameter :: NSTEPS = 100
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(ice_ledger_mirror_t) :: led
      real(wp) :: t, h0, s0, v0, h1, s1, v1, efrz, hext, spent, stock, asum, bound
      real(wp) :: ice_h, ice_s, shelf_h, shelf_s, ap_ice_h, ap_ice_s, ap_shelf_h, ap_shelf_s
      real(wp) :: win_h, win_sh, win_ss, res_h, res_s, scl_h, scl_s
      real(wp) :: w_water, w_salt, w_heat
      real(wp) :: melt_v, melt_h, ap_melt_v, ap_melt_h, dvol, win_v, win_vh, sink_h, sink_s, weight, res_v
      real(wp) :: t_lo, t_hi, s_lo, s_hi
      real(wp), allocatable :: acc_fs(:, :), acc_fr(:, :)
      integer :: n, i, j, is, ie, js, je
      logical :: ok, mass, comp

      mass = index(melt_keys, '"mass"') > 0
      comp = index(melt_keys, '"uniform_open_ocean"') > 0
      call make_engine(engine, cfg, case_nml(adv, temp, "0.9")//melt_keys, ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      is = engine%grid%nghost + 1
      ie = engine%grid%nghost + engine%grid%nx_phys
      js = engine%grid%nghost + 1
      je = engine%grid%nghost + engine%grid%ny_phys
      allocate (acc_fs(is:ie, js:je), acc_fr(is:ie, js:je), source=0.0_wp)
      ice_h = 0.0_wp; ice_s = 0.0_wp; shelf_h = 0.0_wp; shelf_s = 0.0_wp
      ap_ice_h = 0.0_wp; ap_ice_s = 0.0_wp; ap_shelf_h = 0.0_wp; ap_shelf_s = 0.0_wp
      melt_v = 0.0_wp; melt_h = 0.0_wp; ap_melt_v = 0.0_wp; ap_melt_h = 0.0_wp
      sink_h = 0.0_wp; sink_s = 0.0_wp
      t_lo = huge(1.0_wp); t_hi = -huge(1.0_wp); s_lo = huge(1.0_wp); s_hi = -huge(1.0_wp)
      win_h = 0.0_wp
      spent = 0.0_wp
      stock = 0.0_wp
      w_water = 0.0_wp; w_salt = 0.0_wp; w_heat = 0.0_wp
      t = 0.0_wp
      run: block
         call ocean_totals(engine, h0, s0, v0)
         do n = 1, NSTEPS
            if (comp) call open_surface_range(engine, t_lo, t_hi, s_lo, s_hi)
            call led%open(engine%state%ice%cice, engine%state%ice_cgrid%tarea, DT, 1)
            call advance(engine, cfg, t, 1, ok)
            call check(error, ok, "the step ran")
            if (allocated(error)) exit run
            associate (c => engine%state%ice%cice, f => engine%state%icec%flux, s => engine%state%ice, &
                       sf => engine%state%surface_flux, area => engine%state%metrics%areaT, &
                       oin => engine%state%icec%oin, lg => engine%state%icec%tres%ledger)
               !$acc update self(engine%state%icec%flux%fresh, engine%state%icec%flux%fsalt)
               !$acc update self(engine%state%icec%flux%fhocn, engine%state%icec%flux%fswthru)
               !$acc update self(engine%state%ice%frazil_heat, engine%state%ice%frzmlt)
               !$acc update self(engine%state%ice%cice%aice_init, engine%state%ice%cice%ice_err)
               !$acc update self(engine%state%icec%oin%sss_ocn)
               !$acc update self(engine%state%surface_flux%heat_cavity, engine%state%surface_flux%salt_cavity)
               !$acc update self(engine%state%cavity_flux%melt, engine%state%cavity_flux%t_b)
               hext = 0.0_wp
               asum = 0.0_wp
               stock = 0.0_wp
               do j = js, je
                  do i = is, ie
                     ! what new ice took from the frazil bank: offered minus left
                     efrz = area(i, j)*(DT*max(s%frzmlt(i, j), 0.0_wp) - s%frazil_heat(i, j))
                     hext = hext + DT*area(i, j)*c%aice_init(i, j)*FLW_UNI - efrz
                     spent = spent + efrz
                     stock = stock + area(i, j)*s%frazil_heat(i, j)
                     asum = asum + area(i, j)*c%aice_init(i, j)
                     acc_fs(i, j) = acc_fs(i, j) + DT*f%fsalt(i, j)
                     acc_fr(i, j) = acc_fr(i, j) + DT*f%fresh(i, j)
                  end do
               end do
               ! content the remap guards drop from the ice outside the flux terms
               hext = hext - (lg%drop_eice + lg%drop_esno - c%p%c%rhos*c%p%c%Lfresh*lg%drop_vsno)
               call led%close(c, f, engine%state%ice_cgrid%tarea, 0.0_wp, hext)
               w_water = max(w_water, abs(led%res(ICE_LEDGER_WATER))/max(led%scale(ICE_LEDGER_WATER), tiny(1.0_wp)))
               w_salt = max(w_salt, abs(led%res(ICE_LEDGER_SALT))/max(led%scale(ICE_LEDGER_SALT), tiny(1.0_wp)))
               bound = 0.9_wp*ICE_FERRMAX*DT*asum + 1.0e-12_wp*led%scale(ICE_LEDGER_HEAT)
               w_heat = max(w_heat, abs(led%res(ICE_LEDGER_HEAT))/max(bound, tiny(1.0_wp)))
               call check(error, all(c%ice_err == 0_int32), "no ice error bit")
               if (allocated(error)) exit run
               win_h = win_h + led%i_fhocn + led%i_fswthru
               if (mod(n, RATIO) == 0) then
                  ! the windows before this one have reached the ocean
                  ap_ice_h = ice_h
                  ap_ice_s = ice_s
                  ap_shelf_h = shelf_h
                  ap_shelf_s = shelf_s
                  ap_melt_v = melt_v
                  ap_melt_h = melt_h
                  ice_h = ice_h + win_h
                  win_h = 0.0_wp
                  win_sh = 0.0_wp
                  win_ss = 0.0_wp
                  win_v = 0.0_wp
                  win_vh = 0.0_wp
                  do j = js, je
                     do i = is, ie
                        ice_s = ice_s + area(i, j)*(1000.0_wp*acc_fs(i, j) - oin%sss_ocn(i, j)*acc_fr(i, j))
                        win_sh = win_sh + area(i, j)*sf%heat_cavity(i, j)
                        win_ss = win_ss + area(i, j)*sf%salt_cavity(i, j)
                        dvol = area(i, j)*engine%state%cavity_flux%melt(i, j)
                        win_v = win_v + dvol
                        win_vh = win_vh + dvol*engine%state%cavity_flux%t_b(i, j)
                     end do
                  end do
                  shelf_h = shelf_h + real(RATIO, wp)*DT*win_sh
                  shelf_s = shelf_s + real(RATIO, wp)*DT*win_ss
                  melt_v = melt_v + real(RATIO, wp)*DT*win_v/engine%state%eos%rho0
                  melt_h = melt_h + real(RATIO, wp)*DT*win_vh*engine%state%eos%c_p
                  acc_fs = 0.0_wp
                  acc_fr = 0.0_wp
               end if
            end associate
         end do
         call ocean_totals(engine, h1, s1, v1)
         scl_h = max(abs(h1 - h0), abs(ap_ice_h), abs(ap_shelf_h))
         scl_s = max(abs(s1 - s0), abs(ap_ice_s), abs(ap_shelf_s))
         write (*, '(a,a,4(a,es11.4))') "  budgets ", label, ": heat [J] dH ", h1 - h0, " ice ", ap_ice_h, &
            " shelf ", ap_shelf_h, " frazil ", stock + spent
         write (*, '(a,a,3(a,es11.4))') "  budgets ", label, ": salt dS ", s1 - s0, " ice ", ap_ice_s, " shelf ", ap_shelf_s
         if (comp) then
            call open_surface_range(engine, t_lo, t_hi, s_lo, s_hi)
            weight = ocean_budget_stage_weight(engine%state%dyn%split_scheme == SPLIT_SCHEME_PRED_CORR)
            call open_surface_budget(engine, sink_h, sink_s)
            sink_h = weight*engine%state%eos%rho0*engine%state%eos%c_p*sink_h - ap_ice_h
            sink_s = weight*engine%state%eos%rho0*sink_s - ap_ice_s
         end if
         res_v = abs(v1 - v0)/v0
         res_h = abs((h1 - h0) - (stock + spent) - ap_ice_h - ap_shelf_h)/scl_h
         res_s = abs((s1 - s0) - ap_ice_s - ap_shelf_s)/scl_s
         if (mass) then
            write (*, '(a,a,6(a,es11.4))') "  budgets ", label, ": melt volume [m3] ", ap_melt_v, " dV ", v1 - v0, &
               " its heat ", ap_melt_h, " sink heat ", sink_h, " sink salt ", sink_s
            res_h = abs((h1 - h0) - (stock + spent) - ap_ice_h - ap_shelf_h - ap_melt_h - sink_h)/scl_h
            res_s = abs((s1 - s0) - ap_ice_s - sink_s)/scl_s
            res_v = abs((v1 - v0) - merge(0.0_wp, ap_melt_v, comp))/ap_melt_v
         end if
         write (*, '(a,a,6(1x,es10.3))') "  budgets ", label//" residuals (ocean heat, salt, volume | ice water, salt, heat):", &
            res_h, res_s, res_v, w_water, w_salt, w_heat
         ! non-vacuity: a flux smaller than the tolerance of its line would not be tested
         call check(error, abs(ap_ice_h) > 1.0e-3_wp*scl_h .and. abs(ap_shelf_h) > 1.0e-3_wp*scl_h, &
                    "ice and shelf both exchange heat")
         if (allocated(error)) exit run
         call check(error, abs(ap_ice_s) > 1.0e-3_wp*scl_s .and. abs(ap_shelf_s) > 1.0e-3_wp*scl_s, &
                    "ice and shelf both exchange salt")
         if (allocated(error)) exit run
         if (temp /= "-1.5") call check(error, stock + spent > 1.0e-3_wp*scl_h, "frazil forms")
         if (allocated(error)) exit run
         call check(error, res_h < 1.0e-8_wp, "ocean heat = ice + shelf + frazil")
         if (allocated(error)) exit run
         call check(error, res_s < 1.0e-8_wp, "ocean salt = ice + shelf")
         if (allocated(error)) exit run
         if (mass) then
            call check(error, abs(ap_melt_h) > 1.0e-6_wp*scl_h .and. ap_melt_v > 0.0_wp, "the shelf gives water")
            if (allocated(error)) exit run
            call check(error, res_v < 1.0e-8_wp, "ocean volume = melt volume - sink")
         else
            call check(error, res_v <= 1.0e-12_wp, "ocean volume constant (virtual fresh water)")
         end if
         if (allocated(error)) exit run
         if (comp) then
            t_lo = -engine%state%eos%rho0*engine%state%eos%c_p*ap_melt_v*t_lo
            t_hi = -engine%state%eos%rho0*engine%state%eos%c_p*ap_melt_v*t_hi
            call check(error, sink_h <= t_lo .and. sink_h >= t_hi, "the sink takes the melt volume at an open SST")
            if (allocated(error)) exit run
            s_lo = -engine%state%eos%rho0*ap_melt_v*s_lo
            s_hi = -engine%state%eos%rho0*ap_melt_v*s_hi
            call check(error, sink_s <= s_lo .and. sink_s >= s_hi, "and at an open surface salinity")
            if (allocated(error)) exit run
         end if
         call check(error, w_water < 1.0e-9_wp, "ice water ledger closes")
         if (allocated(error)) exit run
         call check(error, w_salt < 1.0e-9_wp, "ice salt ledger closes")
         if (allocated(error)) exit run
         call check(error, w_heat <= 1.0_wp, "ice heat ledger within the solver's energy error")
      end block run
      call finish_engine(engine)
   end subroutine budgets_case

   subroutine test_budgets_remap(error)
      type(error_type), allocatable, intent(out) :: error
      call budgets_case(error, "remap", "-1.5", "", "remap")
   end subroutine test_budgets_remap

   subroutine test_budgets_upwind(error)
      type(error_type), allocatable, intent(out) :: error
      call budgets_case(error, "upwind", "-1.5", "", "upwind")
   end subroutine test_budgets_upwind

   subroutine test_budgets_frazil(error)
      !! 0.015 degC below the freezing point of the surface water (-1.865): the clamp fires in open water.
      type(error_type), allocatable, intent(out) :: error
      call budgets_case(error, "remap", "-1.88", "", "frazil")
   end subroutine test_budgets_frazil

   subroutine test_budgets_mass(error)
      type(error_type), allocatable, intent(out) :: error
      call budgets_case(error, "remap", "-1.5", 'freshwater = "mass"'//new_line("a"), "mass")
   end subroutine test_budgets_mass

   subroutine test_budgets_mass_comp(error)
      type(error_type), allocatable, intent(out) :: error
      call budgets_case(error, "remap", "-1.5", 'freshwater = "mass"'//new_line("a")// &
                        'volume_compensation = "uniform_open_ocean"'//new_line("a"), "mass, compensated")
   end subroutine test_budgets_mass_comp

   subroutine supercooled_case(error, ice_keys)
      !! An ice-free ocean at -2 degC: colder than the freezing point at the surface (-1.87) and at the 100 m
      !! ice base (-1.94). Open water clamps and makes sea ice; under the shelf the deficit stays in the water
      !! and the melt solve freezes it onto the base (`melt < 0`, heat into the ocean).
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: ice_keys
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, t_f, t_cov, melt_max, heat_min, vice_open, booked
      integer :: i, j, ng, nz
      logical :: ok

      call make_engine(engine, cfg, case_nml("remap", "-2.0", "0.0", ice_keys=ice_keys), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      run: block
         t = 0.0_wp
         call advance(engine, cfg, t, RATIO, ok)
         call check(error, ok, "one thermodynamics window ran")
         if (allocated(error)) exit run
         call check_shelf_empty(error, engine, "supercooled")
         if (allocated(error)) exit run
         !$acc update self(engine%state%ice%cice%vice, engine%state%cavity_flux%melt)
         !$acc update self(engine%state%surface_flux%heat_cavity)
         !$acc update self(engine%state%ice%heat_budget_frazil)
         associate (idx_T => engine%state%multilayer%idx_temperature)
            !$acc update self(engine%state%multilayer%tracers(idx_T)%c)
         end associate
         ng = engine%grid%nghost
         nz = engine%state%multilayer%nz_ml
         t_cov = -huge(1.0_wp)
         melt_max = -huge(1.0_wp)
         heat_min = huge(1.0_wp)
         vice_open = huge(1.0_wp)
         booked = 0.0_wp
         associate (cov => engine%state%metrics%cover_frac, ms => engine%state%multilayer, &
                    hb => engine%state%ice%heat_budget_frazil, sf => engine%state%surface_flux, &
                    melt => engine%state%cavity_flux%melt, vice => engine%state%ice%cice%vice)
            associate (c_T => ms%tracers(ms%idx_temperature)%c)
               do j = ng + 1, ng + engine%grid%ny_phys
                  do i = ng + 1, ng + engine%grid%nx_phys
                     if (cov(i, j) > 0.5_wp) then
                        t_cov = max(t_cov, maxval(c_T(i, j, 1:nz)))
                        melt_max = max(melt_max, melt(i, j))
                        heat_min = min(heat_min, sf%heat_cavity(i, j))
                        booked = max(booked, abs(hb(i, j, 1)))
                     else
                        vice_open = min(vice_open, vice(i, j))
                     end if
                  end do
               end do
            end associate
         end associate
         t_f = eos_freezing_point(engine%state%eos, 34.0_wp, 0.0_wp)
         write (*, '(a,5(a,es11.4))') "  supercooled:", " T under the shelf ", t_cov, " T_f(p=0) ", t_f, &
            " melt ", melt_max, " heat_cavity ", heat_min, " new ice ", vice_open
         call check(error, vice_open > 0.0_wp, "every open cell froze")
         if (allocated(error)) exit run
         call check(error, booked == 0.0_wp, "no frazil heat booked under the shelf")
         if (allocated(error)) exit run
         call check(error, t_cov < t_f - 0.05_wp, "the water under the shelf is not clamped")
         if (allocated(error)) exit run
         call check(error, melt_max < 0.0_wp .and. heat_min > 0.0_wp, "it freezes onto the ice base and warms the ocean")
      end block run
      call finish_engine(engine)
   end subroutine supercooled_case

   subroutine test_supercooled_surface(error)
      type(error_type), allocatable, intent(out) :: error
      call supercooled_case(error, "")
   end subroutine test_supercooled_surface

   subroutine test_supercooled_column(error)
      !! The full-column, pressure-dependent frazil.
      type(error_type), allocatable, intent(out) :: error
      call supercooled_case(error, "frazil_column = true"//new_line("a")// &
                            "pressure_dependent_frazil = true"//new_line("a")// &
                            "reclaim_frazil = true"//new_line("a"))
   end subroutine test_supercooled_column

   function bulk_nml(ratio1) result(nml)
      !! The case (`dt_therm_ratio = 1` with `ratio1`) on a 0.25 degree spherical box under a prescribed atmosphere with the bulk formulae,
      !! penetrating shortwave and virtual fresh water.
      logical, intent(in) :: ratio1
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=*), parameter :: Q = '"'
      character(len=5), parameter :: FIELD(9) = [character(len=5) :: "tas", "huss", "uas", "vas", "psl", &
                                                 "rlds", "rsds", "prra", "prsn"]
      character(len=:), allocatable :: atm
      integer :: k

      atm = "[ocean.atm_forcing]"//NL//"enable = true"//NL//'sw_interp = "linear"'//NL// &
            'fluxes_regrid = "bilinear"'//NL//'time_mode = "interannual"'//NL//"wind_relative = false"//NL
      do k = 1, size(FIELD)
         atm = atm//"filelist_"//trim(FIELD(k))//" = "//Q//FN_LST//Q//NL
      end do
      atm = atm//"[ocean.bulk_flux]"//NL//"enable = true"//NL// &
            "[ocean.grid]"//NL//'grid_config = "spherical"'//NL//"lon_west = 20.0"//NL// &
            "lat_south = 70.0"//NL//"rad_earth = 6.371e6"//NL//'coriolis_scheme = "planetary"'//NL
      nml = case_nml("remap", "-1.5", "0.9")
      nml = replace(nml, "dx = 20000.0"//NL//"dy = 20000.0", "dx = 0.25"//NL//"dy = 0.25")
      nml = replace(nml, "dt_fixed = 600.0", "dt_fixed = 600.0"//NL//'start_date = "2000-01-01"')
      nml = replace(nml, "coriolis_f = -1.4e-4"//NL//"wind_stress_x = -0.1"//NL//"wind_stress_y = -0.06", &
                    "wind_stress_x = 0.0"//NL//"wind_stress_y = 0.0")
      ! the same 8 x 10 cells: the box is in metres, 0.25 degree is 27.8 km
      nml = replace(nml, "draft_x1 = 160000.0"//NL//"draft_y1 = 200000.0", "draft_x1 = 222000.0"//NL//"draft_y1 = 278000.0")
      nml = replace(nml, "enable_thermodynamics = true", &
                    "enable_thermodynamics = true"//NL//'sw_source = "q_sw"'//NL//"sw_pen_frac = 0.42")
      nml = replace(nml, "enable_components = true", "enable_components = true"//NL//'freshwater = "virtual"')
      nml = replace(nml, "[ocean.ice_atm]"//NL//"uni_tas = 255.0"//NL//"uni_rlds = 180.0"//NL// &
                    "uni_uas = -14.0"//NL//"uni_vas = -10.0"//NL, atm)
      if (ratio1) nml = replace(nml, "dt_therm_ratio = 2", "dt_therm_ratio = 1")
   end function bulk_nml

   function replace(s, a, b) result(r)
      character(len=*), intent(in) :: s, a, b
      character(len=:), allocatable :: r
      integer :: p
      p = index(s, a)
      if (p == 0) error stop "test_cice_cavity: replace(): needle not found in the case text: "//a
      r = s(1:p - 1)//b//s(p + len(a):)
   end function replace

   subroutine test_bulk_atmosphere(error)
      type(error_type), allocatable, intent(out) :: error
      call bulk_case(error, .false.)
   end subroutine test_bulk_atmosphere

   subroutine test_bulk_atmosphere_ratio1(error)
      type(error_type), allocatable, intent(out) :: error
      call bulk_case(error, .true.)
   end subroutine test_bulk_atmosphere_ratio1

   subroutine bulk_case(error, ratio1)
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: ratio1
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, m, raw_heat, raw_sw, raw_evap, cov_tau, open_tau, open_sw
      integer :: i, j, ng, nbad
      logical :: ok

      call write_synth_atm("cold", FN_ATM, FN_LST)
      call make_engine(engine, cfg, bulk_nml(ratio1), ok)
      call check(error, ok, "engine setup")
      if (.not. allocated(error)) then
         run: block
            t = 0.0_wp
            call advance(engine, cfg, t, 6, ok)
            call check(error, ok, "6 steps ran")
            if (allocated(error)) exit run
            call check(error, engine%state%surface_flux%accum_on .neqv. ratio1, "`sw_net` formed on the path meant")
            if (allocated(error)) exit run
            call check_shelf_empty(error, engine, "bulk atmosphere")
            if (allocated(error)) exit run
            !$acc update self(engine%state%surface_flux%q_sens, engine%state%surface_flux%q_sw)
            !$acc update self(engine%state%surface_flux%evap, engine%state%surface_flux%sw_net)
            !$acc update self(engine%state%surface_flux%Q_heat, engine%state%surface_flux%Q_salt)
            !$acc update self(engine%state%surface_flux%heat_cavity, engine%state%surface_flux%salt_cavity)
            !$acc update self(engine%state%ice%tau_a_x, engine%state%ice%tau_a_y)
            ng = engine%grid%nghost
            nbad = 0
            open_sw = 0.0_wp
            associate (cov => engine%state%metrics%cover_frac, sf => engine%state%surface_flux, &
                       s => engine%state%ice)
               ! the bulk formulae do run over the shelf cells: something has to keep their fluxes out
               raw_heat = covered_max_2d(cov, sf%q_sens)
               raw_sw = covered_max_2d(cov, sf%q_sw)
               raw_evap = covered_max_2d(cov, sf%evap)
               ! the wind is masked before it is handed to the ice
               call covered_face_max(cov, s%tau_a_x, s%tau_a_y, cov_tau)
               open_tau = max(maxval(abs(s%tau_a_x)), maxval(abs(s%tau_a_y)))
               m = covered_max_2d(cov, sf%sw_net)
               do j = ng + 1, ng + engine%grid%ny_phys
                  do i = ng + 1, ng + engine%grid%nx_phys
                     if (cov(i, j) > 0.5_wp) then
                        if (sf%Q_heat(i, j) /= sf%heat_cavity(i, j)) nbad = nbad + 1
                        if (sf%Q_salt(i, j) /= sf%salt_cavity(i, j)) nbad = nbad + 1
                     else
                        open_sw = max(open_sw, sf%sw_net(i, j))
                     end if
                  end do
               end do
            end associate
            write (*, '(a,4(1x,es10.3))') "  bulk, over the shelf (sensible, shortwave, evaporation) and open stress:", &
               raw_heat, raw_sw, raw_evap, open_tau
            call check(error, raw_heat > 1.0_wp .and. raw_sw > 1.0_wp .and. raw_evap > 0.0_wp, &
                       "there is an atmosphere to keep off the shelf")
            if (allocated(error)) exit run
            call check(error, cov_tau == 0.0_wp .and. open_tau > 1.0e-3_wp, "the ice gets wind, but none on a shelf face")
            if (allocated(error)) exit run
            call check(error, open_sw > 0.0_wp, "open water gets shortwave")
            if (allocated(error)) exit run
            call check(error, m == 0.0_wp, "no shortwave for the mixing schemes under the shelf")
            if (allocated(error)) exit run
            call check(error, nbad == 0, "the ocean under the shelf gets the shelf's heat and salt only")
         end block run
         call finish_engine(engine)
      end if
      call remove_synth_atm(FN_ATM, FN_LST)
   end subroutine bulk_case

   ! ------------------------------------------------------------------
   ! restart
   ! ------------------------------------------------------------------

   subroutine take_snapshot(engine, snap)
      type(ocean_engine_t), intent(inout), target :: engine
      type(snapshot_t), intent(inout) :: snap
      type(restart_registry_t) :: reg
      integer :: e

      call ocean_state_build_restart_registry(engine%state, engine%grid, reg)
      snap%n = 0
      do e = 1, reg%n
         associate (en => reg%entries(e))
            if (en%device_mapped .and. en%rank == 2) then
               !$acc update self(en%p2)
            else if (en%device_mapped .and. en%rank == 3) then
               !$acc update self(en%p3)
            end if
            if (snap%n >= MAXF) error stop "test_cice_cavity: raise MAXF"
            snap%n = snap%n + 1
            snap%f(snap%n)%tag = en%tag
            select case (en%rank)
            case (0)
               snap%f(snap%n)%a = reshape([en%p0], [1, 1, 1])
            case (2)
               snap%f(snap%n)%a = reshape(en%p2, [size(en%p2, 1), size(en%p2, 2), 1])
            case default
               snap%f(snap%n)%a = en%p3
            end select
         end associate
      end do
   end subroutine take_snapshot

   subroutine compare(error, sa, sb, when)
      !! Every registry field equal, bit for bit.
      type(error_type), allocatable, intent(out) :: error
      type(snapshot_t), intent(in) :: sa, sb
      character(len=*), intent(in) :: when
      integer :: e, i, j, k
      logical :: same
      character(len=:), allocatable :: msg

      call check(error, sa%n == sb%n, when//": registry field count")
      if (allocated(error)) return
      msg = ""
      do e = 1, sa%n
         same = sa%f(e)%tag == sb%f(e)%tag .and. all(shape(sa%f(e)%a) == shape(sb%f(e)%a))
         if (same) then
            do k = 1, size(sa%f(e)%a, 3)
               do j = 1, size(sa%f(e)%a, 2)
                  do i = 1, size(sa%f(e)%a, 1)
                     if (transfer(sa%f(e)%a(i, j, k), 0_int64) /= transfer(sb%f(e)%a(i, j, k), 0_int64)) same = .false.
                  end do
               end do
            end do
         end if
         if (.not. same) msg = msg//" "//trim(sa%f(e)%tag)
      end do
      call check(error, len(msg) == 0, when//": fields differ:"//msg)
   end subroutine compare

   subroutine test_restart(error)
      !! Checkpoint inside a thermodynamics window, with ice on the front and the shelf melting.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N_BEFORE = 5, N_AFTER = 6
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      type(snapshot_t) :: sa0, sa, sb0, sb
      real(wp) :: t_a, t_b
      integer :: step_b, ierr
      logical :: ok

      call make_engine(ea, cfg_a, case_nml("remap", "-1.5", "0.9"), ok)
      call check(error, ok, "engine A setup")
      if (allocated(error)) return
      first: block
         t_a = 0.0_wp
         call advance(ea, cfg_a, t_a, N_BEFORE, ok)
         call check(error, ok, "engine A before the checkpoint")
         if (allocated(error)) exit first
         call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, FN, t_a, N_BEFORE, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "checkpoint written")
         if (allocated(error)) exit first
         call take_snapshot(ea, sa0)
         call advance(ea, cfg_a, t_a, N_AFTER, ok)
         call check(error, ok, "engine A after the checkpoint")
         if (allocated(error)) exit first
         call take_snapshot(ea, sa)
      end block first
      call finish_engine(ea)
      if (allocated(error)) then
         call remove_file(FN)
         return
      end if

      call make_engine(eb, cfg_b, case_nml("remap", "-1.5", "0.9"), ok, restart_file=FN, t0=t_b, step0=step_b)
      call remove_file(FN)
      call check(error, ok, "engine B (warm restart) setup")
      if (allocated(error)) return
      second: block
         call check(error, step_b == N_BEFORE .and. eb%warm_restart, "warm restart at the written step")
         if (allocated(error)) exit second
         call take_snapshot(eb, sb0)
         call compare(error, sa0, sb0, "at the resume point")
         if (allocated(error)) exit second
         call advance(eb, cfg_b, t_b, N_AFTER, ok)
         call check(error, ok, "engine B after the restart")
         if (allocated(error)) exit second
         call take_snapshot(eb, sb)
         call compare(error, sa, sb, "after the resumed steps")
         if (allocated(error)) exit second
         call check_shelf_empty(error, eb, "after the resumed steps")
      end block second
      call finish_engine(eb)
   end subroutine test_restart

   subroutine test_restart_ice_refused(error)
      !! One shelf cell of the checkpoint holds ice, as in a file written without this shelf: `engine_setup`
      !! stops. The same checkpoint without that cell resumes (`restart_round_trip`).
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      real(wp) :: t
      integer :: step, ierr, ic, jc, u, stat
      logical :: ok

      call make_engine(ea, cfg_a, case_nml("remap", "-1.5", "0.9"), ok)
      call check(error, ok, "engine A setup")
      if (allocated(error)) return
      ic = ea%grid%nghost + 3
      jc = ea%grid%nghost + 3
      call check(error, ea%state%metrics%cover_frac(ic, jc) > 0.5_wp, "the chosen cell is under the shelf")
      if (.not. allocated(error)) then
         ea%state%ice%cice%aicen(ic, jc, 1) = 0.5_wp
         ea%state%ice%cice%vicen(ic, jc, 1) = 0.2_wp
         !$acc update device(ea%state%ice%cice%aicen, ea%state%ice%cice%vicen)
         call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, FN, 0.0_wp, 0, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "checkpoint written")
      end if
      call finish_engine(ea)
      if (.not. allocated(error)) then
         call make_engine(eb, cfg_b, case_nml("remap", "-1.5", "0.9"), ok, restart_file=FN, t0=t, step0=step)
         call check(error,.not. ok, "sea ice under the shelf is refused at setup")
         if (ok) then
            call finish_engine(eb)
         else
            call engine_teardown(eb)
         end if
      end if
      open (newunit=u, file=FN, status="old", iostat=stat)
      if (stat == 0) close (u, status="delete")
   end subroutine test_restart_ice_refused

end module test_cice_cavity
