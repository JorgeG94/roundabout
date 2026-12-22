!! SIS2-derived sea ice beside an ice-shelf cavity (`[ocean.ice] scheme = "sis2"` with `[ocean.cavity_dyn]` and
!! `[ocean.cavity_melt]`), stepped through the production `engine_*` sequence on one rank. The twin of
!! `test_cice_cavity`, on the same geometry: a closed 24 x 16 box (400 m, 20 km cells) whose south-west corner
!! (8 x 10 cells) lies under a flat 100 m draft, with the wind pressing the ice onto both sides of the front.
!!
!! The rule under test: the shelf is ocean to the ocean model and LAND to the sea ice.
!!
!! Cases (each names the mutation that trips it):
!!   * `mask`                `ice%ice_mask` is wet and not covered, and equals `hm`: drop the cover from the fill.
!!   * `drift_*`             nothing of the ice (state, velocity, exchange fields) and no wind is under the shelf,
!!                           before and after ice piled up on the front: seed the initial state on the ocean's
!!                           mask, or drop the cover from the stress blend.
!!   * `budgets_*`           ocean heat, salt and volume, and the ice's water, close: `budgets_sampled` (ice
!!                           carried by the ocean's velocity) trips when the front faces stay open;
!!                           `budgets_freezing` starts supercooled, for the frazil term.
!!   * `forcing_kept_out`    snowfall and shortwave over the whole domain: run the column on the ocean's mask.
!!   * `supercooled_*`       no frazil under the shelf, the melt solve freezes the water: do not pass the ice mask.
!!   * `restart_round_trip`  bit for bit, from the end and from the middle of a thermodynamics window;
!!                           `restart_needs_shelf` shows that run depends on each carried melt field: drop
!!                           `cavity_melt` or `shelf_stress` from the restart registry.
!!   * `restart_ice_refused` a checkpoint with sea ice under the shelf is refused: skip the check.
!!   * `config`              what is accepted and what is refused.
module test_sis2_cavity
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_state, only: ocean_state_restart_write, ocean_state_restart_write_drop_field, &
                              ocean_state_build_restart_registry
   use rdb_ocean_restart, only: restart_registry_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   use rdb_error_ring, only: error_ring_clear, error_ring_count, error_ring_get
   use rdb_ocean_diag_fills, only: fill_ice_tsfc
   use rdb_ocean_console_stats, only: compute_total_h, compute_total_tracer
   use rdb_eos, only: eos_freezing_point
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_sis2_cavity_tests

   real(wp), parameter :: DT = 600.0_wp
   integer, parameter :: RATIO = 2
      !! `[ocean.vmix] dt_therm_ratio` of every case.
   character(len=*), parameter :: NL = new_line("a")
   character(len=*), parameter :: FN = "test_sis2_cavity_rt"
      !! Stem of the checkpoint names (`checkpoint_name`).
   integer, parameter :: N_AFTER = 6
      !! Steps after the checkpoint in the restart cases.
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

   subroutine collect_sis2_cavity_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("config", test_config), &
                  new_unittest("mask", test_mask), &
                  new_unittest("drift_sis2_c", test_drift_sis2_c), &
                  new_unittest("drift_cice_c", test_drift_cice_c), &
                  new_unittest("budgets_sis2_c", test_budgets_sis2_c), &
                  new_unittest("budgets_cice_c", test_budgets_cice_c), &
                  new_unittest("budgets_sampled", test_budgets_sampled), &
                  new_unittest("budgets_freezing", test_budgets_freezing), &
                  new_unittest("budgets_epbl", test_budgets_epbl), &
                  new_unittest("budgets_periodic", test_budgets_periodic), &
                  new_unittest("forcing_kept_out", test_forcing_kept_out), &
                  new_unittest("supercooled_surface", test_supercooled_surface), &
                  new_unittest("supercooled_column", test_supercooled_column), &
                  new_unittest("restart_round_trip", test_restart), &
                  new_unittest("restart_needs_shelf", test_restart_needs_shelf), &
                  new_unittest("restart_ice_refused", test_restart_ice_refused) &
                  ]
   end subroutine collect_sis2_cavity_tests

   ! ------------------------------------------------------------------
   ! input and engine plumbing
   ! ------------------------------------------------------------------

   function case_nml(dyn, temp, conc, ice_keys, cavity, melt) result(nml)
      !! The case text. `cavity`, `melt` default `.true.`.
      character(len=*), intent(in) :: dyn
         !! "sis2_c" or "cice_c" (`[ocean.ice_dyn] dyn_scheme`), or "sampled": no ice dynamics, the ice moves
         !! with the ocean's surface velocity.
      character(len=*), intent(in) :: temp
         !! Uniform initial ocean temperature [degC].
      character(len=*), intent(in) :: conc
         !! Initial ice concentration outside the shelf ("0.0": no ice).
      character(len=*), intent(in), optional :: ice_keys
         !! Extra `[ocean.ice]` lines.
      logical, intent(in), optional :: cavity, melt
      character(len=:), allocatable :: nml
      character(len=:), allocatable :: ice
      logical :: with_cavity, with_melt

      with_cavity = .true.
      if (present(cavity)) with_cavity = cavity
      with_melt = with_cavity
      if (present(melt)) with_melt = melt

      ice = "[ocean.ice]"//NL//"enable = true"//NL//'scheme = "sis2"'//NL// &
            "ncat = 5"//NL//"nk_ice = 2"//NL//"hfreeze = 10.0"//NL// &
            "transport = true"//NL//"adv_substeps = 2"//NL// &
            "air_temp = -20.0"//NL//"restore_lambda = 15.0"//NL
      if (dyn /= "sampled") ice = ice//"dynamics = true"//NL//"evp_sub_steps = 120"//NL
      if (present(ice_keys)) ice = ice//ice_keys
      if (dyn == "cice_c") ice = ice//"[ocean.ice_dyn]"//NL//'dyn_scheme = "cice_c"'//NL//"ndte = 40"//NL// &
                                 "[ocean.ice_ridge]"//NL//"kstrength = 0"//NL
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
            "wind_stress_x = -0.2"//NL//"wind_stress_y = -0.12"//NL// &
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

   function replace(s, a, b) result(r)
      character(len=*), intent(in) :: s, a, b
      character(len=:), allocatable :: r
      integer :: p
      p = index(s, a)
      if (p == 0) error stop "test_sis2_cavity: replace(): needle not found in the case text: "//a
      r = s(1:p - 1)//b//s(p + len(a):)
   end function replace

   function restart_nml() result(nml)
      !! A run that reads all the carried shelf state. The melt is real water: the thermodynamics step that opens
      !! a window spends the `cavity_melt`, `cavity_active`, `cavity_s_far` and `cavity_t_b` of the last window.
      !! With the top drag off, KPP takes its under-ice `u_*` from the melt slot's (`shelf_stress`, refilled from
      !! `cavity_ustar` every step), over thin layers.
      character(len=:), allocatable :: nml
      nml = case_nml("sis2_c", "-1.8", "0.9")
      nml = replace(nml, "nz_layers = 4", "nz_layers = 16")
      nml = replace(nml, "[ocean.tdrag]"//NL//"enable = true"//NL//'form = "quadratic"'//NL//"cd = 2.5e-3"//NL, "")
      nml = nml//"u_tide = 0.2"//NL//'freshwater = "mass"'//NL
   end function restart_nml

   subroutine ensure_comm()
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   subroutine make_engine(engine, cfg, nml, ok, restart_file, t0, step0, setup_status)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      character(len=*), intent(in) :: nml
      logical, intent(out) :: ok
      character(len=*), intent(in), optional :: restart_file
      real(wp), intent(out), optional :: t0
      integer, intent(out), optional :: step0
      integer, intent(out), optional :: setup_status
         !! Status of `engine_setup`; -1 when the input was refused before it.
      integer :: ierr

      ok = .false.
      if (present(setup_status)) setup_status = -1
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
      if (present(setup_status)) setup_status = ierr
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      ok = .true.
   end subroutine make_engine

   subroutine finish_engine(engine)
      type(ocean_engine_t), intent(inout) :: engine
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine finish_engine

   function checkpoint_name(drop_tag) result(name)
      !! File of the checkpoint written without `drop_tag` ("": the full one).
      character(len=*), intent(in) :: drop_tag
      character(len=:), allocatable :: name
      name = FN//trim(drop_tag)//".nc"
   end function checkpoint_name

   subroutine remove_checkpoint(drop_tag)
      character(len=*), intent(in) :: drop_tag
      integer :: u, stat
      open (newunit=u, file=checkpoint_name(drop_tag), status="old", iostat=stat)
      if (stat == 0) close (u, status="delete")
   end subroutine remove_checkpoint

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

      !$acc update self(engine%state%ice%part_size, engine%state%ice%m_ice, engine%state%ice%m_snow)
      !$acc update self(engine%state%ice%aice, engine%state%ice%vice, engine%state%ice%vsno)
      !$acc update self(engine%state%ice%u_ice, engine%state%ice%v_ice)
      !$acc update self(engine%state%ice%frazil_heat, engine%state%ice%frzmlt, engine%state%ice%melt_potential)
      !$acc update self(engine%state%ice%fb, engine%state%ice%sst_seam, engine%state%ice%ssurf_seam)
      !$acc update self(engine%state%ice%tfw_seam, engine%state%ice%snow_part_ocn)
      !$acc update self(engine%state%ice%heat_flux_diag, engine%state%ice%sw_thru_diag)
      !$acc update self(engine%state%ice%m_melt_diag, engine%state%ice%m_frozen_diag)
      !$acc update self(engine%state%ice%salt_flux_diag, engine%state%ice%fprec_ocn_diag)
      !$acc update self(engine%state%surface_flux%heat_ice, engine%state%surface_flux%salt_ice)
      !$acc update self(engine%state%surface_flux%sw_ice)
      !$acc update self(engine%state%surface_stress%tau_x, engine%state%surface_stress%tau_y)
      !$acc update self(engine%state%surface_stress%stress_mag)
      associate (s => engine%state%ice, cov => engine%state%metrics%cover_frac, &
                 sf => engine%state%surface_flux, ss => engine%state%surface_stress)
         ! category 0 is open water: the covered cells must stay 1 there
         m = max(covered_max_3d(cov, s%part_size(:, :, 1:)), covered_max_2d(cov, s%aice), &
                 covered_max_2d(cov, s%part_size(:, :, 0) - 1.0_wp))
         call check(error, m == 0.0_wp, when//": no ice area under the shelf")
         if (allocated(error)) return
         m = max(covered_max_3d(cov, s%m_ice), covered_max_2d(cov, s%vice))
         call check(error, m == 0.0_wp, when//": no ice mass under the shelf")
         if (allocated(error)) return
         m = max(covered_max_3d(cov, s%m_snow), covered_max_2d(cov, s%vsno))
         call check(error, m == 0.0_wp, when//": no snow under the shelf")
         if (allocated(error)) return
         ! (enthalpy and salinity of an ice-free cell keep filler values with zero mass, on land and here)
         call covered_face_max(cov, s%u_ice, s%v_ice, m)
         call check(error, m == 0.0_wp, when//": no ice velocity on a face touching the shelf")
         if (allocated(error)) return
         m = max(covered_max_2d(cov, s%frazil_heat), covered_max_2d(cov, s%frzmlt), &
                 covered_max_2d(cov, s%melt_potential))
         call check(error, m == 0.0_wp, when//": no frazil bank or melt potential under the shelf")
         if (allocated(error)) return
         m = max(covered_max_2d(cov, s%fb), covered_max_2d(cov, s%sst_seam), covered_max_2d(cov, s%ssurf_seam), &
                 covered_max_2d(cov, s%tfw_seam))
         call check(error, m == 0.0_wp, when//": no ocean state sampled under the shelf")
         if (allocated(error)) return
         m = max(covered_max_2d(cov, s%heat_flux_diag), covered_max_2d(cov, s%sw_thru_diag), &
                 covered_max_2d(cov, s%m_melt_diag), covered_max_2d(cov, s%m_frozen_diag), &
                 covered_max_2d(cov, s%salt_flux_diag), covered_max_2d(cov, s%fprec_ocn_diag), &
                 covered_max_2d(cov, s%snow_part_ocn), covered_max_2d(cov, sf%heat_ice), &
                 covered_max_2d(cov, sf%salt_ice), covered_max_2d(cov, sf%sw_ice))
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

      !$acc update self(engine%state%ice%vice, engine%state%ice%u_ice, engine%state%ice%v_ice)
      cells = 0
      others = 0
      vice_front = 0.0_wp
      vice_open = 0.0_wp
      speed = 0.0_wp
      ng = engine%grid%nghost
      associate (cov => engine%state%metrics%cover_frac, s => engine%state%ice)
         do j = ng + 1, ng + engine%grid%ny_phys
            do i = ng + 1, ng + engine%grid%nx_phys
               if (cov(i, j) > 0.5_wp) cycle
               if (max(cov(i - 1, j), cov(i, j - 1)) > 0.5_wp) then
                  cells = cells + 1
                  vice_front = vice_front + s%vice(i, j)
                  if (cov(i - 1, j) > 0.5_wp) speed = max(speed, -s%u_ice(i + 1, j))
                  if (cov(i, j - 1) > 0.5_wp) speed = max(speed, -s%v_ice(i, j + 1))
               else
                  others = others + 1
                  vice_open = vice_open + s%vice(i, j)
               end if
            end do
         end do
      end associate
      if (cells > 0) vice_front = vice_front/real(cells, wp)
      if (others > 0) vice_open = vice_open/real(others, wp)
   end subroutine front_stats

   ! ------------------------------------------------------------------
   ! configuration and mask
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
      !! Every refused text is accepted with one thing changed, so the refusal is that thing's.  The engine
      !! refuses two ranks before it builds anything, so one process can ask for them.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      integer :: ierr, m
      logical :: named
      character(len=*), parameter :: COMP = "enable_components = true"
      character(len=5), parameter :: FIELD(9) = [character(len=5) :: "tas", "huss", "uas", "vas", "psl", &
                                                 "rlds", "rsds", "prra", "prsn"]
      character(len=:), allocatable :: nml, bulk
      integer :: k
      call ensure_comm()
      call check(error, verdict(case_nml("sis2_c", "-1.8", "0.9")), "SIS2 + cavity + melt accepted")
      if (allocated(error)) return
      call check(error, verdict(case_nml("cice_c", "-1.8", "0.9")), "SIS2 + cice_c dynamics + cavity + melt accepted")
      if (allocated(error)) return
      call check(error, verdict(case_nml("sampled", "-1.8", "0.9")), "SIS2 without dynamics + cavity + melt accepted")
      if (allocated(error)) return
      call check(error, verdict(restart_nml()), "SIS2 + cavity + melt as real water accepted")
      if (allocated(error)) return
      ! the component set: the melt needs it too, so it is judged without the melt
      nml = case_nml("sis2_c", "-1.8", "0.9", melt=.false.)
      call check(error, verdict(nml), "SIS2 + cavity accepted")
      if (allocated(error)) return
      call check(error,.not. verdict(replace(nml, COMP, "enable_components = false")), &
                 "SIS2 + cavity without the flux components refused")
      if (allocated(error)) return
      nml = case_nml("sis2_c", "-1.8", "0.9", cavity=.false.)
      call check(error, verdict(replace(nml, COMP, "enable_components = false")), &
                 "SIS2 without the flux components accepted when there is no cavity")
      if (allocated(error)) return
      ! the bulk formulae, on a spherical box with a prescribed atmosphere (the files are not opened here)
      bulk = "[ocean.atm_forcing]"//NL//"enable = true"//NL//"wind_relative = false"//NL
      do k = 1, size(FIELD)
         bulk = bulk//"filelist_"//trim(FIELD(k))//' = "none.lst"'//NL
      end do
      bulk = bulk//"[ocean.bulk_flux]"//NL//"enable = true"//NL// &
             "[ocean.grid]"//NL//'grid_config = "spherical"'//NL//"lon_west = 20.0"//NL//"lat_south = 70.0"//NL// &
             'coriolis_scheme = "planetary"'//NL
      call check(error, verdict(with_atmosphere(case_nml("sis2_c", "-1.8", "0.9", cavity=.false.))//bulk), &
                 "SIS2 under the bulk formulae accepted when there is no cavity")
      if (allocated(error)) return
      call check(error,.not. verdict(with_atmosphere(case_nml("sis2_c", "-1.8", "0.9"))//bulk), &
                 "SIS2 + cavity under the bulk formulae refused")
      if (allocated(error)) return
      call read_config_from_toml_string(case_nml("sis2_c", "-1.8", "0.9"), cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the pair validates")
      if (allocated(error)) return
      call error_ring_clear()
      call engine_setup(engine, cfg, ierr, compute_rank=0, compute_size=2)
      named = .false.
      do m = 0, error_ring_count() - 1
         if (index(error_ring_get(m), "[ocean.ice] enable is unproven on a decomposed domain") > 0) named = .true.
      end do
      call engine_teardown(engine)
      call check(error, ierr /= OCEAN_STATUS_OK .and. named, "SIS2 + cavity refused on two ranks, by name")
   end subroutine test_config

   function with_atmosphere(nml) result(r)
      !! The case text on a 0.25 degree grid, dated and without the prescribed wind stress.
      character(len=*), intent(in) :: nml
      character(len=:), allocatable :: r
      r = replace(nml, "dx = 20000.0"//NL//"dy = 20000.0", "dx = 0.25"//NL//"dy = 0.25")
      r = replace(r, "dt_fixed = 600.0", "dt_fixed = 600.0"//NL//'start_date = "2000-01-01"')
      r = replace(r, "coriolis_f = -1.4e-4"//NL//"wind_stress_x = -0.2"//NL//"wind_stress_y = -0.12"//NL, &
                  "wind_stress_x = 0.0"//NL//"wind_stress_y = 0.0"//NL)
   end function with_atmosphere

   subroutine test_mask(error)
      !! `ice_mask` = wet and not covered on the whole array, equal to the C-grid dynamics' `hm` on every owned
      !! cell, and absent without a cavity.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine, plain
      type(config_t) :: cfg, cfg_plain
      logical :: ok
      integer :: i, j, ng, ncov, nbad, ndiff

      call make_engine(engine, cfg, case_nml("cice_c", "-1.8", "0.9"), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      ng = engine%grid%nghost
      ncov = 0
      nbad = 0
      ndiff = 0
      call check(error, allocated(engine%state%ice%ice_mask), "the ice has a mask of its own")
      if (.not. allocated(error)) then
         associate (im => engine%state%ice%ice_mask, hm => engine%state%ice_cgrid%hm, m => engine%state%metrics)
            do j = 1, engine%grid%ny_total
               do i = 1, engine%grid%nx_total
                  if (im(i, j) /= m%wet_T(i, j)*(1.0_wp - m%cover_frac(i, j))) nbad = nbad + 1
               end do
            end do
            do j = ng + 1, ng + engine%grid%ny_phys
               do i = ng + 1, ng + engine%grid%nx_phys
                  if (m%wet_T(i, j) > 0.5_wp .and. im(i, j) < 0.5_wp) ncov = ncov + 1
                  if (im(i, j) /= hm(i, j)) ndiff = ndiff + 1
               end do
            end do
         end associate
         call check(error, ncov == 80, "8 x 10 wet cells are shut to the ice")
         if (.not. allocated(error)) call check(error, nbad == 0, "the ice mask is the ocean's times the shelf")
         if (.not. allocated(error)) call check(error, ndiff == 0, "the dynamics' mask agrees on every owned cell")
      end if
      call finish_engine(engine)
      if (allocated(error)) return

      call make_engine(plain, cfg_plain, case_nml("sis2_c", "-1.8", "0.9", cavity=.false.), ok)
      call check(error, ok, "engine setup without a cavity")
      if (allocated(error)) return
      call check(error,.not. allocated(plain%state%ice%ice_mask), "no ice mask is allocated without a cavity")
      call finish_engine(plain)
   end subroutine test_mask

   ! ------------------------------------------------------------------
   ! drift against the front
   ! ------------------------------------------------------------------

   subroutine drift_case(error, dyn)
      !! One day of wind onto the front. The step count is odd: the last step is inside a thermodynamics
      !! window, so the concentrations its stress blend used are still the state's.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: dyn
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, vf0, vo0, vf, vo, speed, tau_a_max, dmax, expect, a_u
      integer :: cells, i, j, ng
      logical :: ok

      call make_engine(engine, cfg, case_nml(dyn, "-1.85", "0.9"), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      run: block
         call check_shelf_empty(error, engine, "initial state")
         if (allocated(error)) exit run
         call front_stats(engine, cells, vf0, vo0, speed)
         call check(error, cells == 18 .and. abs(vf0 - 0.9_wp) < 1.0e-12_wp, "ice is seeded up to the front")
         if (allocated(error)) exit run
         t = 0.0_wp
         call advance(engine, cfg, t, 145, ok)
         call check(error, ok, "145 steps ran")
         if (allocated(error)) exit run
         call front_stats(engine, cells, vf, vo, speed)
         write (*, '(a,a,4(a,es11.4))') "  drift ", dyn, ": mean ice volume at the front ", vf, " elsewhere ", vo, &
            ", start ", vf0, ", speed towards the front ", speed
         call check(error, speed > 0.01_wp, "the ice moves towards the front")
         if (allocated(error)) exit run
         call check(error, vf > 1.1_wp*vo, "and piles up on it")
         if (allocated(error)) exit run
         call check_shelf_empty(error, engine, "after the drift")
         if (allocated(error)) exit run

         ! The open-water hand-off is untouched, and the snapshot the ice feels is NOT masked under the shelf:
         ! the zero above is the hand-off's doing.
         !$acc update self(engine%state%ice%tau_a_x, engine%state%ice%fxoc)
         if (dyn == "cice_c") then
            !$acc update self(engine%state%ice%dync%w%strocnxE, engine%state%ice%dync%w%aiE)
         end if
         ng = engine%grid%nghost
         tau_a_max = 0.0_wp
         dmax = 0.0_wp
         associate (cov => engine%state%metrics%cover_frac, s => engine%state%ice, &
                    tau => engine%state%surface_stress%tau_x)
            do j = ng + 1, ng + engine%grid%ny_phys
               do i = ng + 2, ng + engine%grid%nx_phys
                  if (max(cov(i - 1, j), cov(i, j)) > 0.5_wp) then
                     tau_a_max = max(tau_a_max, abs(s%tau_a_x(i, j)))
                  else
                     if (dyn == "cice_c") then
                        expect = (1.0_wp - s%dync%w%aiE(i - 1, j))*s%tau_a_x(i, j) - s%dync%w%strocnxE(i - 1, j)
                     else
                        a_u = 0.5_wp*(min(1.0_wp, sum(s%part_size(i - 1, j, 1:))) + min(1.0_wp, sum(s%part_size(i, j, 1:))))
                        expect = (1.0_wp - a_u)*s%tau_a_x(i, j) + a_u*s%fxoc(i, j)
                     end if
                     dmax = max(dmax, abs(tau(i, j) - expect))
                  end if
               end do
            end do
         end associate
         call check(error, tau_a_max > 0.05_wp, "there is a wind to keep off the shelf")
         if (allocated(error)) exit run
         call check(error, dmax <= 1.0e-12_wp, "open water: tau is the wind and ice stress by concentration")
      end block run
      call finish_engine(engine)
   end subroutine drift_case

   subroutine test_drift_sis2_c(error)
      type(error_type), allocatable, intent(out) :: error
      call drift_case(error, "sis2_c")
   end subroutine test_drift_sis2_c

   subroutine test_drift_cice_c(error)
      type(error_type), allocatable, intent(out) :: error
      call drift_case(error, "cice_c")
   end subroutine test_drift_cice_c

   ! ------------------------------------------------------------------
   ! budgets
   ! ------------------------------------------------------------------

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

   function ice_water(engine) result(mass)
      !! Ice plus snow mass [kg] over the owned cells.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp) :: mass
      integer :: i, j, ng
      !$acc update self(engine%state%ice%part_size, engine%state%ice%m_ice, engine%state%ice%m_snow)
      ng = engine%grid%nghost
      mass = 0.0_wp
      associate (s => engine%state%ice, area => engine%state%metrics%areaT)
         do j = ng + 1, ng + engine%grid%ny_phys
            do i = ng + 1, ng + engine%grid%nx_phys
               mass = mass + area(i, j)*sum(s%part_size(i, j, 1:)*(s%m_ice(i, j, :) + s%m_snow(i, j, :)))
            end do
         end do
      end associate
   end function ice_water

   subroutine budgets_case(error, dyn, temp, frazil_on, case_text)
      !! Ocean + sea ice + shelf. The ocean's change over the run must equal what the ice handed over (heat
      !! `heat_ice + sw_ice`, virtual salt `salt_ice`) plus what the shelf gave (`heat_cavity`, `salt_cavity`)
      !! plus the heat of the frazil clamp. Each window's fluxes reach the ocean in the NEXT window, so the last
      !! window is left out. Virtual fresh water: the ocean's volume is constant. The ice's own water changes by
      !! what froze minus what melted: ice carried under the shelf and dropped there breaks that line.
      !!
      !! The SIS2 scheme has no whole-step ledger, so the ice's heat and salt are not closed here (its column
      !! identities are in `test_ocean_ice_driver_column`). Tolerances: 1e-8 of the exchange for the ocean, as in
      !! `test_cice_cavity`; 1e-9 of the ice mass, the sum of the kernels' rounding over 50 windows.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: dyn, temp
         !! Dynamics and initial temperature (`case_nml`); the water freezes at -1.865 degC.
      logical, intent(in) :: frazil_on
         !! `temp` is below that: the frazil clamp must act, instead of the ice melting into the ocean.
      character(len=*), intent(in), optional :: case_text
         !! Input to run in place of `case_nml(dyn, temp, "0.9")`.
      integer, parameter :: NSTEPS = 100
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, h0, s0, v0, w0, h1, s1, v1, w1, frazil, carried
      real(wp) :: ice_h, ice_s, shelf_h, shelf_s, ap_ice_h, ap_ice_s, ap_shelf_h, ap_shelf_s
      real(wp) :: froze, melted, res_h, res_s, res_w, scl_h, scl_s, w, m_cell
      integer :: n, i, j, is, ie, js, je
      character(len=:), allocatable :: nml
      logical :: ok

      nml = case_nml(dyn, temp, "0.9")
      if (present(case_text)) nml = case_text
      ! the strong tidal `u_*` makes the shelf's flux a visible part of the ocean's change
      call make_engine(engine, cfg, nml//"u_tide = 0.2"//NL, ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      is = engine%grid%nghost + 1
      ie = engine%grid%nghost + engine%grid%nx_phys
      js = engine%grid%nghost + 1
      je = engine%grid%nghost + engine%grid%ny_phys
      ice_h = 0.0_wp; ice_s = 0.0_wp; shelf_h = 0.0_wp; shelf_s = 0.0_wp
      ap_ice_h = 0.0_wp; ap_ice_s = 0.0_wp; ap_shelf_h = 0.0_wp; ap_shelf_s = 0.0_wp
      froze = 0.0_wp
      melted = 0.0_wp
      carried = 0.0_wp
      t = 0.0_wp
      run: block
         call ocean_totals(engine, h0, s0, v0)
         w0 = ice_water(engine)
         do n = 1, NSTEPS/RATIO
            call advance(engine, cfg, t, RATIO, ok)
            call check(error, ok, "the window ran")
            if (allocated(error)) exit run
            !$acc update self(engine%state%surface_flux%heat_ice, engine%state%surface_flux%salt_ice)
            !$acc update self(engine%state%surface_flux%sw_ice)
            !$acc update self(engine%state%surface_flux%heat_cavity, engine%state%surface_flux%salt_cavity)
            !$acc update self(engine%state%ice%m_frozen_diag, engine%state%ice%m_melt_diag)
            !$acc update self(engine%state%ice%part_size, engine%state%ice%m_ice, engine%state%ice%m_snow)
            !$acc update self(engine%state%multilayer%u_face_x_layer, engine%state%multilayer%v_face_y_layer)
            ! the windows before this one have reached the ocean
            ap_ice_h = ice_h
            ap_ice_s = ice_s
            ap_shelf_h = shelf_h
            ap_shelf_s = shelf_s
            associate (sf => engine%state%surface_flux, s => engine%state%ice, area => engine%state%metrics%areaT, &
                       cov => engine%state%metrics%cover_frac, ms => engine%state%multilayer, &
                       dy_cu => engine%state%metrics%dy_cu, dx_cv => engine%state%metrics%dx_cv)
               do j = js, je
                  do i = is, ie
                     w = area(i, j)*real(RATIO, wp)*DT
                     ice_h = ice_h + w*(sf%heat_ice(i, j) + sf%sw_ice(i, j))
                     ice_s = ice_s + w*sf%salt_ice(i, j)
                     shelf_h = shelf_h + w*sf%heat_cavity(i, j)
                     shelf_s = shelf_s + w*sf%salt_cavity(i, j)
                     ! `m_melt_diag` is melt minus basal growth, both signs in one field
                     froze = froze + area(i, j)*(s%m_frozen_diag(i, j) + max(-s%m_melt_diag(i, j), 0.0_wp))
                     melted = melted + area(i, j)*max(s%m_melt_diag(i, j), 0.0_wp)
                     if (cov(i, j) > 0.5_wp) cycle
                     ! `carried`: the ice of the open cells beside the front (the shelf fills the south-west corner)
                     ! that the ocean's surface velocity would take under the shelf if the front faces were open
                     m_cell = sum(s%part_size(i, j, 1:)*(s%m_ice(i, j, :) + s%m_snow(i, j, :)))*real(RATIO, wp)*DT
                     if (cov(i - 1, j) > 0.5_wp) &
                        carried = carried + m_cell*dy_cu(i, j)*max(-ms%u_face_x_layer(i, j, ms%nz_ml), 0.0_wp)
                     if (cov(i, j - 1) > 0.5_wp) &
                        carried = carried + m_cell*dx_cv(i, j)*max(-ms%v_face_y_layer(i, j, ms%nz_ml), 0.0_wp)
                  end do
               end do
            end associate
         end do
         call ocean_totals(engine, h1, s1, v1)
         w1 = ice_water(engine)
         ! frazil: `heat_budget_frazil` sums h*dT of every clamp of the run (nothing drains it here)
         !$acc update self(engine%state%ice%heat_budget_frazil)
         frazil = 0.0_wp
         associate (hb => engine%state%ice%heat_budget_frazil, area => engine%state%metrics%areaT, &
                    eos => engine%state%eos)
            do j = js, je
               do i = is, ie
                  frazil = frazil + eos%rho0*eos%c_p*area(i, j)*hb(i, j, 1)
               end do
            end do
         end associate
         scl_h = max(abs(h1 - h0), abs(ap_ice_h), abs(ap_shelf_h))
         scl_s = max(abs(s1 - s0), abs(ap_ice_s), abs(ap_shelf_s))
         res_h = abs((h1 - h0) - frazil - ap_ice_h - ap_shelf_h)/scl_h
         res_s = abs((s1 - s0) - ap_ice_s - ap_shelf_s)/scl_s
         res_w = abs((w1 - w0) - (froze - melted))/w0
         write (*, '(a,a,4(a,es11.4))') "  budgets ", dyn//" "//temp, ": heat [J] dH ", h1 - h0, " ice ", ap_ice_h, &
            " shelf ", ap_shelf_h, " frazil ", frazil
         write (*, '(a,a,3(a,es11.4))') "  budgets ", dyn//" "//temp, ": salt dS ", s1 - s0, " ice ", ap_ice_s, &
            " shelf ", ap_shelf_s
         write (*, '(a,a,4(a,es11.4))') "  budgets ", dyn//" "//temp, ": ice water [kg] ", w0, " change ", w1 - w0, &
            " froze ", froze, " melted ", melted
         write (*, '(a,a,4(1x,es10.3),a,es10.3)') "  budgets ", dyn//" "//temp// &
            " residuals (ocean heat, salt, volume, ice water):", &
            res_h, res_s, abs(v1 - v0)/v0, res_w, "; ice the ocean would carry under the shelf [kg] ", carried
         ! non-vacuity: a flux smaller than the tolerance of its line would not be tested
         if (frazil_on) then
            call check(error, frazil > 1.0e-3_wp*scl_h .and. abs(ap_shelf_h) > 1.0e-3_wp*scl_h, &
                       "frazil and shelf both exchange heat")
         else
            call check(error, abs(ap_ice_h) > 1.0e-3_wp*scl_h .and. abs(ap_shelf_h) > 1.0e-3_wp*scl_h, &
                       "ice and shelf both exchange heat")
         end if
         if (allocated(error)) exit run
         call check(error, abs(ap_ice_s) > 1.0e-3_wp*scl_s .and. abs(ap_shelf_s) > 1.0e-3_wp*scl_s, &
                    "ice and shelf both exchange salt")
         if (allocated(error)) exit run
         call check(error, froze > 1.0e-6_wp*w0 .and. (frazil_on .or. melted > 1.0e-6_wp*w0), &
                    "the ice grows, and melts where the water is warm")
         if (allocated(error)) exit run
         call check(error, carried > 1.0e-6_wp*w0, "the ocean would carry ice under the shelf")
         if (allocated(error)) exit run
         call check(error, res_h < 1.0e-8_wp, "ocean heat = ice + shelf + frazil")
         if (allocated(error)) exit run
         call check(error, res_s < 1.0e-8_wp, "ocean salt = ice + shelf")
         if (allocated(error)) exit run
         call check(error, abs(v1 - v0) <= 1.0e-12_wp*v0, "ocean volume constant (virtual fresh water)")
         if (allocated(error)) exit run
         call check(error, res_w < 1.0e-9_wp, "ice water = frozen - melted")
         if (allocated(error)) exit run
         call check_shelf_empty(error, engine, "after the budget run")
      end block run
      call finish_engine(engine)
   end subroutine budgets_case

   subroutine test_budgets_sis2_c(error)
      type(error_type), allocatable, intent(out) :: error
      call budgets_case(error, "sis2_c", "-1.86", .false.)
   end subroutine test_budgets_sis2_c

   subroutine test_budgets_cice_c(error)
      type(error_type), allocatable, intent(out) :: error
      call budgets_case(error, "cice_c", "-1.86", .false.)
   end subroutine test_budgets_cice_c

   subroutine test_budgets_sampled(error)
      type(error_type), allocatable, intent(out) :: error
      call budgets_case(error, "sampled", "-1.86", .false.)
   end subroutine test_budgets_sampled

   subroutine test_budgets_freezing(error)
      type(error_type), allocatable, intent(out) :: error
      call budgets_case(error, "sampled", "-1.9", .true.)
   end subroutine test_budgets_freezing

   subroutine test_budgets_epbl(error)
      !! ePBL has its own melt-potential call; the ice stress goes in on the A-weighted faces.
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: nml
      nml = case_nml("sis2_c", "-1.86", "0.9", ice_keys="a_face_stress = true"//NL)
      nml = replace(nml, "[ocean.pgf]", "[ocean.epbl]"//NL//"enable = true"//NL//"[ocean.pgf]")
      call budgets_case(error, "sis2_c", "-1.86", .false., case_text=nml)
   end subroutine test_budgets_epbl

   subroutine test_budgets_periodic(error)
      !! The shelf's back, on the western edge, is a second front to the ice leaving the box in the east.
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: nml
      nml = replace(case_nml("sis2_c", "-1.86", "0.9"), 'west = "wall"'//NL//'east = "wall"', &
                    'west = "periodic"'//NL//'east = "periodic"')
      call budgets_case(error, "sis2_c", "-1.86", .false., case_text=nml)
   end subroutine test_budgets_periodic

   subroutine test_forcing_kept_out(error)
      !! Snowfall and shortwave fall on every cell. An ice-free cell passes the snow to the ocean, so a covered
      !! cell left in the ice's mask would freshen and cool the water under the shelf. The configured constant
      !! fluxes are kept off by the assembler alone.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, raw_snow, raw_sw, open_snow, open_sw
      real(wp), allocatable :: tsfc(:, :, :)
      integer :: i, j, ng, nbad, ntsfc
      logical :: ok

      call make_engine(engine, cfg, &
                       replace(case_nml("sis2_c", "-1.8", "0.9", &
                                        ice_keys="snowfall = 2.0e-5"//NL//"sw_down = 100.0"//NL), &
                               "enable_thermodynamics = true", &
                               "enable_thermodynamics = true"//NL//"q_heat = -20.0"//NL//"q_salt = 1.0e-4"), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      run: block
         t = 0.0_wp
         call advance(engine, cfg, t, 2*RATIO, ok)
         call check(error, ok, "two thermodynamics windows ran")
         if (allocated(error)) exit run
         call check_shelf_empty(error, engine, "snowfall and shortwave")
         if (allocated(error)) exit run
         !$acc update self(engine%state%ice%atm_fprec, engine%state%ice%atm_sw_dn)
         !$acc update self(engine%state%surface_flux%Q_heat, engine%state%surface_flux%Q_salt)
         !$acc update self(engine%state%surface_flux%heat_cavity, engine%state%surface_flux%salt_cavity)
         ng = engine%grid%nghost
         nbad = 0
         open_snow = 0.0_wp
         open_sw = 0.0_wp
         associate (cov => engine%state%metrics%cover_frac, sf => engine%state%surface_flux, s => engine%state%ice)
            raw_snow = covered_max_2d(cov, s%atm_fprec)
            raw_sw = covered_max_2d(cov, s%atm_sw_dn)
            do j = ng + 1, ng + engine%grid%ny_phys
               do i = ng + 1, ng + engine%grid%nx_phys
                  if (cov(i, j) > 0.5_wp) then
                     if (sf%Q_heat(i, j) /= sf%heat_cavity(i, j)) nbad = nbad + 1
                     if (sf%Q_salt(i, j) /= sf%salt_cavity(i, j)) nbad = nbad + 1
                  else
                     open_snow = max(open_snow, s%fprec_ocn_diag(i, j))
                     open_sw = max(open_sw, sf%sw_ice(i, j))
                  end if
               end do
            end do
         end associate
         call check(error, raw_snow > 0.0_wp .and. raw_sw > 0.0_wp, "there is an atmosphere to keep off the shelf")
         if (allocated(error)) exit run
         call check(error, open_snow > 0.0_wp .and. open_sw > 0.0_wp, "open water gets snow and shortwave")
         if (allocated(error)) exit run
         call check(error, nbad == 0, "the ocean under the shelf gets the shelf's heat and salt only")
         if (allocated(error)) exit run
         allocate (tsfc(engine%grid%nx_total, engine%grid%ny_total, 1), source=0.0_wp)
         !$acc enter data copyin(tsfc)
         call fill_ice_tsfc(engine%state, tsfc)
         !$acc exit data copyout(tsfc)
         ntsfc = 0
         do j = ng + 1, ng + engine%grid%ny_phys
            do i = ng + 1, ng + engine%grid%nx_phys
               if (ieee_is_finite(tsfc(i, j, 1)) .neqv. engine%state%ice%ice_mask(i, j) > 0.5_wp) ntsfc = ntsfc + 1
            end do
         end do
         call check(error, ntsfc == 0, "the Tsfc diagnostic is missing under the shelf and nowhere else")
      end block run
      call finish_engine(engine)
   end subroutine test_forcing_kept_out

   ! ------------------------------------------------------------------
   ! supercooled water
   ! ------------------------------------------------------------------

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

      call make_engine(engine, cfg, case_nml("sis2_c", "-2.0", "0.0", ice_keys=ice_keys), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      run: block
         t = 0.0_wp
         call advance(engine, cfg, t, RATIO, ok)
         call check(error, ok, "one thermodynamics window ran")
         if (allocated(error)) exit run
         call check_shelf_empty(error, engine, "supercooled")
         if (allocated(error)) exit run
         !$acc update self(engine%state%cavity_flux%melt, engine%state%surface_flux%heat_cavity)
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
                    melt => engine%state%cavity_flux%melt, vice => engine%state%ice%vice)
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
      call supercooled_case(error, "frazil_column = true"//NL//"pressure_dependent_frazil = true"//NL// &
                            "reclaim_frazil = true"//NL)
   end subroutine test_supercooled_column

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
            if (snap%n >= MAXF) error stop "test_sis2_cavity: raise MAXF"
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

   subroutine differing(sa, sb, msg)
      !! Tags of the registry fields that are not equal bit for bit ("" when all are).
      type(snapshot_t), intent(in) :: sa, sb
      character(len=:), allocatable, intent(out) :: msg
      integer :: e, i, j, k
      logical :: same

      msg = ""
      if (sa%n /= sb%n) then
         msg = " (field count)"
         return
      end if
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
   end subroutine differing

   subroutine straight_run(error, n_before, drop_tags, s_file, s_end)
      !! The uninterrupted run, with one checkpoint per entry of `drop_tags` after `n_before` steps: that field
      !! is left out of it ("": the full checkpoint).
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: n_before
      character(len=*), intent(in) :: drop_tags(:)
      type(snapshot_t), intent(inout) :: s_file, s_end
      type(ocean_engine_t), target :: ea
      type(config_t) :: cfg
      real(wp) :: t
      integer :: ierr, k
      logical :: ok

      call make_engine(ea, cfg, restart_nml(), ok)
      call check(error, ok, "engine A setup")
      if (allocated(error)) return
      run: block
         t = 0.0_wp
         call advance(ea, cfg, t, n_before, ok)
         call check(error, ok, "engine A before the checkpoint")
         if (allocated(error)) exit run
         do k = 1, size(drop_tags)
            if (drop_tags(k) == "") then
               call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, checkpoint_name(""), t, n_before, ierr=ierr)
            else
               call ocean_state_restart_write_drop_field(ea%state, ea%grid, ea%decomp, checkpoint_name(drop_tags(k)), &
                                                         t, n_before, trim(drop_tags(k)), ierr=ierr)
            end if
            call check(error, ierr == OCEAN_STATUS_OK, "checkpoint written")
            if (allocated(error)) exit run
         end do
         call take_snapshot(ea, s_file)
         call advance(ea, cfg, t, N_AFTER, ok)
         call check(error, ok, "engine A after the checkpoint")
         if (allocated(error)) exit run
         call take_snapshot(ea, s_end)
      end block run
      call finish_engine(ea)
   end subroutine straight_run

   subroutine resumed_run(error, n_before, drop_tag, s_file, s_end)
      !! The same steps from the checkpoint written without `drop_tag`.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: n_before
      character(len=*), intent(in) :: drop_tag
      type(snapshot_t), intent(inout) :: s_file, s_end
      type(ocean_engine_t), target :: eb
      type(config_t) :: cfg
      real(wp) :: t
      integer :: step
      logical :: ok

      call make_engine(eb, cfg, restart_nml(), ok, restart_file=checkpoint_name(drop_tag), t0=t, step0=step)
      call check(error, ok, "engine B (warm restart) setup")
      if (allocated(error)) return
      run: block
         call check(error, step == n_before .and. eb%warm_restart, "warm restart at the written step")
         if (allocated(error)) exit run
         call take_snapshot(eb, s_file)
         call advance(eb, cfg, t, N_AFTER, ok)
         call check(error, ok, "engine B after the restart")
         if (allocated(error)) exit run
         call take_snapshot(eb, s_end)
         call check_shelf_empty(error, eb, "after the resumed steps")
      end block run
      call finish_engine(eb)
   end subroutine resumed_run

   subroutine test_restart(error)
      !! From the end of a window (4 steps: the next step spends the carried melt) and from its middle (5).
      type(error_type), allocatable, intent(out) :: error
      type(snapshot_t), allocatable :: sa0, sa, sb0, sb
      character(len=:), allocatable :: msg
      integer :: n_before

      allocate (sa0, sa, sb0, sb)
      do n_before = 2*RATIO, 2*RATIO + 1
         call straight_run(error, n_before, [" "], sa0, sa)
         if (.not. allocated(error)) call resumed_run(error, n_before, "", sb0, sb)
         call remove_checkpoint("")
         if (allocated(error)) return
         call differing(sa0, sb0, msg)
         call check(error, len(msg) == 0, "at the resume point: fields differ:"//msg)
         if (allocated(error)) return
         call differing(sa, sb, msg)
         call check(error, len(msg) == 0, "after the resumed steps: fields differ:"//msg)
         if (allocated(error)) return
      end do
   end subroutine test_restart

   subroutine test_restart_needs_shelf(error)
      !! Non-vacuity of `restart_round_trip`: without any one of the melt's fields in the checkpoint the resumed
      !! ocean ends elsewhere. The checkpoint is at the end of a window: in the middle of one, the melt solve
      !! refills all but `shelf_stress` before anything reads them.
      type(error_type), allocatable, intent(out) :: error
      character(len=13), parameter :: TAGS(6) = [character(len=13) :: "cavity_melt", "cavity_active", "cavity_s_far", &
                                                 "cavity_t_b", "cavity_ustar", "shelf_stress"]
      type(snapshot_t), allocatable :: sa0, sa, sb0, sb
      character(len=:), allocatable :: msg
      integer :: k

      allocate (sa0, sa, sb0, sb)
      run: block
         call straight_run(error, 2*RATIO, TAGS, sa0, sa)
         if (allocated(error)) exit run
         do k = 1, size(TAGS)
            call resumed_run(error, 2*RATIO, TAGS(k), sb0, sb)
            if (allocated(error)) exit run
            call differing(sa, sb, msg)
            write (*, '(a)') "  restart without "//trim(TAGS(k))//": fields that differ:"//msg
            call check(error, index(msg, " ml_") > 0, &
                       "a restart without "//trim(TAGS(k))//" must not reproduce the ocean")
            if (allocated(error)) exit run
         end do
      end block run
      do k = 1, size(TAGS)
         call remove_checkpoint(TAGS(k))
      end do
   end subroutine test_restart_needs_shelf

   subroutine test_restart_ice_refused(error)
      !! One shelf cell of the checkpoint holds ice, as in a file written without this shelf: `engine_setup`
      !! stops. The same checkpoint without that cell resumes (`restart_round_trip`).
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      real(wp) :: t
      integer :: step, ierr, stat, ic, jc
      logical :: ok

      call make_engine(ea, cfg_a, restart_nml(), ok)
      call check(error, ok, "engine A setup")
      if (allocated(error)) return
      ic = ea%grid%nghost + 3
      jc = ea%grid%nghost + 3
      call check(error, ea%state%metrics%cover_frac(ic, jc) > 0.5_wp, "the chosen cell is under the shelf")
      if (.not. allocated(error)) then
         ea%state%ice%part_size(ic, jc, 0) = 0.5_wp
         ea%state%ice%part_size(ic, jc, 1) = 0.5_wp
         ea%state%ice%m_ice(ic, jc, 1) = 50.0_wp
         !$acc update device(ea%state%ice%part_size, ea%state%ice%m_ice)
         call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, checkpoint_name(""), 0.0_wp, 0, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "checkpoint written")
      end if
      call finish_engine(ea)
      if (.not. allocated(error)) then
         call make_engine(eb, cfg_b, restart_nml(), ok, restart_file=checkpoint_name(""), t0=t, step0=step, setup_status=stat)
         call check(error,.not. ok .and. stat == OCEAN_STATUS_ERR_SETUP, "sea ice under the shelf is refused at setup")
         if (ok) then
            call finish_engine(eb)
         else
            call engine_teardown(eb)
         end if
      end if
      call remove_checkpoint("")
   end subroutine test_restart_ice_refused

end module test_sis2_cavity
