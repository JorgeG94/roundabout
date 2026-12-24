!! Tests for the slab atmosphere (`rdb_atm_slab`, `[ocean.atm_slab]`).
!!
!! Kernel tests drive `atm_slab_init` / `configure` / `publish` / `advance` on a hand-built `atm_state_t`
!! with surface fluxes written by the test. Engine tests run the production step (`engine_step`,
!! `engine_step_ice`, `engine_step_finalize`) on a small basin under a synthetic atmosphere.
!!   off_is_inert: nothing allocated, `atm` untouched, no restart tag.
!!   prescribed_limit: `relax_time = 0` keeps every bit of `tas`/`huss` whatever the fluxes are.
!!   prescribed_limit_engine: the same through the engine, every restart field against a run without it.
!!   column_response: air relaxes to the sea temperature over `h/(C_H U)`, first order in dt.
!!   relaxation_exact: no flux: `T_r + (T - T_r) exp(-t/tau)` whatever the step.
!!   heat_water_budget: `rho cp h dT` = heat received + relaxation heating, water likewise.
!!   inactive_cells: land and shelf-covered cells hold the reference.
!!   gather_ice_engine: `H`, `E` = minus (ocean + CICE) fluxes, cell by cell.
!!   diagnostics: `aslab_*` register only when named, and copy the slab fields.
!!   refusals: each `[ocean.atm_slab]` reason in `validate_config`.
module test_ocean_atm_slab
   use, intrinsic :: iso_fortran_env, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_atm_slab, only: atm_slab_t, atm_slab_init, atm_slab_configure, atm_slab_publish, atm_slab_advance
   use rdb_atm_state, only: atm_state_t
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_bulk_flux, only: BULK_CP_AIR, BULK_GAS_CONST_AIR, BULK_TVQ_AIR
   use rdb_ocean_diag, only: parse_diag_spec
   use rdb_ocean_diag_fills, only: register_default_diags
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_restart, only: restart_registry_t
   use rdb_ocean_state, only: ocean_state_build_restart_registry
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use test_cice_synth_atm, only: write_synth_atm, remove_synth_atm
   implicit none
   private

   public :: collect_ocean_atm_slab_tests

   integer, parameter :: NG = 3, NXP = 6, NYP = 5
   real(wp), parameter :: PSL = 101000.0_wp
   real(wp), parameter :: DT_ENG = 600.0_wp
   character(len=*), parameter :: NL = new_line("a")
   character(len=*), parameter :: ATM_NC = "atm_slab_synth.nc", ATM_TXT = "atm_slab_synth.txt"
   logical :: comm_inited = .false.

   type :: bed_t
      !! Everything one kernel test needs.
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(atm_state_t) :: atm
      type(ocean_surface_flux_t) :: sf
      type(atm_slab_t) :: slab
      type(config_t) :: cfg
   end type bed_t

   type :: fields_t
      !! Copies of every restart-registry field of an engine.
      integer :: n = 0
      character(len=32) :: tag(200) = ""
      type(field_t), allocatable :: f(:)
   end type fields_t

   type :: field_t
      real(wp), allocatable :: a(:, :, :)
   end type field_t

contains

   subroutine collect_ocean_atm_slab_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("atm_slab_off_is_inert", test_off_is_inert), &
                  new_unittest("atm_slab_prescribed_limit", test_prescribed_limit), &
                  new_unittest("atm_slab_prescribed_limit_engine", test_prescribed_limit_engine), &
                  new_unittest("atm_slab_column_response", test_column_response), &
                  new_unittest("atm_slab_relaxation_exact", test_relaxation_exact), &
                  new_unittest("atm_slab_heat_water_budget", test_heat_water_budget), &
                  new_unittest("atm_slab_inactive_cells", test_inactive_cells), &
                  new_unittest("atm_slab_gather_ice_engine", test_gather_ice_engine), &
                  new_unittest("atm_slab_diagnostics", test_diagnostics), &
                  new_unittest("atm_slab_refusals", test_refusals) &
                  ]
   end subroutine collect_ocean_atm_slab_tests

   ! =================================================================
   ! Kernel bed
   ! =================================================================

   subroutine make_bed(b, relax_time, height, land_i, shelf_i)
      !! A configured slab, its atmosphere (290 K, 8 g/kg) and flux slot, all mapped.
      type(bed_t), intent(inout) :: b
      real(wp), intent(in) :: relax_time, height
      integer, intent(in), optional :: land_i, shelf_i
         !! Physical column that is land / under an ice shelf.
      real(wp), allocatable :: wet(:, :)
      integer :: nx, ny

      call b%grid%init(NXP, NYP, NG, 1.0e4_wp, 1.0e4_wp)
      nx = b%grid%nx_total
      ny = b%grid%ny_total
      allocate (wet(nx, ny), source=1.0_wp)
      if (present(land_i)) wet(NG + land_i, :) = 0.0_wp
      call make_cartesian_metrics(b%metrics, b%grid, wet_mask=wet)
      allocate (b%atm%tas(nx, ny), source=0.0_wp)
      allocate (b%atm%huss(nx, ny), source=0.0_wp)
      allocate (b%atm%psl(nx, ny), source=0.0_wp)
      b%atm%psl(NG + 1:NG + NXP, NG + 1:NG + NYP) = PSL
      call set_file(b, 290.0_wp, 8.0e-3_wp)
      call b%sf%init(b%grid)
      call b%sf%set_components(b%grid, .true.)

      b%cfg%ocean%atm_slab%enable = .true.
      b%cfg%ocean%atm_slab%relax_time = relax_time
      b%cfg%ocean%atm_slab%height = height
      call atm_slab_init(b%cfg, b%grid, b%slab)
      if (present(shelf_i)) then
         ! Host fields only: `atm_slab_configure` reads them once.
         if (allocated(b%metrics%cover_frac)) deallocate (b%metrics%cover_frac)
         allocate (b%metrics%cover_frac(nx, ny), source=0.0_wp)
         b%metrics%cover_frac(NG + shelf_i, :) = 1.0_wp
         b%metrics%use_cavity = .true.
      end if
      call atm_slab_configure(b%grid, b%metrics, b%slab)
      !$acc enter data copyin(b)
      !$acc enter data copyin(b%atm%tas, b%atm%huss, b%atm%psl)
      call b%sf%enter_data()
      call b%slab%enter_data()
   end subroutine make_bed

   subroutine free_bed(b)
      type(bed_t), intent(inout) :: b
      call b%slab%destroy()
      call b%sf%exit_data()
      call b%sf%destroy()
      !$acc exit data delete(b%atm%tas, b%atm%huss, b%atm%psl)
      !$acc exit data delete(b)
      deallocate (b%atm%tas, b%atm%huss, b%atm%psl)
      b%metrics%use_cavity = .false.
      call destroy_cartesian_metrics(b%metrics)
   end subroutine free_bed

   subroutine set_file(b, t0, q0)
      !! What `atm_state_update` leaves: physical cells filled (with a small cell-dependent part), ghosts 0.
      type(bed_t), intent(inout) :: b
      real(wp), intent(in) :: t0, q0
      integer :: i, j
      do j = 1, NYP
         do i = 1, NXP
            b%atm%tas(NG + i, NG + j) = t0 + 0.1_wp*real(i, wp) - 0.03_wp*real(j, wp)
            b%atm%huss(NG + i, NG + j) = q0*(1.0_wp + 0.01_wp*real(i*j, wp))
         end do
      end do
   end subroutine set_file

   pure function rho_of(t, q) result(rho)
      real(wp), intent(in) :: t, q
      real(wp) :: rho
      rho = PSL/(BULK_GAS_CONST_AIR*t*(1.0_wp + BULK_TVQ_AIR*q))
   end function rho_of

   pure logical function same_bits(a, b)
      real(wp), intent(in) :: a(:, :), b(:, :)
      same_bits = all(transfer(a, [0_int64]) == transfer(b, [0_int64]))
   end function same_bits

   ! =================================================================
   ! Kernel tests
   ! =================================================================

   subroutine test_off_is_inert(error)
      type(error_type), allocatable, intent(out) :: error
      type(bed_t) :: b
      type(ocean_engine_t), target :: eng
      type(config_t) :: cfg
      type(atm_slab_t) :: off
      type(fields_t) :: f
      real(wp), allocatable :: t0(:, :), q0(:, :)
      logical :: ok

      checks: block
         call make_bed(b, 100.0_wp, 500.0_wp)
         b%cfg%ocean%atm_slab%enable = .false.
         call atm_slab_init(b%cfg, b%grid, off)
         call atm_slab_configure(b%grid, b%metrics, off)
         t0 = b%atm%tas
         q0 = b%atm%huss
         call atm_slab_publish(b%grid, b%atm, off)
         call atm_slab_advance(b%grid, b%atm, b%sf, 600.0_wp, off)
         !$acc update self(b%atm%tas, b%atm%huss)
         call check(error,.not. allocated(off%temp) .and. off%bytes() == 0_int64, &
                    "a slab that is off must allocate nothing")
         if (allocated(error)) exit checks
         call check(error, same_bits(b%atm%tas, t0) .and. same_bits(b%atm%huss, q0), &
                    "a slab that is off must leave tas/huss alone")
         if (allocated(error)) exit checks

         call write_synth_atm("mixed", ATM_NC, ATM_TXT)
         call run_engine(eng, cfg, basin_nml(""), 2, ok, f)
         call check(error, ok, "the engine without the slab failed")
         if (allocated(error)) exit checks
         call check(error, count(index(f%tag(1:f%n), "atm_slab") == 1) == 0, &
                    "a run without the slab must register no slab tag")
         if (allocated(error)) exit checks
         call check(error,.not. allocated(eng%state%atm_slab%temp), "the engine allocated a slab that is off")
         call drop_engine(eng)
      end block checks
      call remove_synth_atm(ATM_NC, ATM_TXT)
      call free_bed(b)
   end subroutine test_off_is_inert

   subroutine test_prescribed_limit(error)
      !! Strong fluxes and a file atmosphere that changes every step.
      type(error_type), allocatable, intent(out) :: error
      type(bed_t) :: b
      real(wp), allocatable :: t0(:, :), q0(:, :)
      integer :: n

      checks: block
         call make_bed(b, 0.0_wp, 50.0_wp)
         b%sf%q_sens = -300.0_wp
         b%sf%evap = -2.0e-4_wp
         !$acc update device(b%sf%q_sens, b%sf%evap)
         do n = 1, 5
            call set_file(b, 280.0_wp + 1.7_wp*real(n, wp), 5.0e-3_wp + 3.0e-4_wp*real(n, wp))
            !$acc update device(b%atm%tas, b%atm%huss)
            t0 = b%atm%tas
            q0 = b%atm%huss
            call atm_slab_publish(b%grid, b%atm, b%slab)
            !$acc update self(b%atm%tas, b%atm%huss)
            call check(error, same_bits(b%atm%tas, t0) .and. same_bits(b%atm%huss, q0), &
                       "relax_time = 0 must keep the bits of the file tas/huss")
            if (allocated(error)) exit checks
            call atm_slab_advance(b%grid, b%atm, b%sf, 3600.0_wp, b%slab)
         end do
      end block checks
      call free_bed(b)
   end subroutine test_prescribed_limit

   subroutine test_column_response(error)
      !! `H = rho cp C_H U (T_s - T)` with constant `C_H U`: the scheme gives `(1 - C_H U dt/h)^n`, which
      !! converges to `exp(-t C_H U/h)` at first order. The relaxation is made negligible, not off.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: CHU = 1.2e-3_wp*10.0_wp, H = 500.0_wp, TS = 300.0_wp, T_END = 43200.0_wp
      real(wp), parameter :: LONG = 1.0e30_wp
      type(bed_t) :: b
      real(wp) :: err(2), dt, t_num, t_start, exact
      integer :: n, l, nstep, ic, jc

      ic = NG + 2
      jc = NG + 3
      checks: block
         do l = 1, 2
            nstep = 24*l
            dt = T_END/real(nstep, wp)
            call make_bed(b, LONG, H)
            t_start = b%atm%tas(ic, jc)
            do n = 1, nstep
               call atm_slab_publish(b%grid, b%atm, b%slab)
               !$acc update self(b%atm%tas, b%atm%huss)
               call bulk_like(b, TS, CHU)
               call atm_slab_advance(b%grid, b%atm, b%sf, dt, b%slab)
               call set_file(b, 290.0_wp, 8.0e-3_wp)
               !$acc update device(b%atm%tas, b%atm%huss)
            end do
            !$acc update self(b%slab%temp)
            t_num = b%slab%temp(ic, jc)
            call check(error, abs(t_num - (TS + (t_start - TS)*(1.0_wp - CHU*dt/H)**nstep)) < 1.0e-10_wp, &
                       "the slab must follow the discrete decay (1 - C_H U dt/h)^n")
            if (allocated(error)) exit checks
            exact = TS + (t_start - TS)*exp(-T_END*CHU/H)
            err(l) = abs(t_num - exact)
            if (l < 2) call free_bed(b)
         end do
         call check(error, err(2) < 0.05_wp .and. err(1)/err(2) > 1.9_wp .and. err(1)/err(2) < 2.1_wp, &
                    "the response must converge to exp(-t C_H U/h) at first order")
      end block checks
      call free_bed(b)
   end subroutine test_column_response

   subroutine bulk_like(b, ts, chu)
      !! The ocean-side sensible flux of a constant transfer velocity, no evaporation.
      type(bed_t), intent(inout) :: b
      real(wp), intent(in) :: ts, chu
      integer :: i, j
      do j = NG + 1, NG + NYP
         do i = NG + 1, NG + NXP
            b%sf%q_sens(i, j) = -rho_of(b%atm%tas(i, j), b%atm%huss(i, j))*BULK_CP_AIR*chu*(ts - b%atm%tas(i, j))
            b%sf%evap(i, j) = 0.0_wp
         end do
      end do
      !$acc update device(b%sf%q_sens, b%sf%evap)
   end subroutine bulk_like

   subroutine test_relaxation_exact(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: TAU = 7200.0_wp, DT = 5000.0_wp
      type(bed_t) :: b
      real(wp) :: t0, q0, t_ref, q_ref, fac
      integer :: n, ic, jc

      ic = NG + 4
      jc = NG + 2
      checks: block
         call make_bed(b, TAU, 500.0_wp)
         t0 = b%atm%tas(ic, jc)
         q0 = b%atm%huss(ic, jc)
         call atm_slab_publish(b%grid, b%atm, b%slab)
         do n = 1, 3
            call set_file(b, 280.0_wp, 4.0e-3_wp)
            !$acc update device(b%atm%tas, b%atm%huss)
            t_ref = b%atm%tas(ic, jc)
            q_ref = b%atm%huss(ic, jc)
            call atm_slab_publish(b%grid, b%atm, b%slab)
            call atm_slab_advance(b%grid, b%atm, b%sf, DT, b%slab)
         end do
         !$acc update self(b%slab%temp, b%slab%humi)
         fac = exp(-3.0_wp*DT/TAU)
         call check(error, abs(b%slab%temp(ic, jc) - (t_ref + (t0 - t_ref)*fac)) < 1.0e-11_wp, &
                    "temperature relaxation must be exact in time")
         if (allocated(error)) exit checks
         call check(error, abs(b%slab%humi(ic, jc) - (q_ref + (q0 - q_ref)*fac)) < 1.0e-16_wp, &
                    "humidity relaxation must be exact in time")
      end block checks
      call free_bed(b)
   end subroutine test_relaxation_exact

   subroutine test_heat_water_budget(error)
      !! One step with cell-dependent fluxes and relaxation on: the heat the slab gained is the heat it was
      !! handed plus the relaxation heating it reports; with the relaxation negligible, the water it gained
      !! is `E dt`. Bound: round-off of a 290 K temperature times `rho cp h`.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: H = 400.0_wp, DT = 1800.0_wp
      type(bed_t) :: b
      real(wp) :: gain, given, water, vapour, t0, q0, rho
      integer :: i, j, l

      checks: block
         do l = 1, 2
            call make_bed(b, merge(3600.0_wp, 1.0e30_wp, l == 1), H)
            call atm_slab_publish(b%grid, b%atm, b%slab)
            call set_file(b, 285.0_wp, 6.0e-3_wp)
            !$acc update device(b%atm%tas, b%atm%huss)
            do j = NG + 1, NG + NYP
               do i = NG + 1, NG + NXP
                  b%sf%q_sens(i, j) = 40.0_wp*real(i - j, wp)
                  b%sf%evap(i, j) = -1.0e-5_wp*real(i, wp)
               end do
            end do
            !$acc update device(b%sf%q_sens, b%sf%evap)
            call atm_slab_publish(b%grid, b%atm, b%slab)
            !$acc update self(b%atm%tas, b%atm%huss)
            call atm_slab_advance(b%grid, b%atm, b%sf, DT, b%slab)
            !$acc update self(b%slab%temp, b%slab%humi, b%slab%relax_heat, b%slab%shf)
            gain = 0.0_wp
            given = 0.0_wp
            water = 0.0_wp
            vapour = 0.0_wp
            do j = NG + 1, NG + NYP
               do i = NG + 1, NG + NXP
                  t0 = b%atm%tas(i, j)
                  q0 = b%atm%huss(i, j)
                  rho = rho_of(t0, q0)
                  gain = gain + rho*BULK_CP_AIR*H*(b%slab%temp(i, j) - t0)
                  given = given + DT*(-b%sf%q_sens(i, j) + b%slab%relax_heat(i, j))
                  water = water + rho*H*(b%slab%humi(i, j) - q0)
                  vapour = vapour - DT*b%sf%evap(i, j)
               end do
            end do
            call check(error, abs(gain - given) < 30.0_wp*300.0_wp*epsilon(1.0_wp)*BULK_CP_AIR*1.3_wp*H*4.0_wp, &
                       "heat gained must equal heat received plus relaxation heating")
            if (allocated(error)) exit checks
            if (l == 2) then
               call check(error, abs(water - vapour) < 1.0e-12_wp*vapour, "water gained must equal the vapour received")
               if (allocated(error)) exit checks
            end if
            if (l < 2) call free_bed(b)
         end do
      end block checks
      call free_bed(b)
   end subroutine test_heat_water_budget

   subroutine test_inactive_cells(error)
      type(error_type), allocatable, intent(out) :: error
      type(bed_t) :: b
      real(wp), allocatable :: t_file(:, :)
      integer :: j

      checks: block
         call make_bed(b, 1.0e5_wp, 100.0_wp, land_i=2, shelf_i=4)
         b%sf%q_sens = -200.0_wp
         !$acc update device(b%sf%q_sens)
         call atm_slab_publish(b%grid, b%atm, b%slab)
         call atm_slab_advance(b%grid, b%atm, b%sf, 1800.0_wp, b%slab)
         call set_file(b, 281.0_wp, 5.0e-3_wp)
         !$acc update device(b%atm%tas, b%atm%huss)
         t_file = b%atm%tas
         call atm_slab_publish(b%grid, b%atm, b%slab)
         !$acc update self(b%atm%tas)
         do j = NG + 1, NG + NYP
            call check(error, b%atm%tas(NG + 2, j) == t_file(NG + 2, j), "land must hold the file temperature")
            if (allocated(error)) exit checks
            call check(error, b%atm%tas(NG + 4, j) == t_file(NG + 4, j), &
                       "a shelf-covered cell must hold the file temperature")
            if (allocated(error)) exit checks
            call check(error, b%atm%tas(NG + 3, j) > t_file(NG + 3, j) + 1.0_wp, &
                       "an open cell must carry the slab temperature")
            if (allocated(error)) exit checks
         end do
      end block checks
      call free_bed(b)
   end subroutine test_inactive_cells

   ! =================================================================
   ! Engine tests
   ! =================================================================

   function basin_nml(extra) result(nml)
      !! 12 x 10 spherical basin under the synthetic atmosphere, every step a thermo step.
      character(len=*), intent(in) :: extra
      character(len=:), allocatable :: nml
      character(len=4), parameter :: FLD(9) = ["tas ", "huss", "uas ", "vas ", "psl ", "rlds", "rsds", "prra", "prsn"]
      integer :: k

      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[time]"//NL//"t_end = 86400.0"//NL//"dt_fixed = 600.0"//NL//'start_date = "2000-01-01"'//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 3"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[tracer]"//NL//"initial_temperature = -1.0"//NL//"initial_salinity = 34.0"//NL// &
            "T_init_surface = -1.0"//NL//"T_init_bottom = -1.0"//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL// &
            "[grid]"//NL//"nx = 12"//NL//"ny = 10"//NL//"nghost = 3"//NL//"dx = 0.25"//NL//"dy = 0.25"//NL// &
            "[ocean.grid]"//NL//'grid_config = "spherical"'//NL//"lon_west = 20.0"//NL//"lat_south = 70.0"//NL// &
            "rad_earth = 6.371e6"//NL//'coriolis_scheme = "planetary"'//NL// &
            "[physics]"//NL//"wind_stress_x = 0.0"//NL//"wind_stress_y = 0.0"//NL// &
            "[vcoord]"//NL//'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = 100.0"//NL// &
            "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL//"enable_components = true"//NL//'freshwater = "virtual"'//NL// &
            "[ocean.bulk_flux]"//NL//"enable = true"//NL// &
            "[ocean.bc]"//NL//'west = "wall"'//NL//'east = "wall"'//NL//'south = "wall"'//NL//'north = "wall"'//NL// &
            "[output]"//NL//"output_to_file = false"//NL// &
            "[ocean.atm_forcing]"//NL//"enable = true"//NL//'sw_interp = "linear"'//NL// &
            'fluxes_regrid = "bilinear"'//NL//"wind_relative = false"//NL
      do k = 1, 9
         nml = nml//"filelist_"//trim(FLD(k))//' = "'//ATM_TXT//'"'//NL
      end do
      nml = nml//extra
   end function basin_nml

   function slab_nml(relax) result(nml)
      character(len=*), intent(in) :: relax
      character(len=:), allocatable :: nml
      nml = "[ocean.atm_slab]"//NL//"enable = true"//NL//"height = 200.0"//NL//"relax_time = "//relax//NL
   end function slab_nml

   function cice_nml() result(nml)
      character(len=:), allocatable :: nml
      nml = "[ocean.ice]"//NL//"enable = true"//NL//'scheme = "cice"'//NL//"ncat = 5"//NL//"nilyr = 4"//NL// &
            "hfreeze = 10.0"//NL//"dynamics = true"//NL//"transport = true"//NL// &
            "[ocean.ice_thermo]"//NL//"update_ocn_f = true"//NL// &
            "[ocean.ice_dyn]"//NL//'advection = "upwind"'//NL//"ndte = 40"//NL// &
            "[ocean.ice_ic]"//NL//'conc_config = "uniform"'//NL//"h_ice = 1.0"//NL//"conc = 0.6"//NL// &
            "h_snow = 0.1"//NL//"t_ice = -8.0"//NL
   end function cice_nml

   subroutine run_engine(engine, cfg, nml, nsteps, ok, f)
      !! Set up, map and step an engine; optionally copy its restart fields to the host.
      type(ocean_engine_t), intent(inout), target :: engine
      type(config_t), intent(inout) :: cfg
      character(len=*), intent(in) :: nml
      integer, intent(in) :: nsteps
      logical, intent(out) :: ok
      type(fields_t), intent(inout), optional :: f
      real(wp) :: t
      integer :: n, ierr

      ok = .false.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(engine, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      t = 0.0_wp
      do n = 1, nsteps
         call engine_step(engine, DT_ENG, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(engine, cfg, DT_ENG, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(engine, DT_ENG, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + DT_ENG
      end do
      if (present(f)) call copy_fields(engine, f)
      ok = .true.
   end subroutine run_engine

   subroutine drop_engine(engine)
      type(ocean_engine_t), intent(inout), target :: engine
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine drop_engine

   subroutine copy_fields(engine, f)
      !! Every restart-registry field, device to host first.
      type(ocean_engine_t), intent(inout), target :: engine
      type(fields_t), intent(inout) :: f
      type(restart_registry_t) :: reg
      integer :: e

      call ocean_state_build_restart_registry(engine%state, engine%grid, reg)
      allocate (f%f(reg%n))
      f%n = reg%n
      do e = 1, reg%n
         associate (en => reg%entries(e))
            f%tag(e) = en%tag
            if (en%device_mapped .and. en%rank == 2) then
               !$acc update self(en%p2)
            else if (en%device_mapped .and. en%rank == 3) then
               !$acc update self(en%p3)
            end if
            select case (en%rank)
            case (0)
               f%f(e)%a = reshape([en%p0], [1, 1, 1])
            case (2)
               f%f(e)%a = reshape(en%p2, [size(en%p2, 1), size(en%p2, 2), 1])
            case default
               f%f(e)%a = en%p3
            end select
         end associate
      end do
   end subroutine copy_fields

   subroutine count_differences(a, b, nshared, ndiff, first)
      !! Fields both runs register, and how many differ in any bit.
      type(fields_t), intent(in) :: a, b
      integer, intent(out) :: nshared, ndiff
      character(len=32), intent(out) :: first
      integer :: i, j

      nshared = 0
      ndiff = 0
      first = ""
      do i = 1, a%n
         do j = 1, b%n
            if (a%tag(i) /= b%tag(j)) cycle
            nshared = nshared + 1
            if (.not. all(transfer(a%f(i)%a, [0_int64]) == transfer(b%f(j)%a, [0_int64]))) then
               ndiff = ndiff + 1
               if (ndiff == 1) first = a%tag(i)
            end if
         end do
      end do
   end subroutine count_differences

   subroutine test_prescribed_limit_engine(error)
      !! Ocean and CICE-port ice: with `relax_time = 0` every carried field equals the run without the slab,
      !! bit for bit; with a 6 h relaxation the ocean temperature differs (the slab really is coupled).
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e1, e2, e3
      type(config_t) :: c1, c2, c3
      type(fields_t) :: f1, f2, f3
      character(len=32) :: first
      integer :: nshared, ndiff
      logical :: ok

      checks: block
         call write_synth_atm("mixed", ATM_NC, ATM_TXT)
         call run_engine(e1, c1, basin_nml(cice_nml()), 5, ok, f1)
         call check(error, ok, "the prescribed run failed")
         if (allocated(error)) exit checks
         call drop_engine(e1)
         call run_engine(e2, c2, basin_nml(cice_nml()//slab_nml("0.0")), 5, ok, f2)
         call check(error, ok, "the relax_time = 0 run failed")
         if (allocated(error)) exit checks
         call drop_engine(e2)
         call count_differences(f1, f2, nshared, ndiff, first)
         call check(error, nshared == f1%n .and. f2%n == f1%n + 3, "the slab must add its three restart tags only")
         if (allocated(error)) exit checks
         call check(error, ndiff == 0, "relax_time = 0 differs from the prescribed atmosphere, first in "//trim(first))
         if (allocated(error)) exit checks
         call run_engine(e3, c3, basin_nml(cice_nml()//slab_nml("21600.0")), 5, ok, f3)
         call check(error, ok, "the relax_time = 6 h run failed")
         if (allocated(error)) exit checks
         call drop_engine(e3)
         call count_differences(f1, f3, nshared, ndiff, first)
         call check(error, ndiff > 0, "a free slab must change the run")
      end block checks
      call remove_synth_atm(ATM_NC, ATM_TXT)
   end subroutine test_prescribed_limit_engine

   subroutine test_gather_ice_engine(error)
      !! After a step under 60 % ice the slab holds minus the sum of the ocean and ice fluxes of that step, and
      !! the ice part is not zero.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: eng
      type(config_t) :: cfg
      real(wp) :: want_h, want_e, big_h, big_e
      integer :: i, j, g
      logical :: ok

      checks: block
         call write_synth_atm("mixed", ATM_NC, ATM_TXT)
         call run_engine(eng, cfg, basin_nml(cice_nml()//slab_nml("21600.0")), 3, ok)
         call check(error, ok, "the coupled run failed")
         if (allocated(error)) exit checks
         !$acc update self(eng%state%atm_slab%shf, eng%state%atm_slab%evap)
         !$acc update self(eng%state%surface_flux%q_sens, eng%state%surface_flux%evap)
         !$acc update self(eng%state%icec%flux%fsens, eng%state%icec%flux%evap)
         g = eng%grid%nghost
         big_h = 0.0_wp
         big_e = 0.0_wp
         do j = g + 1, g + eng%grid%ny_phys
            do i = g + 1, g + eng%grid%nx_phys
               want_h = -eng%state%surface_flux%q_sens(i, j) - eng%state%icec%flux%fsens(i, j)
               want_e = -eng%state%surface_flux%evap(i, j) - eng%state%icec%flux%evap(i, j)
               big_h = max(big_h, abs(eng%state%icec%flux%fsens(i, j)))
               big_e = max(big_e, abs(eng%state%icec%flux%evap(i, j)))
               call check(error, eng%state%atm_slab%shf(i, j) == want_h, "H must be -(ocean + ice) sensible heat")
               if (allocated(error)) exit checks
               call check(error, eng%state%atm_slab%evap(i, j) == want_e, "E must be -(ocean + ice) vapour")
               if (allocated(error)) exit checks
            end do
         end do
         call check(error, big_h > 1.0_wp .and. big_e > 1.0e-8_wp, "the ice must exchange heat and vapour here")
         call drop_engine(eng)
      end block checks
      call remove_synth_atm(ATM_NC, ATM_TXT)
   end subroutine test_gather_ice_engine

   subroutine test_diagnostics(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: SPEC = "aslab_t,aslab_q,aslab_dt,aslab_dq,aslab_qrelax,aslab_shf,aslab_evap"
      type(ocean_engine_t), target :: eng
      type(config_t) :: cfg
      real(wp), allocatable :: buf(:, :, :), want(:, :)
      integer :: i, n0, seen, a, b, c, d
      logical :: ok

      checks: block
         call write_synth_atm("mixed", ATM_NC, ATM_TXT)
         call run_engine(eng, cfg, basin_nml(slab_nml("21600.0")), 3, ok)
         call check(error, ok, "the coupled run failed")
         if (allocated(error)) exit checks
         call register_default_diags(eng%state, dt_out=3600.0_wp)
         n0 = eng%state%diag%nvars
         do i = 1, n0
            call check(error, index(eng%state%diag%vars(i)%name, "aslab_") /= 1, "slab diagnostics must be opt-in")
            if (allocated(error)) exit checks
         end do
         call register_default_diags(eng%state, dt_out=3600.0_wp, specs=parse_diag_spec(SPEC))
         allocate (buf(eng%grid%nx_total, eng%grid%ny_total, 1), source=0.0_wp)
         a = eng%grid%nghost + 1
         b = eng%grid%nghost + eng%grid%nx_phys
         c = a
         d = eng%grid%nghost + eng%grid%ny_phys
         !$acc enter data copyin(buf)
         associate (sl => eng%state%atm_slab)
            !$acc update self(sl%temp, sl%humi, sl%temp_ref, sl%humi_ref, sl%relax_heat, sl%shf, sl%evap)
            seen = 0
            do i = n0 + 1, eng%state%diag%nvars
               select case (trim(eng%state%diag%vars(i)%name))
               case ("aslab_t")
                  want = sl%temp
               case ("aslab_q")
                  want = sl%humi
               case ("aslab_dt")
                  want = sl%temp - sl%temp_ref
               case ("aslab_dq")
                  want = sl%humi - sl%humi_ref
               case ("aslab_qrelax")
                  want = sl%relax_heat
               case ("aslab_shf")
                  want = sl%shf
               case ("aslab_evap")
                  want = sl%evap
               case default
                  cycle
               end select
               seen = seen + 1
               call eng%state%diag%vars(i)%fill(eng%state, buf)
               !$acc update self(buf)
               call check(error, same_bits(buf(a:b, c:d, 1), want(a:b, c:d)) .and. any(abs(want(a:b, c:d)) > 0.0_wp), &
                          "wrong values in "//trim(eng%state%diag%vars(i)%name))
               if (allocated(error)) exit checks
            end do
         end associate
         !$acc exit data delete(buf)
         call check(error, seen == 7, "seven slab diagnostics must register when named")
         if (allocated(error)) exit checks
         call drop_engine(eng)
      end block checks
      call remove_synth_atm(ATM_NC, ATM_TXT)
   end subroutine test_diagnostics

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error

      call expect(error, slab_nml("21600.0"), .true., "the slab under the prescribed atmosphere")
      if (allocated(error)) return
      call expect(error, slab_nml("21600.0")//cice_nml(), .true., "the slab with the CICE-port ice")
      if (allocated(error)) return
      call expect(error, slab_nml("21600.0")//"[ocean.ice]"//NL//"enable = true"//NL//'scheme = "sis2"'//NL, &
                  .false., "the slab with the SIS2 ice")
      if (allocated(error)) return
      call expect(error, slab_nml("-1.0"), .false., "a negative relax_time")
      if (allocated(error)) return
      call expect(error, "[ocean.atm_slab]"//NL//"enable = true"//NL//"height = 0.0"//NL, .false., "a zero height")
      if (allocated(error)) return
      call expect_no_atm(error)
   end subroutine test_refusals

   subroutine expect(error, extra, accepted, what)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: extra, what
      logical, intent(in) :: accepted
      type(config_t) :: cfg
      integer :: ierr

      call read_config_from_toml_string(basin_nml(extra), cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (accepted) then
         call check(error, ierr == OCEAN_STATUS_OK, what//" must be accepted")
      else
         call check(error, ierr /= OCEAN_STATUS_OK, what//" must be refused")
      end if
   end subroutine expect

   subroutine expect_no_atm(error)
      !! The same accepted input with the atmosphere and the bulk fluxes switched off.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      call read_config_from_toml_string(basin_nml(""), cfg, ierr=ierr)
      cfg%ocean%atm_forcing%enable = .false.
      cfg%ocean%bulk_flux%enable = .false.
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the base case without an atmosphere must be accepted")
      if (allocated(error)) return
      cfg%ocean%atm_slab%enable = .true.
      call validate_config(cfg, ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "the slab without the prescribed atmosphere must be refused")
   end subroutine expect_no_atm

end module test_ocean_atm_slab
