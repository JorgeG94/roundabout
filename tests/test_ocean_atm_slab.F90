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
!!   fetch_response: steady air blown over a warm sea, `T_s - (T_s - T_0) exp(-x C_H/h)`, converging.
!!   advection_order: a sine carried once round a periodic box, second order in the mean error.
!!   advection_bounds: a sharp front under a strong, divergent wind makes no new extremum.
!!   advection_constant: a constant field keeps its bits under a divergent wind.
!!   advection_budget: in a periodic box advection moves heat and water only; fluxes still close.
!!   wind_across_the_fold: the face wind on the fold line is the mean of both sides, the mirror cell reversed.
!!   wind_verdict: a wind above `wind_max`, or not finite, returns an error and leaves the slab alone.
!!   condensation: no humidity above saturation, `cp dT = L_v dq`, and dry air untouched to the bit.
!!   inactive_cells: land and shelf-covered cells hold the reference.
!!   gather_ice_engine: `H`, `E` = minus (ocean + CICE) fluxes, cell by cell.
!!   diagnostics: `aslab_*` register only when named, and copy the slab fields.
!!   refusals: each `[ocean.atm_slab]` reason in `validate_config`.
module test_ocean_atm_slab
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use, intrinsic :: iso_fortran_env, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_atm_slab, only: atm_slab_t, atm_slab_init, atm_slab_configure, atm_slab_publish, atm_slab_advance
   use rdb_atm_state, only: atm_state_t
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_constants, only: wp
   use rdb_decomp, only: decomp_t, decomp_init
   use rdb_grid, only: hgrid_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_bulk_flux, only: BULK_CP_AIR, BULK_GAS_CONST_AIR, BULK_TVQ_AIR
   use rdb_ocean_diag, only: parse_diag_spec
   use rdb_ocean_diag_fills, only: register_default_diags
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_halo, only: ocean_halo_init, ocean_halo_destroy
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
      type(ocean_bc_state_t) :: bc
      type(atm_state_t) :: atm
      type(ocean_surface_flux_t) :: sf
      type(atm_slab_t) :: slab
      type(config_t) :: cfg
   end type bed_t

   type :: field_t
      real(wp), allocatable :: a(:, :, :)
   end type field_t

   type :: fields_t
      !! Copies of every restart-registry field of an engine.
      integer :: n = 0
      character(len=32) :: tag(200) = ""
      type(field_t), allocatable :: f(:)
   end type fields_t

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
                  new_unittest("atm_slab_fetch_response", test_fetch_response), &
                  new_unittest("atm_slab_advection_order", test_advection_order), &
                  new_unittest("atm_slab_advection_bounds", test_advection_bounds), &
                  new_unittest("atm_slab_advection_constant", test_advection_constant), &
                  new_unittest("atm_slab_advection_budget", test_advection_budget), &
                  new_unittest("atm_slab_wind_across_the_fold", test_wind_fold), &
                  new_unittest("atm_slab_wind_verdict", test_wind_verdict), &
                  new_unittest("atm_slab_condensation", test_condensation), &
                  new_unittest("atm_slab_inactive_cells", test_inactive_cells), &
                  new_unittest("atm_slab_gather_ice_engine", test_gather_ice_engine), &
                  new_unittest("atm_slab_diagnostics", test_diagnostics), &
                  new_unittest("atm_slab_refusals", test_refusals) &
                  ]
   end subroutine collect_ocean_atm_slab_tests

   ! =================================================================
   ! Kernel bed
   ! =================================================================

   subroutine make_bed(b, relax_time, height, land_i, shelf_i, dims, dx, dt, periodic, fold, condense)
      !! A configured slab, its atmosphere (290 K, 8 g/kg, no wind) and flux slot, all mapped. With `dims` the
      !! slab is advected.
      type(bed_t), intent(inout) :: b
      real(wp), intent(in) :: relax_time, height
      integer, intent(in), optional :: land_i, shelf_i
         !! Physical column that is land / under an ice shelf.
      integer, intent(in), optional :: dims(2)
         !! Physical cells in x and y (default `NXP`, `NYP`).
      real(wp), intent(in), optional :: dx, dt
         !! Cell size (m) and outer step (s).
      logical, intent(in), optional :: periodic
         !! Both directions; default walls.
      logical, intent(in), optional :: fold
         !! Periodic in x with the tripolar fold in the north.
      logical, intent(in), optional :: condense
         !! Default off.
      real(wp), allocatable :: wet(:, :)
      type(decomp_t) :: decomp
      real(wp) :: cell
      integer :: nx, ny, np(2)
      logical :: per

      np = [NXP, NYP]
      if (present(dims)) np = dims
      cell = 1.0e4_wp
      if (present(dx)) cell = dx
      per = .false.
      if (present(periodic)) per = periodic
      call ensure_comm()
      call decomp_init(decomp, np(1), np(2), 1, 1, 0)
      b%bc%north_fold = .false.
      if (present(fold)) b%bc%north_fold = fold
      call ocean_halo_init(decomp, NG, per .or. b%bc%north_fold, per)
      call b%grid%init(np(1), np(2), NG, cell, cell)
      nx = b%grid%nx_total
      ny = b%grid%ny_total
      allocate (wet(nx, ny), source=1.0_wp)
      if (present(land_i)) wet(NG + land_i, :) = 0.0_wp
      call make_cartesian_metrics(b%metrics, b%grid, wet_mask=wet)
      allocate (b%atm%tas(nx, ny), source=0.0_wp)
      allocate (b%atm%huss(nx, ny), source=0.0_wp)
      allocate (b%atm%psl(nx, ny), source=0.0_wp)
      allocate (b%atm%uas(nx, ny), source=0.0_wp)
      allocate (b%atm%vas(nx, ny), source=0.0_wp)
      b%atm%psl(NG + 1:NG + np(1), NG + 1:NG + np(2)) = PSL
      call set_file(b, 290.0_wp, 8.0e-3_wp)
      call b%sf%init(b%grid)
      call b%sf%set_components(b%grid, .true.)

      b%cfg%ocean%atm_slab%enable = .true.
      b%cfg%ocean%atm_slab%relax_time = relax_time
      b%cfg%ocean%atm_slab%height = height
      b%cfg%ocean%atm_slab%advection = present(dims)
      b%cfg%ocean%atm_slab%wind_max = 40.0_wp
      b%cfg%ocean%atm_slab%condensation = .false.
      if (present(condense)) b%cfg%ocean%atm_slab%condensation = condense
      if (present(dt)) b%cfg%dt_fixed = dt
      call atm_slab_init(b%cfg, b%grid, b%slab)
      if (present(shelf_i)) then
         ! `make_cartesian_metrics` mapped a 1x1 placeholder: unmap it before it is replaced.
         !$acc exit data delete(b%metrics%cover_frac)
         deallocate (b%metrics%cover_frac)
         allocate (b%metrics%cover_frac(nx, ny), source=0.0_wp)
         b%metrics%cover_frac(NG + shelf_i, :) = 1.0_wp
         !$acc enter data copyin(b%metrics%cover_frac)
         b%metrics%use_cavity = .true.
      end if
      call atm_slab_configure(b%grid, b%metrics, b%bc, 1, b%slab)
      ! Slot by slot: `b%metrics` is already mapped by its maker, so mapping all of `b` would overlap it.
      !$acc enter data copyin(b%atm, b%sf, b%slab)
      !$acc enter data copyin(b%atm%tas, b%atm%huss, b%atm%psl, b%atm%uas, b%atm%vas)
      call b%sf%enter_data()
      call b%slab%enter_data()
   end subroutine make_bed

   subroutine free_bed(b)
      type(bed_t), intent(inout) :: b
      call b%slab%destroy()
      call b%sf%exit_data()
      call b%sf%destroy()
      !$acc exit data delete(b%atm%tas, b%atm%huss, b%atm%psl, b%atm%uas, b%atm%vas)
      !$acc exit data delete(b%atm, b%sf, b%slab)
      deallocate (b%atm%tas, b%atm%huss, b%atm%psl, b%atm%uas, b%atm%vas)
      call ocean_halo_destroy()
      b%metrics%use_cavity = .false.
      call destroy_cartesian_metrics(b%metrics)
   end subroutine free_bed

   subroutine ensure_comm()
      if (comm_inited) return
      call comm_env_init()
      call comm_env_setup_roles(.false.)
      comm_inited = .true.
   end subroutine ensure_comm

   subroutine set_file(b, t0, q0)
      !! What `atm_state_update` leaves: physical cells filled (with a small cell-dependent part), ghosts 0.
      type(bed_t), intent(inout) :: b
      real(wp), intent(in) :: t0, q0
      integer :: i, j
      do j = 1, b%grid%ny_phys
         do i = 1, b%grid%nx_phys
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
         call atm_slab_configure(b%grid, b%metrics, b%bc, 1, off)
         t0 = b%atm%tas
         q0 = b%atm%huss
         call atm_slab_publish(b%grid, b%atm, off)
         call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, 600.0_wp, off)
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
            call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, 3600.0_wp, b%slab)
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
               call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, dt, b%slab)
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
      do j = NG + 1, NG + b%grid%ny_phys
         do i = NG + 1, NG + b%grid%nx_phys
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
            call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, DT, b%slab)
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
            call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, DT, b%slab)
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

   ! =================================================================
   ! Advection
   ! =================================================================

   subroutine put_air(b, t, q, u, v)
      !! Overwrite the file atmosphere (physical cells) and send it to the device.
      type(bed_t), intent(inout) :: b
      real(wp), intent(in) :: t(:, :), q(:, :), u(:, :), v(:, :)
      integer :: i2, j2
      i2 = NG + b%grid%nx_phys
      j2 = NG + b%grid%ny_phys
      b%atm%tas(NG + 1:i2, NG + 1:j2) = t
      b%atm%huss(NG + 1:i2, NG + 1:j2) = q
      b%atm%uas(NG + 1:i2, NG + 1:j2) = u
      b%atm%vas(NG + 1:i2, NG + 1:j2) = v
      !$acc update device(b%atm%tas, b%atm%huss, b%atm%uas, b%atm%vas)
   end subroutine put_air

   subroutine test_fetch_response(error)
      !! Wind along x off a coast at 280 K over water at 290 K, run to the steady state on 20 and 40 cells at
      !! the same Courant number. The analytical profile is Deremble, Wienders and Dewar's (2013) fetch balance
      !! `u dT/dx = C_H u (T_s - T)/h`; the flux step is split from the advection, so the error is first order.
      !! Bound: 1.5 % of the 10 K contrast on the fine grid (measured 0.107 K, 0.199 K on the coarse one).
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: U = 10.0_wp, CH = 1.5e-3_wp, H = 300.0_wp, TS = 290.0_wp, T0 = 280.0_wp
      real(wp), parameter :: LENGTH = 4.0e5_wp
      type(bed_t) :: b
      real(wp), allocatable :: flat(:, :)
      real(wp) :: err(2), dx, dt, x
      integer :: l, n, nxc, i

      checks: block
         do l = 1, 2
            nxc = 20*l
            dx = LENGTH/real(nxc, wp)
            dt = 0.25_wp*dx/U
            call make_bed(b, 1.0e30_wp, H, dims=[nxc, 4], dx=dx, dt=dt)
            allocate (flat(nxc, 4), source=1.0_wp)
            do n = 1, 12*nxc
               call put_air(b, T0*flat, 2.0e-3_wp*flat, U*flat, 0.0_wp*flat)
               call atm_slab_publish(b%grid, b%atm, b%slab)
               !$acc update self(b%atm%tas, b%atm%huss)
               call bulk_like(b, TS, CH*U)
               call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, dt, b%slab)
            end do
            !$acc update self(b%slab%temp)
            err(l) = 0.0_wp
            do i = 1, nxc
               x = (real(i, wp) - 0.5_wp)*dx
               err(l) = max(err(l), abs(b%slab%temp(NG + i, NG + 2) - (TS - (TS - T0)*exp(-x*CH/H))))
            end do
            deallocate (flat)
            if (l < 2) call free_bed(b)
         end do
         write (*, '(a,2es12.4)') "   fetch response, largest error (K) on 20 and 40 cells:", err
         call check(error, err(2) < 0.15_wp, "the steady air must follow the exponential fetch response")
         if (allocated(error)) exit checks
         call check(error, err(1)/err(2) > 1.7_wp, "the fetch response must converge with resolution")
      end block checks
      call free_bed(b)
   end subroutine test_fetch_response

   subroutine test_advection_order(error)
      !! `sin x sin y` carried once along the diagonal of a periodic box, on 24 and 48 cells.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: U = 20.0_wp, BOX = 1.2e6_wp, TWO_PI = 6.283185307179586_wp
      type(bed_t) :: b
      real(wp), allocatable :: t(:, :), one(:, :)
      real(wp) :: err(2), dx, dt
      integer :: l, n, nc, i, j

      checks: block
         do l = 1, 2
            nc = 24*l
            dx = BOX/real(nc, wp)
            dt = BOX/U/real(4*nc, wp)
            call make_bed(b, 1.0e30_wp, 500.0_wp, dims=[nc, nc], dx=dx, dt=dt, periodic=.true.)
            allocate (t(nc, nc), one(nc, nc))
            one = 1.0_wp
            do j = 1, nc
               do i = 1, nc
                  t(i, j) = 285.0_wp + 5.0_wp*sin(TWO_PI*(real(i, wp) - 0.5_wp)/real(nc, wp))* &
                            sin(TWO_PI*(real(j, wp) - 0.5_wp)/real(nc, wp))
               end do
            end do
            call put_air(b, t, 1.0e-3_wp*one, U*one, U*one)
            call atm_slab_publish(b%grid, b%atm, b%slab)
            do n = 1, 4*nc
               call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, dt, b%slab)
            end do
            !$acc update self(b%slab%temp)
            err(l) = sum(abs(b%slab%temp(NG + 1:NG + nc, NG + 1:NG + nc) - t))/real(nc*nc, wp)
            deallocate (t, one)
            if (l < 2) call free_bed(b)
         end do
         write (*, '(a,2es12.4)') "   one revolution, mean error (K) on 24 and 48 cells:", err
         call check(error, err(1)/err(2) > 3.0_wp, "smooth advection must be close to second order")
      end block checks
      call free_bed(b)
   end subroutine test_advection_order

   subroutine test_advection_bounds(error)
      !! A square of warm, moist air (300 K, 15 g/kg in 270 K, 1 g/kg) in a cellular wind of up to `wind_max`, with
      !! convergence and divergence. Bound: round-off of the temperature.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NC = 24
      real(wp), parameter :: TWO_PI = 6.283185307179586_wp
      type(bed_t) :: b
      real(wp) :: t(NC, NC), q(NC, NC), u(NC, NC), v(NC, NC), a, c
      integer :: i, j, n

      checks: block
         call make_bed(b, 1.0e30_wp, 500.0_wp, dims=[NC, NC], dx=2.0e4_wp, dt=1200.0_wp, periodic=.true.)
         call check(error, b%slab%n_sub == 5, "ceiling(40 m/s 1200 s/(0.5 20 km)) = 5 sub-steps")
         if (allocated(error)) exit checks
         t = 270.0_wp
         q = 1.0e-3_wp
         t(8:15, 6:14) = 300.0_wp
         q(8:15, 6:14) = 1.5e-2_wp
         do j = 1, NC
            do i = 1, NC
               a = TWO_PI*real(i, wp)/real(NC, wp)
               c = TWO_PI*real(j, wp)/real(NC, wp)
               u(i, j) = 28.0_wp*sin(a)*cos(2.0_wp*c)
               v(i, j) = 28.0_wp*cos(3.0_wp*a + c)
            end do
         end do
         call put_air(b, t, q, u, v)
         call atm_slab_publish(b%grid, b%atm, b%slab)
         do n = 1, 60
            call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, 1200.0_wp, b%slab)
            !$acc update self(b%slab%temp, b%slab%humi)
            associate (tt => b%slab%temp(NG + 1:NG + NC, NG + 1:NG + NC), qq => b%slab%humi(NG + 1:NG + NC, NG + 1:NG + NC))
               call check(error, minval(tt) > 270.0_wp - 1.0e-11_wp .and. maxval(tt) < 300.0_wp + 1.0e-11_wp, &
                          "advection made a new temperature extremum")
               if (allocated(error)) exit checks
               call check(error, minval(qq) > 1.0e-3_wp - 1.0e-16_wp .and. maxval(qq) < 1.5e-2_wp + 1.0e-16_wp, &
                          "advection made a new humidity extremum")
               if (allocated(error)) exit checks
            end associate
         end do
         call check(error, any(abs(b%slab%temp(NG + 1:NG + NC, NG + 1:NG + NC) - t) > 5.0_wp), "the front must have moved")
      end block checks
      call free_bed(b)
   end subroutine test_advection_bounds

   subroutine test_advection_constant(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NC = 12
      type(bed_t) :: b
      real(wp) :: t(NC, NC), q(NC, NC), u(NC, NC), v(NC, NC)
      real(wp), allocatable :: t_end(:, :), q_end(:, :)
      integer :: i, j, n

      checks: block
         call make_bed(b, 7200.0_wp, 500.0_wp, dims=[NC, NC], dx=2.0e4_wp, dt=900.0_wp)
         t = 283.7_wp
         q = 7.3e-3_wp
         do j = 1, NC
            do i = 1, NC
               u(i, j) = 3.0_wp*real(i - 6, wp)
               v(i, j) = -2.0_wp*real(j - 5, wp) + real(i, wp)
            end do
         end do
         call put_air(b, t, q, u, v)
         call atm_slab_publish(b%grid, b%atm, b%slab)
         do n = 1, 10
            call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, 900.0_wp, b%slab)
         end do
         !$acc update self(b%slab%temp, b%slab%humi)
         t_end = b%slab%temp(NG + 1:NG + NC, NG + 1:NG + NC)
         q_end = b%slab%humi(NG + 1:NG + NC, NG + 1:NG + NC)
         call check(error, same_bits(t_end, t) .and. same_bits(q_end, q), "a constant field must keep its bits")
      end block checks
      call free_bed(b)
   end subroutine test_advection_constant

   subroutine test_advection_budget(error)
      !! Periodic box, uniform wind. Each step runs twice from the same state: without fluxes (`t_star`, the air
      !! after advection), whose sums over the box must not change, and with fluxes, whose gain
      !! `sum rho cp h (T - t_star)` must be `sum H dt`, and the water likewise. `rho` is that of `t_star`.
      !! Bounds: round-off of 20 steps of a sum of 144 cells.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NC = 12
      real(wp), parameter :: H = 300.0_wp, DT = 1200.0_wp
      type(bed_t) :: b
      real(wp) :: t(NC, NC), q(NC, NC), one(NC, NC), rho(NC, NC), shf(NC, NC), evp(NC, NC)
      real(wp), allocatable :: t0(:, :), q0(:, :), t_star(:, :), q_star(:, :)
      real(wp) :: d_heat, d_water, d_sum_t, d_sum_q
      integer :: i, j, n, a, c

      a = NG + 1
      c = NG + NC
      checks: block
         call make_bed(b, 1.0e30_wp, H, dims=[NC, NC], dx=1.5e4_wp, dt=DT, periodic=.true.)
         do j = 1, NC
            do i = 1, NC
               t(i, j) = 280.0_wp + 6.0_wp*sin(real(i, wp)) + 2.0_wp*cos(real(2*j, wp))
               q(i, j) = 5.0e-3_wp + 1.0e-3_wp*cos(real(i + j, wp))
               shf(i, j) = 150.0_wp*sin(real(i*j, wp))
               evp(i, j) = 4.0e-5_wp*(1.0_wp + cos(real(i - j, wp)))
            end do
         end do
         one = 1.0_wp
         call put_air(b, t, q, 13.0_wp*one, -21.0_wp*one)
         call atm_slab_publish(b%grid, b%atm, b%slab)
         d_heat = 0.0_wp
         d_water = 0.0_wp
         d_sum_t = 0.0_wp
         d_sum_q = 0.0_wp
         do n = 1, 20
            !$acc update self(b%slab%temp, b%slab%humi)
            t0 = b%slab%temp
            q0 = b%slab%humi
            call set_fluxes(b, 0.0_wp*shf, 0.0_wp*evp)
            call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, DT, b%slab)
            !$acc update self(b%slab%temp, b%slab%humi)
            t_star = b%slab%temp
            q_star = b%slab%humi
            d_sum_t = max(d_sum_t, abs(sum(t_star(a:c, a:c)) - sum(t0(a:c, a:c))))
            d_sum_q = max(d_sum_q, abs(sum(q_star(a:c, a:c)) - sum(q0(a:c, a:c))))
            b%slab%temp = t0
            b%slab%humi = q0
            !$acc update device(b%slab%temp, b%slab%humi)
            call set_fluxes(b, shf, evp)
            call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, DT, b%slab)
            !$acc update self(b%slab%temp, b%slab%humi)
            do j = 1, NC
               do i = 1, NC
                  rho(i, j) = rho_of(t_star(NG + i, NG + j), q_star(NG + i, NG + j))
               end do
            end do
            d_heat = max(d_heat, abs(sum(rho*BULK_CP_AIR*H*(b%slab%temp(a:c, a:c) - t_star(a:c, a:c))) - DT*sum(shf)))
            d_water = max(d_water, abs(sum(rho*H*(b%slab%humi(a:c, a:c) - q_star(a:c, a:c))) - DT*sum(evp)))
         end do
         call check(error, d_sum_t < 1.0e-9_wp .and. d_sum_q < 1.0e-13_wp, "advection must keep the box sums of T and q")
         if (allocated(error)) exit checks
         call check(error, d_heat < 1.0e-9_wp*DT*sum(abs(shf)), "the box heat gain must be the heat received")
         if (allocated(error)) exit checks
         call check(error, d_water < 1.0e-11_wp*DT*sum(evp), "the box water gain must be the vapour received")
      end block checks
      call free_bed(b)
   end subroutine test_advection_budget

   subroutine set_fluxes(b, shf, evp)
      !! Upward sensible heat and vapour, written with the signs of the ocean's surface-flux slot.
      type(bed_t), intent(inout) :: b
      real(wp), intent(in) :: shf(:, :), evp(:, :)
      b%sf%q_sens(NG + 1:NG + b%grid%nx_phys, NG + 1:NG + b%grid%ny_phys) = -shf
      b%sf%evap(NG + 1:NG + b%grid%nx_phys, NG + 1:NG + b%grid%ny_phys) = -evp
      !$acc update device(b%sf%q_sens, b%sf%evap)
   end subroutine set_fluxes

   subroutine test_wind_fold(error)
      !! The model axes turn by 180 degrees across the tripolar fold, so `v` of the mirror cell enters with the
      !! opposite sign and the transport on the fold line is antisymmetric, bit for bit.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: DX = 2.0e4_wp
      type(bed_t) :: b
      real(wp) :: one(NXP, NYP), v(NXP, NYP), want
      integer :: i, j, jf

      checks: block
         call make_bed(b, 3600.0_wp, 500.0_wp, dims=[NXP, NYP], dx=DX, dt=600.0_wp, fold=.true.)
         one = 1.0_wp
         do j = 1, NYP
            do i = 1, NXP
               v(i, j) = 3.0_wp*real(i, wp) + 0.7_wp*real(j*i, wp)
            end do
         end do
         call put_air(b, 290.0_wp*one, 5.0e-3_wp*one, 4.0_wp*one, v)
         call atm_slab_publish(b%grid, b%atm, b%slab)
         call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, 600.0_wp, b%slab)
         !$acc update self(b%slab%vflx)
         jf = NG + NYP + 1
         do i = 1, NXP
            want = 0.5_wp*(v(i, NYP) - v(NXP + 1 - i, NYP))*DX
            call check(error, abs(b%slab%vflx(NG + i, jf) - want) < 1.0e-9_wp .and. abs(want) > 1.0_wp, &
                       "the fold-line face wind must be the two-sided mean")
            if (allocated(error)) exit checks
            call check(error, b%slab%vflx(NG + i, jf) + b%slab%vflx(NG + NXP + 1 - i, jf) == 0.0_wp, &
                       "the fold-line transport must be antisymmetric")
            if (allocated(error)) exit checks
         end do
      end block checks
      call free_bed(b)
   end subroutine test_wind_fold

   subroutine test_wind_verdict(error)
      type(error_type), allocatable, intent(out) :: error
      type(bed_t) :: b
      real(wp) :: one(NXP, NYP), u(NXP, NYP)
      real(wp), allocatable :: t0(:, :)
      integer :: k, ierr

      checks: block
         call make_bed(b, 3600.0_wp, 500.0_wp, dims=[NXP, NYP], dx=1.0e4_wp, dt=600.0_wp)
         one = 1.0_wp
         call put_air(b, 290.0_wp*one, 5.0e-3_wp*one, 39.9_wp*one, 0.0_wp*one)
         call atm_slab_publish(b%grid, b%atm, b%slab)
         call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, 600.0_wp, b%slab, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "a wind just below wind_max must pass")
         if (allocated(error)) exit checks
         call set_fluxes(b, 100.0_wp*one, 0.0_wp*one)
         !$acc update self(b%slab%temp)
         t0 = b%slab%temp
         do k = 1, 2
            u = 5.0_wp
            u(NXP, NYP) = 40.1_wp
            if (k == 2) u(NXP, NYP) = ieee_value(1.0_wp, ieee_quiet_nan)
            call put_air(b, 290.0_wp*one, 5.0e-3_wp*one, u, 0.0_wp*one)
            call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, 600.0_wp, b%slab, ierr=ierr)
            call check(error, ierr /= OCEAN_STATUS_OK, "a wind above wind_max, or a NaN, must stop the run")
            if (allocated(error)) exit checks
            !$acc update self(b%slab%temp)
            call check(error, same_bits(b%slab%temp, t0), "a refused step must leave the slab alone")
            if (allocated(error)) exit checks
         end do
         call put_air(b, 290.0_wp*one, 5.0e-3_wp*one, 5.0_wp*one, 0.0_wp*one)
         call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, 601.0_wp, b%slab, ierr=ierr)
         call check(error, ierr /= OCEAN_STATUS_OK, "a step longer than dt_fixed must be refused")
      end block checks
      call free_bed(b)
   end subroutine test_wind_verdict

   subroutine test_condensation(error)
      !! Air of 265 to 305 K, dry to 60 % supersaturated, one step without fluxes. `q_s` is written out here
      !! (`640380/rho exp(-5107.4/T)`, no salinity factor).
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: H = 500.0_wp, DT = 900.0_wp, LV = 2.5e6_wp
      type(bed_t) :: b
      real(wp) :: t(NXP, NYP), q(NXP, NYP), one(NXP, NYP), t1, q1, qs, qs1, mass
      integer :: i, j

      checks: block
         call make_bed(b, 1.0e30_wp, H, dims=[NXP, NYP], dx=1.0e4_wp, dt=DT, condense=.true.)
         one = 1.0_wp
         do j = 1, NYP
            do i = 1, NXP
               t(i, j) = 257.0_wp + 8.0_wp*real(i, wp)
               ! the density of the moist air differs from the dry one by less than 3 %
               q(i, j) = (0.4_wp + 0.24_wp*real(j, wp))*640380.0_wp/rho_of(t(i, j), 0.0_wp)*exp(-5107.4_wp/t(i, j))
            end do
         end do
         call put_air(b, t, q, 0.0_wp*one, 0.0_wp*one)
         call atm_slab_publish(b%grid, b%atm, b%slab)
         call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, DT, b%slab)
         !$acc update self(b%slab%temp, b%slab%humi, b%slab%cond)
         do j = 1, NYP
            do i = 1, NXP
               t1 = b%slab%temp(NG + i, NG + j)
               q1 = b%slab%humi(NG + i, NG + j)
               qs = 640380.0_wp/rho_of(t(i, j), q(i, j))*exp(-5107.4_wp/t(i, j))
               qs1 = 640380.0_wp/rho_of(t1, q1)*exp(-5107.4_wp/t1)
               mass = rho_of(t(i, j), q(i, j))*H
               if (q(i, j) > qs) then
                  call check(error, q1 < q(i, j) .and. q1 <= qs1*(1.0_wp + 0.61_wp*(q(i, j) - q1)), &
                             "supersaturated air must come down to saturation")
                  if (allocated(error)) exit checks
                  call check(error, q1 > 0.93_wp*qs1, "one linearised step must not dry the air far below saturation")
                  if (allocated(error)) exit checks
                  call check(error, abs(BULK_CP_AIR*(t1 - t(i, j)) - LV*(q(i, j) - q1)) < 1.0e-9_wp, &
                             "the heat released must be L_v times the water removed")
                  if (allocated(error)) exit checks
                  call check(error, abs(b%slab%cond(NG + i, NG + j) - mass*(q(i, j) - q1)/DT) < 1.0e-15_wp, &
                             "the condensation rate must be the water removed")
               else
                  call check(error, t1 == t(i, j) .and. q1 == q(i, j) .and. b%slab%cond(NG + i, NG + j) == 0.0_wp, &
                             "unsaturated air must be left alone")
               end if
               if (allocated(error)) exit checks
            end do
         end do
         call check(error, count(b%slab%cond > 0.0_wp) > NXP .and. count(b%slab%cond > 0.0_wp) < NXP*NYP, &
                    "the case must hold both saturated and unsaturated cells")
      end block checks
      call free_bed(b)
   end subroutine test_condensation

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
         call atm_slab_advance(b%grid, b%metrics, b%bc, b%atm, b%sf, 1800.0_wp, b%slab)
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
      ! The synthetic wind reaches 67 m/s on this basin.
      nml = "[ocean.atm_slab]"//NL//"enable = true"//NL//"height = 200.0"//NL//"relax_time = "//relax//NL// &
            "wind_max = 100.0"//NL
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
      call ensure_comm()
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
      character(len=*), parameter :: SPEC = "aslab_t,aslab_q,aslab_dt,aslab_dq,aslab_qrelax,aslab_shf,aslab_evap,aslab_cond"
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
            !$acc update self(sl%temp, sl%humi, sl%temp_ref, sl%humi_ref, sl%relax_heat, sl%shf, sl%evap, sl%cond)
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
               case ("aslab_cond")
                  want = sl%cond
               case default
                  cycle
               end select
               seen = seen + 1
               call eng%state%diag%vars(i)%fill(eng%state, buf)
               !$acc update self(buf)
               call check(error, same_bits(buf(a:b, c:d, 1), want(a:b, c:d)), &
                          "wrong values in "//trim(eng%state%diag%vars(i)%name))
               if (allocated(error)) exit checks
               ! (this atmosphere is dry: nothing condenses)
               call check(error, any(abs(want(a:b, c:d)) > 0.0_wp) .or. trim(eng%state%diag%vars(i)%name) == "aslab_cond", &
                          "all zero in "//trim(eng%state%diag%vars(i)%name))
               if (allocated(error)) exit checks
            end do
         end associate
         !$acc exit data delete(buf)
         call check(error, seen == 8, "eight slab diagnostics must register when named")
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
      call expect(error, "[ocean.atm_slab]"//NL//"enable = true"//NL//"wind_max = 0.0"//NL, .false., "a zero wind_max")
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
