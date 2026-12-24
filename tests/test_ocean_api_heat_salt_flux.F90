!! `rdb_ocean_set_heat_flux` / `rdb_ocean_set_salt_flux` through the C API: the caller's EXTERNAL flux
!! holds until the next call and is spent exactly once; the sea ice's share is added once.
!!
!! The change of the ocean's total heat and salt is compared with `dt * area * (caller + ice)`, the
!! caller's part from the test's own arrays, the ice's from the ice components, never `Q_heat` / `Q_salt`.
!!
!! Cases (`deferred`: `diabatic_first = false`):
!!   * `budget_*`   step by step, flux changed before step 4: component set off / on, no ice / SIS2-derived
!!                  / CICE ice, thermo ratio 1 / 3, configured `q_heat`, `q_salt` (replaced), real mass.
!!   * `totals_*`   ratio 3, component set on, over whole intervals: delivered plus pending is what was
!!                  asked, for a steady flux, one on, off or changed in the course of the run, one first
!!                  given late or given twice, and heat or salt alone.
!!   * `on_is_off`  without ice the component set changes no bit, and `Q_heat` stays what was given.
!!   * `shortwave`  with penetrating shortwave the caller's flux is treated as a configured `q_heat` is
!!                  (`sw_source = "net_heat"`); with "q_sw" it all warms the surface layer.
!!   * `repeat`     a second identical call changes no bit.
!!   * `zero_flux`  an all-zero flux does not switch the tracer deposit on.
!!   * `refused`    the runs that would lose the flux return an error and change nothing.
!!   * `non_finite` a flux with a NaN or an infinity is refused whole and leaves nothing behind.
!! Own ctest binary: `rdb_ocean_api` keeps one live handle per process.
module test_ocean_api_heat_salt_flux
   use, intrinsic :: ieee_arithmetic, only: ieee_positive_inf, ieee_quiet_nan, ieee_value
   use, intrinsic :: iso_c_binding, only: c_double, c_int, c_null_ptr, c_ptr
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_handle, only: ocean_handle_t, handle_check, HANDLE_OK
   use rdb_ocean_api, only: rdb_ocean_create_from_string, rdb_ocean_step, rdb_ocean_destroy, &
                            rdb_ocean_refresh_host, rdb_ocean_set_heat_flux, rdb_ocean_set_salt_flux
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_ERR_BAD_SHAPE
   implicit none
   private

   public :: collect_ocean_api_heat_salt_flux_tests

   integer, parameter :: NX = 12, NY = 10
   integer, parameter :: N_STEPS = 10
   integer, parameter :: N_CHANGE = 4
      !! The step (counted from 0) before which the flux changes: inside an interval at ratio 3.
   integer, parameter :: RATIO = 3
      !! `dt_therm_ratio` of the `ratio3` cases.
   integer, parameter :: N_TOTAL = 4*RATIO
      !! Steps of a `totals_*` run: whole thermodynamic intervals.
   real(wp), parameter :: DT = 600.0_wp
   real(wp), parameter :: ROUND_OFF = 64.0_wp*epsilon(1.0_wp)
      !! Budget tolerance of one step, relative to the basin's heat (salt) content: the transport and the
      !! mixing conserve to rounding, and 64 roundings of `h*T` in every cell cover the updates of a step.
   character(len=*), parameter :: NL = new_line("a")

contains

   subroutine collect_ocean_api_heat_salt_flux_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("budget_off", test_budget_off), &
                  new_unittest("budget_off_const", test_budget_off_const), &
                  new_unittest("budget_off_ratio3", test_budget_off_ratio3), &
                  new_unittest("budget_on", test_budget_on), &
                  new_unittest("budget_on_const", test_budget_on_const), &
                  new_unittest("budget_on_mass", test_budget_on_mass), &
                  new_unittest("budget_on_ratio3", test_budget_on_ratio3), &
                  new_unittest("budget_on_ratio3_const", test_budget_on_ratio3_const), &
                  new_unittest("budget_on_ratio3_mass", test_budget_on_ratio3_mass), &
                  new_unittest("budget_on_deferred", test_budget_on_deferred), &
                  new_unittest("budget_off_deferred", test_budget_off_deferred), &
                  new_unittest("budget_sis2", test_budget_sis2), &
                  new_unittest("budget_sis2_ratio3", test_budget_sis2_ratio3), &
                  new_unittest("budget_cice", test_budget_cice), &
                  new_unittest("budget_cice_ratio3", test_budget_cice_ratio3), &
                  new_unittest("budget_cice_deferred", test_budget_cice_deferred), &
                  new_unittest("totals", test_totals), &
                  new_unittest("totals_const", test_totals_const), &
                  new_unittest("totals_mass", test_totals_mass), &
                  new_unittest("totals_deferred", test_totals_deferred), &
                  new_unittest("totals_deferred_const", test_totals_deferred_const), &
                  new_unittest("totals_deferred_mass", test_totals_deferred_mass), &
                  new_unittest("on_is_off", test_on_is_off), &
                  new_unittest("shortwave_net_heat", test_shortwave_net_heat), &
                  new_unittest("shortwave_q_sw", test_shortwave_q_sw), &
                  new_unittest("repeat", test_repeat), &
                  new_unittest("zero_flux", test_zero_flux), &
                  new_unittest("refused", test_refused), &
                  new_unittest("non_finite", test_non_finite) &
                  ]
   end subroutine collect_ocean_api_heat_salt_flux_tests

   function flux_nml(label) result(nml)
      !! A closed 12 x 10 high-latitude basin, no wind.  Words in `label`: `off` / `on` (component set),
      !! `sis2` / `cice` (sea ice), `ratio3` (`dt_therm_ratio = 3`), `deferred` (`diabatic_first = false`, with
      !! `ratio3`), `isothermo` (no thermodynamics), `const` (configured `q_heat`, `q_salt`),
      !! `mass` (real fresh-water mass, which gives the salt deposit a field of its own), `uniform`
      !! (`q_heat = 50`), `pen` (0.6 of the shortwave penetrates), `qsw` (`sw_source = "q_sw"`).
      character(len=*), intent(in) :: label
      character(len=:), allocatable :: nml

      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[time]"//NL//"t_end = 86400.0"//NL//"dt_fixed = 600.0"//NL// &
            'start_date = "2000-01-01"'//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 3"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[tracer]"//NL//"initial_temperature = -1.0"//NL//"initial_salinity = 34.0"//NL// &
            "T_init_surface = -1.0"//NL//"T_init_bottom = -1.0"//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL
      if (index(label, "deferred") > 0) nml = nml//'split_scheme = "pred_corr"'//NL
      nml = nml//"[ocean.hvisc]"//NL//"nu_h = 200.0"//NL// &
            "[grid]"//NL//"nx = 12"//NL//"ny = 10"//NL//"nghost = 3"//NL//"dx = 0.25"//NL//"dy = 0.25"//NL// &
            "[ocean.grid]"//NL//'grid_config = "spherical"'//NL//"lon_west = 20.0"//NL// &
            "lat_south = 70.0"//NL//"rad_earth = 6.371e6"//NL//'coriolis_scheme = "planetary"'//NL// &
            "[vcoord]"//NL//'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = 100.0"//NL// &
            "[ocean.bc]"//NL//'west = "wall"'//NL//'east = "wall"'//NL// &
            'south = "wall"'//NL//'north = "wall"'//NL// &
            "[output]"//NL//"output_to_file = false"//NL// &
            "[ocean.thermo]"//NL
      if (index(label, "isothermo") > 0) then
         nml = nml//"enable_thermodynamics = false"//NL
      else
         nml = nml//"enable_thermodynamics = true"//NL
      end if
      if (index(label, "const") > 0) nml = nml//"q_heat = 15.0"//NL//"q_salt = 0.004"//NL
      if (index(label, "uniform") > 0) nml = nml//"q_heat = 50.0"//NL
      if (index(label, "pen") > 0) nml = nml//"sw_pen_frac = 0.6"//NL
      if (index(label, "qsw") > 0) nml = nml//'sw_source = "q_sw"'//NL
      if (index(label, "ratio3") > 0) nml = nml//"[ocean.vmix]"//NL//"dt_therm_ratio = 3"//NL
      if (index(label, "deferred") > 0) nml = nml//"diabatic_first = false"//NL
      nml = nml//"[ocean.forcing]"//NL
      if (index(label, "off") > 0) then
         nml = nml//"enable_components = false"//NL
      else
         nml = nml//"enable_components = true"//NL
      end if
      if (index(label, "mass") > 0) nml = nml//'freshwater = "mass"'//NL
      if (index(label, "sis2") == 0 .and. index(label, "cice") == 0) return
      nml = nml//"[ocean.ice_ic]"//NL//'conc_config = "uniform"'//NL//"h_ice = 1.0"//NL// &
            "conc = 0.6"//NL//"h_snow = 0.1"//NL//"t_ice = -8.0"//NL// &
            "[ocean.ice]"//NL//"enable = true"//NL//"ncat = 5"//NL//"transport = true"//NL//"dynamics = true"//NL
      if (index(label, "cice") > 0) then
         nml = nml//'scheme = "cice"'//NL//"nilyr = 4"//NL//"hfreeze = 10.0"//NL// &
               "[ocean.ice_thermo]"//NL//"update_ocn_f = true"//NL// &
               "[ocean.ice_dyn]"//NL//'advection = "upwind"'//NL//"ndte = 40"//NL// &
               "[ocean.ice_atm]"//NL//"uni_tas = 255.0"//NL//"uni_rlds = 170.0"//NL// &
               "uni_uas = 10.0"//NL//"uni_vas = 0.0"//NL
      end if
   end function flux_nml

   subroutine open_model(error, label, handle, h)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      type(c_ptr), intent(out) :: handle
      type(ocean_handle_t), pointer, intent(out) :: h
      character(len=:), allocatable :: nml
      integer(c_int) :: status

      nml = flux_nml(label)
      h => null()
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, label//": the model must build")
      if (allocated(error)) return
      call check(error, handle_check(handle, h) == HANDLE_OK, label//": live handle")
   end subroutine open_model

   pure subroutine external_flux(n, q, s)
      !! Flux number `n`: heat (W/m^2, warming, so that no frazil forms) and salt, varying in x and y.
      integer, intent(in) :: n
      real(c_double), intent(out) :: q(NX, NY), s(NX, NY)
      integer :: i, j

      do j = 1, NY
         do i = 1, NX
            q(i, j) = 40.0_wp*real(n, wp) + 1.5_wp*real(i, wp) - 0.7_wp*real(j, wp)
            s(i, j) = 0.02_wp*real(n, wp) - 0.0005_wp*real(i, wp) + 0.0003_wp*real(j, wp)
         end do
      end do
   end subroutine external_flux

   subroutine give_flux(error, handle, q, s)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr), intent(in) :: handle
      real(c_double), intent(in) :: q(NX, NY), s(NX, NY)
      integer(c_int) :: status

      status = rdb_ocean_set_heat_flux(handle, q, int(NX, c_int), int(NY, c_int))
      call check(error, status == OCEAN_STATUS_OK, "set_heat_flux")
      if (allocated(error)) return
      status = rdb_ocean_set_salt_flux(handle, s, int(NX, c_int), int(NY, c_int))
      call check(error, status == OCEAN_STATUS_OK, "set_salt_flux")
   end subroutine give_flux

   subroutine totals(handle, h, heat, salt)
      !! Basin sums of `area * h * T` and `area * h * S` over the physical cells.
      type(c_ptr), intent(in) :: handle
      type(ocean_handle_t), pointer, intent(in) :: h
      real(wp), intent(out) :: heat, salt
      integer(c_int) :: status
      integer :: i, j, k, ng

      status = rdb_ocean_refresh_host(handle)
      ng = h%grid%nghost
      heat = 0.0_wp
      salt = 0.0_wp
      associate (ms => h%state%multilayer, area => h%state%metrics%areaT)
         do k = 1, ms%nz_ml
            do j = ng + 1, ng + NY
               do i = ng + 1, ng + NX
                  heat = heat + area(i, j)*ms%h_layer(i, j, k)*ms%tracers(ms%idx_temperature)%c(i, j, k)
                  salt = salt + area(i, j)*ms%h_layer(i, j, k)*ms%tracers(ms%idx_salinity)%c(i, j, k)
               end do
            end do
         end do
      end associate
   end subroutine totals

   subroutine ice_share(h, q, s)
      !! The sea ice's heat and salt flux the next thermodynamic step spends, from the ice components.
      type(ocean_handle_t), pointer, intent(in) :: h
      real(wp), intent(out) :: q(NX, NY), s(NX, NY)
      integer :: ng

      q = 0.0_wp
      s = 0.0_wp
      if (.not. h%state%ice%enable) return
      ng = h%grid%nghost
      !$omp target update from(h%state%surface_flux%heat_ice, h%state%surface_flux%sw_ice)
      !$omp target update from(h%state%surface_flux%salt_ice)
      q = h%state%surface_flux%heat_ice(ng + 1:ng + NX, ng + 1:ng + NY) + &
          h%state%surface_flux%sw_ice(ng + 1:ng + NX, ng + 1:ng + NY)
      s = h%state%surface_flux%salt_ice(ng + 1:ng + NX, ng + 1:ng + NY)
   end subroutine ice_share

   subroutine budget_case(error, label)
      !! Step by step, the ocean gains the caller's flux plus the ice's.  With the component set on and
      !! ratio 3 a thermodynamic step spends what the caller gave in the three steps before it (nothing
      !! before the first step of the run); else it spends the flux held at that step.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      real(c_double) :: held_q(NX, NY, 0:N_STEPS - 1), held_s(NX, NY, 0:N_STEPS - 1)
      real(wp) :: q(NX, NY), s(NX, NY), qi(NX, NY), si(NX, NY)
      real(wp) :: heat0, salt0, heat1, salt1, dheat, dsalt, ice_max
      integer(c_int) :: status
      integer :: n, ng, n_ratio, spend_at
      logical :: averaged

      n_ratio = merge(RATIO, 1, index(label, "ratio3") > 0)
      spend_at = merge(n_ratio - 1, 0, index(label, "deferred") > 0)
      averaged = n_ratio > 1 .and. index(label, "off") == 0
      do n = 0, N_STEPS - 1
         call external_flux(merge(1, 2, n < N_CHANGE), held_q(:, :, n), held_s(:, :, n))
      end do
      ice_max = 0.0_wp
      call open_model(error, label, handle, h)
      do n = 0, N_STEPS - 1
         if (allocated(error)) exit
         if (n == 0 .or. n == N_CHANGE) call give_flux(error, handle, held_q(:, :, n), held_s(:, :, n))
         if (allocated(error)) exit
         call totals(handle, h, heat0, salt0)
         call ice_share(h, qi, si)
         status = rdb_ocean_step(handle, 1_c_int)
         call check(error, status == OCEAN_STATUS_OK, label//": step")
         if (allocated(error)) exit
         call totals(handle, h, heat1, salt1)

         if (averaged) then
            q = sum(held_q(:, :, max(n - n_ratio, 0):n - 1), dim=3)/real(n_ratio, wp)
            s = sum(held_s(:, :, max(n - n_ratio, 0):n - 1), dim=3)/real(n_ratio, wp)
         else
            q = held_q(:, :, n)
            s = held_s(:, :, n)
         end if
         ng = h%grid%nghost
         associate (area => h%state%metrics%areaT(ng + 1:ng + NX, ng + 1:ng + NY), sf => h%state%surface_flux)
            dheat = real(n_ratio, wp)*DT*sum(area*(q + qi))/(sf%rho0*sf%cp)
            dsalt = real(n_ratio, wp)*DT*sum(area*(s + si))/sf%rho0
         end associate
         if (mod(n, n_ratio) /= spend_at) then
            dheat = 0.0_wp
            dsalt = 0.0_wp
         else if (n > 0) then
            ice_max = max(ice_max, maxval(abs(qi)))
         end if
         write (*, '(a,i0,a,4es13.5,a,2f9.2)') "  "//label//" step ", n, &
            ": heat gain, expected; salt gain, expected", heat1 - heat0, dheat, salt1 - salt0, dsalt, &
            "; error in epsilon*content", (heat1 - heat0 - dheat)/(epsilon(1.0_wp)*heat0), &
            (salt1 - salt0 - dsalt)/(epsilon(1.0_wp)*salt0)
         call check(error, abs((heat1 - heat0) - dheat) <= ROUND_OFF*abs(heat0), &
                    label//": the ocean gains the caller's heat plus the ice's")
         if (allocated(error)) exit
         call check(error, abs((salt1 - salt0) - dsalt) <= ROUND_OFF*abs(salt0), &
                    label//": the ocean gains the caller's salt plus the ice's")
      end do
      if (.not. allocated(error) .and. (index(label, "sis2") > 0 .or. index(label, "cice") > 0)) then
         call check(error, ice_max > 0.1_wp, label//": the ice exchanges heat with the ocean")
      end if
      status = rdb_ocean_destroy(handle)
   end subroutine budget_case

   pure function flux_number(when, n, late) result(k)
      !! Which external heat and salt flux the caller holds at step `n` of a `totals_*` run; 0 = zero,
      !! -1 = none given yet, a configured flux holds.  `late` is the step of the "late first call".
      character(len=*), intent(in) :: when
      integer, intent(in) :: n, late
      integer :: k(2)

      k = 0
      select case (when)
      case ("steady", "given twice")
         k = 1
      case ("first interval")
         if (n < RATIO) k = 1
      case ("middle interval")
         if (n >= RATIO .and. n < 2*RATIO) k = 1
      case ("part of an interval")
         if (n == RATIO + 1) k = 1
      case ("changed inside one")
         k = merge(1, 2, n < N_CHANGE)
      case ("late first call")
         k = merge(-1, 1, n < late)
      case ("heat only")
         k = [1, -1]
      case ("salt only")
         k = [-1, 1]
      end select
   end function flux_number

   subroutine pending_flux(h, deferred, heat, salt)
      !! Heat and salt the model has taken from the caller but not spent yet, after whole intervals: the
      !! assembled mean the next step spends, or (`deferred`) the samples of the running interval.
      type(ocean_handle_t), pointer, intent(in) :: h
      logical, intent(in) :: deferred
      real(wp), intent(out) :: heat, salt
      real(wp) :: q(NX, NY), s(NX, NY)
      integer :: ng

      ng = h%grid%nghost
      call pull(h)
      !$omp target update from(h%state%surface_flux%accum)
      associate (sf => h%state%surface_flux, i0 => ng + 1, i1 => ng + NX, j0 => ng + 1, j1 => ng + NY)
         if (deferred) then
            q = sf%accum(i0:i1, j0:j1, 7) + sf%accum_n*sf%Q_heat_const
            s = sf%accum(i0:i1, j0:j1, 13) + sf%accum_n*sf%Q_salt_const
         else
            q = real(RATIO, wp)*sf%Q_heat(i0:i1, j0:j1)
            if (sf%fw_mass) then
               s = real(RATIO, wp)*sf%Q_salt_tracer(i0:i1, j0:j1)
            else
               s = real(RATIO, wp)*sf%Q_salt(i0:i1, j0:j1)
            end if
         end if
         heat = DT*sum(h%state%metrics%areaT(i0:i1, j0:j1)*q)/(sf%rho0*sf%cp)
         salt = DT*sum(h%state%metrics%areaT(i0:i1, j0:j1)*s)/sf%rho0
      end associate
   end subroutine pending_flux

   subroutine totals_case(error, label, when, failed)
      !! One run over `N_TOTAL` steps.  `failed` is set when delivered plus pending is not what the caller
      !! asked, or when more than the last interval (`deferred`: the last step) is pending.  A configured
      !! flux still held when the first interval is assembled is spent for longer than it was held, by a
      !! whole interval (it seeds the first step too), or with `deferred` by the step its short first
      !! interval lacks: `extra`.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label, when
      logical, intent(out) :: failed
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      real(c_double) :: q(NX, NY), s(NX, NY)
      real(wp) :: heat0, salt0, heat1, salt1, asked_q(0:N_TOTAL - 1), asked_s(0:N_TOTAL - 1)
      real(wp) :: unit_q, unit_s, wait_q, wait_s, tol_q, tol_s, extra_q, extra_s
      real(wp), allocatable :: seed_q(:, :), seed_s(:, :)
      integer(c_int) :: status
      integer :: n, ng, lag, late, now(2), last(2)
      logical :: moved

      failed = .true.
      moved = .false.
      lag = merge(1, RATIO, index(label, "deferred") > 0)
      ! The first interval is assembled after this many steps, and spent by the next one.
      late = merge(RATIO - 1, RATIO, index(label, "deferred") > 0)
      ! A configured flux is replaced from the start.
      last = merge(-1, 0, index(label, "const") > 0)
      extra_q = 0.0_wp
      extra_s = 0.0_wp
      call open_model(error, label, handle, h)
      if (.not. allocated(error)) call totals(handle, h, heat0, salt0)
      if (.not. allocated(error) .and. when == "given twice") then
         call external_flux(2, q, s)
         call give_flux(error, handle, q, s)
         call pull(h)
         seed_q = h%state%surface_flux%Q_heat
         seed_s = h%state%surface_flux%Q_salt
      end if
      do n = 0, N_TOTAL - 1
         if (allocated(error)) exit
         now = flux_number(when, n, late)
         call flux_of(now(1), h%state%surface_flux%Q_heat_const, h%state%surface_flux%Q_salt_const, q=q)
         call flux_of(now(2), h%state%surface_flux%Q_heat_const, h%state%surface_flux%Q_salt_const, s=s)
         status = OCEAN_STATUS_OK
         if (now(1) >= 0 .and. now(1) /= last(1)) then
            status = rdb_ocean_set_heat_flux(handle, q, int(NX, c_int), int(NY, c_int))
         end if
         call check(error, status == OCEAN_STATUS_OK, label//": set_heat_flux")
         if (allocated(error)) exit
         if (now(2) >= 0 .and. now(2) /= last(2)) then
            status = rdb_ocean_set_salt_flux(handle, s, int(NX, c_int), int(NY, c_int))
         end if
         call check(error, status == OCEAN_STATUS_OK, label//": set_salt_flux")
         if (allocated(error)) exit
         last = merge(now, last, now >= 0)
         if (n == 0 .and. allocated(seed_q)) then
            ! Only the first call may touch the assembled flux.
            call pull(h)
            moved = any(h%state%surface_flux%Q_heat /= seed_q) .or. any(h%state%surface_flux%Q_salt /= seed_s)
         end if
         ng = h%grid%nghost
         associate (area => h%state%metrics%areaT(ng + 1:ng + NX, ng + 1:ng + NY), sf => h%state%surface_flux)
            asked_q(n) = DT*sum(area*q)/(sf%rho0*sf%cp)
            asked_s(n) = DT*sum(area*s)/sf%rho0
            if (n == late - 1 .and. now(1) < 0) extra_q = real(lag, wp)*asked_q(n)
            if (n == late - 1 .and. now(2) < 0) extra_s = real(lag, wp)*asked_s(n)
            call external_flux(1, q, s)
            unit_q = DT*sum(area*q)/(sf%rho0*sf%cp)
            unit_s = DT*sum(area*s)/sf%rho0
         end associate
         status = rdb_ocean_step(handle, 1_c_int)
         call check(error, status == OCEAN_STATUS_OK, label//": step")
      end do
      if (.not. allocated(error)) then
         call totals(handle, h, heat1, salt1)
         call pending_flux(h, lag == 1, wait_q, wait_s)
         write (*, '(2x,a,t30,a,t52,a,4f9.4,a,4f9.4)') label, when, "asked, extra, delivered, pending: heat", &
            sum(asked_q)/unit_q, extra_q/unit_q, (heat1 - heat0)/unit_q, wait_q/unit_q, "; salt", &
            sum(asked_s)/unit_s, extra_s/unit_s, (salt1 - salt0)/unit_s, wait_s/unit_s
         tol_q = real(N_TOTAL, wp)*ROUND_OFF*abs(heat0)
         tol_s = real(N_TOTAL, wp)*ROUND_OFF*abs(salt0)
         failed = moved .or. &
                  abs(heat1 - heat0 + wait_q - sum(asked_q) - extra_q) > tol_q .or. &
                  abs(salt1 - salt0 + wait_s - sum(asked_s) - extra_s) > tol_s .or. &
                  abs(heat1 - heat0 - sum(asked_q(:N_TOTAL - 1 - lag)) - extra_q) > tol_q .or. &
                  abs(salt1 - salt0 - sum(asked_s(:N_TOTAL - 1 - lag)) - extra_s) > tol_s
      end if
      status = rdb_ocean_destroy(handle)
   end subroutine totals_case

   pure subroutine flux_of(k, q_const, s_const, q, s)
      !! Heat and salt flux number `k` of `flux_number`.
      integer, intent(in) :: k
      real(wp), intent(in) :: q_const, s_const
      real(c_double), intent(out), optional :: q(NX, NY), s(NX, NY)
      real(c_double) :: qk(NX, NY), sk(NX, NY)

      call external_flux(k, qk, sk)
      if (k == 0) then
         qk = 0.0_c_double
         sk = 0.0_c_double
      else if (k < 0) then
         qk = q_const
         sk = s_const
      end if
      if (present(q)) q = qk
      if (present(s)) s = sk
   end subroutine flux_of

   subroutine totals_cases(error, label)
      !! Every schedule of `flux_number` under `label`.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      character(len=19), parameter :: WHEN(9) = [character(len=19) :: "steady", "first interval", &
                                                                   "middle interval", "part of an interval", "changed inside one", &
                                                                         "late first call", "given twice", "heat only", "salt only"]
      character(len=:), allocatable :: wrong
      logical :: failed
      integer :: k

      wrong = ""
      do k = 1, size(WHEN)
         call totals_case(error, label, trim(WHEN(k)), failed)
         if (allocated(error)) return
         if (failed) wrong = wrong//" ["//trim(WHEN(k))//"]"
      end do
      call check(error, len(wrong) == 0, label//": delivered plus pending is not what was asked:"//wrong)
   end subroutine totals_cases

   subroutine test_totals(error)
      type(error_type), allocatable, intent(out) :: error
      call totals_cases(error, "on ratio3")
   end subroutine test_totals

   subroutine test_totals_const(error)
      type(error_type), allocatable, intent(out) :: error
      call totals_cases(error, "on ratio3 const")
   end subroutine test_totals_const

   subroutine test_totals_mass(error)
      type(error_type), allocatable, intent(out) :: error
      call totals_cases(error, "on ratio3 mass")
   end subroutine test_totals_mass

   subroutine test_totals_deferred(error)
      type(error_type), allocatable, intent(out) :: error
      call totals_cases(error, "on ratio3 deferred")
   end subroutine test_totals_deferred

   subroutine test_totals_deferred_const(error)
      type(error_type), allocatable, intent(out) :: error
      call totals_cases(error, "on ratio3 deferred const")
   end subroutine test_totals_deferred_const

   subroutine test_totals_deferred_mass(error)
      type(error_type), allocatable, intent(out) :: error
      call totals_cases(error, "on ratio3 deferred mass")
   end subroutine test_totals_deferred_mass

   subroutine test_budget_off(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "off")
   end subroutine test_budget_off

   subroutine test_budget_off_const(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "off const")
   end subroutine test_budget_off_const

   subroutine test_budget_off_ratio3(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "off ratio3")
   end subroutine test_budget_off_ratio3

   subroutine test_budget_on(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on")
   end subroutine test_budget_on

   subroutine test_budget_on_const(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on const")
   end subroutine test_budget_on_const

   subroutine test_budget_on_mass(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on mass")
   end subroutine test_budget_on_mass

   subroutine test_budget_on_ratio3(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on ratio3")
   end subroutine test_budget_on_ratio3

   subroutine test_budget_on_ratio3_const(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on ratio3 const")
   end subroutine test_budget_on_ratio3_const

   subroutine test_budget_on_ratio3_mass(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on ratio3 mass")
   end subroutine test_budget_on_ratio3_mass

   subroutine test_budget_on_deferred(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on ratio3 deferred")
   end subroutine test_budget_on_deferred

   subroutine test_budget_off_deferred(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "off ratio3 deferred")
   end subroutine test_budget_off_deferred

   subroutine test_budget_sis2(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on sis2")
   end subroutine test_budget_sis2

   subroutine test_budget_sis2_ratio3(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on sis2 ratio3")
   end subroutine test_budget_sis2_ratio3

   subroutine test_budget_cice(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on cice")
   end subroutine test_budget_cice

   subroutine test_budget_cice_ratio3(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on cice ratio3")
   end subroutine test_budget_cice_ratio3

   subroutine test_budget_cice_deferred(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_case(error, "on cice ratio3 deferred")
   end subroutine test_budget_cice_deferred

   subroutine test_on_is_off(error)
      !! No ice: temperature and salinity after ten steps are the same bits with the component set off and
      !! on, and in both `Q_heat` / `Q_salt` are still exactly what the last call gave.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      character(len=3), parameter :: LABELS(2) = [character(len=3) :: "off", "on"]
      real(c_double) :: q(NX, NY), s(NX, NY)
      real(wp), allocatable :: tt(:, :, :), ss(:, :, :)
      integer(c_int) :: status
      integer :: k, n, ng
      logical :: same

      do k = 1, 2
         call open_model(error, trim(LABELS(k)), handle, h)
         do n = 1, 2
            if (allocated(error)) exit
            call external_flux(n, q, s)
            call give_flux(error, handle, q, s)
            if (allocated(error)) exit
            status = rdb_ocean_step(handle, 5_c_int)
            call check(error, status == OCEAN_STATUS_OK, "step")
         end do
         if (.not. allocated(error)) then
            status = rdb_ocean_refresh_host(handle)
            ng = h%grid%nghost
            same = all(h%state%surface_flux%Q_heat(ng + 1:ng + NX, ng + 1:ng + NY) == q) .and. &
                   all(h%state%surface_flux%Q_salt(ng + 1:ng + NX, ng + 1:ng + NY) == s)
            call check(error, same, trim(LABELS(k))//": the flux holds bit for bit")
         end if
         if (.not. allocated(error)) then
            associate (ms => h%state%multilayer)
               if (k == 1) then
                  tt = ms%tracers(ms%idx_temperature)%c
                  ss = ms%tracers(ms%idx_salinity)%c
               else
                  same = all(ms%tracers(ms%idx_temperature)%c == tt) .and. &
                         all(ms%tracers(ms%idx_salinity)%c == ss)
                  call check(error, same, "the component set changes no bit without ice")
               end if
            end associate
         end if
         status = rdb_ocean_destroy(handle)
         if (allocated(error)) return
      end do
   end subroutine test_on_is_off

   subroutine warm(error, label, by_call, temp)
      !! Temperature of the physical cells after five steps of `label` under a uniform 50 W/m^2: given by the
      !! setter, or configured. A configured flux also fills the ghosts beyond a wall, the setter does not.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      logical, intent(in) :: by_call
      real(wp), allocatable, intent(out) :: temp(:, :, :)
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      real(c_double) :: q(NX, NY)
      integer(c_int) :: status
      integer :: ng

      q = 50.0_c_double
      call open_model(error, label, handle, h)
      if (.not. allocated(error) .and. by_call) then
         status = rdb_ocean_set_heat_flux(handle, q, int(NX, c_int), int(NY, c_int))
         call check(error, status == OCEAN_STATUS_OK, label//": set_heat_flux")
      end if
      if (.not. allocated(error)) then
         status = rdb_ocean_step(handle, 5_c_int)
         call check(error, status == OCEAN_STATUS_OK, label//": step")
      end if
      if (.not. allocated(error)) then
         status = rdb_ocean_refresh_host(handle)
         ng = h%grid%nghost
         temp = h%state%multilayer%tracers(h%state%multilayer%idx_temperature)%c(ng + 1:ng + NX, ng + 1:ng + NY, :)
      end if
      status = rdb_ocean_destroy(handle)
   end subroutine warm

   subroutine test_shortwave_net_heat(error)
      !! `sw_source = "net_heat"`: the setter's 50 W/m^2 gives the bits of a configured `q_heat = 50`, with the
      !! component set off and on, and not those of the run without penetration.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: given(:, :, :), configured(:, :, :), opaque(:, :, :)
      character(len=3), parameter :: LABELS(2) = [character(len=3) :: "off", "on"]
      integer :: k

      do k = 1, 2
         call warm(error, trim(LABELS(k))//" pen", .true., given)
         if (allocated(error)) return
         call warm(error, trim(LABELS(k))//" pen uniform", .false., configured)
         if (allocated(error)) return
         call warm(error, trim(LABELS(k)), .true., opaque)
         if (allocated(error)) return
         call check(error, all(given == configured), trim(LABELS(k))//": given equals configured")
         if (allocated(error)) return
         call check(error, any(given /= opaque), trim(LABELS(k))//": the given flux penetrates")
         if (allocated(error)) return
      end do
   end subroutine test_shortwave_net_heat

   subroutine test_shortwave_q_sw(error)
      !! `sw_source = "q_sw"` and no shortwave in the model: none of the setter's flux penetrates,
      !! and the surface layer, at rest and uniform before, is warmer in every cell.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: given(:, :, :), opaque(:, :, :)

      call warm(error, "on pen qsw", .true., given)
      if (allocated(error)) return
      call warm(error, "on", .true., opaque)
      if (allocated(error)) return
      call check(error, all(given == opaque), "q_sw: the given flux stays in the surface layer")
      if (allocated(error)) return
      call check(error, all(given(:, :, size(given, 3)) > -1.0_wp), "q_sw: the surface layer warms")
   end subroutine test_shortwave_q_sw

   subroutine test_repeat(error)
      !! Two identical calls in a row, before the first step and after four: the second changes no bit of the
      !! net fluxes or of the caller's components.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      character(len=15), parameter :: LABELS(3) = [character(len=15) :: "on const mass", "on sis2", "on cice ratio3"]
      real(c_double) :: q(NX, NY), s(NX, NY)
      real(wp), allocatable :: net_q(:, :), net_s(:, :), net_st(:, :), own_q(:, :), own_s(:, :)
      integer(c_int) :: status
      integer :: k, n
      logical :: same

      do k = 1, 3
         call open_model(error, trim(LABELS(k)), handle, h)
         do n = 1, 2
            if (allocated(error)) exit
            call external_flux(n, q, s)
            call give_flux(error, handle, q, s)
            if (allocated(error)) exit
            call pull(h)
            net_q = h%state%surface_flux%Q_heat
            net_s = h%state%surface_flux%Q_salt
            net_st = h%state%surface_flux%Q_salt_tracer
            own_q = h%state%surface_flux%heat_added
            own_s = h%state%surface_flux%salt_flux
            call give_flux(error, handle, q, s)
            if (allocated(error)) exit
            call pull(h)
            same = all(h%state%surface_flux%Q_heat == net_q) .and. all(h%state%surface_flux%Q_salt == net_s) .and. &
                   all(h%state%surface_flux%Q_salt_tracer == net_st) .and. &
                   all(h%state%surface_flux%heat_added == own_q) .and. all(h%state%surface_flux%salt_flux == own_s)
            call check(error, same, trim(LABELS(k))//": a repeated call changes nothing")
            if (allocated(error)) exit
            status = rdb_ocean_step(handle, 4_c_int)
            call check(error, status == OCEAN_STATUS_OK, "step")
         end do
         status = rdb_ocean_destroy(handle)
         if (allocated(error)) return
      end do
   end subroutine test_repeat

   subroutine pull(h)
      !! Device -> host of the net fluxes and of the caller's components.
      type(ocean_handle_t), pointer, intent(in) :: h
      !$omp target update from(h%state%surface_flux%Q_heat, h%state%surface_flux%Q_salt)
      if (allocated(h%state%surface_flux%Q_salt_tracer)) then
         !$omp target update from(h%state%surface_flux%Q_salt_tracer)
      end if
      ! The components exist only with `enable_components`.
      if (allocated(h%state%surface_flux%heat_added)) then
         !$omp target update from(h%state%surface_flux%heat_added, h%state%surface_flux%salt_flux)
      end if
   end subroutine pull

   subroutine test_zero_flux(error)
      !! An all-zero flux leaves the deposit latches alone (no configured flux: the run is unchanged); a
      !! non-zero one sets each, heat and salt separately.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      real(c_double) :: q(NX, NY), s(NX, NY), zero(NX, NY)
      integer(c_int) :: status

      zero = 0.0_c_double
      call external_flux(1, q, s)
      call open_model(error, "off", handle, h)
      if (.not. allocated(error)) call give_flux(error, handle, zero, zero)
      if (.not. allocated(error)) then
         call check(error,.not. (h%state%surface_flux%has_heat .or. h%state%surface_flux%has_salt), &
                    "a zero flux switches nothing on")
      end if
      if (.not. allocated(error)) call give_flux(error, handle, q, zero)
      if (.not. allocated(error)) then
         call check(error, h%state%surface_flux%has_heat .and. .not. h%state%surface_flux%has_salt, &
                    "a heat flux switches the heat deposit on, not the salt's")
      end if
      status = rdb_ocean_destroy(handle)
   end subroutine test_zero_flux

   subroutine expect_refusal(error, handle, h, what, heat_bad, salt_bad)
      !! Both setters return the expected status; a refused one changes no bit.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr), intent(in) :: handle
      type(ocean_handle_t), pointer, intent(in) :: h
      character(len=*), intent(in) :: what
      logical, intent(in) :: heat_bad, salt_bad
      real(c_double) :: q(NX, NY), s(NX, NY)
      real(wp), allocatable :: before(:, :)
      integer(c_int) :: status

      call external_flux(2, q, s)
      !$omp target update from(h%state%surface_flux%Q_heat)
      before = h%state%surface_flux%Q_heat
      status = rdb_ocean_set_heat_flux(handle, q, int(NX, c_int), int(NY, c_int))
      call check(error, status == merge(OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_OK, heat_bad), what//": heat status")
      if (allocated(error)) return
      !$omp target update from(h%state%surface_flux%Q_heat)
      call check(error, all(h%state%surface_flux%Q_heat == before) .eqv. heat_bad, what//": Q_heat")
      if (allocated(error)) return
      !$omp target update from(h%state%surface_flux%Q_salt)
      before = h%state%surface_flux%Q_salt
      status = rdb_ocean_set_salt_flux(handle, s, int(NX, c_int), int(NY, c_int))
      call check(error, status == merge(OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_OK, salt_bad), what//": salt status")
      if (allocated(error)) return
      !$omp target update from(h%state%surface_flux%Q_salt)
      call check(error, all(h%state%surface_flux%Q_salt == before) .eqv. salt_bad, what//": Q_salt")
   end subroutine expect_refusal

   subroutine expect_no_op(error, handle, h, what)
      !! An all-zero flux is accepted by both setters and changes no bit.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr), intent(in) :: handle
      type(ocean_handle_t), pointer, intent(in) :: h
      character(len=*), intent(in) :: what
      real(wp), allocatable :: q0(:, :), s0(:, :), qc0(:, :), sc0(:, :)
      real(c_double) :: zero(NX, NY)
      logical :: components, same

      zero = 0.0_c_double
      ! The components exist only with `enable_components`; with it off only the net fluxes are compared.
      components = allocated(h%state%surface_flux%heat_added)
      call pull(h)
      q0 = h%state%surface_flux%Q_heat
      s0 = h%state%surface_flux%Q_salt
      if (components) then
         qc0 = h%state%surface_flux%heat_added
         sc0 = h%state%surface_flux%salt_flux
      end if
      call give_flux(error, handle, zero, zero)
      if (allocated(error)) return
      call pull(h)
      associate (sf => h%state%surface_flux)
         same = all(sf%Q_heat == q0) .and. all(sf%Q_salt == s0)
         if (components) same = same .and. all(sf%heat_added == qc0) .and. all(sf%salt_flux == sc0)
      end associate
      call check(error, same, what//": a zero flux changes nothing")
   end subroutine expect_no_op

   subroutine expect_zero_refused(error, handle, what)
      !! An all-zero flux that would have to replace a configured one is refused.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr), intent(in) :: handle
      character(len=*), intent(in) :: what
      real(c_double) :: zero(NX, NY)
      integer(c_int) :: status_q, status_s

      zero = 0.0_c_double
      status_q = rdb_ocean_set_heat_flux(handle, zero, int(NX, c_int), int(NY, c_int))
      status_s = rdb_ocean_set_salt_flux(handle, zero, int(NX, c_int), int(NY, c_int))
      call check(error, status_q == OCEAN_STATUS_ERR_SETUP .and. status_s == OCEAN_STATUS_ERR_SETUP, &
                 what//": a zero flux cannot replace the configured one")
   end subroutine expect_zero_refused

   subroutine test_refused(error)
      !! Sea ice without the component set refuses both fluxes, and so does a run without thermodynamics;
      !! a heat (salt) file refuses that one only; a wrong shape either.  An all-zero flux passes and
      !! changes nothing, except where it would replace a configured flux.  The file switches are set by
      !! hand on a model that is not stepped.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      real(c_double) :: q(NX, NY), s(NX, NY)
      integer(c_int) :: status

      call open_model(error, "off sis2", handle, h)
      if (.not. allocated(error)) then
         status = rdb_ocean_step(handle, 2_c_int)
         call check(error, status == OCEAN_STATUS_OK, "step")
      end if
      if (.not. allocated(error)) call expect_refusal(error, handle, h, "ice, components off", .true., .true.)
      if (.not. allocated(error)) then
         call check(error, any(h%state%surface_flux%Q_heat /= 0.0_wp) .and. &
                    any(h%state%surface_flux%Q_salt /= 0.0_wp), "the ice has a share to lose")
      end if
      if (.not. allocated(error)) call expect_no_op(error, handle, h, "ice, components off")
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return

      call open_model(error, "off sis2 const", handle, h)
      if (.not. allocated(error)) call expect_zero_refused(error, handle, "ice, components off")
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return

      ! (With the component set on, the configuration itself is refused.)
      call open_model(error, "off isothermo", handle, h)
      if (.not. allocated(error)) call expect_refusal(error, handle, h, "no thermodynamics", .true., .true.)
      if (.not. allocated(error)) call expect_no_op(error, handle, h, "no thermodynamics")
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return

      call external_flux(1, q, s)
      call open_model(error, "on", handle, h)
      if (.not. allocated(error)) then
         status = rdb_ocean_set_heat_flux(handle, q, int(NX - 1, c_int), int(NY, c_int))
         call check(error, status == OCEAN_STATUS_ERR_BAD_SHAPE, "heat: wrong shape")
      end if
      if (.not. allocated(error)) then
         status = rdb_ocean_set_salt_flux(handle, s, int(NX, c_int), int(NY - 1, c_int))
         call check(error, status == OCEAN_STATUS_ERR_BAD_SHAPE, "salt: wrong shape")
      end if
#ifndef RDB_NO_NETCDF
      if (.not. allocated(error)) then
         h%state%data_forcing%id_heat = 1
         call expect_refusal(error, handle, h, "heat file", .true., .false.)
         h%state%data_forcing%id_heat = 0
      end if
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return

      call open_model(error, "on", handle, h)
      if (.not. allocated(error)) then
         h%state%data_forcing%id_salt = 1
         call expect_refusal(error, handle, h, "salt file", .false., .true.)
         h%state%data_forcing%id_salt = 0
      end if
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return

      call open_model(error, "on", handle, h)
      if (.not. allocated(error)) then
         ! What the files would have written.
         h%state%surface_flux%heat_added = 3.0_wp
         h%state%surface_flux%salt_flux = 0.01_wp
         !$omp target update to(h%state%surface_flux%heat_added, h%state%surface_flux%salt_flux)
         h%state%data_forcing%id_heat = 1
         h%state%data_forcing%id_salt = 1
         call expect_no_op(error, handle, h, "files")
         h%state%data_forcing%id_heat = 0
         h%state%data_forcing%id_salt = 0
      end if
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return

      call open_model(error, "on const", handle, h)
      if (.not. allocated(error)) then
         h%state%data_forcing%id_heat = 1
         h%state%data_forcing%id_salt = 1
         call expect_zero_refused(error, handle, "files")
         h%state%data_forcing%id_heat = 0
         h%state%data_forcing%id_salt = 0
      end if
#endif
      status = rdb_ocean_destroy(handle)
   end subroutine test_refused

   subroutine test_non_finite(error)
      !! One NaN or infinity refuses the whole flux and leaves nothing behind for the next good one.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      character(len=3), parameter :: LABELS(2) = [character(len=3) :: "off", "on"]
      real(c_double) :: q(NX, NY), s(NX, NY), bad(NX, NY), worse(2)
      integer(c_int) :: status_q, status_s, status
      integer :: k, n, ng
      logical :: same

      worse(1) = ieee_value(1.0_c_double, ieee_quiet_nan)
      worse(2) = ieee_value(1.0_c_double, ieee_positive_inf)
      do k = 1, 2
         call open_model(error, trim(LABELS(k)), handle, h)
         do n = 1, 2
            if (allocated(error)) exit
            call external_flux(n, q, s)
            bad = q
            bad(5, 4) = worse(n)
            status_q = rdb_ocean_set_heat_flux(handle, bad, int(NX, c_int), int(NY, c_int))
            status_s = rdb_ocean_set_salt_flux(handle, bad, int(NX, c_int), int(NY, c_int))
            call check(error, status_q == OCEAN_STATUS_ERR_SETUP .and. status_s == OCEAN_STATUS_ERR_SETUP, &
                       trim(LABELS(k))//": a non-finite flux is refused")
            if (allocated(error)) exit
            if (n == 1) then
               call check(error,.not. (h%state%surface_flux%has_heat .or. h%state%surface_flux%has_salt), &
                          trim(LABELS(k))//": a refused flux switches nothing on")
               if (allocated(error)) exit
            end if
            call give_flux(error, handle, q, s)
            if (allocated(error)) exit
            ng = h%grid%nghost
            !$omp target update from(h%state%surface_flux%Q_heat, h%state%surface_flux%Q_salt)
            ! `Q_heat` takes the new flux as new minus old: equal to round-off.
            same = all(abs(h%state%surface_flux%Q_heat(ng + 1:ng + NX, ng + 1:ng + NY) - q) <= &
                       4.0_wp*epsilon(1.0_wp)*abs(q)) .and. &
               all(abs(h%state%surface_flux%Q_salt(ng + 1:ng + NX, ng + 1:ng + NY) - s) <= &
                   4.0_wp*epsilon(1.0_wp)*abs(s))
            call check(error, same, trim(LABELS(k))//": the next good flux arrives whole")
            if (allocated(error)) exit
            status = rdb_ocean_step(handle, 1_c_int)
            call check(error, status == OCEAN_STATUS_OK, "step")
         end do
         status = rdb_ocean_destroy(handle)
         if (allocated(error)) return
      end do
   end subroutine test_non_finite

end module test_ocean_api_heat_salt_flux
