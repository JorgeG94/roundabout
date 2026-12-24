!! `rdb_ocean_set_wind` under moving sea ice, through the C API: the caller gives the atmosphere's WIND
!! stress; the ocean must consume `(1 - a) wind + ice drag`, wind weighted once and drag once, however
!! often the setter is called. The expected blend is built here on the host, from the pulled ice state.
!!
!! Cases (`sis2`: SIS2-derived ice, `cdyn`: the same with the CICE port's C-grid EVP, `cice`: CICE scheme):
!!   * `blend_*`      the stress right after each call, a wind that changes from call to call.
!!   * `set_once_*`   one call holds: later steps keep blending that wind, not the configured one.
!!   * `repeat_*`     a second identical call changes nothing, ghost faces included. `repeat_wet_ghosts`:
!!                    SIS2-derived ice with `mask_wall_velocity = false`, whose wall ghosts carry ice.
!!   * `no_moving_ice` no ice, or ice that does not move: the stress IS the wind, bit for bit.
!!   * `ice_free`     moving-ice slot without ice: the run equals the one without ice dynamics.
!!   * `own_wind_source` bulk forcing or a stress file on: the ice's wind is left alone.
module test_ocean_api_wind_ice
   use, intrinsic :: iso_c_binding, only: c_double, c_int, c_null_ptr, c_ptr
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_handle, only: ocean_handle_t, handle_check, HANDLE_OK
   use rdb_ocean_api, only: rdb_ocean_create_from_string, rdb_ocean_step, rdb_ocean_destroy, &
                            rdb_ocean_set_wind
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   implicit none
   private

   public :: collect_ocean_api_wind_ice_tests

   integer, parameter :: NX = 12, NY = 10
   character(len=*), parameter :: NL = new_line("a")

contains

   subroutine collect_ocean_api_wind_ice_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("blend_sis2", test_blend_sis2), &
                  new_unittest("blend_cdyn", test_blend_cdyn), &
                  new_unittest("blend_cice", test_blend_cice), &
                  new_unittest("set_once_sis2", test_once_sis2), &
                  new_unittest("set_once_cice", test_once_cice), &
                  new_unittest("repeat_sis2", test_repeat_sis2), &
                  new_unittest("repeat_cdyn", test_repeat_cdyn), &
                  new_unittest("repeat_cice", test_repeat_cice), &
                  new_unittest("repeat_wet_ghosts", test_repeat_wet_ghosts), &
                  new_unittest("no_moving_ice", test_no_moving_ice), &
                  new_unittest("ice_free", test_ice_free), &
                  new_unittest("own_wind_source", test_own_wind_source) &
                  ]
   end subroutine collect_ocean_api_wind_ice_tests

   function ice_nml(label) result(nml)
      !! A closed 12 x 10 high-latitude basin.  `label`: `none` (no ice), `still` (SIS2-derived ice,
      !! `dynamics = false`), `sis2`, `cdyn`, `cice`; a `_zero` suffix seeds no ice, a `_wet` suffix sets
      !! `mask_wall_velocity = false`.  The configured wind stress is a small constant, so losing the
      !! API's wind shows.
      character(len=*), intent(in) :: label
      character(len=:), allocatable :: nml, scheme

      scheme = label
      if (index(label, "_") > 0) scheme = label(1:index(label, "_") - 1)
      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[time]"//NL//"t_end = 86400.0"//NL//"dt_fixed = 600.0"//NL// &
            'start_date = "2000-01-01"'//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 3"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[tracer]"//NL//"initial_temperature = -1.0"//NL//"initial_salinity = 34.0"//NL// &
            "T_init_surface = -1.0"//NL//"T_init_bottom = -1.0"//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL// &
            "[grid]"//NL//"nx = 12"//NL//"ny = 10"//NL//"nghost = 3"//NL//"dx = 0.25"//NL//"dy = 0.25"//NL// &
            "[ocean.grid]"//NL//'grid_config = "spherical"'//NL//"lon_west = 20.0"//NL// &
            "lat_south = 70.0"//NL//"rad_earth = 6.371e6"//NL//'coriolis_scheme = "planetary"'//NL// &
            "[physics]"//NL//"wind_stress_x = 0.01"//NL//"wind_stress_y = 0.0"//NL// &
            "[vcoord]"//NL//'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = 100.0"//NL// &
            "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL//"enable_components = true"//NL// &
            "[output]"//NL//"output_to_file = false"//NL// &
            "[ocean.bc]"//NL//'west = "wall"'//NL//'east = "wall"'//NL// &
            'south = "wall"'//NL//'north = "wall"'//NL
      if (index(label, "_wet") > 0) nml = nml//"mask_wall_velocity = false"//NL
      if (scheme == "none") return
      nml = nml//"[ocean.ice]"//NL//"enable = true"//NL//"ncat = 5"//NL//"transport = true"//NL
      if (scheme == "still") then
         nml = nml//"dynamics = false"//NL
      else
         nml = nml//"dynamics = true"//NL
      end if
      select case (scheme)
      case ("still", "sis2")
         continue
      case ("cdyn")
         nml = nml//"[ocean.ice_dyn]"//NL//'dyn_scheme = "cice_c"'//NL//"ndte = 40"//NL// &
               "[ocean.ice_ridge]"//NL//"kstrength = 0"//NL
      case ("cice")
         nml = nml//'scheme = "cice"'//NL//"nilyr = 4"//NL//"hfreeze = 10.0"//NL// &
               "[ocean.ice_thermo]"//NL//"update_ocn_f = true"//NL// &
               "[ocean.ice_dyn]"//NL//'advection = "upwind"'//NL//"ndte = 40"//NL// &
               "[ocean.ice_atm]"//NL//"uni_tas = 255.0"//NL//"uni_rlds = 170.0"//NL// &
               "uni_uas = 10.0"//NL//"uni_vas = 0.0"//NL
      case default
         error stop "test_ocean_api_wind_ice: unknown case"
      end select
      if (index(label, "_zero") > 0) then
         nml = nml//"[ocean.ice_ic]"//NL//'conc_config = "zero"'//NL
      else
         nml = nml//"[ocean.ice_ic]"//NL//'conc_config = "uniform"'//NL//"h_ice = 1.0"//NL// &
               "conc = 0.6"//NL//"h_snow = 0.1"//NL//"t_ice = -8.0"//NL
      end if
   end function ice_nml

   subroutine open_model(error, label, handle, h)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      type(c_ptr), intent(out) :: handle
      type(ocean_handle_t), pointer, intent(out) :: h
      character(len=:), allocatable :: nml
      integer(c_int) :: status

      nml = ice_nml(label)
      h => null()
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, label//": the model must build")
      if (allocated(error)) return
      call check(error, handle_check(handle, h) == HANDLE_OK, label//": live handle")
   end subroutine open_model

   subroutine set_wind(error, handle, n, tx, ty)
      !! Give the model wind number `n` (it varies in x, y and `n`) and return it.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr), intent(in) :: handle
      integer, intent(in) :: n
      real(c_double), intent(out) :: tx(NX + 1, NY), ty(NX, NY + 1)
      integer(c_int) :: status
      integer :: i, j

      do j = 1, NY
         do i = 1, NX + 1
            tx(i, j) = 0.20_wp + 0.004_wp*real(i, wp) - 0.003_wp*real(j, wp) + 0.02_wp*real(n, wp)
         end do
      end do
      do j = 1, NY + 1
         do i = 1, NX
            ty(i, j) = -0.05_wp + 0.002_wp*real(i, wp) + 0.004_wp*real(j, wp) - 0.01_wp*real(n, wp)
         end do
      end do
      status = rdb_ocean_set_wind(handle, tx, ty, int(NX, c_int), int(NY, c_int))
      call check(error, status == OCEAN_STATUS_OK, "set_wind")
   end subroutine set_wind

   subroutine pull(h)
      !! Device -> host of what the blend reads and writes.
      type(ocean_handle_t), pointer, intent(in) :: h
      !$omp target update from(h%state%surface_stress%tau_x, h%state%surface_stress%tau_y)
      !$omp target update from(h%state%surface_stress%stress_mag)
      if (.not. h%state%ice%enable) return
      !$omp target update from(h%state%ice%tau_a_x, h%state%ice%tau_a_y)
      !$omp target update from(h%state%ice%fxoc, h%state%ice%fyoc)
      !$omp target update from(h%state%ice%part_size, h%state%ice%aice)
      if (h%state%ice%dync%is_init) then
         !$omp target update from(h%state%ice%dync%w%strocnxE, h%state%ice%dync%w%strocnyN)
      end if
   end subroutine pull

   subroutine face_blend(h, i0, j0, i1, j1, fx, wind, tau, drag)
      !! `(1 - a) wind + drag` at the face between cells `(i0, j0)` and `(i1, j1)`, from pulled host arrays.
      !! C-grid EVP: `a` is the wet-area-weighted mean of `aice` and the drag is minus the stress on the ice
      !! per cell area; else `a` is the plain mean of the category sum and the drag `a` times the stress per
      !! ice area.
      type(ocean_handle_t), pointer, intent(in) :: h
      integer, intent(in) :: i0, j0, i1, j1
      logical, intent(in) :: fx
         !! An x face (else a y face).
      real(wp), intent(in) :: wind
      real(wp), intent(out) :: tau, drag
      real(wp) :: a, w0, w1

      associate (ice => h%state%ice, cm => h%state%ice_cgrid)
         if (ice%dync%is_init) then
            w0 = cm%hm(i0, j0)*cm%tarea(i0, j0)
            w1 = cm%hm(i1, j1)*cm%tarea(i1, j1)
            a = (w0*ice%aice(i0, j0) + w1*ice%aice(i1, j1))/(w0 + w1)
            drag = -merge(ice%dync%w%strocnxE(i0, j0), ice%dync%w%strocnyN(i0, j0), fx)
         else
            a = 0.5_wp*(min(1.0_wp, sum(ice%part_size(i0, j0, 1:ice%ncat))) + &
                        min(1.0_wp, sum(ice%part_size(i1, j1, 1:ice%ncat))))
            drag = a*merge(ice%fxoc(i1, j0), ice%fyoc(i0, j1), fx)
         end if
      end associate
      tau = (1.0_wp - a)*wind + drag
   end subroutine face_blend

   subroutine compare_blend(h, tx, ty, worst, worst_wind, worst_mag, scale, dragmax)
      !! Largest departures from the host-built blend of the wind `tx`, `ty` over the open faces: of the
      !! consumed stress, of the wind the ice is handed, and of `stress_mag`.
      type(ocean_handle_t), pointer, intent(in) :: h
      real(c_double), intent(in) :: tx(NX + 1, NY), ty(NX, NY + 1)
      real(wp), intent(out) :: worst, worst_wind, worst_mag, scale, dragmax
      real(wp) :: tau, drag
      integer :: i, j, ng, ii, jj

      call pull(h)
      ng = h%grid%nghost
      worst = 0.0_wp
      worst_wind = 0.0_wp
      worst_mag = 0.0_wp
      dragmax = 0.0_wp
      scale = maxval(abs(tx))
      associate (ss => h%state%surface_stress, ice => h%state%ice)
         do j = 1, NY
            do i = 2, NX
               ii = ng + i
               jj = ng + j
               call face_blend(h, ii - 1, jj, ii, jj, .true., tx(i, j), tau, drag)
               worst = max(worst, abs(ss%tau_x(ii, jj) - tau))
               worst_wind = max(worst_wind, abs(ice%tau_a_x(ii, jj) - tx(i, j)))
               dragmax = max(dragmax, abs(drag))
            end do
         end do
         do j = 2, NY
            do i = 1, NX
               ii = ng + i
               jj = ng + j
               call face_blend(h, ii, jj - 1, ii, jj, .false., ty(i, j), tau, drag)
               worst = max(worst, abs(ss%tau_y(ii, jj) - tau))
               worst_wind = max(worst_wind, abs(ice%tau_a_y(ii, jj) - ty(i, j)))
            end do
         end do
         do jj = ng + 1, ng + NY
            do ii = ng + 1, ng + NX
               tau = sqrt((0.5_wp*(ss%tau_x(ii, jj) + ss%tau_x(ii + 1, jj)))**2 + &
                          (0.5_wp*(ss%tau_y(ii, jj) + ss%tau_y(ii, jj + 1)))**2)
               worst_mag = max(worst_mag, abs(ss%stress_mag(ii, jj) - tau))
            end do
         end do
      end associate
   end subroutine compare_blend

   subroutine blend_case(error, label)
      !! A new wind before the first step and before most later ones (not the fourth).  The stress the next
      !! step consumes is the host-built blend; the ice is handed the wind itself.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      real(c_double) :: tx(NX + 1, NY), ty(NX, NY + 1)
      real(wp) :: worst, worst_wind, worst_mag, scale, dragmax
      integer(c_int) :: status
      integer :: n

      call open_model(error, label, handle, h)
      dragmax = 0.0_wp
      scale = 1.0_wp
      do n = 1, 7
         if (allocated(error)) exit
         if (n /= 4) then
            call set_wind(error, handle, n, tx, ty)
            if (allocated(error)) exit
            call compare_blend(h, tx, ty, worst, worst_wind, worst_mag, scale, dragmax)
            write (*, '(a,i0,a,5es10.3)') "  "//label//" call ", n, ": worst blend, ice wind, |tau|; wind, drag", &
               worst, worst_wind, worst_mag, scale, dragmax
            call check(error, worst <= 1.0e-12_wp*scale, label//": the ocean stress is (1 - a) wind + ice drag")
            if (allocated(error)) exit
            call check(error, worst_wind == 0.0_wp, label//": the ice is handed the wind itself")
            if (allocated(error)) exit
            call check(error, worst_mag <= 1.0e-12_wp*scale, label//": stress_mag is that of the blend")
            if (allocated(error)) exit
         end if
         status = rdb_ocean_step(handle, 1_c_int)
         call check(error, status == OCEAN_STATUS_OK, label//": step")
      end do
      if (.not. allocated(error)) then
         call check(error, dragmax > 0.05_wp*scale, label//": the ice moves and its drag reaches the ocean")
      end if
      if (.not. allocated(error)) then
         call check(error, h%warned_cice_wind .eqv. label == "cice", label//": warned if the ice ignores the wind")
      end if
      status = rdb_ocean_destroy(handle)
   end subroutine blend_case

   subroutine once_case(error, label)
      !! One call before the first step.  After every later step the stress is still a blend of THAT wind: the
      !! ice step's own blend uses the concentration before transport, hence the loose bound; falling back
      !! to the configured wind (20 times smaller) would miss by `(1 - a)` of the wind, about 0.4.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      real(c_double) :: tx(NX + 1, NY), ty(NX, NY + 1)
      real(wp) :: worst, worst_wind, worst_mag, scale, dragmax
      integer(c_int) :: status
      integer :: n

      call open_model(error, label, handle, h)
      if (.not. allocated(error)) call set_wind(error, handle, 1, tx, ty)
      do n = 1, 4
         if (allocated(error)) exit
         status = rdb_ocean_step(handle, 1_c_int)
         call check(error, status == OCEAN_STATUS_OK, label//": step")
         if (allocated(error)) exit
         call compare_blend(h, tx, ty, worst, worst_wind, worst_mag, scale, dragmax)
         call check(error, worst_wind == 0.0_wp, label//": the wind of the one call holds")
         if (allocated(error)) exit
         call check(error, worst <= 0.1_wp*scale, label//": later steps blend the wind of the one call")
      end do
      status = rdb_ocean_destroy(handle)
   end subroutine once_case

   subroutine repeat_case(error, label)
      !! Two identical calls in a row, before the first step and after three: the second changes no bit of the
      !! stress, ghost faces included.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      real(c_double) :: tx(NX + 1, NY), ty(NX, NY + 1)
      real(wp), allocatable :: ax(:, :), ay(:, :), am(:, :)
      integer(c_int) :: status
      integer :: n
      real(wp) :: change
      logical :: same

      call open_model(error, label, handle, h)
      do n = 1, 2
         if (allocated(error)) exit
         call set_wind(error, handle, n, tx, ty)
         if (allocated(error)) exit
         call pull(h)
         ax = h%state%surface_stress%tau_x
         ay = h%state%surface_stress%tau_y
         am = h%state%surface_stress%stress_mag
         call set_wind(error, handle, n, tx, ty)
         if (allocated(error)) exit
         call pull(h)
         same = all(h%state%surface_stress%tau_x == ax) .and. all(h%state%surface_stress%tau_y == ay) .and. &
                all(h%state%surface_stress%stress_mag == am)
         change = max(maxval(abs(h%state%surface_stress%tau_x - ax)), maxval(abs(h%state%surface_stress%tau_y - ay)))
         write (*, '(a,i0,a,es10.3)') "  "//label//" repeat ", n, ": largest change of the stress", change
         call check(error, same, label//": a repeated call changes nothing")
         if (allocated(error)) exit
         status = rdb_ocean_step(handle, 3_c_int)
         call check(error, status == OCEAN_STATUS_OK, label//": step")
      end do
      status = rdb_ocean_destroy(handle)
   end subroutine repeat_case

   subroutine test_blend_sis2(error)
      type(error_type), allocatable, intent(out) :: error
      call blend_case(error, "sis2")
   end subroutine test_blend_sis2

   subroutine test_blend_cdyn(error)
      type(error_type), allocatable, intent(out) :: error
      call blend_case(error, "cdyn")
   end subroutine test_blend_cdyn

   subroutine test_blend_cice(error)
      type(error_type), allocatable, intent(out) :: error
      call blend_case(error, "cice")
   end subroutine test_blend_cice

   subroutine test_once_sis2(error)
      type(error_type), allocatable, intent(out) :: error
      call once_case(error, "sis2")
   end subroutine test_once_sis2

   subroutine test_once_cice(error)
      type(error_type), allocatable, intent(out) :: error
      call once_case(error, "cice")
   end subroutine test_once_cice

   subroutine test_repeat_sis2(error)
      type(error_type), allocatable, intent(out) :: error
      call repeat_case(error, "sis2")
   end subroutine test_repeat_sis2

   subroutine test_repeat_cdyn(error)
      type(error_type), allocatable, intent(out) :: error
      call repeat_case(error, "cdyn")
   end subroutine test_repeat_cdyn

   subroutine test_repeat_cice(error)
      type(error_type), allocatable, intent(out) :: error
      call repeat_case(error, "cice")
   end subroutine test_repeat_cice

   subroutine test_repeat_wet_ghosts(error)
      type(error_type), allocatable, intent(out) :: error
      call repeat_case(error, "sis2_wet")
   end subroutine test_repeat_wet_ghosts

   subroutine test_no_moving_ice(error)
      !! No ice, and SIS2-derived ice with `dynamics = false`: the stress is the wind, before and after steps,
      !! bit for bit.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      character(len=5), parameter :: LABELS(2) = [character(len=5) :: "none", "still"]
      real(c_double) :: tx(NX + 1, NY), ty(NX, NY + 1)
      integer(c_int) :: status
      integer :: k, n, ng
      logical :: same

      do k = 1, 2
         call open_model(error, trim(LABELS(k)), handle, h)
         if (.not. allocated(error)) call set_wind(error, handle, 1, tx, ty)
         do n = 1, 3
            if (allocated(error)) exit
            call pull(h)
            ng = h%grid%nghost
            same = all(h%state%surface_stress%tau_x(ng + 1:ng + NX + 1, ng + 1:ng + NY) == tx) .and. &
                   all(h%state%surface_stress%tau_y(ng + 1:ng + NX, ng + 1:ng + NY + 1) == ty)
            call check(error, same, trim(LABELS(k))//": the stress is the wind")
            if (allocated(error)) exit
            status = rdb_ocean_step(handle, 1_c_int)
            call check(error, status == OCEAN_STATUS_OK, "step")
         end do
         status = rdb_ocean_destroy(handle)
         if (allocated(error)) return
      end do
   end subroutine test_no_moving_ice

   subroutine test_ice_free(error)
      !! No ice in the slot: with ice dynamics on, one call and three steps give the velocity and the stress of
      !! the run with them off, bit for bit.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      character(len=10), parameter :: LABELS(2) = [character(len=10) :: "still_zero", "sis2_zero"]
      real(c_double) :: tx(NX + 1, NY), ty(NX, NY + 1)
      real(wp), allocatable :: u(:, :, :), ax(:, :), am(:, :)
      integer(c_int) :: status
      integer :: k
      logical :: same

      do k = 1, 2
         call open_model(error, trim(LABELS(k)), handle, h)
         if (.not. allocated(error)) call set_wind(error, handle, 1, tx, ty)
         if (.not. allocated(error)) then
            status = rdb_ocean_step(handle, 3_c_int)
            call check(error, status == OCEAN_STATUS_OK, "step")
         end if
         if (.not. allocated(error)) then
            call pull(h)
            !$omp target update from(h%state%multilayer%u_face_x_layer)
            if (k == 1) then
               u = h%state%multilayer%u_face_x_layer
               ax = h%state%surface_stress%tau_x
               am = h%state%surface_stress%stress_mag
               call check(error, maxval(abs(u)) > 1.0e-4_wp, "the wind moves the water")
            else
               same = all(h%state%multilayer%u_face_x_layer == u) .and. &
                      all(h%state%surface_stress%tau_x == ax) .and. all(h%state%surface_stress%stress_mag == am)
               call check(error, same, "ice dynamics without ice changes nothing")
            end if
         end if
         status = rdb_ocean_destroy(handle)
         if (allocated(error)) return
      end do
   end subroutine test_ice_free

   subroutine test_own_wind_source(error)
      !! Bulk forcing, or a wind-stress file, rewrites the stress every step: the call then writes the ocean's
      !! stress alone, as without ice, and must not touch the wind the ice is handed.  The switches are set by
      !! hand on a live model that is not stepped, so no forcing file is needed.
      type(error_type), allocatable, intent(out) :: error
#ifndef RDB_NO_NETCDF
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      real(c_double) :: tx(NX + 1, NY), ty(NX, NY + 1)
      real(wp), allocatable :: ax(:, :)
      integer(c_int) :: status
      integer :: k, ng
      logical :: same

      call open_model(error, "sis2", handle, h)
      if (.not. allocated(error)) then
         ng = h%grid%nghost
         ax = h%state%ice%tau_a_x
      end if
      do k = 1, 3
         if (allocated(error)) exit
         h%state%bulk_forcing%enable = k == 1
         h%state%data_forcing%id_tau_x = merge(1, 0, k == 2)
         h%state%data_forcing%id_tau_y = merge(1, 0, k == 3)
         call set_wind(error, handle, k, tx, ty)
         if (allocated(error)) exit
         call pull(h)
         same = all(h%state%surface_stress%tau_x(ng + 1:ng + NX + 1, ng + 1:ng + NY) == tx)
         call check(error, same, "own source: the ocean stress is what was given")
         if (allocated(error)) exit
         call check(error, all(h%state%ice%tau_a_x == ax), "own source: the ice's wind is untouched")
      end do
      if (associated(h)) then
         h%state%bulk_forcing%enable = .false.
         h%state%data_forcing%id_tau_x = 0
         h%state%data_forcing%id_tau_y = 0
      end if
      status = rdb_ocean_destroy(handle)
#endif
   end subroutine test_own_wind_source

end module test_ocean_api_wind_ice
