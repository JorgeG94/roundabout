!! The diagnostics with MOM6 names (`rdb_ocean_diag_mom6`) against values worked out by hand, through
!! the registry on the device: a flat basin with a land cell, a column whose bed layer is vanished,
!! linear equation of state `rho = 1025 - T`.
module test_ocean_diag_mom6
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_quiet_nan, ieee_value
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use pic_types, only: dp
   use rdb_constants, only: wp, GRAVITY
   use rdb_grid, only: hgrid_t
   use rdb_ocean_diag_derived, only: apply_diag_selection, derived_catalog_requires, DERIVED_REQ_MEKE, &
                                     DERIVED_REQ_BBL, DERIVED_REQ_SW_CHL, DERIVED_REQ_QSW, &
                                     DERIVED_REQ_ICE_COMPONENTS, derived_catalog_size, derived_catalog_name
   use rdb_ocean_diag_fills, only: is_canonical_diag_name
   use rdb_ocean_metrics, only: metrics_fill_cartesian, metrics_finalize
   use rdb_ocean_state, only: ocean_state_t, ocean_state_enter_data, ocean_state_exit_data
   implicit none
   private

   public :: collect_ocean_diag_mom6_tests

   integer, parameter :: NX = 6, NY = 5, NZ = 3, NG = 2
   real(wp), parameter :: H0 = 10.0_wp, DEPTH = 30.0_wp, RHO0 = 1025.0_wp, P_LOAD = 1000.0_wp
   real(wp), parameter :: TEMP(NZ) = [1.0_wp, 2.0_wp, 4.0_wp]
      !! Layer temperatures, bed to surface.
   integer, parameter :: IL = 4, JL = 4
      !! The land cell.
   integer, parameter :: IV = 5, JV = 4
      !! The cell with a vanished bed layer.
   integer, parameter :: IC = 6, JC = 5
      !! A plain cell.
   real(wp), parameter :: TOL = 1.0e-9_wp
   logical, save :: comm_inited = .false.

contains

   subroutine collect_ocean_diag_mom6_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("mom6_water_column", test_water_column), &
                  new_unittest("mom6_sea_level", test_sea_level), &
                  new_unittest("mom6_surface_mass", test_surface_mass), &
                  new_unittest("mom6_faces_and_mixing", test_faces_and_mixing), &
                  new_unittest("mom6_no_surface_load", test_no_load), &
                  new_unittest("mom6_global_scalars", test_globals), &
                  new_unittest("mom6_global_scalar_poisoned", test_global_nan), &
                  new_unittest("mom6_global_heat_of_real_water", test_global_water_heat), &
                  new_unittest("mom6_gates", test_gates), &
                  new_unittest("mom6_readable_names", test_readable_names), &
                  new_unittest("mom6_readable_names_unique", test_readable_unique) &
                  ]
   end subroutine collect_ocean_diag_mom6_tests

   subroutine run_case(state, grid, diags, no_fluxes, nan_cell, fw_mass)
      !! Build the state, register `diags`, take one step of the registry on the device.
      type(ocean_state_t), intent(inout) :: state
      type(hgrid_t), intent(inout) :: grid
      character(len=*), intent(in) :: diags
      logical, intent(in), optional :: no_fluxes
         !! Leave the surface flux components, the surface load among them, unallocated.
      logical, intent(in), optional :: nan_cell
         !! Put a NaN in the snowfall of one wet cell.
      logical, intent(in), optional :: fw_mass
         !! The surface water moves as mass.
      logical :: fluxes
      integer :: i, j, k

      fluxes = .true.
      if (present(no_fluxes)) fluxes = .not. no_fluxes
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call grid%init(NX, NY, NG, 1000.0_wp, 1000.0_wp)
      state%multilayer%nz_ml = NZ
      call state%init(grid)
      call metrics_fill_cartesian(state%metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(state%metrics)
      state%metrics%wet_T(IL, JL) = 0.0_wp
      state%eos%rho0 = RHO0
      state%eos%alpha_T = 1.0_wp
      state%eos%beta_S = 0.0_wp
      state%eos%T_ref = 0.0_wp
      state%eos%S_ref = 0.0_wp
      state%barotropic%b = DEPTH
      state%multilayer%h_layer = H0
      do j = 1, size(state%multilayer%h_layer, 2)
         do i = 1, size(state%multilayer%h_layer, 1)
            state%multilayer%h_layer(i, j, NZ) = H0 + eta(i, j)
         end do
      end do
      state%multilayer%h_layer(IV, JV, 1) = 0.0_wp
      state%multilayer%h_layer(IL, JL, :) = 1.0e-3_wp
      do k = 1, NZ
         state%multilayer%tracers(state%multilayer%idx_temperature)%c(:, :, k) = TEMP(k)
         state%multilayer%tracers(state%multilayer%idx_salinity)%c(:, :, k) = 35.0_wp
         state%multilayer%u_face_x_layer(:, :, k) = 0.1_wp*real(k, wp)
         state%multilayer%v_face_y_layer(:, :, k) = -0.2_wp*real(k, wp)
         state%multilayer%mass_flux_x_layer(:, :, k) = 10.0_wp*real(k, wp)
         state%multilayer%mass_flux_y_layer(:, :, k) = -5.0_wp*real(k, wp)
      end do
      state%multilayer%u_face_x_layer(IC + 1, JC, NZ) = 0.5_wp
      if (fluxes) then
         call state%surface_flux%set_components(grid, .true.)   ! reallocates p_surf
         state%surface_flux%p_surf = 0.0_wp
         state%surface_flux%p_surf(IC, JC) = P_LOAD
         state%surface_flux%lprec = 1.0_wp
         state%surface_flux%fprec = 2.0_wp
         state%surface_flux%evap = -4.0_wp
         state%surface_flux%lrunoff = 8.0_wp
         state%surface_flux%frunoff = 16.0_wp
         state%surface_flux%vprec = -32.0_wp
         state%surface_flux%seaice_melt = 64.0_wp
         state%surface_flux%heat_content_lprec = 3.0_wp
         state%surface_flux%heat_content_fprec = -1.0_wp
         state%surface_flux%heat_content_massin = 5.0_wp
         state%surface_flux%heat_content_massout = -7.0_wp
         state%surface_flux%lprec(1, 1) = 1.0e6_wp      ! a ghost cell
         state%surface_flux%lprec(IL, JL) = 1.0e6_wp    ! land
      end if
      if (present(fw_mass)) state%surface_flux%fw_mass = fw_mass
      if (present(nan_cell)) then
         if (nan_cell) state%surface_flux%fprec(IC, JC) = ieee_value(0.0_wp, ieee_quiet_nan)
      end if
      state%surface_flux%diag_dt_therm = 100.0_wp
      state%vmix%ks(:, :, 2) = 0.25_wp
      call apply_diag_selection(state, diags//" SSH:off temperature:off salinity:off u:off v:off KE:off", &
                                dt_out=1.0_wp)
      call ocean_state_enter_data(state)
      ! The transports are created, not copied in, by the enter.
      !$acc update device(state%multilayer%mass_flux_x_layer, state%multilayer%mass_flux_y_layer)
      call state%diag%step(state, dt=1.0_wp, t=1.0_dp)
      call ocean_state_exit_data(state)
   end subroutine run_case

   pure function eta(i, j) result(z)
      !! Surface height above the resting level.
      integer, intent(in) :: i, j
      real(wp) :: z
      z = 0.01_wp*real(i, wp) - 0.02_wp*real(j, wp)
   end function eta

   function field(state, name, i, j, k) result(val)
      !! One value of a registered output; a huge number if the name is not there.
      type(ocean_state_t), intent(in) :: state
      character(len=*), intent(in) :: name
      integer, intent(in) :: i, j, k
      real(wp) :: val
      integer :: m
      val = huge(1.0_wp)
      do m = 1, state%diag%nvars
         if (state%diag%vars(m)%name == name) val = state%diag%vars(m)%output_buffer(i, j, k)
      end do
   end function field

   subroutine expect(error, state, name, i, j, k, want, tol_rel)
      type(error_type), allocatable, intent(inout) :: error
      type(ocean_state_t), intent(in) :: state
      character(len=*), intent(in) :: name
      integer, intent(in) :: i, j, k
      real(wp), intent(in) :: want
      real(wp), intent(in), optional :: tol_rel
      real(wp) :: got, tol_use
      if (allocated(error)) return
      tol_use = TOL
      if (present(tol_rel)) tol_use = tol_rel
      got = field(state, name, i, j, k)
      call check(error, abs(got - want) <= tol_use*max(1.0_wp, abs(want)), name//" has the wrong value")
      if (allocated(error)) print *, name, i, j, k, " got", got, " want", want
   end subroutine expect

   subroutine test_water_column(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_state_t) :: state
      type(hgrid_t) :: grid
      character(len=8), parameter :: MASKED(5) = [character(len=8) :: "tob", "pbo", "speed", "rhopot0", "rhopot2"]
      real(wp) :: top
      integer :: m
      call run_case(state, grid, "tob pbo speed rhopot0 rhopot2 e")
      top = H0 + eta(IC, JC)
      call expect(error, state, "tob", IC, JC, 1, TEMP(1))
      call expect(error, state, "tob", IV, JV, 1, TEMP(2))
      call expect(error, state, "pbo", IC, JC, 1, P_LOAD + &
                  GRAVITY*(H0*(RHO0 - TEMP(1)) + H0*(RHO0 - TEMP(2)) + top*(RHO0 - TEMP(3))))
      call expect(error, state, "pbo", IV, JV, 1, &
                  GRAVITY*(H0*(RHO0 - TEMP(2)) + (H0 + eta(IV, JV))*(RHO0 - TEMP(3))))
      call expect(error, state, "speed", IC, JC, 1, &
                  sqrt(0.5_wp*(0.3_wp**2 + 0.5_wp**2) + 0.6_wp**2))
      call expect(error, state, "rhopot0", IC, JC, 2, RHO0 - TEMP(2))
      call expect(error, state, "rhopot2", IC, JC, 3, RHO0 - TEMP(3))
      call expect(error, state, "e", IC, JC, 1, -DEPTH)
      call expect(error, state, "e", IC, JC, 3, -DEPTH + 2.0_wp*H0)
      do m = 1, size(MASKED)
         if (allocated(error)) exit
         call check(error, ieee_is_nan(field(state, trim(MASKED(m)), IL, JL, 1)), trim(MASKED(m))//" on land")
      end do
      if (.not. allocated(error)) then
         call check(error, ieee_is_nan(field(state, "rhopot0", IV, JV, 1)), "rhopot0 in a vanished layer")
      end if
      call state%destroy()
   end subroutine test_water_column

   subroutine test_sea_level(error)
      !! `zos` = height + load/(rho g), less its mean over the wet interior cells.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_state_t) :: state
      type(hgrid_t) :: grid
      real(wp) :: mean, dynamic, total
      integer :: i, j, n
      call run_case(state, grid, "zos zossq")
      mean = 0.0_wp
      n = 0
      do j = NG + 1, NG + NY
         do i = NG + 1, NG + NX
            if (i == IL .and. j == JL) cycle
            mean = mean + height(i, j)
            n = n + 1
         end do
      end do
      mean = mean/real(n, wp)
      dynamic = height(IC, JC) - mean
      call expect(error, state, "zos", IC, JC, 1, dynamic, 1.0e-12_wp)
      call expect(error, state, "zos", IV, JV, 1, height(IV, JV) - mean, 1.0e-12_wp)
      call expect(error, state, "zossq", IC, JC, 1, dynamic**2, 1.0e-12_wp)
      if (.not. allocated(error)) then
         total = 0.0_wp
         do j = NG + 1, NG + NY
            do i = NG + 1, NG + NX
               if (.not. (i == IL .and. j == JL)) total = total + field(state, "zos", i, j, 1)
            end do
         end do
         call check(error, abs(total) < 1.0e-11_wp, "zos must have no mean")
      end if
      if (.not. allocated(error)) call check(error, ieee_is_nan(field(state, "zos", IL, JL, 1)), "zos on land")
      call state%destroy()
   contains
      pure function height(i, j) result(z)
         integer, intent(in) :: i, j
         real(wp) :: z
         z = eta(i, j)
         if (i == IV .and. j == JV) z = z - H0
         if (i == IC .and. j == JC) z = z + P_LOAD/(GRAVITY*(RHO0 - TEMP(NZ)))
      end function height
   end subroutine test_sea_level

   subroutine test_no_load(error)
      !! A run without surface flux components has no surface load array: it counts as no load.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_state_t) :: state
      type(hgrid_t) :: grid
      call run_case(state, grid, "zos pbo", no_fluxes=.true.)
      call check(error,.not. allocated(state%surface_flux%p_surf), "the case must have no load array")
      call expect(error, state, "pbo", IC, JC, 1, &
                  GRAVITY*(H0*(RHO0 - TEMP(1)) + H0*(RHO0 - TEMP(2)) + (H0 + eta(IC, JC))*(RHO0 - TEMP(3))))
      if (.not. allocated(error)) then
         call check(error, abs(field(state, "zos", IC, JC, 1) - field(state, "zos", IC - 1, JC, 1) - &
                               (eta(IC, JC) - eta(IC - 1, JC))) < 1.0e-12_wp, "zos without a load")
      end if
      call state%destroy()
   end subroutine test_no_load

   subroutine test_surface_mass(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_state_t) :: state
      type(hgrid_t) :: grid
      call run_case(state, grid, "precip friver ficeberg net_massin net_massout massin_flux massout_flux "// &
                    "hfrainds hfrunoffds pso")
      call expect(error, state, "precip", IC, JC, 1, 3.0_wp)
      call expect(error, state, "friver", IC, JC, 1, 8.0_wp)
      call expect(error, state, "ficeberg", IC, JC, 1, 16.0_wp)
      call expect(error, state, "net_massin", IC, JC, 1, 1.0_wp + 2.0_wp + 8.0_wp + 16.0_wp + 64.0_wp)
      call expect(error, state, "net_massout", IC, JC, 1, -36.0_wp)
      call expect(error, state, "massin_flux", IC, JC, 1, 9100.0_wp)
      call expect(error, state, "massout_flux", IC, JC, 1, -3600.0_wp)
      call expect(error, state, "hfrainds", IC, JC, 1, 2.0_wp)
      call expect(error, state, "hfrunoffds", IC, JC, 1, state%surface_flux%cp*TEMP(NZ)*24.0_wp)
      call expect(error, state, "pso", IC, JC, 1, P_LOAD)
      call state%destroy()
   end subroutine test_surface_mass

   subroutine test_faces_and_mixing(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_state_t) :: state
      type(hgrid_t) :: grid
      call run_case(state, grid, "umo_2d vmo_2d difvso Kd_bkgnd")
      call expect(error, state, "umo_2d", IC, JC, 1, 60.0_wp*RHO0)
      call expect(error, state, "vmo_2d", IC, JC, 1, -30.0_wp*RHO0)
      call expect(error, state, "difvso", IC, JC, 2, 0.25_wp)
      call expect(error, state, "Kd_bkgnd", IC, JC, 1, 0.0_wp, 0.0_wp)
      call expect(error, state, "Kd_bkgnd", IC, JC, 2, state%vmix%kt_bg, 0.0_wp)
      call state%destroy()
   end subroutine test_faces_and_mixing

   subroutine test_globals(error)
      !! The global scalars: sums over the 29 owned wet cells of 1 km2, not the land or the ghosts.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_state_t) :: state
      type(hgrid_t) :: grid
      real(wp), parameter :: AREA = 29.0e6_wp
      real(wp) :: vol, heat
      integer :: i, j, k
      call run_case(state, grid, "masso thetaoga soga tosga sosga total_wfo total_PRCmE total_evs total_precip:mean "// &
                    "total_prsn total_lprec total_friver total_lrunoff total_ficeberg total_frunoff total_net_massin "// &
                    "total_net_massout total_hfevapds total_heat_content_massin")
      vol = 0.0_wp
      heat = 0.0_wp
      do k = 1, NZ
         do j = NG + 1, NG + NY
            do i = NG + 1, NG + NX
               if (i == IL .and. j == JL) cycle
               vol = vol + 1.0e6_wp*state%multilayer%h_layer(i, j, k)
               heat = heat + 1.0e6_wp*state%multilayer%h_layer(i, j, k)*TEMP(k)
            end do
         end do
      end do
      call expect(error, state, "masso", 1, 1, 1, RHO0*vol, 1.0e-13_wp)
      call expect(error, state, "thetaoga", 1, 1, 1, heat/vol, 1.0e-13_wp)
      call expect(error, state, "soga", 1, 1, 1, 35.0_wp, 1.0e-13_wp)
      call expect(error, state, "tosga", 1, 1, 1, TEMP(NZ), 1.0e-13_wp)
      call expect(error, state, "sosga", 1, 1, 1, 35.0_wp, 1.0e-13_wp)
      call expect(error, state, "total_wfo", 1, 1, 1, 55.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_PRCmE", 1, 1, 1, 55.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_evs", 1, 1, 1, -4.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_precip", 1, 1, 1, 3.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_prsn", 1, 1, 1, 2.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_lprec", 1, 1, 1, AREA, 1.0e-13_wp)
      call expect(error, state, "total_friver", 1, 1, 1, 8.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_lrunoff", 1, 1, 1, 8.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_ficeberg", 1, 1, 1, 16.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_frunoff", 1, 1, 1, 16.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_net_massin", 1, 1, 1, 91.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_net_massout", 1, 1, 1, -36.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_hfevapds", 1, 1, 1, -7.0_wp*AREA, 1.0e-13_wp)
      call expect(error, state, "total_heat_content_massin", 1, 1, 1, 5.0_wp*AREA, 1.0e-13_wp)
      call state%destroy()
   end subroutine test_globals

   subroutine test_global_nan(error)
      !! A NaN in one wet cell makes the scalar NaN; it is not skipped.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_state_t) :: state
      type(hgrid_t) :: grid
      call run_case(state, grid, "total_prsn tosga", nan_cell=.true.)
      call check(error, ieee_is_nan(field(state, "total_prsn", 1, 1, 1)), "the bad cell must show")
      call expect(error, state, "tosga", 1, 1, 1, TEMP(NZ), 1.0e-13_wp)
      call state%destroy()
   end subroutine test_global_nan

   subroutine test_global_water_heat(error)
      !! With real water mass the assembler's heat contents are zero: the water carries `cp T` itself.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_state_t) :: state
      type(hgrid_t) :: grid
      call run_case(state, grid, "total_hfevapds total_heat_content_massin net_fw:off evap:off lprec:off fprec:off "// &
                    "fw_passdown:off", fw_mass=.true.)
      call expect(error, state, "total_hfevapds", 1, 1, 1, -36.0_wp*29.0e6_wp*state%surface_flux%cp*TEMP(NZ), 1.0e-13_wp)
      call expect(error, state, "total_heat_content_massin", 1, 1, 1, &
                  91.0_wp*29.0e6_wp*state%surface_flux%cp*TEMP(NZ), 1.0e-13_wp)
      call state%destroy()
   end subroutine test_global_water_heat

   subroutine test_gates(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, derived_catalog_requires("MEKE_KU"), DERIVED_REQ_MEKE)
      if (allocated(error)) return
      call check(error, derived_catalog_requires("kv_bbl_v"), DERIVED_REQ_BBL)
      if (allocated(error)) return
      call check(error, derived_catalog_requires("Chl_opac"), DERIVED_REQ_SW_CHL)
      if (allocated(error)) return
      call check(error, derived_catalog_requires("SW_pen"), DERIVED_REQ_QSW)
      if (allocated(error)) return
      call check(error, derived_catalog_requires("fsitherm"), DERIVED_REQ_ICE_COMPONENTS)
   end subroutine test_gates

   subroutine test_readable_names(error)
      !! A field asked for by its readable name is written under it, beside the short name or alone; `as=`
      !! still wins, and may be the readable name of the field itself.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      call run_case(state, grid, "tob bottom_potential_temperature surface_pressure surface_speed:as=fast "// &
                    "umo_2d:as=depth_integrated_mass_transport_x total_ocean_mass masso")
      call expect(error, state, "tob", IC, JC, 1, TEMP(1))
      call expect(error, state, "bottom_potential_temperature", IC, JC, 1, TEMP(1))
      call expect(error, state, "surface_pressure", IC, JC, 1, P_LOAD)
      call expect(error, state, "total_ocean_mass", 1, 1, 1, field(state, "masso", 1, 1, 1))
      if (.not. allocated(error)) call check(error, state%diag%nvars == 7, "seven outputs")
      if (.not. allocated(error)) then
         call check(error, state%diag%is_registered("fast") .and. &
                    state%diag%is_registered("depth_integrated_mass_transport_x") .and. &
                    .not. state%diag%is_registered("pso") .and. .not. state%diag%is_registered("umo_2d"), &
                    "each output has the name it was asked for by")
      end if
      call state%destroy()
   end subroutine test_readable_names

   subroutine test_readable_unique(error)
      !! No name of the derived catalog, readable ones included, is blank, repeated or canonical, and each
      !! can name a NetCDF variable beside the file's own `x`, `y`, `time_*` and `z_*`.
      type(error_type), allocatable, intent(out) :: error
      character(len=64) :: name
      integer :: i, j
      do i = 1, derived_catalog_size()
         name = derived_catalog_name(i)
         call check(error, len_trim(name) > 0 .and. len_trim(name) < 64 .and. index(name, "time_") /= 1 .and. &
                    index(name, "z_") /= 1 .or. name == "z_draft", "unusable name '"//trim(name)//"'")
         if (allocated(error)) return
         call check(error,.not. is_canonical_diag_name(trim(name)), trim(name)//" is canonical too")
         if (allocated(error)) return
         do j = 1, i - 1
            call check(error, derived_catalog_name(j) /= name, trim(name)//" is in the catalog twice")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_readable_unique

end module test_ocean_diag_mom6
