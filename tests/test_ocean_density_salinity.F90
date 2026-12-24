!! Suspended ice in the density (`rdb_ocean_density_salinity`).
!!
!! 1. Law: the density at `S_rho = S - c (g0 + g1 S)` against the exact mixture of brine and ice.
!! 2. The array: the tracer itself when off, bitwise `S` without crystals, ghosts, change of grid.
!! 3. Consumers: every shim that needs density is run on three states: crystals on (`S`, `c`), the
!!    salinity replaced by `S_rho` with the feature off, and crystals passive. The first two must
!!    agree bitwise in every output; the third must differ, so no case passes on an output that
!!    does not depend on the crystals. A shim left on the salinity tracer fails.
!! 4. Physics: crystals concentrated at the top of well-mixed water weaken shear-driven mixing and
!!    the surface boundary layer.
!!
!! `S_rho` of the second state is read back from `density_salinity`, not recomputed here: the
!! compiler may contract the expression differently in another module. Its value is checked in 2.
module test_ocean_density_salinity
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, REMAP_PPM, VCOORD_RHO
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_eos, only: eos_t, eos_density_point, eos_freezing_point, EOS_VARIANT_LINEAR, &
                      EOS_VARIANT_WRIGHT_97, EOS_VARIANT_ROQUET_SPV, EOS_VARIANT_ROQUET_RHO
   use rdb_ocean_density_salinity, only: density_salinity, density_salinity_configure, &
                                         density_salinity_cleanup
   use rdb_ocean_eos_compute, only: ocean_eos_compute
   use rdb_ocean_metrics, only: ocean_metrics_t
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_ocean_pressure_force, only: ocean_pressure_force_t, ocean_pressure_force_compute, &
                                       OPGF_VARIANT_FV_LITE, OPGF_VARIANT_FV_WRIGHT, &
                                       OPGF_VARIANT_FV_MOM6
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_ocean_epbl, only: ocean_epbl_t, epbl_compute, EPBL_MSTAR_CONSTANT
   use rdb_ocean_kappa_shear, only: ocean_kappa_shear_t, kappa_shear_compute
   use rdb_ocean_tidal_mixing, only: ocean_tidal_mixing_t, tidal_mixing_compute
   use rdb_ocean_bbl_mixing, only: ocean_bbl_mixing_t, bbl_mixing_compute
   use rdb_ocean_vmix, only: ocean_vmix_t, vmix_apply_kpp_overlay, vmix_split_kd_heat_salt, BUOY_COEFFS_EOS
   use rdb_ocean_vdiff, only: ocean_vdiff_t, vdiff_set_viscous_bbl, vdiff_bbl_configure, &
                              BBL_FORM_QUADRATIC
   use rdb_ocean_isopycnal_slopes, only: ocean_slopes_t, ocean_slopes_compute
   use rdb_ocean_redi, only: ocean_redi_t, redi_calc_coeffs
   use rdb_ocean_vcoord, only: ocean_vcoord_t
   use rdb_ocean_remap, only: ocean_apply_ale_remap_step, ocean_apply_ale_remap_centres
   use rdb_ocean_state, only: ocean_state_t, ocean_state_enter_data, ocean_state_exit_data
   use rdb_ocean_diag_fills, only: remap_layer_to_density
   implicit none
   private

   public :: collect_ocean_density_salinity_tests

   integer, parameter :: NG = 2, NXP = 6, NYP = 5, NZ = 8
   real(wp), parameter :: RHOI = 917.0_wp, RHO0 = 1035.0_wp
   real(wp), parameter :: BETA_LIN = 0.78_wp      ! kg/m^3/PSU
   real(wp), parameter :: ALPHA_LIN = 0.05_wp     ! kg/m^3/K, near freezing
   real(wp), parameter :: DT = 1800.0_wp          ! s
   real(wp), parameter :: DX = 1.0e4_wp           ! m

   integer, parameter :: ICE_ON = 1, ICE_BAKED = 2, ICE_PASSIVE = 3
      !! Crystals lighten the water; `S_rho` stored as the salinity, feature off; feature off.
   integer, parameter :: PROF_VARIED = 1, PROF_MIXED = 2
      !! `T`, `S`, `c` varying in all directions; uniform `T`, `S` with crystals at the top.

   integer, parameter :: C_EOS = 1, C_PGF_LITE = 2, C_PGF_WRIGHT = 3, C_PGF_MOM6 = 4, &
                         C_PGF_INSITU = 5, C_PGF_RECON = 6, C_EPBL = 7, C_KS_CENTRE = 8, &
                         C_KS_RECORDS = 9, C_KS_VERTEX = 10, C_TIDAL = 11, C_BBL = 12, C_KPP = 13, &
                         C_VISC_BBL = 14, C_SLOPES = 15, C_REDI = 16, C_REMAP = 17, &
                         C_REMAP_CENTRES = 18, C_DIAG = 19
   character(len=23), parameter :: CONSUMER(19) = ["eos rho_layer          ", "pgf fv_lite            ", &
                                                   "pgf fv_wright          ", "pgf fv_mom6            ", &
                                                   "pgf fv_mom6 insitu     ", "pgf fv_mom6 reconstruct", &
                                                   "epbl                   ", "kappa-shear centre     ", &
                                                   "kappa-shear records    ", "kappa-shear vertex     ", &
                                                   "tidal mixing           ", "bbl mixing             ", &
                                                   "kpp                    ", "viscous bbl            ", &
                                                   "slopes                 ", "redi                   ", &
                                                   "remap step             ", "remap centres          ", &
                                                   "density diagnostic     "]

contains

   subroutine collect_ocean_density_salinity_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("mixture_law", test_mixture_law), &
                  new_unittest("off_is_the_tracer", test_off), &
                  new_unittest("no_crystals_is_salinity", test_no_crystals), &
                  new_unittest("ghosts_and_second_grid", test_ghosts_and_grids), &
                  new_unittest("consumers_eos_pressure_force", test_pressure_force), &
                  new_unittest("consumers_vertical_mixing", test_vertical_mixing), &
                  new_unittest("consumers_lateral", test_lateral), &
                  new_unittest("double_diffusion_keeps_salt", test_double_diffusion), &
                  new_unittest("consumers_density_coordinates", test_density_coordinates), &
                  new_unittest("crystals_on_top_weaken_mixing", test_weaker_mixing) &
                  ]
   end subroutine collect_ocean_density_salinity_tests

   ! ------------------------------------------------------------------
   ! fixture
   ! ------------------------------------------------------------------

   pure subroutine make_eos(eos, variant)
      !! An equation of state with a realistic haline contraction in its linear members.
      type(eos_t), intent(out) :: eos
      integer, intent(in) :: variant
      eos%variant = variant
      eos%rho0 = RHO0
      eos%alpha_T = ALPHA_LIN
      eos%beta_S = BETA_LIN
      eos%is_init = .true.
   end subroutine make_eos

   subroutine add_ice(ms, grid, idx)
      !! Register the crystal tracer; its position is the same in every state.
      type(multilayer_state_t), intent(inout) :: ms
      type(hgrid_t), intent(in) :: grid
      integer, intent(out) :: idx
      call ms%register_passive_tracer(grid, "frazil", "kg/kg", "Suspended ice", idx)
      if (idx <= 0) error stop "test_ocean_density_salinity: tracer refused"
   end subroutine add_ice

   subroutine read_density_salinity(ms, s_rho)
      !! `density_salinity` run on the device, copied to the host. Leaves `ms` unmapped.
      type(multilayer_state_t), intent(inout), target :: ms
      real(wp), allocatable, intent(out) :: s_rho(:, :, :)
      real(wp), pointer, contiguous :: s(:, :, :)
      !$omp target enter data map(to: ms)
      call ms%enter_data()
      call density_salinity(ms, s)
      !$omp target update from(s)
      allocate (s_rho, source=s)
      call ms%exit_data()
      !$omp target exit data map(delete: ms)
   end subroutine read_density_salinity

   subroutine fill_state(ms, grid, eos, profile, mode)
      !! Fill an initialised state on the host: thin sheared layers just above freezing, crystals of
      !! order 1e-3. `rho_layer` is a fixed profile, the same in every mode, so a consumer that also
      !! reads it shows its own use of the salinity.
      type(multilayer_state_t), intent(inout) :: ms
      type(hgrid_t), intent(in) :: grid
      type(eos_t), intent(in) :: eos
      integer, intent(in) :: profile, mode
      real(wp), allocatable :: s_rho(:, :, :)
      integer :: i, j, k, it, is, ic

      call add_ice(ms, grid, ic)
      it = ms%idx_temperature
      is = ms%idx_salinity
      do k = 1, NZ
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               ms%h_layer(i, j, k) = 5.0_wp + 0.3_wp*real(mod(i + 2*j + k, 4), wp)
               if (profile == PROF_VARIED) then
                  ms%tracers(it)%c(i, j, k) = 1.0_wp + 0.02_wp*real(k, wp) + 0.03_wp*real(i, wp) &
                                              - 0.02_wp*real(j, wp)
                  ms%tracers(is)%c(i, j, k) = 34.8_wp - 0.02_wp*real(k, wp) + 0.01_wp*real(i, wp) &
                                              + 0.015_wp*real(j, wp)
                  ms%tracers(ic)%c(i, j, k) = 1.0e-4_wp*real(1 + k, wp) &
                                              *(1.0_wp + 0.2_wp*real(mod(i + j, 3), wp))
               else
                  ms%tracers(it)%c(i, j, k) = -1.8_wp
                  ms%tracers(is)%c(i, j, k) = 34.5_wp
                  ms%tracers(ic)%c(i, j, k) = 1.0e-3_wp*real(max(k - NZ/2, 0), wp)
               end if
               ms%rho_layer(i, j, k) = 1028.0_wp - 0.02_wp*real(k, wp)
            end do
         end do
         ms%u_face_x_layer(:, :, k) = merge(0.13_wp, 0.03_wp, profile == PROF_VARIED)*real(k, wp)
         ms%v_face_y_layer(:, :, k) = 0.01_wp*real(k, wp)
      end do

      if (mode == ICE_PASSIVE) return
      call density_salinity_configure(ms, ic, eos, RHOI)
      if (mode == ICE_ON) return
      call read_density_salinity(ms, s_rho)
      ms%tracers(is)%c = s_rho
      ms%idx_buoyant_ice = 0
   end subroutine fill_state

   subroutine run_consumer(id, profile, mode, out)
      !! Build one state, run consumer `id` on the device, return its outputs as one flat array.
      integer, intent(in) :: id, profile, mode
      real(wp), allocatable, intent(out) :: out(:)
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(eos_t) :: eos

      call make_eos(eos, EOS_VARIANT_WRIGHT_97)
      call grid%init(NXP, NYP, NG, DX, DX)
      if (id == C_DIAG) then
         call run_diag(grid, eos, profile, mode, out)
         call density_salinity_cleanup()
         return
      end if

      ms%nz_ml = NZ
      call ms%init(grid)
      call fill_state(ms, grid, eos, profile, mode)
      call make_cartesian_metrics(metrics, grid)
      !$omp target enter data map(to: ms)
      call ms%enter_data()
      select case (id)
      case (C_EOS)
         call ocean_eos_compute(eos, ms)
         !$omp target update from(ms%rho_layer)
         out = pack(ms%rho_layer, .true.)
      case (C_PGF_LITE, C_PGF_WRIGHT, C_PGF_MOM6, C_PGF_INSITU, C_PGF_RECON)
         call run_pgf(id, grid, metrics, ms, eos, out)
      case (C_EPBL)
         call run_epbl(grid, ms, eos, out)
      case (C_KS_CENTRE, C_KS_RECORDS, C_KS_VERTEX)
         call run_kappa_shear(id, grid, metrics, ms, eos, out)
      case (C_TIDAL)
         call run_tidal(grid, ms, eos, out)
      case (C_BBL)
         call run_bbl(grid, ms, eos, out)
      case (C_KPP)
         call run_kpp(grid, ms, eos, out)
      case (C_VISC_BBL)
         call run_viscous_bbl(grid, ms, eos, out)
      case (C_SLOPES)
         call run_slopes(grid, metrics, ms, eos, out)
      case (C_REDI)
         call run_redi(grid, metrics, ms, eos, out)
      case (C_REMAP, C_REMAP_CENTRES)
         call run_remap(id, grid, ms, eos, out)
      case default
         error stop "test_ocean_density_salinity: unknown consumer"
      end select
      call ms%exit_data()
      !$omp target exit data map(delete: ms)
      call destroy_cartesian_metrics(metrics)
      call ms%destroy()
      call density_salinity_cleanup()
   end subroutine run_consumer

   subroutine check_consumers(error, ids)
      !! Crystals on == `S_rho` stored as the salinity (bitwise), /= passive crystals.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: ids(:)
      real(wp), allocatable :: on(:), baked(:), passive(:)
      integer :: n

      do n = 1, size(ids)
         call run_consumer(ids(n), PROF_VARIED, ICE_ON, on)
         call run_consumer(ids(n), PROF_VARIED, ICE_BAKED, baked)
         call run_consumer(ids(n), PROF_VARIED, ICE_PASSIVE, passive)
         call check(error, all(ieee_is_finite(on)) .and. any(abs(on) > 0.0_wp), &
                    trim(CONSUMER(ids(n)))//": output must be finite and not all zero")
         if (allocated(error)) return
         call check(error, all(on == baked), &
                    trim(CONSUMER(ids(n)))//": must equal the run with S_rho as its salinity, bitwise")
         if (allocated(error)) return
         call check(error, any(on /= passive), &
                    trim(CONSUMER(ids(n)))//": must see the crystals")
         if (allocated(error)) return
      end do
   end subroutine check_consumers

   ! ------------------------------------------------------------------
   ! one runner per closure: `ms` is mapped, outputs come back flat
   ! ------------------------------------------------------------------

   subroutine run_pgf(id, grid, metrics, ms, eos, out)
      !! Pressure force over a bed that follows the thicknesses. `rho_layer` is computed first, as
      !! the step driver does; the plain FV_MOM6 and FV_LITE forms read nothing else.
      integer, intent(in) :: id
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_pressure_force_t) :: pgf

      call pgf%init(grid, nz_ml=NZ)
      select case (id)
      case (C_PGF_LITE)
         pgf%variant = OPGF_VARIANT_FV_LITE
      case (C_PGF_WRIGHT)
         pgf%variant = OPGF_VARIANT_FV_WRIGHT
      case default
         pgf%variant = OPGF_VARIANT_FV_MOM6
      end select
      pgf%insitu_density = id == C_PGF_INSITU
      pgf%reconstruct_for_pressure = id == C_PGF_RECON
      pgf%rho0 = RHO0
      pgf%rho_ref = RHO0
      call pgf%set_bathymetry(sum(ms%h_layer, dim=3))
      !$omp target enter data map(to: pgf)
      call pgf%enter_data()
      call ocean_eos_compute(eos, ms)
      call ocean_pressure_force_compute(grid, metrics, pgf, ms, eos=eos)
      !$omp target update from(pgf%dpdx_face%data, pgf%dpdy_face%data)
      out = [pack(pgf%dpdx_face%data, .true.), pack(pgf%dpdy_face%data, .true.)]
      call pgf%exit_data()
      !$omp target exit data map(delete: pgf)
      call pgf%destroy()
   end subroutine run_pgf

   subroutine make_forcing(grid, ss, sf)
      !! Uniform wind and cooling with brine rejection, mapped.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_stress_t), intent(inout) :: ss
      type(ocean_surface_flux_t), intent(inout) :: sf
      call ss%init(grid)
      call sf%init(grid)
      ss%rho0 = RHO0
      call ss%set_wind_stress_const(0.1_wp, 0.0_wp)
      call sf%set_surface_flux_const(-50.0_wp, 1.0e-3_wp)
      !$omp target enter data map(to: ss, sf)
      call ss%enter_data()
      call sf%enter_data()
   end subroutine make_forcing

   subroutine drop_forcing(ss, sf)
      !! Unmap and free what `make_forcing` built.
      type(ocean_surface_stress_t), intent(inout) :: ss
      type(ocean_surface_flux_t), intent(inout) :: sf
      call sf%exit_data()
      call ss%exit_data()
      !$omp target exit data map(delete: ss, sf)
      call sf%destroy()
      call ss%destroy()
   end subroutine drop_forcing

   subroutine run_epbl(grid, ms, eos, out)
      !! Surface boundary layer: `kd_int`, then `mld`.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_epbl_t) :: ep
      type(ocean_surface_stress_t) :: ss
      type(ocean_surface_flux_t) :: sf

      call make_forcing(grid, ss, sf)
      call ep%init(grid, nz_ml=NZ)
      ep%enable = .true.
      ep%mstar_scheme = EPBL_MSTAR_CONSTANT
      ep%mstar_const = 1.2_wp
      ep%nstar = 0.2_wp
      ep%eos = eos
      ep%rho0 = RHO0
      ep%f_centre = 1.0e-4_wp
      !$omp target enter data map(to: ep)
      call ep%enter_data()
      call epbl_compute(grid, ep, ms, ss, DT, sf)
      !$omp target update from(ep%kd_int, ep%mld)
      out = [pack(ep%kd_int, .true.), pack(ep%mld, .true.)]
      call ep%exit_data()
      !$omp target exit data map(delete: ep)
      call ep%destroy()
      call drop_forcing(ss, sf)
   end subroutine run_epbl

   subroutine run_kappa_shear(id, grid, metrics, ms, eos, out)
      !! Shear mixing: columns, columns through the load-balance records, or corners. `kd_int`
      !! first, then the turbulent energy and, at corners, `kd_corner`.
      integer, intent(in) :: id
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_kappa_shear_t) :: ks

      if (id == C_KS_RECORDS) ks%load_balance_selftest_rows = NYP
      call ks%init(grid, nz_ml=NZ)
      ks%enable = .true.
      ks%eos = eos
      ks%rho0 = RHO0
      call ks%set_f_centre(grid, 1.0e-4_wp, 0.0_wp, 0.0_wp)
      if (id == C_KS_VERTEX) then
         call ks%init_vertex(grid, NZ)
         call ks%set_f_corner(grid, 1.0e-4_wp, 0.0_wp, 0.0_wp)
      end if
      !$omp target enter data map(to: ks)
      call ks%enter_data()
      if (id == C_KS_VERTEX) then
         call kappa_shear_compute(grid, ks, ms, DT, ms%wet_mask, metrics%wet_u, metrics%wet_v)
      else
         call kappa_shear_compute(grid, ks, ms, DT)
      end if
      !$omp target update from(ks%kd_int, ks%tke_int)
      out = [pack(ks%kd_int, .true.), pack(ks%tke_int, .true.)]
      if (id == C_KS_VERTEX) then
         !$omp target update from(ks%kd_corner)
         out = [out, pack(ks%kd_corner, .true.)]
      end if
      call ks%exit_data()
      !$omp target exit data map(delete: ks)
      call ks%destroy()
   end subroutine run_kappa_shear

   subroutine run_tidal(grid, ms, eos, out)
      !! Internal-tide mixing, uncapped.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_tidal_mixing_t) :: tm

      call tm%init(grid, nz_ml=NZ)
      tm%enable = .true.
      tm%kd_max = -1.0_wp
      tm%eos = eos
      tm%rho0 = RHO0
      call tm%set_e_uniform(0.01_wp)
      !$omp target enter data map(to: tm)
      call tm%enter_data()
      call tidal_mixing_compute(grid, tm, ms, DT)
      !$omp target update from(tm%kd_int)
      out = pack(tm%kd_int, .true.)
      call tm%exit_data()
      !$omp target exit data map(delete: tm)
      call tm%destroy()
   end subroutine run_tidal

   subroutine run_bbl(grid, ms, eos, out)
      !! Bottom-boundary-layer mixing, short of energy so that the stratification sets it.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_bbl_mixing_t) :: bbl

      call bbl%init(grid%nx_total, grid%ny_total, NZ)
      bbl%enable = .true.
      bbl%eos = eos
      bbl%rho0 = RHO0
      bbl%ustar_bbl = 0.01_wp
      bbl%ke_loss_bbl = 5.0e-6_wp
      bbl%f_abs_h = 1.0e-4_wp
      !$omp target enter data map(to: bbl)
      call bbl%enter_data()
      call bbl_mixing_compute(grid, bbl, ms)
      !$omp target update from(bbl%kd_int)
      out = pack(bbl%kd_int, .true.)
      call bbl%exit_data()
      !$omp target exit data map(delete: bbl)
      call bbl%destroy()
   end subroutine run_bbl

   subroutine run_kpp(grid, ms, eos, out)
      !! KPP with the buoyancy flux at the local EOS coefficients. `rho_layer` keeps the fixed
      !! profile of the fixture: only those coefficients can carry the crystals.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_vmix_t) :: vmix
      type(ocean_surface_stress_t) :: ss
      type(ocean_surface_flux_t) :: sf

      call make_forcing(grid, ss, sf)
      call vmix%init(grid, nz_ml=NZ)
      vmix%use_closure = .true.
      vmix%use_kpp = .true.
      vmix%rho0 = RHO0
      vmix%eos = eos
      vmix%buoyancy_coeffs = BUOY_COEFFS_EOS
      !$omp target enter data map(to: vmix)
      call vmix%enter_data()
      call vmix_apply_kpp_overlay(grid, vmix, ms, ss, sf)
      !$omp target update from(vmix%b0, vmix%kv, vmix%kt)
      out = [pack(vmix%b0, .true.), pack(vmix%kv, .true.), pack(vmix%kt, .true.)]
      call vmix%exit_data()
      !$omp target exit data map(delete: vmix)
      call vmix%destroy()
      call drop_forcing(ss, sf)
   end subroutine run_kpp

   subroutine run_double_diffusion(mode, out)
      !! Heat and salt diffusivities of the EOS form under cold fresh water over warm salty water.
      integer, intent(in) :: mode
      real(wp), allocatable, intent(out) :: out(:)
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      type(ocean_vmix_t) :: vmix

      call make_eos(eos, EOS_VARIANT_WRIGHT_97)
      call grid%init(NXP, NYP, NG, DX, DX)
      ms%nz_ml = NZ
      call ms%init(grid)
      call fill_state(ms, grid, eos, PROF_VARIED, mode)
      ms%tracers(ms%idx_temperature)%c = 2.0_wp - ms%tracers(ms%idx_temperature)%c
      call vmix%init(grid, nz_ml=NZ)
      vmix%rho0 = RHO0
      vmix%eos = eos
      vmix%buoyancy_coeffs = BUOY_COEFFS_EOS
      vmix%ddiff_enable = .true.
      !$omp target enter data map(to: ms, vmix)
      call ms%enter_data()
      call vmix%enter_data()
      call vmix_split_kd_heat_salt(grid, vmix, ms)
      !$omp target update from(vmix%kt, vmix%ks)
      out = [pack(vmix%kt, .true.), pack(vmix%ks, .true.)]
      call vmix%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms, vmix)
      call vmix%destroy()
      call ms%destroy()
      call density_salinity_cleanup()
   end subroutine run_double_diffusion

   subroutine run_viscous_bbl(grid, ms, eos, out)
      !! The per-face viscous bottom boundary layer of the momentum solve. No rotation and a weak
      !! drag, so that the stratification limits its thickness.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_vdiff_t) :: vd
      real(wp), allocatable :: f_c(:, :)

      call vd%init(grid, nz_ml=NZ)
      vd%hvel_mom6 = .true.
      vd%bbl_glue = .true.
      call vdiff_bbl_configure(vd, BBL_FORM_QUADRATIC, 5.0e-4_wp, 0.0_wp, &
                               10.0_wp, 0.1_wp, 0.0_wp, .false., RHO0, 1.0e-4_wp)
      allocate (f_c(grid%nx_total + 1, grid%ny_total + 1), source=0.0_wp)
      !$omp target enter data map(to: vd, f_c)
      call vd%enter_data()
      call vdiff_set_viscous_bbl(grid, vd, ms, eos, f_c)
      !$omp target update from(vd%kv_bbl_u, vd%bbl_thick_u, vd%kv_bbl_v, vd%bbl_thick_v)
      out = [pack(vd%kv_bbl_u, .true.), pack(vd%bbl_thick_u, .true.), &
             pack(vd%kv_bbl_v, .true.), pack(vd%bbl_thick_v, .true.)]
      call vd%exit_data()
      !$omp target exit data map(delete: vd, f_c)
      call vd%destroy()
   end subroutine run_viscous_bbl

   subroutine run_slopes(grid, metrics, ms, eos, out)
      !! Isopycnal slopes and `N^2` at faces.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_slopes_t) :: sl

      call sl%init(grid, nz_ml=NZ)
      sl%enable = .true.
      sl%rho0 = RHO0
      call sl%set_bathymetry(sum(ms%h_layer, dim=3))
      !$omp target enter data map(to: sl)
      call sl%enter_data()
      call ocean_slopes_compute(metrics, eos, sl, ms, DT)
      !$omp target update from(sl%slope_x, sl%slope_y, sl%n2_u, sl%n2_v)
      out = [pack(sl%slope_x, .true.), pack(sl%slope_y, .true.), &
             pack(sl%n2_u, .true.), pack(sl%n2_v, .true.)]
      call sl%exit_data()
      !$omp target exit data map(delete: sl)
      call sl%destroy()
   end subroutine run_slopes

   subroutine run_redi(grid, metrics, ms, eos, out)
      !! Neutral-surface positions and overlap thicknesses at both face families.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_redi_t) :: rd

      call rd%init(grid, nz_ml=NZ)
      rd%enable = .true.
      rd%continuous = .true.
      !$omp target enter data map(to: rd)
      call rd%enter_data()
      call redi_calc_coeffs(grid, metrics, eos, rd, ms)
      !$omp target update from(rd%uPoL, rd%uPoR, rd%uhEff, rd%vPoL, rd%vPoR, rd%vhEff)
      out = [pack(rd%uPoL, .true.), pack(rd%uPoR, .true.), pack(rd%uhEff, .true.), &
             pack(rd%vPoL, .true.), pack(rd%vPoR, .true.), pack(rd%vhEff, .true.)]
      call rd%exit_data()
      !$omp target exit data map(delete: rd)
      call rd%destroy()
   end subroutine run_redi

   subroutine run_remap(id, grid, ms, eos, out)
      !! Regrid to density surfaces: the new thicknesses, and the temperature carried onto them. The
      !! remapped salinity differs by construction: the remap moves the tracer, not `S_rho`.
      integer, intent(in) :: id
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_vcoord_t) :: vc
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      integer :: k, it

      it = ms%idx_temperature
      call vc%init(grid, nz_ml=NZ)
      vc%coord_type = VCOORD_RHO
      vc%rho_ref_pressure = 0.0_wp
      do k = 0, NZ
         vc%rho_target(k) = 1027.6_wp + 0.5_wp*real(k, wp)/real(NZ, wp)
      end do
      allocate (bt_eta(grid%nx_total, grid%ny_total), source=0.0_wp)
      allocate (bt_H_ref, source=sum(ms%h_layer, dim=3))
      !$omp target enter data map(to: vc, bt_eta, bt_H_ref)
      call vc%enter_data()
      if (id == C_REMAP) then
         call ocean_apply_ale_remap_step(grid, vc, ms, bt_eta, bt_H_ref, method=REMAP_PPM, eos=eos)
      else
         call ocean_apply_ale_remap_centres(grid, vc, ms, bt_eta, bt_H_ref, method=REMAP_PPM, eos=eos)
      end if
      !$omp target update from(ms%h_layer, ms%tracers(it)%c)
      out = [pack(ms%h_layer, .true.), pack(ms%tracers(it)%c, .true.)]
      call vc%exit_data()
      !$omp target exit data map(delete: vc, bt_eta, bt_H_ref)
      call vc%destroy()
   end subroutine run_remap

   subroutine run_diag(grid, eos, profile, mode, out)
      !! Layer index remapped to density bins (needs the full ocean state).
      type(hgrid_t), intent(in) :: grid
      type(eos_t), intent(in) :: eos
      integer, intent(in) :: profile, mode
      real(wp), allocatable, intent(out) :: out(:)
      type(ocean_state_t) :: state
      real(wp) :: rho_bins(6), layer_buf(NXP, NYP, NZ), bins(NXP, NYP, 6)
      integer :: k

      state%multilayer%nz_ml = NZ
      call state%init(grid)
      state%eos = eos
      state%vcoord%rho_ref_pressure = 0.0_wp
      call fill_state(state%multilayer, grid, eos, profile, mode)
      do k = 1, NZ
         layer_buf(:, :, k) = real(k, wp)
      end do
      do k = 1, size(rho_bins)
         rho_bins(k) = 1027.5_wp + 0.1_wp*real(k, wp)
      end do
      bins = 0.0_wp
      call ocean_state_enter_data(state)
      !$omp target enter data map(to: layer_buf, bins)
      call remap_layer_to_density(state, rho_bins, layer_buf, bins, .false.)
      !$omp target update from(bins)
      !$omp target exit data map(delete: layer_buf, bins)
      call ocean_state_exit_data(state)
      out = pack(bins, .true.)
      call state%destroy()
   end subroutine run_diag

   ! ------------------------------------------------------------------
   ! 1. the law
   ! ------------------------------------------------------------------

   subroutine test_mixture_law(error)
      !! The density deficit `rho(S, T) - rho(S_rho, T)` against that of the exact mixture
      !! `1/rho = (1 - c)/rho_l(S/(1 - c), T) + c/rho_ice`, for four equations of state.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: VARIANTS(4) = [EOS_VARIANT_WRIGHT_97, EOS_VARIANT_ROQUET_SPV, &
                                           EOS_VARIANT_ROQUET_RHO, EOS_VARIANT_LINEAR]
      real(wp), parameter :: SALT(4) = [5.0_wp, 25.0_wp, 33.0_wp, 35.0_wp], P(2) = [0.0_wp, 3.0e6_wp]
      real(wp), parameter :: CONC(3) = [1.0e-4_wp, 1.0e-3_wp, 5.0e-3_wp]
      real(wp), parameter :: TOL(2) = [0.007_wp, 0.035_wp]
         !! At the surface and at 3 MPa. Measured: 0.4 % (the line through `G(S)`) and
         !! 2.8 % (`G` is a surface value). Dropping the brine is a 28 % error.
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), allocatable :: s_rho(:, :, :)
      real(wp) :: t, rho, rho_mix, ratio, worst(2)
      integer :: iv, is, ic, ip, idx
      character(len=120) :: msg

      do iv = 1, size(VARIANTS)
         call make_eos(eos, VARIANTS(iv))
         call grid%init(2, 1, 1, 1.0_wp, 1.0_wp)   ! 4 cells along x with the ghosts
         ms%nz_ml = size(CONC)
         call ms%init(grid)
         call add_ice(ms, grid, idx)
         do is = 1, size(SALT)
            ms%tracers(ms%idx_salinity)%c(is, :, :) = SALT(is)
         end do
         do ic = 1, size(CONC)
            ms%tracers(idx)%c(:, :, ic) = CONC(ic)
         end do
         call density_salinity_configure(ms, idx, eos, RHOI)
         call read_density_salinity(ms, s_rho)
         worst = 0.0_wp
         do ip = 1, size(P)
            do is = 1, size(SALT)
               t = eos_freezing_point(eos, SALT(is), P(ip))
               rho = eos_density_point(eos, t, SALT(is), P(ip))
               do ic = 1, size(CONC)
                  rho_mix = 1.0_wp/((1.0_wp - CONC(ic)) &
                                    /eos_density_point(eos, t, SALT(is)/(1.0_wp - CONC(ic)), P(ip)) &
                                    + CONC(ic)/RHOI)
                  ratio = (rho - eos_density_point(eos, t, s_rho(is, 1, ic), P(ip)))/(rho - rho_mix)
                  worst(ip) = max(worst(ip), abs(ratio - 1.0_wp))
               end do
            end do
         end do
         call ms%destroy()
         call density_salinity_cleanup()
         write (msg, "(a,i0,a,2f9.5)") "eos variant ", VARIANTS(iv), ": relative deficit error ", worst
         call check(error, all(worst < TOL), trim(msg))
         if (allocated(error)) return
      end do
   end subroutine test_mixture_law

   ! ------------------------------------------------------------------
   ! 2. the array
   ! ------------------------------------------------------------------

   subroutine test_off(error)
      !! Without suspended ice the pointer is the salinity tracer: no copy.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t), target :: ms
      type(eos_t) :: eos
      real(wp), pointer, contiguous :: s(:, :, :)

      call make_eos(eos, EOS_VARIANT_WRIGHT_97)
      call grid%init(NXP, NYP, NG, DX, DX)
      ms%nz_ml = NZ
      call ms%init(grid)
      call fill_state(ms, grid, eos, PROF_VARIED, ICE_PASSIVE)
      call density_salinity(ms, s)
      call check(error, associated(s, ms%tracers(ms%idx_salinity)%c), &
                 "off: the pointer must be the salinity tracer")
      nullify (s)
      call ms%destroy()
   end subroutine test_off

   subroutine test_no_crystals(error)
      !! Feature on, `c = 0`: bitwise the salinity.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), allocatable :: s_rho(:, :, :)

      call make_eos(eos, EOS_VARIANT_WRIGHT_97)
      call grid%init(NXP, NYP, NG, DX, DX)
      ms%nz_ml = NZ
      call ms%init(grid)
      call fill_state(ms, grid, eos, PROF_VARIED, ICE_ON)
      ms%tracers(ms%idx_buoyant_ice)%c = 0.0_wp
      call read_density_salinity(ms, s_rho)
      call check(error, all(s_rho == ms%tracers(ms%idx_salinity)%c), &
                 "c = 0 must return the salinity bitwise")
      call ms%destroy()
      call density_salinity_cleanup()
   end subroutine test_no_crystals

   subroutine test_ghosts_and_grids(error)
      !! Every cell, ghosts included, holds `S - c (g0 + g1 S)`; so it does on a larger grid and on a
      !! grid of the same size but another shape, without a cleanup in between.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NXS(3) = [4, 9, 6], NYS(3) = [3, 6, 9]
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), allocatable :: s_rho(:, :, :), expected(:, :, :)
      integer :: n
      logical :: same_shape

      call make_eos(eos, EOS_VARIANT_WRIGHT_97)
      do n = 1, size(NXS)
         call grid%init(NXS(n), NYS(n), NG, DX, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call fill_state(ms, grid, eos, PROF_VARIED, ICE_ON)
         call read_density_salinity(ms, s_rho)
         associate (s => ms%tracers(ms%idx_salinity)%c, c => ms%tracers(ms%idx_buoyant_ice)%c)
            expected = s - c*(ms%buoyant_ice_g0 + ms%buoyant_ice_g1*s)
         end associate
         same_shape = all(shape(s_rho) == [grid%nx_total, grid%ny_total, NZ])
         call ms%destroy()
         call check(error, same_shape, "the array must take the shape of the grid")
         if (allocated(error)) return
         call check(error, maxval(abs(s_rho - expected)) <= 4.0_wp*spacing(35.0_wp), &
                    "S_rho must be S - c (g0 + g1 S) in every cell, ghosts included")
         if (allocated(error)) return
      end do
      call density_salinity_cleanup()
   end subroutine test_ghosts_and_grids

   ! ------------------------------------------------------------------
   ! 3. the consumers
   ! ------------------------------------------------------------------

   subroutine test_pressure_force(error)
      !! `rho_layer` and every pressure-force form that depends on `T` and `S`.
      type(error_type), allocatable, intent(out) :: error
      call check_consumers(error, [C_EOS, C_PGF_LITE, C_PGF_WRIGHT, C_PGF_MOM6, C_PGF_INSITU, C_PGF_RECON])
   end subroutine test_pressure_force

   subroutine test_vertical_mixing(error)
      !! The vertical mixing closures.
      type(error_type), allocatable, intent(out) :: error
      call check_consumers(error, [C_EPBL, C_KS_CENTRE, C_KS_RECORDS, C_KS_VERTEX, C_TIDAL, C_BBL, &
                                   C_KPP, C_VISC_BBL])
   end subroutine test_vertical_mixing

   subroutine test_lateral(error)
      !! Isopycnal slopes and neutral-surface geometry.
      type(error_type), allocatable, intent(out) :: error
      call check_consumers(error, [C_SLOPES, C_REDI])
   end subroutine test_lateral

   subroutine test_double_diffusion(error)
      !! Crystals are no solute: double diffusion reads the salinity tracer, not `S_rho`.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: on(:), passive(:), as_salt(:)

      call run_double_diffusion(ICE_ON, on)
      call run_double_diffusion(ICE_PASSIVE, passive)
      call run_double_diffusion(ICE_BAKED, as_salt)
      call check(error, all(on == passive), "buoyant crystals must not change double diffusion")
      if (allocated(error)) return
      call check(error, any(as_salt /= passive), "the case must be sensitive to the salinity")
   end subroutine test_double_diffusion

   subroutine test_density_coordinates(error)
      !! The isopycnal regrid and the density-space diagnostic remap.
      type(error_type), allocatable, intent(out) :: error
      call check_consumers(error, [C_REMAP, C_REMAP_CENTRES, C_DIAG])
   end subroutine test_density_coordinates

   ! ------------------------------------------------------------------
   ! 4. physics
   ! ------------------------------------------------------------------

   subroutine test_weaker_mixing(error)
      !! Uniform `T` and `S`, crystals increasing upward in the top half: the water is stably
      !! stratified only if they are buoyant. Both closures must then mix less, nowhere more.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: IDS(2) = [C_KS_CENTRE, C_EPBL]
      real(wp), allocatable :: on(:), passive(:)
      integer :: n, n_kd

      n_kd = (NXP + 2*NG)*(NYP + 2*NG)*(NZ + 1)
      do n = 1, size(IDS)
         call run_consumer(IDS(n), PROF_MIXED, ICE_ON, on)
         call run_consumer(IDS(n), PROF_MIXED, ICE_PASSIVE, passive)
         call check(error, sum(on(:n_kd)) < 0.8_wp*sum(passive(:n_kd)), &
                    trim(CONSUMER(IDS(n)))//": buoyant crystals must reduce the diffusivity")
         if (allocated(error)) return
      end do
      ! EPBL's boundary-layer depth follows its diffusivity.
      call check(error, all(on(n_kd + 1:) < passive(n_kd + 1:)), &
                 "epbl: buoyant crystals must make the boundary layer shallower")
   end subroutine test_weaker_mixing

end module test_ocean_density_salinity
