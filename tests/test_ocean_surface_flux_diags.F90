!! The surface heat and salt flux diagnostics (`rdb_ocean_surface_flux_diag`) against what the
!! ocean did, through the engine in a closed basin with an island.
!!
!!   1. `content_*`: the area and time integral of `hfds` / `salt_flux` equals the change of heat /
!!      salt content (ssp_rk2, pred_corr, `dt_therm_ratio = 2` in both thermo orders, shortwave
!!      penetration, restoring, real fresh-water mass). No time offset. Tolerance: `TOL_CONTENT` of
!!      the content at the start, the round-off of the sums the change is taken from.
!!   2. `content_sea_ice`: the same with SIS2 freezing up, frazil and ice heat live.
!!   3. `components_lead_by_one_interval`: the sum of the components at the end of a thermo interval
!!      is `hfds` of the next one, `TOL_FLUX` W/m2.
!!   4. `parts`: `hfds` / `salt_flux` = the parts of the same step.
!!   5. `land_is_missing`, `gates`.
module test_ocean_surface_flux_diags
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
   use, intrinsic :: iso_fortran_env, only: output_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_console_stats, only: compute_total_tracer
   use rdb_ocean_diag, only: DIAG_OP_INSTANT, DIAG_OP_MEAN, DIAG_OP_INTEGRAL, DIAG_OP_MAX
   use rdb_ocean_diag_derived, only: derived_catalog_requires, deposit_time_op_ok, DERIVED_REQ_THERMO, &
                                     DERIVED_REQ_FLUX_COMPONENTS, DERIVED_REQ_ICE, DERIVED_REQ_ICE_COMPONENTS, &
                                     DERIVED_REQ_RESTORE_S, DERIVED_REQ_RESTORE_T
   use rdb_ocean_surface_flux_diag, only: SFD_HEAT, SFD_SALT, SFD_FRAZIL, SFD_SW
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_ocean_surface_flux_diags_tests

   real(wp), parameter :: DTE = 300.0_wp
   real(wp), parameter :: TOL_CONTENT = 1.0e-13_wp
   real(wp), parameter :: TOL_FLUX = 1.0e-6_wp
      !! W/m2. `rho0 cp eps |sum dt Q/(rho0 cp)| / dt` is about 1e-10; the kernels divide by `h`.
   character(len=*), parameter :: NL = new_line("a")
   character(len=*), parameter :: RESTORE = "[ocean.restore]"//NL//"enable_restore_temp = true"//NL// &
                                  "piston_t = 0.5"//NL//"restore_sst = 9.0"//NL// &
                                  "enable_restore_salt = true"//NL//"piston_s = 0.5"//NL// &
                                  "restore_sss = 33.0"//NL
   character(len=*), parameter :: ICE = "[ocean.ice]"//NL//"enable = true"//NL//"ncat = 5"//NL// &
                                  "nk_ice = 2"//NL//"air_temp = -30.0"//NL//"restore_lambda = 20.0"//NL
   logical, save :: comm_inited = .false.

contains

   subroutine collect_ocean_surface_flux_diags_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("sfd_content_ssp_rk2", test_content_ssp_rk2), &
                  new_unittest("sfd_content_pred_corr", test_content_pred_corr), &
                  new_unittest("sfd_content_thermo_ratio", test_content_ratio), &
                  new_unittest("sfd_content_thermo_ratio_deferred", test_content_deferred), &
                  new_unittest("sfd_content_real_mass", test_content_mass), &
                  new_unittest("sfd_content_sea_ice", test_content_ice), &
                  new_unittest("sfd_components_lead_by_one_interval", test_components_lead), &
                  new_unittest("sfd_parts_and_land", test_parts_and_land), &
                  new_unittest("sfd_gates", test_gates) &
                  ]
   end subroutine collect_ocean_surface_flux_diags_tests

   function case_nml(scheme, vmix_keys, freshwater, diags, dt_out, t_surface, q_heat, extra) result(nml)
      character(len=*), intent(in) :: scheme, vmix_keys, freshwater, diags, dt_out, t_surface, q_heat, extra
      character(len=:), allocatable :: nml

      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[grid]"//NL//"nx = 16"//NL//"ny = 14"//NL//"nghost = 3"//NL//"dx = 4000.0"//NL//"dy = 4000.0"//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 4"//NL// &
            "[time]"//NL//"t_end = 1.0e9"//NL//"dt_fixed = 300.0"//NL// &
            "[physics]"//NL//"coriolis_f = 1.0e-4"//NL// &
            "[ocean.topo]"//NL//'topo_config = "island"'//NL//"max_depth = 100.0"//NL//"slope_scale = 0.2"//NL// &
            "[tracer]"//NL//"initial_salinity = 34.0"//NL// &
            "T_init_bottom = "//t_surface//NL//"T_init_surface = "//t_surface//NL// &
            "[ocean.eos]"//NL//'eos = "linear"'//NL// &
            "[ocean.bt]"//NL//'split_scheme = "'//scheme//'"'//NL//"auto_n_inner = true"//NL// &
            "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL//"q_heat = "//q_heat//NL// &
            'sw_source = "q_sw"'//NL//"sw_pen_frac = 0.4"//NL// &
            "[ocean.forcing]"//NL//"enable_components = true"//NL//'freshwater = "'//freshwater//'"'//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 100.0"//NL// &
            "[vcoord]"//NL//'vcoord_type = "zstar"'//NL// &
            "[ocean.vmix]"//NL//vmix_keys// &
            "[ocean.diag]"//NL//"enabled = true"//NL//'filename = "sfd"'//NL//"dt_out = "//dt_out//NL// &
            'diags = "'//diags//'"'//NL// &
            "[output]"//NL//'output_dir = "./output_sfd_test"'//NL//extra
   end function case_nml

   subroutine start_engine(nml, engine, cfg, ok)
      character(len=*), intent(in) :: nml
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      logical, intent(out) :: ok
      integer :: ierr

      ok = .false.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= 0) return
      call validate_config(cfg, ierr)
      if (ierr /= 0) return
      call engine_setup(engine, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      ok = .true.
   end subroutine start_engine

   subroutine advance(engine, cfg, n, ok, amplitude)
      !! Step `n` (from 1) under component fluxes that change with the step and the place.
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(in) :: cfg
      integer, intent(in) :: n
      logical, intent(out) :: ok
      real(wp), intent(in), optional :: amplitude
         !! Factor on the prescribed components. Default 1.
      integer :: i, j, ierr
      real(wp) :: a, amp
      real(dp) :: t

      amp = 1.0_wp
      if (present(amplitude)) amp = amplitude
      t = real(n - 1, wp)*DTE
      associate (sf => engine%state%surface_flux)
         do j = 1, size(sf%q_sw, 2)
            do i = 1, size(sf%q_sw, 1)
               a = amp*(real(n, wp) + 0.1_wp*real(i, wp) - 0.05_wp*real(j, wp))
               sf%q_sw(i, j) = 40.0_wp*a
               sf%q_lw(i, j) = -9.0_wp*a
               sf%q_lat(i, j) = -11.0_wp*a
               sf%q_sens(i, j) = -3.0_wp*a
               sf%q_fus(i, j) = -0.7_wp*a
               sf%q_fus_rof(i, j) = -0.3_wp*a
               sf%heat_added(i, j) = 2.0_wp*a
               sf%salt_flux(i, j) = 1.0e-3_wp*a
               sf%lprec(i, j) = 2.0e-4_wp*a
               sf%evap(i, j) = -1.0e-4_wp*a
            end do
         end do
         sf%has_heat = .true.
         sf%has_salt = .true.
         sf%has_mass_flux = .true.
         !$acc update device(sf%q_sw, sf%q_lw, sf%q_lat, sf%q_sens, sf%q_fus, sf%q_fus_rof)
         !$acc update device(sf%heat_added, sf%salt_flux, sf%lprec, sf%evap)
      end associate
      ok = .false.
      call engine_step(engine, DTE, t, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_step_ice(engine, cfg, DTE, t, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_step_finalize(engine, DTE, t, ierr=ierr)
      ok = ierr == OCEAN_STATUS_OK
   end subroutine advance

   function content(engine, it) result(total)
      !! Sum of `c h A` over the owned cells, through the console's reducer.
      type(ocean_engine_t), intent(in) :: engine
      integer, intent(in) :: it
      real(wp) :: total

      total = compute_total_tracer(engine%state%multilayer%tracers(it)%c, engine%state%multilayer%h_layer, &
                                   engine%state%metrics%areaT, engine%grid%nghost)
   end function content

   function output_integral(engine, name) result(total)
      !! Area integral of the last output of diagnostic `name` over the wet owned cells.
      type(ocean_engine_t), intent(in) :: engine
      character(len=*), intent(in) :: name
      real(wp) :: total
      integer :: i, j, n, ng

      total = 0.0_wp
      ng = engine%grid%nghost
      do n = 1, engine%state%diag%nvars
         associate (v => engine%state%diag%vars(n))
            if (trim(v%name) /= name) cycle
            do j = ng + 1, ng + engine%grid%ny_phys
               do i = ng + 1, ng + engine%grid%nx_phys
                  if (engine%state%multilayer%wet_mask(i, j) > 0.5_wp) then
                     total = total + v%output_buffer(i, j, 1)*engine%state%metrics%areaT(i, j)
                  end if
               end do
            end do
         end associate
      end do
   end function output_integral

   subroutine content_case(error, label, nml, nsteps, with_ice)
      !! `nsteps` steps with one output at the end.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label, nml
      integer, intent(in) :: nsteps
      logical, intent(in) :: with_ice
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      logical :: ok
      integer :: n, it, is
      real(wp) :: heat0, salt0, d_heat, d_salt, got_heat, got_salt, frazil, heat_scale, salt_scale, amp

      call start_engine(nml, engine, cfg, ok)
      call check(error, ok, label//": the engine starts")
      if (allocated(error)) return
      gate: block
         it = engine%state%multilayer%idx_temperature
         is = engine%state%multilayer%idx_salinity
         heat0 = content(engine, it)
         salt0 = content(engine, is)
         do n = 1, nsteps
            ! With ice: 16 cold steps freeze it, 8 warm ones melt some, so frazil and the ice's
            ! basal heat both act in the window.
            amp = 1.0_wp
            if (with_ice) amp = merge(0.01_wp, 10.0_wp, n <= 16)
            call advance(engine, cfg, n, ok, amplitude=amp)
            call check(error, ok, label//": the step succeeds")
            if (allocated(error)) exit gate
         end do
         heat_scale = engine%state%surface_flux%rho0*engine%state%surface_flux%cp
         salt_scale = engine%state%surface_flux%rho0*1.0e-3_wp
         d_heat = content(engine, it) - heat0
         d_salt = content(engine, is) - salt0
         got_heat = output_integral(engine, "hfds")/heat_scale
         got_salt = output_integral(engine, "salt_flux")/salt_scale
         frazil = output_integral(engine, "hfsifrazil")/heat_scale
         write (output_unit, "(2a,4(a,es12.4))") "  sfd ", label, "  dH/H0", d_heat/heat0, "  err/dH", &
            (got_heat - d_heat)/d_heat, "  dS/S0", d_salt/salt0, "  err/dS", (got_salt - d_salt)/d_salt
         call check(error, abs(d_heat) > 1.0e-5_wp*abs(heat0), label//": the heat content changed")
         if (allocated(error)) exit gate
         call check(error, abs(got_heat - d_heat) <= TOL_CONTENT*abs(heat0), label//": hfds gives the heat change")
         if (allocated(error)) exit gate
         call check(error, abs(d_salt) > 1.0e-8_wp*abs(salt0), label//": the salt content changed")
         if (allocated(error)) exit gate
         call check(error, abs(got_salt - d_salt) <= TOL_CONTENT*abs(salt0), &
                    label//": salt_flux gives the salt change")
         if (allocated(error)) exit gate
         if (with_ice) then
            write (output_unit, "(a,3es12.4)") "  sfd parts of dH: frazil, ice heat; of dS: ice", frazil/d_heat, &
               output_integral(engine, "seaice_melt_heat")/heat_scale/d_heat, &
               output_integral(engine, "salt_flux_ice")/salt_scale/d_salt
            call check(error, frazil > 0.01_wp*abs(d_heat), label//": frazil formed")
            if (allocated(error)) exit gate
            call check(error, abs(output_integral(engine, "seaice_melt_heat")) > 0.0_wp .and. &
                       abs(output_integral(engine, "salt_flux_ice")) > 0.0_wp, label//": the ice fluxes are live")
            if (allocated(error)) exit gate
         end if
      end block gate
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine content_case

   subroutine test_content_ssp_rk2(error)
      type(error_type), allocatable, intent(out) :: error
      call content_case(error, "ssp_rk2", case_nml("ssp_rk2", "", "virtual", "hfds:integral salt_flux:integral", &
                                                   "3600.0", "8.0", "0.0", RESTORE), 12, .false.)
   end subroutine test_content_ssp_rk2

   subroutine test_content_pred_corr(error)
      type(error_type), allocatable, intent(out) :: error
      call content_case(error, "pred_corr", case_nml("pred_corr", "", "virtual", "hfds:integral salt_flux:integral", &
                                                     "3600.0", "8.0", "0.0", RESTORE), 12, .false.)
   end subroutine test_content_pred_corr

   subroutine test_content_ratio(error)
      !! 11 steps: the window ends inside a thermo interval.
      type(error_type), allocatable, intent(out) :: error
      call content_case(error, "ratio 2", case_nml("pred_corr", "dt_therm_ratio = 2"//NL, "virtual", &
                                                   "hfds:integral salt_flux:integral", &
                                                   "3300.0", "8.0", "0.0", RESTORE), 11, .false.)
   end subroutine test_content_ratio

   subroutine test_content_deferred(error)
      type(error_type), allocatable, intent(out) :: error
      call content_case(error, "deferred", &
                        case_nml("pred_corr", "dt_therm_ratio = 2"//NL//"diabatic_first = false"//NL// &
                                 "dt_tracer_advect_ratio = 2"//NL, "virtual", "hfds:integral salt_flux:integral", &
                                 "3600.0", "8.0", "0.0", RESTORE), 12, .false.)
   end subroutine test_content_deferred

   subroutine test_content_mass(error)
      !! Real fresh-water mass: `hfds` carries its enthalpy, `salt_flux` no virtual salt.
      type(error_type), allocatable, intent(out) :: error
      call content_case(error, "real mass", case_nml("pred_corr", "", "mass", "hfds:integral salt_flux:integral", &
                                                     "3600.0", "8.0", "0.0", RESTORE), 12, .false.)
   end subroutine test_content_mass

   subroutine test_content_ice(error)
      type(error_type), allocatable, intent(out) :: error
      call content_case(error, "sea ice", &
                        case_nml("ssp_rk2", "", "virtual", "hfds:integral salt_flux:integral hfsifrazil:integral "// &
                                 "seaice_melt_heat:integral salt_flux_ice:integral", &
                                 "7200.0", "-1.83", "-1500.0", ICE), 24, .true.)
   end subroutine test_content_ice

   subroutine test_components_lead(error)
      !! `dt_therm_ratio` 1 and 2, no restoring: component sum of interval m = `hfds` of interval m + 1.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: DIAGS = &
                                     "hfds:mean rsntds:mean rlntds:mean hflso:mean hfsso:mean heat_added:mean "// &
                                     "hfsnthermds:mean hfibthermds:mean"
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      logical :: ok
      integer :: n, ratio, ng
      real(wp) :: worst, biggest
      real(wp), allocatable :: parts(:, :), next_parts(:, :), hfds(:, :), mean_hfds(:, :)

      do ratio = 1, 2
         if (ratio == 1) then
            call start_engine(case_nml("pred_corr", "", "virtual", DIAGS, "300.0", "8.0", "5.0", ""), engine, cfg, ok)
         else
            call start_engine(case_nml("pred_corr", "dt_therm_ratio = 2"//NL, "virtual", DIAGS, "300.0", "8.0", &
                                       "5.0", ""), engine, cfg, ok)
         end if
         call check(error, ok, "the engine starts")
         if (allocated(error)) return
         ng = engine%grid%nghost
         gate: block
            worst = 0.0_wp
            biggest = 0.0_wp
            allocate (parts(engine%grid%nx_total, engine%grid%ny_total), source=0.0_wp)
            allocate (mean_hfds, source=parts)
            do n = 1, 8
               call advance(engine, cfg, n, ok)
               call check(error, ok, "the step succeeds")
               if (allocated(error)) exit gate
               hfds = field(engine, "hfds")
               ! A thermo interval starts on steps 1, 1 + ratio, ...: its flux lands there whole.
               if (mod(n - 1, ratio) == 0) mean_hfds = 0.0_wp
               mean_hfds = mean_hfds + hfds/real(ratio, wp)
               if (mod(n, ratio) /= 0) cycle
               next_parts = field(engine, "rsntds") + field(engine, "rlntds") + field(engine, "hflso") &
                            + field(engine, "hfsso") + field(engine, "heat_added")
               if (n > ratio) then
                  worst = max(worst, maxval(abs(mean_hfds(ng + 1:ng + 16, ng + 1:ng + 14) &
                                                - parts(ng + 1:ng + 16, ng + 1:ng + 14)), &
                                            mask=engine%state%multilayer%wet_mask(ng + 1:ng + 16, ng + 1:ng + 14) > 0.5_wp))
                  biggest = max(biggest, maxval(abs(next_parts(ng + 1:ng + 16, ng + 1:ng + 14) &
                                                    - parts(ng + 1:ng + 16, ng + 1:ng + 14)), &
                                                mask=engine%state%multilayer%wet_mask(ng + 1:ng + 16, ng + 1:ng + 14) > 0.5_wp))
               end if
               parts = next_parts
            end do
            write (output_unit, "(a,i0,2(a,es10.2))") "  sfd components, ratio ", ratio, ": worst", worst, &
               " W/m2; without the lead", biggest
            call check(error, worst <= TOL_FLUX, "the components of one interval are hfds of the next")
            if (allocated(error)) exit gate
            call check(error, biggest > 1.0_wp, "non-vacuous: the forcing changes between intervals")
         end block gate
         if (allocated(parts)) deallocate (parts)
         if (allocated(mean_hfds)) deallocate (mean_hfds)
         call engine_exit_data(engine)
         call engine_teardown(engine)
         if (allocated(error)) return
      end do
   end subroutine test_components_lead

   function field(engine, name) result(f)
      type(ocean_engine_t), intent(in) :: engine
      character(len=*), intent(in) :: name
      real(wp), allocatable :: f(:, :)
      integer :: n

      do n = 1, engine%state%diag%nvars
         if (trim(engine%state%diag%vars(n)%name) == name) f = engine%state%diag%vars(n)%output_buffer(:, :, 1)
      end do
   end function field

   subroutine test_parts_and_land(error)
      !! Two runs from the same state, with and without restoring: on the first step the assembled
      !! flux is the same, so `hfds` and `salt_flux` differ by the restoring parts.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      logical :: ok
      integer :: run, i, j, ng, n_land
      real(wp), allocatable :: h(:, :), s(:, :), h_part(:, :), s_part(:, :), h0(:, :), s0(:, :), wet(:, :)

      do run = 1, 2
         if (run == 1) then
            call start_engine(case_nml("ssp_rk2", "", "virtual", "hfds salt_flux", "300.0", "8.0", "50.0", ""), &
                              engine, cfg, ok)
         else
            call start_engine(case_nml("ssp_rk2", "", "virtual", "hfds salt_flux heat_restore salt_flux_added", &
                                       "300.0", "8.0", "50.0", RESTORE), engine, cfg, ok)
         end if
         call check(error, ok, "the engine starts")
         if (allocated(error)) return
         call advance(engine, cfg, 1, ok)
         h = field(engine, "hfds")
         s = field(engine, "salt_flux")
         if (run == 1) then
            h0 = h
            s0 = s
         else
            h_part = field(engine, "heat_restore")
            s_part = field(engine, "salt_flux_added")
            wet = engine%state%multilayer%wet_mask
         end if
         ng = engine%grid%nghost
         call engine_exit_data(engine)
         call engine_teardown(engine)
         call check(error, ok, "the step succeeds")
         if (allocated(error)) return
      end do
      n_land = 0
      do j = ng + 1, ng + 14
         do i = ng + 1, ng + 16
            if (wet(i, j) <= 0.5_wp) then
               n_land = n_land + 1
               call check(error, ieee_is_nan(h(i, j)) .and. ieee_is_nan(s(i, j)) .and. &
                          ieee_is_nan(h_part(i, j)) .and. ieee_is_nan(s_part(i, j)), "land is missing data")
            else
               call check(error, abs(h(i, j) - h0(i, j) - h_part(i, j)) <= TOL_FLUX, "hfds = the rest + heat_restore")
               if (allocated(error)) return
               call check(error, abs(s(i, j) - s0(i, j) - s_part(i, j)) <= 1.0e-14_wp, &
                          "salt_flux = the rest + salt_flux_added")
               if (allocated(error)) return
               ! rho0 cp piston (9 - 8 degC) = 24 W/m2; rho0 piston (33 - 34 g/kg) < 0.
               call check(error, h_part(i, j) > 1.0_wp .and. s_part(i, j) < -1.0e-6_wp, "both restoring parts are live")
            end if
            if (allocated(error)) return
         end do
      end do
      call check(error, n_land > 0 .and. n_land < 100, "the basin has land and water")
   end subroutine test_parts_and_land

   subroutine test_gates(error)
      !! The decisions `register_derived` fails loud on.
      type(error_type), allocatable, intent(out) :: error

      call check(error, derived_catalog_requires("hfds") == DERIVED_REQ_THERMO .and. &
                 derived_catalog_requires("salt_flux") == DERIVED_REQ_THERMO, "the totals need thermodynamics")
      if (allocated(error)) return
      call check(error, derived_catalog_requires("rsntds") == DERIVED_REQ_FLUX_COMPONENTS .and. &
                 derived_catalog_requires("hflso") == DERIVED_REQ_FLUX_COMPONENTS .and. &
                 derived_catalog_requires("heat_added") == DERIVED_REQ_FLUX_COMPONENTS, &
                 "the components need enable_components")
      if (allocated(error)) return
      call check(error, derived_catalog_requires("hfsifrazil") == DERIVED_REQ_ICE .and. &
                 derived_catalog_requires("seaice_melt_heat") == DERIVED_REQ_ICE_COMPONENTS .and. &
                 derived_catalog_requires("salt_flux_ice") == DERIVED_REQ_ICE_COMPONENTS, "the ice parts need ice")
      if (allocated(error)) return
      call check(error, derived_catalog_requires("heat_restore") == DERIVED_REQ_RESTORE_T .and. &
                 derived_catalog_requires("salt_flux_added") == DERIVED_REQ_RESTORE_S, "restoring parts need restoring")
      if (allocated(error)) return
      call check(error, deposit_time_op_ok(SFD_HEAT, 1, DIAG_OP_INSTANT) .and. &
                 deposit_time_op_ok(SFD_HEAT, 2, DIAG_OP_MEAN) .and. &
                 deposit_time_op_ok(SFD_SALT, 2, DIAG_OP_INTEGRAL) .and. &
                 deposit_time_op_ok(SFD_SW, 2, DIAG_OP_INSTANT) .and. deposit_time_op_ok(SFD_FRAZIL, 2, DIAG_OP_MAX), &
                 "the operators that give a flux")
      if (allocated(error)) return
      call check(error,.not. (deposit_time_op_ok(SFD_HEAT, 2, DIAG_OP_INSTANT) .or. &
                              deposit_time_op_ok(SFD_SALT, 2, DIAG_OP_MAX) .or. deposit_time_op_ok(SFD_HEAT, 2)), &
                 "a sample of an applied flux at ratio > 1 is refused")
   end subroutine test_gates

end module test_ocean_surface_flux_diags
