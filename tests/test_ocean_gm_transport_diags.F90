!! `uhGM` / `vhGM` (`rdb_ocean_diag_derived`): the Gent-McWilliams bolus transport, through the
!! engine in a closed Lagrangian basin with a horizontal temperature gradient. Without a remap
!! `h_layer` at the end of a step is what GM left.
!!
!!   1. `moves_h_*`: two runs, the same up to the last step, which one of them takes with GM off.
!!      The difference of `h_layer` is `-dt div(uhGM, vhGM) / rho0`, tolerance `TOL_H` m. ssp_rk2,
!!      pred_corr, and `dt_therm_ratio = dt_tracer_advect_ratio = 2` ending on the step between.
!!   2. `column_sum_*`: the column sum of `uhGM` / `vhGM` is zero, tolerance `TOL_SUM` of the
!!      largest layer transport, on `:layer`, `:z` and `:density`.
!!   3. `umo_holds_mle`: the mixed-layer eddy transport is in `umo` / `vmo`.
!!   4. `gate`: the entries need `[ocean.gm] enable`.
module test_ocean_gm_transport_diags
   use, intrinsic :: iso_fortran_env, only: output_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_diag_derived, only: derived_catalog_requires, DERIVED_REQ_GM, DERIVED_REQ_NONE
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_ocean_gm_transport_diags_tests

   real(wp), parameter :: DTE = 300.0_wp
   real(wp), parameter :: TOL_H = 1.0e-12_wp
      !! m. A few ulp of a 100 m layer.
   real(wp), parameter :: TOL_SUM = 1.0e-12_wp
   character(len=*), parameter :: NL = new_line("a")
   character(len=*), parameter :: MLE = "[ocean.epbl]"//NL//"enable = true"//NL// &
                                  "[ocean.foxkemper]"//NL//"enable = true"//NL
   logical, save :: comm_inited = .false.

contains

   subroutine collect_ocean_gm_transport_diags_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("gm_transport_moves_h_ssp_rk2", test_moves_h_ssp_rk2), &
                  new_unittest("gm_transport_moves_h_pred_corr", test_moves_h_pred_corr), &
                  new_unittest("gm_transport_moves_h_ratios", test_moves_h_ratios), &
                  new_unittest("gm_transport_column_sum_layer", test_column_sum_layer), &
                  new_unittest("gm_transport_column_sum_z", test_column_sum_z), &
                  new_unittest("gm_transport_column_sum_density", test_column_sum_density), &
                  new_unittest("umo_holds_mle", test_umo_holds_mle), &
                  new_unittest("gm_transport_gate", test_gate) &
                  ]
   end subroutine collect_ocean_gm_transport_diags_tests

   function case_nml(scheme, vmix_keys, diags, extra, t_bottom) result(nml)
      character(len=*), intent(in) :: scheme, vmix_keys, diags, extra
      character(len=*), intent(in), optional :: t_bottom
         !! Bed temperature. Default 4.0; the surface has 14.0.
      character(len=:), allocatable :: nml, t_bed

      t_bed = "4.0"
      if (present(t_bottom)) t_bed = t_bottom
      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[grid]"//NL//"nx = 12"//NL//"ny = 10"//NL//"nghost = 3"//NL//"dx = 10000.0"//NL//"dy = 10000.0"//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 5"//NL// &
            "[time]"//NL//"t_end = 1.0e9"//NL//"dt_fixed = 300.0"//NL// &
            "[physics]"//NL//"coriolis_f = 1.0e-4"//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = 500.0"//NL// &
            "[tracer]"//NL//"initial_salinity = 35.0"//NL//"T_init_bottom = "//t_bed//NL// &
            "T_init_surface = 14.0"//NL// &
            "[ocean.ic]"//NL//"alpha_T = 0.17"//NL//"[ocean.eos]"//NL//'eos = "linear"'//NL// &
            "[ocean.bt]"//NL//'split_scheme = "'//scheme//'"'//NL//"auto_n_inner = true"//NL// &
            "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL// &
            "[ocean.slopes]"//NL//"enable = true"//NL// &
            "[ocean.gm]"//NL//"enable = true"//NL//"khth = 1000.0"//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL// &
            "[vcoord]"//NL//'vcoord_type = "lagrangian"'//NL// &
            "[ocean.vmix]"//NL//vmix_keys// &
            "[ocean.diag]"//NL//"enabled = true"//NL//'filename = "gmd"'//NL//"dt_out = 300.0"//NL// &
            "z_levels = [30.0, 150.0, 330.0, 5000.0]"//NL//"n_z_levels = 4"//NL// &
            "rho_levels = [1020.0, 1034.6, 1035.2, 1050.0]"//NL//"n_rho_levels = 4"//NL// &
            'diags = "'//diags//'"'//NL// &
            "[output]"//NL//'output_dir = "./output_gmd_test"'//NL//extra
   end function case_nml

   subroutine start_engine(nml, engine, cfg, ok)
      !! The engine at rest with a temperature gradient in x and y, so that GM has slopes.
      character(len=*), intent(in) :: nml
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      logical, intent(out) :: ok
      integer :: ierr, i, j, k, it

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
      it = engine%state%multilayer%idx_temperature
      associate (c => engine%state%multilayer%tracers(it)%c)
         do k = 1, size(c, 3)
            do j = 1, size(c, 2)
               do i = 1, size(c, 1)
                  c(i, j, k) = c(i, j, k) + 0.1_wp*real(i, wp) + 0.07_wp*real(j, wp)
               end do
            end do
         end do
      end associate
      call engine_enter_data(engine, cfg)
      ok = .true.
   end subroutine start_engine

   subroutine run_steps(nml, nsteps, engine, ok, gm_off_last)
      !! `nsteps` steps, output and thickness back on the host. The engine stays up for the caller.
      character(len=*), intent(in) :: nml
      integer, intent(in) :: nsteps
      type(ocean_engine_t), intent(inout) :: engine
      logical, intent(out) :: ok
      logical, intent(in) :: gm_off_last
         !! Take the last step with `gm%enable = .false.`.
      type(config_t) :: cfg
      integer :: n, ierr
      real(dp) :: t

      call start_engine(nml, engine, cfg, ok)
      if (.not. ok) return
      do n = 1, nsteps
         t = real(n - 1, wp)*DTE
         if (n == nsteps .and. gm_off_last) engine%state%gm%enable = .false.
         call engine_step(engine, DTE, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_ice(engine, cfg, DTE, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(engine, DTE, t, ierr=ierr)
         engine%state%gm%enable = .true.
         ok = ierr == OCEAN_STATUS_OK
         if (.not. ok) exit
      end do
      !$acc update self(engine%state%multilayer%h_layer)
   end subroutine run_steps

   subroutine stop_engine(engine)
      type(ocean_engine_t), intent(inout) :: engine

      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine stop_engine

   function field(engine, name) result(buf)
      type(ocean_engine_t), intent(in) :: engine
      character(len=*), intent(in) :: name
      real(wp), allocatable :: buf(:, :, :)
      integer :: n

      do n = 1, engine%state%diag%nvars
         if (trim(engine%state%diag%vars(n)%name) == name) buf = engine%state%diag%vars(n)%output_buffer
      end do
      if (.not. allocated(buf)) allocate (buf(0, 0, 0))
   end function field

   subroutine moves_h_case(error, label, nml, nsteps)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label, nml
      integer, intent(in) :: nsteps
      type(ocean_engine_t) :: with_gm, without
      logical :: ok
      integer :: i, j, k, ng
      real(wp) :: worst, biggest, dh, dh_diag
      real(wp), allocatable :: uh(:, :, :), vh(:, :, :), h_with(:, :, :)

      worst = 0.0_wp
      biggest = 0.0_wp
      call run_steps(nml, nsteps, with_gm, ok, gm_off_last=.false.)
      call check(error, ok, label//": the run with GM")
      if (allocated(error)) return
      uh = field(with_gm, "uhGM")
      vh = field(with_gm, "vhGM")
      h_with = with_gm%state%multilayer%h_layer
      call stop_engine(with_gm)
      call check(error, size(uh) > 0 .and. size(vh) > 0, label//": both diagnostics are there")
      if (allocated(error)) return

      call run_steps(nml, nsteps, without, ok, gm_off_last=.true.)
      call check(error, ok, label//": the run without GM on the last step")
      if (allocated(error)) return
      ng = without%grid%nghost
      do k = 1, size(uh, 3)
         do j = ng + 1, ng + without%grid%ny_phys
            do i = ng + 1, ng + without%grid%nx_phys
               dh = h_with(i, j, k) - without%state%multilayer%h_layer(i, j, k)
               dh_diag = -DTE*(uh(i + 1, j, k) - uh(i, j, k) + vh(i, j + 1, k) - vh(i, j, k)) &
                         *without%state%metrics%iareaT(i, j)/without%state%eos%rho0
               worst = max(worst, abs(dh - dh_diag))
               biggest = max(biggest, abs(dh))
            end do
         end do
      end do
      call stop_engine(without)
      write (output_unit, "(3a,2es12.4)") "  gmd moves h, ", label, ": largest change, worst error (m)", biggest, worst
      call check(error, biggest > 1.0e6_wp*TOL_H, label//": GM moved the layers")
      if (allocated(error)) return
      call check(error, worst <= TOL_H, label//": the divergence of uhGM, vhGM is the thickness change")
   end subroutine moves_h_case

   subroutine test_moves_h_ssp_rk2(error)
      type(error_type), allocatable, intent(out) :: error
      call moves_h_case(error, "ssp_rk2", case_nml("ssp_rk2", "", "uhGM vhGM", ""), 3)
   end subroutine test_moves_h_ssp_rk2

   subroutine test_moves_h_pred_corr(error)
      type(error_type), allocatable, intent(out) :: error
      call moves_h_case(error, "pred_corr", case_nml("pred_corr", "", "uhGM vhGM", ""), 3)
   end subroutine test_moves_h_pred_corr

   subroutine test_moves_h_ratios(error)
      !! Step 4 is no thermo step and no slope refresh, and its tracer window ends there.
      !! Step 3 opens the window. Both must report their own transport.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: RATIOS = "dt_therm_ratio = 2"//NL//"dt_tracer_advect_ratio = 2"//NL

      call moves_h_case(error, "ratios 2, step 3", case_nml("pred_corr", RATIOS, "uhGM vhGM", ""), 3)
      if (allocated(error)) return
      call moves_h_case(error, "ratios 2, step 4", case_nml("pred_corr", RATIOS, "uhGM vhGM", ""), 4)
   end subroutine test_moves_h_ratios

   subroutine column_sum_case(error, coord)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: coord
      type(ocean_engine_t) :: engine
      logical :: ok
      integer :: ng, ie, je
      real(wp) :: biggest, worst
      real(wp), allocatable :: uh(:, :, :), vh(:, :, :)

      call run_steps(case_nml("pred_corr", "", "uhGM"//coord//" vhGM"//coord, ""), 3, engine, ok, &
                     gm_off_last=.false.)
      call check(error, ok, coord//": the run")
      if (allocated(error)) return
      uh = field(engine, "uhGM")
      vh = field(engine, "vhGM")
      ng = engine%grid%nghost
      ie = ng + engine%grid%nx_phys
      je = ng + engine%grid%ny_phys
      call stop_engine(engine)
      call check(error, size(uh) > 0 .and. size(vh) > 0, coord//": both diagnostics are there")
      if (allocated(error)) return
      biggest = min(maxval(abs(uh(ng + 1:ie, ng + 1:je, :))), maxval(abs(vh(ng + 1:ie, ng + 1:je, :))))
      worst = max(maxval(abs(sum(uh(ng + 1:ie, ng + 1:je, :), dim=3))), &
                  maxval(abs(sum(vh(ng + 1:ie, ng + 1:je, :), dim=3))))
      write (output_unit, "(3a,2es12.4)") "  gmd column sum ", coord, ": largest transport, worst sum (kg/s)", &
         biggest, worst
      call check(error, biggest > 1.0e5_wp, coord//": there is a bolus transport")
      if (allocated(error)) return
      call check(error, worst <= TOL_SUM*biggest, coord//": the column sum is zero")
   end subroutine column_sum_case

   subroutine test_column_sum_layer(error)
      type(error_type), allocatable, intent(out) :: error
      call column_sum_case(error, ":layer")
   end subroutine test_column_sum_layer

   subroutine test_column_sum_z(error)
      type(error_type), allocatable, intent(out) :: error
      call column_sum_case(error, ":z")
   end subroutine test_column_sum_z

   subroutine test_column_sum_density(error)
      type(error_type), allocatable, intent(out) :: error
      call column_sum_case(error, ":density")
   end subroutine test_column_sum_density

   subroutine test_umo_holds_mle(error)
      !! No vertical stratification, so the mixed layer is the whole column after step 1 and the
      !! eddies are strong by step 3. `umo` with and without them then differs by `rho0 uhml`, up to
      !! what they do to the thickness inside the step.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: with_mle, without
      logical :: ok
      integer :: ng, ie, je
      real(wp) :: biggest, worst
      real(wp), allocatable :: u_with(:, :, :), v_with(:, :, :), uhml(:, :, :), vhml(:, :, :)

      call run_steps(case_nml("pred_corr", "", "umo vmo", MLE, t_bottom="14.0"), 3, with_mle, ok, gm_off_last=.false.)
      call check(error, ok, "the run with the mixed-layer eddies")
      if (allocated(error)) return
      !$acc update self(with_mle%state%mle%uhml, with_mle%state%mle%vhml)
      u_with = field(with_mle, "umo")
      v_with = field(with_mle, "vmo")
      uhml = with_mle%state%mle%uhml*with_mle%state%eos%rho0
      vhml = with_mle%state%mle%vhml*with_mle%state%eos%rho0
      call stop_engine(with_mle)
      call run_steps(case_nml("pred_corr", "", "umo vmo", "[ocean.epbl]"//NL//"enable = true"//NL, &
                              t_bottom="14.0"), 3, without, ok, gm_off_last=.false.)
      call check(error, ok, "the run without")
      if (allocated(error)) return
      ng = without%grid%nghost
      ie = ng + without%grid%nx_phys
      je = ng + without%grid%ny_phys
      u_with = u_with - field(without, "umo")
      v_with = v_with - field(without, "vmo")
      call stop_engine(without)
      biggest = min(maxval(abs(uhml(ng + 2:ie, ng + 1:je, :))), maxval(abs(vhml(ng + 1:ie, ng + 2:je, :))))
      worst = max(maxval(abs(u_with(ng + 2:ie, ng + 1:je, :) - uhml(ng + 2:ie, ng + 1:je, :))), &
                  maxval(abs(v_with(ng + 1:ie, ng + 2:je, :) - vhml(ng + 1:ie, ng + 2:je, :))))
      write (output_unit, "(a,2es12.4)") "  gmd umo with - without MLE: rho0 uhml, worst difference (kg/s)", &
         biggest, worst
      call check(error, biggest > 1.0e2_wp, "there is a mixed-layer eddy transport")
      if (allocated(error)) return
      call check(error, worst <= 0.01_wp*biggest, "umo and vmo hold the mixed-layer eddy transport")
   end subroutine test_umo_holds_mle

   subroutine test_gate(error)
      type(error_type), allocatable, intent(out) :: error

      call check(error, derived_catalog_requires("uhGM") == DERIVED_REQ_GM .and. &
                 derived_catalog_requires("vhGM") == DERIVED_REQ_GM, "uhGM and vhGM need GM")
      if (allocated(error)) return
      call check(error, derived_catalog_requires("umo") == DERIVED_REQ_NONE .and. &
                 derived_catalog_requires("vmo") == DERIVED_REQ_NONE, "umo and vmo need nothing")
   end subroutine test_gate

end module test_ocean_gm_transport_diags
