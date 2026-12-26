module test_ocean_epbl_max_shear
   !! `[ocean.epbl] combine = "max_shear"`: the shear closure (kappa-shear or
   !! cascade shear adjustment) and ePBL combine by max with the background
   !! added outside,
   !!   kt = bg + max(kd_shear, kd_epbl),
   !!   kv = kv_bg + max(prandtl_turb*kd_shear, prandtl_epbl*kd_epbl),
   !! unlike "max" (max(bg, ePBL) + shear) and "add" (bg + shear + ePBL).
   !! `prandtl_turb` is 1 for shear adjustment.
   !!
   !! One column, one 0.2 m/s velocity jump (the shear diffusivity peaks at the
   !! jump interface B).  ePBL kd is imposed: far above the local shear at
   !! interface A, far below it at B.  Production order on this branch: seed
   !! background -> shear merge -> max_shear ePBL merge.
   !!   * A: kt == bg + kd_epbl, kv == kv_bg + Pr_epbl*kd_epbl
   !!   * B: kt == bg + kd_shear, kv == kv_bg + prandtl_turb*kd_shear
   !!   (1e-15 relative; Pr_epbl is deliberately != prandtl_turb)
   !! and "add" differs at both interfaces and "max" at A (they coincide at B), so the
   !! assertions cannot pass by accident.  Without a shear closure "max_shear" is
   !! bit-identical to "add"; with shear adjustment on a column without shear kt is
   !! too, and kv agrees to rounding.
   !!
   !! The `stage` cases run the real `vmix_apply_in_stage` (both closures solved
   !! there) and hold its kv/kt to the formulas above, so they fail if the shear
   !! solve or its merge comes after the ePBL merge.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, GRAVITY
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_vmix, only: ocean_vmix_t, vmix_seed_interior_none, VMIX_INTERIOR_NONE
   use rdb_ocean_vdiff, only: ocean_vdiff_t
   use rdb_ocean_bottom_drag, only: ocean_bottom_drag_t
   use rdb_ocean_dyn, only: ocean_dyn_t, vmix_apply_in_stage
   use rdb_ocean_kappa_shear, only: ocean_kappa_shear_t, kappa_shear_compute, &
                                    kappa_shear_merge_into_kv_kt
   use rdb_ocean_shear_adjust, only: ocean_shear_adjust_t, shear_adjust_compute, &
                                     shear_adjust_merge_into_kv_kt
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_epbl, only: ocean_epbl_t, epbl_merge_into_kv_kt, epbl_merge_max_shear, &
                             parse_epbl_combine, EPBL_COMBINE_ADD, EPBL_COMBINE_MAX, &
                             EPBL_COMBINE_MAX_SHEAR
   use rdb_eos, only: EOS_VARIANT_LINEAR
   implicit none
   private

   public :: collect_ocean_epbl_max_shear_tests

   integer, parameter :: NGHOST = 2, NZK = 12, KJ = 6
   integer, parameter :: KA = 3, KB = KJ + 1
   real(wp), parameter :: DZ = 5.0_wp, N2 = 3.0e-5_wp, DU = 0.2_wp
   real(wp), parameter :: KT_BG = 3.0e-5_wp, KV_BG = 2.0e-4_wp
   real(wp), parameter :: PR_EPBL = 1.5_wp
   real(wp), parameter :: KD_A = 0.05_wp, KD_B = 1.0e-4_wp
   real(wp), parameter :: RHO0 = 1025.0_wp, ALPHA = RHO0*2.0e-4_wp, BETA = RHO0*7.6e-4_wp
   real(wp), parameter :: DT = 1800.0_wp
   real(wp), parameter :: TAU = 0.4_wp
      !! Wind stress of the `stage` cases (N/m^2).
   integer, parameter :: SHEAR_NONE = 0, SHEAR_KAPPA = 1, SHEAR_ADJUST = 2
      !! Shear closure of a run.

contains

   subroutine collect_ocean_epbl_max_shear_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("epbl_max_shear_two_interfaces", test_two_interfaces), &
                  new_unittest("epbl_max_shear_two_interfaces_shadj", test_two_interfaces_shadj), &
                  new_unittest("epbl_max_shear_no_shear_is_add", test_no_shear_is_add), &
                  new_unittest("epbl_max_shear_no_shear_is_add_shadj", test_no_shear_is_add_shadj), &
                  new_unittest("epbl_max_shear_stage_order", test_stage_order), &
                  new_unittest("epbl_max_shear_stage_order_shadj", test_stage_order_shadj), &
                  new_unittest("epbl_combine_parse", test_parse) &
                  ]
   end subroutine collect_ocean_epbl_max_shear_tests

   subroutine make_column(grid, ms, vmix, ks, sa, ep, mode, du)
      !! The column with a velocity jump `du`, the background and the three closure slots.
      type(hgrid_t), intent(inout) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_vmix_t), intent(inout) :: vmix
      type(ocean_kappa_shear_t), intent(inout) :: ks
      type(ocean_shear_adjust_t), intent(inout) :: sa
      type(ocean_epbl_t), intent(inout) :: ep
      integer, intent(in) :: mode
      real(wp), intent(in) :: du
      real(wp) :: dtdz
      integer :: k

      call grid%init(4, 4, NGHOST, 1.0_wp, 1.0_wp)
      ms%nz_ml = NZK
      call ms%init(grid)
      call vmix%init(grid, nz_ml=NZK)
      vmix%use_closure = .true.
      vmix%use_kpp = .false.
      vmix%interior_closure = VMIX_INTERIOR_NONE
      vmix%pp81_nu_bg = KV_BG
      vmix%pp81_kappa_bg = KT_BG
      call vmix%seed_backgrounds()
      call ks%init(grid, nz_ml=NZK)
      ks%eos%variant = EOS_VARIANT_LINEAR
      ks%eos%alpha_T = ALPHA
      ks%eos%beta_S = BETA
      ks%eos%rho0 = RHO0
      ks%rho0 = RHO0
      call ks%set_f_centre(grid, 1.0e-4_wp, 0.0_wp, 0.0_wp)
      call sa%init(grid, nz_ml=NZK)
      sa%eos = ks%eos
      sa%rho0 = RHO0
      call ep%init(grid, nz_ml=NZK)
      ep%eos = ks%eos
      ep%rho0 = RHO0
      ep%prandtl = PR_EPBL
      ep%combine_mode = mode

      dtdz = N2*RHO0/(GRAVITY*ALPHA)
      ms%h_layer = DZ
      ms%u_face_x_layer = 0.0_wp
      ms%v_face_y_layer = 0.0_wp
      do k = 1, NZK
         ms%tracers(ms%idx_temperature)%c(:, :, k) = (20.0_wp + dtdz*DZ*real(k - NZK, wp))
         ms%tracers(ms%idx_salinity)%c(:, :, k) = 35.0_wp
         if (k > KJ) ms%u_face_x_layer(:, :, k) = du
      end do
   end subroutine make_column

   subroutine run_column(mode, shear, du, kv, kt, kd_shear, prandtl_turb)
      !! Seed -> [shear merge] -> ePBL merge of the requested mode, on the
      !! device.  Returns kv/kt and the shear closure's kd_int at the probe.
      integer, intent(in) :: mode, shear
      real(wp), intent(in) :: du
      real(wp), intent(out) :: kv(NZK + 1), kt(NZK + 1), kd_shear(NZK + 1), prandtl_turb
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vmix_t) :: vmix
      type(ocean_kappa_shear_t) :: ks
      type(ocean_shear_adjust_t) :: sa
      type(ocean_epbl_t) :: ep
      integer :: i, j

      call make_column(grid, ms, vmix, ks, sa, ep, mode, du)
      ep%kd_int = 0.0_wp
      ep%kd_int(:, :, probe_a(shear)) = KD_A
      ep%kd_int(:, :, KB) = KD_B

      !$acc enter data copyin(ms)
      call ms%enter_data()
      !$acc enter data copyin(vmix)
      call vmix%enter_data()
      !$acc enter data copyin(ks)
      call ks%enter_data()
      !$acc enter data copyin(sa)
      call sa%enter_data()
      !$acc enter data copyin(ep)
      call ep%enter_data()
      call vmix_seed_interior_none(grid, vmix, ms)
      if (shear == SHEAR_KAPPA) then
         call kappa_shear_compute(grid, ks, ms, DT)
         call kappa_shear_merge_into_kv_kt(ks, grid%nx_total, grid%ny_total, NZK + 1, vmix%kv, vmix%kt)
      else if (shear == SHEAR_ADJUST) then
         call shear_adjust_compute(grid, sa, ms, DT)
         call shear_adjust_merge_into_kv_kt(sa, grid%nx_total, grid%ny_total, NZK + 1, vmix%kv, vmix%kt)
      end if
      if (mode == EPBL_COMBINE_MAX_SHEAR .and. shear == SHEAR_ADJUST) then
         call epbl_merge_max_shear(ep, grid%nx_total, grid%ny_total, NZK + 1, vmix%kv, vmix%kt, &
                                   sa%kd_int, 1.0_wp)
      else if (mode == EPBL_COMBINE_MAX_SHEAR .and. shear == SHEAR_KAPPA) then
         call epbl_merge_max_shear(ep, grid%nx_total, grid%ny_total, NZK + 1, vmix%kv, vmix%kt, &
                                   ks%kd_int, ks%prandtl_turb)
      else
         call epbl_merge_into_kv_kt(ep, grid%nx_total, grid%ny_total, NZK + 1, vmix%kv, vmix%kt)
      end if
      !$acc update self(vmix%kv, vmix%kt, ks%kd_int, sa%kd_int)
      call ep%exit_data()
      !$acc exit data delete(ep)
      call sa%exit_data()
      !$acc exit data delete(sa)
      call ks%exit_data()
      !$acc exit data delete(ks)
      call vmix%exit_data()
      !$acc exit data delete(vmix)
      call ms%exit_data()
      !$acc exit data delete(ms)
      i = grid%nx_total/2; j = grid%ny_total/2
      kv = vmix%kv(i, j, :)
      kt = vmix%kt(i, j, :)
      if (shear == SHEAR_ADJUST) then
         kd_shear = sa%kd_int(i, j, :)
         prandtl_turb = 1.0_wp
      else
         kd_shear = ks%kd_int(i, j, :)
         prandtl_turb = ks%prandtl_turb
      end if
      call ep%destroy(); call sa%destroy(); call ks%destroy(); call vmix%destroy(); call ms%destroy()
   end subroutine run_column

   subroutine run_stage(mode, shear, kv, kt, kd_shear, kd_epbl, prandtl_turb)
      !! Stage 1 of a thermo step through `vmix_apply_in_stage`, wind on: ePBL and the shear
      !! closure are both solved and merged there.
      integer, intent(in) :: mode, shear
      real(wp), intent(out) :: kv(NZK + 1), kt(NZK + 1), kd_shear(NZK + 1), kd_epbl(NZK + 1)
      real(wp), intent(out) :: prandtl_turb
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vmix_t) :: vmix
      type(ocean_vdiff_t) :: vd
      type(ocean_bottom_drag_t) :: bd
      type(ocean_dyn_t) :: dyn
      type(ocean_kappa_shear_t) :: ks
      type(ocean_shear_adjust_t) :: sa
      type(ocean_surface_flux_t) :: sf
      type(ocean_surface_stress_t) :: ss
      type(ocean_epbl_t) :: ep
      integer :: i, j

      call make_column(grid, ms, vmix, ks, sa, ep, mode, DU)
      ep%enable = .true.
      ks%enable = shear == SHEAR_KAPPA
      sa%enable = shear == SHEAR_ADJUST
      call vd%init(grid, nz_ml=NZK)
      call bd%init(grid, nz_ml=NZK)
      call dyn%init(grid, nz_ml=NZK)
      call ss%init(grid, nz_ml=NZK)
      call sf%init(grid)
      call ss%set_wind_stress_const(TAU, 0.0_wp)

      !$acc enter data copyin(ms, vmix, vd, bd, dyn, ks, sa, sf, ss, ep)
      call ms%enter_data(); call vmix%enter_data(); call vd%enter_data(); call bd%enter_data()
      call dyn%enter_data(); call ks%enter_data(); call sa%enter_data(); call sf%enter_data()
      call ss%enter_data(); call ep%enter_data()
      call vmix_apply_in_stage(grid, dyn, vmix, vd, ss, bd, ms, DT, 1, sf=sf, epbl=ep, kshear=ks, shadj=sa)
      !$acc update self(vmix%kv, vmix%kt, ks%kd_int, sa%kd_int, ep%kd_int)
      call ep%exit_data(); call ss%exit_data(); call sf%exit_data(); call sa%exit_data()
      call ks%exit_data(); call dyn%exit_data(); call bd%exit_data(); call vd%exit_data()
      call vmix%exit_data(); call ms%exit_data()
      !$acc exit data delete(ms, vmix, vd, bd, dyn, ks, sa, sf, ss, ep)

      i = grid%nx_total/2; j = grid%ny_total/2
      kv = vmix%kv(i, j, :)
      kt = vmix%kt(i, j, :)
      kd_epbl = ep%kd_int(i, j, :)
      if (shear == SHEAR_ADJUST) then
         kd_shear = sa%kd_int(i, j, :)
         prandtl_turb = 1.0_wp
      else
         kd_shear = ks%kd_int(i, j, :)
         prandtl_turb = ks%prandtl_turb
      end if
      call ep%destroy(); call ss%destroy(); call sf%destroy(); call sa%destroy(); call ks%destroy()
      call dyn%destroy(); call bd%destroy(); call vd%destroy(); call vmix%destroy(); call ms%destroy()
   end subroutine run_stage

   pure function probe_a(shear) result(k)
      !! Interface A: shear adjustment mixes only next to the jump, kappa-shear further away too.
      integer, intent(in) :: shear
      integer :: k
      k = merge(KB - 1, KA, shear == SHEAR_ADJUST)
   end function probe_a

   pure function close_rel(a, b) result(ok)
      real(wp), intent(in) :: a, b
      logical :: ok
      ok = abs(a - b) <= 1.0e-15_wp*abs(b)
   end function close_rel

   subroutine test_two_interfaces(error)
      type(error_type), allocatable, intent(out) :: error

      call check_two_interfaces(error, SHEAR_KAPPA)
   end subroutine test_two_interfaces

   subroutine test_two_interfaces_shadj(error)
      type(error_type), allocatable, intent(out) :: error

      call check_two_interfaces(error, SHEAR_ADJUST)
   end subroutine test_two_interfaces_shadj

   subroutine check_two_interfaces(error, shear)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: shear
      real(wp) :: kv(NZK + 1), kt(NZK + 1), kd_s(NZK + 1), pt
      real(wp) :: kv_a(NZK + 1), kt_a(NZK + 1), kv_m(NZK + 1), kt_m(NZK + 1)
      integer :: ia
      ia = probe_a(shear)
      checks: block
         call run_column(EPBL_COMBINE_MAX_SHEAR, shear, DU, kv, kt, kd_s, pt)
         call check(error, kd_s(ia) < 0.25_wp*KD_A .and. kd_s(ia) > 0.0_wp .and. kd_s(KB) > 100.0_wp*KD_B, &
                    "test setup: need shear < ePBL at A and shear >> ePBL at B")
         if (allocated(error)) exit checks
         call check(error, close_rel(kt(ia), KT_BG + KD_A), "A: kt must be bg + kd_epbl")
         if (allocated(error)) exit checks
         call check(error, close_rel(kv(ia), KV_BG + PR_EPBL*KD_A), "A: kv must be kv_bg + Pr*kd_epbl")
         if (allocated(error)) exit checks
         call check(error, close_rel(kt(KB), KT_BG + kd_s(KB)), "B: kt must be bg + kd_shear")
         if (allocated(error)) exit checks
         call check(error, close_rel(kv(KB), KV_BG + pt*kd_s(KB)), "B: kv must be kv_bg + kv_shear")
         if (allocated(error)) exit checks
         ! Discrimination: "add" and "max" disagree with max_shear at both interfaces.
         call run_column(EPBL_COMBINE_ADD, shear, DU, kv_a, kt_a, kd_s, pt)
         call run_column(EPBL_COMBINE_MAX, shear, DU, kv_m, kt_m, kd_s, pt)
         call check(error,.not. close_rel(kt_a(ia), kt(ia)) .and. .not. close_rel(kt_a(KB), kt(KB)), &
                    "add must differ from max_shear at both interfaces")
         if (allocated(error)) exit checks
         call check(error,.not. close_rel(kt_m(ia), kt(ia)), &
                    "max must differ from max_shear at A (it drops the background there)")
      end block checks
   end subroutine check_two_interfaces

   subroutine test_no_shear_is_add(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: kv1(NZK + 1), kt1(NZK + 1), kv2(NZK + 1), kt2(NZK + 1), kd_s(NZK + 1), pt
      checks: block
         call run_column(EPBL_COMBINE_MAX_SHEAR, SHEAR_NONE, DU, kv1, kt1, kd_s, pt)
         call run_column(EPBL_COMBINE_ADD, SHEAR_NONE, DU, kv2, kt2, kd_s, pt)
         call check(error, all(kt1 == kt2) .and. all(kv1 == kv2), &
                    "max_shear without a shear closure must equal add exactly")
         if (allocated(error)) exit checks
         call check(error, close_rel(kt1(KA), KT_BG + KD_A) .and. close_rel(kv1(KB), KV_BG + PR_EPBL*KD_B), &
                    "no-shear column must be bg + ePBL (test is not vacuous)")
      end block checks
   end subroutine test_no_shear_is_add

   subroutine test_no_shear_is_add_shadj(error)
      !! Shear adjustment on, column at rest: its kd is 0, so "max_shear" is "add": kt to the bit, kv to rounding.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: kv1(NZK + 1), kt1(NZK + 1), kv2(NZK + 1), kt2(NZK + 1), kd_s(NZK + 1), pt
      checks: block
         call run_column(EPBL_COMBINE_MAX_SHEAR, SHEAR_ADJUST, 0.0_wp, kv1, kt1, kd_s, pt)
         call check(error, all(kd_s == 0.0_wp), "test setup: no shear, no shear diffusivity")
         if (allocated(error)) exit checks
         call run_column(EPBL_COMBINE_ADD, SHEAR_ADJUST, 0.0_wp, kv2, kt2, kd_s, pt)
         call check(error, all(kt1 == kt2), "max_shear on a column without shear must equal add: kt, exactly")
         if (allocated(error)) exit checks
         ! A compiler may fuse the multiply and add of "add", but not across the max of "max_shear".
         call check(error, all(abs(kv1 - kv2) <= 1.0e-15_wp*kv2), &
                    "max_shear on a column without shear must equal add: kv, to rounding")
         if (allocated(error)) exit checks
         call check(error, close_rel(kt1(probe_a(SHEAR_ADJUST)), KT_BG + KD_A) .and. &
                    close_rel(kv1(KB), KV_BG + PR_EPBL*KD_B), &
                    "no-shear column must be bg + ePBL (test is not vacuous)")
      end block checks
   end subroutine test_no_shear_is_add_shadj

   subroutine test_stage_order(error)
      type(error_type), allocatable, intent(out) :: error

      call check_stage_order(error, SHEAR_KAPPA)
   end subroutine test_stage_order

   subroutine test_stage_order_shadj(error)
      type(error_type), allocatable, intent(out) :: error

      call check_stage_order(error, SHEAR_ADJUST)
   end subroutine test_stage_order_shadj

   subroutine check_stage_order(error, shear)
      !! `vmix_apply_in_stage` gives bg + max(shear, ePBL) under "max_shear" and
      !! bg + shear + ePBL under "add", at every interior interface.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: shear
      real(wp) :: kv(NZK + 1), kt(NZK + 1), kd_s(NZK + 1), kd_e(NZK + 1), pt
      integer :: k
      checks: block
         call run_stage(EPBL_COMBINE_MAX_SHEAR, shear, kv, kt, kd_s, kd_e, pt)
         call check(error, any(kd_s > kd_e .and. kd_e > 1.0e-6_wp) .and. any(kd_e > 1.0e-6_wp .and. kd_e > kd_s), &
                    "test setup: need both signs of shear - ePBL, one inside the ePBL layer")
         if (allocated(error)) exit checks
         do k = 2, NZK
            call check(error, abs(kt(k) - (KT_BG + max(kd_s(k), kd_e(k)))) <= 1.0e-14_wp*kt(k), &
                       "max_shear: kt must be bg + max(shear, ePBL)")
            if (allocated(error)) exit checks
            call check(error, abs(kv(k) - (KV_BG + max(pt*kd_s(k), PR_EPBL*kd_e(k)))) <= 1.0e-14_wp*kv(k), &
                       "max_shear: kv must be kv_bg + max(kv_shear, Pr*ePBL)")
            if (allocated(error)) exit checks
         end do
         call run_stage(EPBL_COMBINE_ADD, shear, kv, kt, kd_s, kd_e, pt)
         do k = 2, NZK
            call check(error, abs(kt(k) - (KT_BG + kd_s(k) + kd_e(k))) <= 1.0e-14_wp*kt(k), &
                       "add: kt must be bg + shear + ePBL")
            if (allocated(error)) exit checks
         end do
      end block checks
   end subroutine check_stage_order

   subroutine test_parse(error)
      type(error_type), allocatable, intent(out) :: error
      checks: block
         call check(error, parse_epbl_combine("max_shear") == EPBL_COMBINE_MAX_SHEAR .and. &
                    parse_epbl_combine("add") == EPBL_COMBINE_ADD .and. &
                    parse_epbl_combine("max") == EPBL_COMBINE_MAX .and. &
                    parse_epbl_combine("max_shea") < 0, "combine parser")
      end block checks
   end subroutine test_parse

end module test_ocean_epbl_max_shear
