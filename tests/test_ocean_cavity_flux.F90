!! Analytical + contract tests for the ice-shelf basal-melt COUPLING
!! (`[ocean.cavity_melt]`): the far-field sampler, the masked 2-D
!! driver, the two owned surface-flux components, the budget, the status
!! accounting and the refusal matrix.
module test_ocean_cavity_flux
   !! The kernel itself is tested to a 17-digit oracle in `test_ocean_cavity_melt`; nothing
   !! here re-derives three-equation physics. This suite pins what lies between the ocean
   !! state and that kernel:
   !!
   !!   * the far field is sampled over metres, thickness-weighted, with a partial last
   !!     layer and vanished layers skipped;
   !!   * the 2-D driver reproduces scalar `cavity_melt_point` calls and leaves uncovered
   !!     columns exactly zero;
   !!   * the delivered signs cool and freshen;
   !!   * the virtual salt flux is the dilution identity, so heat and salt budgets close to
   !!     round-off through the production assembler and apply path;
   !!   * deeper ice gives more melt, through `ms%p_top` (the ice pump);
   !!   * a non-finite covered column is fatal; a refused one is counted with zero melt;
   !!   * every v1 gap is a configure refusal, not silence;
   !!   * under `ts_convention="cons_abs"` the same physical water melts the same, on the
   !!     solver's own liquidus, with SA and CT budgets closed (`cavity_ctsa_*`).
   !!
   !! `mem:separate`: kernels get device-present arrays (state objects via their own
   !! `enter_data`, scratch via `!$acc enter data`), and host read-backs are `!$acc update self`
   !! of component arrays, never of an aggregate derived type. Inert on the host build, so a
   !! green gfortran run proves nothing about device data motion.
   !!
   !! Tolerances are stated. Bit-equality across two code paths is never used: an
   !! FMA-contracting build may round them differently.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use rdb_constants, only: wp, RHO_WATER, H_VANISHED
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_grid, only: hgrid_t
   use rdb_eos, only: eos_t, eos_apply_tfreeze_set, eos_freezing_point, &
                      TFREEZE_SET_ISOMIP, TFREEZE_SET_SEAICE, eos_apply_ts_convention, &
                      TS_CONS_ABS, TFREEZE_FORM_LINEAR, TFREEZE_FORM_TEOS_POLY
   use rdb_teos10_convert, only: ct_from_pt, pt_from_ct, sr_from_sp, sp_from_sr, ct_freezing_poly
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t, ocean_surface_flux_assemble, &
                                     ocean_surface_flux_apply_tracers, &
                                     ocean_surface_flux_apply_sw_penetration, &
                                     ocean_surface_restore_apply_tracers
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t, &
                                       ocean_surface_stress_apply_cover
   use rdb_ocean_top_drag, only: top_drag_fill_face_cover_impl
   use rdb_ocean_cavity_melt, only: cavity_melt_point, cavity_ustar, &
                                    ocean_cavity_exchange_t, ocean_cavity_ice_t, &
                                    ocean_cavity_const_t, CAVITY_MELT_OK, &
                                    cavity_melt_columns_2d, CAVITY_FW_MASS, &
                                    CAVITY_LAW_CONST_GAMMA, CAVITY_LAW_HJ99, &
                                    CAVITY_LAW_YUNG25, &
                                    CAVITY_ICE_INSULATING, CAVITY_ICE_ADV_DIFF, &
                                    CAVITY_MELT_BAD_INPUT, &
                                    CAVITY_GAMMA_T_ISOMIP, CAVITY_GAMMA_RATIO_ISOMIP
   use rdb_ocean_cavity_flux, only: ocean_cavity_flux_t, ocean_cavity_flux_step, &
                                    ocean_cavity_mass_step, &
                                    cavity_far_field_impl, cavity_flux_fill_impl, &
                                    cavity_status_counts_impl, cavity_melt_status_is_fatal
   use rdb_ocean_setup, only: cavity_resolve_gamma_s
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_CONFIG_VALIDATE
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   implicit none
   private

   public :: collect_ocean_cavity_flux_tests

   integer, parameter :: NGHOST = 2
   integer, parameter :: NX_PHYS = 4
   integer, parameter :: NY_PHYS = 3
   integer, parameter :: NZ = 4
   real(wp), parameter :: DX = 2000.0_wp
   real(wp), parameter :: DY = 2000.0_wp

   ! A deliberately WARM cavity: +0.5 degC at S = 34.6 under 500 m of ice
   ! melts at a few tens of m/yr, i.e. comfortably above round-off in
   ! every assertion below without being a physically silly state.
   real(wp), parameter :: T_WARM = 0.5_wp
   real(wp), parameter :: S_REF = 34.6_wp
   real(wp), parameter :: T_COLD = -2.6_wp
      !! 0.36 degC below the ISOMIP+ freezing point at `S_REF`, `P_DRAFT`: the ice base refreezes.
   real(wp), parameter :: P_DRAFT = 4.5e6_wp
      !! ~500 m of ice, `rho_i*g*h` in Pa.
   real(wp), parameter :: H0 = 50.0_wp
   real(wp), parameter :: FAR_DEPTH = 10.0_wp
   real(wp), parameter :: F_COR = -1.4e-4_wp

   real(wp), parameter :: TOL_PATH = 1.0e-12_wp
      !! Relative tolerance for "two code paths, one algebra" (FMA).
   real(wp), parameter :: TOL_EXACT = 1.0e-14_wp
      !! Relative tolerance for a thickness-weighted mean of exact data.
   real(wp), parameter :: TOL_CTSA = 1.0e-11_wp
      !! True relative tolerance for "the same water in CT/SA and in theta/SP". The theta round
      !! trip is good to 6e-15 degC and SP to one rounding, so over the smallest thermal driving
      !! used here (about 0.36 degC) melt moves by 2e-14. A missed conversion moves it by 6e-4
      !! (temperature) or 2e-3 (salinity).
   real(wp), parameter :: TOL_CTSA_IMPLICIT = 1.0e-9_wp
      !! The same for `hj99` / `yung25`, whose bisection stops at 1e-13 in `ln(L+)`.

contains

   subroutine collect_ocean_cavity_flux_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("cavity_far_field_uniform_is_exact", test_ff_uniform), &
                  new_unittest("cavity_far_field_partial_layer_weighted", test_ff_partial), &
                  new_unittest("cavity_far_field_depth_exceeds_column", test_ff_deep), &
                  new_unittest("cavity_far_field_skips_vanished_layers", test_ff_vanished), &
                  new_unittest("cavity_far_field_velocity_is_centred", test_ff_velocity), &
                  new_unittest("cavity_far_field_inactive_off_cover", test_ff_mask), &
                  new_unittest("cavity_driver_matches_scalar_kernel", test_driver_vs_kernel), &
                  new_unittest("cavity_flux_signs_cool_and_freshen", test_flux_signs), &
                  new_unittest("cavity_virtual_salt_is_dilution_identity", test_virtual_salt), &
                  new_unittest("cavity_budget_closes_to_roundoff", test_budget_closes), &
                  new_unittest("cavity_ice_pump_deeper_melts_more", test_ice_pump), &
                  new_unittest("cavity_status_nonfinite_is_fatal", test_status_nonfinite), &
                  new_unittest("cavity_status_fresh_column_counted", test_status_fresh), &
                  new_unittest("cavity_gamma_s_sentinel_resolves", test_gamma_s_sentinel), &
                  new_unittest("cavity_melt_off_is_placeholder", test_off_placeholder), &
                  new_unittest("cavity_cover_absent_is_unmasked", test_cover_absent), &
                  new_unittest("cavity_cover_stress_zero_wind_under_ice", test_cover_stress), &
                  new_unittest("cavity_cover_face_rule_matches_top_drag", &
                               test_cover_face_rule), &
                  new_unittest("cavity_cover_assembler_masks_atmosphere", test_cover_assemble), &
                  new_unittest("cavity_cover_blocks_sw_and_restore", test_cover_sw_restore), &
                  new_unittest("cavity_cover_budget_closes_both_sources", test_cover_budget), &
                  new_unittest("cavity_melt_validate_refusals", test_validate_refusals), &
                  new_unittest("cavity_ctsa_melt_matches_theta_sp", test_ctsa_same_water), &
                  new_unittest("cavity_ctsa_refreeze_matches_hand_solve", test_ctsa_refreeze), &
                  new_unittest("cavity_ctsa_interface_on_own_liquidus", test_ctsa_liquidus), &
                  new_unittest("cavity_ctsa_virtual_budget_closes", test_ctsa_virtual_budget), &
                  new_unittest("cavity_ctsa_mass_budget_closes_exactly", test_ctsa_mass_budget), &
                  new_unittest("cavity_pot_prac_solve_is_untouched", test_pot_prac_untouched), &
                  new_unittest("cavity_ctsa_slot_eos_mismatch_refused", test_ctsa_mismatch), &
                  new_unittest("cavity_ctsa_validate_accepts", test_ctsa_validate) &
                  ]
   end subroutine collect_ocean_cavity_flux_tests

   ! ------------------------------------------------------------------
   ! Helpers
   ! ------------------------------------------------------------------

   function make_eos_isomip() result(eos)
      !! The ISOMIP+ liquidus, through the PRODUCTION handle path — never
      !! a local copy of the coefficients.
      type(eos_t) :: eos
      call eos_apply_tfreeze_set(eos, TFREEZE_SET_ISOMIP)
   end function make_eos_isomip

   pure function default_par() result(par)
      !! The shipped default exchange bundle: `const_gamma` at the
      !! ISOMIP+ coefficients.
      type(ocean_cavity_exchange_t) :: par
      par%gamma_t_coeff = CAVITY_GAMMA_T_ISOMIP
      par%gamma_s_coeff = CAVITY_GAMMA_T_ISOMIP/CAVITY_GAMMA_RATIO_ISOMIP
      par%f_cor = F_COR
   end function default_par

   subroutine sample_one_column(nz, far_depth, h, t, s, u_w, u_e, v_s, v_n, &
                                active, t_far, s_far, u_far, v_far)
      !! Run `cavity_far_field_impl` on a ONE-cell plane with a given
      !! column, with the full `mem:separate` dance (the impl is a device
      !! kernel; its inputs and outputs must be mapped by this caller).
      integer, intent(in) :: nz
      real(wp), intent(in) :: far_depth
      real(wp), intent(in) :: h(nz), t(nz), s(nz)
      real(wp), intent(in) :: u_w(nz), u_e(nz), v_s(nz), v_n(nz)
      real(wp), intent(out) :: active, t_far, s_far, u_far, v_far
      real(wp) :: cover(1, 1), wet(1, 1)
      real(wp) :: h3(1, 1, nz), ht(1, 1, nz), hs(1, 1, nz)
      real(wp) :: uf(2, 1, nz), vf(1, 2, nz)
      real(wp) :: a2(1, 1), t2(1, 1), s2(1, 1), u2(1, 1), v2(1, 1)
      integer :: k

      cover = 1.0_wp
      wet = 1.0_wp
      do k = 1, nz
         h3(1, 1, k) = h(k)
         ht(1, 1, k) = t(k)
         hs(1, 1, k) = s(k)
         uf(1, 1, k) = u_w(k)
         uf(2, 1, k) = u_e(k)
         vf(1, 1, k) = v_s(k)
         vf(1, 2, k) = v_n(k)
      end do

      !$acc enter data copyin(cover, wet, h3, ht, hs, uf, vf) &
      !$acc&           create(a2, t2, s2, u2, v2)
      call cavity_far_field_impl(1, 1, nz, far_depth, cover, wet, h3, ht, hs, uf, vf, &
                                 a2, t2, s2, u2, v2)
      !$acc update self(a2, t2, s2, u2, v2)
      !$acc exit data delete(cover, wet, h3, ht, hs, uf, vf, a2, t2, s2, u2, v2)

      active = a2(1, 1)
      t_far = t2(1, 1)
      s_far = s2(1, 1)
      u_far = u2(1, 1)
      v_far = v2(1, 1)
   end subroutine sample_one_column

   subroutine build_cavity_plane(grid, metrics, ms, sf, cav, eos, p_top_val, t_val, &
                                 u_val, cover_x_max, ctsa)
      !! Build a small covered plane: metrics with a cavity, a uniform
      !! stratification-free column, the surface-flux component set, and
      !! a configured melt slot — then map all of it to the device.
      !!
      !! `cover_x_max` is the last PHYSICAL i index that carries ice, so
      !! a single call gives a plane with BOTH covered and uncovered
      !! columns (the calving-front geometry the driver must handle).
      type(hgrid_t), intent(out) :: grid
      type(ocean_metrics_t), intent(inout) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(ocean_cavity_flux_t), intent(inout) :: cav
      type(eos_t), intent(out) :: eos
      real(wp), intent(in) :: p_top_val, t_val, u_val
      integer, intent(in) :: cover_x_max
      logical, intent(in), optional :: ctsa
         !! `.true.` => the SAME water (`t_val` is theta, `S_REF` is SP) stored as CT/SA, with an
         !! EOS handle on the TEOS-10 polynomial and the SEA-ICE linear set: neither is the melt
         !! law's liquidus, so a solver that reads either one is caught.
      integer :: i, j, nx, ny
      logical :: cons

      cons = .false.
      if (present(ctsa)) cons = ctsa

      call grid%init(NX_PHYS, NY_PHYS, NGHOST, DX, DY)
      nx = grid%nx_total
      ny = grid%ny_total

      metrics%use_cavity = .true.
      call make_cartesian_metrics(metrics, grid)

      ms%nz_ml = NZ
      call ms%init(grid)
      ms%h_layer = H0
      ms%tracers(ms%idx_temperature)%c = t_val
      ms%tracers(ms%idx_salinity)%c = S_REF
      if (cons) then
         ms%tracers(ms%idx_temperature)%c = ct_from_pt(sr_from_sp(S_REF), t_val)
         ms%tracers(ms%idx_salinity)%c = sr_from_sp(S_REF)
      end if
      ms%u_face_x_layer = u_val
      ms%v_face_y_layer = 0.0_wp
      ms%wet_mask = 1.0_wp
      ms%p_top = p_top_val

      call sf%init(grid)
      call sf%set_components(grid, .true.)
      call sf%set_surface_flux_const(0.0_wp, 0.0_wp)

      cav%enable = .true.
      cav%cons_abs = cons
      call cav%init(grid)
      cav%far_field_depth = FAR_DEPTH
      cav%s_ice = 0.0_wp
      cav%par = default_par()
      cav%f_cor = F_COR
      eos = make_eos_isomip()
      if (cons) then
         call eos_apply_tfreeze_set(eos, TFREEZE_SET_SEAICE)
         call eos_apply_ts_convention(eos, TS_CONS_ABS, TFREEZE_FORM_TEOS_POLY, 0.0_wp)
      end if

      ! Binary cover, exactly as `cavity_fill_cover_frac` builds it, but
      ! stopped at `cover_x_max` so the plane has a calving front.
      metrics%cover_frac = 0.0_wp
      do j = 1, ny
         do i = 1, nx
            if (i - NGHOST >= 1 .and. i - NGHOST <= cover_x_max) then
               metrics%cover_frac(i, j) = 1.0_wp
            end if
         end do
      end do

      ! `metrics%enter_data` already ran inside `make_cartesian_metrics`,
      ! so the cover mask written after it owes an explicit push — the
      ! canonical `mem:separate` trap (2).
      !$acc update device(metrics%cover_frac)
      !$acc enter data copyin(ms, sf, cav)
      call ms%enter_data()
      call sf%enter_data()
      call cav%enter_data()
   end subroutine build_cavity_plane

   subroutine teardown_cavity_plane(metrics, ms, sf, cav)
      type(ocean_metrics_t), intent(inout) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(ocean_cavity_flux_t), intent(inout) :: cav
      call cav%exit_data()
      call sf%exit_data()
      call ms%exit_data()
      !$acc exit data delete(ms, sf, cav)
      call cav%destroy()
      call sf%destroy()
      call ms%destroy()
      call destroy_cartesian_metrics(metrics)
   end subroutine teardown_cavity_plane

   pure function rel_diff(a, b) result(r)
      !! Relative difference with an absolute fallback, so a legitimately
      !! zero expectation does not divide by zero.
      real(wp), intent(in) :: a, b
      real(wp) :: r
      r = abs(a - b)/max(abs(b), 1.0_wp)
   end function rel_diff

   ! ------------------------------------------------------------------
   ! Far-field sampler
   ! ------------------------------------------------------------------

   subroutine test_ff_uniform(error)
      !! A uniform column returns its own values EXACTLY, whatever the
      !! sampling depth — the thickness weights sum to one.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(NZ), t(NZ), s(NZ), uw(NZ), ue(NZ), vs(NZ), vn(NZ)
      real(wp) :: act, tf, sf_, uf, vf

      h = H0
      t = T_WARM
      s = S_REF
      uw = 0.03_wp
      ue = 0.03_wp
      vs = -0.01_wp
      vn = -0.01_wp

      call sample_one_column(NZ, FAR_DEPTH, h, t, s, uw, ue, vs, vn, act, tf, sf_, uf, vf)
      call check(error, act > 0.5_wp, "a covered wet column with mass must be active")
      if (allocated(error)) return
      call check(error, rel_diff(tf, T_WARM) <= TOL_EXACT, "uniform T sampled exactly")
      if (allocated(error)) return
      call check(error, rel_diff(sf_, S_REF) <= TOL_EXACT, "uniform S sampled exactly")
      if (allocated(error)) return
      call check(error, rel_diff(uf, 0.03_wp) <= TOL_EXACT, "uniform u sampled exactly")
      if (allocated(error)) return
      call check(error, rel_diff(vf, -0.01_wp) <= TOL_EXACT, "uniform v sampled exactly")
   end subroutine test_ff_uniform

   subroutine test_ff_partial(error)
      !! A two-layer step profile with `far_field_depth` CUTTING the
      !! second layer must give the exact thickness-weighted mean — this
      !! is the "metres, not layers" contract, and it is the one thing a
      !! "just take layer nz" implementation gets wrong.
      !!
      !! Surface layer (k = nz) is 4 m at T = 1.0; the far field is 10 m,
      !! so 6 m of the next layer (T = -1.0) is included:
      !!   T_far = (4*1.0 + 6*(-1.0))/10 = -0.2 exactly.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(NZ), t(NZ), s(NZ), uw(NZ), ue(NZ), vs(NZ), vn(NZ)
      real(wp) :: act, tf, sf_, uf, vf, expect_t, expect_s

      h = 100.0_wp
      h(NZ) = 4.0_wp
      h(NZ - 1) = 20.0_wp
      t = -1.0_wp
      t(NZ) = 1.0_wp
      s = 34.0_wp
      s(NZ) = 35.0_wp
      uw = 0.0_wp
      ue = 0.0_wp
      vs = 0.0_wp
      vn = 0.0_wp

      expect_t = (4.0_wp*1.0_wp + 6.0_wp*(-1.0_wp))/10.0_wp
      expect_s = (4.0_wp*35.0_wp + 6.0_wp*34.0_wp)/10.0_wp

      call sample_one_column(NZ, 10.0_wp, h, t, s, uw, ue, vs, vn, act, tf, sf_, uf, vf)
      call check(error, act > 0.5_wp, "active")
      if (allocated(error)) return
      call check(error, rel_diff(tf, expect_t) <= TOL_EXACT, &
                 "partial-layer thickness-weighted T must be exact")
      if (allocated(error)) return
      call check(error, rel_diff(sf_, expect_s) <= TOL_EXACT, &
                 "partial-layer thickness-weighted S must be exact")
   end subroutine test_ff_partial

   subroutine test_ff_deep(error)
      !! `far_field_depth` >= the column thickness uses the WHOLE column
      !! and is not an error: the column-mean is the correct limit.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(NZ), t(NZ), s(NZ), uw(NZ), ue(NZ), vs(NZ), vn(NZ)
      real(wp) :: act, tf, sf_, uf, vf, expect_t
      integer :: k

      h = 5.0_wp
      t = [(real(k, wp), k=1, NZ)]
      s = S_REF
      uw = 0.0_wp
      ue = 0.0_wp
      vs = 0.0_wp
      vn = 0.0_wp
      expect_t = sum(t)/real(NZ, wp)

      call sample_one_column(NZ, 1.0e6_wp, h, t, s, uw, ue, vs, vn, act, tf, sf_, uf, vf)
      call check(error, act > 0.5_wp, "active")
      if (allocated(error)) return
      call check(error, rel_diff(tf, expect_t) <= TOL_EXACT, &
                 "far_field_depth beyond the column must average the whole column")
   end subroutine test_ff_deep

   subroutine test_ff_vanished(error)
      !! Vanished layers at the TOP of the stack are SKIPPED, not
      !! clamped: the sample starts at the first massive layer, and the
      !! answer is identical to a stack without them.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(NZ), t(NZ), s(NZ), uw(NZ), ue(NZ), vs(NZ), vn(NZ)
      real(wp) :: act, tf, sf_, uf, vf

      h = 100.0_wp
      h(NZ) = 0.5_wp*H_VANISHED
      h(NZ - 1) = 0.5_wp*H_VANISHED
      t = T_WARM
      t(NZ) = 999.0_wp
      t(NZ - 1) = -999.0_wp
      s = S_REF
      uw = 0.0_wp
      ue = 0.0_wp
      vs = 0.0_wp
      vn = 0.0_wp

      call sample_one_column(NZ, FAR_DEPTH, h, t, s, uw, ue, vs, vn, act, tf, sf_, uf, vf)
      call check(error, act > 0.5_wp, "a column with two vanished top layers is still active")
      if (allocated(error)) return
      call check(error, rel_diff(tf, T_WARM) <= TOL_EXACT, &
                 "vanished layers must contribute NOTHING (not even their tracer value)")
   end subroutine test_ff_vanished

   subroutine test_ff_velocity(error)
      !! The C-grid faces are averaged to the CELL CENTRE per layer, then
      !! averaged vertically.  An asymmetric face pair proves the centring
      !! actually happens rather than one face being picked.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(NZ), t(NZ), s(NZ), uw(NZ), ue(NZ), vs(NZ), vn(NZ)
      real(wp) :: act, tf, sf_, uf, vf

      h = H0
      t = T_WARM
      s = S_REF
      uw = 0.10_wp
      ue = 0.20_wp
      vs = -0.04_wp
      vn = 0.00_wp

      call sample_one_column(NZ, FAR_DEPTH, h, t, s, uw, ue, vs, vn, act, tf, sf_, uf, vf)
      call check(error, rel_diff(uf, 0.15_wp) <= TOL_EXACT, &
                 "u must be the 2-point face average, not a single face")
      if (allocated(error)) return
      call check(error, rel_diff(vf, -0.02_wp) <= TOL_EXACT, &
                 "v must be the 2-point face average")
   end subroutine test_ff_velocity

   subroutine test_ff_mask(error)
      !! Uncovered, dry, and all-vanished columns are INACTIVE with
      !! zeroed outputs — the three ways a column legitimately has no
      !! interface.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: cover(3, 1), wet(3, 1)
      real(wp) :: h3(3, 1, 1), ht(3, 1, 1), hs(3, 1, 1)
      real(wp) :: uf(4, 1, 1), vf(3, 2, 1)
      real(wp) :: a2(3, 1), t2(3, 1), s2(3, 1), u2(3, 1), v2(3, 1)

      cover = reshape([1.0_wp, 0.0_wp, 1.0_wp], [3, 1])
      wet = reshape([0.0_wp, 1.0_wp, 1.0_wp], [3, 1])
      h3 = reshape([0.5_wp*H_VANISHED, H0, H0], [3, 1, 1])
      ht = T_WARM
      hs = S_REF
      uf = 0.0_wp
      vf = 0.0_wp

      !$acc enter data copyin(cover, wet, h3, ht, hs, uf, vf) &
      !$acc&           create(a2, t2, s2, u2, v2)
      call cavity_far_field_impl(3, 1, 1, FAR_DEPTH, cover, wet, h3, ht, hs, uf, vf, &
                                 a2, t2, s2, u2, v2)
      !$acc update self(a2, t2, s2, u2, v2)
      !$acc exit data delete(cover, wet, h3, ht, hs, uf, vf, a2, t2, s2, u2, v2)

      call check(error, a2(1, 1) == 0.0_wp, "a DRY covered column must be inactive")
      if (allocated(error)) return
      call check(error, a2(2, 1) == 0.0_wp, "an UNCOVERED wet column must be inactive")
      if (allocated(error)) return
      call check(error, a2(3, 1) == 1.0_wp, "a covered wet massive column must be active")
      if (allocated(error)) return
      call check(error, t2(1, 1) == 0.0_wp .and. s2(2, 1) == 0.0_wp, &
                 "inactive columns must carry exactly zero, never a stale sample")
   end subroutine test_ff_mask

   ! ------------------------------------------------------------------
   ! Driver vs kernel
   ! ------------------------------------------------------------------

   subroutine test_driver_vs_kernel(error)
      !! On a plane with a calving front, every COVERED column's
      !! `(melt, T_b, S_b)` equals a direct scalar `cavity_melt_point`
      !! call on the sampled far field, and every UNCOVERED column is
      !! exactly zero.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      type(ocean_cavity_ice_t) :: ice
      type(ocean_cavity_const_t) :: const
      real(wp) :: us_ref, tb_ref, sb_ref, m_ref, q_ref
      integer :: ierr_ref, ierr_us, i, j, nx, ny, i_cov, i_open

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, &
                              0.05_wp, 2)
      nx = grid%nx_total
      ny = grid%ny_total

      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)

      !$acc update self(cav%melt, cav%t_b, cav%s_b, cav%ustar, cav%t_far, cav%s_far, &
      !$acc&            cav%u_far, cav%v_far, cav%active, cav%status)
      !$acc update self(sf%heat_cavity, sf%salt_cavity)

      i_cov = NGHOST + 1
      i_open = NGHOST + 4
      j = NGHOST + 1

      ! The scalar reference: the SAME sampled far field, through the
      ! scalar entry point, with no 2-D machinery in the way.
      call cavity_ustar(cav%u_far(i_cov, j), cav%v_far(i_cov, j), cav%cdrag_top, &
                        cav%u_tide, cav%ustar_min, us_ref, ierr_us)
      call cavity_melt_point(cav%t_far(i_cov, j), cav%s_far(i_cov, j), &
                             ms%p_top(i_cov, j), us_ref, cav%s_ice, cav%par, ice, &
                             eos, const, tb_ref, sb_ref, m_ref, q_ref, ierr_ref)

      call check(error, ierr_us == CAVITY_MELT_OK .and. ierr_ref == CAVITY_MELT_OK, &
                 "the reference scalar solve must succeed")
      if (allocated(error)) go to 900
      call check(error, m_ref > 0.0_wp, "warm water under ice must MELT (m_mass > 0)")
      if (allocated(error)) go to 900
      call check(error, rel_diff(cav%ustar(i_cov, j), us_ref) <= TOL_PATH, "u* matches")
      if (allocated(error)) go to 900
      call check(error, rel_diff(cav%melt(i_cov, j), m_ref) <= TOL_PATH, "melt matches")
      if (allocated(error)) go to 900
      call check(error, rel_diff(cav%t_b(i_cov, j), tb_ref) <= TOL_PATH, "T_b matches")
      if (allocated(error)) go to 900
      call check(error, rel_diff(cav%s_b(i_cov, j), sb_ref) <= TOL_PATH, "S_b matches")
      if (allocated(error)) go to 900

      ! Uncovered columns: EXACTLY zero, and OK status.
      call check(error, cav%active(i_open, j) == 0.0_wp, "beyond the front: inactive")
      if (allocated(error)) go to 900
      call check(error, cav%melt(i_open, j) == 0.0_wp .and. &
                 cav%t_b(i_open, j) == 0.0_wp .and. cav%s_b(i_open, j) == 0.0_wp, &
                 "an uncovered column must be EXACTLY zero, not nearly zero")
      if (allocated(error)) go to 900
      call check(error, cav%status(i_open, j) == CAVITY_MELT_OK, &
                 "an uncovered column is not a solver failure")
      if (allocated(error)) go to 900
      call check(error, sf%heat_cavity(i_open, j) == 0.0_wp .and. &
                 sf%salt_cavity(i_open, j) == 0.0_wp, &
                 "an uncovered column's flux components stay untouched at zero")
      if (allocated(error)) go to 900
      call check(error, cav%n_nonfinite_step == 0 .and. cav%n_not_converged_step == 0 &
                 .and. cav%n_no_root_step == 0 .and. cav%n_other_step == 0, &
                 "a healthy plane reports no refusals")
      if (allocated(error)) go to 900

      ! Every covered column carries the same state, so the whole covered
      ! band must agree with the one reference (a per-column indexing slip
      ! would show up here and nowhere else).
      do j = NGHOST + 1, ny - NGHOST
         do i = NGHOST + 1, NGHOST + 2
            if (rel_diff(cav%melt(i, j), m_ref) > TOL_PATH) then
               call check(error, .false., "every covered column must match the reference")
               go to 900
            end if
         end do
      end do

900   call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_driver_vs_kernel

   ! ------------------------------------------------------------------
   ! Signs
   ! ------------------------------------------------------------------

   subroutine test_flux_signs(error)
      !! Warm water under ice COOLS and FRESHENS the top of the column —
      !! asserted end to end, through the production assembler and apply
      !! path, on the actual tracer loads.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp) :: t_before, s_before, t_after, s_after
      integer :: i, j

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, &
                              0.05_wp, NX_PHYS)
      i = NGHOST + 1
      j = NGHOST + 1
      t_before = T_WARM
      s_before = S_REF

      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
      call ocean_surface_flux_assemble(grid, sf, ms)
      call ocean_surface_flux_apply_tracers(grid, sf, ms, 3600.0_wp)

      !$acc update self(sf%heat_cavity, sf%salt_cavity, sf%Q_heat, sf%Q_salt)
      !$acc update self(ms%tracers(ms%idx_temperature)%c, &
      !$acc&            ms%tracers(ms%idx_salinity)%c)

      t_after = ms%tracers(ms%idx_temperature)%c(i, j, NZ)
      s_after = ms%tracers(ms%idx_salinity)%c(i, j, NZ)

      call check(error, sf%heat_cavity(i, j) < 0.0_wp, &
                 "melting must take heat OUT of the ocean (heat_cavity < 0)")
      if (allocated(error)) go to 900
      call check(error, sf%salt_cavity(i, j) < 0.0_wp, &
                 "meltwater must FRESHEN (salt_cavity < 0)")
      if (allocated(error)) go to 900
      call check(error, sf%Q_heat(i, j) < 0.0_wp .and. sf%Q_salt(i, j) < 0.0_wp, &
                 "the assembler must carry both signs through to Q_heat/Q_salt")
      if (allocated(error)) go to 900
      call check(error, t_after < t_before, "the top layer must COOL")
      if (allocated(error)) go to 900
      call check(error, s_after < s_before, "the top layer must FRESHEN")
      if (allocated(error)) go to 900
      call check(error, sf%has_heat .and. sf%has_salt, &
                 "the filler must latch has_heat/has_salt host-side")

900   call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_flux_signs

   subroutine test_virtual_salt(error)
      !! The delivered salt component IS the dilution identity
      !! `-m_mass*(S_far - s_ice)`, to round-off.  This is the whole
      !! virtual-salt decision in one assertion: get it wrong and the
      !! meltwater buoyancy — the thing that drives a cavity — is wrong
      !! by a factor, with no other symptom.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp) :: expect
      integer :: i, j

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, &
                              0.05_wp, NX_PHYS)
      i = NGHOST + 1
      j = NGHOST + 1
      cav%s_ice = 2.0_wp
      !$acc update self(cav%active)
      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
      !$acc update self(cav%melt, cav%s_far, cav%q_ocean)
      !$acc update self(sf%heat_cavity, sf%salt_cavity)

      expect = -cav%melt(i, j)*(cav%s_far(i, j) - cav%s_ice)
      call check(error, rel_diff(sf%salt_cavity(i, j), expect) <= TOL_PATH, &
                 "salt_cavity must be -m_mass*(S_far - s_ice)")
      if (allocated(error)) go to 900
      call check(error, rel_diff(sf%heat_cavity(i, j), -cav%q_ocean(i, j)) <= TOL_PATH, &
                 "heat_cavity must be -q_ocean")

900   call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_virtual_salt

   ! ------------------------------------------------------------------
   ! Budget
   ! ------------------------------------------------------------------

   subroutine test_budget_closes(error)
      !! Over several thermo steps the change in the domain heat/salt
      !! integral equals the accumulated surface-budget contributor, to
      !! round-off — i.e. the cavity source is FULLY accounted for by the
      !! path the console reports, with no separate accumulator needed.
      !!
      !! Both sides are reduced with the same stencil the console uses
      !! (physical interior only), so the residual is pure summation
      !! error.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp) :: heat0, salt0, heat1, salt1, bud_h, bud_s, scale
      integer :: nx, ny, step
      integer, parameter :: N_STEP = 5
      real(wp), parameter :: DT = 1800.0_wp

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, &
                              0.05_wp, NX_PHYS - 1)
      nx = grid%nx_total
      ny = grid%ny_total
      scale = grid%dx*grid%dy*RHO_WATER

      heat0 = sum(ms%h_layer(NGHOST + 1:nx - NGHOST, NGHOST + 1:ny - NGHOST, :)* &
                  ms%tracers(ms%idx_temperature)%c(NGHOST + 1:nx - NGHOST, &
                                                   NGHOST + 1:ny - NGHOST, :))*scale
      salt0 = sum(ms%h_layer(NGHOST + 1:nx - NGHOST, NGHOST + 1:ny - NGHOST, :)* &
                  ms%tracers(ms%idx_salinity)%c(NGHOST + 1:nx - NGHOST, &
                                                NGHOST + 1:ny - NGHOST, :))*scale

      do step = 1, N_STEP
         call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
         call ocean_surface_flux_assemble(grid, sf, ms)
         call ocean_surface_flux_apply_tracers(grid, sf, ms, DT)
      end do

      !$acc update self(ms%tracers(ms%idx_temperature)%c, &
      !$acc&            ms%tracers(ms%idx_salinity)%c, &
      !$acc&            ms%heat_budget_surface, ms%salt_budget_surface)

      heat1 = sum(ms%h_layer(NGHOST + 1:nx - NGHOST, NGHOST + 1:ny - NGHOST, :)* &
                  ms%tracers(ms%idx_temperature)%c(NGHOST + 1:nx - NGHOST, &
                                                   NGHOST + 1:ny - NGHOST, :))*scale
      salt1 = sum(ms%h_layer(NGHOST + 1:nx - NGHOST, NGHOST + 1:ny - NGHOST, :)* &
                  ms%tracers(ms%idx_salinity)%c(NGHOST + 1:nx - NGHOST, &
                                                NGHOST + 1:ny - NGHOST, :))*scale
      bud_h = sum(ms%heat_budget_surface(NGHOST + 1:nx - NGHOST, &
                                         NGHOST + 1:ny - NGHOST, :))*scale
      bud_s = sum(ms%salt_budget_surface(NGHOST + 1:nx - NGHOST, &
                                         NGHOST + 1:ny - NGHOST, :))*scale

      call check(error, abs(bud_h) > 0.0_wp, "the cavity must have moved some heat")
      if (allocated(error)) go to 900
      call check(error, abs(bud_s) > 0.0_wp, "the cavity must have moved some salt")
      if (allocated(error)) go to 900
      ! Normalised the way the console's `relative_drift` normalises:
      ! against the INITIAL TOTAL, not against the source.  That is not a
      ! weakened gate, it is the only meaningful one in double
      ! precision — a five-step cavity source is ~1e-10 of the domain
      ! salt integral, so `salt1 - salt0` cancels fifteen digits before
      ! the budget term is even consulted, and a "1e-12 of the source"
      ! bound would be asserting something finite arithmetic cannot
      ! deliver.  The residual here is pure summation error and comes in
      ! two to three orders BELOW this bound.
      call check(error, abs((heat1 - heat0) - bud_h) <= 1.0e-13_wp*abs(heat0), &
                 "the heat budget must close to round-off with the cavity on")
      if (allocated(error)) go to 900
      call check(error, abs((salt1 - salt0) - bud_s) <= 1.0e-13_wp*abs(salt0), &
                 "the salt budget must close to round-off with the cavity on")
      if (allocated(error)) go to 900
      call check(error, bud_h < 0.0_wp .and. bud_s < 0.0_wp, &
                 "the accumulated cavity source must be a heat AND salt sink")

900   call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_budget_closes

   ! ------------------------------------------------------------------
   ! Ice pump
   ! ------------------------------------------------------------------

   subroutine test_ice_pump(error)
      !! THE ice pump, through `ms%p_top`: identical water, a deeper
      !! interface (higher pressure) depresses the freezing point, which
      !! RAISES the thermal driving and therefore the melt rate.  This is
      !! also the end-to-end proof that the melt liquidus reads the
      !! interface pressure at all — with `p_top` ignored the two runs
      !! would be identical.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: m_shallow, m_deep

      call melt_at_pressure(1.0e6_wp, m_shallow, error)
      if (allocated(error)) return
      call melt_at_pressure(6.0e6_wp, m_deep, error)
      if (allocated(error)) return

      call check(error, m_shallow > 0.0_wp, "the shallow case must melt at all")
      if (allocated(error)) return
      call check(error, m_deep > m_shallow, &
                 "a deeper interface pressure must melt MORE (the ice pump)")
   end subroutine test_ice_pump

   subroutine melt_at_pressure(p_top_val, m_out, error)
      !! One covered plane at a given interface pressure; returns the
      !! melt rate at a representative covered column.
      real(wp), intent(in) :: p_top_val
      real(wp), intent(out) :: m_out
      type(error_type), allocatable, intent(inout) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, p_top_val, T_WARM, &
                              0.05_wp, NX_PHYS)
      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
      !$acc update self(cav%melt, cav%status)
      m_out = cav%melt(NGHOST + 1, NGHOST + 1)
      if (allocated(error)) goto 900
      call check(error, cav%status(NGHOST + 1, NGHOST + 1) == CAVITY_MELT_OK, &
                 "the ice-pump probe column must solve cleanly")
900   continue
      call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine melt_at_pressure

   ! ------------------------------------------------------------------
   ! Status handling
   ! ------------------------------------------------------------------

   subroutine test_status_nonfinite(error)
      !! A NaN in one covered column's far field is counted as
      !! NONFINITE and the FAIL-LOUD PREDICATE fires.  The predicate is
      !! asserted, never the `error stop` — the repo's standing pattern
      !! for testing a fail-loud rule without killing the runner.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: act(3, 1)
      integer :: st(3, 1)
      integer :: n_nf, n_nc, n_nr, n_ot

      act = 1.0_wp
      st(1, 1) = CAVITY_MELT_OK
      st(2, 1) = 1   ! CAVITY_MELT_NONFINITE_INPUT
      st(3, 1) = 5   ! CAVITY_MELT_NOT_CONVERGED

      !$acc enter data copyin(act, st)
      call cavity_status_counts_impl(3, 1, act, st, n_nf, n_nc, n_nr, n_ot)
      !$acc exit data delete(act, st)

      call check(error, n_nf == 1, "one non-finite column must be counted")
      if (allocated(error)) return
      call check(error, n_nc == 1, "one non-converged column must be counted")
      if (allocated(error)) return
      call check(error, n_nr == 0 .and. n_ot == 0, "nothing else is counted")
      if (allocated(error)) return
      call check(error, cavity_melt_status_is_fatal(n_nf), &
                 "a non-finite covered column must be FATAL")
      if (allocated(error)) return
      call check(error,.not. cavity_melt_status_is_fatal(0), &
                 "NOT_CONVERGED alone must NOT be fatal (zero melt is the safe state)")
      if (allocated(error)) return

      ! And an INACTIVE column's status is never counted, whatever it says.
      act(2, 1) = 0.0_wp
      !$acc enter data copyin(act, st)
      call cavity_status_counts_impl(3, 1, act, st, n_nf, n_nc, n_nr, n_ot)
      !$acc exit data delete(act, st)
      call check(error, n_nf == 0, "an inactive column is never a solver failure")
   end subroutine test_status_nonfinite

   subroutine test_status_fresh(error)
      !! A covered column whose far-field salinity is at or below the ice
      !! salinity is REFUSED by the kernel (`CAVITY_MELT_BAD_INPUT` — the
      !! root-bracketing argument rests on `S_w > S_i`), counted in the
      !! "other" bucket, and given EXACTLY zero melt and zero flux.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      integer :: i, j

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, &
                              0.05_wp, NX_PHYS)
      ! Ice salinity above the water's: every covered column is refused.
      cav%s_ice = S_REF + 1.0_wp
      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
      !$acc update self(cav%melt, cav%status)
      !$acc update self(sf%heat_cavity, sf%salt_cavity)

      i = NGHOST + 1
      j = NGHOST + 1
      call check(error, cav%status(i, j) == CAVITY_MELT_BAD_INPUT, &
                 "S_w <= S_i must be refused, not guessed at")
      if (allocated(error)) go to 900
      call check(error, cav%melt(i, j) == 0.0_wp, &
                 "a refused column takes the documented zero-melt safe state")
      if (allocated(error)) go to 900
      call check(error, sf%heat_cavity(i, j) == 0.0_wp .and. &
                 sf%salt_cavity(i, j) == 0.0_wp, &
                 "a refused column delivers exactly zero flux")
      if (allocated(error)) go to 900
      call check(error, cav%n_other_step > 0 .and. cav%n_nonfinite_step == 0, &
                 "a refusal is COUNTED, and it is not the fatal bucket")
      if (allocated(error)) go to 900
      call check(error, cav%n_other_total == int(cav%n_other_step, kind(cav%n_other_total)), &
                 "the running total must absorb the step count")

900   call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_status_fresh

   ! ------------------------------------------------------------------
   ! Knobs
   ! ------------------------------------------------------------------

   subroutine test_gamma_s_sentinel(error)
      !! The negative `gamma_s` sentinel resolves to the ISOMIP+
      !! `gamma_t/35`; zero and positive values are taken LITERALLY (zero
      !! is then refused by `validate_config`, not silently defaulted).
      type(error_type), allocatable, intent(out) :: error
      call check(error, rel_diff(cavity_resolve_gamma_s(-1.0_wp, 2.2e-2_wp), &
                                 2.2e-2_wp/35.0_wp) <= TOL_EXACT, &
                 "negative gamma_s must resolve to gamma_t/35")
      if (allocated(error)) return
      call check(error, cavity_resolve_gamma_s(1.0e-3_wp, 2.2e-2_wp) == 1.0e-3_wp, &
                 "a positive gamma_s must be taken literally")
      if (allocated(error)) return
      call check(error, cavity_resolve_gamma_s(0.0_wp, 2.2e-2_wp) == 0.0_wp, &
                 "zero must be taken literally (validate_config then refuses it)")
   end subroutine test_gamma_s_sentinel

   subroutine test_off_placeholder(error)
      !! Knob off ⇒ the slot allocates `(1,1)` placeholders and its
      !! counted footprint is the placeholder size, so a build without a
      !! cavity pays nothing.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_cavity_flux_t) :: cav

      call grid%init(NX_PHYS, NY_PHYS, NGHOST, DX, DY)
      cav%enable = .false.
      call cav%init(grid)
      call check(error, size(cav%melt, 1) == 1 .and. size(cav%melt, 2) == 1, &
                 "knob off must leave a (1,1) placeholder")
      if (allocated(error)) go to 900
      call check(error, cav%is_init, "init must still mark the slot initialised")
      if (allocated(error)) go to 900
      call check(error, cav%bytes() < int(1000, kind(cav%bytes())), &
                 "a gated-off slot must count essentially zero bytes")
900   call cav%destroy()
   end subroutine test_off_placeholder

   ! ------------------------------------------------------------------
   ! P2c: the cover mask on atmospheric forcing
   ! ------------------------------------------------------------------
   !
   !   ABSENT ⇒ UNMASKED. An absent `cover_frac` dispatches to the untouched `_impl`, so a
   !   cavity-free run is byte-identical; `test_cover_absent` checks the twin at zero cover.
   !
   !   THE CAVITY'S OWN FLUXES ARE NOT MASKED. `heat_cavity` / `salt_cavity` are the melt
   !   interface, not the atmosphere; masking after the assembler would scale them away.

   subroutine test_cover_absent(error)
      !! Cover present-but-zero reproduces cover-absent.  Asserted to a
      !! stated relative tolerance rather than bitwise: the two kernels
      !! are different expression trees (`open_f*(sum)` vs `sum`), and an
      !! FMA-contracting build is free to round them differently — even
      !! though `open_f` is exactly 1 here.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp), allocatable :: zero_cover(:, :), qh_ref(:, :), qs_ref(:, :)
      integer :: nx, ny

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, &
                              0.05_wp, 0)
      nx = grid%nx_total
      ny = grid%ny_total
      allocate (zero_cover(nx, ny), source=0.0_wp)
      allocate (qh_ref(nx, ny), source=0.0_wp)
      allocate (qs_ref(nx, ny), source=0.0_wp)
      ! A live atmosphere so the comparison has something to compare.
      call sf%set_surface_flux_const(40.0_wp, 1.0e-5_wp)
      !$acc update device(sf%Q_heat, sf%Q_salt)
      !$acc enter data copyin(zero_cover) create(qh_ref, qs_ref)

      call ocean_surface_flux_assemble(grid, sf, ms)
      !$acc update self(sf%Q_heat, sf%Q_salt)
      qh_ref = sf%Q_heat
      qs_ref = sf%Q_salt

      call ocean_surface_flux_assemble(grid, sf, ms, cover_frac=zero_cover)
      !$acc update self(sf%Q_heat, sf%Q_salt)

      call check(error, maxval(abs(sf%Q_heat - qh_ref)) <= TOL_PATH*max(maxval(abs(qh_ref)), 1.0_wp), &
                 "a zero cover must reproduce the unmasked Q_heat")
      if (allocated(error)) go to 900
      call check(error, maxval(abs(sf%Q_salt - qs_ref)) <= TOL_PATH*max(maxval(abs(qs_ref)), 1.0_wp), &
                 "a zero cover must reproduce the unmasked Q_salt")
      if (allocated(error)) go to 900
      call check(error, maxval(abs(qh_ref)) > 0.0_wp, &
                 "the comparison must not be 0 == 0")

900   continue
      !$acc exit data delete(zero_cover, qh_ref, qs_ref)
      call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_cover_absent

   subroutine test_cover_stress(error)
      !! No wind acts on a covered cell, and KPP/EPBL see that.
      !!
      !! FACE RULE: a face closes when EITHER neighbour is covered, so a covered cell's
      !! `stress_mag` (the only `u*` source for KPP and EPBL) is exactly zero. The price,
      !! asserted rather than hidden: the first open cell at the calving front keeps one
      !! live face and reads half the open-ocean `|tau|`. An open cell with two open
      !! neighbours is untouched, bitwise.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_surface_stress_t) :: ss
      real(wp), allocatable :: cover(:, :), mag0(:, :)
      real(wp), parameter :: TAUX = 0.2_wp, TAUY = 0.1_wp
      real(wp) :: full_mag
      integer :: nx, ny, i, j, i_ice, i_front, i_open

      call grid%init(NX_PHYS, NY_PHYS, NGHOST, DX, DY)
      nx = grid%nx_total
      ny = grid%ny_total
      call ss%init(grid, NZ)
      call ss%set_wind_stress_const(TAUX, TAUY)
      full_mag = sqrt(TAUX*TAUX + TAUY*TAUY)

      ! Ice on the two westmost physical columns; open to the east.
      allocate (cover(nx, ny), source=0.0_wp)
      allocate (mag0(nx, ny), source=0.0_wp)
      i_ice = NGHOST + 1
      i_front = NGHOST + 3      ! first OPEN column, shares a face with ice
      i_open = NGHOST + 4       ! open with open neighbours on both sides
      do j = 1, ny
         cover(NGHOST + 1, j) = 1.0_wp
         cover(NGHOST + 2, j) = 1.0_wp
      end do
      mag0 = ss%stress_mag

      call ss%enter_data()
      !$acc enter data copyin(cover)
      call ocean_surface_stress_apply_cover(ss, cover)
      ! Idempotence: the mask multiplies by 0 or 1, so a second pass —
      ! which the per-bracket forcing seam would do — must change nothing.
      call ocean_surface_stress_apply_cover(ss, cover)
      !$acc update self(ss%tau_x, ss%tau_y, ss%stress_mag)

      j = NGHOST + 1
      call check(error, ss%stress_mag(i_ice, j) == 0.0_wp, &
                 "stress_mag must be EXACTLY zero under cover (KPP/EPBL u* = 0)")
      if (allocated(error)) go to 900
      call check(error, ss%tau_x(i_ice, j) == 0.0_wp .and. &
                 ss%tau_x(i_ice + 1, j) == 0.0_wp, &
                 "both u-faces of a covered cell must carry zero stress")
      if (allocated(error)) go to 900
      call check(error, ss%tau_y(i_ice, j) == 0.0_wp .and. &
                 ss%tau_y(i_ice, j + 1) == 0.0_wp, &
                 "both v-faces of a covered cell must carry zero stress")
      if (allocated(error)) go to 900
      call check(error, ss%stress_mag(i_open, j) == mag0(i_open, j), &
                 "an open cell away from the front must be bitwise untouched")
      if (allocated(error)) go to 900
      call check(error, rel_diff(mag0(i_open, j), full_mag) <= TOL_EXACT, &
                 "the untouched open cell must still carry the full |tau|")
      if (allocated(error)) go to 900
      ! The documented one-face transition, asserted as a fact rather
      ! than tolerated silently.
      call check(error, ss%stress_mag(i_front, j) > 0.0_wp .and. &
                 ss%stress_mag(i_front, j) < full_mag, &
                 "the first open cell at the front keeps exactly one live "// &
                 "u-face, so 0 < |tau| < full")
      if (allocated(error)) go to 900
      call check(error, ss%tau_x(i_front, j) == 0.0_wp, &
                 "the face SHARED with the ice must be closed (EITHER-neighbour rule)")

900   continue
      !$acc exit data delete(cover)
      call ss%exit_data()
      call ss%destroy()
   end subroutine test_cover_stress

   subroutine test_cover_face_rule(error)
      !! One face rule, not two.
      !!
      !! The wind mask and the ice-shelf top drag both project the cell-centred `cover_frac`
      !! onto velocity faces. If they disagreed, the calving-front face would take the drag
      !! while still feeling the wind (or the reverse). The rule is stated once, in
      !! `rdb_ocean_top_drag`'s module docstring; this keeps the two implementations honest.
      !!
      !! Method: `top_drag_fill_face_cover_impl` gives the drag's face masks; the wind mask over
      !! a `tau` pair of ones, read back as `1 - tau`, gives the wind's face cover. Compared
      !! face-for-face over the whole plane, rim faces included, on a ragged cover.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_surface_stress_t) :: ss
      real(wp), allocatable :: cover(:, :), cu(:, :), cv(:, :)
      integer :: nx, ny, i, j, n_front
      real(wp) :: worst_u, worst_v

      call grid%init(NX_PHYS, NY_PHYS, NGHOST, DX, DY)
      nx = grid%nx_total
      ny = grid%ny_total
      call ss%init(grid, NZ)
      ! tau = 1 everywhere, so `1 - tau` after masking IS the face cover.
      call ss%set_wind_stress_const(1.0_wp, 1.0_wp)

      allocate (cover(nx, ny), source=0.0_wp)
      allocate (cu(nx + 1, ny), source=-1.0_wp)
      allocate (cv(nx, ny + 1), source=-1.0_wp)
      do j = 1, ny
         do i = 1, nx
            ! Ragged: a western block plus a southern tongue, so fronts
            ! run in x AND y and touch the rim on two sides.
            if (i <= 3 .or. (j <= 2 .and. i <= 5)) cover(i, j) = 1.0_wp
         end do
      end do

      call top_drag_fill_face_cover_impl(cu, cv, cover, nx, ny)
      call ocean_surface_stress_apply_cover(ss, cover)

      worst_u = 0.0_wp
      do j = 1, ny
         do i = 1, nx + 1
            worst_u = max(worst_u, abs((1.0_wp - ss%tau_x(i, j)) - cu(i, j)))
         end do
      end do
      worst_v = 0.0_wp
      do j = 1, ny + 1
         do i = 1, nx
            worst_v = max(worst_v, abs((1.0_wp - ss%tau_y(i, j)) - cv(i, j)))
         end do
      end do

      call check(error, worst_u == 0.0_wp, &
                 "the wind mask and the top drag must agree on EVERY u-face "// &
                 "(one rule, two implementations)")
      if (allocated(error)) go to 900
      call check(error, worst_v == 0.0_wp, &
                 "the same on every v-face")
      if (allocated(error)) go to 900

      ! Non-vacuity: the plane must actually contain frontal faces, i.e.
      ! faces the OR rule closes and an AND rule would have left open.
      n_front = 0
      do j = 1, ny
         do i = 2, nx
            if (cover(i - 1, j) /= cover(i, j)) n_front = n_front + 1
         end do
      end do
      call check(error, n_front > 0, &
                 "the test plane must contain a calving front, else the two "// &
                 "rules agree trivially")
      if (allocated(error)) go to 900
      call check(error, cu(4, NGHOST + 1) == 1.0_wp, &
                 "a frontal u-face must be CLOSED by the shared OR rule")

900   continue
      call ss%destroy()
   end subroutine test_cover_face_rule

   subroutine test_cover_assemble(error)
      !! The assembler masks the ATMOSPHERE and passes the CAVITY
      !! through.  Under cover `Q_heat` must be exactly `heat_cavity` and
      !! `Q_salt` exactly `salt_cavity` — every atmospheric band gone,
      !! the melt flux intact.  In the open cells the answer must be the
      !! no-cavity answer.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp), allocatable :: qh_open(:, :), qs_open(:, :)
      integer :: nx, ny, i_ice, i_open, j
      integer, parameter :: COVER_TO = 2

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, &
                              0.05_wp, COVER_TO)
      nx = grid%nx_total
      ny = grid%ny_total
      allocate (qh_open(nx, ny), source=0.0_wp)
      allocate (qs_open(nx, ny), source=0.0_wp)
      i_ice = NGHOST + 1
      i_open = NGHOST + COVER_TO + 1
      j = NGHOST + 1

      ! A full atmosphere: the uniform scalar fill AND two component
      ! bands, so the test would catch a mask that only covered one of
      ! the two routes into Q_heat.
      call sf%set_surface_flux_const(40.0_wp, 2.0e-5_wp)
      sf%heat_added = -15.0_wp
      sf%q_lw = -30.0_wp
      sf%salt_flux = 5.0e-6_wp
      !$acc update device(sf%Q_heat, sf%Q_salt, sf%heat_added, sf%q_lw, sf%salt_flux)

      ! Reference: the SAME state assembled with no cover at all.
      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
      call ocean_surface_flux_assemble(grid, sf, ms)
      !$acc update self(sf%Q_heat, sf%Q_salt)
      qh_open = sf%Q_heat
      qs_open = sf%Q_salt

      call ocean_surface_flux_assemble(grid, sf, ms, cover_frac=metrics%cover_frac)
      !$acc update self(sf%Q_heat, sf%Q_salt, sf%heat_cavity, sf%salt_cavity)
      !$acc update self(sf%heat_content_massin, sf%heat_content_massout)

      call check(error, sf%heat_cavity(i_ice, j) /= 0.0_wp, &
                 "the covered probe column must actually be melting")
      if (allocated(error)) go to 900
      call check(error, sf%Q_heat(i_ice, j) == sf%heat_cavity(i_ice, j), &
                 "under cover Q_heat must be EXACTLY heat_cavity — every "// &
                 "atmospheric band masked, the melt flux untouched")
      if (allocated(error)) go to 900
      call check(error, sf%Q_salt(i_ice, j) == sf%salt_cavity(i_ice, j), &
                 "under cover Q_salt must be EXACTLY salt_cavity")
      if (allocated(error)) go to 900
      call check(error, sf%heat_content_massin(i_ice, j) == 0.0_wp .and. &
                 sf%heat_content_massout(i_ice, j) == 0.0_wp, &
                 "the mass-enthalpy ledger must read zero under cover, so it "// &
                 "adds up against the masked Q_heat")
      if (allocated(error)) go to 900
      ! Open water: unchanged, to the two-expression-trees tolerance.
      call check(error, sf%heat_cavity(i_open, j) == 0.0_wp, &
                 "an uncovered column has no melt flux to protect")
      if (allocated(error)) go to 900
      call check(error, rel_diff(sf%Q_heat(i_open, j), qh_open(i_open, j)) <= TOL_PATH, &
                 "an open column must get the no-cavity Q_heat")
      if (allocated(error)) go to 900
      call check(error, rel_diff(sf%Q_salt(i_open, j), qs_open(i_open, j)) <= TOL_PATH, &
                 "an open column must get the no-cavity Q_salt")
      if (allocated(error)) go to 900
      call check(error, abs(qh_open(i_open, j)) > 0.0_wp, &
                 "the open-water comparison must not be 0 == 0")

900   call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_cover_assemble

   subroutine test_cover_sw_restore(error)
      !! Sunlight and an atmospheric restoring target both stop at the
      !! ice base.  A covered column's `hTr` and its surface budget
      !! contributor must come out EXACTLY unchanged (the increment is a
      !! literal `+ 0.0`, not a small number), while an open column moves
      !! by the same amount it would without a cavity.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp), allocatable :: t_before(:, :, :), t_ref(:, :, :)
      integer :: nx, ny, nzl, i_ice, i_open, j, k
      integer, parameter :: COVER_TO = 2
      real(wp), parameter :: DT = 3600.0_wp

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, &
                              0.05_wp, COVER_TO)
      nx = grid%nx_total
      ny = grid%ny_total
      nzl = NZ
      i_ice = NGHOST + 1
      i_open = NGHOST + COVER_TO + 1
      j = NGHOST + 1
      allocate (t_before(nx, ny, nzl), source=0.0_wp)
      allocate (t_ref(nx, ny, nzl), source=0.0_wp)

      ! A strong sun and a cold restoring target: either one leaking
      ! under the shelf would be unmissable.
      call sf%set_surface_flux_const(200.0_wp, 0.0_wp)
      call sf%set_sw_penetration(0.5_wp, 0.58_wp, 0.35_wp, 23.0_wp)
      call sf%set_restore(.true., .false., 10.0_wp, 0.0_wp, -20.0_wp, 0.0_wp)
      !$acc update device(sf%Q_heat, sf%Q_salt)
      !$acc update self(ms%tracers(ms%idx_temperature)%c)
      t_before = ms%tracers(ms%idx_temperature)%c

      ! Reference pass with NO cover, on a scratch copy of the state.
      call ocean_surface_flux_apply_sw_penetration(grid, sf, ms, DT)
      call ocean_surface_restore_apply_tracers(grid, sf, ms, DT)
      !$acc update self(ms%tracers(ms%idx_temperature)%c)
      t_ref = ms%tracers(ms%idx_temperature)%c

      ! Restore the pre-pass state and redo it WITH the cover.
      ms%tracers(ms%idx_temperature)%c = t_before
      !$acc update device(ms%tracers(ms%idx_temperature)%c)
      call ocean_surface_flux_apply_sw_penetration(grid, sf, ms, DT, &
                                                   cover_frac=metrics%cover_frac)
      call ocean_surface_restore_apply_tracers(grid, sf, ms, DT, &
                                               cover_frac=metrics%cover_frac)
      !$acc update self(ms%tracers(ms%idx_temperature)%c)

      do k = 1, nzl
         call check(error, ms%tracers(ms%idx_temperature)%c(i_ice, j, k) == &
                    t_before(i_ice, j, k), &
                    "a covered column must take EXACTLY zero shortwave and zero "// &
                    "restoring, at every layer")
         if (allocated(error)) go to 900
      end do
      call check(error, t_ref(i_ice, j, nzl) /= t_before(i_ice, j, nzl), &
                 "the unmasked reference must have moved the covered column, "// &
                 "else the assertion above is vacuous")
      if (allocated(error)) go to 900
      call check(error, ms%tracers(ms%idx_temperature)%c(i_open, j, nzl) == &
                 t_ref(i_open, j, nzl), &
                 "an open column must get the no-cavity answer, bitwise (the "// &
                 "cover factor there is exactly 1)")
      if (allocated(error)) go to 900
      call check(error, t_ref(i_open, j, nzl) /= t_before(i_open, j, nzl), &
                 "the open column must actually have been forced")

900   call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_cover_sw_restore

   subroutine test_cover_budget(error)
      !! Heat and salt still close to round-off with BOTH sources live —
      !! an atmosphere over the open cells and a melting interface under
      !! the covered ones.  This is the composition the lifted refusals
      !! made legal, so it is the one that has to be shown conservative.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp) :: heat0, salt0, heat1, salt1, bud_h, bud_s, scale
      real(wp) :: bud_ice, bud_open
      integer :: nx, ny, step, i_ice, i_open, j
      integer, parameter :: N_STEP = 5, COVER_TO = 2
      real(wp), parameter :: DT = 1800.0_wp

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, &
                              0.05_wp, COVER_TO)
      nx = grid%nx_total
      ny = grid%ny_total
      scale = grid%dx*grid%dy*RHO_WATER
      i_ice = NGHOST + 1
      i_open = NGHOST + COVER_TO + 1
      j = NGHOST + 1

      call sf%set_surface_flux_const(60.0_wp, 3.0e-5_wp)
      !$acc update device(sf%Q_heat, sf%Q_salt)

      heat0 = sum(ms%h_layer(NGHOST + 1:nx - NGHOST, NGHOST + 1:ny - NGHOST, :)* &
                  ms%tracers(ms%idx_temperature)%c(NGHOST + 1:nx - NGHOST, &
                                                   NGHOST + 1:ny - NGHOST, :))*scale
      salt0 = sum(ms%h_layer(NGHOST + 1:nx - NGHOST, NGHOST + 1:ny - NGHOST, :)* &
                  ms%tracers(ms%idx_salinity)%c(NGHOST + 1:nx - NGHOST, &
                                                NGHOST + 1:ny - NGHOST, :))*scale

      do step = 1, N_STEP
         call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
         call ocean_surface_flux_assemble(grid, sf, ms, cover_frac=metrics%cover_frac)
         call ocean_surface_flux_apply_tracers(grid, sf, ms, DT)
      end do

      !$acc update self(ms%tracers(ms%idx_temperature)%c, &
      !$acc&            ms%tracers(ms%idx_salinity)%c, &
      !$acc&            ms%heat_budget_surface, ms%salt_budget_surface)

      heat1 = sum(ms%h_layer(NGHOST + 1:nx - NGHOST, NGHOST + 1:ny - NGHOST, :)* &
                  ms%tracers(ms%idx_temperature)%c(NGHOST + 1:nx - NGHOST, &
                                                   NGHOST + 1:ny - NGHOST, :))*scale
      salt1 = sum(ms%h_layer(NGHOST + 1:nx - NGHOST, NGHOST + 1:ny - NGHOST, :)* &
                  ms%tracers(ms%idx_salinity)%c(NGHOST + 1:nx - NGHOST, &
                                                NGHOST + 1:ny - NGHOST, :))*scale
      bud_h = sum(ms%heat_budget_surface(NGHOST + 1:nx - NGHOST, &
                                         NGHOST + 1:ny - NGHOST, :))*scale
      bud_s = sum(ms%salt_budget_surface(NGHOST + 1:nx - NGHOST, &
                                         NGHOST + 1:ny - NGHOST, :))*scale
      bud_ice = sum(ms%heat_budget_surface(i_ice, j, :))
      bud_open = sum(ms%heat_budget_surface(i_open, j, :))

      ! Non-vacuity: the covered column must be COOLING (cavity only) and
      ! the open one WARMING (atmosphere only).  Opposite signs are the
      ! cheapest proof that the mask separated the two.
      call check(error, bud_ice < 0.0_wp, &
                 "the covered column's only heat source is the melt interface, "// &
                 "which cools it")
      if (allocated(error)) go to 900
      call check(error, bud_open > 0.0_wp, &
                 "the open column's only heat source is the +60 W/m^2 atmosphere")
      if (allocated(error)) go to 900
      ! Normalised against the INITIAL TOTAL, exactly as the console's
      ! `relative_drift` does and for the reason documented in
      ! `test_budget_closes`.
      call check(error, abs((heat1 - heat0) - bud_h) <= 1.0e-13_wp*abs(heat0), &
                 "heat must close to round-off with atmosphere AND cavity live")
      if (allocated(error)) go to 900
      call check(error, abs((salt1 - salt0) - bud_s) <= 1.0e-13_wp*abs(salt0), &
                 "salt must close to round-off with atmosphere AND cavity live")

900   call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_cover_budget

   ! ------------------------------------------------------------------
   ! Refusal matrix
   ! ------------------------------------------------------------------

   subroutine test_validate_refusals(error)
      !! Every v1 restriction fails loud at configure, from `validate_config` (not the strict
      !! schema). Each case is first asserted to PARSE cleanly, so a mis-built input cannot pass
      !! for the wrong reason.
      !!
      !! Entries now accepted (wind stress, surface restoring, shortwave penetration, uniform
      !! scalar `q_heat`/`q_salt`) are asserted ACCEPTED, so re-adding a refusal fails.
      !!
      !! Still refused: the file-driven data override, which rewrites `tau` and `Q_heat` without
      !! the cover and would restore the unmasked atmosphere under the shelf. The interface
      !! pressure is not a gap (`ms%p_top = p_ice_ref + sf%p_surf`): `[ocean.psurf]` is ACCEPTED.
      type(error_type), allocatable, intent(out) :: error

      ! --- the prerequisites ---
      call expect_refused("melt without the cavity geometry group", &
                          melt_nml("enable = true", "isomip", .true., "", .false.), error)
      if (allocated(error)) return
      call expect_refused("melt with the sea-ice liquidus", &
                          melt_nml("enable = true", "seaice", .true., "", .true.), error)
      if (allocated(error)) return
      call expect_refused("melt without the surface-flux component set", &
                          melt_nml("enable = true", "isomip", .false., "", .true.), error)
      if (allocated(error)) return

      ! --- the enum seams (RESERVED must be distinguishable from a typo) ---
      call expect_refused("a RESERVED exchange law", &
                          melt_nml("enable = true"//new_line('a')// &
                                   'exchange_law = "burchard22"', &
                                   "isomip", .true., "", .true.), error)
      if (allocated(error)) return
      call expect_refused("the RESERVED diffusive ice mode", &
                          melt_nml("enable = true"//new_line('a')// &
                                   'ice_conduction = "diffusive"', &
                                   "isomip", .true., "", .true.), error)
      if (allocated(error)) return
      call expect_refused("hj99 on an f = 0 grid", &
                          melt_nml("enable = true"//new_line('a')// &
                                   'exchange_law = "hj99"', &
                                   "isomip", .true., "", .true.), error)
      if (allocated(error)) return

      ! --- ranges ---
      call expect_refused("gamma_s = 0 (the three-equation form divides by it)", &
                          melt_nml("enable = true"//new_line('a')// &
                                   "gamma_s = 0.0", &
                                   "isomip", .true., "", .true.), error)
      if (allocated(error)) return

      ! --- the cover mask SHIPS (P2c): four ACCEPTANCES that used to be
      !     refusals.  Kept as explicit acceptances rather than deleted,
      !     so a regression that re-introduced the refusal — or that
      !     quietly dropped the mask and had to put it back — has to
      !     delete a test to pass.  The masking ITSELF is asserted
      !     numerically in `cavity_cover_*` below; this block only pins
      !     the configure-time verdict.
      call expect_accepted("a non-zero wind stress, now cover-masked", &
                           melt_nml("enable = true", "isomip", .true., &
                                    "[physics]"//new_line('a')// &
                                    "wind_stress_x = 0.05"//new_line('a'), .true.), error)
      if (allocated(error)) return
      call expect_accepted("surface restoring, now cover-masked", &
                           melt_nml("enable = true", "isomip", .true., &
                                    "[ocean.restore]"//new_line('a')// &
                                    "enable_restore_temp = true"//new_line('a')// &
                                    "piston_t = 1.0"//new_line('a'), .true.), error)
      if (allocated(error)) return
      call expect_accepted("shortwave penetration, now cover-masked", &
                           melt_nml("enable = true", "isomip", .true., &
                                    "[ocean.thermo]"//new_line('a')// &
                                    "sw_pen_frac = 0.3"//new_line('a'), .true.), error)
      if (allocated(error)) return
      call expect_accepted("a uniform scalar surface flux, now cover-masked", &
                           melt_nml("enable = true", "isomip", .true., &
                                    "[ocean.thermo]"//new_line('a')// &
                                    "q_heat = 10.0"//new_line('a'), .true.), error)
      if (allocated(error)) return

      ! --- the ONE atmospheric-forcing path the mask does not reach ---
      ! `ocean_data_forcing_apply` rewrites tau_x/tau_y (and Q_heat) per
      ! time bracket and is handed no metrics slot, so it would restore
      ! the unmasked atmosphere under the shelf.  Refused on the GEOMETRY
      ! group, because that is where the cover comes from.
      call expect_refused("the file-driven data override, which re-writes tau "// &
                          "per bracket with no cover", &
                          melt_nml("enable = true", "isomip", .true., &
                                   "[ocean.dataovr]"//new_line('a')// &
                                   "enable = true"//new_line('a'), .true.), error)
      if (allocated(error)) return

      ! --- NOT a gap: the psurf seam composes, it does not clobber ---
      ! `ms%p_top` is assembled as `p_ice_ref + sf%p_surf` by the cavity
      ! (P5.2), so the seam can no longer overwrite the ice load with the
      ! atmospheric one alone and the combination is ACCEPTED.  Asserted
      ! as an acceptance rather than deleted, so a future regression that
      ! re-introduced the clobber would have to delete a test to pass.
      call expect_accepted("cavity melt alongside the psurf seam", &
                           melt_nml("enable = true", "isomip", .true., &
                                    "[ocean.psurf]"//new_line('a')// &
                                    "enable = true"//new_line('a'), .true.), error)
      if (allocated(error)) return

      ! ... and the in-envelope configuration is ACCEPTED, so the matrix
      ! above is not simply refusing everything.
      call expect_accepted("the shipped in-envelope cavity-melt run", &
                           melt_nml("enable = true", "isomip", .true., "", .true.), error)
      if (allocated(error)) return
      call expect_accepted("the geometry-only cavity run (melt off)", &
                           melt_nml("", "isomip", .true., "", .true.), error)
   end subroutine test_validate_refusals

   ! ------------------------------------------------------------------
   ! Conservative Temperature / Absolute Salinity
   ! ------------------------------------------------------------------

   pure function true_rel(a, b) result(r)
      !! Relative difference with NO absolute fallback: melt is ~1e-3 kg/m^2/s, which
      !! `rel_diff` would compare in absolute terms.
      real(wp), intent(in) :: a, b
      real(wp) :: r
      r = abs(a - b)/abs(b)
   end function true_rel

   subroutine solve_plane(ctsa, law, ice_mode, p_top_val, t_val, s_ice, melt, q, tb, sb, gt, gs, st)
      !! One covered column through `ocean_cavity_flux_step`, returned in theta/SP whatever the
      !! model convention. `s_ice` is given as SP and handed over in the model convention.
      logical, intent(in) :: ctsa
      integer, intent(in) :: law, ice_mode
      real(wp), intent(in) :: p_top_val, t_val, s_ice
      real(wp), intent(out) :: melt, q, tb, sb, gt, gs
      integer, intent(out) :: st
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      integer :: i, j

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, p_top_val, t_val, 0.05_wp, &
                              NX_PHYS, ctsa=ctsa)
      cav%par%law = law
      cav%ice%mode = ice_mode
      ! The kernel takes these two bundles from the mapped slot, so a host write owes a push.
      !$acc update device(cav%par, cav%ice)
      cav%s_ice = s_ice
      if (ctsa) cav%s_ice = sr_from_sp(s_ice)
      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
      !$acc update self(cav%melt, cav%q_ocean, cav%t_b, cav%s_b, cav%gamma_t, cav%gamma_s, cav%status)
      i = NGHOST + 1
      j = NGHOST + 1
      melt = cav%melt(i, j)
      q = cav%q_ocean(i, j)
      tb = cav%t_b(i, j)
      sb = cav%s_b(i, j)
      if (ctsa) then
         tb = pt_from_ct(sb, tb)
         sb = sp_from_sr(sb)
      end if
      gt = cav%gamma_t(i, j)
      gs = cav%gamma_s(i, j)
      st = cav%status(i, j)
      call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine solve_plane

   subroutine test_ctsa_same_water(error)
      !! The same water described as CT/SA and as theta/SP gives the same melt, heat flux,
      !! interface state and exchange velocities, for every shipped exchange law and ice
      !! conduction mode, melting and refreezing, shallow and deep, with fresh and with salty ice.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: LAWS(3) = [CAVITY_LAW_CONST_GAMMA, CAVITY_LAW_HJ99, CAVITY_LAW_YUNG25]
      integer, parameter :: MODES(2) = [CAVITY_ICE_INSULATING, CAVITY_ICE_ADV_DIFF]
      real(wp), parameter :: P_CASE(5) = [1.0e6_wp, P_DRAFT, 2.0e7_wp, P_DRAFT, P_DRAFT]
      real(wp), parameter :: T_CASE(5) = [-1.0_wp, T_WARM, T_COLD, T_COLD, T_COLD]
      real(wp), parameter :: SI_CASE(5) = [0.0_wp, 2.0_wp, 2.0_wp, 0.0_wp, 2.0_wp]
      logical, parameter :: MELTS(5) = [.true., .true., .true., .false., .false.]
      real(wp) :: a(6), b(6), tol
      real(wp) :: gt_const(size(P_CASE))
         !! Exchange velocity of the first law, `const_gamma`, per case.
      integer :: il, im, ic, st_a, st_b
      character(len=48) :: tag

      do il = 1, size(LAWS)
         tol = TOL_CTSA_IMPLICIT
         if (LAWS(il) == CAVITY_LAW_CONST_GAMMA) tol = TOL_CTSA
         do im = 1, size(MODES)
            do ic = 1, size(P_CASE)
               write (tag, '(3(a,i0),a)') "law ", LAWS(il), " ice ", MODES(im), " case ", ic, ": "
               call solve_plane(.false., LAWS(il), MODES(im), P_CASE(ic), T_CASE(ic), SI_CASE(ic), &
                                a(1), a(2), a(3), a(4), a(5), a(6), st_a)
               call solve_plane(.true., LAWS(il), MODES(im), P_CASE(ic), T_CASE(ic), SI_CASE(ic), &
                                b(1), b(2), b(3), b(4), b(5), b(6), st_b)
               call check(error, st_a == CAVITY_MELT_OK .and. st_b == CAVITY_MELT_OK, &
                          trim(tag)//" both solves succeed")
               if (allocated(error)) return
               call check(error, abs(a(1)) > 1.0e-6_wp .and. (a(1) > 0.0_wp .eqv. MELTS(ic)), &
                          trim(tag)//" the reference melts or refreezes as intended")
               if (allocated(error)) return
               if (il == 1) gt_const(ic) = a(5)
               call check(error, il == 1 .or. true_rel(a(5), gt_const(ic)) > 1.0e-3_wp, &
                          trim(tag)//" the requested law reached the kernel")
               if (allocated(error)) return
               call check(error, true_rel(b(1), a(1)) <= tol, trim(tag)//" melt")
               if (allocated(error)) return
               call check(error, true_rel(b(2), a(2)) <= tol, trim(tag)//" q_ocean")
               if (allocated(error)) return
               call check(error, true_rel(b(3), a(3)) <= tol, trim(tag)//" theta_b")
               if (allocated(error)) return
               call check(error, true_rel(b(4), a(4)) <= tol, trim(tag)//" SP_b")
               if (allocated(error)) return
               call check(error, true_rel(b(5), a(5)) <= tol .and. true_rel(b(6), a(6)) <= tol, &
                          trim(tag)//" exchange velocities")
               if (allocated(error)) return
            end do
         end do
      end do
   end subroutine test_ctsa_same_water

   pure subroutine hand_solve(theta, sp, p, u_star, conducts, melt, theta_b, sp_b)
      !! The three-equation interface for fresh ice, in theta/SP, by bisection on `SP_b`. Every
      !! constant is written out and no kernel is called: a reference for the CT/SA path that
      !! shares neither its conversions nor its quadratic.
      real(wp), intent(in) :: theta, sp, p, u_star
      logical, intent(in) :: conducts
         !! `ice_conduction = "adv_diff"` with ice at -25 degC; it acts on melting only.
      real(wp), intent(out) :: melt, theta_b, sp_b
      real(wp), parameter :: L1 = -0.0573_wp, L2 = 0.0832_wp, L3 = -7.53e-8_wp
      real(wp) :: gam_t, gam_s, lat, lo, hi
      logical :: melting
      integer :: n

      gam_t = 2.2e-2_wp*u_star
      gam_s = gam_t/35.0_wp
      melting = theta > L1*sp + L2 + L3*p
      lo = sp
      hi = 4.0_wp*sp
      if (melting) then
         lo = 1.0e-6_wp
         hi = sp
      end if
      ! `melt*lat - q_ocean` falls monotonically with `SP_b`.
      do n = 1, 200
         sp_b = 0.5_wp*(lo + hi)
         theta_b = L1*sp_b + L2 + L3*p
         melt = 1028.0_wp*gam_s*(sp - sp_b)/sp_b
         lat = 3.34e5_wp
         if (conducts .and. melting) lat = lat + 2009.0_wp*(theta_b + 25.0_wp)
         if (melt*lat > 1028.0_wp*3974.0_wp*gam_t*(theta - theta_b)) then
            lo = sp_b
         else
            hi = sp_b
         end if
      end do
   end subroutine hand_solve

   subroutine test_ctsa_refreeze(error)
      !! CT/SA melt and refreezing against `hand_solve`, for both ice conduction modes. The hand
      !! solve is itself pinned to numbers worked out separately. Conduction must change the melt
      !! and leave the refreezing alone.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: MODES(2) = [CAVITY_ICE_INSULATING, CAVITY_ICE_ADV_DIFF]
      real(wp), parameter :: T_CASE(2) = [T_COLD, T_WARM]
      real(wp) :: m, q, tb, sb, gt, gs, m_ref, tb_ref, sb_ref, u_star, m_ins
      integer :: ic, im, st
      character(len=96) :: vals

      call hand_solve(T_COLD, 34.5_wp, P_DRAFT, 2.5e-3_wp, .false., m_ref, tb_ref, sb_ref)
      call check(error, abs(m_ref + 1.304e-4_wp) <= 1.0e-7_wp .and. &
                 abs(tb_ref + 2.4061_wp) <= 1.0e-4_wp .and. abs(sb_ref - 37.530_wp) <= 1.0e-3_wp, &
                 "the hand solve reproduces the worked numbers")
      if (allocated(error)) return

      u_star = sqrt(2.5e-3_wp*(0.05_wp**2 + 0.01_wp**2))
      do ic = 1, size(T_CASE)
         m_ins = 0.0_wp
         do im = 1, size(MODES)
            call hand_solve(T_CASE(ic), S_REF, P_DRAFT, u_star, MODES(im) == CAVITY_ICE_ADV_DIFF, &
                            m_ref, tb_ref, sb_ref)
            call solve_plane(.true., CAVITY_LAW_CONST_GAMMA, MODES(im), P_DRAFT, T_CASE(ic), &
                             0.0_wp, m, q, tb, sb, gt, gs, st)
            call check(error, st == CAVITY_MELT_OK, "the column solves")
            if (allocated(error)) return
            call check(error, (m < 0.0_wp) .eqv. (ic == 1), "cold water refreezes, warm water melts")
            if (allocated(error)) return
            write (vals, '(2(a,i0),2(a,es23.16))') "T case ", ic, " ice ", MODES(im), ": melt ", m, " hand ", m_ref
            call check(error, true_rel(m, m_ref) <= TOL_CTSA, vals)
            if (allocated(error)) return
            call check(error, true_rel(tb, tb_ref) <= TOL_CTSA .and. true_rel(sb, sb_ref) <= TOL_CTSA, &
                       "theta_b and SP_b")
            if (allocated(error)) return
            if (im == 1) then
               m_ins = m
            else if (ic == 1) then
               call check(error, true_rel(m, m_ins) <= TOL_CTSA, "no conduction when refreezing")
            else
               call check(error, m < 0.95_wp*m_ins, "conduction into cold ice reduces the melt")
            end if
            if (allocated(error)) return
         end do
      end do
   end subroutine test_ctsa_refreeze

   subroutine test_ctsa_liquidus(error)
      !! `(T_b, S_b)` lies on the solver's OWN linear liquidus and the interface heat and salt
      !! balances hold, with the EOS handle on `teos_poly`. This is the trap: the quadratic
      !! solves `S_b` on the linear coefficients, so a `T_b` from the polynomial breaks both by
      !! 1e-3 or more while melt itself looks plausible. ISOMIP+ coefficients and `L_f` are
      !! written out, not taken from the module under test.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp), parameter :: L_F = 3.34e5_wp, RHO_W = 1028.0_wp
      real(wp) :: theta_b, sp_b, t_lin, m, sa_b, sa_far
      integer :: i, j

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, 0.05_wp, &
                              NX_PHYS - 1, ctsa=.true.)
      cav%s_ice = sr_from_sp(2.0_wp)
      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
      !$acc update self(cav%melt, cav%q_ocean, cav%t_b, cav%s_b, cav%s_far, cav%gamma_s, cav%status)
      i = NGHOST + 1
      j = NGHOST + 1
      m = cav%melt(i, j)
      sa_b = cav%s_b(i, j)
      sa_far = cav%s_far(i, j)
      sp_b = sp_from_sr(sa_b)
      theta_b = pt_from_ct(sa_b, cav%t_b(i, j))
      t_lin = -0.0573_wp*sp_b + 0.0832_wp - 7.53e-8_wp*P_DRAFT

      checks: block
         call check(error, cav%status(i, j) == CAVITY_MELT_OK, "the column solves")
         if (allocated(error)) exit checks
         call check(error, abs(cav%t_b(i, j) - ct_freezing_poly(sa_b, P_DRAFT*1.0e-4_wp, 0.0_wp)) &
                    > 1.0e-3_wp, "the two liquidi are distinguishable here (else this is vacuous)")
         if (allocated(error)) exit checks
         call check(error, abs(theta_b - t_lin) <= 1.0e-12_wp, &
                    "theta_b must lie on the solver's own ISOMIP+ liquidus at SP_b")
         if (allocated(error)) exit checks
         call check(error, true_rel(m*L_F, cav%q_ocean(i, j)) <= 1.0e-11_wp, &
                    "interface heat balance: q_ocean = m*L_f (insulating ice)")
         if (allocated(error)) exit checks
         call check(error, true_rel(m*(sa_b - cav%s_ice), &
                                    RHO_W*cav%gamma_s(i, j)*(sa_far - sa_b)) <= 1.0e-11_wp, &
                    "interface salt balance, in Absolute Salinity")
         if (allocated(error)) exit checks
         call check(error, cav%t_b(NGHOST + NX_PHYS, j) == 0.0_wp .and. &
                    cav%s_b(NGHOST + NX_PHYS, j) == 0.0_wp, &
                    "an uncovered column stays exactly zero (CT(0, 0) is not zero)")
         if (allocated(error)) exit checks
         call check(error, eos%tfreeze_form == TFREEZE_FORM_TEOS_POLY, &
                    "the model EOS handle keeps its own liquidus")
      end block checks
      call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_ctsa_liquidus

   subroutine test_ctsa_virtual_budget(error)
      !! Virtual freshwater under CT/SA: the CT and SA integrals change by exactly the surface
      !! budget over several thermo steps, and the salt stamp is `-m*(SA_far - s_ice)` in SA.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      integer, parameter :: N_STEP = 5
      real(wp), parameter :: DT = 1800.0_wp
      real(wp) :: ct0, sa0, ct1, sa1, bud_t, bud_s, sum_q, sum_s, expect
      integer :: i, j, step

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, 0.05_wp, &
                              NX_PHYS, ctsa=.true.)
      cav%s_ice = sr_from_sp(2.0_wp)
      i = NGHOST + 1
      j = NGHOST + 1
      ct0 = ct_from_pt(sr_from_sp(S_REF), T_WARM)
      sa0 = sr_from_sp(S_REF)
      sum_q = 0.0_wp
      sum_s = 0.0_wp

      checks: block
         do step = 1, N_STEP
            call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
            call ocean_surface_flux_assemble(grid, sf, ms)
            call ocean_surface_flux_apply_tracers(grid, sf, ms, DT)
            !$acc update self(cav%q_ocean, cav%melt, cav%s_far, sf%salt_cavity)
            expect = -cav%melt(i, j)*(cav%s_far(i, j) - sr_from_sp(2.0_wp))
            call check(error, true_rel(sf%salt_cavity(i, j), expect) <= TOL_PATH, &
                       "salt_cavity is the SA dilution flux")
            if (allocated(error)) exit checks
            sum_q = sum_q - cav%q_ocean(i, j)*DT/(sf%rho0*sf%cp)
            sum_s = sum_s + expect*DT/sf%rho0
         end do
         !$acc update self(ms%tracers(ms%idx_temperature)%c, ms%tracers(ms%idx_salinity)%c, &
         !$acc&            ms%heat_budget_surface, ms%salt_budget_surface)
         ct1 = ms%tracers(ms%idx_temperature)%c(i, j, NZ)
         sa1 = ms%tracers(ms%idx_salinity)%c(i, j, NZ)
         bud_t = sum(ms%heat_budget_surface(i, j, :))
         bud_s = sum(ms%salt_budget_surface(i, j, :))
         call check(error, bud_t < 0.0_wp .and. bud_s < 0.0_wp, "melt cools and freshens")
         if (allocated(error)) exit checks
         call check(error, abs(H0*(ct1 - ct0) - bud_t) <= 1.0e-13_wp*H0*abs(sa0), &
                    "the CT budget closes to round-off")
         if (allocated(error)) exit checks
         call check(error, abs(H0*(sa1 - sa0) - bud_s) <= 1.0e-13_wp*H0*abs(sa0), &
                    "the SA budget closes to round-off")
         if (allocated(error)) exit checks
         call check(error, true_rel(bud_t, sum_q) <= 1.0e-11_wp, &
                    "the CT budget is -q_ocean*dt/(rho_0*c_p): joules, no extra CT factor")
         if (allocated(error)) exit checks
         call check(error, true_rel(bud_s, sum_s) <= 1.0e-11_wp, "the SA budget is the SA flux")
      end block checks
      call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_ctsa_virtual_budget

   subroutine test_ctsa_mass_budget(error)
      !! Real meltwater mass under CT/SA, one thermo step: the virtual salt is undone in the
      !! units it was stamped in, so the column's SA content changes by exactly `dh*s_ice` (SA)
      !! and its CT content by `-q_ocean*dt/(rho_0*c_p) + dh*CT_b`. Melting, then refreezing.
      type(error_type), allocatable, intent(out) :: error
      call mass_budget_step(error, T_WARM, 1.0_wp)
      if (allocated(error)) return
      call mass_budget_step(error, T_COLD, -1.0_wp)
   end subroutine test_ctsa_mass_budget

   subroutine mass_budget_step(error, theta, sgn)
      !! One step of `test_ctsa_mass_budget` at far-field potential temperature `theta`.
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: theta
      real(wp), intent(in) :: sgn
         !! `+1` when `theta` melts the ice base, `-1` when it refreezes.
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp), parameter :: DT = 1800.0_wp
      real(wp) :: ct0, sa0, h1, dh, d_s, d_t, bud_s, bud_t, scale
      integer :: i, j

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, theta, 0.05_wp, &
                              NX_PHYS, ctsa=.true.)
      cav%s_ice = sr_from_sp(2.0_wp)
      cav%freshwater = CAVITY_FW_MASS
      cav%rho0 = sf%rho0
      i = NGHOST + 1
      j = NGHOST + 1
      ct0 = ct_from_pt(sr_from_sp(S_REF), theta)
      sa0 = sr_from_sp(S_REF)
      scale = H0*sa0

      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
      call ocean_surface_flux_assemble(grid, sf, ms)
      call ocean_surface_flux_apply_tracers(grid, sf, ms, DT)
      call ocean_cavity_mass_step(grid, metrics, cav, ms, DT, 1.0_wp)
      !$acc update self(ms%h_layer, ms%tracers(ms%idx_temperature)%c, ms%tracers(ms%idx_salinity)%c, &
      !$acc&            ms%heat_budget_surface, ms%salt_budget_surface)
      !$acc update self(cav%melt, cav%q_ocean, cav%t_b, cav%s_b)

      h1 = ms%h_layer(i, j, NZ)
      dh = cav%melt(i, j)*DT/sf%rho0
      d_s = h1*ms%tracers(ms%idx_salinity)%c(i, j, NZ) - H0*sa0
      d_t = h1*ms%tracers(ms%idx_temperature)%c(i, j, NZ) - H0*ct0
      bud_s = sum(ms%salt_budget_surface(i, j, :))
      bud_t = sum(ms%heat_budget_surface(i, j, :))

      checks: block
         call check(error, sgn*dh > 1.0e-4_wp .and. abs((h1 - H0) - dh) <= 1.0e-13_wp*H0, &
                    "the top layer changes by m*dt/rho_0")
         if (allocated(error)) exit checks
         ! `dh*s_ice` is 5e-4 g/kg m or more on a content of 1.7e3, so 1e-13 of the content
         ! resolves it to 4e-7: an s_ice left in SP (0.5%) fails.
         call check(error, abs(d_s - dh*sr_from_sp(2.0_wp)) <= 1.0e-13_wp*scale, &
                    "SA content changes by exactly dh*s_ice")
         if (allocated(error)) exit checks
         call check(error, abs(d_s - bud_s) <= 1.0e-13_wp*scale, "the SA budget closes")
         if (allocated(error)) exit checks
         call check(error, abs(d_t - bud_t) <= 1.0e-13_wp*scale, "the CT budget closes")
         if (allocated(error)) exit checks
         call check(error, abs(d_t - (dh*cav%t_b(i, j) - cav%q_ocean(i, j)*DT/(sf%rho0*sf%cp))) &
                    <= 1.0e-13_wp*scale, "CT content changes by the heat flux plus dh*CT_b")
         if (allocated(error)) exit checks
         call check(error, abs(cav%t_b(i, j) - &
                               ct_from_pt(cav%s_b(i, j), -0.0573_wp*sp_from_sr(cav%s_b(i, j)) &
                                          + 0.0832_wp - 7.53e-8_wp*P_DRAFT)) <= 1.0e-12_wp, &
                    "and CT_b is the Conservative Temperature of the interface water")
      end block checks
      call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine mass_budget_step

   subroutine test_pot_prac_untouched(error)
      !! Under theta/SP the step IS the raw solver on the raw far field with the caller's own
      !! liquidus, bit for bit (one kernel, the same arguments). The handle carries the SEA-ICE
      !! set, so a substituted ISOMIP+ liquidus shows as well as a stray conversion.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      real(wp), allocatable :: us(:, :), tb(:, :), sb(:, :), m(:, :), q(:, :), gt(:, :), gs(:, :)
      integer, allocatable :: st(:, :)
      integer :: nx, ny

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, 0.05_wp, 2)
      call eos_apply_tfreeze_set(eos, TFREEZE_SET_SEAICE)
      nx = grid%nx_total
      ny = grid%ny_total
      allocate (us(nx, ny), tb(nx, ny), sb(nx, ny), m(nx, ny), q(nx, ny), gt(nx, ny), &
                gs(nx, ny), source=0.0_wp)
      allocate (st(nx, ny), source=0)

      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf)
      !$acc enter data copyin(us, tb, sb, m, q, gt, gs, st)
      call cavity_melt_columns_2d(nx, ny, cav%active, cav%t_far, cav%s_far, ms%p_top, &
                                  cav%u_far, cav%v_far, cav%s_ice, cav%f_cor, &
                                  cav%cdrag_top, cav%u_tide, cav%ustar_min, &
                                  cav%par, cav%ice, eos, cav%const, &
                                  us, tb, sb, m, q, gt, gs, st)
      !$acc update self(tb, sb, m, q)
      !$acc exit data delete(us, tb, sb, m, q, gt, gs, st)
      !$acc update self(cav%t_far, cav%s_far, cav%t_b, cav%s_b, cav%melt, cav%q_ocean)

      checks: block
         call check(error, size(cav%theta_far) == 1 .and. size(cav%sp_far) == 1, &
                    "theta/SP allocates no conversion planes")
         if (allocated(error)) exit checks
         call check(error, maxval(cav%melt) > 0.0_wp, "the plane melts")
         if (allocated(error)) exit checks
         call check(error, all(cav%melt == m) .and. all(cav%q_ocean == q), &
                    "melt and heat flux are the raw solver's, bit for bit")
         if (allocated(error)) exit checks
         call check(error, all(cav%t_b == tb) .and. all(cav%s_b == sb), &
                    "and so is the interface state")
      end block checks
      call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_pot_prac_untouched

   subroutine test_ctsa_mismatch(error)
      !! A slot and an EOS handle that disagree on the T/S convention are refused, both ways
      !! round, before any melt is written.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_surface_flux_t) :: sf
      type(ocean_cavity_flux_t) :: cav
      type(eos_t) :: eos
      integer :: ierr

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, 0.05_wp, NX_PHYS)
      call eos_apply_ts_convention(eos, TS_CONS_ABS, TFREEZE_FORM_LINEAR, 0.0_wp)
      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf, ierr=ierr)
      !$acc update self(cav%melt)
      call check(error, ierr /= OCEAN_STATUS_OK .and. all(cav%melt == 0.0_wp), &
                 "a theta/SP slot with a CT/SA handle must be refused")
      call teardown_cavity_plane(metrics, ms, sf, cav)
      if (allocated(error)) return

      call build_cavity_plane(grid, metrics, ms, sf, cav, eos, P_DRAFT, T_WARM, 0.05_wp, NX_PHYS, &
                              ctsa=.true.)
      eos = make_eos_isomip()
      call ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf, ierr=ierr)
      !$acc update self(cav%melt)
      call check(error, ierr /= OCEAN_STATUS_OK .and. all(cav%melt == 0.0_wp), &
                 "a CT/SA slot with a theta/SP handle must be refused")
      call teardown_cavity_plane(metrics, ms, sf, cav)
   end subroutine test_ctsa_mismatch

   subroutine test_ctsa_validate(error)
      !! `cons_abs` with melt is accepted, whatever `tfreeze_set` and `tfreeze_form` say.
      !! What `cons_abs` itself needs, and the theta/SP `tfreeze_set` rule, are still refused.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: NL = new_line("a")
      character(len=*), parameter :: CTSA = 'eos = "roquet_rho"'//NL// &
                                     'ts_convention = "cons_abs"'//NL

      call expect_accepted("cons_abs + teos_poly + the sea-ice set (the OM3 pairing)", &
                           melt_nml("enable = true", "seaice", .true., "", .true., &
                                    eos_extra=CTSA//'tfreeze_form = "teos_poly"'), error)
      if (allocated(error)) return
      call expect_accepted("cons_abs + the isomip set", &
                           melt_nml("enable = true", "isomip", .true., "", .true., &
                                    eos_extra=CTSA), error)
      if (allocated(error)) return
      call expect_accepted("cons_abs + real meltwater mass", &
                           melt_nml("enable = true"//NL//'freshwater = "mass"', "seaice", &
                                    .true., "", .true., eos_extra=CTSA), error)
      if (allocated(error)) return
      call expect_refused("cons_abs melt on a theta/SP equation of state", &
                          melt_nml("enable = true", "isomip", .true., "", .true., &
                                   eos_extra='ts_convention = "cons_abs"'), error)
      if (allocated(error)) return
      call expect_refused("theta/SP melt with the sea-ice set, on the same EOS", &
                          melt_nml("enable = true", "seaice", .true., "", .true., &
                                   eos_extra='eos = "roquet_rho"'), error)
   end subroutine test_ctsa_validate

   function melt_nml(melt_body, tfreeze, components, extra, with_geometry, eos_extra) result(nml)
      !! Build one complete test input.  Every group appears EXACTLY
      !! ONCE — the strict schema refuses a duplicate group, and a
      !! refusal test that trips on that would be testing the parser, not
      !! the rule it names.
      character(len=*), intent(in) :: melt_body
         !! The `[ocean.cavity_melt]` key lines (TOML) without the table header;
         !! empty ⇒ the group is omitted entirely.
      character(len=*), intent(in) :: tfreeze
         !! `[ocean.eos] tfreeze_set` value.
      logical, intent(in) :: components
         !! `[ocean.forcing] enable_components`.
      character(len=*), intent(in) :: extra
         !! One extra complete TOML table (with its header), or empty.
      logical, intent(in) :: with_geometry
         !! Append `[ocean.cavity_dyn]` (the melt group's prerequisite).
      character(len=*), intent(in), optional :: eos_extra
         !! More `[ocean.eos]` key lines (the group itself is already here).
      character(len=:), allocatable :: nml, comp, eos_keys

      eos_keys = ""
      if (present(eos_extra)) eos_keys = eos_extra//new_line("a")
      comp = "false"
      if (components) comp = "true"
      nml = "[sim]"//new_line("a")// &
            'sim_type = "ocean"'//new_line("a")// &
            "[grid]"//new_line("a")// &
            "nx = 8"//new_line("a")// &
            "ny = 6"//new_line("a")// &
            "nghost = 2"//new_line("a")// &
            "dx = 1000.0"//new_line("a")// &
            "dy = 1000.0"//new_line("a")// &
            "[nonhydrostatic]"//new_line("a")// &
            "nz_layers = 4"//new_line("a")// &
            "[time]"//new_line("a")// &
            "t_end = 3600.0"//new_line("a")// &
            "dt_fixed = 60.0"//new_line("a")// &
            "[ocean.topo]"//new_line("a")// &
            "max_depth = 1000.0"//new_line("a")// &
            "[ocean.pgf]"//new_line("a")// &
            'form = "fv_mom6"'//new_line("a")// &
            "[vcoord]"//new_line("a")// &
            'vcoord_type = "sigma"'//new_line("a")// &
            "[ocean.bt]"//new_line("a")// &
            "auto_n_inner = false"//new_line("a")// &
            "n_inner = 8"//new_line("a")// &
            "[ocean.diag]"//new_line("a")// &
            "enabled = false"//new_line("a")// &
            "[output]"//new_line("a")// &
            "output_to_file = false"//new_line("a")// &
            "[ocean.eos]"//new_line("a")// &
            'tfreeze_set = "'//tfreeze//'"'//new_line("a")// &
            eos_keys// &
            "[ocean.forcing]"//new_line("a")// &
            "enable_components = "//comp//new_line("a")
      if (with_geometry) then
         nml = nml//new_line("a")// &
               "[ocean.cavity_dyn]"//new_line("a")// &
               "enable = true"//new_line("a")// &
               'draft_config = "flat"'//new_line("a")// &
               "draft_depth = 300.0"//new_line("a")
      end if
      if (len_trim(melt_body) > 0) then
         nml = nml//new_line("a")// &
               "[ocean.cavity_melt]"//new_line("a")// &
               melt_body//new_line("a")
      end if
      if (len_trim(extra) > 0) nml = nml//extra//new_line("a")
   end function melt_nml

   subroutine expect_refused(what, nml, error)
      !! The input must PARSE and then be refused by `validate_config`.
      character(len=*), intent(in) :: what, nml
      type(error_type), allocatable, intent(inout) :: error
      type(config_t) :: cfg
      integer :: ierr

      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (allocated(error)) return
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "the refusal case must PARSE cleanly (else it tests the schema, "// &
                 "not the rule): "//what)
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "validate_config must refuse: "//what)
   end subroutine expect_refused

   subroutine expect_accepted(what, nml, error)
      character(len=*), intent(in) :: what, nml
      type(error_type), allocatable, intent(inout) :: error
      type(config_t) :: cfg
      integer :: ierr
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (allocated(error)) return
      call check(error, ierr == OCEAN_STATUS_OK, "must parse: "//what)
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "must be accepted: "//what)
   end subroutine expect_accepted

end module test_ocean_cavity_flux
