!! Coverage for the `[ocean.vdiff] hvel_mom6` + `bbl_glue` momentum-vdiff path
!! (`diffuse_velocity_columns_impl`): harmonic HARMONIC_VISC face thicknesses and the
!! rest-state BBL-glue absorber. `test_ocean_visc_rem` covers only the plain path.
!!
!! Convention: `k = 1` is the BED (γ → smallest), `k = nz` is the SURFACE (γ → 1).
!!
!! Cases:
!!   1. hvel_mom6_visc_rem_bounded — harmonic hvel on a stratified column: γ obeys the discrete
!!      maximum principle (finite, 0 < γ ≤ 1, non-decreasing bed to surface).
!!   2. bbl_glue_visc_rem_finite_thin_bed — glue path on a thin bed sliver: γ stays finite (no NaN
!!      from an unguarded `hf_k` or `dz` division) and 0 < γ ≤ 1.
!!   3. bbl_glue_damps_near_bed — the piston coupling `kv_bbl/(hf₁·min(hf₁/2, bbl_thick))` damps
!!      near-bed velocity harder than plain `lambda` drag.
!!   4. face_thick_blend_pointwise — arithmetic mean when `use_harmonic = .false.`, harmonic when
!!      `.true.`.
!!   5. hvel_upwind_gate — the upwind blend is gated exactly on `u_face·(h_r − h_l) < 0`:
!!      bit-identical on uniform layers, different on a thick-to-thin column.
!!   6. collapsed_interior_layer_gamma_finite — collapsed interior layer with `kv > 0`: without the
!!      `H_VANISHED` floor `hf_k·dz` reaches zero and γ is NaN; with it γ stays in (0, 1].
!!   7. set_viscous_bbl_unstratified_rotation — MOM6 `set_viscous_BBL` (quadratic law): u* from the
!!      HBBL-mean speed, background velocity in quadrature, whole-column h_N and the KW99 limit.
!!   8. set_viscous_bbl_stratified_hN — a strong bed-layer density jump stops the BBL at
!!      `h1·sqrt(ustarsq/Δfn)`.
!!   9. glue_quadratic_single_layer_piston — the bed piston `kv_bbl/min(H/2, bbl_thick)` with
!!      `kv_bbl = cd·u_bbl·H`, to round-off.
module test_ocean_vdiff_bbl
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, GRAVITY
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_barotropic_workstate, only: barotropic_workstate_t
   use rdb_ocean_vdiff, only: ocean_vdiff_t, vdiff_apply_momentum, face_thick, &
                              vdiff_set_viscous_bbl, vdiff_bbl_configure, BBL_FORM_QUADRATIC
   use rdb_eos, only: eos_t, EOS_VARIANT_LINEAR, eos_density_derivs
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private

   public :: collect_ocean_vdiff_bbl_tests

   integer, parameter :: NGHOST = 2
   real(wp), parameter :: RHO0 = 1035.0_wp

contains

   subroutine collect_ocean_vdiff_bbl_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("hvel_mom6_visc_rem_bounded", test_hvel_mom6_bounded), &
                  new_unittest("bbl_glue_visc_rem_finite_thin_bed", test_bbl_glue_finite), &
                  new_unittest("bbl_glue_damps_near_bed", test_bbl_glue_damps), &
                  new_unittest("face_thick_blend_pointwise", test_face_thick_pointwise), &
                  new_unittest("hvel_upwind_gate", test_hvel_upwind_gate), &
                  new_unittest("set_viscous_bbl_unstratified_rotation", test_set_bbl_unstratified), &
                  new_unittest("set_viscous_bbl_stratified_hN", test_set_bbl_stratified), &
                  new_unittest("set_viscous_bbl_deep_column", test_set_bbl_deep), &
                  new_unittest("glue_quadratic_single_layer_piston", &
                               test_glue_quadratic_single_layer), &
                  new_unittest("kept_couplings_close_the_momentum", test_kept_couplings), &
                  new_unittest("collapsed_interior_layer_gamma_finite", &
                               test_collapsed_layer_finite) &
                  ]
   end subroutine collect_ocean_vdiff_bbl_tests

   subroutine make_grid(grid, nx_phys, ny_phys)
      type(hgrid_t), intent(out) :: grid
      integer, intent(in) :: nx_phys, ny_phys
      call grid%init(nx_phys, ny_phys, NGHOST, 1.0_wp, 1.0_wp)
   end subroutine make_grid

   subroutine map_in(ms, vd)
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_vdiff_t), intent(inout) :: vd
      !$acc enter data copyin(ms)
      call ms%enter_data()
      !$acc enter data copyin(vd)
      call vd%enter_data()
   end subroutine map_in

   subroutine map_out(ms, vd)
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_vdiff_t), intent(inout) :: vd
      call vd%exit_data()
      !$acc exit data delete(vd)
      call ms%exit_data()
      !$acc exit data delete(ms)
   end subroutine map_out

   ! -----------------------------------------------------------------

   subroutine test_hvel_mom6_bounded(error)
      !! hvel_mom6 harmonic face-thickness build + strong bottom drag,
      !! stratified physical column: γ finite, 0 < γ ≤ 1, non-decreasing
      !! bed→surface, strictly γ_bed < γ_surface (λ_bot > 0).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(barotropic_workstate_t) :: bt
      integer, parameter :: NZ = 6
      real(wp), parameter :: DT = 450.0_wp, LAM = 0.08_wp
      real(wp), allocatable :: lam_u(:, :), lam_v(:, :)
      integer :: k, nu_face, nv_uface, nx_vface, nv_face, ig, jg
      logical :: bounded, monotone, no_nan, strict
      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call vd%init(grid, nz_ml=NZ)
         call bt%init(grid, nz_ml=NZ)
         vd%K_v_momentum = 0.2_wp
         vd%implicit_drag = .true.
         vd%hvel_mom6 = .true.        ! <-- the previously-uncovered branch
         nu_face = size(ms%u_face_x_layer, 1)
         nv_uface = size(ms%u_face_x_layer, 2)
         nx_vface = size(ms%v_face_y_layer, 1)
         nv_face = size(ms%v_face_y_layer, 2)
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost

         do k = 1, NZ
            ms%h_layer(:, :, k) = real(k, wp)*12.0_wp   ! stratified, thickening up
         end do
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp
         allocate (lam_u(nu_face, nv_uface), source=LAM)
         allocate (lam_v(nx_vface, nv_face), source=LAM)

         call map_in(ms, vd)
         call vdiff_apply_momentum(grid, vd, ms, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0, &
                                   visc_rem_u=bt%visc_rem_u, visc_rem_v=bt%visc_rem_v)
         call map_out(ms, vd)

         bounded = .true.; monotone = .true.; no_nan = .true.
         do k = 1, NZ
            if (.not. ieee_is_finite(bt%visc_rem_u(ig, jg, k))) no_nan = .false.
            if (bt%visc_rem_u(ig, jg, k) <= 0.0_wp .or. &
                bt%visc_rem_u(ig, jg, k) > 1.0_wp + 1.0e-12_wp) bounded = .false.
            if (k > 1) then
               if (bt%visc_rem_u(ig, jg, k) < bt%visc_rem_u(ig, jg, k - 1) - 1.0e-13_wp) &
                  monotone = .false.
            end if
         end do
         strict = bt%visc_rem_u(ig, jg, 1) < bt%visc_rem_u(ig, jg, NZ) - 1.0e-10_wp

         call check(error, no_nan, "hvel_mom6: visc_rem NaN/Inf")
         if (allocated(error)) exit checks
         call check(error, bounded, "hvel_mom6: violated 0 < gamma <= 1")
         if (allocated(error)) exit checks
         call check(error, monotone, "hvel_mom6: gamma not non-decreasing bed->surface")
         if (allocated(error)) exit checks
         call check(error, strict, "hvel_mom6: bed gamma should be strictly < surface (lambda>0)")
      end block checks
      if (allocated(lam_u)) deallocate (lam_u, lam_v)
      call bt%destroy(); call vd%destroy(); call ms%destroy()
   end subroutine test_hvel_mom6_bounded

   subroutine test_bbl_glue_finite(error)
      !! The full BBL-glue path on a grounded-stack column (thin bed
      !! sliver thickening upward): the piston bed coupling divides by
      !! `hf₁·min(hf₁/2, bbl_thick)`, so a thin bed layer is exactly the
      !! regime where an unguarded division would produce a NaN.  γ must
      !! stay finite and bounded 0 < γ ≤ 1.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(barotropic_workstate_t) :: bt
      integer, parameter :: NZ = 4
      real(wp), parameter :: DT = 600.0_wp, LAM = 0.02_wp
      real(wp) :: h_prof(NZ)
      real(wp), allocatable :: lam_u(:, :), lam_v(:, :)
      integer :: k, nu_face, nv_uface, nx_vface, nv_face, ig, jg
      logical :: bounded, no_nan
      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call vd%init(grid, nz_ml=NZ)
         call bt%init(grid, nz_ml=NZ)
         vd%K_v_momentum = 0.1_wp
         vd%implicit_drag = .true.
         vd%hvel_mom6 = .true.
         vd%bbl_glue = .true.         ! <-- the full absorber path
         nu_face = size(ms%u_face_x_layer, 1)
         nv_uface = size(ms%u_face_x_layer, 2)
         nx_vface = size(ms%v_face_y_layer, 1)
         nv_face = size(ms%v_face_y_layer, 2)
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost

         ! Grounded stack: thin bed sliver, thickening upward.
         h_prof = [0.05_wp, 1.0_wp, 10.0_wp, 25.0_wp]
         do k = 1, NZ
            ms%h_layer(:, :, k) = h_prof(k)
         end do
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp
         allocate (lam_u(nu_face, nv_uface), source=LAM)
         allocate (lam_v(nx_vface, nv_face), source=LAM)

         call map_in(ms, vd)
         call vdiff_apply_momentum(grid, vd, ms, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0, &
                                   visc_rem_u=bt%visc_rem_u, visc_rem_v=bt%visc_rem_v)
         call map_out(ms, vd)

         bounded = .true.; no_nan = .true.
         do k = 1, NZ
            if (.not. ieee_is_finite(bt%visc_rem_u(ig, jg, k)) .or. &
                .not. ieee_is_finite(bt%visc_rem_v(ig, jg, k))) no_nan = .false.
            if (bt%visc_rem_u(ig, jg, k) <= 0.0_wp .or. &
                bt%visc_rem_u(ig, jg, k) > 1.0_wp + 1.0e-12_wp) bounded = .false.
         end do

         call check(error, no_nan, &
                    "bbl_glue: visc_rem NaN/Inf on a thin-bed column (hf_k division unguarded?)")
         if (allocated(error)) exit checks
         call check(error, bounded, "bbl_glue: violated 0 < gamma <= 1 on the thin-bed column")
      end block checks
      if (allocated(lam_u)) deallocate (lam_u, lam_v)
      call bt%destroy(); call vd%destroy(); call ms%destroy()
   end subroutine test_bbl_glue_finite

   subroutine test_bbl_glue_damps(error)
      !! Two momentum solves from an IDENTICAL uniform-velocity IC with a
      !! thin bed layer, differing ONLY in bbl_glue.  With glue OFF the
      !! bed drag is `dt·lambda`; with glue ON it is the piston
      !! `dt·kv_bbl/(hf₁·min(hf₁/2, bbl_thick))`, which for a thin bed
      !! layer is far larger — so the near-bed velocity must be damped
      !! strictly harder with glue on.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms_a, ms_b
      type(ocean_vdiff_t) :: vd_a, vd_b
      integer, parameter :: NZ = 4
      real(wp), parameter :: DT = 300.0_wp, LAM = 0.01_wp, U0 = 0.5_wp
      ! Near-rest interior viscosity (< kv_bbl = bbl_piston*hbbl_visc =
      ! 3e-3): exactly the regime the glue targets, so its bed piston is
      ! the dominant near-bed sink rather than the interior coupling.
      real(wp), parameter :: KV_SMALL = 1.0e-4_wp
      real(wp) :: h_prof(NZ)
      real(wp), allocatable :: lam_u(:, :), lam_v(:, :)
      integer :: k, nu_face, nv_uface, nx_vface, nv_face, ig, jg
      real(wp) :: ubed_a, ubed_b
      checks: block
         call make_grid(grid, 4, 4)
         ms_a%nz_ml = NZ; ms_b%nz_ml = NZ
         call ms_a%init(grid); call ms_b%init(grid)
         call vd_a%init(grid, nz_ml=NZ); call vd_b%init(grid, nz_ml=NZ)
         ! A: hvel_mom6 + plain lambda bed drag (glue OFF).
         vd_a%K_v_momentum = KV_SMALL
         vd_a%implicit_drag = .true.
         vd_a%hvel_mom6 = .true.
         vd_a%bbl_glue = .false.
         ! B: identical, but glue ON.
         vd_b%K_v_momentum = KV_SMALL
         vd_b%implicit_drag = .true.
         vd_b%hvel_mom6 = .true.
         vd_b%bbl_glue = .true.
         nu_face = size(ms_a%u_face_x_layer, 1)
         nv_uface = size(ms_a%u_face_x_layer, 2)
         nx_vface = size(ms_a%v_face_y_layer, 1)
         nv_face = size(ms_a%v_face_y_layer, 2)
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost

         h_prof = [0.2_wp, 5.0_wp, 15.0_wp, 25.0_wp]
         do k = 1, NZ
            ms_a%h_layer(:, :, k) = h_prof(k)
            ms_b%h_layer(:, :, k) = h_prof(k)
         end do
         ms_a%u_face_x_layer = U0; ms_b%u_face_x_layer = U0
         ms_a%v_face_y_layer = 0.0_wp; ms_b%v_face_y_layer = 0.0_wp
         allocate (lam_u(nu_face, nv_uface), source=LAM)
         allocate (lam_v(nx_vface, nv_face), source=LAM)

         call map_in(ms_a, vd_a)
         call vdiff_apply_momentum(grid, vd_a, ms_a, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0)
         call map_out(ms_a, vd_a)

         call map_in(ms_b, vd_b)
         call vdiff_apply_momentum(grid, vd_b, ms_b, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0)
         call map_out(ms_b, vd_b)

         ! Bed layer is k = 1.  Both start at U0 > 0 and can only be
         ! damped toward 0, so smaller residual == stronger damping.
         ubed_a = ms_a%u_face_x_layer(ig, jg, 1)
         ubed_b = ms_b%u_face_x_layer(ig, jg, 1)

         call check(error, ubed_a > 0.0_wp .and. ubed_a < U0, &
                    "damps: glue-off bed velocity should be partially damped, still positive")
         if (allocated(error)) exit checks
         call check(error, ubed_b < ubed_a - 1.0e-6_wp, &
                    "damps: bbl_glue ON must damp the near-bed velocity harder than plain drag")
      end block checks
      if (allocated(lam_u)) deallocate (lam_u, lam_v)
      call vd_a%destroy(); call vd_b%destroy()
      call ms_a%destroy(); call ms_b%destroy()
   end subroutine test_bbl_glue_damps

   subroutine test_face_thick_pointwise(error)
      !! Direct pointwise check of the public face-thickness blend for
      !! known h_a, h_b: arithmetic mean vs harmonic mean.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: HA = 2.0_wp, HB = 8.0_wp
      real(wp), parameter :: TOL = 1.0e-14_wp
      real(wp) :: dz_arith, dz_harm
      checks: block
         dz_arith = face_thick(HA, HB, .false.)
         dz_harm = face_thick(HA, HB, .true.)
         ! arithmetic: 0.5*(2+8) = 5
         call check(error, abs(dz_arith - 5.0_wp) < TOL, &
                    "face_thick arithmetic != 0.5*(h_a+h_b)")
         if (allocated(error)) exit checks
         ! harmonic: 2*2*8/(2+8) = 32/10 = 3.2
         call check(error, abs(dz_harm - 3.2_wp) < TOL, &
                    "face_thick harmonic != 2*h_a*h_b/(h_a+h_b)")
         if (allocated(error)) exit checks
         ! equal thicknesses: both means coincide.
         call check(error, abs(face_thick(4.0_wp, 4.0_wp, .true.) - 4.0_wp) < TOL, &
                    "face_thick harmonic of equal thicknesses != the common value")
      end block checks
   end subroutine test_face_thick_pointwise

   subroutine test_hvel_upwind_gate(error)
      !! The near-bed upwind (arithmetic-donor) blend inside the
      !! hvel_mom6 build is gated on `u_face·(h_r − h_l) < 0`.  (a) With
      !! uniform layers (h_r = h_l everywhere, h_delta = 0) the blend can
      !! never trigger, so hvel_upwind ON vs OFF is bit-identical.
      !! (b) With a thick→thin bed column across the face AND a velocity
      !! whose sign satisfies the trigger, ON vs OFF must differ (blend
      !! wired and gated exactly as documented).
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: du_uniform, du_thickthin

      ! (a) Uniform layers -> h_delta = 0 -> no trigger -> bit-identical
      !     (the sheared u makes the solve itself non-trivial, so this is
      !     a real bit-identity, not a 0-vs-0 accident).
      call run_upwind_pair(uniform=.true., max_du=du_uniform)
      call check(error, du_uniform == 0.0_wp, &
                 "hvel_upwind: ON vs OFF must be bit-identical when no face is thick->thin")
      if (allocated(error)) return

      ! (b) Thick->thin bed face + positive bed u -> u*h_delta < 0 -> trigger -> differ.
      call run_upwind_pair(uniform=.false., max_du=du_thickthin)
      call check(error, du_thickthin > 1.0e-12_wp, &
                 "hvel_upwind: ON vs OFF must differ once a bed face runs thick->thin (blend wired)")
   end subroutine test_hvel_upwind_gate

   subroutine run_upwind_pair(uniform, max_du)
      !! Solve the momentum vdiff twice (hvel_upwind ON vs OFF, all else
      !! equal, hvel_mom6 on) and return the max |Δu| between them.  A
      !! SHEARED u profile (positive at the bed) drives a non-trivial
      !! viscous solve either way.  When `uniform`, every cell has the
      !! same thickness (h_delta = 0 on every face) so the near-bed
      !! upwind blend can never trigger.  Otherwise a west-thick /
      !! east-thin bed layer makes `h_delta = h_r − h_l < 0` at the
      !! interior x-faces, and the positive bed u there gives
      !! `u·h_delta < 0` — firing the blend at the bed layer only.
      logical, intent(in) :: uniform
      real(wp), intent(out) :: max_du

      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms_on, ms_off
      type(ocean_vdiff_t) :: vd_on, vd_off
      integer, parameter :: NZ = 3
      real(wp), parameter :: DT = 300.0_wp
      real(wp), parameter :: U_PROF(NZ) = [0.4_wp, 0.1_wp, -0.2_wp]  !! sheared, bed +ve
      integer :: i, j, k, nx, ny
      real(wp) :: hbed

      call make_grid(grid, 6, 4)
      nx = grid%nx_total
      ny = grid%ny_total
      ms_on%nz_ml = NZ; ms_off%nz_ml = NZ
      call ms_on%init(grid); call ms_off%init(grid)
      call vd_on%init(grid, nz_ml=NZ); call vd_off%init(grid, nz_ml=NZ)

      vd_on%K_v_momentum = 0.3_wp
      vd_on%hvel_mom6 = .true.
      vd_on%hvel_harmonic = .true.   ! the upwind blend lives in the HARMONIC_VISC branch
      vd_on%hvel_upwind = .true.
      vd_off%K_v_momentum = 0.3_wp
      vd_off%hvel_mom6 = .true.
      vd_off%hvel_harmonic = .true.   ! the upwind blend lives in the HARMONIC_VISC branch
      vd_off%hvel_upwind = .false.

      do j = 1, ny
         do i = 1, nx
            ! Upper layers: fixed, uniform.
            ms_on%h_layer(i, j, 2) = 12.0_wp
            ms_on%h_layer(i, j, 3) = 20.0_wp
            ! Bed layer: uniform, or west-thick/east-thin ramp in i.
            if (uniform) then
               hbed = 8.0_wp
            else
               hbed = max(0.5_wp, 16.0_wp - 2.0_wp*real(i, wp))
            end if
            ms_on%h_layer(i, j, 1) = hbed
            do k = 1, NZ
               ms_off%h_layer(i, j, k) = ms_on%h_layer(i, j, k)
            end do
         end do
      end do
      do k = 1, NZ
         ms_on%u_face_x_layer(:, :, k) = U_PROF(k)
         ms_off%u_face_x_layer(:, :, k) = U_PROF(k)
      end do
      ms_on%v_face_y_layer = 0.0_wp
      ms_off%v_face_y_layer = 0.0_wp

      call map_in(ms_on, vd_on)
      call vdiff_apply_momentum(grid, vd_on, ms_on, DT)
      call map_out(ms_on, vd_on)

      call map_in(ms_off, vd_off)
      call vdiff_apply_momentum(grid, vd_off, ms_off, DT)
      call map_out(ms_off, vd_off)

      max_du = maxval(abs(ms_on%u_face_x_layer - ms_off%u_face_x_layer))

      call vd_on%destroy(); call vd_off%destroy()
      call ms_on%destroy(); call ms_off%destroy()
   end subroutine run_upwind_pair

   subroutine test_collapsed_layer_finite(error)
      !! Builds a column with an exactly collapsed interior layer (h_layer = 0 at k = 2 in both
      !! neighbour cells, so hvel(2) = 0 at the face) and a positive uniform kv, then runs the
      !! momentum vdiff solve for the viscous remnant γ. Without the `hf_k = max(hvel, H_VANISHED)`
      !! floor the α/β denominators `hf_k·dz` go to 0, giving an Inf diagonal and NaN γ. With the
      !! floor γ stays finite and in 0 < γ ≤ 1 for every layer, including the collapsed one. The
      !! default (non-mom6) hvel build gives an exact hvel(2) = 0.5·(0 + 0), and no drag or stress
      !! is needed: the interior coupling alone hits the zero denominator.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(barotropic_workstate_t) :: bt
      integer, parameter :: NZ = 4
      real(wp), parameter :: DT = 450.0_wp
      real(wp) :: h_prof(NZ)
      integer :: k, ig, jg
      logical :: bounded, no_nan
      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call vd%init(grid, nz_ml=NZ)
         call bt%init(grid, nz_ml=NZ)
         vd%K_v_momentum = 0.2_wp    ! kv > 0 at every interface (incl. the collapse)
         vd%hvel_mom6 = .false.      ! default build ⇒ hvel(2) = 0.5*(0+0) = EXACT 0
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost

         ! Interior layer k = 2 exactly collapsed; thick neighbours around it.
         h_prof = [10.0_wp, 0.0_wp, 12.0_wp, 20.0_wp]
         do k = 1, NZ
            ms%h_layer(:, :, k) = h_prof(k)
         end do
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp

         call map_in(ms, vd)
         call vdiff_apply_momentum(grid, vd, ms, DT, rho0=RHO0, &
                                   visc_rem_u=bt%visc_rem_u, visc_rem_v=bt%visc_rem_v)
         call map_out(ms, vd)

         bounded = .true.; no_nan = .true.
         do k = 1, NZ
            if (.not. ieee_is_finite(bt%visc_rem_u(ig, jg, k)) .or. &
                .not. ieee_is_finite(bt%visc_rem_v(ig, jg, k))) no_nan = .false.
            if (bt%visc_rem_u(ig, jg, k) <= 0.0_wp .or. &
                bt%visc_rem_u(ig, jg, k) > 1.0_wp + 1.0e-12_wp) bounded = .false.
            if (bt%visc_rem_v(ig, jg, k) <= 0.0_wp .or. &
                bt%visc_rem_v(ig, jg, k) > 1.0_wp + 1.0e-12_wp) bounded = .false.
         end do

         call check(error, no_nan, &
                    "collapsed layer: visc_rem NaN/Inf (hf_k denominator unfloored?)")
         if (allocated(error)) exit checks
         call check(error, bounded, &
                    "collapsed layer: violated 0 < gamma <= 1")
      end block checks
      call bt%destroy(); call vd%destroy(); call ms%destroy()
   end subroutine test_collapsed_layer_finite

   subroutine bbl_case(grid, ms, vd, eos, f_c, nz, h_prof, t_prof, u0, f0, form, cd, r_lin, bg)
      !! A uniform column state on a 4x3 grid with the per-face MOM6 BBL
      !! configured (`vdiff_bbl_configure`) and everything mapped.
      type(hgrid_t), intent(out) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_vdiff_t), intent(inout) :: vd
      type(eos_t), intent(out) :: eos
      real(wp), allocatable, intent(out) :: f_c(:, :)
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_prof(nz), t_prof(nz)
      real(wp), intent(in) :: u0, f0, cd, r_lin, bg
      integer, intent(in) :: form
      integer :: k

      call make_grid(grid, 4, 3)
      ms%nz_ml = nz
      call ms%init(grid)
      call vd%init(grid, nz_ml=nz)
      eos%variant = EOS_VARIANT_LINEAR
      eos%rho0 = RHO0
      eos%alpha_T = 0.2_wp     ! kg/m^3/K (the linear EOS takes dρ/dT)
      eos%beta_S = 0.76_wp     ! kg/m^3/PSU
      eos%T_ref = 0.0_wp
      eos%S_ref = 35.0_wp
      do k = 1, nz
         ms%h_layer(:, :, k) = h_prof(k)
         ms%tracers(ms%idx_temperature)%c(:, :, k) = t_prof(k)
         ms%tracers(ms%idx_salinity)%c(:, :, k) = 35.0_wp
      end do
      ms%u_face_x_layer = u0
      ms%v_face_y_layer = 0.0_wp
      allocate (f_c(grid%nx_total + 1, grid%ny_total + 1), source=f0)
      vd%hvel_mom6 = .true.
      vd%bbl_glue = .true.
      call vdiff_bbl_configure(vd, form, cd, r_lin, &
                               10.0_wp, bg, 0.0_wp, .false., RHO0, 1.0e-4_wp)
      call map_in(ms, vd)
      !$acc enter data copyin(f_c)
   end subroutine bbl_case

   subroutine bbl_case_unmap(ms, vd, f_c)
      !! Unmap what `bbl_case` mapped. `f_c` is unmapped through an allocatable dummy, as
      !! `bbl_case` mapped it: under nvfortran OpenMP offload that map also maps the
      !! dummy's descriptor, which a delete through the caller's local leaves behind.
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_vdiff_t), intent(inout) :: vd
      real(wp), allocatable, intent(inout) :: f_c(:, :)
      !$acc exit data delete(f_c)
      call map_out(ms, vd)
   end subroutine bbl_case_unmap

   subroutine test_set_bbl_unstratified(error)
      !! MOM6 `set_viscous_BBL`, quadratic law, unstratified, rotating.
      !! Uniform `u0`, `v = 0`, three 100 m layers: the HBBL (10 m) lies in
      !! the bed layer, so `u* = sqrt(cd)·sqrt(u0² + bg²)`; no density jump
      !! anywhere, so the stratification limit spans the whole column,
      !! `h_N = 300 m`; KW99 rotation then gives `bbl_thick = h_N/(1/2 +
      !! sqrt(1/4 + (2f·h_N/u*)²))` and `kv_bbl = sqrt(cd)·u*·bbl_thick`.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(eos_t) :: eos
      real(wp), allocatable :: f_c(:, :)
      real(wp), parameter :: CD = 3.0e-3_wp, BG = 0.1_wp, U0 = 0.2_wp, F0 = 1.0e-4_wp
      real(wp) :: ustar, thick, kv, rel_t, rel_k
      integer :: i, j

      call bbl_case(grid, ms, vd, eos, f_c, 3, [100.0_wp, 100.0_wp, 100.0_wp], &
                    [5.0_wp, 5.0_wp, 5.0_wp], U0, F0, BBL_FORM_QUADRATIC, CD, 0.0_wp, BG)
      call vdiff_set_viscous_bbl(grid, vd, ms, eos, f_c)
      !$acc update self(vd%kv_bbl_u, vd%bbl_thick_u, vd%kv_bbl_v, vd%bbl_thick_v)
      ustar = sqrt(CD)*sqrt(U0*U0 + BG*BG)
      thick = 300.0_wp/(0.5_wp + sqrt(0.25_wp + (300.0_wp*2.0_wp*F0/ustar)**2))
      kv = sqrt(CD)*ustar*thick
      i = 2 + grid%nghost
      j = 1 + grid%nghost
      rel_t = abs(vd%bbl_thick_u(i, j) - thick)/thick
      rel_k = abs(vd%kv_bbl_u(i, j) - kv)/kv
      call check(error, rel_t < 1.0e-12_wp, "unstratified: bbl_thick_u /= KW99 rotation limit")
      if (.not. allocated(error)) &
         call check(error, rel_k < 1.0e-12_wp, "unstratified: kv_bbl_u /= sqrt(cd)*u*·bbl_thick")
      ! A v-face sees u0 as the TRANSVERSE speed: same u_bbl, same answer.
      if (.not. allocated(error)) &
         call check(error, abs(vd%kv_bbl_v(i, j + 1) - kv)/kv < 1.0e-12_wp, &
                    "unstratified: kv_bbl_v must use the transverse speed (set_u_at_v)")
      call bbl_case_unmap(ms, vd, f_c)
      call vd%destroy()
      call ms%destroy()
   end subroutine test_set_bbl_unstratified

   subroutine test_set_bbl_stratified(error)
      !! The stratification limit (KW99 eq. 2.22, Stephens & Hallberg):
      !! two 100 m layers, 0 °C under 10 °C, at rest, no rotation.  The
      !! interface density jump `Δρ·h₁` far exceeds `400·ρ₀·u*²/g`, so the
      !! BBL takes only the fraction `sqrt(ustarsq/Δfn)` of the bed layer
      !! and stops; `u* = sqrt(cd)·bg_vel` (empty-flow limit of the
      !! quadratic law at rest), `bbl_thick = h_N` with `f = 0`.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(eos_t) :: eos
      real(wp), allocatable :: f_c(:, :)
      real(wp), parameter :: CD = 3.0e-3_wp, BG = 0.1_wp
      real(wp) :: ustar, ustarsq, drdt, drds, dfn, h_n, press
      integer :: i, j

      call bbl_case(grid, ms, vd, eos, f_c, 2, [100.0_wp, 100.0_wp], [0.0_wp, 10.0_wp], &
                    0.0_wp, 0.0_wp, BBL_FORM_QUADRATIC, CD, 0.0_wp, BG)
      call vdiff_set_viscous_bbl(grid, vd, ms, eos, f_c)
      !$acc update self(vd%kv_bbl_u, vd%bbl_thick_u)
      ustar = sqrt(CD)*BG
      ustarsq = 400.0_wp*RHO0/GRAVITY*ustar*ustar
      press = RHO0*GRAVITY*200.0_wp
      call eos_density_derivs(eos, 0.0_wp, 35.0_wp, press, drdt, drds)
      dfn = drdt*(0.0_wp - 10.0_wp)*100.0_wp
      h_n = 100.0_wp*sqrt(ustarsq/dfn)
      i = 2 + grid%nghost
      j = 1 + grid%nghost
      call check(error, dfn > ustarsq, "stratified: the case must be stratification-limited")
      if (.not. allocated(error)) &
         call check(error, abs(vd%bbl_thick_u(i, j) - h_n)/h_n < 1.0e-10_wp, &
                    "stratified: bbl_thick_u /= h1*sqrt(ustarsq/dfn)")
      if (.not. allocated(error)) &
         call check(error, abs(vd%kv_bbl_u(i, j) - sqrt(CD)*ustar*h_n)/(sqrt(CD)*ustar*h_n) &
                    < 1.0e-10_wp, "stratified: kv_bbl_u /= sqrt(cd)*u*·h_N")
      call bbl_case_unmap(ms, vd, f_c)
      call vd%destroy()
      call ms%destroy()
   end subroutine test_set_bbl_stratified

   subroutine test_set_bbl_deep(error)
      !! The two analytic limits above on 150 layers (no compile-time bound on
      !! nz).  Unstratified and rotating, 149 x 2 m under a 3 m top layer: the
      !! stratification limit takes every layer, top one included, `h_N = 301 m`.  Stratified, a
      !! 100 m bed layer at 0 degC under 149 x 1 m at 10 degC: `h_N =
      !! h1*sqrt(ustarsq/dfn)`.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 150
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(eos_t) :: eos
      real(wp), allocatable :: f_c(:, :)
      real(wp), parameter :: CD = 3.0e-3_wp, BG = 0.1_wp, U0 = 0.2_wp, F0 = 1.0e-4_wp
      real(wp) :: hp(NZ), tp(NZ), ustar, ustarsq, thick, kv, drdt, drds, dfn, h_n
      integer :: i, j

      i = 0
      j = 0
      hp = 2.0_wp
      hp(NZ) = 3.0_wp
      tp = 5.0_wp
      call bbl_case(grid, ms, vd, eos, f_c, NZ, hp, tp, U0, F0, BBL_FORM_QUADRATIC, CD, 0.0_wp, BG)
      call vdiff_set_viscous_bbl(grid, vd, ms, eos, f_c)
      !$acc update self(vd%kv_bbl_u, vd%bbl_thick_u)
      ustar = sqrt(CD)*sqrt(U0*U0 + BG*BG)
      thick = 301.0_wp/(0.5_wp + sqrt(0.25_wp + (301.0_wp*2.0_wp*F0/ustar)**2))
      kv = sqrt(CD)*ustar*thick
      i = 2 + grid%nghost
      j = 1 + grid%nghost
      call check(error, abs(vd%bbl_thick_u(i, j) - thick)/thick < 1.0e-12_wp .and. &
                 abs(vd%kv_bbl_u(i, j) - kv)/kv < 1.0e-12_wp, &
                 "deep unstratified: bbl_thick_u / kv_bbl_u /= the KW99 rotation limit of 301 m")
      call bbl_case_unmap(ms, vd, f_c)
      call vd%destroy()
      call ms%destroy()
      deallocate (f_c)
      if (allocated(error)) return

      hp = 1.0_wp
      hp(1) = 100.0_wp
      tp = 10.0_wp
      tp(1) = 0.0_wp
      call bbl_case(grid, ms, vd, eos, f_c, NZ, hp, tp, 0.0_wp, 0.0_wp, BBL_FORM_QUADRATIC, CD, &
                    0.0_wp, BG)
      call vdiff_set_viscous_bbl(grid, vd, ms, eos, f_c)
      !$acc update self(vd%bbl_thick_u)
      ustar = sqrt(CD)*BG
      ustarsq = 400.0_wp*RHO0/GRAVITY*ustar*ustar
      call eos_density_derivs(eos, 0.0_wp, 35.0_wp, RHO0*GRAVITY*249.0_wp, drdt, drds)
      dfn = drdt*(0.0_wp - 10.0_wp)*100.0_wp
      h_n = 100.0_wp*sqrt(ustarsq/dfn)
      call check(error, abs(vd%bbl_thick_u(i, j) - h_n)/h_n < 1.0e-10_wp, &
                 "deep stratified: bbl_thick_u /= h1*sqrt(ustarsq/dfn)")
      call bbl_case_unmap(ms, vd, f_c)
      call vd%destroy()
      call ms%destroy()
   end subroutine test_set_bbl_deep

   subroutine test_glue_quadratic_single_layer(error)
      !! End to end: configure -> `vdiff_set_viscous_bbl` -> the momentum
      !! solve, quadratic law, ONE 50 m layer, no interior viscosity, no
      !! rotation.  `h_N = H` (the top-layer rule), `bbl_thick = H`,
      !! `kv_bbl = cd·u_bbl·H`, and the bed row is MOM6's piston
      !! `a_cpl = kv_bbl/min(H/2, bbl_thick)` (bottom boundary layer
      !! coupling per Killworth & Edwards 1999),
      !! so one backward-Euler step gives `u0/(1 + dt·kv_bbl/(H·H/2))` —
      !! the explicit drag apply is not involved at all.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(eos_t) :: eos
      real(wp), allocatable :: f_c(:, :)
      real(wp), parameter :: CD = 3.0e-3_wp, BG = 0.1_wp, U0 = 0.3_wp, H = 50.0_wp
      real(wp), parameter :: DT = 900.0_wp
      real(wp) :: kv, u_expect
      integer :: i, j

      call bbl_case(grid, ms, vd, eos, f_c, 1, [H], [5.0_wp], U0, 0.0_wp, &
                    BBL_FORM_QUADRATIC, CD, 0.0_wp, BG)
      vd%K_v_momentum = 0.0_wp
      call vdiff_set_viscous_bbl(grid, vd, ms, eos, f_c)
      call vdiff_apply_momentum(grid, vd, ms, DT, rho0=RHO0)
      call bbl_case_unmap(ms, vd, f_c)
      kv = CD*sqrt(U0*U0 + BG*BG)*H
      u_expect = U0/(1.0_wp + DT*kv/(H*0.5_wp*H))
      i = 2 + grid%nghost
      j = 1 + grid%nghost
      call check(error, abs(ms%u_face_x_layer(i, j, 1) - u_expect) < 1.0e-12_wp, &
                 "single layer: glue bed piston /= u0/(1+dt*kv_bbl/(H*H/2))")
      call vd%destroy()
      call ms%destroy()
   end subroutine test_glue_quadratic_single_layer

   subroutine test_kept_couplings(error)
      !! The stored `Kv_u` and `taux_bot` against the momentum the solve moved. With
      !! `kv(k) = (a(k-1/2) + a(k+1/2))/2*h` and no coupling through the surface, the couplings
      !! follow from the top down, and each layer obeys `h du/dt = a_up (u_up - u) - a_lo (u - u_lo)`.
      !! The bed stress is what the whole column lost.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(eos_t) :: eos
      real(wp), allocatable :: f_c(:, :)
      integer, parameter :: NZ = 4
      real(wp), parameter :: U0 = 0.3_wp, DT = 900.0_wp, H(NZ) = [4.0_wp, 6.0_wp, 10.0_wp, 20.0_wp]
      real(wp) :: a_lo, a_up, u1(0:NZ), want, got, lost
      integer :: i, j, k

      call bbl_case(grid, ms, vd, eos, f_c, NZ, H, [5.0_wp, 5.0_wp, 5.0_wp, 5.0_wp], U0, 0.0_wp, &
                    BBL_FORM_QUADRATIC, 3.0e-3_wp, 0.0_wp, 0.1_wp)
      vd%K_v_momentum = 1.0e-2_wp
      allocate (vd%kv_face_u, mold=ms%u_face_x_layer)
      allocate (vd%kv_face_v, mold=ms%v_face_y_layer)
      allocate (vd%tau_bed_u, mold=vd%kv_bbl_u)
      allocate (vd%tau_bed_v, mold=vd%kv_bbl_v)
      !$acc enter data create(vd%kv_face_u, vd%kv_face_v, vd%tau_bed_u, vd%tau_bed_v)
      call vdiff_set_viscous_bbl(grid, vd, ms, eos, f_c)
      call vdiff_apply_momentum(grid, vd, ms, DT, rho0=RHO0)
      !$acc update self(vd%kv_face_u, vd%tau_bed_u)
      call bbl_case_unmap(ms, vd, f_c)
      i = 2 + grid%nghost
      j = 1 + grid%nghost
      u1(0) = 0.0_wp
      u1(1:NZ) = ms%u_face_x_layer(i, j, :)
      lost = RHO0*sum(H*(U0 - u1(1:NZ)))/DT
      call check(error, lost > 1.0e-3_wp, "the bed must take momentum")
      if (.not. allocated(error)) call check(error, abs(vd%tau_bed_u(i, j) - lost) < 1.0e-10_wp*lost, &
                                             "bed stress is not the momentum the column lost")
      a_up = 0.0_wp
      do k = NZ, 1, -1
         if (allocated(error)) exit
         a_lo = 2.0_wp*vd%kv_face_u(i, j, k)/H(k) - a_up
         got = H(k)*(u1(k) - U0)/DT
         want = -a_lo*(u1(k) - u1(k - 1))
         if (k < NZ) want = want + a_up*(u1(k + 1) - u1(k))
         call check(error, abs(got - want) < 1.0e-12_wp, "stored viscosity does not reproduce the solve")
         a_up = a_lo
      end do
      call vd%destroy()
      call ms%destroy()
   end subroutine test_kept_couplings

end module test_ocean_vdiff_bbl
