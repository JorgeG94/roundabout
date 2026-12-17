!! Unit tests for the `visc_rem` (viscous remnant) producer. `bt_work%visc_rem_u/v`
!! holds gamma_k = (1/dt)·du_k^{n+1}/dA, the post-friction layer velocity response to a
!! uniform barotropic acceleration. `vdiff_apply_momentum` fills it by re-solving the
!! factorized momentum tridiagonal with RHS = 1. Rows are normalized by h_k (unlike
!! MOM6's `h_u(k)` RHS; see `diffuse_velocity_columns_impl` in `rdb_ocean_vdiff.F90`).
!! Roundabout is bottom-up: k=1 is the bed (gamma smallest), k=nz the surface (gamma -> 1).
!!
!! Cases:
!!   1. `no_drag_remnant_is_exactly_one`: no-flux top and bottom cannot remove a uniform
!!      acceleration, so gamma = 1 to round-off for any interior nu, h, dt.
!!   2. `strong_drag_remnant_matches_analytic_profile`: near no-slip bottom drag gives
!!      gamma(z) ~ 1 - exp(-(z+D)/sqrt(nu dt)) in the interior (not the near-bed band or
!!      the top layer, where the finite-D surface BC matters).
!!   3. `remnant_bounded_and_monotone`: discrete maximum principle, 0 < gamma <= 1,
!!      non-decreasing bed to surface, no NaN.
!!   4. `remnant_absent_is_bit_identical`: default-off contract; the producer must not
!!      perturb the momentum solve it shares a kernel with.
!!   5. `remnant_consistent_with_momentum_response`: gamma equals (1/dt)·du^{n+1}/dA,
!!      checked by finite difference against the same linear operator.
!!   6. `producer_then_corrector_biases_against_bbl`: end-to-end wire: the producer fills
!!      `bt_work%visc_rem_u/v`, `apply_bt_correction` reads it and biases the corrector's
!!      du against a frictional BBL while preserving depth-mean du. Guards against a dead
!!      wire between a producer and consumer that both pass alone.
module test_ocean_visc_rem
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_barotropic_workstate, only: barotropic_workstate_t
   use rdb_ocean_vdiff, only: ocean_vdiff_t, vdiff_apply_momentum
   use rdb_barotropic_coupling, only: apply_bt_correction
   use rdb_ocean_metrics, only: ocean_metrics_t
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_ocean_dyn, only: ocean_dyn_t, vmix_apply_in_stage
   use rdb_ocean_vmix, only: ocean_vmix_t
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_bottom_drag, only: ocean_bottom_drag_t
   implicit none
   private

   public :: collect_ocean_visc_rem_tests

   integer, parameter :: NGHOST = 2
   real(wp), parameter :: RHO0 = 1035.0_wp

contains

   subroutine collect_ocean_visc_rem_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("no_drag_remnant_is_exactly_one", &
                               test_no_drag_remnant_is_one), &
                  new_unittest("strong_drag_remnant_matches_analytic_profile", &
                               test_analytic_profile), &
                  new_unittest("remnant_bounded_and_monotone", &
                               test_bounded_and_monotone), &
                  new_unittest("remnant_absent_is_bit_identical", &
                               test_absent_is_bit_identical), &
                  new_unittest("remnant_consistent_with_momentum_response", &
                               test_consistent_with_definition), &
                  new_unittest("producer_then_corrector_biases_against_bbl", &
                               test_end_to_end_wire), &
                  new_unittest("pr1_single_layer_linear_drag_closed_form", &
                               test_pr1_single_layer_closed_form), &
                  new_unittest("pr1_two_layer_bbl_glue_closed_form", &
                               test_pr1_two_layer_bbl_glue_closed_form), &
                  new_unittest("pr1_predictor_remnant_uses_full_dt_not_dt_pred", &
                               test_pr1_predictor_dt_remnant) &
                  ]
   end subroutine collect_ocean_visc_rem_tests

   subroutine make_grid(grid, nx_phys, ny_phys)
      type(hgrid_t), intent(out) :: grid
      integer, intent(in) :: nx_phys, ny_phys
      call grid%init(nx_phys, ny_phys, NGHOST, 1.0_wp, 1.0_wp)
   end subroutine make_grid

   subroutine map_in(ms, vd)
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_vdiff_t), intent(inout) :: vd
      !$omp target enter data map(to: ms)
      call ms%enter_data()
      !$omp target enter data map(to: vd)
      call vd%enter_data()
   end subroutine map_in

   subroutine map_out(ms, vd)
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_vdiff_t), intent(inout) :: vd
      call vd%exit_data()
      !$omp target exit data map(delete: vd)
      call ms%exit_data()
      !$omp target exit data map(delete: ms)
   end subroutine map_out

   ! -----------------------------------------------------------------

   subroutine test_no_drag_remnant_is_one(error)
      !! Stratified h, large constant K_v, NO drag: the operator's row
      !! sums are exactly 1 (a no-flux/no-flux viscous operator cannot
      !! remove a uniform acceleration), so visc_rem must equal 1 to
      !! round-off — for any viscosity, any layer thicknesses, any dt.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(barotropic_workstate_t) :: bt
      integer, parameter :: NZ = 5
      real(wp), parameter :: DT = 900.0_wp
      integer :: k
      real(wp) :: max_dev
      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call vd%init(grid, nz_ml=NZ)
         call bt%init(grid, nz_ml=NZ)
         vd%K_v_momentum = 3.5_wp        ! large interior viscosity
         vd%implicit_drag = .false.      ! NO drag: row sums stay exactly 1

         do k = 1, NZ
            ms%h_layer(:, :, k) = real(k, wp)*17.0_wp   ! stratified, non-uniform
         end do
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp

         call map_in(ms, vd)
         call vdiff_apply_momentum(grid, vd, ms, DT, &
                                   visc_rem_u=bt%visc_rem_u, visc_rem_v=bt%visc_rem_v)
         call map_out(ms, vd)

         max_dev = max(maxval(abs(bt%visc_rem_u - 1.0_wp)), &
                       maxval(abs(bt%visc_rem_v - 1.0_wp)))
         call check(error, max_dev < 1.0e-12_wp, &
                    "no-drag row-sum invariant: visc_rem must equal 1 to round-off")
      end block checks
      call bt%destroy(); call vd%destroy(); call ms%destroy()
   end subroutine test_no_drag_remnant_is_one

   subroutine test_analytic_profile(error)
      !! Single-column analytic target (§3.4): constant ν, uniform dz,
      !! deep water (D >> δ=√(νΔt)), near-no-slip bed (huge λ_bot).
      !! γ(z) ≈ 1 − exp(−(z+D)/δ) with z measured from the bed at
      !! z=-D (so z+D = height above bed).  Excludes the near-bed band
      !! (finite-λ departs from the continuum Dirichlet limit — the
      !! producer/consumer wire test 6 exercises that regime directly)
      !! and the top layer (finite-D free-surface BC).  Tolerance
      !! chosen empirically from the discrete solve (§9.2 spec quotes
      !! ~2-3% — the achieved max abs error here is ~2.4%).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(barotropic_workstate_t) :: bt
      integer, parameter :: NZ = 40
      real(wp), parameter :: DZ = 2.0_wp, NU = 0.1_wp, DT = 1000.0_wp
      real(wp), parameter :: LAM_HUGE = 1.0e6_wp
      real(wp), parameter :: DELTA = sqrt(NU*DT)   ! = 10 m
      integer, parameter :: K_LO = 8   ! exclude k < K_LO (near-bed band)
      real(wp), parameter :: TOL = 0.03_wp
      real(wp), allocatable :: lam_u(:, :), lam_v(:, :)
      real(wp) :: z_above_bed, analytic, max_abs_err
      integer :: k, nu_face, nv_uface, nx_vface, nv_face, ig, jg
      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call vd%init(grid, nz_ml=NZ)
         call bt%init(grid, nz_ml=NZ)
         vd%K_v_momentum = NU
         vd%implicit_drag = .true.
         nu_face = size(ms%u_face_x_layer, 1)
         nv_uface = size(ms%u_face_x_layer, 2)
         nx_vface = size(ms%v_face_y_layer, 1)
         nv_face = size(ms%v_face_y_layer, 2)
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost

         ms%h_layer = DZ
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp
         allocate (lam_u(nu_face, nv_uface), source=LAM_HUGE)
         allocate (lam_v(nx_vface, nv_face), source=LAM_HUGE)

         call map_in(ms, vd)
         call vdiff_apply_momentum(grid, vd, ms, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0, &
                                   visc_rem_u=bt%visc_rem_u, visc_rem_v=bt%visc_rem_v)
         call map_out(ms, vd)

         max_abs_err = 0.0_wp
         do k = K_LO, NZ - 1
            z_above_bed = (real(k, wp) - 0.5_wp)*DZ
            analytic = 1.0_wp - exp(-z_above_bed/DELTA)
            max_abs_err = max(max_abs_err, abs(bt%visc_rem_u(ig, jg, k) - analytic))
         end do
         call check(error, max_abs_err < TOL, &
                    "strong-drag remnant profile deviates from 1-exp(-(z+D)/sqrt(nu*dt))")
      end block checks
      if (allocated(lam_u)) deallocate (lam_u, lam_v)
      call bt%destroy(); call vd%destroy(); call ms%destroy()
   end subroutine test_analytic_profile

   subroutine test_bounded_and_monotone(error)
      !! Discrete maximum principle: for several ν (including ν=0) with
      !! strong bottom drag and stratified h, 0 < γ ≤ 1, γ is
      !! non-decreasing bed(k=1)→surface(k=nz), γ_1 < γ_nz strictly
      !! (λ_bot > 0), and no NaN.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(barotropic_workstate_t) :: bt
      integer, parameter :: NZ = 6
      real(wp), parameter :: DT = 450.0_wp, LAM = 0.08_wp
      real(wp) :: nu_list(3)
      real(wp), allocatable :: lam_u(:, :), lam_v(:, :)
      integer :: k, trial, nu_face, nv_uface, nx_vface, nv_face, ig, jg
      logical :: bounded, monotone, no_nan, strict

      nu_list = [0.0_wp, 0.02_wp, 2.0_wp]
      do trial = 1, size(nu_list)
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call vd%init(grid, nz_ml=NZ)
         call bt%init(grid, nz_ml=NZ)
         vd%K_v_momentum = nu_list(trial)
         vd%implicit_drag = .true.
         nu_face = size(ms%u_face_x_layer, 1)
         nv_uface = size(ms%u_face_x_layer, 2)
         nx_vface = size(ms%v_face_y_layer, 1)
         nv_face = size(ms%v_face_y_layer, 2)
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost

         do k = 1, NZ
            ms%h_layer(:, :, k) = real(k, wp)*12.0_wp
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

         bounded = .true.
         monotone = .true.
         no_nan = .true.
         do k = 1, NZ
            if (bt%visc_rem_u(ig, jg, k) <= 0.0_wp .or. &
                bt%visc_rem_u(ig, jg, k) > 1.0_wp + 1.0e-12_wp) bounded = .false.
            if (bt%visc_rem_u(ig, jg, k) /= bt%visc_rem_u(ig, jg, k)) no_nan = .false.
            if (k > 1) then
               if (bt%visc_rem_u(ig, jg, k) < bt%visc_rem_u(ig, jg, k - 1) - 1.0e-13_wp) &
                  monotone = .false.
            end if
         end do
         strict = bt%visc_rem_u(ig, jg, 1) < bt%visc_rem_u(ig, jg, NZ) - 1.0e-10_wp

         deallocate (lam_u, lam_v)
         call bt%destroy(); call vd%destroy(); call ms%destroy()

         call check(error, bounded, "visc_rem: violated 0 < gamma <= 1")
         if (allocated(error)) return
         call check(error, no_nan, "visc_rem: NaN detected")
         if (allocated(error)) return
         call check(error, monotone, "visc_rem: not non-decreasing bed->surface")
         if (allocated(error)) return
         call check(error, strict, &
                    "visc_rem: bed value should be strictly less than surface (lambda_bot>0)")
         if (allocated(error)) return
      end do
   end subroutine test_bounded_and_monotone

   subroutine test_absent_is_bit_identical(error)
      !! Producer is a pure add-on: two identical states, A solved
      !! WITHOUT visc_rem_u/v, B solved WITH.  u_face/v_face_layer
      !! must be bit-identical — the remnant reads the surviving
      !! factorization and writes only visc_rem_out, so it cannot
      !! perturb the momentum answer it shares a kernel with (also
      !! catches an NVHPC FMA/codegen perturbation from the new
      !! in-kernel branch).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms_a, ms_b
      type(ocean_vdiff_t) :: vd_a, vd_b
      type(barotropic_workstate_t) :: bt_b
      integer, parameter :: NZ = 6
      real(wp), parameter :: DT = 300.0_wp
      real(wp), allocatable :: lam_u(:, :), lam_v(:, :)
      real(wp) :: max_du
      integer :: k, nu_face, nv_uface, nx_vface, nv_face
      checks: block
         call make_grid(grid, 5, 4)
         ms_a%nz_ml = NZ; ms_b%nz_ml = NZ
         call ms_a%init(grid); call ms_b%init(grid)
         call vd_a%init(grid, nz_ml=NZ); call vd_b%init(grid, nz_ml=NZ)
         call bt_b%init(grid, nz_ml=NZ)
         vd_a%K_v_momentum = 2.0e-2_wp
         vd_b%K_v_momentum = 2.0e-2_wp
         vd_a%implicit_drag = .true.
         vd_b%implicit_drag = .true.
         nu_face = size(ms_a%u_face_x_layer, 1)
         nv_uface = size(ms_a%u_face_x_layer, 2)
         nx_vface = size(ms_a%v_face_y_layer, 1)
         nv_face = size(ms_a%v_face_y_layer, 2)
         allocate (lam_u(nu_face, nv_uface), source=0.02_wp)
         allocate (lam_v(nx_vface, nv_face), source=0.02_wp)

         do k = 1, NZ
            ms_a%h_layer(:, :, k) = real(k, wp)*8.0_wp
            ms_b%h_layer(:, :, k) = real(k, wp)*8.0_wp
            ms_a%u_face_x_layer(:, :, k) = 0.2_wp*real(k, wp)
            ms_b%u_face_x_layer(:, :, k) = 0.2_wp*real(k, wp)
            ms_a%v_face_y_layer(:, :, k) = -0.1_wp*real(k, wp)
            ms_b%v_face_y_layer(:, :, k) = -0.1_wp*real(k, wp)
         end do

         call map_in(ms_a, vd_a)
         call vdiff_apply_momentum(grid, vd_a, ms_a, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0)
         call map_out(ms_a, vd_a)

         call map_in(ms_b, vd_b)
         call vdiff_apply_momentum(grid, vd_b, ms_b, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0, &
                                   visc_rem_u=bt_b%visc_rem_u, visc_rem_v=bt_b%visc_rem_v)
         call map_out(ms_b, vd_b)

         max_du = max(maxval(abs(ms_a%u_face_x_layer - ms_b%u_face_x_layer)), &
                      maxval(abs(ms_a%v_face_y_layer - ms_b%v_face_y_layer)))
         call check(error, max_du == 0.0_wp, &
                    "visc_rem absent vs present: momentum solve must be bit-identical")
      end block checks
      if (allocated(lam_u)) deallocate (lam_u, lam_v)
      call bt_b%destroy()
      call vd_a%destroy(); call vd_b%destroy()
      call ms_a%destroy(); call ms_b%destroy()
   end subroutine test_absent_is_bit_identical

   subroutine test_consistent_with_definition(error)
      !! gamma_k IS (1/dt)*d(u_k^{n+1})/d(Abar) by construction: solve
      !! A with u^n = u0, B with u^n = u0 + dt*Abar (a spatially-uniform-
      !! in-k barotropic acceleration applied over the SAME dt as a
      !! uniform RHS-seed increment).  Because the backward-Euler
      !! operator is exactly linear, (u_B,k - u_A,k)/(dt*Abar) equals
      !! visc_rem_k to machine precision — no discretization error, a
      !! sharper check than the analytic-profile test.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms_a, ms_b
      type(ocean_vdiff_t) :: vd_a, vd_b
      type(barotropic_workstate_t) :: bt_a
      integer, parameter :: NZ = 8
      real(wp), parameter :: DT = 240.0_wp, ABAR = 0.37_wp
      real(wp), parameter :: DELTA_U = DT*ABAR
      real(wp), allocatable :: lam_u(:, :), lam_v(:, :)
      real(wp) :: max_diff, fd_gamma
      integer :: k, nu_face, nv_uface, nx_vface, nv_face, ig, jg
      checks: block
         call make_grid(grid, 4, 4)
         ms_a%nz_ml = NZ; ms_b%nz_ml = NZ
         call ms_a%init(grid); call ms_b%init(grid)
         call vd_a%init(grid, nz_ml=NZ); call vd_b%init(grid, nz_ml=NZ)
         call bt_a%init(grid, nz_ml=NZ)
         vd_a%K_v_momentum = 0.15_wp
         vd_b%K_v_momentum = 0.15_wp
         vd_a%implicit_drag = .true.
         vd_b%implicit_drag = .true.
         nu_face = size(ms_a%u_face_x_layer, 1)
         nv_uface = size(ms_a%u_face_x_layer, 2)
         nx_vface = size(ms_a%v_face_y_layer, 1)
         nv_face = size(ms_a%v_face_y_layer, 2)
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost
         allocate (lam_u(nu_face, nv_uface), source=0.03_wp)
         allocate (lam_v(nx_vface, nv_face), source=0.03_wp)

         do k = 1, NZ
            ms_a%h_layer(:, :, k) = real(k, wp)*9.0_wp
            ms_b%h_layer(:, :, k) = real(k, wp)*9.0_wp
            ! Non-trivial, non-monotone u^n so the check isn't hiding a
            ! symmetry accident.
            ms_a%u_face_x_layer(:, :, k) = 0.3_wp*sin(real(k, wp))
            ms_b%u_face_x_layer(:, :, k) = 0.3_wp*sin(real(k, wp)) + DELTA_U
            ms_a%v_face_y_layer(:, :, k) = 0.0_wp
            ms_b%v_face_y_layer(:, :, k) = 0.0_wp
         end do

         call map_in(ms_a, vd_a)
         call vdiff_apply_momentum(grid, vd_a, ms_a, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0, &
                                   visc_rem_u=bt_a%visc_rem_u, visc_rem_v=bt_a%visc_rem_v)
         call map_out(ms_a, vd_a)

         call map_in(ms_b, vd_b)
         call vdiff_apply_momentum(grid, vd_b, ms_b, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0)
         call map_out(ms_b, vd_b)

         max_diff = 0.0_wp
         do k = 1, NZ
            fd_gamma = (ms_b%u_face_x_layer(ig, jg, k) - ms_a%u_face_x_layer(ig, jg, k))/DELTA_U
            max_diff = max(max_diff, abs(fd_gamma - bt_a%visc_rem_u(ig, jg, k)))
         end do
         call check(error, max_diff < 1.0e-9_wp, &
                    "visc_rem must equal the finite-difference momentum response to Abar")
      end block checks
      if (allocated(lam_u)) deallocate (lam_u, lam_v)
      call bt_a%destroy()
      call vd_a%destroy(); call vd_b%destroy()
      call ms_a%destroy(); call ms_b%destroy()
   end subroutine test_consistent_with_definition

   subroutine test_end_to_end_wire(error)
      !! The trap-#1 defence: run the REAL producer
      !! (vdiff_apply_momentum) into bt_work%visc_rem_u/v, then feed
      !! that SAME field into the REAL consumer (apply_bt_correction,
      !! use_visc_rem).  Assert (a) visc_rem is no
      !! longer identically 1 after the producer call; (b) the bed
      !! layer's BT-corrector Δu is strictly smaller than the uniform
      !! fold's (a barotropic acceleration no longer pushes water
      !! inside the frictional BBL as hard); (c) the column depth-mean
      !! Δu is unchanged to round-off (the mass-flux invariant survives
      !! the visc_rem re-weighting) in BOTH runs.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(multilayer_state_t) :: ms_a, ms_b
      type(barotropic_workstate_t) :: bt
      type(ocean_metrics_t) :: metrics
      integer, parameter :: NZ = 4
      real(wp), parameter :: DT = 600.0_wp, LAM_STRONG = 0.05_wp
      real(wp), parameter :: U0 = 0.5_wp
      real(wp), allocatable :: lam_u(:, :), lam_v(:, :)
      real(wp) :: max_dev, du_bed_a, du_bed_b, mean_a, mean_b
      integer :: k, nu_face, nv_uface, nx_vface, nv_face, ig, jg
      call make_grid(grid, 4, 4)
      ms%nz_ml = NZ
      call ms%init(grid)
      call vd%init(grid, nz_ml=NZ)
      call bt%init(grid, nz_ml=NZ)
      ms_a%nz_ml = NZ; ms_b%nz_ml = NZ
      call ms_a%init(grid); call ms_b%init(grid)
      call make_cartesian_metrics(metrics, grid)
      checks: block
         vd%K_v_momentum = 5.0e-2_wp
         vd%implicit_drag = .true.
         nu_face = size(ms%u_face_x_layer, 1)
         nv_uface = size(ms%u_face_x_layer, 2)
         nx_vface = size(ms%v_face_y_layer, 1)
         nv_face = size(ms%v_face_y_layer, 2)
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost
         allocate (lam_u(nu_face, nv_uface), source=LAM_STRONG)
         allocate (lam_v(nx_vface, nv_face), source=LAM_STRONG)

         do k = 1, NZ
            ms%h_layer(:, :, k) = 25.0_wp   ! uniform h: isolate visc_rem's effect
         end do
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp

         ! ---- Step 9 (producer): the real vdiff kernel fills bt%visc_rem ----
         call map_in(ms, vd)
         call vdiff_apply_momentum(grid, vd, ms, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0, &
                                   visc_rem_u=bt%visc_rem_u, visc_rem_v=bt%visc_rem_v)
         call map_out(ms, vd)

         max_dev = maxval(abs(bt%visc_rem_u - 1.0_wp))
         call check(error, max_dev > 1.0e-3_wp, &
                    "producer: visc_rem_u should no longer be identically 1 after the "// &
                    "implicit-drag vdiff call")
         if (allocated(error)) exit checks

         ! ---- Step 7 (consumer, on TWO independent states): uniform vs
         ! visc_rem-weighted, using the SAME producer-filled bt%visc_rem ----
         ms_a%h_layer = 25.0_wp; ms_b%h_layer = 25.0_wp
         ms_a%u_face_x_layer = U0; ms_b%u_face_x_layer = U0
         ms_a%v_face_y_layer = 0.0_wp; ms_b%v_face_y_layer = 0.0_wp

         bt%bt_ubt_end = 1.0_wp; bt%bt_vbt_end = 0.0_wp
         bt%ubt_at_n = U0; bt%vbt_at_n = 0.0_wp
         bt%F_bt_u = 0.0_wp; bt%F_bt_v = 0.0_wp
         bt%bt_H_ref = 100.0_wp; bt%bt_eta_end = 0.0_wp

         call apply_bt_correction(bt, ms_a, DT, metrics, skip_h_rescale=.true., &
                                  use_visc_rem=.false.)
         call apply_bt_correction(bt, ms_b, DT, metrics, skip_h_rescale=.true., &
                                  use_visc_rem=.true.)

         du_bed_a = ms_a%u_face_x_layer(ig, jg, 1) - U0
         du_bed_b = ms_b%u_face_x_layer(ig, jg, 1) - U0
         call check(error, du_bed_b < du_bed_a - 1.0e-8_wp, &
                    "consumer: visc_rem-weighted bed Delta-u must be smaller than the "// &
                    "uniform fold's (biased against the frictional BBL)")
         if (allocated(error)) exit checks

         mean_a = sum(ms_a%u_face_x_layer(ig, jg, :))/real(NZ, wp)
         mean_b = sum(ms_b%u_face_x_layer(ig, jg, :))/real(NZ, wp)
         call check(error, abs(mean_a - 1.0_wp) < 1.0e-12_wp, &
                    "uniform run: depth-mean must equal bt_ubt_end")
         if (allocated(error)) exit checks
         call check(error, abs(mean_b - 1.0_wp) < 1.0e-12_wp, &
                    "visc_rem run: depth-mean must STILL equal bt_ubt_end")
      end block checks
      if (allocated(lam_u)) deallocate (lam_u, lam_v)
      call destroy_cartesian_metrics(metrics)
      call bt%destroy()
      call vd%destroy(); call ms%destroy()
      call ms_a%destroy(); call ms_b%destroy()
   end subroutine test_end_to_end_wire

   subroutine test_pr1_single_layer_closed_form(error)
      !! Single layer with linear drag: `visc_rem_u(1) = h_u(1)/(h_u(1) + dt·Ray)` (MOM6's
      !! un-normalized form). Roundabout rows are pre-normalized by h, so `lambda_bot` is the
      !! rate `Ray/h` and the same value is `visc_rem = 1/(1 + dt·lambda_bot)`. NZ=1 has no
      !! interior coupling (a = c = 0), so this is exact, not an approximation.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(barotropic_workstate_t) :: bt
      integer, parameter :: NZ = 1
      real(wp), parameter :: DT = 1800.0_wp, R_BOT = 2.5e-4_wp, H1 = 37.0_wp
      real(wp), allocatable :: lam_u(:, :), lam_v(:, :)
      real(wp) :: expect, max_dev
      integer :: nu_face, nv_uface, nx_vface, nv_face, ig, jg
      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call vd%init(grid, nz_ml=NZ)
         call bt%init(grid, nz_ml=NZ)
         vd%K_v_momentum = 0.3_wp   ! irrelevant at NZ=1: no interior interface
         vd%implicit_drag = .true.
         nu_face = size(ms%u_face_x_layer, 1)
         nv_uface = size(ms%u_face_x_layer, 2)
         nx_vface = size(ms%v_face_y_layer, 1)
         nv_face = size(ms%v_face_y_layer, 2)
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost
         allocate (lam_u(nu_face, nv_uface), source=R_BOT)
         allocate (lam_v(nx_vface, nv_face), source=R_BOT)

         ms%h_layer(:, :, 1) = H1
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp

         call map_in(ms, vd)
         call vdiff_apply_momentum(grid, vd, ms, DT, &
                                   lambda_bot_u=lam_u, lambda_bot_v=lam_v, rho0=RHO0, &
                                   visc_rem_u=bt%visc_rem_u, visc_rem_v=bt%visc_rem_v)
         call map_out(ms, vd)

         expect = 1.0_wp/(1.0_wp + DT*R_BOT)   ! == H1/(H1 + R_BOT*H1*DT), h-cancelled
         max_dev = max(abs(bt%visc_rem_u(ig, jg, 1) - expect), &
                       abs(bt%visc_rem_v(ig, jg, 1) - expect))
         call check(error, max_dev < 1.0e-13_wp, &
                    "single-layer linear-drag closed form visc_rem = 1/(1+r*dt) violated")
      end block checks
      if (allocated(lam_u)) deallocate (lam_u, lam_v)
      call bt%destroy(); call vd%destroy(); call ms%destroy()
   end subroutine test_pr1_single_layer_closed_form

   subroutine test_pr1_two_layer_bbl_glue_closed_form(error)
      !! Two-layer BBL-glued case against the closed-form tridiagonal. `bbl_glue` requires
      !! `hvel_mom6` (`validate_config` in `rdb_config_validate.F90`). Uniform columns
      !! (`h_delta = 0`) collapse the hvel/upwind blend to the arithmetic mean and make
      !! `zint(k)` an exact height above bed. With `kv_bbl_bg = 0` and `K_v_momentum = 0`
      !! the only coupling is the BBL-glue piston. The closed form is computed independently
      !! (Cramer's rule, not the production Thomas sweep) and compared against the kernel.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(barotropic_workstate_t) :: bt
      integer, parameter :: NZ = 2
      real(wp), parameter :: DT = 1000.0_wp
      real(wp), parameter :: H1 = 8.0_wp, H2 = 15.0_wp       ! bed, surface
      real(wp), parameter :: HBBL_VISC = 5.0_wp, BBL_PISTON = 2.0e-4_wp
      real(wp), parameter :: EPS_HVEL = 1.0e-30_wp           ! mirrors the kernel's own guard
      real(wp) :: i_hbbl, zint1, botfn_int, kv_bbl, bbl_thick
      real(wp) :: dz_raw, dz_corr, nu_eff, alpha, beta, bed_drag
      real(wp) :: b1, c1, a2, b2, det, gamma1_ref, gamma2_ref
      real(wp) :: max_dev
      integer :: ig, jg
      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call vd%init(grid, nz_ml=NZ)
         call bt%init(grid, nz_ml=NZ)
         vd%K_v_momentum = 0.0_wp
         vd%implicit_drag = .false.      ! the BBL piston is the only sink
         vd%hvel_mom6 = .true.           ! mandatory for bbl_glue
         vd%hvel_harmonic = .false.      ! the "arithmetic + upwind blend" branch
         vd%bbl_glue = .true.
         vd%bbl_per_face = .false.       ! constant piston: kv_bbl = bbl_piston*hbbl_visc
         vd%hbbl_visc = HBBL_VISC
         vd%bbl_piston = BBL_PISTON
         vd%kv_bbl_bg = 0.0_wp
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost

         ! UNIFORM column (same h on both sides of every face): kills the
         ! hvel upwind blend (h_delta = 0 identically) so hvel(k) = h(k)
         ! exactly and zint(k) is the plain cumulative height above bed.
         ms%h_layer(:, :, 1) = H1
         ms%h_layer(:, :, 2) = H2
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp

         call map_in(ms, vd)
         call vdiff_apply_momentum(grid, vd, ms, DT, &
                                   visc_rem_u=bt%visc_rem_u, visc_rem_v=bt%visc_rem_v)
         call map_out(ms, vd)

         ! ---- Independent closed-form re-derivation (Cramer's rule) ----
         kv_bbl = BBL_PISTON*HBBL_VISC
         bbl_thick = HBBL_VISC
         i_hbbl = 1.0_wp/(bbl_thick + EPS_HVEL)
         zint1 = H1*i_hbbl                              ! cumulative height above bed at k=1
         botfn_int = 1.0_wp/(1.0_wp + 0.09_wp*zint1**6)
         nu_eff = max(0.0_wp, kv_bbl*botfn_int)          ! kv_bbl_bg = 0
         dz_raw = 0.5_wp*(H1 + H2)                       ! hvel_mom6 face thickness
         dz_corr = dz_raw
         if (dz_raw > bbl_thick) dz_corr = (1.0_wp - botfn_int)*dz_raw + botfn_int*bbl_thick
         alpha = DT*nu_eff/(H1*dz_corr)                  ! bed row (k=1), own h = H1
         beta = DT*nu_eff/(H2*dz_corr)                   ! surface row (k=2), own h = H2
         bed_drag = DT*kv_bbl/(H1*(min(0.5_wp*H1, bbl_thick) + EPS_HVEL))

         b1 = 1.0_wp + alpha + bed_drag
         c1 = -alpha
         a2 = -beta
         b2 = 1.0_wp + beta
         det = b1*b2 - c1*a2
         gamma1_ref = (b2 - c1)/det
         gamma2_ref = (b1 - a2)/det

         max_dev = max(abs(bt%visc_rem_u(ig, jg, 1) - gamma1_ref), &
                       abs(bt%visc_rem_u(ig, jg, 2) - gamma2_ref), &
                       abs(bt%visc_rem_v(ig, jg, 1) - gamma1_ref), &
                       abs(bt%visc_rem_v(ig, jg, 2) - gamma2_ref))
         call check(error, max_dev < 1.0e-10_wp, &
                    "two-layer BBL-glue visc_rem deviates from the independent 2x2 "// &
                    "closed-form (Cramer's rule) solve")
      end block checks
      call bt%destroy(); call vd%destroy(); call ms%destroy()
   end subroutine test_pr1_two_layer_bbl_glue_closed_form

   subroutine test_pr1_predictor_dt_remnant(error)
      !! Call-point test: `vmix_apply_in_stage` must build the visc_rem remnant from the outer
      !! step's `dt_remnant` (MOM6's default `VISC_REM_TIMESTEP_BUG = .false.`), not from the
      !! predictor's `dt_vel = pc_be*dt`. The historical fused call (no `dt_remnant`) used
      !! `dt_vel`, which is wrong whenever `dt_vel /= dt`. Three runs on identical input:
      !! (a) split call with `dt_remnant = DT_FULL` must equal (b) a standalone
      !! `vdiff_apply_momentum(..., remnant_only=.true.)` at `DT_FULL` to machine precision
      !! (the remnant depends only on dt, h, kv, drag); (c) the fused path must differ from
      !! both, proving the fix changes the answer. The chain is opt-in, so no default changes.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms_split, ms_ref, ms_fused
      type(ocean_vdiff_t) :: vd_split, vd_ref, vd_fused
      type(ocean_vmix_t) :: vmix_split, vmix_fused
      type(ocean_surface_stress_t) :: ss_split, ss_fused
      type(ocean_bottom_drag_t) :: bd_split, bd_fused
      type(ocean_dyn_t) :: dyn_split, dyn_fused
      type(barotropic_workstate_t) :: bt_split, bt_ref, bt_fused
      integer, parameter :: NZ = 5
      real(wp), parameter :: DT_FULL = 1200.0_wp, PC_BE = 0.6_wp
      real(wp), parameter :: DT_VEL = PC_BE*DT_FULL    ! mimics the pred_corr predictor
      real(wp), parameter :: NU = 4.0e-2_wp, R_BOT = 6.0e-4_wp
      real(wp) :: max_dev_split_vs_ref, min_dev_fused_vs_split
      integer :: k, ig, jg
      checks: block
         call make_grid(grid, 4, 4)
         ms_split%nz_ml = NZ; ms_ref%nz_ml = NZ; ms_fused%nz_ml = NZ
         call ms_split%init(grid); call ms_ref%init(grid); call ms_fused%init(grid)
         call vd_split%init(grid, nz_ml=NZ); call vd_ref%init(grid, nz_ml=NZ)
         call vd_fused%init(grid, nz_ml=NZ)
         call vmix_split%init(grid, nz_ml=NZ); call vmix_fused%init(grid, nz_ml=NZ)
         call ss_split%init(grid, nz_ml=NZ); call ss_fused%init(grid, nz_ml=NZ)
         call bd_split%init(grid, nz_ml=NZ); call bd_fused%init(grid, nz_ml=NZ)
         call dyn_split%init(grid, nz_ml=NZ); call dyn_fused%init(grid, nz_ml=NZ)
         call bt_split%init(grid, nz_ml=NZ); call bt_ref%init(grid, nz_ml=NZ)
         call bt_fused%init(grid, nz_ml=NZ)
         ig = 1 + grid%nghost
         jg = 1 + grid%nghost

         vmix_split%use_closure = .false.; vmix_fused%use_closure = .false.
         dyn_split%enable_thermodynamics = .false.; dyn_fused%enable_thermodynamics = .false.
         vd_split%K_v_momentum = NU; vd_ref%K_v_momentum = NU; vd_fused%K_v_momentum = NU
         vd_split%implicit_drag = .true.; vd_ref%implicit_drag = .true.
         vd_fused%implicit_drag = .true.
         bd_split%lambda_bot_u = R_BOT; bd_split%lambda_bot_v = R_BOT
         bd_fused%lambda_bot_u = R_BOT; bd_fused%lambda_bot_v = R_BOT
         call ss_split%set_wind_stress_const(0.0_wp, 0.0_wp)
         call ss_fused%set_wind_stress_const(0.0_wp, 0.0_wp)
         ! D1 follow-up: the PRODUCER gate is decoupled from the retired
         ! weighted-fold flag (`bt_correction_visc_rem`) — `do_remnant`
         ! in `vmix_apply_in_stage` now reads `bt_visc_rem_producer`.
         ! Set both here: `bt_correction_visc_rem` is kept so this test
         ! also still exercises the (unretired, kernel-level) weighted
         ! dispatch if `apply_bt_correction` were called on these states.
         bt_split%bt_correction_visc_rem = .true.
         bt_fused%bt_correction_visc_rem = .true.
         bt_split%bt_visc_rem_producer = .true.
         bt_fused%bt_visc_rem_producer = .true.

         do k = 1, NZ
            ms_split%h_layer(:, :, k) = real(k, wp)*11.0_wp
            ms_ref%h_layer(:, :, k) = real(k, wp)*11.0_wp
            ms_fused%h_layer(:, :, k) = real(k, wp)*11.0_wp
            ms_split%u_face_x_layer(:, :, k) = 0.1_wp*real(k, wp)
            ms_fused%u_face_x_layer(:, :, k) = 0.1_wp*real(k, wp)
         end do

         !$omp target enter data map(to: ms_split, ms_ref, ms_fused)
         call ms_split%enter_data(); call ms_ref%enter_data(); call ms_fused%enter_data()
         !$omp target enter data map(to: vd_split, vd_ref, vd_fused, vmix_split, vmix_fused)
         !$omp target enter data map(to: ss_split, ss_fused, bd_split, bd_fused, dyn_split, dyn_fused)
         call vd_split%enter_data(); call vd_ref%enter_data(); call vd_fused%enter_data()
         call vmix_split%enter_data(); call vmix_fused%enter_data()
         call ss_split%enter_data(); call ss_fused%enter_data()
         call bd_split%enter_data(); call bd_fused%enter_data()
         call dyn_split%enter_data(); call dyn_fused%enter_data()

         ! (b) reference: standalone remnant-only call at DT_FULL on the
         ! untouched state — no dependence on vmix_apply_in_stage at all.
         call vdiff_apply_momentum(grid, vd_ref, ms_ref, DT_FULL, &
                                   lambda_bot_u=bd_split%lambda_bot_u, &
                                   lambda_bot_v=bd_split%lambda_bot_v, rho0=ss_split%rho0, &
                                   visc_rem_u=bt_ref%visc_rem_u, visc_rem_v=bt_ref%visc_rem_v, &
                                   remnant_only=.true.)

         ! (a) split: the FIXED predictor call point.
         call vmix_apply_in_stage(grid, dyn_split, vmix_split, vd_split, ss_split, bd_split, &
                                  ms_split, DT_VEL, 1, bt_work=bt_split, &
                                  dt_remnant=DT_FULL)

         ! (c) fused: the historical (buggy-at-the-predictor) path.
         call vmix_apply_in_stage(grid, dyn_fused, vmix_fused, vd_fused, ss_fused, bd_fused, &
                                  ms_fused, DT_VEL, 1, bt_work=bt_fused)

         call ms_split%exit_data(); call ms_ref%exit_data(); call ms_fused%exit_data()
         !$omp target exit data map(delete: ms_split, ms_ref, ms_fused)
         call vd_split%exit_data(); call vd_ref%exit_data(); call vd_fused%exit_data()
         call vmix_split%exit_data(); call vmix_fused%exit_data()
         call ss_split%exit_data(); call ss_fused%exit_data()
         call bd_split%exit_data(); call bd_fused%exit_data()
         call dyn_split%exit_data(); call dyn_fused%exit_data()
         !$omp target exit data map(delete: vd_split, vd_ref, vd_fused, vmix_split, vmix_fused)
         !$omp target exit data map(delete: ss_split, ss_fused, bd_split, bd_fused, dyn_split, dyn_fused)

         max_dev_split_vs_ref = max(maxval(abs(bt_split%visc_rem_u - bt_ref%visc_rem_u)), &
                                    maxval(abs(bt_split%visc_rem_v - bt_ref%visc_rem_v)))
         call check(error, max_dev_split_vs_ref < 1.0e-13_wp, &
                    "predictor dt_remnant path must equal a standalone remnant-only call "// &
                    "at the full outer dt")
         if (allocated(error)) exit checks

         min_dev_fused_vs_split = max(maxval(abs(bt_fused%visc_rem_u - bt_split%visc_rem_u)), &
                                      maxval(abs(bt_fused%visc_rem_v - bt_split%visc_rem_v)))
         call check(error, min_dev_fused_vs_split > 1.0e-6_wp, &
                    "the historical fused (dt_vel-based) path should DIFFER from the fixed "// &
                    "dt_remnant path -- otherwise the VISC_REM_TIMESTEP_BUG fix changed nothing")
      end block checks
      call bt_split%destroy(); call bt_ref%destroy(); call bt_fused%destroy()
      call dyn_split%destroy(); call dyn_fused%destroy()
      call bd_split%destroy(); call bd_fused%destroy()
      call ss_split%destroy(); call ss_fused%destroy()
      call vmix_split%destroy(); call vmix_fused%destroy()
      call vd_split%destroy(); call vd_ref%destroy(); call vd_fused%destroy()
      call ms_split%destroy(); call ms_ref%destroy(); call ms_fused%destroy()
   end subroutine test_pr1_predictor_dt_remnant

end module test_ocean_visc_rem
