!! Centre-cell ALE remap orchestrator tests.
!!
!! Layer 3a coverage:
!!   - `ocean_apply_ale_remap_centres` is a no-op when coord_type ==
!!     VCOORD_EULERIAN_Z (h_layer, bt_eta, tracers all unchanged).
!!   - Under VCOORD_SIGMA with non-zero eta, h_layer absorbs the
!!     redistribution exactly and bt_eta is re-derived correctly.
!!   - Per-column tracer mass conservation holds across SIGMA + ZSTAR_FULL
!!     remaps via the PLM column kernel.
!!   - Empty (vanishing) layers keep their stale c and carry no content
!!     under VCOORD_ZSTAR_FULL (no 1/h division on the concentration).
!!   - `ocean_remap_tracer_column` (column entry point) gives the
!!     same answer as a pre-computed analytic reference for a known
!!     remap.
module test_ocean_remap
   use rdb_constants, only: wp, REMAP_PLM, REMAP_PPM, REMAP_PQM, REMAP_PCM, REMAP_PPM_H4, H_VANISHED
   use rdb_remap_column, only: remap_column, remap_close_column
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_remap, only: ocean_apply_ale_remap_centres, &
                              ocean_apply_ale_remap_faces, &
                              ocean_apply_ale_remap_step, &
                              ocean_remap_scan_preconditions, &
                              OCEAN_REMAP_PRECOND_RTOL, &
                              ocean_remap_tracer_column
   use rdb_ocean_vcoord, only: ocean_vcoord_t, VCOORD_EULERIAN_Z
   use rdb_constants, only: VCOORD_SIGMA, VCOORD_ZSTAR_FULL
   use rdb_ocean_budgets, only: ocean_budgets_t, BUDGET_MASS, &
                                BUDGET_HEAT_TOTAL, BUDGET_SALT_TOTAL
   use testdrive, only: error_type, check, new_unittest, unittest_type
   implicit none
   private

   public :: collect_ocean_remap_tests

contains

   subroutine collect_ocean_remap_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("eulerian_z_is_noop", test_eulerian_noop), &
                  new_unittest("sigma_redistributes_h_to_target", test_sigma_h), &
                  new_unittest("sigma_tracer_conservation", test_sigma_tracer_conservation), &
                  new_unittest("sigma_bt_eta_recomputed", test_sigma_bt_eta), &
                  new_unittest("zstar_full_tracer_conservation", test_zstar_full_tracer_conservation), &
                  new_unittest("uniform_tracer_stays_uniform", test_uniform_stays_uniform), &
                  new_unittest("column_helper_matches_analytic", test_column_helper_analytic), &
                  new_unittest("column_helper_deep_column", test_column_helper_deep), &
                  new_unittest("faces_uniform_velocity_preserved", test_faces_uniform_u), &
                  new_unittest("faces_momentum_conserved_per_face", test_faces_momentum), &
                  new_unittest("step_remaps_centres_and_faces", test_step_full), &
                  new_unittest("ale_remap_budget_contributors_telescope", &
                               test_ale_remap_budget_contributors), &
                  new_unittest("precondition_scan_finds_the_bad_columns", &
                               test_precondition_scan), &
                  new_unittest("driver_closes_target_total_heat_exact", &
                               test_driver_closes_target_total), &
                  new_unittest("step_worker_count_invariance", test_step_nwork_invariance), &
                  new_unittest("step_deep_column", test_step_deep_column), &
                  new_unittest("faces_every_method_matches_column", test_faces_every_method), &
                  new_unittest("closed_faces_all_live_same_as_open", test_closed_faces_all_live), &
                  new_unittest("closed_faces_keep_shear", test_closed_faces_keep_shear), &
                  new_unittest("closed_faces_keep_uniform", test_closed_faces_keep_uniform), &
                  new_unittest("closed_faces_ke_rescale", test_closed_faces_ke_rescale), &
                  new_unittest("closed_faces_one_sided_in_time", test_closed_faces_one_sided_in_time) &
                  ]
   end subroutine collect_ocean_remap_tests

   subroutine setup_state(grid, ms, nx, ny, nz, h_per_layer, salinity_ref)
      type(hgrid_t), intent(inout) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_per_layer, salinity_ref
      integer :: i, j, k
      call grid%init(nx, ny, 1, 1.0_wp, 1.0_wp)
      ms%nz_ml = nz
      call ms%init(grid)
      do k = 1, nz
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               ms%h_layer(i, j, k) = h_per_layer
               ms%tracers(ms%idx_salinity)%c(i, j, k) = salinity_ref
            end do
         end do
      end do
   end subroutine setup_state

   subroutine test_eulerian_noop(error)
      !! coord_type == VCOORD_EULERIAN_Z → orchestrator should return
      !! immediately leaving h_layer, bt_eta, and tracers untouched.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 3, NY = 3, NZ = 4
      real(wp), parameter :: H0 = 50.0_wp, S0 = 35.0_wp
      real(wp), allocatable :: h_before(:, :, :), hS_before(:, :, :)
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      real(wp) :: max_dh, max_dS
      integer :: nx_tot, ny_tot
      checks: block

         call setup_state(grid, ms, NX, NY, NZ, H0, S0)
         call vc%init(grid, nz_ml=NZ)
         vc%coord_type = VCOORD_EULERIAN_Z
         nx_tot = grid%nx_total
         ny_tot = grid%ny_total
         allocate (h_before, source=ms%h_layer)
         allocate (hS_before, source=ms%tracers(ms%idx_salinity)%c)
         allocate (bt_eta(nx_tot, ny_tot), source=2.5_wp)        ! non-zero
         allocate (bt_H_ref(nx_tot, ny_tot), source=real(NZ, wp)*H0)

         call ocean_apply_ale_remap_centres(grid, vc, ms, bt_eta, bt_H_ref)

         max_dh = maxval(abs(ms%h_layer - h_before))
         max_dS = maxval(abs(ms%tracers(ms%idx_salinity)%c - hS_before))
         call check(error, max_dh == 0.0_wp, "EULERIAN_Z: h_layer should be untouched")
         if (allocated(error)) exit checks
         call check(error, max_dS == 0.0_wp, "EULERIAN_Z: tracer c should be untouched")
         if (allocated(error)) exit checks
         call check(error, all(bt_eta == 2.5_wp), "EULERIAN_Z: bt_eta should be untouched")

      end block checks
      deallocate (h_before, hS_before, bt_eta, bt_H_ref)
      call vc%destroy()
      call ms%destroy()
   end subroutine test_eulerian_noop

   subroutine test_sigma_h(error)
      !! VCOORD_SIGMA: an initially NON-uniform per-layer thickness
      !! should be redistributed uniformly across the column under
      !! the SIGMA remap.  The orchestrator preserves the column
      !! total (sum_k h_layer) — that's the conservation invariant.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 3, NY = 3, NZ = 4
      real(wp), parameter :: H_TOTAL = 400.0_wp, S0 = 35.0_wp
      real(wp) :: layer_pattern(NZ)
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      real(wp) :: expected, max_err
      integer :: nx_tot, ny_tot, i, j, k

      call setup_state(grid, ms, NX, NY, NZ, H_TOTAL/real(NZ, wp), S0)
      call vc%init(grid, nz_ml=NZ)
      vc%coord_type = VCOORD_SIGMA
      nx_tot = grid%nx_total
      ny_tot = grid%ny_total

      ! Stamp a non-uniform per-layer thickness summing to H_TOTAL.
      layer_pattern = [90.0_wp, 95.0_wp, 105.0_wp, 110.0_wp]
      do k = 1, NZ
         do j = 1, ny_tot
            do i = 1, nx_tot
               ms%h_layer(i, j, k) = layer_pattern(k)
               ms%tracers(ms%idx_salinity)%c(i, j, k) = S0
            end do
         end do
      end do

      ! bt_eta consistent with the column total: sum=400, H_ref=400, eta=0.
      allocate (bt_eta(nx_tot, ny_tot), source=0.0_wp)
      allocate (bt_H_ref(nx_tot, ny_tot), source=H_TOTAL)

      call ocean_apply_ale_remap_centres(grid, vc, ms, bt_eta, bt_H_ref)

      ! After remap: h_layer(k) = H_TOTAL/NZ = 100 m per layer (uniform).
      expected = H_TOTAL/real(NZ, wp)
      max_err = 0.0_wp
      do k = 1, NZ
         do j = 1, ny_tot
            do i = 1, nx_tot
               max_err = max(max_err, abs(ms%h_layer(i, j, k) - expected))
            end do
         end do
      end do
      call check(error, max_err < 1.0e-10_wp, &
                 "SIGMA orchestrator should redistribute non-uniform h to uniform target")

      deallocate (bt_eta, bt_H_ref)
      call vc%destroy()
      call ms%destroy()
   end subroutine test_sigma_h

   subroutine test_sigma_tracer_conservation(error)
      !! Per-column ∫(h·S) should be preserved across the SIGMA remap.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 4, NY = 4, NZ = 5
      real(wp), parameter :: H0 = 80.0_wp, S0 = 34.5_wp, ETA0 = 7.0_wp
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      real(wp) :: col_total_before, col_total_after, max_drift
      real(wp), allocatable :: cache(:, :)
      integer :: nx_tot, ny_tot, i, j, k

      call setup_state(grid, ms, NX, NY, NZ, H0, S0)
      call vc%init(grid, nz_ml=NZ)
      vc%coord_type = VCOORD_SIGMA
      nx_tot = grid%nx_total
      ny_tot = grid%ny_total
      allocate (bt_eta(nx_tot, ny_tot), source=ETA0)
      allocate (bt_H_ref(nx_tot, ny_tot), source=real(NZ, wp)*H0)

      allocate (cache(size(ms%h_layer, 1), size(ms%h_layer, 2)))
      ! Stamp a spatially varying tracer pattern (gradient with k).
      do k = 1, NZ
         do j = 1, ny_tot
            do i = 1, nx_tot
               ms%tracers(ms%idx_salinity)%c(i, j, k) = &
                  (S0 + 0.5_wp*real(k - 1, wp))
            end do
         end do
      end do

      max_drift = 0.0_wp
      do j = 1, ny_tot
         do i = 1, nx_tot
            col_total_before = 0.0_wp
            do k = 1, NZ
               col_total_before = col_total_before + ms%h_layer(i, j, k)*ms%tracers(ms%idx_salinity)%c(i, j, k)
            end do
            ! Single-column conservation will be checked AFTER remap; stash for now.
            cache(i, j) = col_total_before
         end do
      end do

      call ocean_apply_ale_remap_centres(grid, vc, ms, bt_eta, bt_H_ref)

      do j = 1, ny_tot
         do i = 1, nx_tot
            col_total_after = 0.0_wp
            do k = 1, NZ
               col_total_after = col_total_after + ms%h_layer(i, j, k)*ms%tracers(ms%idx_salinity)%c(i, j, k)
            end do
            col_total_before = cache(i, j)
            max_drift = max(max_drift, abs(col_total_after - col_total_before))
         end do
      end do
      call check(error, max_drift < 1.0e-9_wp, &
                 "SIGMA remap: per-column tracer integral must be conserved")

      deallocate (bt_eta, bt_H_ref)
      call vc%destroy()
      call ms%destroy()
   end subroutine test_sigma_tracer_conservation

   subroutine test_sigma_bt_eta(error)
      !! After the orchestrator, bt_eta should equal sum_k(h_layer) - bt_H_ref.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 3, NY = 3, NZ = 4
      real(wp), parameter :: H0 = 100.0_wp, S0 = 35.0_wp, ETA0 = 4.2_wp
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      real(wp) :: max_err, col_sum, expected
      integer :: nx_tot, ny_tot, i, j, k

      call setup_state(grid, ms, NX, NY, NZ, H0, S0)
      call vc%init(grid, nz_ml=NZ)
      vc%coord_type = VCOORD_SIGMA
      nx_tot = grid%nx_total
      ny_tot = grid%ny_total
      allocate (bt_eta(nx_tot, ny_tot), source=ETA0)
      allocate (bt_H_ref(nx_tot, ny_tot), source=real(NZ, wp)*H0)

      call ocean_apply_ale_remap_centres(grid, vc, ms, bt_eta, bt_H_ref)

      max_err = 0.0_wp
      do j = 1, ny_tot
         do i = 1, nx_tot
            col_sum = 0.0_wp
            do k = 1, NZ
               col_sum = col_sum + ms%h_layer(i, j, k)
            end do
            expected = col_sum - bt_H_ref(i, j)
            max_err = max(max_err, abs(bt_eta(i, j) - expected))
         end do
      end do
      call check(error, max_err < 1.0e-10_wp, &
                 "bt_eta should match sum(h_layer) - bt_H_ref after remap")

      deallocate (bt_eta, bt_H_ref)
      call vc%destroy()
      call ms%destroy()
   end subroutine test_sigma_bt_eta

   subroutine test_zstar_full_tracer_conservation(error)
      !! Per-column tracer mass conservation under VCOORD_ZSTAR_FULL
      !! with positive η (subsurface untouched, surface grows).  This
      !! is the easy-mode case for ZSTAR_FULL — the hard case (eta<0
      !! with bed-vanishing) needs the floor guard not to clobber
      !! tracer mass, which is the next test below.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 3, NY = 3, NZ = 4
      real(wp), parameter :: H_BED = 400.0_wp, S0 = 35.0_wp, ETA0 = 5.0_wp
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :), h_bed_2d(:, :)
      real(wp) :: col_before, col_after, max_drift
      real(wp), allocatable :: cache(:, :)
      integer :: nx_tot, ny_tot, i, j, k

      call setup_state(grid, ms, NX, NY, NZ, H_BED/real(NZ, wp), S0)
      call vc%init(grid, nz_ml=NZ)
      vc%coord_type = VCOORD_ZSTAR_FULL
      vc%zstar_h_surf_target = 20.0_wp
      vc%zstar_n_surf = 2
      nx_tot = grid%nx_total
      ny_tot = grid%ny_total

      allocate (h_bed_2d(nx_tot, ny_tot), source=H_BED)
      call vc%build_zref_full(h_bed_2d)

      allocate (bt_eta(nx_tot, ny_tot), source=ETA0)
      allocate (bt_H_ref(nx_tot, ny_tot), source=H_BED)

      allocate (cache(nx_tot, ny_tot))
      ! Per-column salt CONTENT (sum h*S) snapshot.
      do j = 1, ny_tot
         do i = 1, nx_tot
            col_before = 0.0_wp
            do k = 1, NZ
               col_before = col_before + ms%h_layer(i, j, k)*ms%tracers(ms%idx_salinity)%c(i, j, k)
            end do
            cache(i, j) = col_before
         end do
      end do

      call ocean_apply_ale_remap_centres(grid, vc, ms, bt_eta, bt_H_ref)

      max_drift = 0.0_wp
      do j = 1, ny_tot
         do i = 1, nx_tot
            col_after = 0.0_wp
            do k = 1, NZ
               col_after = col_after + ms%h_layer(i, j, k)*ms%tracers(ms%idx_salinity)%c(i, j, k)
            end do
            col_before = cache(i, j)
            max_drift = max(max_drift, abs(col_after - col_before))
         end do
      end do
      call check(error, max_drift < 1.0e-8_wp, &
                 "ZSTAR_FULL +eta: per-column salt integral must be conserved")

      deallocate (bt_eta, bt_H_ref, h_bed_2d)
      call vc%destroy()
      call ms%destroy()
   end subroutine test_zstar_full_tracer_conservation

   subroutine test_uniform_stays_uniform(error)
      !! A uniform concentration (constant S = S0 over the whole
      !! column) should remain uniform across any
      !! conservative remap.  Tests that the concentration-form
      !! remap preserves uniformity to round-off.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 3, NY = 3, NZ = 5
      real(wp), parameter :: H0 = 60.0_wp, S0 = 35.0_wp, ETA0 = 4.0_wp
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      real(wp) :: max_dev_from_S0, c
      integer :: nx_tot, ny_tot, i, j, k

      call setup_state(grid, ms, NX, NY, NZ, H0, S0)
      call vc%init(grid, nz_ml=NZ)
      vc%coord_type = VCOORD_SIGMA
      nx_tot = grid%nx_total
      ny_tot = grid%ny_total
      allocate (bt_eta(nx_tot, ny_tot), source=ETA0)
      allocate (bt_H_ref(nx_tot, ny_tot), source=real(NZ, wp)*H0)

      call ocean_apply_ale_remap_centres(grid, vc, ms, bt_eta, bt_H_ref)

      max_dev_from_S0 = 0.0_wp
      do k = 1, NZ
         do j = 1, ny_tot
            do i = 1, nx_tot
               c = ms%tracers(ms%idx_salinity)%c(i, j, k)
               max_dev_from_S0 = max(max_dev_from_S0, abs(c - S0))
            end do
         end do
      end do
      call check(error, max_dev_from_S0 < 1.0e-10_wp, &
                 "uniform concentration should stay uniform across remap")

      deallocate (bt_eta, bt_H_ref)
      call vc%destroy()
      call ms%destroy()
   end subroutine test_uniform_stays_uniform

   subroutine test_column_helper_analytic(error)
      !! `ocean_remap_tracer_column` against an analytic reference:
      !! uniform old grid (10 m each), new grid shifted so surface
      !! layer gets +5 m of mass from the next layer.  Pre-fill old
      !! concentration with linear-in-k pattern; check post-remap mass is
      !! conserved AND surface concentration moved toward subsurface.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 4
      real(wp), parameter :: H_LAYER = 10.0_wp
      real(wp) :: h_old(NZ), h_new(NZ), c_in(NZ), c(NZ)
      real(wp) :: total_old, total_new, k_top
      integer :: k

      ! Old grid: 10/10/10/10 = 40 m total.
      ! New grid: 5/10/10/15 = 40 m total (surface absorbed 5 m).
      ! Old concentration 1, 2, 3, 4 (ROMS-ordered; content 10, 20, 30, 40).
      h_old = H_LAYER
      h_new = [5.0_wp, 10.0_wp, 10.0_wp, 15.0_wp]   ! k=1 bed, k=NZ surface
      c_in = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
      c = c_in

      call ocean_remap_tracer_column(NZ, h_old, h_new, c, REMAP_PLM)

      total_old = sum(h_old*c_in)
      total_new = sum(h_new*c)
      call check(error, abs(total_new - total_old) < 1.0e-10_wp, &
                 "column helper: total tracer mass should be conserved")
      if (allocated(error)) return

      ! Surface concentration after the remap should drop (it absorbed
      ! some of layer 3's lower-concentration mass).  Pre-remap surface
      ! concentration was 4.0; new must be < 4.0.
      k_top = c(NZ)
      call check(error, k_top < 4.0_wp, &
                 "column helper: expanded surface should pull in less-concentrated mass")
   end subroutine test_column_helper_analytic

   subroutine test_column_helper_deep(error)
      !! 300 layers (no compile-time bound on nz), three bed fillers: the
      !! single-column helper conserves the column content and keeps every
      !! live target inside the source range.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 300
      real(wp) :: h_old(NZ), h_new(NZ), c_in(NZ), c(NZ)
      real(wp) :: total_old, total_new
      integer :: k

      do k = 1, NZ
         h_old(k) = 2.0_wp + real(mod(5*k, 7), wp)*0.5_wp
         c_in(k) = 3.0_wp + 0.01_wp*real(k, wp) + 0.2_wp*real(mod(k*k, 5), wp)
      end do
      h_old(1:3) = 1.0e-6_wp
      h_new = sum(h_old)/real(NZ, wp)
      h_new(NZ) = sum(h_old) - sum(h_new(1:NZ - 1))
      c = c_in
      call ocean_remap_tracer_column(NZ, h_old, h_new, c, REMAP_PPM)
      total_old = sum(h_old*c_in)
      total_new = sum(h_new*c)
      call check(error, abs(total_new - total_old) <= 1.0e-12_wp*abs(total_old), &
                 "deep column helper: total tracer content must be conserved")
      if (allocated(error)) return
      call check(error, minval(c) >= minval(c_in(4:NZ)) - 1.0e-12_wp .and. &
                 maxval(c) <= maxval(c_in(4:NZ)) + 1.0e-12_wp, &
                 "deep column helper: targets must stay inside the live source range")
   end subroutine test_column_helper_deep

   ! --------- Face-velocity remap (Layer 3b) ---------

   subroutine test_faces_uniform_u(error)
      !! A uniform velocity field (u = U0 everywhere) should remain
      !! uniform under ANY conservative face remap, because c = U0
      !! → U0 by construction.  Exercises both x-face and y-face
      !! kernels under a non-trivial old→new layer redistribution.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      integer, parameter :: NX = 4, NY = 4, NZ = 4
      real(wp), parameter :: U0 = 0.25_wp, V0 = -0.1_wp
      real(wp), allocatable :: h_old(:, :, :), h_new(:, :, :)
      real(wp), allocatable :: u_face_x(:, :, :), v_face_y(:, :, :)
      real(wp) :: max_du, max_dv
      integer :: nx_tot, ny_tot, i, j, k
      real(wp) :: layer_pattern_old(NZ), layer_pattern_new(NZ)
      type(ocean_vcoord_t) :: vc
      checks: block

         call grid%init(NX, NY, 1, 1.0_wp, 1.0_wp)
         call vc%init(grid, nz_ml=NZ)
         nx_tot = grid%nx_total
         ny_tot = grid%ny_total

         ! Non-trivial old → new redistribution: surface absorbs +5 m.
         layer_pattern_old = [10.0_wp, 10.0_wp, 10.0_wp, 10.0_wp]
         layer_pattern_new = [5.0_wp, 10.0_wp, 10.0_wp, 15.0_wp]
         allocate (h_old(nx_tot, ny_tot, NZ), h_new(nx_tot, ny_tot, NZ))
         do k = 1, NZ
            h_old(:, :, k) = layer_pattern_old(k)
            h_new(:, :, k) = layer_pattern_new(k)
         end do
         allocate (u_face_x(nx_tot + 1, ny_tot, NZ), source=U0)
         allocate (v_face_y(nx_tot, ny_tot + 1, NZ), source=V0)

         call ocean_apply_ale_remap_faces(grid, vc, h_old, h_new, u_face_x, v_face_y)

         max_du = maxval(abs(u_face_x - U0))
         max_dv = maxval(abs(v_face_y - V0))
         call check(error, max_du < 1.0e-10_wp, &
                    "uniform u: face remap should preserve uniform velocity")
         if (allocated(error)) exit checks
         call check(error, max_dv < 1.0e-10_wp, &
                    "uniform v: face remap should preserve uniform velocity")

      end block checks
      call vc%destroy()
      deallocate (h_old, h_new, u_face_x, v_face_y)
   end subroutine test_faces_uniform_u

   subroutine test_faces_momentum(error)
      !! Per-face momentum conservation: sum_k(h_face_old · u_old) ==
      !! sum_k(h_face_new · u_new) up to round-off.  Stamps a linear-
      !! in-k velocity pattern so the remap actually has to move
      !! momentum between layers.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      integer, parameter :: NX = 3, NY = 3, NZ = 4
      real(wp), allocatable :: h_old(:, :, :), h_new(:, :, :)
      real(wp), allocatable :: u_face_x(:, :, :), v_face_y(:, :, :)
      real(wp), allocatable :: u_before(:, :, :), v_before(:, :, :)
      real(wp) :: layer_pattern_old(NZ), layer_pattern_new(NZ)
      real(wp) :: mom_old, mom_new, h_face_old, h_face_new, max_drift
      integer :: nx_tot, ny_tot, II, JJ, j, i, k
      type(ocean_vcoord_t) :: vc
      checks: block

         call grid%init(NX, NY, 1, 1.0_wp, 1.0_wp)
         call vc%init(grid, nz_ml=NZ)
         nx_tot = grid%nx_total
         ny_tot = grid%ny_total

         layer_pattern_old = [10.0_wp, 10.0_wp, 10.0_wp, 10.0_wp]
         layer_pattern_new = [5.0_wp, 10.0_wp, 10.0_wp, 15.0_wp]
         allocate (h_old(nx_tot, ny_tot, NZ), h_new(nx_tot, ny_tot, NZ))
         do k = 1, NZ
            h_old(:, :, k) = layer_pattern_old(k)
            h_new(:, :, k) = layer_pattern_new(k)
         end do
         allocate (u_face_x(nx_tot + 1, ny_tot, NZ))
         allocate (v_face_y(nx_tot, ny_tot + 1, NZ))
         ! Linear-in-k u pattern: 0.05, 0.10, 0.15, 0.20 (ROMS-ordered).
         do k = 1, NZ
            u_face_x(:, :, k) = 0.05_wp*real(k, wp)
            v_face_y(:, :, k) = -0.03_wp*real(k, wp)
         end do
         allocate (u_before, source=u_face_x)
         allocate (v_before, source=v_face_y)

         call ocean_apply_ale_remap_faces(grid, vc, h_old, h_new, u_face_x, v_face_y)

         ! Per-face momentum conservation check.
         max_drift = 0.0_wp
         do II = 1, nx_tot + 1
            do j = 1, ny_tot
               mom_old = 0.0_wp
               mom_new = 0.0_wp
               do k = 1, NZ
                  if (II == 1) then
                     h_face_old = h_old(1, j, k)
                     h_face_new = h_new(1, j, k)
                  else if (II == nx_tot + 1) then
                     h_face_old = h_old(nx_tot, j, k)
                     h_face_new = h_new(nx_tot, j, k)
                  else
                     h_face_old = 0.5_wp*(h_old(II - 1, j, k) + h_old(II, j, k))
                     h_face_new = 0.5_wp*(h_new(II - 1, j, k) + h_new(II, j, k))
                  end if
                  mom_old = mom_old + h_face_old*u_before(II, j, k)
                  mom_new = mom_new + h_face_new*u_face_x(II, j, k)
               end do
               max_drift = max(max_drift, abs(mom_new - mom_old))
            end do
         end do
         call check(error, max_drift < 1.0e-10_wp, &
                    "x-face momentum sum_k(h·u) must be conserved per face")
         if (allocated(error)) exit checks

         max_drift = 0.0_wp
         do JJ = 1, ny_tot + 1
            do i = 1, nx_tot
               mom_old = 0.0_wp
               mom_new = 0.0_wp
               do k = 1, NZ
                  if (JJ == 1) then
                     h_face_old = h_old(i, 1, k)
                     h_face_new = h_new(i, 1, k)
                  else if (JJ == ny_tot + 1) then
                     h_face_old = h_old(i, ny_tot, k)
                     h_face_new = h_new(i, ny_tot, k)
                  else
                     h_face_old = 0.5_wp*(h_old(i, JJ - 1, k) + h_old(i, JJ, k))
                     h_face_new = 0.5_wp*(h_new(i, JJ - 1, k) + h_new(i, JJ, k))
                  end if
                  mom_old = mom_old + h_face_old*v_before(i, JJ, k)
                  mom_new = mom_new + h_face_new*v_face_y(i, JJ, k)
               end do
               max_drift = max(max_drift, abs(mom_new - mom_old))
            end do
         end do
         call check(error, max_drift < 1.0e-10_wp, &
                    "y-face momentum sum_k(h·v) must be conserved per face")

      end block checks
      call vc%destroy()
      deallocate (h_old, h_new, u_face_x, v_face_y, u_before, v_before)
   end subroutine test_faces_momentum

   subroutine test_step_full(error)
      !! `ocean_apply_ale_remap_step` end-to-end on a small state: under
      !! SIGMA the call should remap centres + faces + bt_eta in one
      !! shot.  Sanity checks:
      !!   1. h_layer ends at uniform target (column total preserved).
      !!   2. Per-column salt integral conserved.
      !!   3. Face velocity magnitude bounded by old/new spread (no NaN).
      !!   4. bt_eta consistent with sum(h) - bt_H_ref on exit.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 3, NY = 3, NZ = 4
      real(wp), parameter :: H_TOTAL = 400.0_wp, S0 = 35.0_wp
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      real(wp), allocatable :: hS_before(:, :, :)
      real(wp) :: col_before, col_after, max_drift, expected, max_eta_err
      real(wp) :: layer_pattern(NZ), col_sum
      integer :: nx_tot, ny_tot, i, j, k
      checks: block

         call setup_state(grid, ms, NX, NY, NZ, H_TOTAL/real(NZ, wp), S0)
         call vc%init(grid, nz_ml=NZ)
         vc%coord_type = VCOORD_SIGMA
         nx_tot = grid%nx_total
         ny_tot = grid%ny_total

         ! Non-uniform initial h_layer summing to 400.
         layer_pattern = [90.0_wp, 95.0_wp, 105.0_wp, 110.0_wp]
         do k = 1, NZ
            do j = 1, ny_tot
               do i = 1, nx_tot
                  ms%h_layer(i, j, k) = layer_pattern(k)
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = S0
                  ms%u_face_x_layer(:, j, k) = 0.1_wp + 0.02_wp*real(k, wp)
                  ms%v_face_y_layer(i, :, k) = -0.05_wp + 0.01_wp*real(k, wp)
               end do
            end do
         end do
         allocate (hS_before, source=ms%h_layer*ms%tracers(ms%idx_salinity)%c)   ! content h*S
         allocate (bt_eta(nx_tot, ny_tot), source=0.0_wp)
         allocate (bt_H_ref(nx_tot, ny_tot), source=H_TOTAL)

         call ocean_apply_ale_remap_step(grid, vc, ms, bt_eta, bt_H_ref)

         ! (1) Uniform target after SIGMA.
         expected = H_TOTAL/real(NZ, wp)
         max_drift = maxval(abs(ms%h_layer - expected))
         call check(error, max_drift < 1.0e-10_wp, &
                    "step: h_layer should equal uniform SIGMA target")
         if (allocated(error)) exit checks

         ! (2) Per-column salt integral conserved.
         max_drift = 0.0_wp
         do j = 1, ny_tot
            do i = 1, nx_tot
               col_before = 0.0_wp
               col_after = 0.0_wp
               do k = 1, NZ
                  col_before = col_before + hS_before(i, j, k)
                  col_after = col_after + ms%h_layer(i, j, k)*ms%tracers(ms%idx_salinity)%c(i, j, k)
               end do
               max_drift = max(max_drift, abs(col_after - col_before))
            end do
         end do
         call check(error, max_drift < 1.0e-9_wp, &
                    "step: per-column salt integral must be conserved")
         if (allocated(error)) exit checks

         ! (3) Face velocities finite + bounded by their original input
         ! range.  u_face_x was stamped at 0.12..0.18 (k=1..NZ), v_face_y
         ! at -0.04..-0.01.  PLM remap is conservative and (under monotone
         ! limiter) bounded by the input min/max per column.
         call check(error, all(ms%u_face_x_layer >= 0.12_wp - 1.0e-9_wp &
                               .and. ms%u_face_x_layer <= 0.18_wp + 1.0e-9_wp), &
                    "step: x-face velocities should stay in [0.12, 0.18]")
         if (allocated(error)) exit checks
         call check(error, all(ms%v_face_y_layer >= -0.04_wp - 1.0e-9_wp &
                               .and. ms%v_face_y_layer <= -0.01_wp + 1.0e-9_wp), &
                    "step: y-face velocities should stay in [-0.04, -0.01]")
         if (allocated(error)) exit checks

         ! (4) bt_eta = sum(h) - bt_H_ref.
         max_eta_err = 0.0_wp
         do j = 1, ny_tot
            do i = 1, nx_tot
               col_sum = 0.0_wp
               do k = 1, NZ
                  col_sum = col_sum + ms%h_layer(i, j, k)
               end do
               max_eta_err = max(max_eta_err, abs(bt_eta(i, j) - (col_sum - bt_H_ref(i, j))))
            end do
         end do
         call check(error, max_eta_err < 1.0e-10_wp, &
                    "step: bt_eta must match sum(h_layer) - bt_H_ref on exit")

      end block checks
      deallocate (bt_eta, bt_H_ref, hS_before)
      call vc%destroy()
      call ms%destroy()
   end subroutine test_step_full

   subroutine test_ale_remap_budget_contributors(error)
      !! Phase D v2 final kernel patch: ALE remap is the conservation
      !! leak detector.  Register mass + heat + salt contributors, run
      !! one SIGMA remap on a non-uniform `h_layer` with non-trivial
      !! T/S, drain, verify all three contributors integrate to ~0 to
      !! FP (the remap kernel is column-conservative).  Non-zero
      !! integral flags a real bug — exactly the gate Phase D v2 was
      !! introduced to provide.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t), target :: ms  ! target: the budget keeps a pointer to its arrays
      type(ocean_vcoord_t) :: vc
      type(ocean_budgets_t) :: budgets
      integer, parameter :: NX = 4, NY = 3, NZ = 4
      real(wp), parameter :: H_TOTAL = 400.0_wp, S0 = 35.0_wp, T0 = 12.0_wp
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      real(wp) :: layer_pattern(NZ)
      real(wp) :: total_h_before, total_T_before, total_S_before
      real(wp) :: rel_mass, rel_T, rel_S
      integer :: nx_tot, ny_tot, i, j, k, idx_mass, idx_heat, idx_salt
      checks: block

         call setup_state(grid, ms, NX, NY, NZ, H_TOTAL/real(NZ, wp), S0)
         call vc%init(grid, nz_ml=NZ)
         vc%coord_type = VCOORD_SIGMA
         call budgets%init(grid)
         call budgets%register_contributor("ale_remap_mass", BUDGET_MASS, &
                                           ms%mass_budget_remap, &
                                           device_resident=.true.)
         idx_mass = budgets%n_contributors
         call budgets%register_contributor("ale_remap_heat", BUDGET_HEAT_TOTAL, &
                                           ms%heat_budget_remap, &
                                           device_resident=.true.)
         idx_heat = budgets%n_contributors
         call budgets%register_contributor("ale_remap_salt", BUDGET_SALT_TOTAL, &
                                           ms%salt_budget_remap, &
                                           device_resident=.true.)
         idx_salt = budgets%n_contributors

         nx_tot = grid%nx_total
         ny_tot = grid%ny_total

         ! Non-uniform initial h_layer summing to H_TOTAL.
         layer_pattern = [90.0_wp, 95.0_wp, 105.0_wp, 110.0_wp]
         do k = 1, NZ
            do j = 1, ny_tot
               do i = 1, nx_tot
                  ms%h_layer(i, j, k) = layer_pattern(k)
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = &
                     (S0 + 0.5_wp*real(k - 1, wp))
                  ms%tracers(ms%idx_temperature)%c(i, j, k) = &
                     (T0 + 0.3_wp*real(k - 1, wp))
               end do
            end do
         end do
         allocate (bt_eta(nx_tot, ny_tot), source=0.0_wp)
         allocate (bt_H_ref(nx_tot, ny_tot), source=H_TOTAL)

         total_h_before = sum(ms%h_layer)*grid%dx*grid%dy
         total_T_before = sum(ms%h_layer*ms%tracers(ms%idx_temperature)%c)*grid%dx*grid%dy
         total_S_before = sum(ms%h_layer*ms%tracers(ms%idx_salinity)%c)*grid%dx*grid%dy

         call ocean_apply_ale_remap_step(grid, vc, ms, bt_eta, bt_H_ref)
         call budgets%drain_contributors()

         ! Conservation: each contributor's spatial integral telescopes
         ! to zero per column.
         rel_mass = abs(budgets%contributors(idx_mass)%total_integrated)/abs(total_h_before)
         rel_T = abs(budgets%contributors(idx_heat)%total_integrated)/abs(total_T_before)
         rel_S = abs(budgets%contributors(idx_salt)%total_integrated)/abs(total_S_before)
         call check(error, rel_mass < 1.0e-10_wp, &
                    "ale_remap mass contributor should telescope to FP")
         if (allocated(error)) exit checks
         call check(error, rel_T < 1.0e-10_wp, &
                    "ale_remap heat contributor should telescope to FP")
         if (allocated(error)) exit checks
         call check(error, rel_S < 1.0e-10_wp, &
                    "ale_remap salt contributor should telescope to FP")
         if (allocated(error)) exit checks

         ! Closure: LHS = RHS for each quantity (remap is the only
         ! thing touching h_layer + c here).
         call check(error, abs((sum(ms%h_layer)*grid%dx*grid%dy - total_h_before) - &
                               budgets%contributors(idx_mass)%total_integrated) &
                    < 1.0e-10_wp*abs(total_h_before), &
                    "mass LHS = RHS for ALE remap")
         if (allocated(error)) exit checks
         call check(error, abs((sum(ms%h_layer*ms%tracers(ms%idx_temperature)%c)*grid%dx*grid%dy &
                                - total_T_before) - &
                               budgets%contributors(idx_heat)%total_integrated) &
                    < 1.0e-10_wp*abs(total_T_before), &
                    "heat LHS = RHS for ALE remap")
         if (allocated(error)) exit checks
         call check(error, abs((sum(ms%h_layer*ms%tracers(ms%idx_salinity)%c)*grid%dx*grid%dy &
                                - total_S_before) - &
                               budgets%contributors(idx_salt)%total_integrated) &
                    < 1.0e-10_wp*abs(total_S_before), &
                    "salt LHS = RHS for ALE remap")
      end block checks
      deallocate (bt_eta, bt_H_ref)
      call budgets%destroy()
      call vc%destroy()
      call ms%destroy()
   end subroutine test_ale_remap_budget_contributors

   subroutine test_driver_closes_target_total(error)
      !! `driver_closes_target_total` for PLM, PPM and PQM (the column
      !! kernels share the overlap-sweep precondition, so each must see it).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: METHODS(3) = [REMAP_PLM, REMAP_PPM, REMAP_PQM]
      integer :: m
      do m = 1, size(METHODS)
         call closure_case(error, METHODS(m))
         if (allocated(error)) return
      end do
   end subroutine test_driver_closes_target_total

   subroutine closure_case(error, method)
      !! The driver must hand the overlap sweep a target whose column total equals
      !! the source total bit for bit. A short target deletes the source's top sliver
      !! and its content `delta*c_top` (a steady heat drift). A target built by
      !! another arithmetic route is off by round-off.
      !!
      !! Stratified sigma columns with a thin top layer carrying a large tracer value,
      !! source thicknesses nudged off the exact sigma sum by a few ulp, run through
      !! `ocean_apply_ale_remap_step`. Per column, `sum(h*c)` is conserved to round-off
      !! and `sum(h_new) == sum(h_old)` exactly in the sweep's bed-up order. The
      !! fixtures are host-resident (no `!$acc` mapping; see `precondition_scan_cases`).
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: method
         !! REMAP_PLM / REMAP_PPM / REMAP_PQM.
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 6, NY = 5, NZ = 7
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      real(wp), allocatable :: tot_old(:, :), cont_old(:, :)
      real(wp) :: tot_new, cont_new, worst_rel, dh, hk
      integer :: i, j, k, nx_tot, ny_tot, n_unequal

      call setup_state(grid, ms, NX, NY, NZ, 1.0_wp, 0.0_wp)
      call vc%init(grid, nz_ml=NZ)
      vc%coord_type = VCOORD_SIGMA
      nx_tot = grid%nx_total
      ny_tot = grid%ny_total
      allocate (bt_eta(nx_tot, ny_tot), source=0.0_wp)
      allocate (bt_H_ref(nx_tot, ny_tot))
      allocate (tot_old(nx_tot, ny_tot), cont_old(nx_tot, ny_tot))

      do j = 1, ny_tot
         do i = 1, nx_tot
            dh = 5500.3_wp + 37.1_wp*real(i, wp) + 11.7_wp*real(j, wp)
            do k = 1, NZ
               hk = dh*(0.05_wp + 0.03_wp*real(k, wp))/1.27_wp
               if (k == NZ) hk = 0.01_wp*dh
               if (k == 1) hk = hk*(1.0_wp + real(i + j, wp)*epsilon(1.0_wp))
               ms%h_layer(i, j, k) = hk
               ms%tracers(ms%idx_temperature)%c(i, j, k) = 2.0_wp + 0.3_wp*real(k, wp)
               if (k == NZ) ms%tracers(ms%idx_temperature)%c(i, j, k) = 1.0e8_wp
            end do
            tot_old(i, j) = 0.0_wp
            cont_old(i, j) = 0.0_wp
            do k = 1, NZ
               tot_old(i, j) = tot_old(i, j) + ms%h_layer(i, j, k)
               cont_old(i, j) = cont_old(i, j) + ms%h_layer(i, j, k)* &
                                ms%tracers(ms%idx_temperature)%c(i, j, k)
            end do
            bt_H_ref(i, j) = tot_old(i, j)
         end do
      end do

      call ocean_apply_ale_remap_step(grid, vc, ms, bt_eta, bt_H_ref, method=method)

      worst_rel = 0.0_wp
      n_unequal = 0
      do j = 1, ny_tot
         do i = 1, nx_tot
            tot_new = 0.0_wp
            cont_new = 0.0_wp
            do k = 1, NZ
               tot_new = tot_new + ms%h_layer(i, j, k)
               cont_new = cont_new + ms%h_layer(i, j, k)* &
                          ms%tracers(ms%idx_temperature)%c(i, j, k)
            end do
            if (tot_new /= tot_old(i, j)) n_unequal = n_unequal + 1
            worst_rel = max(worst_rel, abs(cont_new - cont_old(i, j))/abs(cont_old(i, j)))
         end do
      end do
      call check(error, n_unequal == 0, &
                 "remap driver: column thickness must equal the source total bit for bit")
      if (.not. allocated(error)) &
         call check(error, worst_rel < 1.0e-13_wp, &
                    "remap driver: per-column heat content must be conserved to round-off")

      deallocate (bt_eta, bt_H_ref, tot_old, cont_old)
      call vc%destroy()
      call ms%destroy()
   end subroutine closure_case

   subroutine test_precondition_scan(error)
      !! `ocean_remap_scan_preconditions` is the domain sweep the fail-loud guard
      !! (`[vcoord] remap_check_preconditions`) runs at the thermo cadence (audit
      !! findings V5, V6). It must be silent on a healthy field, count exactly the
      !! offending columns, and report magnitudes that identify the producer: the
      !! relative column-total mismatch and the most negative thickness.
      !!
      !! The sweep is a `present`-clause device reduction, so under `mem:separate` the
      !! host fixtures must be mapped and re-pushed after every host edit, or the
      !! kernel aborts on a missing `h_old`. The directives are inert on host builds.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 5, NY = 4, NZ = 6
      real(wp) :: h_old(NX, NY, NZ), h_new(NX, NY, NZ)
      integer :: i, j, k

      ! Healthy: stretched source, differently stretched target, equal totals.
      do k = 1, NZ
         do j = 1, NY
            do i = 1, NX
               h_old(i, j, k) = 5.0_wp + real(k, wp)
               h_new(i, j, k) = 5.0_wp + real(NZ + 1 - k, wp)
            end do
         end do
      end do

      ! The cases live in a helper so the early `return` on the first failed
      ! check cannot skip the unmap and leave a stale device block bound to
      ! this stack address for whatever test runs next.
      !$acc enter data copyin(h_old, h_new)
      call precondition_scan_cases(error, NX, NY, NZ, h_old, h_new)
      !$acc exit data delete(h_old, h_new)
   end subroutine test_precondition_scan

   subroutine precondition_scan_cases(error, nx, ny, nz, h_old, h_new)
      !! The four `ocean_remap_scan_preconditions` cases, on fields the caller
      !! has already mapped.  Every host edit below is pushed to the device
      !! before the next sweep — `h_old`/`h_new` are `copyin`, not managed, so
      !! a host-only assignment would otherwise be scanned as the old values.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(inout) :: h_old(nx, ny, nz)
      real(wp), intent(inout) :: h_new(nx, ny, nz)

      integer :: n_bad
      real(wp) :: worst_rel, worst_neg

      call ocean_remap_scan_preconditions(nx, ny, nz, h_old, h_new, &
                                          OCEAN_REMAP_PRECOND_RTOL, &
                                          n_bad, worst_rel, worst_neg)
      call check(error, n_bad == 0, "a healthy field must report no bad columns")
      if (allocated(error)) return
      call check(error, worst_neg == 0.0_wp, "a healthy field has no negative thickness")
      if (allocated(error)) return

      ! One column 10% short in the TARGET: the sweep would delete that
      ! tenth of the column's tracer content with no diagnostic at all.
      h_new(2, 3, :) = h_new(2, 3, :)*0.9_wp
      !$acc update device(h_new)
      call ocean_remap_scan_preconditions(nx, ny, nz, h_old, h_new, &
                                          OCEAN_REMAP_PRECOND_RTOL, &
                                          n_bad, worst_rel, worst_neg)
      call check(error, n_bad == 1, "exactly one short column must be counted")
      if (allocated(error)) return
      call check(error, abs(worst_rel - 0.1_wp) < 1.0e-12_wp, &
                 "the reported mismatch must be the 10% that was removed")
      if (allocated(error)) return

      ! Plus a NEGATIVE source thickness in a different column, kept
      ! total-neutral so only the sign test can catch it — which is the
      ! case that matters, because a non-monotone interface stack CREATES
      ! mass rather than losing it.
      h_old(4, 2, 3) = -2.0_wp
      h_old(4, 2, 4) = h_old(4, 2, 4) + 10.0_wp
      !$acc update device(h_old)
      call ocean_remap_scan_preconditions(nx, ny, nz, h_old, h_new, &
                                          OCEAN_REMAP_PRECOND_RTOL, &
                                          n_bad, worst_rel, worst_neg)
      call check(error, n_bad == 2, "the negative-thickness column must be counted too")
      if (allocated(error)) return
      call check(error, abs(worst_neg + 2.0_wp) < 1.0e-12_wp, &
                 "the most negative thickness must be reported")
      if (allocated(error)) return

      ! A land column (both totals zero) is well-posed, not a violation:
      ! the relative test must not trip on a 0/0.
      h_old = 0.0_wp
      h_new = 0.0_wp
      !$acc update device(h_old, h_new)
      call ocean_remap_scan_preconditions(nx, ny, nz, h_old, h_new, &
                                          OCEAN_REMAP_PRECOND_RTOL, &
                                          n_bad, worst_rel, worst_neg)
      call check(error, n_bad == 0, "an all-land field must pass, not divide by zero")
   end subroutine precondition_scan_cases

   subroutine fill_varied_state(grid, ms, nz, h_total)
      !! A column-varying state for the workspace tests: every column its own
      !! non-uniform layer stack (summing to `h_total`), salinity, temperature
      !! and face velocities, plus a vanished filler layer in every third
      !! column so the donor substitution and filler excess paths run.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_total
      real(wp) :: w(nz), wsum
      integer :: i, j, k
      do j = 1, grid%ny_total
         do i = 1, grid%nx_total
            wsum = 0.0_wp
            do k = 1, nz
               w(k) = 1.0_wp + 0.5_wp*real(mod(i*k + 3*j, 7), wp)
               wsum = wsum + w(k)
            end do
            do k = 1, nz
               ms%h_layer(i, j, k) = h_total*w(k)/wsum
               ms%tracers(ms%idx_salinity)%c(i, j, k) = 34.0_wp + 0.01_wp*real(i + 2*j, wp) &
                                                        + 0.05_wp*real(mod(k*5 + i, 11), wp)
               ms%tracers(ms%idx_temperature)%c(i, j, k) = 2.0_wp + 0.5_wp*real(k, wp) &
                                                           + 0.1_wp*real(mod(i*j + k, 4), wp)
            end do
            if (mod(i + j, 3) == 0) then
               ! A filler: move its water into the layer above, keep its (stale) S.
               ms%h_layer(i, j, nz - 1) = ms%h_layer(i, j, nz - 1) + ms%h_layer(i, j, 2) - 1.0e-5_wp
               ms%h_layer(i, j, 2) = 1.0e-5_wp
            end if
         end do
      end do
      do k = 1, nz
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total + 1
               ms%u_face_x_layer(i, j, k) = 0.1_wp*real(mod(i + k, 5), wp) - 0.15_wp + 0.01_wp*real(j, wp)
            end do
         end do
         do j = 1, grid%ny_total + 1
            do i = 1, grid%nx_total
               ms%v_face_y_layer(i, j, k) = -0.05_wp + 0.03_wp*real(mod(j*k + i, 6), wp)
            end do
         end do
      end do
   end subroutine fill_varied_state

   subroutine test_step_nwork_invariance(error)
      !! The column-remap kernels walk their columns with `nwork` persistent workers
      !! over the warp-blocked column workspace (`rdb_column_pool`), each reusing its
      !! lane column after column. A value left in a slot that the next column reads
      !! before writing would make the answer depend on worker assignment. So the remap
      !! step must give the SAME BITS with the default worker count, with 1, and with 7
      !! (uneven striding), for target closure, the reference tracer kernel (stream
      !! off) and both face kernels with the KE rescale on, for every reconstruction
      !! (PCM, PLM, PPM, PPM_H4, PQM), with `remap_boundary_extrap` and
      !! `remap_nonuniform_weights` each off and on.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 7, NY = 5, NZ = 12
      real(wp), parameter :: H_TOTAL = 600.0_wp
      integer, parameter :: NW_TRY(2) = [1, 7]
      integer, parameter :: METHODS(5) = [REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4, REMAP_PQM]
      character(len=6), parameter :: MNAME(5) = [character(len=6) :: "PCM", "PLM", "PPM", "PPM_H4", "PQM"]
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :)
      real(wp), allocatable :: h_ref(:, :, :), s_ref(:, :, :), t_ref(:, :, :), u_ref(:, :, :), v_ref(:, :, :)
      integer :: it, nw_default, im, ib, iu
      character(len=80) :: case_name

      checks: block
         call setup_state(grid, ms, NX, NY, NZ, H_TOTAL/real(NZ, wp), 35.0_wp)
         call vc%init(grid, nz_ml=NZ)
         vc%coord_type = VCOORD_SIGMA
         vc%remap_stream = .false.
         vc%remap_vel_conserve_ke = .true.
         nw_default = vc%remap_nwork
         allocate (bt_eta(grid%nx_total, grid%ny_total), source=0.0_wp)
         allocate (bt_H_ref(grid%nx_total, grid%ny_total), source=H_TOTAL)
         call check(error, nw_default > maxval(NW_TRY), "default nwork should exceed the tried counts")
         if (allocated(error)) exit checks

         do im = 1, size(METHODS)
            do ib = 0, 1
               do iu = 0, 1
                  vc%remap_boundary_extrap = (ib == 1)
                  vc%remap_nonuniform_weights = (iu == 1)
                  write (case_name, '(a,a,l1,a,l1,a)') trim(MNAME(im)), &
                     ' (boundary_extrap=', ib == 1, ', nonuniform_weights=', iu == 1, ')'
                  do it = 0, size(NW_TRY)
                     call fill_varied_state(grid, ms, NZ, H_TOTAL)
                     bt_eta = 0.0_wp
                     vc%remap_nwork = nw_default
                     if (it > 0) vc%remap_nwork = NW_TRY(it)
                     call ocean_apply_ale_remap_step(grid, vc, ms, bt_eta, bt_H_ref, method=METHODS(im))
                     if (it == 0) then
                        h_ref = ms%h_layer
                        s_ref = ms%tracers(ms%idx_salinity)%c
                        t_ref = ms%tracers(ms%idx_temperature)%c
                        u_ref = ms%u_face_x_layer
                        v_ref = ms%v_face_y_layer
                        call check(error, all(ieee_is_finite(s_ref)) .and. all(ieee_is_finite(u_ref)), &
                                   "reference remap produced non-finite values: "//trim(case_name))
                        if (allocated(error)) exit checks
                        call check(error, any(abs(s_ref - 35.0_wp) > 0.0_wp), &
                                   "remap did not run: "//trim(case_name))
                        if (allocated(error)) exit checks
                     else
                        call check(error, all(ms%h_layer == h_ref), &
                                   "h_layer depends on the worker count: "//trim(case_name))
                        if (allocated(error)) exit checks
                        call check(error, all(ms%tracers(ms%idx_salinity)%c == s_ref) .and. &
                                   all(ms%tracers(ms%idx_temperature)%c == t_ref), &
                                   "tracer remap depends on the worker count: "//trim(case_name))
                        if (allocated(error)) exit checks
                        call check(error, all(ms%u_face_x_layer == u_ref) .and. &
                                   all(ms%v_face_y_layer == v_ref), &
                                   "face-velocity remap depends on the worker count: "//trim(case_name))
                        if (allocated(error)) exit checks
                     end if
                  end do
               end do
            end do
         end do
      end block checks
      if (allocated(bt_eta)) deallocate (bt_eta, bt_H_ref)
      call vc%destroy()
      call ms%destroy()
   end subroutine test_step_nwork_invariance

   subroutine test_step_deep_column(error)
      !! A column deeper than the old 128-layer compile-time cap (the
      !! per-thread column arrays the remap kernels used to hold): the
      !! workspace follows the run's `nz`, so a 200-layer column remaps through
      !! the reference tracer kernel and both face kernels, conserving each
      !! column's salt and each face's momentum and staying finite.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 3, NY = 2, NZ = 200
      real(wp), parameter :: H_TOTAL = 2000.0_wp
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vcoord_t) :: vc
      real(wp), allocatable :: bt_eta(:, :), bt_H_ref(:, :), hs0(:, :, :), u0(:, :, :)
      real(wp) :: c0, c1, scale, worst
      integer :: i, j, k

      checks: block
         call setup_state(grid, ms, NX, NY, NZ, H_TOTAL/real(NZ, wp), 35.0_wp)
         call vc%init(grid, nz_ml=NZ)
         vc%coord_type = VCOORD_SIGMA
         vc%remap_stream = .false.
         allocate (bt_eta(grid%nx_total, grid%ny_total), source=0.0_wp)
         allocate (bt_H_ref(grid%nx_total, grid%ny_total), source=H_TOTAL)
         call fill_varied_state(grid, ms, NZ, H_TOTAL)
         hs0 = ms%h_layer*ms%tracers(ms%idx_salinity)%c
         u0 = ms%u_face_x_layer
         call ocean_apply_ale_remap_step(grid, vc, ms, bt_eta, bt_H_ref, method=REMAP_PPM)

         call check(error, all(ieee_is_finite(ms%tracers(ms%idx_salinity)%c)) .and. &
                    all(ieee_is_finite(ms%u_face_x_layer)) .and. all(ieee_is_finite(ms%v_face_y_layer)), &
                    "deep column: non-finite after remap")
         if (allocated(error)) exit checks
         worst = 0.0_wp
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               c0 = 0.0_wp
               c1 = 0.0_wp
               do k = 1, NZ
                  c0 = c0 + hs0(i, j, k)
                  c1 = c1 + ms%h_layer(i, j, k)*ms%tracers(ms%idx_salinity)%c(i, j, k)
               end do
               worst = max(worst, abs(c1 - c0)/c0)
            end do
         end do
         ! One rounding per layer of the column sum: NZ*eps = 4.4e-14 (measured
         ! 3.2e-15 on gfortran).  A remap that loses content does so at O(h*c)
         ! per touched layer, far above this.
         call check(error, worst < real(NZ, wp)*epsilon(1.0_wp), "deep column: column salt not conserved")
         if (allocated(error)) exit checks
         ! The target is uniform sigma, so the face column total is unchanged and
         ! u must have moved (a no-op remap would leave it bit-for-bit).  The
         ! limited reconstruction cannot leave the source range; only the final
         ! `integral/dz_new` quotient may round past it (measured overshoot: 0).
         scale = maxval(abs(u0))
         call check(error, any(ms%u_face_x_layer /= u0) .and. &
                    maxval(abs(ms%u_face_x_layer)) <= scale + 4.0_wp*spacing(scale), &
                    "deep column: face velocities not remapped within bounds")
      end block checks
      if (allocated(bt_eta)) deallocate (bt_eta, bt_H_ref)
      call vc%destroy()
      call ms%destroy()
   end subroutine test_step_deep_column

   subroutine test_faces_every_method(error)
      !! The face-velocity kernel runs one loop per remap method (each hands a
      !! literal method to the column dispatcher) and one gather for both
      !! directions.  For every method, both directions, and open and closed faces
      !! (`zfixed_closed_faces`: a closed layer enters with the nearest open velocity
      !! and leaves with zero), every face must equal the plain 1-D remap of the face
      !! column built by hand: `remap_close_column` then `remap_column(method)`.  Same
      !! arithmetic on a CPU build, so the comparison is exact there; the GPU
      !! build allows the device's FMA contraction (see `tol`).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 6, NY = 5, NZ = 7
      integer, parameter :: METHODS(5) = [REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4, REMAP_PQM]
      type(hgrid_t) :: grid
      real(wp), allocatable :: h_old(:, :, :), h_new(:, :, :), u0(:, :, :), v0(:, :, :)
      real(wp), allocatable :: u(:, :, :), v(:, :, :)
      real(wp) :: ho(NZ), hn(NZ), q(NZ), qn(NZ), tol, worst, scale
      integer :: nxt, nyt, i, j, k, im, iz, dir, a, b, il, jl, nfx, nfy
      logical :: zf, lo_edge, hi_edge, changed, closed(NZ)
      type(ocean_vcoord_t) :: vc

#if defined(RDB_GPU_OFFLOAD) || defined(RDB_FP_REASSOC)
      ! The device contracts FMAs the host does not: measured worst 10 ulp of
      ! the velocity scale (PQM, whose linear solve amplifies it; PCM/PLM
      ! exact).  A wrong method in one branch differs by ~1e-1 of the scale.
      tol = 64.0_wp*epsilon(1.0_wp)
#else
      tol = 0.0_wp
#endif
      call grid%init(NX, NY, 1, 1.0_wp, 1.0_wp)
      call vc%init(grid, nz_ml=NZ)
      nxt = grid%nx_total
      nyt = grid%ny_total
      allocate (h_old(nxt, nyt, NZ), h_new(nxt, nyt, NZ))
      allocate (u0(nxt + 1, nyt, NZ), v0(nxt, nyt + 1, NZ))
      do k = 1, NZ
         do j = 1, nyt
            do i = 1, nxt
               ! Integer-valued layers: column totals (and face means) are exact,
               ! and the target is the source column reversed above the bed layer.
               h_old(i, j, k) = real(1 + mod(i*3 + j*5 + k*7, 11), wp)
            end do
         end do
      end do
      do k = 2, NZ
         h_new(:, :, k) = h_old(:, :, NZ + 2 - k)
      end do
      h_new(:, :, 1) = h_old(:, :, 1)
      do j = 1, nyt
         do i = 1, nxt
            if (mod(i + j, 3) == 0) then
               ! A static bed filler (closed under the z-level face rule).
               h_old(i, j, 1) = 0.5_wp*H_VANISHED
               h_new(i, j, 1) = 0.5_wp*H_VANISHED
            end if
         end do
      end do
      do k = 1, NZ
         do j = 1, nyt
            do i = 1, nxt + 1
               u0(i, j, k) = 0.1_wp*real(mod(i*k + 2*j, 7), wp) - 0.3_wp
            end do
         end do
         do j = 1, nyt + 1
            do i = 1, nxt
               v0(i, j, k) = 0.05_wp*real(mod(3*i + j*k, 5), wp) - 0.1_wp
            end do
         end do
      end do
      scale = max(maxval(abs(u0)), maxval(abs(v0)))

      checks: do im = 1, size(METHODS)
         do iz = 0, 1
            zf = iz == 1
            u = u0
            v = v0
            call ocean_apply_ale_remap_faces(grid, vc, h_old, h_new, u, v, method=METHODS(im), zlevel_faces=zf)
            worst = 0.0_wp
            changed = .false.
            do dir = 1, 2
               nfx = merge(nxt + 1, nxt, dir == 1)
               nfy = merge(nyt, nyt + 1, dir == 1)
               do b = 1, nfy
                  do a = 1, nfx
                     il = merge(a - 1, a, dir == 1)
                     jl = merge(b, b - 1, dir == 1)
                     lo_edge = il < 1 .or. jl < 1
                     hi_edge = a > nxt .or. b > nyt
                     do k = 1, NZ
                        if (lo_edge) then
                           ho(k) = h_old(a, b, k)
                           hn(k) = h_new(a, b, k)
                        else if (hi_edge) then
                           ho(k) = h_old(il, jl, k)
                           hn(k) = h_new(il, jl, k)
                        else
                           ho(k) = 0.5_wp*(h_old(il, jl, k) + h_old(a, b, k))
                           hn(k) = 0.5_wp*(h_new(il, jl, k) + h_new(a, b, k))
                        end if
                        closed(k) = .false.
                        if (zf .and. (lo_edge .or. hi_edge)) then
                           closed(k) = min(ho(k), hn(k)) <= H_VANISHED
                        else if (zf) then
                           closed(k) = min(h_old(il, jl, k), h_old(a, b, k), &
                                           h_new(il, jl, k), h_new(a, b, k)) <= H_VANISHED
                        end if
                        if (dir == 1) then
                           q(k) = u0(a, b, k)
                        else
                           q(k) = v0(a, b, k)
                        end if
                     end do
                     ! The only filler here is the bed layer.
                     if (closed(1)) q(1) = q(2)
                     call remap_close_column(NZ, ho, hn, 0)
                     call remap_column(METHODS(im), NZ, ho, hn, q, qn)
                     where (closed) qn = 0.0_wp
                     do k = 1, NZ
                        if (dir == 1) then
                           worst = max(worst, abs(u(a, b, k) - qn(k)))
                           changed = changed .or. u(a, b, k) /= u0(a, b, k)
                        else
                           worst = max(worst, abs(v(a, b, k) - qn(k)))
                           changed = changed .or. v(a, b, k) /= v0(a, b, k)
                        end if
                     end do
                  end do
               end do
            end do
            call check(error, changed, "faces: the remap left every face untouched")
            if (allocated(error)) exit checks
            call check(error, worst <= tol*scale, "faces: kernel differs from the plain column remap")
            if (allocated(error)) exit checks
         end do
      end do checks
      call vc%destroy()
   end subroutine test_faces_every_method

   pure subroutine checkerboard_columns(nxt, nyt, nz, h0, eps, h_old, h_new)
      !! Cell columns whose layers are alternately thick and thin, `h0*(1 +- eps)`, with the
      !! opposite sign in every neighbour, and a level target `h0`. The face mean of the old
      !! columns is then already the target on every interior face.
      integer, intent(in) :: nxt, nyt, nz
      real(wp), intent(in) :: h0, eps
      real(wp), intent(out) :: h_old(nxt, nyt, nz), h_new(nxt, nyt, nz)
      integer :: i, j, k
      do k = 1, nz
         do j = 1, nyt
            do i = 1, nxt
               h_old(i, j, k) = h0*(1.0_wp + eps*real(1 - 2*mod(i + j + k, 2), wp))
               h_new(i, j, k) = h0
            end do
         end do
      end do
   end subroutine checkerboard_columns

   subroutine test_closed_faces_all_live(error)
      !! Closed faces differ from open faces only where a layer is a filler: with every layer
      !! live, `zlevel_faces` must not change a bit of the remapped velocity.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 4, NY = 3, NZ = 6
      real(wp), allocatable :: h_old(:, :, :), h_new(:, :, :)
      real(wp), allocatable :: u_open(:, :, :), v_open(:, :, :), u_closed(:, :, :), v_closed(:, :, :)
      integer :: nxt, nyt, k
      checks: block
         call grid%init(NX, NY, 1, 1.0_wp, 1.0_wp)
         call vc%init(grid, nz_ml=NZ)
         nxt = grid%nx_total
         nyt = grid%ny_total
         allocate (h_old(nxt, nyt, NZ), h_new(nxt, nyt, NZ))
         allocate (u_open(nxt + 1, nyt, NZ), v_open(nxt, nyt + 1, NZ))
         call checkerboard_columns(nxt, nyt, NZ, 10.0_wp, 0.2_wp, h_old, h_new)
         h_new(:, :, 1) = 12.0_wp
         h_new(:, :, NZ) = 8.0_wp
         do k = 1, NZ
            u_open(:, :, k) = 0.1_wp*real(k, wp)
            v_open(:, :, k) = -0.02_wp*real(k*k, wp)
         end do
         allocate (u_closed, source=u_open)
         allocate (v_closed, source=v_open)
         call ocean_apply_ale_remap_faces(grid, vc, h_old, h_new, u_open, v_open, zlevel_faces=.false.)
         call ocean_apply_ale_remap_faces(grid, vc, h_old, h_new, u_closed, v_closed, zlevel_faces=.true.)
         call check(error, all(u_closed == u_open), "x faces: closed faces changed an all-live remap")
         if (allocated(error)) exit checks
         call check(error, all(v_closed == v_open), "y faces: closed faces changed an all-live remap")
         if (allocated(error)) exit checks
         call check(error, abs(u_open(2, 2, 1) - 0.1_wp) > 1.0e-3_wp .and. abs(v_open(2, 2, 1) + 0.02_wp) > 1.0e-3_wp, &
                    "the remap did not move the velocity, so this test compares nothing")
      end block checks
      call vc%destroy()
   end subroutine test_closed_faces_all_live

   subroutine test_closed_faces_keep_shear(error)
      !! A sheared current on faces whose mean thickness already equals the target must survive
      !! repeated remaps, also above a closed bed layer. A face column built from the thinner of
      !! the two cells is displaced against its target and wears the shear down on every call.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 4, NY = 4, NZ = 10, NPASS = 100
      real(wp), parameter :: FILLER = 0.5_wp*H_VANISHED
      real(wp), parameter :: TOL = 1.0e-10_wp
         !! Round-off of `NPASS` remaps, far below the 0.5 m/s current.
      real(wp), allocatable :: h_old(:, :, :), h_new(:, :, :)
      real(wp), allocatable :: u0(:, :, :), v0(:, :, :), u(:, :, :), v(:, :, :)
      real(wp) :: worst
      integer :: nxt, nyt, i, j, k, n, ibed, k1
      checks: block
         call grid%init(NX, NY, 1, 1.0_wp, 1.0_wp)
         call vc%init(grid, nz_ml=NZ)
         nxt = grid%nx_total
         nyt = grid%ny_total
         allocate (h_old(nxt, nyt, NZ), h_new(nxt, nyt, NZ))
         allocate (u0(nxt + 1, nyt, NZ), v0(nxt, nyt + 1, NZ))
         do ibed = 0, 1
            call checkerboard_columns(nxt, nyt, NZ, 10.0_wp, 0.05_wp, h_old, h_new)
            if (ibed == 1) then
               ! One column in two, along both axes, stands on a bed step: its two lowest layers
               ! are fillers.
               do j = 1, nyt
                  do i = 1 + mod(j, 2), nxt, 2
                     h_old(i, j, 1:2) = FILLER
                     h_new(i, j, 1:2) = FILLER
                  end do
               end do
            end if
            do k = 1, NZ
               u0(:, :, k) = 0.5_wp*exp(-(real(k - 7, wp)/1.5_wp)**2)
               v0(:, :, k) = -0.6_wp*u0(1, 1, k)
            end do
            u = u0
            v = v0
            do n = 1, NPASS
               call ocean_apply_ale_remap_faces(grid, vc, h_old, h_new, u, v, zlevel_faces=.true.)
            end do
            k1 = merge(3, 1, ibed == 1)
            worst = max(maxval(abs(u(2:nxt, :, k1:NZ) - u0(2:nxt, :, k1:NZ))), &
                        maxval(abs(v(:, 2:nyt, k1:NZ) - v0(:, 2:nyt, k1:NZ))))
            call check(error, all(ieee_is_finite(u)) .and. all(ieee_is_finite(v)), "closed faces: non-finite velocity")
            if (allocated(error)) exit checks
            call check(error, worst < TOL, &
                       "closed faces: repeated remaps onto the same face column wore the shear down")
            if (allocated(error)) exit checks
         end do
      end block checks
      call vc%destroy()
   end subroutine test_closed_faces_keep_shear

   subroutine test_closed_faces_keep_uniform(error)
      !! A uniform current next to a bed step, or an ice-draft step, stays uniform when the
      !! closed layers change thickness on their live side: the open layers then change total
      !! too. Leaving the closed layers out of the face column would fill the gap with zero
      !! velocity at the surface.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 4, NY = 4, NZ = 8, NCLOSED = 2
      real(wp), parameter :: FILLER = 0.5_wp*H_VANISHED, H0 = 10.0_wp, SHIFT = 2.0_wp
      real(wp), parameter :: U_UNIFORM = 1.0_wp, V_UNIFORM = -0.5_wp
      real(wp), parameter :: TOL = 1.0e-12_wp
         !! A few round-offs of one remap.
      real(wp), allocatable :: h_old(:, :, :), h_new(:, :, :), u(:, :, :), v(:, :, :)
      real(wp) :: d
      integer :: nxt, nyt, i, j, icase, isign, ike, kc, ko, ko1, ko2, kc1, kc2
      character(len=24) :: label
      checks: block
         call grid%init(NX, NY, 1, 1.0_wp, 1.0_wp)
         call vc%init(grid, nz_ml=NZ)
         nxt = grid%nx_total
         nyt = grid%ny_total
         allocate (h_old(nxt, nyt, NZ), h_new(nxt, nyt, NZ))
         allocate (u(nxt + 1, nyt, NZ), v(nxt, nyt + 1, NZ))
         do icase = 1, 2
            if (icase == 1) then
               ! Bed step: the two lowest layers are closed.
               kc = 1
               ko = NZ
               kc1 = 1
               kc2 = NCLOSED
               ko1 = NCLOSED + 1
               ko2 = NZ
               label = "bed step"
            else
               ! Ice-draft step: the two highest layers are closed.
               kc = NZ
               ko = 1
               kc1 = NZ - NCLOSED + 1
               kc2 = NZ
               ko1 = 1
               ko2 = NZ - NCLOSED
               label = "ice-draft step"
            end if
            do isign = -1, 1, 2
               d = SHIFT*real(isign, wp)
               h_old = H0
               h_new = H0
               ! Each column keeps its total: the end layer opposite the step takes up `d`.
               h_old(:, :, kc) = H0 + d
               h_old(:, :, ko) = H0 - d
               do j = 1, nyt
                  do i = 1, nxt
                     if (mod(i + j, 2) == 0) then
                        h_old(i, j, :) = H0
                        h_old(i, j, kc1:kc2) = FILLER
                        h_new(i, j, kc1:kc2) = FILLER
                     end if
                  end do
               end do
               do ike = 0, 1
                  u = U_UNIFORM
                  v = V_UNIFORM
                  call ocean_apply_ale_remap_faces(grid, vc, h_old, h_new, u, v, conserve_ke=ike == 1, &
                                                   zlevel_faces=.true.)
                  call check(error, all(abs(u(2:nxt, :, ko1:ko2) - U_UNIFORM) < TOL), &
                             "x faces: a uniform current did not stay uniform at the "//trim(label))
                  if (allocated(error)) exit checks
                  call check(error, all(abs(v(:, 2:nyt, ko1:ko2) - V_UNIFORM) < TOL), &
                             "y faces: a uniform current did not stay uniform at the "//trim(label))
                  if (allocated(error)) exit checks
                  call check(error, all(u(2:nxt, :, kc1:kc2) == 0.0_wp) .and. all(v(:, 2:nyt, kc1:kc2) == 0.0_wp), &
                             "a closed layer kept a velocity at the "//trim(label))
                  if (allocated(error)) exit checks
               end do
            end do
         end do
      end block checks
      call vc%destroy()
   end subroutine test_closed_faces_keep_uniform

   subroutine test_closed_faces_ke_rescale(error)
      !! The KE rescale must not mistake water that crosses from an open into a closed layer
      !! for lost energy. The current is 0 in the lower open layers and 1 in the upper ones,
      !! and only the interface under the lowest open layer moves: nothing should change.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 4, NY = 4, NZ = 10, NCLOSED = 2, KJUMP = 7
      real(wp), parameter :: FILLER = 0.5_wp*H_VANISHED, H0 = 10.0_wp, SHIFT = 0.4_wp
      real(wp), parameter :: TOL = 1.0e-12_wp
         !! A few round-offs of one remap; the depth change alone would give 6e-4.
      real(wp), allocatable :: h_old(:, :, :), h_new(:, :, :), u(:, :, :), v(:, :, :)
      real(wp) :: d
      integer :: nxt, nyt, i, j, isign
      checks: block
         call grid%init(NX, NY, 1, 1.0_wp, 1.0_wp)
         call vc%init(grid, nz_ml=NZ)
         nxt = grid%nx_total
         nyt = grid%ny_total
         allocate (h_old(nxt, nyt, NZ), h_new(nxt, nyt, NZ))
         allocate (u(nxt + 1, nyt, NZ), v(nxt, nyt + 1, NZ))
         do isign = -1, 1, 2
            d = SHIFT*real(isign, wp)
            h_old = H0
            h_new = H0
            h_old(:, :, NCLOSED) = H0 + d
            h_old(:, :, NCLOSED + 1) = H0 - d
            do j = 1, nyt
               do i = 1, nxt
                  if (mod(i + j, 2) == 0) then
                     h_old(i, j, :) = H0
                     h_old(i, j, 1:NCLOSED) = FILLER
                     h_new(i, j, 1:NCLOSED) = FILLER
                  end if
               end do
            end do
            u = 0.0_wp
            v = 0.0_wp
            u(:, :, KJUMP:NZ) = 1.0_wp
            v(:, :, KJUMP:NZ) = 1.0_wp
            call ocean_apply_ale_remap_faces(grid, vc, h_old, h_new, u, v, conserve_ke=.true., zlevel_faces=.true.)
            call check(error, all(abs(u(2:nxt, :, 1:KJUMP - 1)) < TOL) .and. &
                       all(abs(u(2:nxt, :, KJUMP:NZ) - 1.0_wp) < TOL), "x faces: the KE rescale changed the shear")
            if (allocated(error)) exit checks
            call check(error, all(abs(v(:, 2:nyt, 1:KJUMP - 1)) < TOL) .and. &
                       all(abs(v(:, 2:nyt, KJUMP:NZ) - 1.0_wp) < TOL), "y faces: the KE rescale changed the shear")
            if (allocated(error)) exit checks
         end do
      end block checks
      call vc%destroy()
   end subroutine test_closed_faces_ke_rescale

   subroutine test_closed_faces_one_sided_in_time(error)
      !! A layer that is a filler only before, or only after, the regrid is closed too: it ends
      !! at zero and leaves a uniform current above it uniform.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_vcoord_t) :: vc
      integer, parameter :: NX = 4, NY = 4, NZ = 6
      real(wp), parameter :: FILLER = 0.5_wp*H_VANISHED, H0 = 10.0_wp, THIN = 0.5_wp
      real(wp), parameter :: TOL = 1.0e-12_wp
         !! A few round-offs of one remap.
      real(wp), allocatable :: h_a(:, :, :), h_b(:, :, :), u(:, :, :), v(:, :, :)
      integer :: nxt, nyt, i, j, itime
      checks: block
         call grid%init(NX, NY, 1, 1.0_wp, 1.0_wp)
         call vc%init(grid, nz_ml=NZ)
         nxt = grid%nx_total
         nyt = grid%ny_total
         allocate (h_a(nxt, nyt, NZ), h_b(nxt, nyt, NZ))
         allocate (u(nxt + 1, nyt, NZ), v(nxt, nyt + 1, NZ))
         h_a = H0
         h_b = H0
         do j = 1, nyt
            do i = 1, nxt
               if (mod(i + j, 2) == 0) then
                  ! The bed layer is thin but live in `h_a` and a filler in `h_b`.
                  h_a(i, j, 1) = THIN
                  h_b(i, j, 1) = FILLER
                  h_b(i, j, 2) = H0 + THIN - FILLER
               end if
            end do
         end do
         do itime = 1, 2
            u = 1.0_wp
            v = 1.0_wp
            if (itime == 1) then
               call ocean_apply_ale_remap_faces(grid, vc, h_a, h_b, u, v, zlevel_faces=.true.)
            else
               call ocean_apply_ale_remap_faces(grid, vc, h_b, h_a, u, v, zlevel_faces=.true.)
            end if
            call check(error, all(u(2:nxt, :, 1) == 0.0_wp) .and. all(v(:, 2:nyt, 1) == 0.0_wp), &
                       "a layer that is a filler on one side of the regrid was not closed")
            if (allocated(error)) exit checks
            call check(error, all(abs(u(2:nxt, :, 2:NZ) - 1.0_wp) < TOL) .and. &
                       all(abs(v(:, 2:nyt, 2:NZ) - 1.0_wp) < TOL), &
                       "a uniform current did not stay uniform as a layer opened or closed")
            if (allocated(error)) exit checks
         end do
      end block checks
      call vc%destroy()
   end subroutine test_closed_faces_one_sided_in_time

end module test_ocean_remap
