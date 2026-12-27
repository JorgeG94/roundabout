!! P1 diagnostic-remap tests — conservative z-remap + density-space remap.
!!
!! Exercises the upgraded diagnostic vertical remap (`rdb_ocean_diag_fills`):
!!   * conservative z-remap (intensive): uniform-in-z field is preserved;
!!     a linear-in-z field's column integral is preserved.
!!   * conservative z-remap (extensive): the column SUM is preserved to
!!     round-off.
!!   * density-space remap (intensive): a stratified column maps the source
!!     layer at each density into the matching bin; lightest → surface.
!!   * density-space remap (extensive): the column integral is conserved.
!!   * on-device (enter_data round-trip): the remap fires through the GPU
!!     pipeline and stays finite + conservative.
!!
!! Density predictability: the in-test EOS is forced linear with
!! `rho = rho0 - alpha_T·T` (beta_S = 0, T_ref = S_ref = 0), so a chosen
!! per-layer temperature gives a chosen potential density.  Warmer = lighter
!! ⇒ the surface (k=NZ) layer is the lightest, matching the lightest→surface
!! density-bin convention.
module test_ocean_diag_remap
   use rdb_constants, only: wp, REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4, H_VANISHED
   use rdb_eos, only: eos_density_point
   use rdb_grid, only: hgrid_t
   use rdb_ocean_state, only: ocean_state_t, ocean_state_enter_data, ocean_state_exit_data
   use rdb_ocean_diag, only: DIAG_OP_INSTANT, DIAG_OP_MEAN, DIAG_VGRID_Z_FIXED, DIAG_VGRID_DENSITY, &
                             DIAG_VGRID_SIGMA, DIAG_VGRID_ZSTAR, DIAG_MISSING_VALUE, &
                             DIAG_VGRID_LAYER, diag_remap_proc, diag_spec_t, parse_diag_spec
   use rdb_ocean_diag_fills, only: fill_temperature, fill_salinity, fold_group_to_z, &
                                   remap_layer_to_z, &
                                   remap_layer_to_sigma, remap_layer_to_zstar, &
                                   remap_layer_to_density, &
                                   remap_layer_to_density_u, remap_layer_to_density_v, &
                                   DIAG_FACE_NONE, DIAG_FACE_U, DIAG_FACE_V, &
                                   set_diag_remap_method, set_diag_mask_vanished, &
                                   set_diag_remap_flat, coord_remap_proc, set_diag_col_nwork, &
                                   diag_remap_share_begin, diag_remap_share_end
   use rdb_driver, only: diag_vgrid_from_name
   use rdb_ocean_metrics, only: metrics_fill_cartesian, metrics_finalize
   use testdrive, only: error_type, check, new_unittest, unittest_type
   implicit none
   private

   public :: collect_ocean_diag_remap_tests

   integer, parameter :: NX = 5, NY = 4, NZ = 3
   real(wp), parameter :: DX = 1.0_wp
   real(wp), parameter :: TOL = 1.0e-9_wp

contains

   subroutine collect_ocean_diag_remap_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("diag_remap_z_consistency", test_z_consistency), &
                  new_unittest("diag_remap_z_integral_preserved", test_z_integral), &
                  new_unittest("diag_remap_z_extensive_conserves", test_z_extensive), &
                  new_unittest("diag_remap_density_bins", test_density_bins), &
                  new_unittest("diag_remap_density_conserves", test_density_extensive), &
                  new_unittest("diag_remap_sigma_consistency", test_sigma_consistency), &
                  new_unittest("diag_remap_sigma_extensive_conserves", test_sigma_extensive), &
                  new_unittest("diag_remap_zstar_eq_sigma_uniform", test_zstar_eq_sigma), &
                  new_unittest("diag_remap_zstar_nonuniform_differs", test_zstar_nonuniform), &
                  new_unittest("diag_remap_mask_off_reads_zero", test_mask_off_zero), &
                  new_unittest("diag_remap_mask_on_reads_missing", test_mask_on_missing), &
                  new_unittest("diag_remap_ppm_higher_order", test_z_ppm_exact), &
                  new_unittest("diag_remap_flat_matches_column", test_flat_matches_column), &
                  new_unittest("diag_remap_density_flat_matches_column", test_density_flat_matches_column), &
                  new_unittest("diag_remap_density_share", test_density_share), &
                  new_unittest("diag_remap_depth_share", test_depth_share), &
                  new_unittest("diag_remap_group_matches_single", test_group_matches_single), &
                  new_unittest("diag_remap_density_face_split", test_density_face_split), &
                  new_unittest("diag_remap_density_face_conserves", test_density_face_conserves), &
                  new_unittest("diag_remap_deep_column_nwork_invariance", test_deep_nwork), &
                  new_unittest("diag_remap_on_device_finite", test_on_device), &
                  new_unittest("diag_dispatch_honors_is_extensive", test_dispatch_extensive), &
                  new_unittest("diag_density_vgrid_from_namelist", test_density_vgrid_from_namelist), &
                  new_unittest("diag_remap_vanished_source_zero_weight", test_vanished_zero_weight), &
                  new_unittest("diag_remap_density_vanished_source_zero_weight", &
                               test_density_vanished_zero_weight) &
                  ]
   end subroutine collect_ocean_diag_remap_tests

   subroutine test_z_ppm_exact(error)
      !! Selector / higher-order gate.  A field linear in depth (layer values
      !! = the midpoint of f(z)=z) remapped onto an OFFSET z-grid is
      !! reproduced essentially EXACTLY by PPM (a linear profile is in its
      !! reconstruction space) but STAIR-STEPPED by PCM (each layer is a
      !! constant = its mean).  Proves `diag_remap_scheme` actually switches
      !! the reconstruction — the diag remap used to be hard-wired to PCM.
      !! Source: H=30, 3 layers of 10 m; f=z midpoints (bottom-up) 25/15/5.
      !! Target cells [0,15],[15,30] ⇒ analytic averages 7.5 / 22.5.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 2)
      real(wp), parameter :: Z_IFACE(2) = [15.0_wp, 30.0_wp]
      real(wp), parameter :: A1 = 7.5_wp, A2 = 22.5_wp
      real(wp) :: err_ppm, err_pcm
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp
         layer_buf(:, :, 1) = 25.0_wp   ! bed   (z in [20,30], midpoint 25)
         layer_buf(:, :, 2) = 15.0_wp   !       (z in [10,20], midpoint 15)
         layer_buf(:, :, 3) = 5.0_wp    ! surf  (z in [0,10],  midpoint 5)

         call set_diag_remap_method(REMAP_PPM)
         call remap_layer_to_z(state, Z_IFACE, layer_buf, out_buf, .false.)
         err_ppm = max(abs(out_buf(2, 2, 1) - A1), abs(out_buf(2, 2, 2) - A2))

         call set_diag_remap_method(REMAP_PCM)
         call remap_layer_to_z(state, Z_IFACE, layer_buf, out_buf, .false.)
         err_pcm = max(abs(out_buf(2, 2, 1) - A1), abs(out_buf(2, 2, 2) - A2))

         call check(error, err_pcm > 0.5_wp, &
                    "PCM must stair-step a linear field on an offset grid (large error)")
         if (allocated(error)) exit checks
         call check(error, err_ppm < 1.0e-6_wp, &
                    "PPM must reproduce a linear-in-z field ~exactly (selector is live)")
         if (allocated(error)) exit checks
         call check(error, err_ppm < 0.01_wp*err_pcm, &
                    "PPM must be far more accurate than PCM here")
      end block checks
      call set_diag_remap_method(REMAP_PPM)   ! restore the production default
      call state%destroy()
   end subroutine test_z_ppm_exact

   subroutine setup_state(grid, state)
      !! NZ-layer cartesian ocean state with the linear EOS forced to the
      !! clean `rho = rho0 - alpha_T·T` form so layer densities are
      !! analytically predictable.
      type(hgrid_t), intent(inout) :: grid
      type(ocean_state_t), intent(inout) :: state
      call grid%init(NX, NY, 1, DX, DX)
      state%multilayer%nz_ml = NZ
      call state%init(grid)
      call metrics_fill_cartesian(state%metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(state%metrics)
      ! Clean linear EOS: rho = rho0 - alpha_T*T (S term off).
      state%eos%rho0 = 1025.0_wp
      state%eos%alpha_T = 1.0_wp
      state%eos%beta_S = 0.0_wp
      state%eos%T_ref = 0.0_wp
      state%eos%S_ref = 0.0_wp
   end subroutine setup_state

   subroutine set_uniform_TS(state, temp_by_layer)
      !! Stamp h_layer = 10 and T (via the stored concentration c) so layer k has temperature
      !! `temp_by_layer(k)`; S held at S_ref (= 0) so density depends on T
      !! only.  rho(k) = 1025 - temp_by_layer(k).
      type(ocean_state_t), intent(inout) :: state
      real(wp), intent(in) :: temp_by_layer(:)
      integer :: it, is_, k
      it = state%multilayer%idx_temperature
      is_ = state%multilayer%idx_salinity
      state%multilayer%h_layer = 10.0_wp
      do k = 1, NZ
         state%multilayer%tracers(it)%c(:, :, k) = temp_by_layer(k)
         state%multilayer%tracers(is_)%c(:, :, k) = 0.0_wp
      end do
   end subroutine set_uniform_TS

   ! ------------------------------------------------------------------
   ! Conservative z-remap
   ! ------------------------------------------------------------------

   subroutine test_z_consistency(error)
      !! A uniform-in-z intensive field remapped to z returns the same
      !! value in every (non-empty) target cell.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 3)
      real(wp), parameter :: Z_IFACE(3) = [10.0_wp, 20.0_wp, 30.0_wp]
      real(wp), parameter :: VAL = 7.25_wp
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30
         layer_buf = VAL
         call remap_layer_to_z(state, Z_IFACE, layer_buf, out_buf, .false.)
         call check(error, abs(out_buf(2, 2, 1) - VAL) < TOL, "cell 1 should equal VAL")
         if (allocated(error)) exit checks
         call check(error, abs(out_buf(2, 2, 2) - VAL) < TOL, "cell 2 should equal VAL")
         if (allocated(error)) exit checks
         call check(error, abs(out_buf(2, 2, 3) - VAL) < TOL, "cell 3 should equal VAL")
      end block checks
      call state%destroy()
   end subroutine test_z_consistency

   subroutine test_z_integral(error)
      !! A linear-in-z intensive field: the thickness-weighted column
      !! integral of the remapped output equals the source integral when
      !! the target grid spans the whole column.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 3)
      real(wp), parameter :: Z_IFACE(3) = [7.0_wp, 19.0_wp, 30.0_wp]
      real(wp) :: src_int, out_int, dz_new
      integer :: m
      real(wp) :: zf_prev, zf
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30
         ! intensive layer values (bottom-up): 1, 4, 9
         layer_buf(:, :, 1) = 1.0_wp
         layer_buf(:, :, 2) = 4.0_wp
         layer_buf(:, :, 3) = 9.0_wp
         call remap_layer_to_z(state, Z_IFACE, layer_buf, out_buf, .false.)
         ! source integral = Σ value·dz
         src_int = (1.0_wp + 4.0_wp + 9.0_wp)*10.0_wp
         ! output integral = Σ value·dz_new (cells clipped to H=30)
         out_int = 0.0_wp
         zf_prev = 0.0_wp
         do m = 1, 3
            zf = min(max(Z_IFACE(m), 0.0_wp), 30.0_wp)
            dz_new = zf - zf_prev
            out_int = out_int + out_buf(2, 2, m)*dz_new
            zf_prev = zf
         end do
         call check(error, abs(out_int - src_int) < 1.0e-8_wp, &
                    "remapped column integral should equal the source integral")
      end block checks
      call state%destroy()
   end subroutine test_z_integral

   subroutine test_z_extensive(error)
      !! An extensive field (thickness-integrated) remapped to z preserves
      !! the column SUM to round-off (the spanning target grid).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 4)
      real(wp), parameter :: Z_IFACE(4) = [5.0_wp, 13.0_wp, 22.0_wp, 30.0_wp]
      real(wp) :: src_sum, out_sum
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30
         ! extensive per-layer values (already integrated): 30, 50, 20
         layer_buf(:, :, 1) = 30.0_wp
         layer_buf(:, :, 2) = 50.0_wp
         layer_buf(:, :, 3) = 20.0_wp
         call remap_layer_to_z(state, Z_IFACE, layer_buf, out_buf, .true.)
         src_sum = 30.0_wp + 50.0_wp + 20.0_wp
         out_sum = sum(out_buf(2, 2, :))
         call check(error, abs(out_sum - src_sum) < 1.0e-8_wp, &
                    "extensive remap should preserve the column sum")
      end block checks
      call state%destroy()
   end subroutine test_z_extensive

   ! ------------------------------------------------------------------
   ! Conservative sigma / z* remap
   ! ------------------------------------------------------------------

   subroutine test_sigma_consistency(error)
      !! A uniform-in-z intensive field remapped to sigma returns the same
      !! value in every target cell (terrain-following grid spans the column).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 3)
      real(wp), parameter :: SIG(3) = [1.0_wp/3.0_wp, 2.0_wp/3.0_wp, 1.0_wp]
      real(wp), parameter :: VAL = 4.5_wp
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30
         layer_buf = VAL
         call remap_layer_to_sigma(state, SIG, layer_buf, out_buf, .false.)
         call check(error, abs(out_buf(2, 2, 1) - VAL) < TOL .and. &
                    abs(out_buf(2, 2, 2) - VAL) < TOL .and. &
                    abs(out_buf(2, 2, 3) - VAL) < TOL, &
                    "uniform field on sigma should be VAL in every cell")
      end block checks
      call state%destroy()
   end subroutine test_sigma_consistency

   subroutine test_sigma_extensive(error)
      !! An extensive field remapped to sigma preserves the column sum
      !! (sigma always spans the full column => no below-grid loss).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 4)
      real(wp), parameter :: SIG(4) = [0.2_wp, 0.5_wp, 0.8_wp, 1.0_wp]
      real(wp) :: out_sum
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30
         layer_buf(:, :, 1) = 30.0_wp
         layer_buf(:, :, 2) = 50.0_wp
         layer_buf(:, :, 3) = 20.0_wp
         call remap_layer_to_sigma(state, SIG, layer_buf, out_buf, .true.)
         out_sum = sum(out_buf(2, 2, :))
         call check(error, abs(out_sum - 100.0_wp) < 1.0e-8_wp, &
                    "extensive sigma remap should preserve the column sum")
      end block checks
      call state%destroy()
   end subroutine test_sigma_extensive

   subroutine test_zstar_eq_sigma(error)
      !! Under UNIFORM levels z* == sigma: zstar levels [10,20,30] (H_ref=30)
      !! on a 30 m column give the same interfaces as sigma [1/3,2/3,1].
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_s(NX, NY, 3), out_z(NX, NY, 3)
      real(wp), parameter :: SIG(3) = [1.0_wp/3.0_wp, 2.0_wp/3.0_wp, 1.0_wp]
      real(wp), parameter :: ZS(3) = [10.0_wp, 20.0_wp, 30.0_wp]
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30 = H_ref
         layer_buf(:, :, 1) = 1.0_wp
         layer_buf(:, :, 2) = 5.0_wp
         layer_buf(:, :, 3) = 9.0_wp
         call remap_layer_to_sigma(state, SIG, layer_buf, out_s, .false.)
         call remap_layer_to_zstar(state, ZS, layer_buf, out_z, .false.)
         call check(error, maxval(abs(out_s(2, 2, :) - out_z(2, 2, :))) < TOL, &
                    "uniform z* must equal sigma")
      end block checks
      call state%destroy()
   end subroutine test_zstar_eq_sigma

   subroutine test_zstar_nonuniform(error)
      !! A NON-uniform z* reference (fine near surface: [5,15,30]) differs
      !! from uniform sigma [1/3,2/3,1] for a depth-varying field.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_s(NX, NY, 3), out_z(NX, NY, 3)
      real(wp), parameter :: SIG(3) = [1.0_wp/3.0_wp, 2.0_wp/3.0_wp, 1.0_wp]
      real(wp), parameter :: ZS(3) = [5.0_wp, 15.0_wp, 30.0_wp]
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30 = H_ref
         layer_buf(:, :, 1) = 1.0_wp   ! bed
         layer_buf(:, :, 2) = 5.0_wp
         layer_buf(:, :, 3) = 9.0_wp   ! surface
         call remap_layer_to_sigma(state, SIG, layer_buf, out_s, .false.)
         call remap_layer_to_zstar(state, ZS, layer_buf, out_z, .false.)
         call check(error, maxval(abs(out_s(2, 2, :) - out_z(2, 2, :))) > TOL, &
                    "non-uniform z* must differ from sigma")
      end block checks
      call state%destroy()
   end subroutine test_zstar_nonuniform

   ! ------------------------------------------------------------------
   ! Vanished-target masking (B3)
   ! ------------------------------------------------------------------

   subroutine test_mask_off_zero(error)
      !! Masking OFF (default): a below-bottom z cell reads 0, not the
      !! sentinel — bit-identical to the legacy writer.  Column H=30, target
      !! depths [10,20,30,40] => cell 4 [30,40] is entirely below the bed.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 4)
      real(wp), parameter :: ZI(4) = [10.0_wp, 20.0_wp, 30.0_wp, 40.0_wp]
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30
         layer_buf = 7.0_wp
         call set_diag_mask_vanished(.false.)
         call remap_layer_to_z(state, ZI, layer_buf, out_buf, .false.)
         call check(error, abs(out_buf(2, 2, 1) - 7.0_wp) < TOL, "valid cell = 7")
         if (allocated(error)) exit checks
         call check(error, abs(out_buf(2, 2, 4)) < TOL, &
                    "below-bottom cell reads 0 when masking off")
      end block checks
      call state%destroy()
   end subroutine test_mask_off_zero

   subroutine test_mask_on_missing(error)
      !! Masking ON: the below-bottom cell carries DIAG_MISSING_VALUE while
      !! valid overlapping cells keep their data.  Resets the module flag so
      !! it does not leak into other tests in this binary.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 4)
      real(wp), parameter :: ZI(4) = [10.0_wp, 20.0_wp, 30.0_wp, 40.0_wp]
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30
         layer_buf = 7.0_wp
         call set_diag_mask_vanished(.true.)
         call remap_layer_to_z(state, ZI, layer_buf, out_buf, .false.)
         call check(error, abs(out_buf(2, 2, 1) - 7.0_wp) < TOL, &
                    "valid overlapping cell keeps its data (not masked)")
         if (allocated(error)) exit checks
         call check(error, abs(out_buf(2, 2, 4) - DIAG_MISSING_VALUE) < 1.0_wp, &
                    "below-bottom cell masked to missing sentinel")
      end block checks
      call set_diag_mask_vanished(.false.)   ! reset module state for other tests
      call state%destroy()
   end subroutine test_mask_on_missing

   ! ------------------------------------------------------------------
   ! Density-space remap
   ! ------------------------------------------------------------------

   subroutine test_density_bins(error)
      !! 3-layer column, densities (top-down) 1023 / 1024 / 1025 from the
      !! forced linear EOS (T = 2 / 1 / 0 at k=NZ / 2 / 1).  Field = layer
      !! temperature.  Target densities [1023.5, 1024.5] (n_bin = 2).
      !! The lightest source water (T=2, surface) must land in the first
      !! (lightest, surface) output cell; the densest (T=0, bed) in the
      !! last.  Checks lightest→surface ordering + that the cell values
      !! lie within the source range.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 2)
      real(wp), parameter :: RHO_TGT(2) = [1023.5_wp, 1024.5_wp]
      integer :: it, k, ng
      checks: block
         call setup_state(grid, state)
         ! T per layer (bottom-up): k=1 bed T=0, k=2 T=1, k=3 surface T=2.
         call set_uniform_TS(state, [0.0_wp, 1.0_wp, 2.0_wp])
         ! field = layer temperature (intensive), via fill_temperature path
         it = state%multilayer%idx_temperature
         ng = grid%nghost
         ! c is ghost-inclusive (nx_total); layer_buf is interior
         ! (NX,NY) — slice to the interior so the shapes conform (the old whole
         ! -array assign was non-conformant: silently OOB without runtime checks).
         do k = 1, NZ
            layer_buf(:, :, k) = &
               state%multilayer%tracers(it)%c(ng + 1:ng + NX, ng + 1:ng + NY, k)
         end do
         call remap_layer_to_density(state, RHO_TGT, layer_buf, out_buf, .false.)
         ! lightest bin (surface, cell 1) should be near the warmest (T=2)
         ! source; densest bin (cell 2) near the coldest (T=0).  Lightest →
         ! surface ⇒ out(.,.,1) > out(.,.,2).
         call check(error, out_buf(2, 2, 1) > out_buf(2, 2, 2) + 0.5_wp, &
                    "lightest density bin (surface) should hold the warmer water")
         if (allocated(error)) exit checks
         ! Strong value check (not just in-range): the lightest bin
         ! [0, ρ=1023.5 interface] coincides with the surface layer (T=2,
         ! ρ=1023), so the surface bin value must equal 2.0 to round-off.
         ! A mis-bracket that still landed in-range would fail this.
         call check(error, abs(out_buf(2, 2, 1) - 2.0_wp) < 1.0e-9_wp, &
                    "surface density bin should equal the surface-layer value (2.0)")
         if (allocated(error)) exit checks
         call check(error, out_buf(2, 2, 2) <= 1.0_wp + TOL .and. &
                    out_buf(2, 2, 2) >= 0.0_wp - TOL, &
                    "deep bin value should lie in the cold source range")
      end block checks
      call state%destroy()
   end subroutine test_density_bins

   subroutine test_density_extensive(error)
      !! Extensive field remapped to density bins preserves the column
      !! sum to round-off (the last bin absorbs down to the bed, so the
      !! density grid spans the whole column).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 2)
      real(wp), parameter :: RHO_TGT(2) = [1023.5_wp, 1024.5_wp]
      real(wp) :: src_sum, out_sum
      checks: block
         call setup_state(grid, state)
         call set_uniform_TS(state, [0.0_wp, 1.0_wp, 2.0_wp])
         ! extensive per-layer values (bottom-up): 12, 34, 56
         layer_buf(:, :, 1) = 12.0_wp
         layer_buf(:, :, 2) = 34.0_wp
         layer_buf(:, :, 3) = 56.0_wp
         call remap_layer_to_density(state, RHO_TGT, layer_buf, out_buf, .true.)
         src_sum = 12.0_wp + 34.0_wp + 56.0_wp
         out_sum = sum(out_buf(2, 2, :))
         call check(error, abs(out_sum - src_sum) < 1.0e-7_wp, &
                    "extensive density remap should preserve the column sum")
      end block checks
      call state%destroy()
   end subroutine test_density_extensive

   ! ------------------------------------------------------------------
   ! On-device (GPU) round-trip
   ! ------------------------------------------------------------------

   subroutine density_case(grid, state, nzl, layer_buf)
      !! State of the two density tests: uneven layers, density inversions, a flat (well mixed) run,
      !! vanished layers at the bed, mid-column and at the surface, a land column, a two-layer one.
      type(hgrid_t), intent(inout) :: grid
      type(ocean_state_t), intent(inout) :: state
      integer, intent(in) :: nzl
      real(wp), allocatable, intent(out) :: layer_buf(:, :, :)
      integer :: n1, n2, i, j, k, it, is
      call grid%init(NX, NY, 1, DX, DX)
      state%multilayer%nz_ml = nzl
      call state%init(grid)
      n1 = size(state%multilayer%h_layer, 1)
      n2 = size(state%multilayer%h_layer, 2)
      it = state%multilayer%idx_temperature
      is = state%multilayer%idx_salinity
      allocate (layer_buf(n1, n2, nzl))
      do k = 1, nzl
         do j = 1, n2
            do i = 1, n1
               state%multilayer%h_layer(i, j, k) = &
                  (2.0_wp + 3.0_wp*real(nzl - k, wp))*(1.0_wp + 0.11_wp*real(mod(i + 2*j + k, 5), wp))
               ! warmer (lighter) upward, with a wiggle that inverts some columns
               state%multilayer%tracers(it)%c(i, j, k) = &
                  real(k, wp) + 1.5_wp*sin(2.1_wp*real(k, wp) + 0.9_wp*real(i + 3*j, wp))
               state%multilayer%tracers(is)%c(i, j, k) = 0.3_wp*real(mod(k + j, 3), wp)
               layer_buf(i, j, k) = 4.0_wp + 1.7_wp*real(k, wp) &
                                    + 3.0_wp*sin(1.3_wp*real(k + i, wp) + 0.7_wp*real(j, wp))
               if (k <= mod(i + j, 4)) state%multilayer%h_layer(i, j, k) = 0.5_wp*H_VANISHED
            end do
         end do
      end do
      state%multilayer%tracers(it)%c(2, 3, 5:9) = 6.0_wp          ! well mixed
      state%multilayer%tracers(is)%c(2, 3, 5:9) = 0.0_wp
      state%multilayer%h_layer(2, 2, 7) = 0.0_wp                  ! vanished mid-column
      state%multilayer%h_layer(2, 1, nzl - 1:nzl) = 0.0_wp        ! vanished at the surface
      state%multilayer%h_layer(3, 2, :) = 0.0_wp                  ! land column
      state%multilayer%h_layer(1, 3, 1:nzl - 2) = 0.0_wp          ! two live layers
   end subroutine density_case

   subroutine test_density_flat_matches_column(error)
      !! The flat density remap (the default for PCM / PLM / PPM) against the per-column kernel it
      !! replaced, on `density_case`: fewer (1), comparable (5) and more (16 > nz) classes than
      !! layers, classes lighter and denser than the whole column, intensive and extensive.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZL = 12
      integer, parameter :: METHODS(3) = [REMAP_PCM, REMAP_PLM, REMAP_PPM]
      integer, parameter :: NOUT(3) = [1, 5, 16]
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp), allocatable :: layer_buf(:, :, :), out_flat(:, :, :), out_col(:, :, :), rho_tgt(:)
      integer :: im, io, ie, m, j, n1, n2
      real(wp) :: scale, rmin, rmax
      logical :: ext
      checks: block
         call density_case(grid, state, NZL, layer_buf)
         n1 = size(layer_buf, 1)
         n2 = size(layer_buf, 2)
         scale = maxval(abs(layer_buf))*maxval(state%multilayer%h_layer)
         rmin = eos_density_point(state%eos, 13.0_wp, 0.0_wp, state%vcoord%rho_ref_pressure)
         rmax = eos_density_point(state%eos, 0.0_wp, 0.6_wp, state%vcoord%rho_ref_pressure)
         call check(error, rmax > rmin, "the case needs density to fall with temperature")
         if (allocated(error)) exit checks
         do im = 1, 3
            call set_diag_remap_method(METHODS(im))
            do io = 1, 3
               if (allocated(rho_tgt)) deallocate (rho_tgt, out_flat, out_col)
               allocate (rho_tgt(NOUT(io)), out_flat(n1, n2, NOUT(io)), out_col(n1, n2, NOUT(io)))
               do m = 1, NOUT(io)
                  rho_tgt(m) = rmin + (rmax - rmin)*(1.2_wp*real(m, wp)/real(NOUT(io) + 1, wp) - 0.1_wp)
               end do
               do ie = 1, 2
                  ext = (ie == 2)
                  out_flat = -1.0_wp
                  out_col = -2.0_wp
                  call set_diag_remap_flat(.true.)
                  call remap_layer_to_density(state, rho_tgt, layer_buf, out_flat, ext)
                  call set_diag_remap_flat(.false.)
                  call remap_layer_to_density(state, rho_tgt, layer_buf, out_col, ext)
                  call check(error, maxval(abs(out_flat - out_col)) <= 1.0e-11_wp*scale, &
                             "flat density remap must match the per-column kernel")
                  if (allocated(error)) exit checks
                  if (ext) then
                     do j = 1, n2
                        call check(error, abs(sum(out_flat(2, j, :)) - sum(layer_buf(2, j, :), &
                                                                           mask=state%multilayer%h_layer(2, j, :) > H_VANISHED)) &
                                   <= 1.0e-11_wp*scale, "flat density remap must keep the column sum")
                        if (allocated(error)) exit checks
                     end do
                  end if
               end do
            end do
         end do
         call check(error, count(out_flat /= 0.0_wp) > size(out_flat)/4, "the case must fill many classes")
      end block checks
      call set_diag_remap_flat(.true.)
      call set_diag_remap_method(REMAP_PPM)
      call state%destroy()
   end subroutine test_density_flat_matches_column

   subroutine test_density_share(error)
      !! Inside a sharing window the class depths are found once: a second field, also after a remap
      !! onto z levels, equals its own remap outside the window bit for bit, and a state changed
      !! inside the window is not seen until the window closes.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZL = 12, NB = 5
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp), allocatable :: f1(:, :, :), f2(:, :, :), ref1(:, :, :), ref2(:, :, :), a(:, :, :), z(:, :, :)
      real(wp) :: rho_tgt(NB), rmin, rmax
      integer :: m, it, n1, n2
      checks: block
         call density_case(grid, state, NZL, f1)
         n1 = size(f1, 1)
         n2 = size(f1, 2)
         it = state%multilayer%idx_temperature
         allocate (f2(n1, n2, NZL), ref1(n1, n2, NB), ref2(n1, n2, NB), a(n1, n2, NB), z(n1, n2, 3))
         f2 = 2.0_wp - f1**2
         rmin = eos_density_point(state%eos, 13.0_wp, 0.0_wp, state%vcoord%rho_ref_pressure)
         rmax = eos_density_point(state%eos, 0.0_wp, 0.6_wp, state%vcoord%rho_ref_pressure)
         do m = 1, NB
            rho_tgt(m) = rmin + (rmax - rmin)*real(m, wp)/real(NB + 1, wp)
         end do
         call remap_layer_to_density(state, rho_tgt, f1, ref1, .true.)
         call remap_layer_to_density(state, rho_tgt, f2, ref2, .false.)
         call diag_remap_share_begin()
         call remap_layer_to_density(state, rho_tgt, f1, a, .true.)
         call check(error, all(a == ref1), "first field of a window must equal its own remap")
         if (allocated(error)) exit checks
         call remap_layer_to_z(state, [5.0_wp, 40.0_wp, 90.0_wp], f1, z, .true.)
         state%multilayer%tracers(it)%c = 0.5_wp*state%multilayer%tracers(it)%c
         call remap_layer_to_density(state, rho_tgt, f2, a, .false.)
         call check(error, all(a == ref2), "second field of a window must reuse the depths")
         if (allocated(error)) exit checks
         call diag_remap_share_end()
         call remap_layer_to_density(state, rho_tgt, f2, a, .false.)
         call check(error, any(a /= ref2), "after the window the new state must be seen")
      end block checks
      call diag_remap_share_end()
      call state%destroy()
   end subroutine test_density_share

   subroutine test_depth_share(error)
      !! Fields on one depth grid share its interfaces inside a window; another grid in between, and
      !! the end of the window, make them be found again.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp), allocatable :: f1(:, :, :), f2(:, :, :), ref1(:, :, :), ref2(:, :, :)
      real(wp), allocatable :: ref_star(:, :, :), a(:, :, :)
      real(wp), parameter :: LEV(3) = [5.0_wp, 14.0_wp, 30.0_wp], STAR(3) = [8.0_wp, 20.0_wp, 40.0_wp]
      integer :: k
      checks: block
         call setup_state(grid, state)
         state%multilayer%h_layer = 10.0_wp   ! H = 30
         allocate (f1, mold=state%multilayer%h_layer)
         allocate (f2, mold=f1)
         do k = 1, size(f1, 3)
            f1(:, :, k) = real(k*k, wp)
            f2(:, :, k) = 7.0_wp - real(k, wp)
         end do
         allocate (a(size(f1, 1), size(f1, 2), 3))
         allocate (ref1, ref2, ref_star, mold=a)
         call remap_layer_to_z(state, LEV, f1, ref1, .false.)
         call remap_layer_to_z(state, LEV, f2, ref2, .false.)
         call remap_layer_to_zstar(state, STAR, f1, ref_star, .false.)
         call check(error, any(ref1 /= ref2) .and. any(ref1 /= ref_star), &
                    "the reference outputs must differ")
         if (allocated(error)) exit checks

         call diag_remap_share_begin()
         call remap_layer_to_z(state, LEV, f1, a, .false.)
         call check(error, all(a == ref1), "first field of a window must equal its own remap")
         if (allocated(error)) exit checks
         call remap_layer_to_zstar(state, STAR, f1, a, .false.)
         call check(error, all(a == ref_star), "another grid must not see the held depths")
         if (allocated(error)) exit checks
         call remap_layer_to_z(state, LEV, f1, a, .false.)
         call check(error, all(a == ref1), "the first grid must find its depths again")
         if (allocated(error)) exit checks
         call remap_layer_to_z(state, LEV, f2, a, .false.)
         call check(error, all(a == ref2), "second field on a grid must equal its own remap")
         if (allocated(error)) exit checks
         ! A 3 m column no longer reaches the second cell, so only held depths can fill it.
         state%multilayer%h_layer = 0.1_wp*state%multilayer%h_layer
         f1 = 1.0_wp
         call remap_layer_to_z(state, LEV, f1, a, .false.)
         call check(error, all(abs(a(:, :, 2) - 1.0_wp) < TOL), "a window must reuse the depths")
         if (allocated(error)) exit checks
         call diag_remap_share_end()
         call remap_layer_to_z(state, LEV, f1, a, .false.)
         call check(error, .not. any(abs(a(:, :, 2) - 1.0_wp) < TOL), &
                    "after the window the new thickness must be seen")
      end block checks
      call diag_remap_share_end()
      call state%destroy()
   end subroutine test_depth_share

   subroutine test_group_matches_single(error)
      !! Time means folded two to four at a time equal the ones remapped and folded one by one,
      !! with a leftover field, a thickness-weighted field that must stay out of the group, uneven
      !! columns, a vanished layer and output cells without water.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: one(:, :, :, :), grp(:, :, :, :)
      logical :: used
      integer :: nf

      do nf = 2, 5
         call run_group_case(nf, .false., one, used)
         call check(error,.not. used, "no group arrays without a group remap")
         if (allocated(error)) return
         call run_group_case(nf, .true., grp, used)
         call check(error, used, "the group arrays must be in use")
         if (allocated(error)) return
         call check(error, any(one == DIAG_MISSING_VALUE) .and. any(one /= DIAG_MISSING_VALUE), &
                    "the case needs cells with and without water")
         if (allocated(error)) return
         call check(error, all((one == DIAG_MISSING_VALUE) .eqv. (grp == DIAG_MISSING_VALUE)), &
                    "grouped means must mark the same cells missing")
         if (allocated(error)) return
         call check(error, all(abs(grp - one) <= 16.0_wp*epsilon(1.0_wp)*max(abs(one), 1.0_wp)), &
                    "grouped means must equal the single ones")
         if (allocated(error)) return
         call check(error, any(one(:, :, :, 1) /= one(:, :, :, 2)), "the fields must differ")
         if (allocated(error)) return
      end do
   end subroutine test_group_matches_single

   subroutine run_group_case(nf, group, means, used)
      !! Two steps of `nf` intensive depth means and an extensive one; `means` are their outputs.
      integer, intent(in) :: nf
      logical, intent(in) :: group
      real(wp), allocatable, intent(out) :: means(:, :, :, :)
      logical, intent(out) :: used
      type(hgrid_t) :: grid
      type(ocean_state_t), target :: state
      real(wp), parameter :: LEV(6) = [3.0_wp, 7.0_wp, 14.0_wp, 21.0_wp, 40.0_wp, 90.0_wp]
      character(len=2) :: tag
      integer :: i, j, k, v

      call setup_state(grid, state)
      do k = 1, NZ
         do j = 1, size(state%multilayer%h_layer, 2)
            do i = 1, size(state%multilayer%h_layer, 1)
               state%multilayer%h_layer(i, j, k) = 4.0_wp + 1.5_wp*real(i, wp) + 0.7_wp*real(j*k, wp)
               state%multilayer%tracers(state%multilayer%idx_temperature)%c(i, j, k) = &
                  real(k*k, wp) + 0.3_wp*real(i, wp)
               state%multilayer%tracers(state%multilayer%idx_salinity)%c(i, j, k) = &
                  34.0_wp + 0.1_wp*real(k + j, wp)
            end do
         end do
      end do
      state%multilayer%h_layer(2, 2, 1) = 0.0_wp
      call set_diag_mask_vanished(.true.)
      call state%diag%set_output_z_levels(LEV)
      if (group) then
         state%diag%group_remap => remap_layer_to_z
         state%diag%fold_group => fold_group_to_z
      end if
      do v = 1, nf + 1
         write (tag, "(a,i0)") "f", v
         if (mod(v, 2) == 1) then
            call state%diag%register(tag, units="1", fill=fill_temperature, n1=NX, n2=NY, n3=NZ, &
                                     output_vgrid=DIAG_VGRID_Z_FIXED, remap=remap_layer_to_z, &
                                     time_op=DIAG_OP_MEAN, dt_out=2.0_wp, is_extensive=v == nf + 1)
         else
            call state%diag%register(tag, units="1", fill=fill_salinity, n1=NX, n2=NY, n3=NZ, &
                                     output_vgrid=DIAG_VGRID_Z_FIXED, remap=remap_layer_to_z, &
                                     time_op=DIAG_OP_MEAN, dt_out=2.0_wp, is_extensive=v == nf + 1)
         end if
      end do
      call ocean_state_enter_data(state)
      used = allocated(state%diag%group)
      call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
      call state%diag%step(state, dt=1.0_wp, t=2.0_wp)
      call ocean_state_exit_data(state)
      allocate (means(NX, NY, size(LEV), nf + 1))
      do v = 1, nf + 1
         means(:, :, :, v) = state%diag%vars(v)%output_buffer
      end do
      call set_diag_mask_vanished(.false.)
      call state%destroy()
   end subroutine run_group_case

   subroutine test_density_face_split(error)
      !! A transport through a face is sorted by the water on BOTH sides (MOM6
      !! `vertically_reintegrate_field`).  Three 10 m layers, one side wholly in the light class, the
      !! other wholly in the dense one: the class boundary is at (30 + 0)/2 = 15 m, so of 56, 34, 12
      !! (surface first) the light class takes 56 + 34/2 = 73 and the dense one 29.  The remap of a
      !! cell field puts all 102 in one class.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp), allocatable :: layer_buf(:, :, :), a(:, :, :)
      real(wp), parameter :: RHO_TGT(2) = [1024.0_wp, 1026.0_wp]
      procedure(diag_remap_proc), pointer :: remap
      integer :: it, i, j
      checks: block
         call setup_state(grid, state)
         call set_uniform_TS(state, [0.0_wp, 0.0_wp, 0.0_wp])
         it = state%multilayer%idx_temperature
         allocate (layer_buf, mold=state%multilayer%h_layer)
         allocate (a(size(layer_buf, 1), size(layer_buf, 2), 2))
         layer_buf(:, :, 1) = 12.0_wp
         layer_buf(:, :, 2) = 34.0_wp
         layer_buf(:, :, 3) = 56.0_wp

         do j = 3, size(a, 2)      ! light north of the south face of row 3
            state%multilayer%tracers(it)%c(:, j, :) = 2.0_wp
         end do
         call coord_remap_proc(DIAG_VGRID_DENSITY, remap, face=DIAG_FACE_V)
         call check(error, associated(remap, remap_layer_to_density_v), "a v-face transport takes the v-face remap")
         if (allocated(error)) exit checks
         call remap(state, RHO_TGT, layer_buf, a, .true.)
         call check(error, all(abs(a(2, 3, :) - [73.0_wp, 29.0_wp]) < 1.0e-10_wp), "v face between light and dense water")
         if (allocated(error)) exit checks
         call check(error, all(abs(a(2, 4, :) - [102.0_wp, 0.0_wp]) < 1.0e-10_wp), "v face inside the light water")
         if (allocated(error)) exit checks
         call check(error, all(abs(a(2, 2, :) - [0.0_wp, 102.0_wp]) < 1.0e-10_wp), "v face inside the dense water")
         if (allocated(error)) exit checks

         state%multilayer%tracers(it)%c = 0.0_wp
         do i = 3, size(a, 1)      ! light east of the west face of column 3
            state%multilayer%tracers(it)%c(i, :, :) = 2.0_wp
         end do
         call coord_remap_proc(DIAG_VGRID_DENSITY, remap, face=DIAG_FACE_U)
         call check(error, associated(remap, remap_layer_to_density_u), "a u-face transport takes the u-face remap")
         if (allocated(error)) exit checks
         call remap(state, RHO_TGT, layer_buf, a, .true.)
         call check(error, all(abs(a(3, 2, :) - [73.0_wp, 29.0_wp]) < 1.0e-10_wp), "u face between light and dense water")
         if (allocated(error)) exit checks

         call coord_remap_proc(DIAG_VGRID_DENSITY, remap, face=DIAG_FACE_NONE)
         call check(error, associated(remap, remap_layer_to_density), "a cell field keeps the cell remap")
      end block checks
      call state%destroy()
   end subroutine test_density_face_split

   subroutine test_density_face_conserves(error)
      !! The classes of a face hold the whole transport of the face, also where a layer has vanished
      !! on one or both sides or the neighbour is land: `density_case` (inversions, vanished layers,
      !! a land column), fewer (1), comparable (5) and more (16) classes than layers.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZL = 12
      integer, parameter :: NOUT(3) = [1, 5, 16]
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp), allocatable :: f(:, :, :), a(:, :, :), b(:, :, :), rho_tgt(:)
      real(wp) :: rmin, rmax, err
      integer :: io, m, n1, n2, i, j
      checks: block
         call density_case(grid, state, NZL, f)
         n1 = size(f, 1)
         n2 = size(f, 2)
         rmin = eos_density_point(state%eos, 13.0_wp, 0.0_wp, state%vcoord%rho_ref_pressure)
         rmax = eos_density_point(state%eos, 0.0_wp, 0.6_wp, state%vcoord%rho_ref_pressure)
         do io = 1, 3
            if (allocated(a)) deallocate (a, b, rho_tgt)
            allocate (a(n1, n2, NOUT(io)), b(n1, n2, NOUT(io)), rho_tgt(NOUT(io)))
            do m = 1, NOUT(io)
               rho_tgt(m) = rmin + (rmax - rmin)*(1.2_wp*real(m, wp)/real(NOUT(io) + 1, wp) - 0.1_wp)
            end do
            call remap_layer_to_density_u(state, rho_tgt, f, a, .true.)
            call remap_layer_to_density_v(state, rho_tgt, f, b, .true.)
            err = 0.0_wp
            do j = 1, n2
               do i = 1, n1
                  err = max(err, abs(sum(a(i, j, :)) - sum(f(i, j, :))), abs(sum(b(i, j, :)) - sum(f(i, j, :))))
               end do
            end do
            call check(error, err < 1.0e-11_wp*maxval(abs(f))*real(NZL, wp), "the classes must hold the whole transport")
            if (allocated(error)) exit checks
         end do
      end block checks
      call state%destroy()
   end subroutine test_density_face_conserves

   subroutine test_flat_matches_column(error)
      !! The flat column-walk kernel (the default for PCM / PLM /
      !! PPM) against the per-column `remap_column` kernel it replaced, on
      !! columns that exercise every branch: vanished bed fillers, a
      !! vanished layer mid-column, an all-vanished (land) column, a
      !! shallow column the targets are clipped to, and a target grid with
      !! fewer (1), comparable (5) and MORE (16 > nz) cells than the source
      !! -- over the three output coordinates, intensive and extensive,
      !! with the missing-value mask on.  The two differ only by the
      !! rounding of the column total a bottom-clipped target is cut at, so
      !! the tolerance is round-off, not a physical one.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZL = 12
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp), allocatable :: layer_buf(:, :, :), out_flat(:, :, :), out_col(:, :, :)
      real(wp), allocatable :: levels(:)
      integer, parameter :: METHODS(3) = [REMAP_PCM, REMAP_PLM, REMAP_PPM]
      integer, parameter :: NOUT(3) = [1, 5, 16]
      integer :: n1, n2, i, j, k, im, io, ic, ie, m
      real(wp) :: scale
      logical :: ext
      checks: block
         call grid%init(NX, NY, 1, DX, DX)
         state%multilayer%nz_ml = NZL
         call state%init(grid)
         n1 = size(state%multilayer%h_layer, 1)
         n2 = size(state%multilayer%h_layer, 2)
         allocate (layer_buf(n1, n2, NZL))
         do k = 1, NZL
            do j = 1, n2
               do i = 1, n1
                  ! bottom-up: thick at depth, thin near the surface, never uniform
                  state%multilayer%h_layer(i, j, k) = &
                     (2.0_wp + 3.0_wp*real(NZL - k, wp))*(1.0_wp + 0.11_wp*real(mod(i + 2*j + k, 5), wp))
                  ! non-monotone so the limiter, the extremum flatten and both
                  ! overshoot branches all fire
                  layer_buf(i, j, k) = 4.0_wp + 1.7_wp*real(k, wp) &
                                       + 3.0_wp*sin(1.3_wp*real(k + i, wp) + 0.7_wp*real(j, wp))
                  if (k <= mod(i + j, 4)) state%multilayer%h_layer(i, j, k) = 0.5_wp*H_VANISHED
               end do
            end do
         end do
         state%multilayer%h_layer(2, 2, 7) = 0.0_wp                 ! vanished mid-column
         state%multilayer%h_layer(3, 2, :) = 0.0_wp                 ! land column
         state%multilayer%h_layer(1, 3, 1:NZL - 2) = 0.0_wp         ! shallow: two live layers
         scale = maxval(abs(layer_buf))*maxval(state%multilayer%h_layer)

         call set_diag_mask_vanished(.true.)
         do im = 1, 3
            call set_diag_remap_method(METHODS(im))
            do io = 1, 3
               if (allocated(levels)) deallocate (levels, out_flat, out_col)
               allocate (levels(NOUT(io)), out_flat(n1, n2, NOUT(io)), out_col(n1, n2, NOUT(io)))
               do ic = 1, 3
                  do m = 1, NOUT(io)
                     if (ic == 2) then    ! sigma: cumulative fractions
                        levels(m) = (real(m, wp)/real(NOUT(io), wp))**2
                     else                 ! z / z*: depths, deepest below most columns
                        levels(m) = 260.0_wp*(real(m, wp)/real(NOUT(io), wp))**1.5_wp
                     end if
                  end do
                  do ie = 1, 2
                     ext = (ie == 2)
                     out_flat = -1.0_wp
                     out_col = -2.0_wp
                     call set_diag_remap_flat(.true.)
                     call remap_one(ic, state, levels, layer_buf, out_flat, ext)
                     call set_diag_remap_flat(.false.)
                     call remap_one(ic, state, levels, layer_buf, out_col, ext)
                     call check(error, maxval(abs(out_flat - out_col)) <= 1.0e-11_wp*scale, &
                                "flat diagnostic remap must match the per-column kernel")
                     if (allocated(error)) exit checks
                     call check(error, any(out_flat == DIAG_MISSING_VALUE) .and. &
                                any(out_flat /= DIAG_MISSING_VALUE), &
                                "case must hold both masked and live target cells")
                     if (allocated(error)) exit checks
                  end do
               end do
            end do
         end do
      end block checks
      call set_diag_remap_flat(.true.)        ! restore module state for other tests
      call set_diag_mask_vanished(.false.)
      call set_diag_remap_method(REMAP_PPM)
      call state%destroy()
   contains
      subroutine remap_one(icoord, st, lev, buf, out, is_ext)
         integer, intent(in) :: icoord
         type(ocean_state_t), intent(in) :: st
         real(wp), intent(in) :: lev(:), buf(:, :, :)
         real(wp), intent(inout) :: out(:, :, :)
         logical, intent(in) :: is_ext
         select case (icoord)
         case (1)
            call remap_layer_to_z(st, lev, buf, out, is_ext)
         case (2)
            call remap_layer_to_sigma(st, lev, buf, out, is_ext)
         case default
            call remap_layer_to_zstar(st, lev, buf, out, is_ext)
         end select
      end subroutine remap_one
   end subroutine test_flat_matches_column

   subroutine test_deep_nwork(error)
      !! The per-column remaps on a 150-layer source and MORE output cells
      !! (200 z levels, 160 density bins) than layers: no compile-time bound
      !! on either.  PPM_H4 (which only the per-column kernel serves) and
      !! the forced per-column PPM path, intensive and extensive, plus the
      !! density remap: 1, 7 and the default workers agree bitwise, and the
      !! extensive remaps keep every column's sum.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZL = 150, NZO = 200, NRHO = 160
      integer, parameter :: NW(3) = [0, 1, 7]
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp), allocatable :: layer_buf(:, :, :), lev(:), rho(:)
      real(wp), allocatable :: oz(:, :, :, :), od(:, :, :, :)
      integer :: n1, n2, i, j, k, iw, ie, im, it, is_
      real(wp) :: worst
      checks: block
         call grid%init(NX, NY, 1, DX, DX)
         state%multilayer%nz_ml = NZL
         call state%init(grid)
         state%eos%rho0 = 1025.0_wp
         state%eos%alpha_T = 1.0_wp
         state%eos%beta_S = 0.0_wp
         state%eos%T_ref = 0.0_wp
         state%eos%S_ref = 0.0_wp
         it = state%multilayer%idx_temperature
         is_ = state%multilayer%idx_salinity
         n1 = size(state%multilayer%h_layer, 1)
         n2 = size(state%multilayer%h_layer, 2)
         allocate (layer_buf(n1, n2, NZL), lev(NZO), rho(NRHO))
         do k = 1, NZL
            do j = 1, n2
               do i = 1, n1
                  state%multilayer%h_layer(i, j, k) = 4.0_wp*(1.0_wp + 0.2_wp*real(mod(i + 2*j + k, 5), wp))
                  if (mod(k + i, 37) == 3) state%multilayer%h_layer(i, j, k) = 0.5_wp*H_VANISHED
                  ! warm (light) at the surface k = NZL
                  state%multilayer%tracers(it)%c(i, j, k) = 0.02_wp*real(k, wp) + 0.1_wp*real(i, wp)
                  state%multilayer%tracers(is_)%c(i, j, k) = 0.0_wp
                  layer_buf(i, j, k) = 3.0_wp + real(mod(5*k + i + j, 11), wp)
               end do
            end do
         end do
         do k = 1, NZO
            lev(k) = 6.0_wp*real(k, wp)       ! to 1200 m, below every column: clipped targets
         end do
         do k = 1, NRHO
            rho(k) = 1025.0_wp - 3.6_wp + 0.025_wp*real(k, wp)
         end do
         allocate (oz(n1, n2, NZO, size(NW)), od(n1, n2, NRHO, size(NW)))
         call set_diag_remap_flat(.false.)
         do ie = 1, 2
            do im = 1, 2
               call set_diag_remap_method(merge(REMAP_PPM_H4, REMAP_PPM, im == 1))
               do iw = 1, size(NW)
                  call set_diag_col_nwork(NW(iw))
                  call remap_layer_to_z(state, lev, layer_buf, oz(:, :, :, iw), ie == 2)
                  call remap_layer_to_density(state, rho, layer_buf, od(:, :, :, iw), ie == 2)
               end do
               call set_diag_col_nwork(0)
               call check(error, all(oz(:, :, :, 2) == oz(:, :, :, 1)) .and. &
                          all(oz(:, :, :, 3) == oz(:, :, :, 1)) .and. &
                          all(od(:, :, :, 2) == od(:, :, :, 1)) .and. &
                          all(od(:, :, :, 3) == od(:, :, :, 1)), &
                          "deep: the diagnostic remaps must not depend on the worker count")
               if (allocated(error)) exit checks
               if (ie == 2) then
                  worst = 0.0_wp
                  do j = 1, n2
                     do i = 1, n1
                        worst = max(worst, abs(sum(oz(i, j, :, 1)) - sum(layer_buf(i, j, :), &
                                                                         mask=state%multilayer%h_layer(i, j, :) > H_VANISHED)) &
                                    /sum(layer_buf(i, j, :)))
                        worst = max(worst, abs(sum(od(i, j, :, 1)) - sum(layer_buf(i, j, :), &
                                                                         mask=state%multilayer%h_layer(i, j, :) > H_VANISHED)) &
                                    /sum(layer_buf(i, j, :)))
                     end do
                  end do
                  call check(error, worst <= 1.0e-12_wp, &
                             "deep: the extensive remaps must keep every column's sum")
                  if (allocated(error)) exit checks
               end if
            end do
         end do
      end block checks
      call set_diag_col_nwork(0)
      call set_diag_remap_flat(.true.)
      call set_diag_remap_method(REMAP_PPM)
      call state%destroy()
   end subroutine test_deep_nwork

   subroutine test_on_device(error)
      !! Register a Z_FIXED and a DENSITY temperature diagnostic, fire both
      !! through `step` under enter_data (device pipeline), confirm finite
      !! output + that the conservative z-remap preserved the column
      !! integral end-to-end.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp), parameter :: Z_IFACE(3) = [10.0_wp, 20.0_wp, 30.0_wp]
      real(wp), parameter :: RHO_TGT(2) = [1023.5_wp, 1024.5_wp]
      integer :: iz, ird, iv
      real(wp) :: out_int
      checks: block
         call setup_state(grid, state)
         call set_uniform_TS(state, [0.0_wp, 1.0_wp, 2.0_wp])

         call state%diag%set_output_z_levels(Z_IFACE)
         call state%diag%set_output_density_levels(RHO_TGT)
         call state%diag%register("T_z", units="degC", fill=fill_temperature, &
                                  n1=NX, n2=NY, n3=NZ, &
                                  output_vgrid=DIAG_VGRID_Z_FIXED, &
                                  remap=remap_layer_to_z, &
                                  time_op=DIAG_OP_INSTANT, dt_out=1.0_wp)
         call state%diag%register("T_rho", units="degC", fill=fill_temperature, &
                                  n1=NX, n2=NY, n3=NZ, &
                                  output_vgrid=DIAG_VGRID_DENSITY, &
                                  remap=remap_layer_to_density, &
                                  time_op=DIAG_OP_INSTANT, dt_out=1.0_wp)

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=2.0_wp, t=2.0_wp)
         call ocean_state_exit_data(state)

         iz = 0
         ird = 0
         do iv = 1, state%diag%nvars
            if (state%diag%vars(iv)%name == "T_z") iz = iv
            if (state%diag%vars(iv)%name == "T_rho") ird = iv
         end do
         call check(error, iz > 0 .and. ird > 0, "both diags must register")
         if (allocated(error)) exit checks

         call check(error, size(state%diag%vars(iz)%output_buffer, 3) == 3, &
                    "z output_buffer should have nz_out=3")
         if (allocated(error)) exit checks
         call check(error, size(state%diag%vars(ird)%output_buffer, 3) == 2, &
                    "density output_buffer should have n_rho_out=2")
         if (allocated(error)) exit checks

         call check(error, all(ieee_is_finite_buf(state%diag%vars(iz)%output_buffer)), &
                    "z remap output must be finite")
         if (allocated(error)) exit checks
         call check(error, all(ieee_is_finite_buf(state%diag%vars(ird)%output_buffer)), &
                    "density remap output must be finite")
         if (allocated(error)) exit checks

         ! z grid spans the column (H=30) at 10/20/30 ⇒ intensive integral
         ! of T = (0+1+2)*10 = 30 must be preserved.
         out_int = sum(state%diag%vars(iz)%output_buffer(2, 2, :)*10.0_wp)
         call check(error, abs(out_int - 30.0_wp) < 1.0e-7_wp, &
                    "device z remap should preserve the T column integral (30)")
      end block checks
      call state%destroy()
   end subroutine test_on_device

   subroutine test_dispatch_extensive(error)
      !! The manager's `fill_and_remap` forwards `diag_var_t%is_extensive` to
      !! the remap proc (B1 wiring): an extensive-registered z diag takes the
      !! conservative-redistribution path, giving a DIFFERENT result from the
      !! intensive-averaged one for the same fill on a non-uniform profile —
      !! proving the flag drives dispatch, not just metadata.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      ! MISALIGNED target (2 cells over 3×10 m source layers): cell [0,15]
      ! straddles layers, so intensive (weighted average) and extensive
      ! (conservative redistribution) give genuinely different results — an
      ! aligned grid would make them coincide and the test vacuous.
      real(wp), parameter :: Z_IFACE(2) = [15.0_wp, 30.0_wp]
      integer :: i_int, i_ext, iv
      real(wp) :: dmax
      checks: block
         call setup_state(grid, state)
         call set_uniform_TS(state, [0.0_wp, 1.0_wp, 2.0_wp])
         call state%diag%set_output_z_levels(Z_IFACE)
         call state%diag%register("T_int", units="degC", fill=fill_temperature, &
                                  n1=NX, n2=NY, n3=NZ, &
                                  output_vgrid=DIAG_VGRID_Z_FIXED, &
                                  remap=remap_layer_to_z, is_extensive=.false., &
                                  time_op=DIAG_OP_INSTANT, dt_out=1.0_wp)
         call state%diag%register("T_ext", units="degC", fill=fill_temperature, &
                                  n1=NX, n2=NY, n3=NZ, &
                                  output_vgrid=DIAG_VGRID_Z_FIXED, &
                                  remap=remap_layer_to_z, is_extensive=.true., &
                                  time_op=DIAG_OP_INSTANT, dt_out=1.0_wp)
         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=2.0_wp, t=2.0_wp)
         call ocean_state_exit_data(state)
         i_int = 0
         i_ext = 0
         do iv = 1, state%diag%nvars
            if (state%diag%vars(iv)%name == "T_int") i_int = iv
            if (state%diag%vars(iv)%name == "T_ext") i_ext = iv
         end do
         call check(error, i_int > 0 .and. i_ext > 0, "both diags must register")
         if (allocated(error)) exit checks
         call check(error, all(ieee_is_finite_buf(state%diag%vars(i_ext)%output_buffer)), &
                    "extensive remap output must be finite")
         if (allocated(error)) exit checks
         ! Non-uniform T (0,1,2): intensive average /= extensive redistribute,
         ! so the flag MUST change the result if dispatch honours it.
         dmax = maxval(abs(state%diag%vars(i_int)%output_buffer &
                           - state%diag%vars(i_ext)%output_buffer))
         call check(error, dmax > 1.0e-6_wp, &
                    "is_extensive must route to a different remap (intensive /= extensive)")
      end block checks
      call state%destroy()
   end subroutine test_dispatch_extensive

   subroutine test_density_vgrid_from_namelist(error)
      !! PR-9 §9.4 (input-reachability half — the numerics are covered
      !! by `diag_remap_density_bins`/`_conserves` above, which predate
      !! this PR).  Proves the "density" `[ocean.diag] vgrid` string
      !! now reaches the SAME remap procedure the state-level API uses:
      !!   1. `diag_vgrid_from_name("density")` (driver) -> DIAG_VGRID_DENSITY
      !!   2. `coord_remap_proc(DIAG_VGRID_DENSITY, ...)` -> remap_layer_to_density
      !!   3. `parse_diag_spec("temperature:density")` -> the same coord tag.
      !! Before this PR neither (1) nor (3) existed: `diag_vgrid_from_name`
      !! had no "density" case (silent fallback to LAYER) and the `:coord`
      !! attribute parser rejected `:density` outright.
      type(error_type), allocatable, intent(out) :: error
      procedure(diag_remap_proc), pointer :: remap
      type(diag_spec_t), allocatable :: s(:)
      integer :: vgrid
      checks: block
         vgrid = diag_vgrid_from_name("density")
         call check(error, vgrid == DIAG_VGRID_DENSITY, &
                    "diag_vgrid_from_name('density') must yield DIAG_VGRID_DENSITY")
         if (allocated(error)) exit checks

         call coord_remap_proc(vgrid, remap)
         call check(error, associated(remap, remap_layer_to_density), &
                    "coord_remap_proc(DIAG_VGRID_DENSITY) must yield remap_layer_to_density")
         if (allocated(error)) exit checks

         ! Sanity: an unrelated name still falls back to LAYER (no remap),
         ! so the new case did not widen the default.
         call check(error, diag_vgrid_from_name("not-a-real-vgrid") == DIAG_VGRID_LAYER, &
                    "unknown vgrid name must still fall back to LAYER")
         if (allocated(error)) exit checks

         s = parse_diag_spec("temperature:density")
         call check(error, s(1)%coord == DIAG_VGRID_DENSITY, &
                    "parse_diag_spec('temperature:density') must set coord=DIAG_VGRID_DENSITY")
      end block checks
   end subroutine test_density_vgrid_from_namelist

   pure elemental function ieee_is_finite_buf(x) result(ok)
      !! Local finite check (avoids importing ieee_arithmetic just for the
      !! buffer scan).  A value is finite iff it equals itself and its
      !! magnitude is below huge.
      real(wp), intent(in) :: x
      logical :: ok
      ok = (x == x) .and. (abs(x) < huge(1.0_wp))
   end function ieee_is_finite_buf

   ! ------------------------------------------------------------------
   ! Vanished source layers carry zero weight
   ! ------------------------------------------------------------------

   subroutine vanish_bed_layer(state)
      !! Make the bed layer (k=1) an inert filler everywhere: thickness ON
      !! the marker.  The stored concentration is left at its stale value --
      !! a filler carries no content and keeps its last c -- so the zero
      !! weight must come from the thickness gate, not from a zeroed c.
      type(ocean_state_t), intent(inout) :: state
      state%multilayer%h_layer(:, :, 1) = H_VANISHED
   end subroutine vanish_bed_layer

   subroutine test_vanished_zero_weight(error)
      !! A vanished source layer enters the output-coordinate remap with
      !! ZERO WEIGHT, not with its (missing) value.  The temperature fill
      !! reports it as NaN — correctly — and the donor-cell remap used to
      !! read that NaN as data, smearing it over every target cell of the
      !! column, so a whole water column vanished from the z / sigma / z*
      !! output because of 1.5e-4 m of filler under it.  Source (bottom-up):
      !! filler, T=1 (10 m), T=2 (10 m surface).  PCM onto [0,10],[10,20],
      !! [20,30]: the live water reads exactly 2 and 1; the cell below the
      !! live column total overlaps no water and reads the legacy 0 (mask
      !! off).  The PPM z / sigma / z* remaps must all stay finite.
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 3)
      real(wp), parameter :: Z_IFACE(3) = [10.0_wp, 20.0_wp, 30.0_wp]
      real(wp), parameter :: SIG(3) = [0.25_wp, 0.5_wp, 1.0_wp]
      checks: block
         call setup_state(grid, state)
         call set_uniform_TS(state, [0.0_wp, 1.0_wp, 2.0_wp])
         call vanish_bed_layer(state)
         call fill_temperature(state, layer_buf)
         call check(error,.not. ieee_is_finite(layer_buf(2, 2, 1)), &
                    "precondition: the fill reports the filler as missing (NaN)")
         if (allocated(error)) exit checks

         call set_diag_remap_method(REMAP_PCM)
         call remap_layer_to_z(state, Z_IFACE, layer_buf, out_buf, .false.)
         call check(error, all(ieee_is_finite(out_buf)), &
                    "z remap: a vanished source layer must not poison the column")
         if (allocated(error)) exit checks
         call check(error, abs(out_buf(2, 2, 1) - 2.0_wp) < TOL .and. &
                    abs(out_buf(2, 2, 2) - 1.0_wp) < TOL, &
                    "z remap (PCM): live water must read 2 / 1")
         if (allocated(error)) exit checks
         call check(error, abs(out_buf(2, 2, 3)) < TOL, &
                    "z remap: a target below the live column reads the mask-off 0")
         if (allocated(error)) exit checks

         call set_diag_remap_method(REMAP_PPM)
         call remap_layer_to_z(state, Z_IFACE, layer_buf, out_buf, .false.)
         call check(error, all(ieee_is_finite(out_buf)), "z remap (PPM) must stay finite")
         if (allocated(error)) exit checks
         ! Column integral of the live water (2·10 + 1·10) is preserved.
         call check(error, abs(10.0_wp*(out_buf(2, 2, 1) + out_buf(2, 2, 2)) - 30.0_wp) &
                    < 1.0e-8_wp, "z remap (PPM) must conserve the live-water integral")
         if (allocated(error)) exit checks
         call remap_layer_to_sigma(state, SIG, layer_buf, out_buf, .false.)
         call check(error, all(ieee_is_finite(out_buf)), "sigma remap must stay finite")
         if (allocated(error)) exit checks
         call remap_layer_to_zstar(state, Z_IFACE, layer_buf, out_buf, .false.)
         call check(error, all(ieee_is_finite(out_buf)), "z* remap must stay finite")
      end block checks
      call set_diag_remap_method(REMAP_PPM)   ! restore the production default
      call state%destroy()
   end subroutine test_vanished_zero_weight

   subroutine test_density_vanished_zero_weight(error)
      !! Density-space twin of `test_vanished_zero_weight`.  Live water:
      !! T=2 (rho 1023, surface) over T=1 (rho 1024); the bed filler holds
      !! no content, so its EOS density from the zero concentration would
      !! be 1025 — denser than anything real — and its temperature value
      !! is NaN.  Both must be invisible: the lightest bin holds the
      !! surface water exactly, the dense bin the T=1 water, all finite.
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: layer_buf(NX, NY, NZ), out_buf(NX, NY, 2)
      real(wp), parameter :: RHO_TGT(2) = [1023.5_wp, 1024.5_wp]
      checks: block
         call setup_state(grid, state)
         call set_uniform_TS(state, [0.0_wp, 1.0_wp, 2.0_wp])
         call vanish_bed_layer(state)
         call fill_temperature(state, layer_buf)
         call remap_layer_to_density(state, RHO_TGT, layer_buf, out_buf, .false.)
         call check(error, all(ieee_is_finite(out_buf)), &
                    "density remap: a vanished source layer must not poison the column")
         if (allocated(error)) exit checks
         call check(error, abs(out_buf(2, 2, 1) - 2.0_wp) < 1.0e-9_wp, &
                    "density remap: the lightest bin holds the surface water (2.0)")
         if (allocated(error)) exit checks
         call check(error, abs(out_buf(2, 2, 2) - 1.0_wp) < 1.0e-9_wp, &
                    "density remap: the dense bin holds only live T=1 water")
      end block checks
      call state%destroy()
   end subroutine test_density_vanished_zero_weight

end module test_ocean_diag_remap
