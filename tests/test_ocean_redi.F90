!> Golden-vector tests for the Redi continuous neutral-surface sweep (R1).
!!
!! Reproduces the MOM6 `ndiff_unit_tests_continuous` fixtures for the
!! neutral-surface construction (Redi 1982; Griffies et al. 1998)
!! to ~1e-12:
!!   * `redi_interface_scalar` PPM edge reconstruction (line ~2657);
!!   * `redi_interpolate_position` (lines ~2662-2682);
!!   * `redi_neutral_positions_continuous` — identical / slightly-cooler /
!!     no-overlap column pairs (lines ~2684-2779).
!!
!! INDEXING: R1 is transcribed TOP-DOWN (faithful to MOM6, k=1 = surface), so
!! the golden vectors are used AS-IS with no k-flip.  The bottom-up flip is
!! deferred to R2's flux-kernel caller (see rdb_ocean_redi module header).  The
!! transcribed `find_neutral_surface_positions_continuous` fixtures pass T/S as
!! INTERFACE arrays (nk+1) directly; PoL/PoR are fractional, KoL/KoR are layer
!! indices, hEff has 2*nk+1 entries.
module test_ocean_redi
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_load_tracers, only: ocean_load_tracers_register, ocean_load_tracers_seed
   use rdb_eos, only: eos_t, EOS_VARIANT_LINEAR
   use rdb_ocean_redi, only: redi_interface_scalar, redi_interpolate_position, &
                             redi_neutral_positions_continuous, &
                             ocean_redi_t, redi_calc_coeffs, redi_apply_flux, &
                             redi_max_cell_cfl, redi_limit_coef, redi_cfl_is_usable, &
                             redi_iteration_count, REDI_N_ITT_WARN
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite
   use rdb_decomp, only: decomp_t, decomp_init
   use rdb_ocean_halo, only: ocean_halo_init, ocean_halo_destroy, ocean_halo_centre
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, ocean_bc_state_init, &
                                       OBC_PERIODIC
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   implicit none
   private

   public :: collect_ocean_redi_tests

   real(wp), parameter :: TOL = 1.0e-12_wp
#ifdef RDB_GPU_OFFLOAD
   real(wp), parameter :: REF_REL_TOL = 1.0e-13_wp
      !! Fast path vs the reference kernels, relative to each field's max: the
      !! device build contracts FMAs, and the two are different kernels, so they
      !! may round apart by an ulp (measured on V100: one cell, 1.4e-16 relative).
#else
   real(wp), parameter :: REF_REL_TOL = 0.0_wp
      !! Fast path vs the reference kernels: bitwise on CPU (FMA contraction off).
#endif
   integer, parameter :: NGHOST = 1
   real(wp), parameter :: RHO0 = 1025.0_wp
   real(wp), parameter :: T0 = 10.0_wp, S0 = 35.0_wp
   real(wp), parameter :: ALPHA_T = 0.2_wp     ! kg/m^3/degC
   real(wp), parameter :: BETA_S = 0.78_wp     ! kg/m^3/PSU
   real(wp), parameter :: DT = 1800.0_wp
   logical :: comm_inited = .false.
   integer :: fast_batch = 0
      !! 0: the reference per-tracer kernels; > 0: the engine's fast path (`init(enable_speed)`)
      !! with `tracer_batch = fast_batch`.  Set by the `*_fast` wrappers and `batch_run`.

contains

   subroutine collect_ocean_redi_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("redi_kept_flux_closes_columns", test_kept_flux), &
                  new_unittest("redi_interface_scalar_ppm", test_interface_scalar), &
                  new_unittest("redi_interface_scalar_deep_column", test_interface_scalar_deep), &
                  new_unittest("redi_interpolate_position", test_interpolate_position), &
                  new_unittest("redi_positions_identical", test_positions_identical), &
                  new_unittest("redi_positions_cooler", test_positions_cooler), &
                  new_unittest("redi_positions_no_overlap", test_positions_no_overlap), &
                  new_unittest("redi_flux_conserves", test_flux_conserves), &
                  new_unittest("redi_along_isopycnal_zero", test_along_isopycnal_zero), &
                  new_unittest("redi_cross_isopycnal_downgradient", test_cross_downgradient), &
                  new_unittest("redi_varmix_khtr_consumed", test_varmix_khtr), &
                  new_unittest("redi_wall_no_leak", test_wall_no_leak), &
                  new_unittest("redi_cfl_iteration_count", test_cfl_iteration_count), &
                  new_unittest("redi_cfl_nonfinite_refused", test_cfl_nonfinite_refused), &
                  new_unittest("redi_cfl_local_limit", test_cfl_local_limit), &
                  new_unittest("redi_cfl_subcycle_equivalence", test_cfl_subcycle_equiv), &
                  new_unittest("redi_cfl_subcycle_conserves", test_cfl_subcycle_conserves), &
                  new_unittest("redi_cfl_subcycle_stability", test_cfl_subcycle_stability), &
                  new_unittest("redi_nwork_invariance", test_nwork_invariance), &
                  new_unittest("redi_deep_column", test_deep_column), &
                  new_unittest("redi_fast_flux_conserves", test_flux_conserves_fast), &
                  new_unittest("redi_fast_along_isopycnal_zero", test_along_isopycnal_zero_fast), &
                  new_unittest("redi_fast_cross_isopycnal_downgradient", test_cross_downgradient_fast), &
                  new_unittest("redi_fast_wall_no_leak", test_wall_no_leak_fast), &
                  new_unittest("redi_fast_batch_equals_reference", test_fast_batch_equiv) &
                  ]
   end subroutine collect_ocean_redi_tests

   ! --------------------------------------------------------------------------
   ! No along-isopycnal flux crosses a no-normal-flow WALL: a cross-gradient
   ! tracer in a closed basin (no `bc` => all edges WALL) must conserve its
   ! PHYSICAL-domain content to round-off.  Before the wall closure the flux
   ! crossed the physical-boundary faces into the ghost halo — the full-array
   ! sum stayed closed but the physical domain drifted (the benchmark_ALE
   ! full-5 heat-leak signature).
   ! --------------------------------------------------------------------------
   subroutine test_wall_no_leak(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 6, NY = 5, NZ = 8, NSTEP = 40
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp, GZ = 0.02_wp
      real(wp), parameter :: GX = 5.0e-4_wp   ! x-tilt of T => tilted isopycnals
      real(wp) :: z_c, x_c, t_val, pt0, pt1, pchange
      real(wp), allocatable :: t_before(:, :, :)
      integer :: i, j, k, ni, nj, i0, i1, j0, j1, step
      checks: block
         call make_grid(grid, NX, NY, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=100.0_wp)
         call make_eos(eos)
         ni = grid%nx_total
         nj = grid%ny_total
         ms%h_layer = DZ
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp
         ! Stratified T tilted in x => sloping isopycnals => STRONG
         ! along-isopycnal Redi flux (incl. across the physical-wall faces).
         ! S uniform (its content is the closed-wall invariant we check).
         do k = 1, NZ
            z_c = (real(k, wp) - 0.5_wp)*DZ
            do j = 1, nj
               do i = 1, ni
                  x_c = real(i, wp)*DX
                  t_val = T0 + GZ*z_c + GX*x_c
                  ms%tracers(ms%idx_temperature)%c(i, j, k) = t_val
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = S0
               end do
            end do
         end do
         ! PHYSICAL interior (exclude ghosts).
         i0 = grid%nghost + 1
         i1 = grid%nghost + grid%nx_phys
         j0 = grid%nghost + 1
         j1 = grid%nghost + grid%ny_phys
         pt0 = sum(ms%tracers(ms%idx_temperature)%c(i0:i1, j0:j1, :))
         allocate (t_before, source=ms%tracers(ms%idx_temperature)%c)

         call map_in(ms, metrics, grid, rd, eos)
         ! Accumulate the leak over many steps (no bc => closed walls).
         do step = 1, NSTEP
            call run_redi(grid, metrics, eos, rd, ms)
         end do
         call map_out(ms, metrics, rd)

         pt1 = sum(ms%tracers(ms%idx_temperature)%c(i0:i1, j0:j1, :))
         ! Non-triviality: the along-isopycnal flux genuinely redistributed T
         ! within the physical domain (else conservation is vacuous).
         pchange = maxval(abs(ms%tracers(ms%idx_temperature)%c(i0:i1, j0:j1, :) &
                              - t_before(i0:i1, j0:j1, :)))
         deallocate (t_before)
         call check(error, abs(pt1 - pt0) < 1.0e-11_wp*abs(pt0), &
                    "Redi must conserve PHYSICAL-domain Sum(h*T) over "// &
                    "many steps (no flux through closed walls)")
         if (allocated(error)) exit checks
         call check(error, pchange > 1.0e-6_wp, "Redi flux must be active (non-trivial)")
      end block checks
      call rd%destroy()
      call ms%destroy()
   end subroutine test_wall_no_leak

   ! --------------------------------------------------------------------------
   ! MOM6 line ~2657:
   !   call interface_scalar(4, (/10.,10.,10.,10./), (/24.,18.,12.,6./), Tio, 2, h_neglect)
   !   test_data1d(v,5, Tio, (/24.,22.,15.,8.,6./), 'Linear profile, PPM interface temperatures')
   ! --------------------------------------------------------------------------
   subroutine test_interface_scalar(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NK = 4
      real(wp) :: h(NK), tr(NK), edge(NK + 1)
      real(wp) :: expect(NK + 1)

      h = [10.0_wp, 10.0_wp, 10.0_wp, 10.0_wp]
      tr = [24.0_wp, 18.0_wp, 12.0_wp, 6.0_wp]
      expect = [24.0_wp, 22.0_wp, 15.0_wp, 8.0_wp, 6.0_wp]

      call redi_interface_scalar(NK, h, tr, edge)
      call check(error, maxval(abs(edge - expect)) < TOL, &
                 "PPM interface scalar reconstruction mismatch")
   end subroutine test_interface_scalar

   subroutine test_interface_scalar_deep(error)
      !! 300 layers (no compile-time bound on nz): a linear profile on uniform
      !! layers is reconstructed exactly at every interface whose stencil is
      !! complete (`3..nk-1`); the outer two edges take the end layers' values
      !! (zero boundary slope), as in the 4-layer case above.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NK = 300
      real(wp) :: h(NK), tr(NK), edge(NK + 1), expect(NK + 1)
      integer :: k

      h = 10.0_wp
      do k = 1, NK
         tr(k) = 30.0_wp - 0.05_wp*real(k, wp)
      end do
      do k = 1, NK + 1
         expect(k) = 30.0_wp - 0.05_wp*(real(k, wp) - 0.5_wp)
      end do
      call redi_interface_scalar(NK, h, tr, edge)
      call check(error, maxval(abs(edge(3:NK - 1) - expect(3:NK - 1))) < 1.0e-10_wp, &
                 "deep: PPM interface scalar must be exact for a linear profile")
      if (allocated(error)) return
      call check(error, edge(1) == tr(1) .and. edge(NK + 1) == tr(NK), &
                 "deep: the outer edges must take the end layers' values")
   end subroutine test_interface_scalar_deep

   ! Cases from MOM6's `test_ifndp(v, dRhoNeg, Pneg, dRhoPos, Ppos, Ptrue)`,
   ! as (v, dRhoNeg, Pneg, dRhoPos, Ppos) -> Ptrue:
   !   (-1,0,1,1) -> 0.5 mid-point;  (0,0,1,1) -> 0 bottom;  (0.1,0,1.1,1) -> 0 below
   !   (-1,0,0,1) -> 1 top;  (-1,0,-0.1,1) -> 1 above;  (-1,0,3,1) -> 0.25;  (-3,0,1,1) -> 0.75
   !   (1,0,1,1) -> 0 dRho=0 below;  (-1,0,-1,1) -> 1 dRho=0 above
   !   (0,0,0,1) -> 0.5 dRho=0 mid;  (-2,.5,5,.5) -> 0.5 dP=0
   subroutine test_interpolate_position(error)
      type(error_type), allocatable, intent(out) :: error

      call chk(error, redi_interpolate_position(-1.0_wp, 0.0_wp, 1.0_wp, 1.0_wp), 0.5_wp, "mid-point")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(0.0_wp, 0.0_wp, 1.0_wp, 1.0_wp), 0.0_wp, "bottom")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(0.1_wp, 0.0_wp, 1.1_wp, 1.0_wp), 0.0_wp, "below")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(-1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp), 1.0_wp, "top")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(-1.0_wp, 0.0_wp, -0.1_wp, 1.0_wp), 1.0_wp, "above")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(-1.0_wp, 0.0_wp, 3.0_wp, 1.0_wp), 0.25_wp, "1/4")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(-3.0_wp, 0.0_wp, 1.0_wp, 1.0_wp), 0.75_wp, "3/4")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(1.0_wp, 0.0_wp, 1.0_wp, 1.0_wp), 0.0_wp, "dRho=0 below")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(-1.0_wp, 0.0_wp, -1.0_wp, 1.0_wp), 1.0_wp, "dRho=0 above")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp), 0.5_wp, "dRho=0 mid")
      if (allocated(error)) return
      call chk(error, redi_interpolate_position(-2.0_wp, 0.5_wp, 5.0_wp, 0.5_wp), 0.5_wp, "dP=0")
   end subroutine test_interpolate_position

   ! --------------------------------------------------------------------------
   ! MOM6 lines ~2684-2697 'Identical columns':
   !   nk=3, Pl=Pr=(0,10,20,30), Tl=Tr=(22,18,14,10), Sl=Sr=0,
   !   dRdT=-1, dRdS=1 (both columns)
   !   KoL=(1,1,2,2,3,3,3,3) KoR=(1,1,2,2,3,3,3,3)
   !   pL=pR=(0,0,0,0,0,0,1,1)  hEff=(0,10,0,10,0,10,0)
   ! --------------------------------------------------------------------------
   subroutine test_positions_identical(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NK = 3
      real(wp) :: P(NK + 1), T(NK + 1), S(NK + 1), dRdT(NK + 1), dRdS(NK + 1)
      real(wp) :: PoL(2*NK + 2), PoR(2*NK + 2), hEff(2*NK + 1)
      integer :: KoL(2*NK + 2), KoR(2*NK + 2)

      P = [0.0_wp, 10.0_wp, 20.0_wp, 30.0_wp]
      T = [22.0_wp, 18.0_wp, 14.0_wp, 10.0_wp]
      S = 0.0_wp
      dRdT = -1.0_wp
      dRdS = 1.0_wp

      call redi_neutral_positions_continuous(NK, P, T, S, dRdT, dRdS, &
                                             P, T, S, dRdT, dRdS, &
                                             PoL, PoR, KoL, KoR, hEff)

      call check(error, all(KoL == [1, 1, 2, 2, 3, 3, 3, 3]), "identical KoL")
      if (allocated(error)) return
      call check(error, all(KoR == [1, 1, 2, 2, 3, 3, 3, 3]), "identical KoR")
      if (allocated(error)) return
      call check(error, maxval(abs(PoL - [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 1.0_wp])) < TOL, &
                 "identical PoL")
      if (allocated(error)) return
      call check(error, maxval(abs(PoR - [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 1.0_wp])) < TOL, &
                 "identical PoR")
      if (allocated(error)) return
      call check(error, maxval(abs(hEff - [0.0_wp, 10.0_wp, 0.0_wp, 10.0_wp, 0.0_wp, 10.0_wp, 0.0_wp])) < TOL, &
                 "identical hEff")
   end subroutine test_positions_identical

   ! --------------------------------------------------------------------------
   ! MOM6 lines ~2715-2728 'Right column slightly cooler':
   !   nk=3, P=(0,10,20,30); Tl=(22,18,14,10), Tr=(20,16,12,8); S=0;
   !   dRdT=-1, dRdS=1
   !   KoL=(1,1,2,2,3,3,3,3) KoR=(1,1,1,2,2,3,3,3)
   !   pL=(0,.5,0,.5,0,.5,1,1)  pR=(0,0,.5,0,.5,0,.5,1)  hEff=(0,5,5,5,5,5,0)
   ! --------------------------------------------------------------------------
   subroutine test_positions_cooler(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NK = 3
      real(wp) :: P(NK + 1), Tl(NK + 1), Tr(NK + 1), S(NK + 1), dRdT(NK + 1), dRdS(NK + 1)
      real(wp) :: PoL(2*NK + 2), PoR(2*NK + 2), hEff(2*NK + 1)
      integer :: KoL(2*NK + 2), KoR(2*NK + 2)

      P = [0.0_wp, 10.0_wp, 20.0_wp, 30.0_wp]
      Tl = [22.0_wp, 18.0_wp, 14.0_wp, 10.0_wp]
      Tr = [20.0_wp, 16.0_wp, 12.0_wp, 8.0_wp]
      S = 0.0_wp
      dRdT = -1.0_wp
      dRdS = 1.0_wp

      call redi_neutral_positions_continuous(NK, P, Tl, S, dRdT, dRdS, &
                                             P, Tr, S, dRdT, dRdS, &
                                             PoL, PoR, KoL, KoR, hEff)

      call check(error, all(KoL == [1, 1, 2, 2, 3, 3, 3, 3]), "cooler KoL")
      if (allocated(error)) return
      call check(error, all(KoR == [1, 1, 1, 2, 2, 3, 3, 3]), "cooler KoR")
      if (allocated(error)) return
      call check(error, maxval(abs(PoL - [0.0_wp, 0.5_wp, 0.0_wp, 0.5_wp, 0.0_wp, 0.5_wp, 1.0_wp, 1.0_wp])) < TOL, &
                 "cooler PoL")
      if (allocated(error)) return
      call check(error, maxval(abs(PoR - [0.0_wp, 0.0_wp, 0.5_wp, 0.0_wp, 0.5_wp, 0.0_wp, 0.5_wp, 1.0_wp])) < TOL, &
                 "cooler PoR")
      if (allocated(error)) return
      call check(error, maxval(abs(hEff - [0.0_wp, 5.0_wp, 5.0_wp, 5.0_wp, 5.0_wp, 5.0_wp, 0.0_wp])) < TOL, &
                 "cooler hEff")
   end subroutine test_positions_cooler

   ! --------------------------------------------------------------------------
   ! MOM6 lines ~2766-2779 'Right column much cooler than left with no overlap':
   !   nk=3, P=(0,10,20,30); Tl=(22,18,14,10), Tr=(9,7,5,3); S=0; dRdT=-1, dRdS=1
   !   KoL=(1,2,3,3,3,3,3,3) KoR=(1,1,1,1,1,2,3,3)
   !   pL=(0,0,0,1,1,1,1,1)  pR=(0,0,0,0,0,0,0,1)  hEff=(0,0,0,0,0,0,0)
   ! --------------------------------------------------------------------------
   subroutine test_positions_no_overlap(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NK = 3
      real(wp) :: P(NK + 1), Tl(NK + 1), Tr(NK + 1), S(NK + 1), dRdT(NK + 1), dRdS(NK + 1)
      real(wp) :: PoL(2*NK + 2), PoR(2*NK + 2), hEff(2*NK + 1)
      integer :: KoL(2*NK + 2), KoR(2*NK + 2)

      P = [0.0_wp, 10.0_wp, 20.0_wp, 30.0_wp]
      Tl = [22.0_wp, 18.0_wp, 14.0_wp, 10.0_wp]
      Tr = [9.0_wp, 7.0_wp, 5.0_wp, 3.0_wp]
      S = 0.0_wp
      dRdT = -1.0_wp
      dRdS = 1.0_wp

      call redi_neutral_positions_continuous(NK, P, Tl, S, dRdT, dRdS, &
                                             P, Tr, S, dRdT, dRdS, &
                                             PoL, PoR, KoL, KoR, hEff)

      call check(error, all(KoL == [1, 2, 3, 3, 3, 3, 3, 3]), "no-overlap KoL")
      if (allocated(error)) return
      call check(error, all(KoR == [1, 1, 1, 1, 1, 2, 3, 3]), "no-overlap KoR")
      if (allocated(error)) return
      call check(error, maxval(abs(PoL - [0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp])) < TOL, &
                 "no-overlap PoL")
      if (allocated(error)) return
      call check(error, maxval(abs(PoR - [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp])) < TOL, &
                 "no-overlap PoR")
      if (allocated(error)) return
      call check(error, maxval(abs(hEff)) < TOL, "no-overlap hEff all zero")
   end subroutine test_positions_no_overlap

   !> Scalar check helper for redi_interpolate_position cases.
   subroutine chk(error, got, expect, label)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: got, expect
      character(*), intent(in) :: label

      call check(error, abs(got - expect) < TOL, &
                 "interpolate_position '"//label//"' mismatch")
   end subroutine chk

   ! ==================================================================
   ! R2 device tests — drive the production calc_coeffs + apply_flux on
   ! the NVHPC GPU build with a linear EOS (rho monotone in -T at fixed S).
   ! Bottom-up: k=1 bed, k=nz surface; exercises the k-flip end-to-end.
   ! ==================================================================

   subroutine make_grid(grid, nx_phys, ny_phys, dx)
      type(hgrid_t), intent(out) :: grid
      integer, intent(in) :: nx_phys, ny_phys
      real(wp), intent(in) :: dx
      call grid%init(nx_phys, ny_phys, NGHOST, dx, dx)
   end subroutine make_grid

   subroutine make_eos(eos)
      type(eos_t), intent(out) :: eos
      eos%variant = EOS_VARIANT_LINEAR
      eos%rho0 = RHO0
      eos%alpha_T = ALPHA_T
      eos%beta_S = BETA_S
      eos%T_ref = T0
      eos%S_ref = S0
   end subroutine make_eos

   subroutine setup_redi(rd, grid, nz, khtr)
      type(ocean_redi_t), intent(inout) :: rd
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: nz
      real(wp), intent(in) :: khtr
      if (fast_batch > 0) then
         rd%tracer_batch = fast_batch
         call rd%init(grid, nz_ml=nz, enable_speed=.true.)
      else
         call rd%init(grid, nz_ml=nz)
      end if
      rd%enable = .true.
      rd%continuous = .true.
      rd%khtr = khtr
   end subroutine setup_redi

   subroutine map_in(ms, metrics, grid, rd, eos)
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_metrics_t), intent(inout) :: metrics
      type(hgrid_t), intent(in) :: grid
      type(ocean_redi_t), intent(inout) :: rd
      type(eos_t), intent(in) :: eos
      call make_cartesian_metrics(metrics, grid)
      !$acc enter data copyin(ms)
      call ms%enter_data()
      !$acc enter data copyin(rd)
      call rd%enter_data()
   end subroutine map_in

   subroutine run_redi(grid, metrics, eos, rd, ms)
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(eos_t), intent(in) :: eos
      type(ocean_redi_t), intent(inout) :: rd
      type(multilayer_state_t), intent(inout) :: ms
      call redi_calc_coeffs(grid, metrics, eos, rd, ms)
      call redi_apply_flux(grid, metrics, rd, ms, DT)
   end subroutine run_redi

   subroutine map_out(ms, metrics, rd)
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_metrics_t), intent(inout) :: metrics
      type(ocean_redi_t), intent(inout) :: rd
      ! Pull the updated tracers back to host.
      !$acc update self(ms%tracers(ms%idx_temperature)%c)
      !$acc update self(ms%tracers(ms%idx_salinity)%c)
      call rd%exit_data()
      !$acc exit data delete(rd)
      call ms%exit_data()
      !$acc exit data delete(ms)
      call destroy_cartesian_metrics(metrics)
   end subroutine map_out

   ! ------------------------------------------------------------------
   ! Test: closed-domain conservation.  Sum(hTr) over the interior is
   ! unchanged after a Redi step (flux-form triad scatter telescopes).
   ! ------------------------------------------------------------------
   subroutine test_flux_conserves(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 6, NY = 5, NZ = 8
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp
      real(wp), parameter :: GZ = 0.02_wp, GX = 5.0e-5_wp   ! gentle tilt (CFL-stable)
      ! Salinity carries a CROSS-isopycnal x-gradient (small in density terms vs
      ! the T stratification), so the neutral flux is genuinely NON-ZERO and the
      ! telescoping conservation is actually exercised — not trivially satisfied
      ! by an on-isopycnal tracer (T alone defines the isopycnals here).
      real(wp), parameter :: GSX = 1.0e-5_wp
      real(wp) :: z_c, x_c, t_val, s_val
      real(wp) :: tsum0, tsum1, ssum0, ssum1, s_change
      real(wp), allocatable :: s0f(:, :, :)
      integer :: i, j, k, ni, nj
      checks: block
         call make_grid(grid, NX, NY, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=100.0_wp)
         call make_eos(eos)
         ni = grid%nx_total
         nj = grid%ny_total
         ms%h_layer = DZ
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp
         do k = 1, NZ
            z_c = (real(k, wp) - 0.5_wp)*DZ
            do j = 1, nj
               do i = 1, ni
                  x_c = real(i, wp)*DX
                  t_val = T0 + GZ*z_c + GX*x_c   ! tilted isopycnals (T-dominated)
                  s_val = S0 + GSX*x_c           ! cross-isopycnal S perturbation
                  ms%tracers(ms%idx_temperature)%c(i, j, k) = t_val
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = s_val
               end do
            end do
         end do
         ! FULL wall-closed domain (outer faces i=1/ni+1, j=1/nj+1 are walls =>
         ! zero flux), so the full-array sum is the closed-system invariant.
         tsum0 = sum(ms%tracers(ms%idx_temperature)%c(1:ni, 1:nj, :))
         ssum0 = sum(ms%tracers(ms%idx_salinity)%c(1:ni, 1:nj, :))
         s0f = ms%tracers(ms%idx_salinity)%c   ! full snapshot for the change check

         call map_in(ms, metrics, grid, rd, eos)
         call run_redi(grid, metrics, eos, rd, ms)
         call map_out(ms, metrics, rd)

         tsum1 = sum(ms%tracers(ms%idx_temperature)%c(1:ni, 1:nj, :))
         ssum1 = sum(ms%tracers(ms%idx_salinity)%c(1:ni, 1:nj, :))
         ! Max change over the FULL domain.  A LINEAR S gradient has zero
         ! diffusive divergence in the interior (nabla^2 of a linear field = 0);
         ! the neutral flux only changes the boundary-adjacent cells — so the
         ! non-triviality guard must scan the whole array, not an interior cell.
         s_change = maxval(abs(ms%tracers(ms%idx_salinity)%c - s0f))
         call check(error, abs(tsum1 - tsum0) < 1.0e-9_wp*abs(tsum0), &
                    "Redi must conserve full-domain Sum(h*T) to round-off")
         if (allocated(error)) exit checks
         call check(error, abs(ssum1 - ssum0) < 1.0e-9_wp*abs(ssum0), &
                    "Redi must conserve full-domain Sum(h*S) under NON-ZERO neutral flux (telescoping)")
         if (allocated(error)) exit checks
         ! Guard the conservation test is not trivial: the cross-isopycnal flux
         ! must actually move S (else Sum(h*S) is conserved for the wrong reason).
         call check(error, s_change > 1.0e-10_wp, &
                    "cross-isopycnal S flux must be non-zero (conservation must be exercised)")
      end block checks
      call rd%destroy()
      call ms%destroy()
   end subroutine test_flux_conserves

   ! ------------------------------------------------------------------
   ! Test: a tracer that is a FUNCTION OF DENSITY (constant on isopycnals)
   ! => near-zero interior neutral flux (the defining property; the
   ! interior column T is unchanged to a tight tolerance).
   ! ------------------------------------------------------------------
   subroutine test_along_isopycnal_zero(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 6, NY = 5, NZ = 8
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp
      ! Gentle horizontal tilt: GX*DX = 0.05 degC is a small fraction of the
      ! per-layer vertical contrast GZ*DZ = 1.0 degC, so the neutral surfaces
      ! stay close to horizontal and the densest/lightest isopycnals only
      ! marginally outcrop at the bed/surface (a finite-depth tilted tracer
      ! ALWAYS outcrops there — the up-slope column's densest water has no
      ! neutral counterpart down-slope; MOM6 produces the same boundary term).
      ! Paired with a CFL-stable khtr (khtr*dt/dx^2 = 100*1800/1e6 = 0.18 < 0.5)
      ! the residual interior change stays at round-off.
      real(wp), parameter :: GZ = 0.02_wp, GX = 5.0e-5_wp
      real(wp), allocatable :: t_before(:, :, :)
      real(wp) :: z_c, x_c, t_val, mx
      integer :: i, j, k, ni, nj
      checks: block
         call make_grid(grid, NX, NY, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=100.0_wp)
         call make_eos(eos)
         ni = grid%nx_total
         nj = grid%ny_total
         ms%h_layer = DZ
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp
         ! Linear EOS at fixed S => rho monotone in -T => "constant on
         ! isopycnals" == "constant T".  Set T = f(rho) by making T itself
         ! the tracer with a sloped field; along a neutral surface (same
         ! rho => same T) the matched tracer difference is ~0.
         allocate (t_before(ni, nj, NZ))
         do k = 1, NZ
            z_c = (real(k, wp) - 0.5_wp)*DZ
            do j = 1, nj
               do i = 1, ni
                  x_c = real(i, wp)*DX
                  t_val = T0 + GZ*z_c + GX*x_c
                  ms%tracers(ms%idx_temperature)%c(i, j, k) = t_val
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = S0
                  t_before(i, j, k) = t_val
               end do
            end do
         end do

         call map_in(ms, metrics, grid, rd, eos)
         call run_redi(grid, metrics, eos, rd, ms)
         call map_out(ms, metrics, rd)

         ! Interior cells: T must be ~unchanged — the only tracer
         ! is T itself, which is constant along the neutral surfaces it
         ! defines, so the along-neutral difference (and flux) vanishes.
         mx = 0.0_wp
         do k = 1, NZ
            do j = 2, nj - 1
               do i = 2, ni - 1
                  mx = max(mx, abs(ms%tracers(ms%idx_temperature)%c(i, j, k) &
                                   - t_before(i, j, k)))
               end do
            end do
         end do
         call check(error, mx < 1.0e-6_wp, &
                    "tracer constant on isopycnals => ~zero interior neutral flux")
         deallocate (t_before)
      end block checks
      call rd%destroy()
      call ms%destroy()
   end subroutine test_along_isopycnal_zero

   ! ------------------------------------------------------------------
   ! Test: a cross-isopycnal tracer gradient (a PASSIVE tracer flat in z
   ! but varying in x, NOT aligned with density) => down-gradient flux
   ! only (sign guard holds: the high-x side loses, the low-x side gains;
   ! no new extrema).  Here T/S set the (flat) isopycnals and we inspect
   ! the salinity tracer carrying the cross-gradient.
   ! ------------------------------------------------------------------
   subroutine test_cross_downgradient(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 6, NY = 5, NZ = 8
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp
      real(wp), parameter :: GZ = 0.02_wp
      real(wp), allocatable :: s_before(:, :, :)
      real(wp) :: z_c, t_val, s_val, mn, mx, lo_gain, hi_loss
      integer :: i, j, k, ni, nj
      checks: block
         call make_grid(grid, NX, NY, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         ! CFL-stable diffusion number: khtr*dt/dx^2 = 100*1800/1e6 = 0.18 < 0.5.
         call setup_redi(rd, grid, NZ, khtr=100.0_wp)
         call make_eos(eos)
         ni = grid%nx_total
         nj = grid%ny_total
         ms%h_layer = DZ
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp
         ! Flat isopycnals: density set by T(z) only, at fixed S, with a small
         ! horizontal salinity step so the S-difference along neutral surfaces is
         ! purely down-gradient. The step must stay small: dR/dS = beta_S = 0.78
         ! kg/m^3/PSU, and a large dS would tilt the neutral surfaces and connect
         ! different depths. dS = 0.01 PSU per cell gives 0.0078 kg/m^3, about 25x
         ! below the per-layer T stratification (0.2 kg/m^3), so isopycnals stay
         ! ~horizontal.
         allocate (s_before(ni, nj, NZ))
         do k = 1, NZ
            z_c = (real(k, wp) - 0.5_wp)*DZ
            t_val = T0 + GZ*z_c
            do j = 1, nj
               do i = 1, ni
                  s_val = S0 + 0.01_wp*real(i, wp)   ! gentle cross-isopycnal step
                  ms%tracers(ms%idx_temperature)%c(i, j, k) = t_val
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = s_val
                  s_before(i, j, k) = s_val
               end do
            end do
         end do

         call map_in(ms, metrics, grid, rd, eos)
         call run_redi(grid, metrics, eos, rd, ms)
         call map_out(ms, metrics, rd)

         ! Down-gradient: no new extrema (S stays within the original range)
         ! and the low-x interior column gains while the high-x loses.
         mn = minval(s_before)
         mx = maxval(s_before)
         lo_gain = ms%tracers(ms%idx_salinity)%c(2, 3, NZ/2) - s_before(2, 3, NZ/2)
         hi_loss = ms%tracers(ms%idx_salinity)%c(ni - 1, 3, NZ/2) - s_before(ni - 1, 3, NZ/2)
         block
            real(wp) :: smin_after, smax_after
            integer :: ii, jj, kk
            smin_after = huge(1.0_wp)
            smax_after = -huge(1.0_wp)
            do kk = 1, NZ
               do jj = 2, nj - 1
                  do ii = 2, ni - 1
                     smin_after = min(smin_after, ms%tracers(ms%idx_salinity)%c(ii, jj, kk))
                     smax_after = max(smax_after, ms%tracers(ms%idx_salinity)%c(ii, jj, kk))
                  end do
               end do
            end do
            call check(error, smin_after >= mn - 1.0e-9_wp .and. smax_after <= mx + 1.0e-9_wp, &
                       "cross-isopycnal: down-gradient flux creates no new extrema")
         end block
         if (allocated(error)) exit checks
         call check(error, lo_gain >= -1.0e-12_wp .and. hi_loss <= 1.0e-12_wp, &
                    "cross-isopycnal: low-x column gains, high-x loses (down-gradient)")
         deallocate (s_before)
      end block checks
      call rd%destroy()
      call ms%destroy()
   end subroutine test_cross_downgradient

   ! --------------------------------------------------------------------------
   ! VarMix seam: a UNIFORM VarMix KhTr field (khtr_u/v = K) fed through the
   ! `khtr_u_ext`/`khtr_v_ext` path must reproduce the SCALAR-khtr=K result
   ! exactly — AND it must drive the flux even when the scalar `khtr` is 0
   ! (the VarMix field overrides the scalar no-flux gate).  Run-twice-compare:
   !   A: scalar khtr=K, no ext.   B: scalar khtr=0, uniform ext=K.
   ! S_after(A) == S_after(B) to round-off.
   ! --------------------------------------------------------------------------
   subroutine cross_iso_salinity(khtr_scalar, use_ext, khtr_ext_val, sout)
      real(wp), intent(in) :: khtr_scalar, khtr_ext_val
      logical, intent(in) :: use_ext
      real(wp), allocatable, intent(out) :: sout(:, :, :)
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 6, NY = 5, NZ = 8
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp, GZ = 0.02_wp
      real(wp), allocatable :: khu(:, :), khv(:, :)
      real(wp) :: z_c, t_val, s_val
      integer :: i, j, k, ni, nj
      call make_grid(grid, NX, NY, DX)
      ms%nz_ml = NZ
      call ms%init(grid)
      call setup_redi(rd, grid, NZ, khtr=khtr_scalar)
      call make_eos(eos)
      ni = grid%nx_total
      nj = grid%ny_total
      ms%h_layer = DZ
      ms%u_face_x_layer = 0.0_wp
      ms%v_face_y_layer = 0.0_wp
      do k = 1, NZ
         z_c = (real(k, wp) - 0.5_wp)*DZ
         t_val = T0 + GZ*z_c
         do j = 1, nj
            do i = 1, ni
               s_val = S0 + 0.01_wp*real(i, wp)
               ms%tracers(ms%idx_temperature)%c(i, j, k) = t_val
               ms%tracers(ms%idx_salinity)%c(i, j, k) = s_val
            end do
         end do
      end do
      call map_in(ms, metrics, grid, rd, eos)
      if (use_ext) then
         allocate (khu(ni + 1, nj), source=khtr_ext_val)
         allocate (khv(ni, nj + 1), source=khtr_ext_val)
         !$acc enter data copyin(khu, khv)
         call redi_calc_coeffs(grid, metrics, eos, rd, ms)
         call redi_apply_flux(grid, metrics, rd, ms, DT, khtr_u_ext=khu, khtr_v_ext=khv)
         !$acc exit data delete(khu, khv)
         deallocate (khu, khv)
      else
         call run_redi(grid, metrics, eos, rd, ms)
      end if
      call map_out(ms, metrics, rd)
      allocate (sout(ni, nj, NZ))
      sout = ms%tracers(ms%idx_salinity)%c
      call rd%destroy()
      call ms%destroy()
   end subroutine cross_iso_salinity

   subroutine test_varmix_khtr(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: sa(:, :, :), sb(:, :, :), sc(:, :, :)
      real(wp) :: dmax
      checks: block
         call cross_iso_salinity(100.0_wp, .false., 0.0_wp, sa)   ! scalar khtr=100 (flux on)
         call cross_iso_salinity(0.0_wp, .true., 100.0_wp, sb)    ! scalar 0 + uniform ext=100
         call cross_iso_salinity(0.0_wp, .false., 0.0_wp, sc)     ! scalar 0, no ext => gate no-op (= IC)
         ! Non-triviality: the flux genuinely moved salinity (sa differs from
         ! the no-flux IC), so the equivalence below can't pass vacuously.
         call check(error, maxval(abs(sa - sc)) > 1.0e-6_wp, &
                    "redi flux must move salinity vs the no-flux gate (non-trivial)")
         if (allocated(error)) exit checks
         ! Wiring: uniform VarMix ext reproduces the scalar path exactly AND
         ! drives flux despite scalar khtr=0 (overrides the no-flux gate).
         dmax = maxval(abs(sa - sb))
         call check(error, dmax < 1.0e-12_wp, &
                    "uniform VarMix KhTr must reproduce scalar khtr exactly (and override khtr=0 gate)")
         deallocate (sa, sb, sc)
      end block checks
   end subroutine test_varmix_khtr

   ! ==================================================================
   ! Diffusive-CFL control (check_diffusive_cfl / max_diffusive_cfl)
   ! ==================================================================

   subroutine fill_strat(ms, grid, nz, dz)
      !! Flat isopycnals: T increases upward (k=nz surface), S uniform,
      !! uniform layer thickness `dz`.  uniform h, so Sigma c is proportional to Sigma h*c.
      type(multilayer_state_t), intent(inout) :: ms
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz
      integer :: i, j, k
      ms%h_layer = dz
      ms%u_face_x_layer = 0.0_wp
      ms%v_face_y_layer = 0.0_wp
      do k = 1, nz
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               ms%tracers(ms%idx_temperature)%c(i, j, k) = (T0 + 0.02_wp*(real(k, wp) - 0.5_wp)*dz)
               ms%tracers(ms%idx_salinity)%c(i, j, k) = S0
            end do
         end do
      end do
   end subroutine fill_strat

   subroutine comm_once()
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine comm_once

   ! ------------------------------------------------------------------
   ! n_itt: one cell with CFL = 3.4 (all four of its faces at KhTr_hi,
   ! every other face 0).  check -> ceiling(3.4) = 4; cap only -> 2;
   ! check + cap=2 -> the cell is capped to CFL 2 -> 2; both off -> 1.
   ! ------------------------------------------------------------------
   subroutine test_cfl_iteration_count(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 6, NY = 5, NZ = 4, IC = 4, JC = 3
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp
      real(wp) :: khi
      real(wp), allocatable :: ku(:, :), kv(:, :)
      integer :: n_chk, n_cap, n_both, n_off
      call comm_once()
      checks: block
         call make_grid(grid, NX, NY, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=1.0_wp)
         call make_eos(eos)
         call fill_strat(ms, grid, NZ, DZ)
         khi = 3.4_wp*DX*DX/(8.0_wp*DT)   ! 8 KhTr dt/dx^2 = 3.4
         allocate (ku(grid%nx_total + 1, grid%ny_total), kv(grid%nx_total, grid%ny_total + 1))
         ku = 0.0_wp
         kv = 0.0_wp
         ku(IC, JC) = khi
         ku(IC + 1, JC) = khi
         kv(IC, JC) = khi
         kv(IC, JC + 1) = khi
         call map_in(ms, metrics, grid, rd, eos)
         !$acc enter data copyin(ku, kv)
         call redi_calc_coeffs(grid, metrics, eos, rd, ms)

         rd%check_diffusive_cfl = .true.
         rd%max_diffusive_cfl = -1.0_wp
         call redi_apply_flux(grid, metrics, rd, ms, DT, khtr_u_ext=ku, khtr_v_ext=kv)
         n_chk = rd%n_itt
         rd%check_diffusive_cfl = .false.
         rd%max_diffusive_cfl = 2.0_wp
         call redi_apply_flux(grid, metrics, rd, ms, DT, khtr_u_ext=ku, khtr_v_ext=kv)
         n_cap = rd%n_itt
         rd%check_diffusive_cfl = .true.
         call redi_apply_flux(grid, metrics, rd, ms, DT, khtr_u_ext=ku, khtr_v_ext=kv)
         n_both = rd%n_itt
         rd%check_diffusive_cfl = .false.
         rd%max_diffusive_cfl = -1.0_wp
         call redi_apply_flux(grid, metrics, rd, ms, DT, khtr_u_ext=ku, khtr_v_ext=kv)
         n_off = rd%n_itt
         !$acc exit data delete(ku, kv)
         call map_out(ms, metrics, rd)

         call check(error, n_chk, 4, "check_diffusive_cfl, CFL 3.4 -> n_itt = 4")
         if (allocated(error)) exit checks
         call check(error, n_cap, 2, "max_diffusive_cfl = 2, no check -> n_itt = 2")
         if (allocated(error)) exit checks
         call check(error, n_both, 2, "check + cap 2: capped cell CFL = 2 -> n_itt = 2")
         if (allocated(error)) exit checks
         call check(error, n_off, 1, "both off -> n_itt = 1")
      end block checks
      call rd%destroy()
      call ms%destroy()
   end subroutine test_cfl_iteration_count

   ! ------------------------------------------------------------------
   ! The pass count is derived from a cross-rank CFL max.  A NaN / Inf (or
   ! the `huge` the cell kernel reports for a non-finite cell) must be
   ! REFUSED by `redi_cfl_is_usable` -- `ceiling` of it is undefined -- while
   ! every finite CFL passes and keeps its pass count.  (`redi_apply_flux`
   ! turns a refusal into `error stop`, which a unit test cannot catch; the
   ! predicate is the testable seam.)
   ! ------------------------------------------------------------------
   subroutine test_cfl_nonfinite_refused(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: nan, inf
      nan = ieee_value(1.0_wp, ieee_quiet_nan)
      inf = ieee_value(1.0_wp, ieee_positive_inf)
      call check(error,.not. redi_cfl_is_usable(nan), "NaN CFL refused")
      if (allocated(error)) return
      call check(error,.not. redi_cfl_is_usable(inf), "Inf CFL refused")
      if (allocated(error)) return
      call check(error,.not. redi_cfl_is_usable(huge(1.0_wp)), "huge (poisoned cell) CFL refused")
      if (allocated(error)) return
      call check(error, redi_cfl_is_usable(0.0_wp) .and. redi_cfl_is_usable(3.4_wp) .and. &
                 redi_cfl_is_usable(1.0e6_wp), "finite CFLs accepted")
      if (allocated(error)) return
      call check(error, redi_iteration_count(3.4_wp) == 4 .and. redi_iteration_count(2.0_wp) == 2 &
                 .and. redi_iteration_count(0.3_wp) == 1, "finite CFLs keep their pass count")
      if (allocated(error)) return
      call check(error, REDI_N_ITT_WARN > 1, "the warn limit is a real subcycle count")
   end subroutine test_cfl_nonfinite_refused

   ! ------------------------------------------------------------------
   ! Local limit: with a large uniform KhTr every capped cell has
   ! CFL = 2 (<= 2 + 1e-12); in a mixed field the uncapped faces are
   ! returned bit for bit and the capped ones sit exactly at the cap.
   ! ------------------------------------------------------------------
   subroutine test_cfl_local_limit(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 6, NY = 5, NZ = 4, IC = 4, JC = 3
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp, CMAX = 2.0_wp
      real(wp) :: cfl_cap, cmax_capped, cmax_free, c, lim, area, khi, klo
      real(wp), allocatable :: ku(:, :), kv(:, :)
      integer :: i, j, nbad
      call comm_once()
      checks: block
         call make_grid(grid, NX, NY, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=1.0_wp)
         call make_eos(eos)
         call fill_strat(ms, grid, NZ, DZ)
         area = DX*DX
         cfl_cap = CMAX/8.0_wp
         khi = 3.4_wp*DX*DX/(8.0_wp*DT)
         klo = 10.0_wp                        ! khdt = 1.8e4 m^2 << cap*area = 2.5e5
         allocate (ku(grid%nx_total + 1, grid%ny_total), kv(grid%nx_total, grid%ny_total + 1))
         ku = klo
         kv = klo
         ku(IC, JC) = khi
         ku(IC + 1, JC) = khi
         kv(IC, JC) = khi
         kv(IC, JC + 1) = khi
         call map_in(ms, metrics, grid, rd, eos)
         !$acc enter data copyin(ku, kv)
         call redi_calc_coeffs(grid, metrics, eos, rd, ms)
         rd%max_diffusive_cfl = CMAX
         call redi_apply_flux(grid, metrics, rd, ms, DT, khtr_u_ext=ku, khtr_v_ext=kv)
         ! Device reduction on the resolved face KhTr the kernel used.
         call redi_max_cell_cfl(grid%nx_total, grid%ny_total, grid%nghost, grid%nx_phys, &
                                grid%ny_phys, DT, .true., cfl_cap, rd%khtr_u, rd%khtr_v, &
                                metrics%dy_cu, metrics%dx_cv, metrics%idxCu, metrics%idyCv, &
                                metrics%areaT, cmax_capped)
         call redi_max_cell_cfl(grid%nx_total, grid%ny_total, grid%nghost, grid%nx_phys, &
                                grid%ny_phys, DT, .false., cfl_cap, rd%khtr_u, rd%khtr_v, &
                                metrics%dy_cu, metrics%dx_cv, metrics%idxCu, metrics%idyCv, &
                                metrics%areaT, cmax_free)
         !$acc exit data delete(ku, kv)
         call map_out(ms, metrics, rd)

         call check(error, cmax_free > 3.39_wp, "uncapped field really has CFL 3.4 (test is live)")
         if (allocated(error)) exit checks
         call check(error, cmax_capped <= CMAX + 1.0e-12_wp, "capped CFL_i <= max_diffusive_cfl + 1e-12")
         if (allocated(error)) exit checks
         call check(error, cmax_capped >= CMAX - 1.0e-9_wp, "the cap is active (cell reaches CFL 2)")
         if (allocated(error)) exit checks

         ! Face-level: uncapped faces are bit-identical, capped ones sit at the cap.
         nbad = 0
         do j = 1, 2
            do i = 1, 2
               if (i == 1) c = DT*klo*DX*(1.0_wp/DX)
               if (i == 2) c = DT*khi*DX*(1.0_wp/DX)
               lim = redi_limit_coef(c, .true., cfl_cap, area, area, 1)
               if (c <= cfl_cap*area) then
                  if (lim /= c) nbad = nbad + 1
               else
                  if (abs(lim - cfl_cap*area) > 1.0e-12_wp*area) nbad = nbad + 1
               end if
            end do
         end do
         call check(error, nbad, 0, "uncapped faces bit-identical, capped faces at the cap")
         if (allocated(error)) exit checks
         c = DT*klo*DX*(1.0_wp/DX)
         call check(error, redi_limit_coef(c, .false., cfl_cap, area, area, 1) == c, &
                    "knobs off: coefficient returned untouched")
      end block checks
      call rd%destroy()
      call ms%destroy()
   end subroutine test_cfl_local_limit

   ! ------------------------------------------------------------------
   ! n_itt = 2 (CFL 1.5 via check) == two manual dt/2 calls on the SAME
   ! Phase-A coefficients with a halo refresh between.  Periodic x, so
   ! a missing inter-pass refresh leaves pass 2 reading stale seam ghosts.
   ! ------------------------------------------------------------------
   subroutine test_cfl_subcycle_equiv(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      type(ocean_bc_state_t) :: bc
      type(decomp_t) :: decomp
      integer, parameter :: NX = 8, NY = 5, NZ = 4
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp, TWOPI = 6.283185307179586_wp
      real(wp), allocatable :: s_sub(:, :, :), t_sub(:, :, :), s_ref(:, :, :), s_init(:, :, :)
      real(wp) :: khtr, dmax, smax, s_moved
      integer :: i, j, k, n_sub, i0, i1, j0, j1
      call comm_once()
      checks: block
         call make_grid(grid, NX, NY, DX)
         call decomp_init(decomp, NX, NY, 1, 1, 0)
         call ocean_halo_init(decomp, NGHOST, .true., .false.)
         ms%nz_ml = NZ
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=1.0_wp)
         call make_eos(eos)
         call ocean_bc_state_init(bc, grid, nz_ml=NZ, n_tracers=0)
         bc%west%bc_type = OBC_PERIODIC
         bc%east%bc_type = OBC_PERIODIC
         bc%periodic_x = .true.
         i0 = grid%nghost + 1
         i1 = grid%nghost + NX
         j0 = grid%nghost + 1
         j1 = grid%nghost + NY
         khtr = 1.5_wp*DX*DX/(8.0_wp*DT)   ! CFL = 1.5 -> n_itt = 2
         rd%khtr = khtr

         ! S carries a cross-isopycnal x-sinusoid that is periodic in the
         ! GHOSTS too, so the seam flux is non-zero from pass 1.
         call fill_strat(ms, grid, NZ, DZ)
         do k = 1, NZ
            do j = 1, grid%ny_total
               do i = 1, grid%nx_total
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = &
                     (S0 + 0.05_wp*sin(TWOPI*(real(i - grid%nghost, wp) - 0.5_wp)/real(NX, wp)))
               end do
            end do
         end do
         s_init = ms%tracers(ms%idx_salinity)%c

         ! ---- subcycled: one call, check_diffusive_cfl ----
         call map_in(ms, metrics, grid, rd, eos)
         call redi_calc_coeffs(grid, metrics, eos, rd, ms)
         rd%check_diffusive_cfl = .true.
         call redi_apply_flux(grid, metrics, rd, ms, DT, bc=bc)
         n_sub = rd%n_itt
         !$acc update self(ms%tracers(ms%idx_temperature)%c)
         !$acc update self(ms%tracers(ms%idx_salinity)%c)
         s_sub = ms%tracers(ms%idx_salinity)%c
         t_sub = ms%tracers(ms%idx_temperature)%c
         call map_out(ms, metrics, rd)
         call rd%destroy()
         call ms%destroy()

         ! ---- reference: same Phase A, two dt/2 calls + manual refresh ----
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=khtr)
         call fill_strat(ms, grid, NZ, DZ)
         ms%tracers(ms%idx_salinity)%c = s_init
         call map_in(ms, metrics, grid, rd, eos)
         call redi_calc_coeffs(grid, metrics, eos, rd, ms)
         call redi_apply_flux(grid, metrics, rd, ms, 0.5_wp*DT, bc=bc)
         call ocean_halo_centre(ms%tracers(ms%idx_temperature)%c, NZ)
         call ocean_halo_centre(ms%tracers(ms%idx_salinity)%c, NZ)
         call redi_apply_flux(grid, metrics, rd, ms, 0.5_wp*DT, bc=bc)
         !$acc update self(ms%tracers(ms%idx_salinity)%c)
         s_ref = ms%tracers(ms%idx_salinity)%c
         call map_out(ms, metrics, rd)

         call check(error, n_sub, 2, "check_diffusive_cfl picked n_itt = 2")
         if (allocated(error)) exit checks
         s_moved = maxval(abs(s_ref(i0:i1, j0:j1, :) - s_init(i0:i1, j0:j1, :)))
         call check(error, s_moved > 1.0e-4_wp, "the seam flux moved S (test is live)")
         if (allocated(error)) exit checks
         smax = maxval(abs(s_ref(i0:i1, j0:j1, :)))
         dmax = maxval(abs(s_sub(i0:i1, j0:j1, :) - s_ref(i0:i1, j0:j1, :)))
         call check(error, dmax <= 1.0e-14_wp*smax, &
                    "subcycled n_itt=2 == two manual dt/2 calls with halo refresh (1e-14)")
      end block checks
      call ocean_halo_destroy()
      call rd%destroy()
      call ms%destroy()
   end subroutine test_cfl_subcycle_equiv

   ! ------------------------------------------------------------------
   ! Conservation of sum(hTr) with n_itt = 3 (cap 3, huge KhTr), walls.
   ! ------------------------------------------------------------------
   subroutine test_cfl_subcycle_conserves(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 7, NY = 6, NZ = 4
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp, TWOPI = 6.283185307179586_wp
      real(wp) :: ssum0, ssum1, tsum0, tsum1, s_change
      real(wp), allocatable :: s0f(:, :, :)
      integer :: i, j, k, i0, i1, j0, j1
      call comm_once()
      checks: block
         call make_grid(grid, NX, NY, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=2000.0_wp)
         call make_eos(eos)
         call fill_strat(ms, grid, NZ, DZ)
         do k = 1, NZ
            do j = 1, grid%ny_total
               do i = 1, grid%nx_total
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = (S0 + 0.1_wp*sin(0.9_wp*real(i, wp)) &
                                                            *cos(0.7_wp*real(j, wp)))
               end do
            end do
         end do
         i0 = grid%nghost + 1
         i1 = grid%nghost + NX
         j0 = grid%nghost + 1
         j1 = grid%nghost + NY
         ssum0 = sum(ms%tracers(ms%idx_salinity)%c(i0:i1, j0:j1, :))
         tsum0 = sum(ms%tracers(ms%idx_temperature)%c(i0:i1, j0:j1, :))
         s0f = ms%tracers(ms%idx_salinity)%c
         rd%max_diffusive_cfl = 3.0_wp
         call map_in(ms, metrics, grid, rd, eos)
         call run_redi(grid, metrics, eos, rd, ms)
         call map_out(ms, metrics, rd)
         ssum1 = sum(ms%tracers(ms%idx_salinity)%c(i0:i1, j0:j1, :))
         tsum1 = sum(ms%tracers(ms%idx_temperature)%c(i0:i1, j0:j1, :))
         s_change = maxval(abs(ms%tracers(ms%idx_salinity)%c(i0:i1, j0:j1, :) - s0f(i0:i1, j0:j1, :)))
         call check(error, rd%n_itt, 3, "max_diffusive_cfl = 3 -> n_itt = 3")
         if (allocated(error)) exit checks
         call check(error, s_change > 1.0e-4_wp, "S is genuinely redistributed (conservation is live)")
         if (allocated(error)) exit checks
         call check(error, abs(ssum1 - ssum0) <= 1.0e-12_wp*abs(ssum0), "n_itt=3: sum(h*S) conserved (1e-12)")
         if (allocated(error)) exit checks
         call check(error, abs(tsum1 - tsum0) <= 1.0e-12_wp*abs(tsum0), "n_itt=3: sum(h*T) conserved (1e-12)")
      end block checks
      call rd%destroy()
      call ms%destroy()
   end subroutine test_cfl_subcycle_conserves

   ! ------------------------------------------------------------------
   ! Stability.  Flat isopycnals, passive checkerboard (+/-1), cell
   ! CFL = 3, i.e. KhTr dt/dx^2 = 3/8.  One explicit pass multiplies the
   ! 2-D checkerboard by 1 - 8 KhTr dt/dx^2 = -2 (overshoot, growth);
   ! check_diffusive_cfl splits into n_itt = 3 passes of factor 0, which
   ! stays inside the initial bounds.
   ! ------------------------------------------------------------------
   subroutine test_cfl_subcycle_stability(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: n_off, n_on
      real(wp) :: amp_off, amp_on
      call comm_once()
      call checker_run(.false., amp_off, n_off)
      call checker_run(.true., amp_on, n_on)
      checks: block
         call check(error, n_off, 1, "knobs off: single pass")
         if (allocated(error)) exit checks
         call check(error, amp_off > 1.5_wp, "one pass at CFL 3 overshoots the checkerboard bounds")
         if (allocated(error)) exit checks
         call check(error, n_on, 3, "check_diffusive_cfl: CFL 3 -> n_itt = 3")
         if (allocated(error)) exit checks
         call check(error, amp_on <= 1.0_wp + 1.0e-12_wp, "subcycled: no new extrema")
      end block checks
   end subroutine test_cfl_subcycle_stability

   subroutine checker_run(subcycle, amp, n_itt)
      !! Run one Redi step on the +/-1 checkerboard; return max|value| and n_itt.
      logical, intent(in) :: subcycle
      real(wp), intent(out) :: amp
      integer, intent(out) :: n_itt
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 8, NY = 8, NZ = 4
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp
      integer :: i, j, k, idx, i0, i1, j0, j1
      call make_grid(grid, NX, NY, DX)
      ms%nz_ml = NZ
      call ms%init(grid)
      call ms%register_passive_tracer(grid, "chk", "1", "checkerboard", idx)
      call setup_redi(rd, grid, NZ, khtr=3.0_wp*DX*DX/(8.0_wp*DT))
      call make_eos(eos)
      call fill_strat(ms, grid, NZ, DZ)
      do k = 1, NZ
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               ms%tracers(idx)%c(i, j, k) = real(1 - 2*modulo(i + j, 2), wp)
            end do
         end do
      end do
      rd%check_diffusive_cfl = subcycle
      call map_in(ms, metrics, grid, rd, eos)
      call run_redi(grid, metrics, eos, rd, ms)
      !$acc update self(ms%tracers(idx)%c)
      call map_out(ms, metrics, rd)
      i0 = grid%nghost + 1
      i1 = grid%nghost + NX
      j0 = grid%nghost + 1
      j1 = grid%nghost + NY
      amp = maxval(abs(ms%tracers(idx)%c(i0:i1, j0:j1, :)))
      n_itt = rd%n_itt
      call rd%destroy()
      call ms%destroy()
   end subroutine checker_run

   ! The coefficient and flux kernels run `rd%nwork` persistent workers, each
   ! reusing its lane of the column workspace (`rdb_column_pool`) from one face or
   ! cell to the next. A slot read before it is written would leak the previous
   ! column's leftovers, visible only when a worker visits more than one column.
   ! The same heterogeneous domain (per-column tilt, cross-isopycnal S gradient,
   ! vanished bed layers) runs with the default worker count, with ONE worker, and
   ! with 7 (uneven striding). Phase-A coefficients and both tracers after Phase B
   ! must agree BITWISE.
   subroutine test_nwork_invariance(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 12
      integer, parameter :: NW_TRY(2) = [1, 7]
      real(wp), allocatable :: t_ref(:, :, :), s_ref(:, :, :), t_new(:, :, :), s_new(:, :, :)
      real(wp), allocatable :: cr_ref(:, :, :, :), cr_new(:, :, :, :)
      integer, allocatable :: ci_ref(:, :, :, :), ci_new(:, :, :, :)
      real(wp) :: t_change
      integer :: it, nw_default
      checks: block
         call nwork_run(NZ, 0, t_ref, s_ref, cr_ref, ci_ref, nw_default, t_change)
         call check(error, nw_default > 7, "the default worker count must exceed the tried ones")
         if (allocated(error)) exit checks
         ! Non-triviality: the flux genuinely moved T, else agreement is vacuous.
         call check(error, t_change > 1.0e-8_wp, "the heterogeneous case must move T")
         if (allocated(error)) exit checks
         do it = 1, size(NW_TRY)
            call nwork_run(NZ, NW_TRY(it), t_new, s_new, cr_new, ci_new, nw_default, t_change)
            call check(error, all(cr_new == cr_ref) .and. all(ci_new == ci_ref), &
                       "Phase-A coefficients must not depend on the worker count")
            if (allocated(error)) exit checks
            call check(error, all(t_new == t_ref) .and. all(s_new == s_ref), &
                       "Phase-B tracers must not depend on the worker count")
            if (allocated(error)) exit checks
         end do
      end block checks
   end subroutine test_nwork_invariance

   ! --------------------------------------------------------------------------
   ! A column deeper than the old 128-layer compile-time cap: the kernels'
   ! scratch is the runtime-sized workspace, so `nz = 200` runs, conserves
   ! both tracers in the closed basin and moves S down its cross-isopycnal
   ! gradient.  (Before the workspace, `init` refused any `nz + 1 > 128`.)
   ! --------------------------------------------------------------------------
   subroutine test_deep_column(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 5, NY = 4, NZ = 200
      real(wp), parameter :: DX = 1000.0_wp, DZ = 2.0_wp
      real(wp), parameter :: GZ = 2.5e-3_wp, GX = 5.0e-5_wp, GSX = 1.0e-5_wp
      real(wp) :: z_c, x_c, tsum0, tsum1, ssum0, ssum1, s_change
      real(wp), allocatable :: s0f(:, :, :)
      integer :: i, j, k, ni, nj
      checks: block
         call make_grid(grid, NX, NY, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=100.0_wp)
         call make_eos(eos)
         ni = grid%nx_total
         nj = grid%ny_total
         ms%h_layer = DZ
         ms%u_face_x_layer = 0.0_wp
         ms%v_face_y_layer = 0.0_wp
         do k = 1, NZ
            z_c = (real(k, wp) - 0.5_wp)*DZ
            do j = 1, nj
               do i = 1, ni
                  x_c = real(i, wp)*DX
                  ms%tracers(ms%idx_temperature)%c(i, j, k) = T0 + GZ*z_c + GX*x_c
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = S0 + GSX*x_c
               end do
            end do
         end do
         tsum0 = sum(ms%tracers(ms%idx_temperature)%c(1:ni, 1:nj, :))
         ssum0 = sum(ms%tracers(ms%idx_salinity)%c(1:ni, 1:nj, :))
         s0f = ms%tracers(ms%idx_salinity)%c

         call map_in(ms, metrics, grid, rd, eos)
         call run_redi(grid, metrics, eos, rd, ms)
         call map_out(ms, metrics, rd)

         tsum1 = sum(ms%tracers(ms%idx_temperature)%c(1:ni, 1:nj, :))
         ssum1 = sum(ms%tracers(ms%idx_salinity)%c(1:ni, 1:nj, :))
         s_change = maxval(abs(ms%tracers(ms%idx_salinity)%c - s0f))
         call check(error, all(ieee_is_finite(ms%tracers(ms%idx_salinity)%c)) .and. &
                    all(ieee_is_finite(ms%tracers(ms%idx_temperature)%c)), &
                    "a 200-layer column must stay finite")
         if (allocated(error)) exit checks
         call check(error, abs(tsum1 - tsum0) < 1.0e-12_wp*abs(tsum0), &
                    "a 200-layer column must conserve Sum(h*T)")
         if (allocated(error)) exit checks
         call check(error, abs(ssum1 - ssum0) < 1.0e-12_wp*abs(ssum0), &
                    "a 200-layer column must conserve Sum(h*S)")
         if (allocated(error)) exit checks
         call check(error, s_change > 1.0e-10_wp, &
                    "the cross-isopycnal S flux must be non-zero on a 200-layer column")
      end block checks
      call rd%destroy()
      call ms%destroy()
   end subroutine test_deep_column

   subroutine nwork_run(nz, nwork, t_out, s_out, coef_r, coef_i, nw_default, t_change)
      !! One `redi_calc_coeffs` + `redi_apply_flux` on the heterogeneous
      !! `test_nwork_invariance` domain with `rd%nwork` lowered to `nwork`
      !! (`0` keeps the default).  Returns both tracers, every Phase-A face
      !! array (real ones stacked in `coef_r`, the `Ko` in `coef_i`), the
      !! default worker count and the largest change of T.
      integer, intent(in) :: nz, nwork
      real(wp), allocatable, intent(out) :: t_out(:, :, :), s_out(:, :, :)
      real(wp), allocatable, intent(out) :: coef_r(:, :, :, :)
      integer, allocatable, intent(out) :: coef_i(:, :, :, :)
      integer, intent(out) :: nw_default
      real(wp), intent(out) :: t_change
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 7, NY = 6
      real(wp), parameter :: DX = 1000.0_wp, DZ = 40.0_wp, GZ = 0.02_wp
      real(wp), parameter :: GX = 5.0e-5_wp, GY = 2.0e-5_wp, GSX = 1.0e-5_wp
      real(wp), parameter :: H_FILL = 1.0e-6_wp
      real(wp), allocatable :: t0f(:, :, :)
      real(wp) :: z_c, x_c, y_c
      integer :: i, j, k, ni, nj, ns

      call make_grid(grid, NX, NY, DX)
      ms%nz_ml = nz
      call ms%init(grid)
      call setup_redi(rd, grid, nz, khtr=100.0_wp)
      nw_default = rd%nwork
      if (nwork > 0) rd%nwork = nwork
      call make_eos(eos)
      ni = grid%nx_total
      nj = grid%ny_total
      ms%u_face_x_layer = 0.0_wp
      ms%v_face_y_layer = 0.0_wp
      do k = 1, nz
         z_c = (real(k, wp) - 0.5_wp)*DZ
         do j = 1, nj
            y_c = real(j, wp)*DX
            do i = 1, ni
               x_c = real(i, wp)*DX
               ! Per-column tilt, and a bed-filler run of 0..2 layers.
               ms%tracers(ms%idx_temperature)%c(i, j, k) = T0 + GZ*z_c &
                                                           + GX*x_c*(1.0_wp + 0.3_wp*real(mod(i + 2*j, 3), wp)) &
                                                           + GY*y_c
               ms%tracers(ms%idx_salinity)%c(i, j, k) = S0 + GSX*x_c - GSX*y_c*real(mod(i, 2), wp)
               if (k <= mod(i + j, 3)) then
                  ms%h_layer(i, j, k) = H_FILL
               else
                  ms%h_layer(i, j, k) = DZ
               end if
            end do
         end do
      end do
      t0f = ms%tracers(ms%idx_temperature)%c

      call map_in(ms, metrics, grid, rd, eos)
      call run_redi(grid, metrics, eos, rd, ms)
      !$acc update self(rd%uPoL, rd%uPoR, rd%uKoL, rd%uKoR, rd%uhEff)
      !$acc update self(rd%vPoL, rd%vPoR, rd%vKoL, rd%vKoR, rd%vhEff)
      call map_out(ms, metrics, rd)

      ns = rd%nsurf
      allocate (coef_r(ni + 1, nj + 1, ns, 6), source=0.0_wp)
      allocate (coef_i(ni + 1, nj + 1, ns, 4), source=0)
      coef_r(1:ni + 1, 1:nj, :, 1) = rd%uPoL
      coef_r(1:ni + 1, 1:nj, :, 2) = rd%uPoR
      coef_r(1:ni + 1, 1:nj, 1:ns - 1, 3) = rd%uhEff
      coef_r(1:ni, 1:nj + 1, :, 4) = rd%vPoL
      coef_r(1:ni, 1:nj + 1, :, 5) = rd%vPoR
      coef_r(1:ni, 1:nj + 1, 1:ns - 1, 6) = rd%vhEff
      coef_i(1:ni + 1, 1:nj, :, 1) = rd%uKoL
      coef_i(1:ni + 1, 1:nj, :, 2) = rd%uKoR
      coef_i(1:ni, 1:nj + 1, :, 3) = rd%vKoL
      coef_i(1:ni, 1:nj + 1, :, 4) = rd%vKoR
      t_out = ms%tracers(ms%idx_temperature)%c
      s_out = ms%tracers(ms%idx_salinity)%c
      t_change = maxval(abs(t_out - t0f))
      call rd%destroy()
      call ms%destroy()
   end subroutine nwork_run

   ! ------------------------------------------------------------------
   ! The engine always builds the fast path (`enable_speed=.true.`); the
   ! analytic tests above run the reference kernels, so each is repeated here
   ! on the fast path.
   ! ------------------------------------------------------------------
   subroutine test_kept_flux(error)
      !! `T_diffx_2d` / `T_diffy_2d`: each column's heat changes by the convergence of the kept
      !! flux, also when the CFL control splits the step in passes.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      integer, parameter :: NX = 6, NY = 5, NZ = 8
      real(wp), parameter :: DX = 1000.0_wp, DZ = 50.0_wp
      real(wp), allocatable :: t0f(:, :, :)
      real(wp) :: got, want, worst, biggest
      integer :: i, j, k, ni, nj, run
      call comm_once()
      do run = 1, 2
         fast_batch = 2
         call make_grid(grid, NX, NY, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call setup_redi(rd, grid, NZ, khtr=100.0_wp)
         rd%check_diffusive_cfl = run == 2
         if (run == 2) rd%khtr = 2.0_wp*DX*DX/DT
         call make_eos(eos)
         ni = grid%nx_total
         nj = grid%ny_total
         allocate (rd%heat_x(ni + 1, nj), rd%heat_y(ni, nj + 1), source=0.0_wp)
         ms%h_layer = DZ
         do k = 1, NZ
            do j = 1, nj
               do i = 1, ni
                  ms%tracers(ms%idx_temperature)%c(i, j, k) = T0 + 0.02_wp*DZ*real(k, wp) &
                                                              + 0.05_wp*sin(1.3_wp*real(i, wp))*cos(0.9_wp*real(j, wp))
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = S0 + 0.3_wp*sin(0.7_wp*real(i + 2*j, wp))
               end do
            end do
         end do
         t0f = ms%tracers(ms%idx_temperature)%c
         call map_in(ms, metrics, grid, rd, eos)
         call run_redi(grid, metrics, eos, rd, ms)
         !$acc update self(rd%heat_x, rd%heat_y)
         call map_out(ms, metrics, rd)
         fast_batch = 0
         worst = 0.0_wp
         biggest = 0.0_wp
         do j = 1, nj
            do i = 1, ni
               got = DZ*DX*DX*sum(ms%tracers(ms%idx_temperature)%c(i, j, :) - t0f(i, j, :))/DT
               want = -((rd%heat_x(i + 1, j) - rd%heat_x(i, j)) + (rd%heat_y(i, j + 1) - rd%heat_y(i, j)))
               worst = max(worst, abs(got - want))
               biggest = max(biggest, abs(got))
            end do
         end do
         call check(error, run == 1 .or. rd%n_itt > 1, "the second run must take several passes")
         if (.not. allocated(error)) call check(error, biggest > 1.0_wp, "the columns must exchange heat")
         if (.not. allocated(error)) call check(error, worst < 1.0e-7_wp*biggest, "kept flux does not close the column heat")
         call rd%destroy(); call ms%destroy()
         if (allocated(error)) return
      end do
   end subroutine test_kept_flux

   subroutine test_flux_conserves_fast(error)
      type(error_type), allocatable, intent(out) :: error
      fast_batch = 2
      call test_flux_conserves(error)
      fast_batch = 0
   end subroutine test_flux_conserves_fast

   subroutine test_along_isopycnal_zero_fast(error)
      type(error_type), allocatable, intent(out) :: error
      fast_batch = 2
      call test_along_isopycnal_zero(error)
      fast_batch = 0
   end subroutine test_along_isopycnal_zero_fast

   subroutine test_cross_downgradient_fast(error)
      type(error_type), allocatable, intent(out) :: error
      fast_batch = 2
      call test_cross_downgradient(error)
      fast_batch = 0
   end subroutine test_cross_downgradient_fast

   subroutine test_wall_no_leak_fast(error)
      type(error_type), allocatable, intent(out) :: error
      fast_batch = 2
      call test_wall_no_leak(error)
      fast_batch = 0
   end subroutine test_wall_no_leak_fast

   subroutine batch_run(nbatch, nload, c_out, hd_out, hsum0, hsum1)
      !! One Redi step on the heterogeneous `nwork_run` domain carrying T, S and
      !! `nload` load tracers (`n_load_tracers`: registered, then seeded as
      !! copies of S, then load 2.. perturbed so the tracers differ).  `nbatch`
      !! 0 = reference kernels, else the fast path with that `tracer_batch`.
      !! Returns every tracer's c (last index), both hdiff budgets (last index
      !! 1 heat, 2 salt) and each tracer's closed-domain sum(h*c) before/after.
      integer, intent(in) :: nbatch, nload
      real(wp), allocatable, intent(out) :: c_out(:, :, :, :), hd_out(:, :, :, :)
      real(wp), allocatable, intent(out) :: hsum0(:), hsum1(:)
      integer, parameter :: NX = 7, NY = 6, NZ = 10
      real(wp), parameter :: DX = 1000.0_wp, DZ = 40.0_wp, GZ = 0.02_wp
      real(wp), parameter :: GX = 5.0e-5_wp, GY = 2.0e-5_wp, GSX = 1.0e-5_wp
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_metrics_t) :: metrics
      type(ocean_redi_t) :: rd
      type(eos_t) :: eos
      real(wp) :: z_c, x_c, y_c
      integer :: i, j, k, it, ni, nj, nt

      fast_batch = nbatch
      call make_grid(grid, NX, NY, DX)
      ms%nz_ml = NZ
      call ms%init(grid)
      call ocean_load_tracers_register(ms, grid, nload)
      call setup_redi(rd, grid, NZ, khtr=100.0_wp)
      fast_batch = 0
      call make_eos(eos)
      ni = grid%nx_total
      nj = grid%ny_total
      nt = size(ms%tracers)
      ms%u_face_x_layer = 0.0_wp
      ms%v_face_y_layer = 0.0_wp
      do k = 1, NZ
         z_c = (real(k, wp) - 0.5_wp)*DZ
         do j = 1, nj
            y_c = real(j, wp)*DX
            do i = 1, ni
               x_c = real(i, wp)*DX
               ms%tracers(ms%idx_temperature)%c(i, j, k) = T0 + GZ*z_c &
                                                           + GX*x_c*(1.0_wp + 0.3_wp*real(mod(i + 2*j, 3), wp)) + GY*y_c
               ms%tracers(ms%idx_salinity)%c(i, j, k) = S0 + GSX*x_c - GSX*y_c*real(mod(i, 2), wp)
               ms%h_layer(i, j, k) = merge(1.0e-6_wp, DZ, k <= mod(i + j, 3))
            end do
         end do
      end do
      call ocean_load_tracers_seed(ms)
      ! load_001 stays a copy of S; the others get distinct fields.
      do it = 1, nt
         if (it == ms%idx_temperature .or. it == ms%idx_salinity) cycle
         if (it > 2 + 1) then
            ms%tracers(it)%c = ms%tracers(it)%c*(1.0_wp + 0.1_wp*real(it, wp)) &
                               + 0.01_wp*real(it, wp)*ms%tracers(ms%idx_temperature)%c
         end if
      end do
      allocate (c_out(ni, nj, NZ, nt), hd_out(ni, nj, NZ, 2), hsum0(nt), hsum1(nt))
      do it = 1, nt
         hsum0(it) = sum(ms%h_layer(1:ni, 1:nj, :)*ms%tracers(it)%c(1:ni, 1:nj, :))
      end do

      call map_in(ms, metrics, grid, rd, eos)
      call run_redi(grid, metrics, eos, rd, ms)
      do it = 1, nt
         !$acc update self(ms%tracers(it)%c)
      end do
      !$acc update self(ms%heat_budget_hdiff, ms%salt_budget_hdiff)
      call map_out(ms, metrics, rd)
      do it = 1, nt
         c_out(:, :, :, it) = ms%tracers(it)%c(1:ni, 1:nj, :)
         hsum1(it) = sum(ms%h_layer(1:ni, 1:nj, :)*ms%tracers(it)%c(1:ni, 1:nj, :))
      end do
      hd_out(:, :, :, 1) = ms%heat_budget_hdiff(1:ni, 1:nj, :)
      hd_out(:, :, :, 2) = ms%salt_budget_hdiff(1:ni, 1:nj, :)
      call rd%destroy()
      call ms%destroy()
   end subroutine batch_run

   subroutine test_fast_batch_equiv(error)
      !! The fast path batched over tracers, for 6 tracers (T, S, 4 load
      !! tracers) at `tracer_batch` = 1, 4 (last batch holds 2 of 4 slots), 5
      !! (1 of 5), 6 (one full batch) and 8 (batch wider than the tracer
      !! count), including the heat/salt hdiff budgets: every batch size equals
      !! `tracer_batch = 1` BITWISE on every build, and equals the reference
      !! per-tracer kernels bitwise on CPU (FMA contraction off) and within
      !! `REF_REL_TOL` on the device build (different kernels, contracted FMAs).
      !! Also: the load tracer that is a copy of S moves exactly like S (seed +
      !! slot independence), the closed domain conserves sum(h*c) of every
      !! tracer, and the flux is non-trivial.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NLOAD = 4, NB(5) = [1, 4, 5, 6, 8]
      real(wp), allocatable :: c_ref(:, :, :, :), hd_ref(:, :, :, :), h0(:), h1(:)
      real(wp), allocatable :: c_new(:, :, :, :), hd_new(:, :, :, :), g0(:), g1(:)
      real(wp), allocatable :: c_b1(:, :, :, :), hd_b1(:, :, :, :)
      integer :: ib, it, il, ni, nj

      checks: block
         call batch_run(0, NLOAD, c_ref, hd_ref, h0, h1)
         ni = size(c_ref, 1)
         nj = size(c_ref, 2)
         call check(error, size(c_ref, 4), 2 + NLOAD, "n_load_tracers registered N passive tracers")
         if (allocated(error)) exit checks
         do it = 1, size(c_ref, 4)
            call check(error, abs(h1(it) - h0(it)) <= 1.0e-9_wp*abs(h0(it)), "closed domain conserves sum(h*c)")
            if (allocated(error)) exit checks
         end do
         call check(error, maxval(abs(hd_ref(:, :, :, 2))) > 0.0_wp, "the salt hdiff budget must be non-trivial")
         if (allocated(error)) exit checks
         do ib = 1, size(NB)
            call batch_run(NB(ib), NLOAD, c_new, hd_new, g0, g1)
            if (ib == 1) then
               c_b1 = c_new
               hd_b1 = hd_new
            end if
            call check(error, all(c_new == c_b1), "every tracer_batch must equal tracer_batch = 1 bitwise")
            if (allocated(error)) exit checks
            call check(error, all(hd_new == hd_b1), "every tracer_batch's hdiff budgets must equal tracer_batch = 1 bitwise")
            if (allocated(error)) exit checks
            do it = 1, size(c_ref, 4)
               call check(error, all(abs(c_new(:, :, :, it) - c_ref(:, :, :, it)) &
                                     <= REF_REL_TOL*maxval(abs(c_ref(:, :, :, it)))), &
                          "batched fast path must equal the reference (every tracer)")
               if (allocated(error)) exit checks
            end do
            do it = 1, 2
               call check(error, all(abs(hd_new(:, :, :, it) - hd_ref(:, :, :, it)) &
                                     <= REF_REL_TOL*maxval(abs(hd_ref(:, :, :, it)))), &
                          "batched hdiff budgets must equal the reference")
               if (allocated(error)) exit checks
            end do
         end do
         ! load_001 is the seeded copy of S: it must have moved identically.
         il = 3
         call check(error, all(c_ref(:, :, :, il) == c_ref(:, :, :, 1)), &
                    "load_001 (seeded from S) must stay equal to S under Redi")
      end block checks
   end subroutine test_fast_batch_equiv

end module test_ocean_redi
