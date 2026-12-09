!! Sea-ice diagnostics tests (ice_conc / ice_thick / ice_speed / ice_u /
!! ice_v) — the diag-manager wiring for the ice concentration/thickness/
!! velocity read-outs (SPEC_ice-diags.md).  Pure read-out: no ice physics
!! is exercised beyond stamping the state's ice arrays directly, so these
!! tests pin the FILL math (the two-mode gather inlined into
!! `fill_ice_conc_thick_impl`) against the canonical
!! `ice_cell_concentration_impl` (`rdb_ice_state`), plus the registry-level
!! bit-identity guarantee (ice off ⇒ no ice vars registered).
module test_ocean_ice_diags
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_state, only: ocean_state_t, ocean_state_enter_data, ocean_state_exit_data
   use rdb_ocean_diag, only: DIAG_OP_INSTANT, diag_field_stats
   use rdb_ocean_diag_fills, only: register_default_diags, is_canonical_diag_name
   use rdb_ocean_diag_derived, only: register_derived, derived_catalog_size, &
                                     derived_catalog_name, apply_diag_selection
   use rdb_ocean_metrics, only: metrics_fill_cartesian, metrics_finalize
   use rdb_ocean_console_stats, only: compute_ice_totals
   use rdb_ice_state, only: ice_cell_concentration_impl
   use rdb_ice_column, only: ICE_RHO_ICE, ICE_RHO_SNOW
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
   use testdrive, only: error_type, check, new_unittest, unittest_type
   implicit none
   private

   public :: collect_ocean_ice_diags_tests

   integer, parameter :: NX = 6, NY = 4, NZ = 3
   real(wp), parameter :: DX = 1.0_wp
   real(wp), parameter :: TOL = 1.0e-12_wp

contains

   subroutine collect_ocean_ice_diags_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("ice_conc_sum_part_size", test_ice_conc_sum_part_size), &
                  new_unittest("ice_conc_lumped_ncat1", test_ice_conc_lumped_ncat1), &
                  new_unittest("ice_conc_supersaturated_clamp", test_ice_conc_supersaturated_clamp), &
                  new_unittest("ice_thick_mass_over_rho", test_ice_thick_mass_over_rho), &
                  new_unittest("ice_speed_face_average", test_ice_speed_face_average), &
                  new_unittest("ice_diags_land_mask", test_ice_diags_land_mask), &
                  new_unittest("ice_fill_matches_concentration_impl", &
                               test_ice_fill_matches_concentration_impl), &
                  new_unittest("console_ice_totals_reference", test_console_ice_totals_reference), &
                  new_unittest("ice_off_no_ice_diags", test_ice_off_no_ice_diags), &
                  new_unittest("ice_canonical_names", test_ice_canonical_names), &
                  new_unittest("ice_derived_catalog_has_velocity", &
                               test_ice_derived_catalog_has_velocity), &
                  new_unittest("ice_speed_zero_when_ice_off", test_ice_speed_zero_when_ice_off), &
                  new_unittest("ice_conc_thick_ghost_nan_excluded", &
                               test_ice_conc_thick_ghost_nan_excluded), &
                  new_unittest("cice_rate_unit_conversion", test_cice_rate_unit_conversion), &
                  new_unittest("cice_dvidtt_identity_fill", test_cice_dvidtt_identity_fill), &
                  new_unittest("cice_rate_zero_before_window", test_cice_rate_zero_before_window), &
                  new_unittest("cice_hs_part_weighted", test_cice_hs_part_weighted), &
                  new_unittest("cice_tsfc_open_water_freezing", test_cice_tsfc_open_water_freezing), &
                  new_unittest("cice_aliases_opt_in", test_cice_aliases_opt_in), &
                  new_unittest("sis2_registers_no_cice_port_names", test_sis2_registers_no_cice_port_names) &
                  ]
   end subroutine collect_ocean_ice_diags_tests

   subroutine setup_state(grid, state)
      !! Plain ice-OFF setup (mirrors test_ocean_diag's setup_state) — used
      !! by the registry-level bit-identity + ice-off derived-fill tests.
      type(hgrid_t), intent(inout) :: grid
      type(ocean_state_t), intent(inout) :: state
      call grid%init(NX, NY, 1, DX, DX)
      state%multilayer%nz_ml = NZ
      call state%init(grid)
      call metrics_fill_cartesian(state%metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(state%metrics)
   end subroutine setup_state

   subroutine setup_state_ice(grid, state, ncat)
      !! setup_state + the sea-ice slot enabled (ncat categories), so
      !! `state%init` allocates + zero-inits the ice arrays and
      !! `register_default_diags` exposes ice_conc/ice_thick.
      type(hgrid_t), intent(inout) :: grid
      type(ocean_state_t), intent(inout) :: state
      integer, intent(in) :: ncat
      call grid%init(NX, NY, 1, DX, DX)
      state%multilayer%nz_ml = NZ
      state%ice%enable = .true.
      state%ice%ncat = ncat        ! before state%init — sizes the arrays
      call state%init(grid)
      call metrics_fill_cartesian(state%metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(state%metrics)
   end subroutine setup_state_ice

   function find_var(state, name) result(idx)
      !! Scan `state%diag%vars(1:nvars)%name` for `name`; 0 if absent.
      type(ocean_state_t), intent(in) :: state
      character(len=*), intent(in) :: name
      integer :: idx, i
      idx = 0
      do i = 1, state%diag%nvars
         if (trim(state%diag%vars(i)%name) == trim(name)) then
            idx = i
            return
         end if
      end do
   end function find_var

   subroutine test_ice_conc_sum_part_size(error)
      !! ncat=3 ITD mode: part_size(1)=0.3, part_size(2)=0.4 (rest 0) on an
      !! all-wet grid ⇒ ice_conc == 0.7 everywhere (interior + ghosts).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: iconc
      checks: block
         call setup_state_ice(grid, state, ncat=3)
         state%ice%part_size(:, :, 1) = 0.3_wp
         state%ice%part_size(:, :, 2) = 0.4_wp
         state%ice%m_ice(:, :, 1) = 500.0_wp
         state%ice%m_ice(:, :, 2) = 800.0_wp

         call register_default_diags(state, dt_out=1.0_wp)
         iconc = find_var(state, "aice")
         call check(error, iconc > 0, "ice_conc must be registered when ice is on")
         if (allocated(error)) exit checks

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         call check(error, maxval(abs(state%diag%vars(iconc)%output_buffer - 0.7_wp)) < TOL, &
                    "ice_conc should equal sum(part_size(1:2)) = 0.7 everywhere")
      end block checks
      call state%destroy()
   end subroutine test_ice_conc_sum_part_size

   subroutine test_ice_conc_lumped_ncat1(error)
      !! ncat=1 legacy lumped mode: m_ice > 0 on half the columns (i<=4)
      !! ⇒ ice_conc == 1 there, 0 elsewhere.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: iconc, i, j
      real(wp) :: expected
      checks: block
         call setup_state_ice(grid, state, ncat=1)
         do j = 1, NY
            do i = 1, NX
               if (i <= 4) state%ice%m_ice(i, j, 1) = 100.0_wp
            end do
         end do

         call register_default_diags(state, dt_out=1.0_wp)
         iconc = find_var(state, "aice")
         call check(error, iconc > 0, "ice_conc must be registered")
         if (allocated(error)) exit checks

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         do j = 1, NY
            do i = 1, NX
               expected = merge(1.0_wp, 0.0_wp, i <= 4)
               call check(error, &
                          abs(state%diag%vars(iconc)%output_buffer(i, j, 1) - expected) < TOL, &
                          "ice_conc lumped 0/1 pattern mismatch")
               if (allocated(error)) exit checks
            end do
            if (allocated(error)) exit checks
         end do
      end block checks
      call state%destroy()
   end subroutine test_ice_conc_lumped_ncat1

   subroutine test_ice_conc_supersaturated_clamp(error)
      !! The `min(1, Σ part_size)` clamp: ncat=3 with part_size(1)=0.7,
      !! part_size(2)=0.6 (Σ=1.3 > 1) ⇒ ice_conc == 1.0 everywhere.  Guards
      !! the min() — every other ITD test sums ≤ 1, so deleting the clamp
      !! would pass the rest of the suite.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: iconc
      checks: block
         call setup_state_ice(grid, state, ncat=3)
         state%ice%part_size(:, :, 1) = 0.7_wp
         state%ice%part_size(:, :, 2) = 0.6_wp

         call register_default_diags(state, dt_out=1.0_wp)
         iconc = find_var(state, "aice")
         call check(error, iconc > 0, "ice_conc must be registered")
         if (allocated(error)) exit checks

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         call check(error, maxval(abs(state%diag%vars(iconc)%output_buffer - 1.0_wp)) < TOL, &
                    "ice_conc must clamp to 1.0 when Σ part_size = 1.3 > 1")
      end block checks
      call state%destroy()
   end subroutine test_ice_conc_supersaturated_clamp

   subroutine test_ice_thick_mass_over_rho(error)
      !! ice_thick = mice / ICE_RHO_ICE for both the ITD (ncat=3) and the
      !! legacy lumped (ncat=1) mode.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: ithick
      checks: block
         ! ncat=3: part_size(1)=0.5, m_ice(1)=905 => mice=452.5 => 0.5 m.
         call setup_state_ice(grid, state, ncat=3)
         state%ice%part_size(:, :, 1) = 0.5_wp
         state%ice%m_ice(:, :, 1) = 905.0_wp

         call register_default_diags(state, dt_out=1.0_wp)
         ithick = find_var(state, "hi")
         call check(error, ithick > 0, "ice_thick must be registered")
         if (allocated(error)) exit checks

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         call check(error, maxval(abs(state%diag%vars(ithick)%output_buffer - 0.5_wp)) < TOL, &
                    "ice_thick (ITD) should equal 452.5/905 = 0.5 m")
      end block checks
      call state%destroy()

      checks2: block
         ! ncat=1: m_ice = 452.5 => 0.5 m directly (per-cell legacy mode).
         call setup_state_ice(grid, state, ncat=1)
         state%ice%m_ice(:, :, 1) = 452.5_wp

         call register_default_diags(state, dt_out=1.0_wp)
         ithick = find_var(state, "hi")
         if (allocated(error)) goto 900
         call check(error, ithick > 0, "ice_thick must be registered (ncat=1)")
         if (allocated(error)) exit checks2

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         call check(error, maxval(abs(state%diag%vars(ithick)%output_buffer - 0.5_wp)) < TOL, &
                    "ice_thick (lumped) should equal 452.5/905 = 0.5 m")
      end block checks2
900   continue
      call state%destroy()
   end subroutine test_ice_thick_mass_over_rho

   subroutine test_ice_speed_face_average(error)
      !! Derived ice_speed/ice_u/ice_v.  u_ice is SPATIALLY VARYING
      !! (`u_ice(i,j)=0.05*i`, so u(i)/=u(i+1)) to pin the two-face
      !! average — a no-average `buf=u_ice(i,j)` would give 0.15 at cell
      !! (3,2), not the correct 0.175.  v_ice is uniform-NEGATIVE (-0.2)
      !! to pin the sign (a stray abs would flip it).  Asserted at the
      !! interior T-cell (3,2): with `grid%init(NX,NY,1)` (nghost=1) the
      !! physical interior is i in [2,7], j in [2,5], and both u_ice(3,2)
      !! and u_ice(4,2) are in bounds (u_ice is (nx_total+1, ny_total)).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: ispd, iu, iv, i, j
      real(wp), parameter :: EXP_U = 0.5_wp*(0.05_wp*3.0_wp + 0.05_wp*4.0_wp)  ! 0.175
      real(wp), parameter :: EXP_V = -0.2_wp
      real(wp), parameter :: EXP_SPD = sqrt(EXP_U*EXP_U + EXP_V*EXP_V)
      checks: block
         call setup_state_ice(grid, state, ncat=3)
         do j = 1, size(state%ice%u_ice, 2)
            do i = 1, size(state%ice%u_ice, 1)
               state%ice%u_ice(i, j) = 0.05_wp*real(i, wp)
            end do
         end do
         state%ice%v_ice = -0.2_wp

         call register_derived(state, "ice_speed", time_op=DIAG_OP_INSTANT, dt_out=1.0_wp)
         call register_derived(state, "ice_u", time_op=DIAG_OP_INSTANT, dt_out=1.0_wp)
         call register_derived(state, "ice_v", time_op=DIAG_OP_INSTANT, dt_out=1.0_wp)
         ispd = find_var(state, "ice_speed")
         iu = find_var(state, "ice_u")
         iv = find_var(state, "ice_v")
         call check(error, ispd > 0 .and. iu > 0 .and. iv > 0, &
                    "ice_speed/ice_u/ice_v must all register")
         if (allocated(error)) exit checks

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         call check(error, abs(state%diag%vars(iu)%output_buffer(3, 2, 1) - EXP_U) < TOL, &
                    "ice_u(3,2) must be the two-face average 0.5*(0.15+0.20)=0.175")
         if (allocated(error)) exit checks
         call check(error, abs(state%diag%vars(iv)%output_buffer(3, 2, 1) - EXP_V) < TOL, &
                    "ice_v(3,2) must be the signed -0.2 (no stray abs)")
         if (allocated(error)) exit checks
         call check(error, abs(state%diag%vars(ispd)%output_buffer(3, 2, 1) - EXP_SPD) < TOL, &
                    "ice_speed(3,2) must be sqrt(0.175^2 + 0.2^2)")
      end block checks
      call state%destroy()
   end subroutine test_ice_speed_face_average

   subroutine test_ice_diags_land_mask(error)
      !! A land cell (wet_T=0) reads the IEEE NaN missing-data sentinel
      !! for both conc + thick (matching `fill_tracer_impl`'s land
      !! convention, same as the ghost ring -- see
      !! `test_ice_conc_thick_ghost_nan_excluded`); neighbours are
      !! unaffected. Before the ghost/land NaN-sentinel fix this read a
      !! plain 0.0, a LEGAL concentration value that `diag_field_stats`
      !! could not tell apart from "no ice here".
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: iconc, ithick
      checks: block
         call setup_state_ice(grid, state, ncat=3)
         state%ice%part_size(:, :, 1) = 0.3_wp
         state%ice%part_size(:, :, 2) = 0.4_wp
         state%ice%m_ice(:, :, 1) = 500.0_wp
         state%ice%m_ice(:, :, 2) = 800.0_wp

         ! Land-mask stamp AFTER metrics_finalize, BEFORE enter_data.
         state%metrics%wet_T(2, 2) = 0.0_wp

         call register_default_diags(state, dt_out=1.0_wp)
         iconc = find_var(state, "aice")
         ithick = find_var(state, "hi")
         call check(error, iconc > 0 .and. ithick > 0, "ice diags must be registered")
         if (allocated(error)) exit checks

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         call check(error, ieee_is_nan(state%diag%vars(iconc)%output_buffer(2, 2, 1)), &
                    "land cell ice_conc should be the NaN sentinel")
         if (allocated(error)) exit checks
         call check(error, ieee_is_nan(state%diag%vars(ithick)%output_buffer(2, 2, 1)), &
                    "land cell ice_thick should be the NaN sentinel")
         if (allocated(error)) exit checks
         call check(error, abs(state%diag%vars(iconc)%output_buffer(3, 2, 1) - 0.7_wp) < TOL, &
                    "neighbouring wet cell ice_conc should be unaffected (0.7)")
      end block checks
      call state%destroy()
   end subroutine test_ice_diags_land_mask

   subroutine test_ice_fill_matches_concentration_impl(error)
      !! Anti-divergence gate: a non-uniform part_size/m_ice pattern run
      !! through the diag-manager fills must match the host-side
      !! `ice_cell_concentration_impl` (the canonical two-mode gather) to
      !! FP round-off, so the aggregates the fills now read
      !! (`ice_aggregates_fill`, D1.6) cannot silently diverge from the
      !! EVP/coupler view.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: iconc, ithick, i, j, c, nx, ny, ncat
      real(wp), allocatable :: m_snow(:, :, :), mis(:, :), mice(:, :), ci(:, :)
      checks: block
         ncat = 3
         call setup_state_ice(grid, state, ncat=ncat)
         nx = grid%nx_total
         ny = grid%ny_total
         do c = 1, ncat
            do j = 1, ny
               do i = 1, nx
                  state%ice%part_size(i, j, c) = 0.1_wp*real(c, wp) + 0.01_wp*real(i, wp)
                  state%ice%m_ice(i, j, c) = 50.0_wp*real(c, wp) + real(j, wp)
               end do
            end do
         end do

         call register_default_diags(state, dt_out=1.0_wp)
         iconc = find_var(state, "aice")
         ithick = find_var(state, "hi")
         call check(error, iconc > 0 .and. ithick > 0, "ice diags must be registered")
         if (allocated(error)) exit checks

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         allocate (m_snow(nx, ny, ncat), source=0.0_wp)
         allocate (mis(nx, ny), mice(nx, ny), ci(nx, ny))
         call ice_cell_concentration_impl(state%metrics%wet_T, state%ice%part_size, &
                                          state%ice%m_ice, m_snow, mis, mice, ci, &
                                          ncat, nx, ny)

         call check(error, &
                    maxval(abs(state%diag%vars(iconc)%output_buffer(:, :, 1) - ci)) < TOL, &
                    "ice_conc fill must match ice_cell_concentration_impl's ci")
         if (allocated(error)) exit checks
         call check(error, &
                    maxval(abs(state%diag%vars(ithick)%output_buffer(:, :, 1) &
                               - mice/ICE_RHO_ICE)) < TOL, &
                    "ice_thick fill must match ice_cell_concentration_impl's mice/ICE_RHO_ICE")
      end block checks
      call state%destroy()
   end subroutine test_ice_fill_matches_concentration_impl

   subroutine test_console_ice_totals_reference(error)
      !! Pins the console-side `compute_ice_totals` (`rdb_ocean_console_stats`,
      !! which since D1.6 reads the `aice`/`vice` aggregates like the fills do)
      !! against a hand-computed reference, so it cannot silently drift from
      !! the fills / `ice_cell_concentration_impl` convention (the
      !! anti-divergence fill test covers the fills' view).
      !! Reuses the supersaturated column (Σ part_size = 1.3 ⇒ ci clamps to 1)
      !! with a known mice.  `compute_ice_totals` reads its inputs on-DEVICE
      !! (!$acc reductions), so bracket the call with enter/exit_data; the out
      !! scalars are host-written by the reduction.  N_phys / areaT are derived
      !! from the grid so the goldens self-adjust if the constants change.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: nphys
      real(wp) :: area, wet_area, ci_area, hi_area
      real(wp) :: expected_wet, expected_ci, expected_hi
      real(wp), parameter :: MICE = 0.7_wp*905.0_wp + 0.6_wp*905.0_wp  ! 1176.5
      checks: block
         call setup_state_ice(grid, state, ncat=3)
         state%ice%part_size(:, :, 1) = 0.7_wp
         state%ice%part_size(:, :, 2) = 0.6_wp
         state%ice%m_ice(:, :, 1) = 905.0_wp
         state%ice%m_ice(:, :, 2) = 905.0_wp

         nphys = (grid%nx_total - 2*grid%nghost)*(grid%ny_total - 2*grid%nghost)
         area = state%metrics%areaT(2, 2)
         expected_wet = real(nphys, wp)*area
         expected_ci = 1.0_wp*real(nphys, wp)*area          ! ci clamped to 1
         expected_hi = (MICE/ICE_RHO_ICE)*real(nphys, wp)*area

         call ocean_state_enter_data(state)
         call compute_ice_totals(state%metrics%wet_T, state%metrics%areaT, &
                                 state%ice%aice, state%ice%vice, grid%nghost, &
                                 wet_area, ci_area, hi_area)
         call ocean_state_exit_data(state)

         call check(error, abs(wet_area - expected_wet) < TOL, &
                    "compute_ice_totals wet_area = N_phys * areaT")
         if (allocated(error)) exit checks
         call check(error, abs(ci_area - expected_ci) < TOL, &
                    "compute_ice_totals ci_area = clamped-1 conc * N_phys * areaT")
         if (allocated(error)) exit checks
         call check(error, abs(hi_area - expected_hi) < TOL, &
                    "compute_ice_totals hi_area = (mice/ICE_RHO_ICE) * N_phys * areaT")
      end block checks
      call state%destroy()
   end subroutine test_console_ice_totals_reference

   subroutine test_ice_off_no_ice_diags(error)
      !! Registry-level bit-identity: ice OFF ⇒ no ice_conc / ice_thick
      !! registered. (Membership contract only — the total var COUNT is
      !! deliberately not asserted; it couples this test to the unrelated
      !! size of the default diag set.)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      checks: block
         call setup_state(grid, state)
         call register_default_diags(state, dt_out=3600.0_wp)

         call check(error, find_var(state, "aice") == 0, "ice_conc absent when ice is off")
         if (allocated(error)) exit checks
         call check(error, find_var(state, "hi") == 0, "ice_thick absent when ice is off")
      end block checks
      call state%destroy()
   end subroutine test_ice_off_no_ice_diags

   subroutine test_ice_canonical_names(error)
      !! ice_conc/ice_thick are canonical; ice_speed routes to the derived
      !! catalog (not canonical).
      type(error_type), allocatable, intent(out) :: error
      checks: block
         call check(error, is_canonical_diag_name("ice_conc"), "ice_conc is canonical")
         if (allocated(error)) exit checks
         call check(error, is_canonical_diag_name("ice_thick"), "ice_thick is canonical")
         if (allocated(error)) exit checks
         call check(error,.not. is_canonical_diag_name("ice_speed"), &
                    "ice_speed is derived, not canonical")
      end block checks
   end subroutine test_ice_canonical_names

   subroutine test_ice_derived_catalog_has_velocity(error)
      !! The derived catalog LISTS ice_speed/ice_u/ice_v. (Membership only
      !! — the total catalog SIZE is deliberately not asserted; it couples
      !! this test to the unrelated count of derived diagnostics.)
      type(error_type), allocatable, intent(out) :: error
      integer :: n, i
      logical :: has_speed, has_u, has_v
      checks: block
         n = derived_catalog_size()
         has_speed = .false.
         has_u = .false.
         has_v = .false.
         do i = 1, n
            if (trim(derived_catalog_name(i)) == "ice_speed") has_speed = .true.
            if (trim(derived_catalog_name(i)) == "ice_u") has_u = .true.
            if (trim(derived_catalog_name(i)) == "ice_v") has_v = .true.
         end do
         call check(error, has_speed .and. has_u .and. has_v, &
                    "catalog must list ice_speed, ice_u, ice_v")
      end block checks
   end subroutine test_ice_derived_catalog_has_velocity

   subroutine test_ice_speed_zero_when_ice_off(error)
      !! ice_speed named on an ice-off run gets a zero field, not a crash
      !! (the is_init shim guard).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: ispd
      checks: block
         call setup_state(grid, state)
         call register_derived(state, "ice_speed", time_op=DIAG_OP_INSTANT, dt_out=1.0_wp)
         ispd = find_var(state, "ice_speed")
         call check(error, ispd > 0, "ice_speed should register even with ice off")
         if (allocated(error)) exit checks

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         call check(error, maxval(abs(state%diag%vars(ispd)%output_buffer)) < TOL, &
                    "ice_speed buffer should be all zeros with ice off")
      end block checks
      call state%destroy()
   end subroutine test_ice_speed_zero_when_ice_off

   subroutine test_ice_conc_thick_ghost_nan_excluded(error)
      !! Regression for the ghost-ring dilution bug: a fully ice-covered
      !! domain (every wet cell at conc=1) used to read `ice_conc`/
      !! `ice_thick` as a plain 0.0 on the ghost ring (`fill_ice_conc_
      !! thick_impl` had no NaN-sentinel branch for `wet_T <= 0.5`, unlike
      !! every other diag fill), so `diag_field_stats`'s mean counted the
      !! ghost ring as "0% ice" ocean and the console/NetCDF mean read
      !! `nphys/ntotal` instead of 1.0 (e.g. 1200/1496 = 0.802139 on a
      !! 40x30/nghost=2 all-wet grid; 400/576 = 0.694444 on 20x20).  This
      !! pins (1) the ghost ring is the IEEE NaN missing-data sentinel,
      !! matching `fill_tracer_impl`'s convention, and (2) `diag_field_
      !! stats`'s finite-cell mean is exactly 1.0 over N_phys cells, not
      !! diluted by the N_total - N_phys ghost ring.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: iconc, ithick, nphys, ntotal, n_valid, n_total
      real(wp) :: vmin, vmax, vmean
      checks: block
         call setup_state_ice(grid, state, ncat=1)
         ! Fully covered: m_ice > 0 everywhere (host array, incl. ghosts;
         ! only the PHYSICAL range is counted as "wet" by metrics%wet_T).
         state%ice%m_ice(:, :, 1) = 500.0_wp

         ! `metrics_fill_cartesian`/`metrics_finalize` leave an all-wet
         ! test grid wet everywhere, INCLUDING the ghost ring (the real
         ! driver's topography + boundary setup is what zeroes it) -- so
         ! stamp the ghost ring explicitly here, the same way
         ! `test_ice_diags_land_mask` stamps a land cell, AFTER
         ! metrics_finalize and BEFORE enter_data (nghost=1 on this
         ! fixture: a single-cell border).
         state%metrics%wet_T(1, :) = 0.0_wp
         state%metrics%wet_T(grid%nx_total, :) = 0.0_wp
         state%metrics%wet_T(:, 1) = 0.0_wp
         state%metrics%wet_T(:, grid%ny_total) = 0.0_wp

         call register_default_diags(state, dt_out=1.0_wp)
         iconc = find_var(state, "aice")
         ithick = find_var(state, "hi")
         call check(error, iconc > 0 .and. ithick > 0, "ice diags must be registered")
         if (allocated(error)) exit checks

         call ocean_state_enter_data(state)
         call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
         call ocean_state_exit_data(state)

         ! Corner ghost cell (1,1) is never physical (nghost=1 here) -- must
         ! be the NaN sentinel, not 0.
         call check(error, ieee_is_nan(state%diag%vars(iconc)%output_buffer(1, 1, 1)), &
                    "ghost-ring ice_conc must be the NaN sentinel, not 0.0")
         if (allocated(error)) exit checks
         call check(error, ieee_is_nan(state%diag%vars(ithick)%output_buffer(1, 1, 1)), &
                    "ghost-ring ice_thick must be the NaN sentinel, not 0.0")
         if (allocated(error)) exit checks

         ! A wet interior cell must stay exactly 1.0 / 500/ICE_RHO_ICE --
         ! the NaN sentinel must not have leaked past the ghost ring.
         call check(error, abs(state%diag%vars(iconc)%output_buffer(3, 2, 1) - 1.0_wp) < TOL, &
                    "interior wet cell ice_conc must stay 1.0")
         if (allocated(error)) exit checks

         nphys = (grid%nx_total - 2*grid%nghost)*(grid%ny_total - 2*grid%nghost)
         ntotal = grid%nx_total*grid%ny_total
         call check(error, nphys < ntotal, "test grid must actually carry a ghost ring")
         if (allocated(error)) exit checks

         call diag_field_stats(state%diag%vars(iconc)%output_buffer, .false., &
                               vmin, vmax, vmean, n_valid, n_total)
         call check(error, n_total == ntotal, "diag_field_stats n_total must be the full buffer")
         if (allocated(error)) exit checks
         call check(error, n_valid == nphys, &
                    "diag_field_stats must exclude exactly the ghost ring from n_valid")
         if (allocated(error)) exit checks
         call check(error, abs(vmean - 1.0_wp) < TOL, &
                    "ice_conc mean must be the wet-cell mean (1.0), not diluted by ghosts")
         if (allocated(error)) exit checks

         call diag_field_stats(state%diag%vars(ithick)%output_buffer, .false., &
                               vmin, vmax, vmean, n_valid, n_total)
         call check(error, n_valid == nphys, &
                    "ice_thick n_valid must also exclude the ghost ring")
         if (allocated(error)) exit checks
         call check(error, abs(vmean - 500.0_wp/ICE_RHO_ICE) < TOL, &
                    "ice_thick mean must be the wet-cell mean, not diluted by ghosts")
      end block checks
      call state%destroy()
   end subroutine test_ice_conc_thick_ghost_nan_excluded

   subroutine run_one_step(state)
      !! Enter the device map, take one diag step (cadence fires at dt_out
      !! = 1), pull the host outputs back. Mirrors the existing read-outs.
      type(ocean_state_t), intent(inout) :: state
      call ocean_state_enter_data(state)
      call state%diag%step(state, dt=1.0_wp, t=1.0_wp)
      call ocean_state_exit_data(state)
   end subroutine run_one_step

   subroutine test_cice_rate_unit_conversion(error)
      !! A window mass m = rho_i*dt_win*1e-6 over dt_win = 3600 s is a
      !! thickness change of 1e-6 m/s = 8.64 cm/day (CICE `mps_to_cmpdy`).
      !! Stamps `m_congel_win` and checks the `congel` read-out; `hs` from
      !! a snow mass of 330*0.2 kg/m^2 at ncat=1 must read 0.2 m; `meltl`
      !! must be identically zero (no lateral melt scheme).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: icon, ihs, ilat
      checks: block
         call setup_state_ice(grid, state, ncat=1)
         state%ice%dt_win = 3600.0_wp
         state%ice%m_congel_win = ICE_RHO_ICE*3600.0_wp*1.0e-6_wp
         state%ice%m_snow(:, :, 1) = ICE_RHO_SNOW*0.2_wp
         state%ice%part_size(:, :, 1) = 1.0_wp
         call register_default_diags(state, dt_out=1.0_wp)
         icon = find_var(state, "congel")
         ihs = find_var(state, "hs")
         ilat = find_var(state, "meltl")
         call check(error, icon > 0 .and. ihs > 0 .and. ilat > 0, &
                    "congel, hs and meltl must register when ice + thermo are on")
         if (allocated(error)) exit checks
         call run_one_step(state)
         call check(error, maxval(abs(state%diag%vars(icon)%output_buffer(2:NX - 1, 2:NY - 1, 1) &
                                      - 8.64_wp)) < TOL, &
                    "congel must read 1e-6 m/s = 8.64 cm/day (mps_to_cmpdy)")
         if (allocated(error)) exit checks
         call check(error, maxval(abs(state%diag%vars(ihs)%output_buffer(2:NX - 1, 2:NY - 1, 1) &
                                      - 0.2_wp)) < TOL, &
                    "hs must equal m_snow/ICE_RHO_SNOW = 0.2 m")
         if (allocated(error)) exit checks
         call check(error, maxval(abs(state%diag%vars(ilat)%output_buffer(2:NX - 1, 2:NY - 1, 1))) &
                    == 0.0_wp, "meltl must be identically zero")
      end block checks
      call state%destroy()
   end subroutine test_cice_rate_unit_conversion

   subroutine test_cice_dvidtt_identity_fill(error)
      !! dvidtt = congel + frazil + snoice - meltt - meltb, in cm/day. With
      !! congel = 1e-6 m/s and meltb = 3e-6 m/s (others 0) the tendency is
      !! (1 - 3)*8.64 = -17.28 cm/day, and the melt-only read-out is exact.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: idv, ibot
      checks: block
         call setup_state_ice(grid, state, ncat=1)
         state%ice%dt_win = 3600.0_wp
         state%ice%m_congel_win = ICE_RHO_ICE*3600.0_wp*1.0e-6_wp
         state%ice%m_meltb_win = ICE_RHO_ICE*3600.0_wp*3.0e-6_wp
         state%ice%part_size(:, :, 1) = 1.0_wp
         call register_default_diags(state, dt_out=1.0_wp)
         idv = find_var(state, "dvidtt")
         ibot = find_var(state, "meltb")
         call check(error, idv > 0 .and. ibot > 0, "dvidtt and meltb must register")
         if (allocated(error)) exit checks
         call run_one_step(state)
         call check(error, maxval(abs(state%diag%vars(idv)%output_buffer(2:NX - 1, 2:NY - 1, 1) &
                                      + 17.28_wp)) < TOL, &
                    "dvidtt must equal (congel - meltb) = -17.28 cm/day")
         if (allocated(error)) exit checks
         call check(error, maxval(abs(state%diag%vars(ibot)%output_buffer(2:NX - 1, 2:NY - 1, 1) &
                                      - 25.92_wp)) < TOL, &
                    "meltb must read 3e-6 m/s = 25.92 cm/day")
      end block checks
      call state%destroy()
   end subroutine test_cice_dvidtt_identity_fill

   subroutine test_cice_rate_zero_before_window(error)
      !! Before the first thermo window `dt_win = 0`: a stamped window mass
      !! must NOT divide by zero -- the rate reads exactly 0 (no Inf/NaN on
      !! an ice-covered wet cell).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: icon
      checks: block
         call setup_state_ice(grid, state, ncat=1)
         state%ice%part_size(:, :, 1) = 1.0_wp
         state%ice%m_congel_win = 1.0_wp
         state%ice%dt_win = 0.0_wp
         call register_default_diags(state, dt_out=1.0_wp)
         icon = find_var(state, "congel")
         call check(error, icon > 0, "congel must register")
         if (allocated(error)) exit checks
         call run_one_step(state)
         call check(error, all(state%diag%vars(icon)%output_buffer(2:NX - 1, 2:NY - 1, 1) == 0.0_wp), &
                    "congel must read exactly 0 before the first thermo window")
      end block checks
      call state%destroy()
   end subroutine test_cice_rate_zero_before_window

   subroutine test_cice_hs_part_weighted(error)
      !! ncat=3 ITD: hs = sum_c part_size_c * m_snow_c / ICE_RHO_SNOW.
      !! part 0.3 with 0.1 m of snow and part 0.4 with 0.2 m ==> 0.11 m.
      !! A bug that forgets the part weight reads 0.3 m (0.1 + 0.2).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: ihs
      checks: block
         call setup_state_ice(grid, state, ncat=3)
         state%ice%part_size(:, :, 1) = 0.3_wp
         state%ice%part_size(:, :, 2) = 0.4_wp
         state%ice%m_ice(:, :, 1) = 500.0_wp
         state%ice%m_ice(:, :, 2) = 800.0_wp
         state%ice%m_snow(:, :, 1) = ICE_RHO_SNOW*0.1_wp
         state%ice%m_snow(:, :, 2) = ICE_RHO_SNOW*0.2_wp
         call register_default_diags(state, dt_out=1.0_wp)
         ihs = find_var(state, "hs")
         call check(error, ihs > 0, "hs must register")
         if (allocated(error)) exit checks
         call run_one_step(state)
         call check(error, maxval(abs(state%diag%vars(ihs)%output_buffer(2:NX - 1, 2:NY - 1, 1) &
                                      - 0.11_wp)) < TOL, &
                    "hs must be the part-weighted snow thickness, 0.11 m")
      end block checks
      call state%destroy()
   end subroutine test_cice_hs_part_weighted

   subroutine test_cice_tsfc_open_water_freezing(error)
      !! CICE aggregate Tsfc: 0.7 ice cover at -4 degC plus 0.3 open water at
      !! the seawater freezing temperature (-1.8 degC) => -3.34 degC. A bug
      !! that averages only the ice reads -4.0; one that takes open water as
      !! 0 degC reads -2.8.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: itsfc
      checks: block
         call setup_state_ice(grid, state, ncat=3)
         state%ice%part_size(:, :, 1) = 0.3_wp
         state%ice%part_size(:, :, 2) = 0.4_wp
         state%ice%m_ice(:, :, 1) = 500.0_wp
         state%ice%m_ice(:, :, 2) = 800.0_wp
         state%ice%tsurf_out(:, :, 1) = -4.0_wp
         state%ice%tsurf_out(:, :, 2) = -4.0_wp
         state%ice%tfw_seam(:, :) = -1.8_wp
         call register_default_diags(state, dt_out=1.0_wp)
         itsfc = find_var(state, "Tsfc")
         call check(error, itsfc > 0, "Tsfc must register")
         if (allocated(error)) exit checks
         call run_one_step(state)
         call check(error, maxval(abs(state%diag%vars(itsfc)%output_buffer(2:NX - 1, 2:NY - 1, 1) &
                                      + 3.34_wp)) < TOL, &
                    "Tsfc must be the area-weighted mean with open water at freezing (-3.34)")
      end block checks
      call state%destroy()
   end subroutine test_cice_tsfc_open_water_freezing

   subroutine test_cice_aliases_opt_in(error)
      !! Default ice-on output carries the CICE names (aice, hi) and NOT the
      !! old ice_conc/ice_thick; naming ice_conc in `diags` brings it back;
      !! uvel/vvel are derived aliases of the drift velocities. With ice OFF
      !! the CICE names are absent (gated).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid, grid2, grid3
      type(ocean_state_t) :: st_def, st_sel, st_off
      checks: block
         call setup_state_ice(grid, st_def, ncat=1)
         call register_default_diags(st_def, dt_out=1.0_wp)
         call check(error, find_var(st_def, "aice") > 0 .and. find_var(st_def, "hi") > 0, &
                    "aice and hi are the default ice-on outputs")
         if (allocated(error)) exit checks
         call check(error, find_var(st_def, "ice_conc") == 0 .and. &
                    find_var(st_def, "ice_thick") == 0, &
                    "ice_conc / ice_thick are NOT default outputs any more")
         if (allocated(error)) exit checks

         call setup_state_ice(grid2, st_sel, ncat=1)
         call apply_diag_selection(st_sel, "ice_conc", dt_out=1.0_wp)
         call check(error, find_var(st_sel, "ice_conc") > 0, &
                    "diags = ice_conc must bring the opt-in alias back")
         if (allocated(error)) exit checks
         call register_derived(st_sel, "uvel", dt_out=1.0_wp)
         call register_derived(st_sel, "vvel", dt_out=1.0_wp)
         call check(error, find_var(st_sel, "uvel") > 0 .and. find_var(st_sel, "vvel") > 0, &
                    "uvel / vvel must register as derived ice-velocity aliases")
         if (allocated(error)) exit checks

         call setup_state(grid3, st_off)
         call register_default_diags(st_off, dt_out=1.0_wp)
         call check(error, find_var(st_off, "congel") == 0 .and. find_var(st_off, "Tsfc") == 0, &
                    "CICE ice diagnostics absent when ice is off")
      end block checks
      call st_def%destroy()
      call st_sel%destroy()
      call st_off%destroy()
   end subroutine test_cice_aliases_opt_in

   subroutine test_sis2_registers_no_cice_port_names(error)
      !! The default `scheme = "sis2"` registers exactly the set it always did: the CICE-port-only names
      !! (`dvidtd`, `daidtt`, `daidtd`, `albsni` and the `_ai` fluxes) are absent, the rates are there.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: st
      character(len=10), parameter :: NEW_NAMES(13) = [character(len=10) :: "dvidtd", "daidtt", "daidtd", "albsni", &
                                                                     "fswabs_ai", "fswthru_ai", "flwup_ai", "fsens_ai", "flat_ai", &
                                                                                      "fhocn_ai", "fresh_ai", "fsalt_ai", "evap_ai"]
      character(len=8), parameter :: OLD_NAMES(11) = [character(len=8) :: "aice", "hi", "hs", "Tsfc", "congel", &
                                                                            "frazil", "snoice", "meltt", "meltb", "meltl", "dvidtt"]
      integer :: i

      call setup_state_ice(grid, st, ncat=1)
      st%dyn%enable_thermodynamics = .true.
      call register_default_diags(st, dt_out=1.0_wp)
      do i = 1, size(OLD_NAMES)
         call check(error, find_var(st, trim(OLD_NAMES(i))) > 0, trim(OLD_NAMES(i))//" is registered under sis2")
         if (allocated(error)) exit
      end do
      if (.not. allocated(error)) then
         do i = 1, size(NEW_NAMES)
            call check(error, find_var(st, trim(NEW_NAMES(i))) == 0, trim(NEW_NAMES(i))//" is NOT registered under sis2")
            if (allocated(error)) exit
         end do
      end if
      call st%destroy()
   end subroutine test_sis2_registers_no_cice_port_names

end module test_ocean_ice_diags
