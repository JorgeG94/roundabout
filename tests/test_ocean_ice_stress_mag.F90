!! Gates for the cell-centred surface-stress magnitude `stress_mag` under sea ice.
!!
!! `stress_mag` is the only source KPP (`rdb_ocean_vmix`) and EPBL (`rdb_ocean_epbl`) take
!! the surface friction velocity from, `u_* = sqrt(|tau| / rho0)`. The sea-ice coupler
!! (`ice_ocean_stress_flux`) overwrites `tau_x`/`tau_y` every outer step with the
!! concentration-weighted blend of wind stress and the EVP ice->ocean drag. A `stress_mag`
!! filled only at configure time keeps both schemes on the configure-time wind.
!!
!!   1. `full_cover_tracks_drag`: zero wind, full cover, non-zero drag: `stress_mag` equals
!!      `|(fxoc, fyoc)|`.
!!   2. `ice_free_wind_bitident`: zero concentration, so the blend reproduces the wind and
!!      `stress_mag` is BIT-IDENTICAL to its configure-time value.
!!   3. `partial_cover_consistent`: mixed cover, `stress_mag` matches the magnitude of the tau
!!      pair the blend produced and differs from both the pure-wind and pure-drag magnitudes,
!!      so gate 1 cannot pass on a stale field.
!!   4. `coast_full_cover_no_wind`: coasts and one-cell straits at full cover, no drag, wind on:
!!      `stress_mag` is 0 in every wet cell (a closed face keeps no wind).
!!   5. `wall_full_cover_no_wind`: the same at the domain walls, with dry and with wet wall ghosts.
!!   6. `coast_partial_cover`: every wet/dry pair of a face at partial cover, against the host.
!!   7. `periodic_seam_mean`, `periodic_y_seam_mean`, `fold_seam_mean`: a seam face keeps the two-cell mean.
!!
!! mem:separate (template `test_open_boundary_out_closes`): every object and its scratch
!! companion is mapped before each kernel call, host inputs ride on `copyin`, and assertions
!! follow an `!$acc update self` of COMPONENT arrays, never the aggregate derived type. The
!! coupler's blend scratch is released by `ice_ocean_stress_cleanup`.
module test_ocean_ice_stress_mag
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_ice_column, only: ICE_RHO_ICE
   use rdb_ice_state, only: ocean_sea_ice_t
   use rdb_ice_ocean_coupler, only: ice_ocean_stress_flux, ice_ocean_stress_cleanup
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_decomp, only: decomp_t, decomp_init
   use rdb_ocean_halo, only: ocean_halo_init, ocean_halo_destroy
   implicit none
   private

   public :: collect_ocean_ice_stress_mag_tests

   integer, parameter :: NGHOST = 3
   integer, parameter :: NXP = 4, NYP = 4
   integer, parameter :: NCOAST = 6
      !! Physical extent, in both directions, of the coast and wall cases.
   real(wp), parameter :: COVER = 0.6_wp
   real(wp), parameter :: DX = 2000.0_wp

   ! Ice->ocean drag (Pa) the EVP core would have left in `fxoc`/`fyoc`.
   real(wp), parameter :: FXOC = 0.7_wp
   real(wp), parameter :: FYOC = -0.2_wp
   ! Atmospheric stress snapshot (Pa) — gate 2/3 only; gate 1 runs windless.
   real(wp), parameter :: WIND_X = 0.3_wp
   real(wp), parameter :: WIND_Y = 0.1_wp

   real(wp), parameter :: TOL = 8.0_wp*epsilon(1.0_wp)

contains

   subroutine collect_ocean_ice_stress_mag_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("full_cover_tracks_drag", test_full_cover_tracks_drag), &
                  new_unittest("ice_free_wind_bitident", test_ice_free_wind_bitident), &
                  new_unittest("partial_cover_consistent", test_partial_cover_consistent), &
                  new_unittest("coast_full_cover_no_wind", test_coast_full_cover), &
                  new_unittest("wall_full_cover_no_wind", test_wall_full_cover), &
                  new_unittest("coast_partial_cover", test_coast_partial_cover), &
                  new_unittest("periodic_seam_mean", test_periodic_seam_mean), &
                  new_unittest("periodic_y_seam_mean", test_periodic_y_seam_mean), &
                  new_unittest("fold_seam_mean", test_fold_seam_mean) &
                  ]
   end subroutine collect_ocean_ice_stress_mag_tests

   ! =====================================================================
   ! Gate 1: full ice cover, zero wind -> stress_mag == |ice-ocean drag|
   ! =====================================================================

   subroutine test_full_cover_tracks_drag(error)
      !! The discriminating case.  Wind is IDENTICALLY ZERO, so the
      !! configure-time `stress_mag` is 0 everywhere; ice covers every cell
      !! (ghosts included, so `a_u == a_v == 1` at every face and the blend
      !! is the exact identity `tau = fxoc`).  A correct `stress_mag` is
      !! `sqrt(FXOC^2 + FYOC^2)`; the pre-fix code leaves 0, which is
      !! `u_* = 0` — KPP/EPBL wind mixing silently switched off under ice.
      type(error_type), allocatable, intent(out) :: error

      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(ocean_sea_ice_t) :: ice
      type(ocean_surface_stress_t) :: stress
      real(wp) :: expected

      expected = sqrt(FXOC*FXOC + FYOC*FYOC)

      call grid%init(NXP, NYP, NGHOST, DX, DX)
      call make_cartesian_metrics(metrics, grid)
      call make_ice(ice, grid)
      call stress%init(grid, nz_ml=1)

      ! Windless: this also seeds `stress_mag = 0` host-side.
      call stress%set_wind_stress_const(0.0_wp, 0.0_wp)
      ice%tau_a_x = 0.0_wp
      ice%tau_a_y = 0.0_wp
      ice%fxoc = FXOC
      ice%fyoc = FYOC
      ! Full cover EVERYWHERE, ghost rows included: `ncat == 1` is the
      ! lumped mode, where any positive `m_ice` on a wet cell gives ci = 1.
      ice%m_ice = 3.0_wp*ICE_RHO_ICE
      ice%m_snow = 0.0_wp

      checks: block
         !$omp target enter data map(to: ice)
         call ice%enter_data()
         !$omp target enter data map(to: stress)
         call stress%enter_data()
         ! `metrics%wet_T` is read on-device by `ice_cell_concentration_impl`
         ! inside `ice_ocean_stress_flux`, and `make_cartesian_metrics`
         ! already mapped it (parent + arrays) — do NOT re-map here, or the
         ! paired unmap below would leave it at presentcount 1 on-device.

         call ice_ocean_stress_flux(metrics, stress, ice)

         ! Component arrays only — never `update self(stress)`.
         !$omp target update from(stress%tau_x, stress%tau_y, stress%stress_mag)

         ! Physical faces / cells only: the padding carries no ocean state.
         call check(error, all(abs(stress%tau_x(NGHOST + 1:NGHOST + NXP + 1, &
                                                NGHOST + 1:NGHOST + NYP) - FXOC) <= TOL), &
                    "full_cover_tracks_drag: blend did not hand the ocean fxoc")
         if (allocated(error)) exit checks
         call check(error, all(abs(stress%stress_mag(NGHOST + 1:NGHOST + NXP, &
                                                     NGHOST + 1:NGHOST + NYP) - expected) &
                               <= TOL), &
                    "full_cover_tracks_drag: stress_mag is stale (KPP/EPBL u_* "// &
                    "still on the configure-time wind)")
      end block checks

      call teardown(ice, stress, metrics)
   end subroutine test_full_cover_tracks_drag

   ! =====================================================================
   ! Gate 2: ice present but zero concentration -> wind, bit-identically
   ! =====================================================================

   subroutine test_ice_free_wind_bitident(error)
      !! With `ci == 0` the blend is `tau = 1*tau_a + 0*fxoc`, which
      !! reproduces the wind snapshot exactly — so re-deriving `stress_mag`
      !! from it must reproduce the configure-time field BIT-FOR-BIT.  This
      !! is the "the refresh cannot move an ice-free answer" gate: the same
      !! three lines, the same operands, the same FP op order.
      type(error_type), allocatable, intent(out) :: error

      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(ocean_sea_ice_t) :: ice
      type(ocean_surface_stress_t) :: stress
      real(wp), allocatable :: mag_configure(:, :)

      call grid%init(NXP, NYP, NGHOST, DX, DX)
      call make_cartesian_metrics(metrics, grid)
      call make_ice(ice, grid)
      call stress%init(grid, nz_ml=1)

      call stress%set_wind_stress_const(WIND_X, WIND_Y)
      ice%tau_a_x = WIND_X
      ice%tau_a_y = WIND_Y
      ice%fxoc = FXOC
      ice%fyoc = FYOC
      ice%m_ice = 0.0_wp
      ice%m_snow = 0.0_wp
      allocate (mag_configure, source=stress%stress_mag)

      checks: block
         !$omp target enter data map(to: ice)
         call ice%enter_data()
         !$omp target enter data map(to: stress)
         call stress%enter_data()

         call ice_ocean_stress_flux(metrics, stress, ice)

         !$omp target update from(stress%tau_x, stress%stress_mag)

         call check(error, all(stress%tau_x == WIND_X), &
                    "ice_free_wind_bitident: zero-cover blend perturbed tau_x")
         if (allocated(error)) exit checks
         call check(error, all(stress%stress_mag == mag_configure), &
                    "ice_free_wind_bitident: refresh moved the ice-free stress_mag")
      end block checks

      call teardown(ice, stress, metrics)
   end subroutine test_ice_free_wind_bitident

   ! =====================================================================
   ! Gate 3: partial cover -> stress_mag consistent with the blended tau
   ! =====================================================================

   subroutine test_partial_cover_consistent(error)
      !! Half the physical domain iced.  `stress_mag` must equal the
      !! cell-centred magnitude of the `tau` pair the blend ACTUALLY left
      !! behind, recomputed here on the host, everywhere — including the
      !! partially covered faces where `a_u` is 0.5.  The second pair of
      !! checks pins that an iced interior cell's value is neither the
      !! pure-wind nor the pure-drag magnitude, so gate 1 cannot be
      !! satisfied by a field that merely happens to be constant.
      type(error_type), allocatable, intent(out) :: error

      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(ocean_sea_ice_t) :: ice
      type(ocean_surface_stress_t) :: stress
      real(wp) :: mag_host, tau_x_cell, tau_y_cell, worst
      real(wp) :: mag_wind, mag_drag
      integer :: i, j, nx, ny, i_probe, j_probe

      call grid%init(NXP, NYP, NGHOST, DX, DX)
      nx = grid%nx_total
      ny = grid%ny_total
      call make_cartesian_metrics(metrics, grid)
      call make_ice(ice, grid)
      call stress%init(grid, nz_ml=1)

      call stress%set_wind_stress_const(WIND_X, WIND_Y)
      ice%tau_a_x = WIND_X
      ice%tau_a_y = WIND_Y
      ice%fxoc = FXOC
      ice%fyoc = FYOC
      ice%m_snow = 0.0_wp
      ice%m_ice = 0.0_wp
      ! Ice on the western half of the physical domain only.
      do j = NGHOST + 1, NGHOST + NYP
         do i = NGHOST + 1, NGHOST + NXP/2
            ice%m_ice(i, j, 1) = 3.0_wp*ICE_RHO_ICE
         end do
      end do
      ! Probe the western-most iced column: its two v-faces are fully
      ! ice-mediated (both abutting cells iced) while its western u-face
      ! straddles the ice edge (a_u = 0.5), so the cell-centred |tau| lands
      ! strictly BETWEEN the pure-wind and the pure-drag magnitude — a value
      ! no stale field can produce.
      i_probe = NGHOST + 1
      j_probe = NGHOST + 2

      mag_wind = sqrt(WIND_X*WIND_X + WIND_Y*WIND_Y)
      mag_drag = sqrt(FXOC*FXOC + FYOC*FYOC)

      checks: block
         !$omp target enter data map(to: ice)
         call ice%enter_data()
         !$omp target enter data map(to: stress)
         call stress%enter_data()

         call ice_ocean_stress_flux(metrics, stress, ice)

         !$omp target update from(stress%tau_x, stress%tau_y, stress%stress_mag)

         worst = 0.0_wp
         do j = 1, ny
            do i = 1, nx
               tau_x_cell = 0.5_wp*(stress%tau_x(i, j) + stress%tau_x(i + 1, j))
               tau_y_cell = 0.5_wp*(stress%tau_y(i, j) + stress%tau_y(i, j + 1))
               mag_host = sqrt(tau_x_cell*tau_x_cell + tau_y_cell*tau_y_cell)
               worst = max(worst, abs(stress%stress_mag(i, j) - mag_host))
            end do
         end do
         call check(error, worst <= TOL, &
                    "partial_cover_consistent: stress_mag does not match the |tau| "// &
                    "of the blend it was derived from")
         if (allocated(error)) exit checks

         call check(error, abs(stress%stress_mag(i_probe, j_probe) - mag_wind) > 1.0e-3_wp, &
                    "partial_cover_consistent: iced cell still reads the wind magnitude")
         if (allocated(error)) exit checks
         call check(error, stress%stress_mag(i_probe, j_probe) > mag_wind, &
                    "partial_cover_consistent: ice mediation did not raise |tau| "// &
                    "towards the drag")
         if (allocated(error)) exit checks
         call check(error, stress%stress_mag(i_probe, j_probe) <= mag_drag + TOL, &
                    "partial_cover_consistent: blended |tau| exceeds the pure-drag bound")
      end block checks

      call teardown(ice, stress, metrics)
   end subroutine test_partial_cover_consistent

   ! =====================================================================
   ! Gates 4-7: closed faces, domain walls and the periodic seam
   ! =====================================================================

   subroutine test_coast_full_cover(error)
      !! Full cover and no drag: the ocean may feel no wind, next to a coast or in a one-cell strait
      !! (land on both sides).  The land pattern is applied across x, then across y, so both faces are met.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      real(wp), allocatable :: wet(:, :), mag(:, :)
      real(wp) :: worst
      integer :: dir, n

      call grid%init(NCOAST, NCOAST, NGHOST, DX, DX)
      do dir = 1, 2
         call coast_mask(grid, dir, wet)
         call run_blend(grid, wet, 1, 1.0_wp, 0.0_wp, mag)
         n = count(wet(NGHOST + 1:NGHOST + NCOAST, NGHOST + 1:NGHOST + NCOAST) > 0.5_wp)
         call check(error, n == 3*NCOAST, "coast_full_cover_no_wind: the mask has two coast columns and a strait")
         if (allocated(error)) return
         worst = maxval(mag(NGHOST + 1:NGHOST + NCOAST, NGHOST + 1:NGHOST + NCOAST), &
                        mask=wet(NGHOST + 1:NGHOST + NCOAST, NGHOST + 1:NGHOST + NCOAST) > 0.5_wp)
         write (*, '(a,i0,a,es12.5)') "  land across dimension ", dir, ": largest stress_mag under full cover ", worst
         call check(error, worst == 0.0_wp, "coast_full_cover_no_wind: wind reaches the ocean under full cover")
         if (allocated(error)) return
      end do
   end subroutine test_coast_full_cover

   subroutine test_wall_full_cover(error)
      !! Full cover and no drag in a basin closed by the domain walls.  The ghost cells beyond a wall hold no
      !! ice; they are dry with `mask_wall_velocity` on (default) and wet with it off.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_bc_state_t) :: bc
      real(wp), allocatable :: wet(:, :), mag(:, :)
      real(wp) :: worst
      integer :: ghosts

      call grid%init(NCOAST, NCOAST, NGHOST, DX, DX)
      allocate (wet(grid%nx_total, grid%ny_total))
      do ghosts = 0, 1
         wet = real(ghosts, wp)
         wet(NGHOST + 1:NGHOST + NCOAST, NGHOST + 1:NGHOST + NCOAST) = 1.0_wp
         call run_blend(grid, wet, 1, 1.0_wp, 0.0_wp, mag, bc)
         worst = maxval(mag(NGHOST + 1:NGHOST + NCOAST, NGHOST + 1:NGHOST + NCOAST))
         write (*, '(a,i0,a,es12.5)') "  wet wall ghosts = ", ghosts, ": largest stress_mag under full cover ", worst
         call check(error, worst == 0.0_wp, "wall_full_cover_no_wind: wind reaches the ocean along a wall")
         if (allocated(error)) return
      end do
   end subroutine test_wall_full_cover

   subroutine test_coast_partial_cover(error)
      !! Partial cover `COVER` with a drag on every face.  Open face: `(1 - c) wind + c drag`; coast face: the
      !! same, from its one wet cell; face between two land cells: the wind, unchanged.  A neighbour without
      !! ice halves the weight of an open face only.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      real(wp), allocatable :: wet(:, :), mag(:, :), tau_x(:, :)
      real(wp) :: blend
      integer :: j

      call grid%init(NCOAST, NCOAST, NGHOST, DX, DX)
      call coast_mask(grid, 1, wet)
      wet(NGHOST + NCOAST + 1, :) = 0.0_wp      ! the last column is land already
      call run_blend(grid, wet, 2, COVER, FXOC, mag, tau_x=tau_x)
      j = NGHOST + 2
      blend = (1.0_wp - COVER)*WIND_X + COVER*FXOC
      call check(error, abs(tau_x(NGHOST + 2, j) - blend) <= TOL, "coast_partial_cover: land-wet face")
      if (allocated(error)) return
      call check(error, abs(tau_x(NGHOST + 3, j) - blend) <= TOL, "coast_partial_cover: open face")
      if (allocated(error)) return
      call check(error, abs(tau_x(NGHOST + 4, j) - blend) <= TOL, "coast_partial_cover: wet-land face")
      if (allocated(error)) return
      call check(error, tau_x(NGHOST + NCOAST + 1, j) == WIND_X, "coast_partial_cover: land-land face")
      if (allocated(error)) return

      ! the second wet column without ice
      call run_blend(grid, wet, 2, COVER, FXOC, mag, tau_x=tau_x, bare_col=NGHOST + 3)
      blend = (1.0_wp - 0.5_wp*COVER)*WIND_X + 0.5_wp*COVER*FXOC
      call check(error, abs(tau_x(NGHOST + 3, j) - blend) <= TOL, "coast_partial_cover: open face, one bare cell")
      if (allocated(error)) return
      call check(error, tau_x(NGHOST + 4, j) == WIND_X, "coast_partial_cover: coast of a bare cell")
   end subroutine test_coast_partial_cover

   subroutine test_periodic_seam_mean(error)
      !! Periodic in x: the seam is an open face, so its weight is the mean of the last and the first cell.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_bc_state_t) :: bc
      real(wp), allocatable :: wet(:, :), mag(:, :), tau_x(:, :)
      real(wp) :: blend

      call grid%init(NCOAST, NCOAST, NGHOST, DX, DX)
      allocate (wet(grid%nx_total, grid%ny_total), source=1.0_wp)
      bc%periodic_x = .true.
      ! ice everywhere but in the first physical column and its ghost image
      call run_blend(grid, wet, 2, COVER, FXOC, mag, bc, tau_x, bare_col=NGHOST + 1)
      blend = (1.0_wp - 0.5_wp*COVER)*WIND_X + 0.5_wp*COVER*FXOC
      call check(error, abs(tau_x(NGHOST + 1, NGHOST + 2) - blend) <= TOL, "periodic_seam_mean: west seam face")
      if (allocated(error)) return
      call check(error, abs(tau_x(NGHOST + NCOAST + 1, NGHOST + 2) - blend) <= TOL, &
                 "periodic_seam_mean: east seam face")
   end subroutine test_periodic_seam_mean

   subroutine test_periodic_y_seam_mean(error)
      !! The y twin: the weight of the south/north seam face is the mean of the last and the first row.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_bc_state_t) :: bc
      real(wp), allocatable :: wet(:, :), mag(:, :), tau_y(:, :)
      real(wp) :: blend

      call grid%init(NCOAST, NCOAST, NGHOST, DX, DX)
      allocate (wet(grid%nx_total, grid%ny_total), source=1.0_wp)
      bc%periodic_y = .true.
      ! ice everywhere but in the first physical row and its ghost image
      call run_blend(grid, wet, 2, COVER, FXOC, mag, bc, bare_row=NGHOST + 1, tau_y=tau_y)
      blend = (1.0_wp - 0.5_wp*COVER)*WIND_Y + 0.5_wp*COVER*FXOC
      call check(error, abs(tau_y(NGHOST + 2, NGHOST + 1) - blend) <= TOL, "periodic_y_seam_mean: south seam face")
      if (allocated(error)) return
      call check(error, abs(tau_y(NGHOST + 2, NGHOST + NCOAST + 1) - blend) <= TOL, &
                 "periodic_y_seam_mean: north seam face")
   end subroutine test_periodic_y_seam_mean

   subroutine test_fold_seam_mean(error)
      !! Tripolar fold: the north face of the last row lies between a cell and its mirror image `i -> nx+1-i`,
      !! so its weight is the mean of the two.  The fold keeps the east half of that row and gives the west
      !! half its negative.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_bc_state_t) :: bc
      real(wp), allocatable :: wet(:, :), mag(:, :), tau_y(:, :)
      real(wp) :: blend
      integer :: jf

      call grid%init(NCOAST, NCOAST, NGHOST, DX, DX)
      allocate (wet(grid%nx_total, grid%ny_total), source=1.0_wp)
      bc%periodic_x = .true.
      bc%north_fold = .true.
      jf = NGHOST + NCOAST + 1
      ! the first column is bare: across the fold it faces the last column, which has ice
      call run_blend(grid, wet, 2, COVER, FXOC, mag, bc, bare_col=NGHOST + 1, tau_y=tau_y)
      blend = (1.0_wp - 0.5_wp*COVER)*WIND_Y + 0.5_wp*COVER*FXOC
      call check(error, abs(tau_y(NGHOST + NCOAST, jf) - blend) <= TOL, "fold_seam_mean: ice facing a bare cell")
      if (allocated(error)) return
      call check(error, abs(tau_y(NGHOST + 1, jf) + blend) <= TOL, "fold_seam_mean: its mirror face")
      if (allocated(error)) return
      blend = (1.0_wp - COVER)*WIND_Y + COVER*FXOC
      call check(error, abs(tau_y(NGHOST + NCOAST - 1, jf) - blend) <= TOL, "fold_seam_mean: ice facing ice")
   end subroutine test_fold_seam_mean

   subroutine coast_mask(grid, dir, wet)
      !! Along dimension `dir`: land, wet, wet, land, wet (a one-cell strait), land.  Ghosts are wet otherwise.
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: dir
      real(wp), allocatable, intent(out) :: wet(:, :)
      integer :: n
      integer, parameter :: LAND(3) = [1, 4, 6]

      allocate (wet(grid%nx_total, grid%ny_total), source=1.0_wp)
      do n = 1, size(LAND)
         if (dir == 1) then
            wet(NGHOST + LAND(n), :) = 0.0_wp
         else
            wet(:, NGHOST + LAND(n)) = 0.0_wp
         end if
      end do
   end subroutine coast_mask

   subroutine run_blend(grid, wet, ncat, conc, drag, mag, bc, tau_x, bare_col, bare_row, tau_y)
      !! One call of the production hand-off with the wind on.  Without `bc` ice of concentration `conc`
      !! covers the whole array; with it the ghosts beyond a wall stay ice-free.  `ncat = 1` is the lumped
      !! mode (`conc` must be 1).  `bare_col`, `bare_row`: a column, a row without ice, with its periodic
      !! images; the ghost rows beyond a fold hold the mirrored columns.
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: wet(:, :)
      integer, intent(in) :: ncat
      real(wp), intent(in) :: conc, drag
      real(wp), allocatable, intent(out) :: mag(:, :)
      type(ocean_bc_state_t), intent(in), optional :: bc
      real(wp), allocatable, intent(out), optional :: tau_x(:, :)
      integer, intent(in), optional :: bare_col, bare_row
      real(wp), allocatable, intent(out), optional :: tau_y(:, :)
      type(ocean_metrics_t) :: metrics
      type(ocean_sea_ice_t) :: ice
      type(ocean_surface_stress_t) :: stress
      type(decomp_t) :: decomp
      integer :: i, j, ic, i0, i1, j0, j1

      call make_cartesian_metrics(metrics, grid, wet_mask=wet)
      call make_ice(ice, grid, ncat)
      call stress%init(grid, nz_ml=1)
      call stress%set_wind_stress_const(WIND_X, WIND_Y)
      ice%tau_a_x = WIND_X
      ice%tau_a_y = WIND_Y
      ice%fxoc = drag
      ice%fyoc = drag
      i0 = 1
      i1 = grid%nx_total
      j0 = 1
      j1 = grid%ny_total
      if (present(bc)) then
         if (.not. bc%periodic_x) then
            i0 = NGHOST + 1
            i1 = NGHOST + grid%nx_phys
         end if
         if (.not. bc%periodic_y) then
            j0 = NGHOST + 1
            if (.not. bc%north_fold) j1 = NGHOST + grid%ny_phys
         end if
      end if
      ice%m_ice = 0.0_wp
      ice%m_snow = 0.0_wp
      ice%part_size = 0.0_wp
      ice%part_size(:, :, 0) = 1.0_wp
      do j = j0, j1
         do i = i0, i1
            ic = i
            if (present(bc)) then
               if (bc%north_fold .and. j > NGHOST + grid%ny_phys) ic = 2*NGHOST + grid%nx_phys + 1 - i
            end if
            if (present(bare_col)) then
               if (modulo(ic - bare_col, grid%nx_phys) == 0) cycle
            end if
            if (present(bare_row)) then
               if (modulo(j - bare_row, grid%ny_phys) == 0) cycle
            end if
            ice%m_ice(i, j, 1) = 3.0_wp*ICE_RHO_ICE
            ice%part_size(i, j, 1) = conc
            ice%part_size(i, j, 0) = 1.0_wp - conc
         end do
      end do

      !$omp target enter data map(to: ice)
      call ice%enter_data()
      !$omp target enter data map(to: stress)
      call stress%enter_data()
      if (present(bc)) then
         call decomp_init(decomp, grid%nx_phys, grid%ny_phys, 1, 1, 0)
         call ocean_halo_init(decomp, grid%nghost, bc%periodic_x, bc%periodic_y)
         call ice_ocean_stress_flux(metrics, stress, ice, grid, bc)
         call ocean_halo_destroy()
      else
         call ice_ocean_stress_flux(metrics, stress, ice)
      end if
      !$omp target update from(stress%tau_x, stress%tau_y, stress%stress_mag)
      mag = stress%stress_mag
      if (present(tau_x)) tau_x = stress%tau_x
      if (present(tau_y)) tau_y = stress%tau_y
      call teardown(ice, stress, metrics)
   end subroutine run_blend

   ! =====================================================================
   ! Shared harness
   ! =====================================================================

   subroutine make_ice(ice, grid, ncat)
      !! Minimal sea-ice slot, lumped (`ncat == 1`) unless `ncat` is given: the coupler only ever
      !! reads `part_size`/`m_ice`/`m_snow` (through
      !! `ice_cell_concentration_impl`) plus `tau_a_*`/`fxoc`/`fyoc`, and
      !! `dynamics` stays `.false.` so no EVP workspace is allocated or
      !! mapped.
      type(ocean_sea_ice_t), intent(inout) :: ice
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: ncat
      ice%enable = .true.
      ice%ncat = 1
      if (present(ncat)) ice%ncat = ncat
      ice%nk_ice = 1
      call ice%init(grid)
   end subroutine make_ice

   subroutine teardown(ice, stress, metrics)
      !! Unmap in the reverse of the map order, then release the coupler's
      !! module-level blend scratch (it is sized lazily per grid and lives
      !! across calls — the production teardown does the same next to
      !! `ice_evp_cleanup`).  `metrics` was mapped ONCE by
      !! `make_cartesian_metrics`; `destroy_cartesian_metrics` is its one
      !! matching unmap.
      type(ocean_sea_ice_t), intent(inout) :: ice
      type(ocean_surface_stress_t), intent(inout) :: stress
      type(ocean_metrics_t), intent(inout) :: metrics
      !$omp target exit data map(delete: stress)
      call stress%exit_data()
      !$omp target exit data map(delete: ice)
      call ice%exit_data()
      call ice_ocean_stress_cleanup()
      call ice%destroy()
      call stress%destroy()
      call destroy_cartesian_metrics(metrics)
   end subroutine teardown

end module test_ocean_ice_stress_mag
