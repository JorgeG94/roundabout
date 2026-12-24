!! Unit tests for `rdb_ocean_ke_probe` (`[ocean.debug] ke_attr` meter).
!!
!! Serial companion of `tests/mpi/test_ocean_ke_probe_mpi.F90`.  The
!! rank-local EFP routines (`ke_regions_efp_local`, `coradv_split_efp_local`)
!! are checked against an independent serial EFP reference with plainly
!! written region masks over the three boundary modes (closed, periodic-x,
!! doubly periodic), with every non-owned u/v/fx/fy face poisoned first: the
!! probe reads only owned faces (plus current h/ke_centre ghosts), so a mask
!! or ownership slip shows up as an O(1) difference, not round-off.  On top
!! of that the engine-facing drivers are exercised through the same analytic
!! state: the `[ke_attr_start_step, ke_attr_end_step]` window gate
!! (`ke_probe_active`), `ke_probe_sample` (the stored `prev_*` region totals
!! must equal the reference; the header / `have_prev` state must advance only
!! inside the window), and `ke_probe_coradv_split` (no production caller, so
!! driven directly: a completes smoke against a live `coriolis_adv_t`
!! scratch -- the values are covered by the direct
!! `coradv_split_efp_local` checks).  The drivers call the collective
!! `halo_allreduce_efp_list`, so this suite initialises the single-rank comm
!! env once, like the engine suites; the shared per-test main finalises it.
module test_ocean_ke_probe
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: iso_fortran_env, only: real64
   use rdb_constants, only: wp
   use rdb_efp, only: efp_t, efp_from_real, efp_plus, efp_to_real
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_coriolis_adv, only: coriolis_adv_t
   use rdb_ocean_ke_probe, only: ke_probe_t, ke_probe_active, ke_probe_sample, &
                                 ke_probe_coradv_split, ke_regions_efp_local, &
                                 coradv_split_efp_local, N_KE, N_SPLIT
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   implicit none
   private

   public :: collect_ocean_ke_probe_tests

   integer, parameter :: NXG = 12, NYG = 10, NZ = 3, NG = 2
      !! Same domain as the MPI companion; here one tile is the whole globe.
   integer, parameter :: RIM = 3, EAST = 4
      !! Region widths; the probe defaults (rim 8 / east 16) would swallow
      !! this small domain, so the tests pin narrower bands that the
      !! reference matches cell by cell.
   real(wp), parameter :: DT = 0.37_wp
   real(real64), parameter :: REL_TOL = 1.0e-12_real64
      !! Same tolerance rationale as the MPI companion: a mask or ownership
      !! error is O(1); only FMA contraction of identical expressions
      !! differs, which 1e-12 relative cannot hide.

   logical :: comm_inited = .false.

contains

   subroutine collect_ocean_ke_probe_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("active_window_gate", test_active_window), &
                  new_unittest("regions_closed", test_regions_closed), &
                  new_unittest("regions_periodic_x", test_regions_periodic_x), &
                  new_unittest("regions_doubly_periodic", test_regions_doubly_periodic), &
                  new_unittest("sample_driver", test_sample_driver), &
                  new_unittest("coradv_split_driver", test_coradv_split_driver) &
                  ]
   end subroutine collect_ocean_ke_probe_tests

   subroutine ensure_comm()
      !! One-shot: the drivers call the collective `halo_allreduce_efp_list`
      !! and `comm_env_rank`.  Finalised by the shared per-test main.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   ! ---------------------------------------------------------------------------
   ! Analytic closed-form state, a function of the GLOBAL cell index only
   ! (ghosts included), ported verbatim from the MPI companion.
   ! ---------------------------------------------------------------------------

   pure function hf(ig, jg, k) result(r)
      integer, intent(in) :: ig, jg, k
      real(wp) :: r
      r = 10.0_wp + 3.0_wp*sin(0.7_wp*ig + 1.3_wp*jg + k) + 0.05_wp*ig*jg - 0.2_wp*k
   end function hf

   pure function uf(ig, jg, k) result(r)
      integer, intent(in) :: ig, jg, k
      real(wp) :: r
      r = 0.4_wp*cos(0.9_wp*ig - 0.4_wp*jg + 2.0_wp*k) + 0.01_wp*ig
   end function uf

   pure function vf(ig, jg, k) result(r)
      integer, intent(in) :: ig, jg, k
      real(wp) :: r
      r = 0.3_wp*sin(0.5_wp*ig + 1.1_wp*jg*jg*0.1_wp - k) - 0.02_wp*jg
   end function vf

   pure function ff(ig, jg, k, m) result(r)
      integer, intent(in) :: ig, jg, k, m
      real(wp) :: r
      r = 1.0e-3_wp*sin(0.3_wp*m*ig + 0.8_wp*jg + k)
   end function ff

   pure function kf(ig, jg, k) result(r)
      integer, intent(in) :: ig, jg, k
      real(wp) :: r
      r = 0.2_wp*cos(0.6_wp*ig + 0.2_wp*jg) + 0.1_wp*k
   end function kf

   pure function wr(i, n, per) result(r)
      !! Wrap a global index into 1..n on a periodic axis (identity otherwise).
      integer, intent(in) :: i, n
      logical, intent(in) :: per
      integer :: r
      r = merge(modulo(i - 1, n) + 1, i, per)
   end function wr

   ! ---------------------------------------------------------------------------
   ! Probe-side partials over the whole domain as ONE tile (the 1-rank shape).
   ! ---------------------------------------------------------------------------

   subroutine probe_partials(per_x, per_y, kt, ct)
      !! Fill the one-tile analytic state (h / kec ghosts from the closed
      !! form, wrapped on periodic axes), POISON every u/v/fx/fy face the
      !! probe must not read (ghost faces are stale at the production
      !! stage-close sample), and return the rank-local partials.  h and kec
      !! ghosts stay exact: the probe documents that it relies on them.
      logical, intent(in) :: per_x, per_y
      type(efp_t), intent(out) :: kt(N_KE), ct(N_SPLIT)
      real(wp), allocatable :: h(:, :, :), u(:, :, :), v(:, :, :)
      real(wp), allocatable :: fx(:, :, :), fy(:, :, :), kec(:, :, :)
      real(wp), allocatable :: iu(:, :), iv(:, :)
      integer :: nx, ny, i, j, k, ig, jg
      logical :: own_u, own_v

      nx = NXG + 2*NG
      ny = NYG + 2*NG
      allocate (h(nx, ny, NZ), u(nx + 1, ny, NZ), v(nx, ny + 1, NZ), fx(nx + 1, ny, NZ), &
                fy(nx, ny + 1, NZ), kec(nx, ny, NZ), iu(nx + 1, ny), iv(nx, ny + 1))
      do k = 1, NZ
         do j = 1, ny + 1
            do i = 1, nx + 1
               ig = i - NG
               jg = j - NG
               if (i <= nx .and. j <= ny) then
                  h(i, j, k) = hf(wr(ig, NXG, per_x), wr(jg, NYG, per_y), k)
                  kec(i, j, k) = kf(wr(ig, NXG, per_x), wr(jg, NYG, per_y), k)
               end if
               if (j <= ny) then
                  u(i, j, k) = uf(ig, jg, k)
                  fx(i, j, k) = ff(ig, jg, k, 1)
               end if
               if (i <= nx) then
                  v(i, j, k) = vf(ig, jg, k)
                  fy(i, j, k) = ff(ig, jg, k, 2)
               end if
            end do
         end do
      end do
      do j = 1, ny
         do i = 1, nx + 1
            iu(i, j) = 1.0_wp + 0.01_wp*(i - NG)
         end do
      end do
      do j = 1, ny + 1
         do i = 1, nx
            iv(i, j) = 1.0_wp + 0.02_wp*(j - NG)
         end do
      end do
      ! Owned faces: west faces of the owned cells, plus the global east /
      ! north boundary face on a NON-periodic axis (periodic: that slot is a
      ! stale wrap copy of face 1).
      do k = 1, NZ
         do j = 1, ny + 1
            do i = 1, nx + 1
               own_u = (j >= NG + 1 .and. j <= NG + NYG) .and. (i >= NG + 1 .and. &
                                                                (i <= NG + NXG .or. (i == NG + NXG + 1 .and. .not. per_x)))
               own_v = (i >= NG + 1 .and. i <= NG + NXG) .and. (j >= NG + 1 .and. &
                                                                (j <= NG + NYG .or. (j == NG + NYG + 1 .and. .not. per_y)))
               if (.not. own_u .and. j <= ny) then
                  u(i, j, k) = 1.0e3_wp*(i + j + k)
                  fx(i, j, k) = 7.0e2_wp*(i - j + k)
               end if
               if (.not. own_v .and. i <= nx) then
                  v(i, j, k) = -1.0e3_wp*(i + j + k)
                  fy(i, j, k) = 7.0e2_wp*(i - j + k)
               end if
            end do
         end do
      end do
      !$omp target enter data map(to: h, u, v, fx, fy, kec, iu, iv)
      call ke_regions_efp_local(h, u, v, nx, ny, NZ, NG, NXG, NYG, 0, 0, &
                                NXG, NYG, RIM, EAST, per_x, per_y, kt)
      call coradv_split_efp_local(h, u, v, fx, fy, kec, iu, iv, nx, ny, NZ, NG, &
                                  NXG, NYG, 0, 0, NXG, NYG, RIM, EAST, DT, &
                                  per_x, per_y, ct)
      !$omp target exit data map(delete: h, u, v, fx, fy, kec, iu, iv)
   end subroutine probe_partials

   ! ---------------------------------------------------------------------------
   ! Independent serial reference, masks written out.
   ! ---------------------------------------------------------------------------

   subroutine serial_reference(per_x, per_y, kt, ct)
      !! EFP sums over the GLOBAL field with the region masks written out --
      !! ported from the MPI companion, so a slip in the probe's mask or
      !! face-ownership logic shows as an O(1) mismatch, not round-off.
      logical, intent(in) :: per_x, per_y
      type(efp_t), intent(out) :: kt(N_KE), ct(N_SPLIT)
      integer :: i, j, k, r, iw, ie, js, jn
      real(wp) :: hw, he, hs, hn, ke, hfc, ft, fk, fp, um, w
      logical :: inr

      kt = efp_t()
      ct = efp_t()
      do k = 1, NZ
         do j = 1, NYG
            do i = 1, NXG
               iw = wr(i - 1, NXG, per_x)
               ie = wr(i + 1, NXG, per_x)
               js = wr(j - 1, NYG, per_y)
               jn = wr(j + 1, NYG, per_y)
               hw = 0.5_wp*(hf(iw, j, k) + hf(i, j, k))
               he = 0.5_wp*(hf(i, j, k) + hf(ie, j, k))
               hs = 0.5_wp*(hf(i, js, k) + hf(i, j, k))
               hn = 0.5_wp*(hf(i, j, k) + hf(i, jn, k))
               ke = 0.25_wp*(hw*uf(i, j, k)*uf(i, j, k) + he*uf(ie, j, k)*uf(ie, j, k)) + &
                    0.25_wp*(hs*vf(i, j, k)*vf(i, j, k) + hn*vf(i, jn, k)*vf(i, jn, k))
               kt(1) = efp_plus(kt(1), efp_from_real(real(ke, real64)))
               if (i - 1 < RIM .or. NXG - i < RIM .or. j - 1 < RIM .or. NYG - j < RIM) &
                  kt(2) = efp_plus(kt(2), efp_from_real(real(ke, real64)))
               if (NXG - i < EAST) kt(3) = efp_plus(kt(3), efp_from_real(real(ke, real64)))
               ! u face i (west face of cell i); region from the west cell i-1.
               if (i > 1 .or. per_x) then
                  hfc = 0.5_wp*(hf(iw, j, k) + hf(i, j, k))
                  ft = ff(i, j, k, 1)
                  fk = -(kf(i, j, k) - kf(iw, j, k))*(1.0_wp + 0.01_wp*i)
                  fp = ft - fk
                  um = uf(i, j, k) - 0.5_wp*DT*ft
                  do r = 1, 3
                     inr = r == 1
                     if (r == 2) inr = (iw - 1 < RIM .or. NXG - iw < RIM .or. &
                                        j - 1 < RIM .or. NYG - j < RIM)
                     if (r == 3) inr = (NXG - iw < EAST)
                     if (inr) then
                        w = hfc*um*DT*fp
                        ct(r) = efp_plus(ct(r), efp_from_real(real(w, real64)))
                        w = hfc*um*DT*fk
                        ct(3 + r) = efp_plus(ct(3 + r), efp_from_real(real(w, real64)))
                     end if
                  end do
               end if
               ! v face j (south face of cell j); region from the south cell j-1.
               if (j > 1 .or. per_y) then
                  hfc = 0.5_wp*(hf(i, js, k) + hf(i, j, k))
                  ft = ff(i, j, k, 2)
                  fk = -(kf(i, j, k) - kf(i, js, k))*(1.0_wp + 0.02_wp*j)
                  fp = ft - fk
                  um = vf(i, j, k) - 0.5_wp*DT*ft
                  do r = 1, 3
                     inr = r == 1
                     if (r == 2) inr = (i - 1 < RIM .or. NXG - i < RIM .or. &
                                        js - 1 < RIM .or. NYG - js < RIM)
                     if (r == 3) inr = (NXG - i < EAST)
                     if (inr) then
                        w = hfc*um*DT*fp
                        ct(r) = efp_plus(ct(r), efp_from_real(real(w, real64)))
                        w = hfc*um*DT*fk
                        ct(3 + r) = efp_plus(ct(3 + r), efp_from_real(real(w, real64)))
                     end if
                  end do
               end if
            end do
         end do
      end do
   end subroutine serial_reference

   ! ---------------------------------------------------------------------------
   ! Window gate
   ! ---------------------------------------------------------------------------

   subroutine test_active_window(error)
      !! `ke_probe_active`: the `[start_step, end_step]` window gate over the
      !! master enable.  Defaults (0, 0) mean "from the start" / "no upper
      !! bound", so a 0 bound never gates.
      type(error_type), allocatable, intent(out) :: error
      type(ke_probe_t) :: probe

      probe = ke_probe_t()
      call check(error,.not. ke_probe_active(probe, 0), "disabled probe must never be active")
      if (allocated(error)) return

      probe%enable = .true.
      call check(error, ke_probe_active(probe, 0), "default window must cover step 0")
      if (allocated(error)) return
      call check(error, ke_probe_active(probe, 12345), "default window must be unbounded")
      if (allocated(error)) return

      probe%start_step = 3
      call check(error,.not. ke_probe_active(probe, 2), "start_step must gate earlier steps out")
      if (allocated(error)) return
      call check(error, ke_probe_active(probe, 3), "start_step must include itself")
      if (allocated(error)) return

      probe%end_step = 5
      call check(error, ke_probe_active(probe, 5), "end_step must include itself")
      if (allocated(error)) return
      call check(error,.not. ke_probe_active(probe, 6), "end_step must gate later steps out")
   end subroutine test_active_window

   ! ---------------------------------------------------------------------------
   ! Region checks: the rank-local EFP partials (every non-owned face
   ! poisoned) vs the independent serial reference, per boundary mode.
   ! ---------------------------------------------------------------------------

   subroutine check_regions(error, per_x, per_y)
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: per_x, per_y
      type(efp_t) :: kt(N_KE), kr(N_KE), ct(N_SPLIT), cr(N_SPLIT)
      character(len=40) :: tag
      integer :: m

      call probe_partials(per_x, per_y, kt, ct)
      call serial_reference(per_x, per_y, kr, cr)
      do m = 1, N_KE
         write (tag, '("KE region ",i0)') m
         call check(error, abs(efp_to_real(kt(m)) - efp_to_real(kr(m))) <= &
                    REL_TOL*abs(efp_to_real(kr(m))), &
                    trim(tag)//" differs from the serial reference")
         if (allocated(error)) return
      end do
      do m = 1, N_SPLIT
         write (tag, '("split value ",i0)') m
         call check(error, abs(efp_to_real(ct(m)) - efp_to_real(cr(m))) <= &
                    REL_TOL*abs(efp_to_real(cr(m))), &
                    trim(tag)//" differs from the serial reference")
         if (allocated(error)) return
      end do
   end subroutine check_regions

   subroutine test_regions_closed(error)
      type(error_type), allocatable, intent(out) :: error
      call check_regions(error, .false., .false.)
   end subroutine test_regions_closed

   subroutine test_regions_periodic_x(error)
      type(error_type), allocatable, intent(out) :: error
      call check_regions(error, .true., .false.)
   end subroutine test_regions_periodic_x

   subroutine test_regions_doubly_periodic(error)
      type(error_type), allocatable, intent(out) :: error
      call check_regions(error, .true., .true.)
   end subroutine test_regions_doubly_periodic

   ! ---------------------------------------------------------------------------
   ! Engine-facing drivers, through a live multilayer state.
   ! ---------------------------------------------------------------------------

   subroutine fill_ms_state(ms, per_x, per_y)
      !! Same fill + face poisoning as `probe_partials`, into the live state
      !! the drivers read (`h_layer`, `u_face_x_layer`, `v_face_y_layer`):
      !! wrapped closed-form h (ghosts current, as documented), analytic
      !! u/v everywhere, then every non-owned face poisoned.
      type(multilayer_state_t), intent(inout) :: ms
      logical, intent(in) :: per_x, per_y
      integer :: nx, ny, i, j, k, ig, jg
      logical :: own_u, own_v

      nx = NXG + 2*NG
      ny = NYG + 2*NG
      do k = 1, NZ
         do j = 1, ny
            do i = 1, nx
               ms%h_layer(i, j, k) = hf(wr(i - NG, NXG, per_x), wr(j - NG, NYG, per_y), k)
            end do
         end do
      end do
      do k = 1, NZ
         do j = 1, ny + 1
            do i = 1, nx + 1
               ig = i - NG
               jg = j - NG
               if (j <= ny) ms%u_face_x_layer(i, j, k) = uf(ig, jg, k)
               if (i <= nx) ms%v_face_y_layer(i, j, k) = vf(ig, jg, k)
            end do
         end do
      end do
      do k = 1, NZ
         do j = 1, ny + 1
            do i = 1, nx + 1
               own_u = (j >= NG + 1 .and. j <= NG + NYG) .and. (i >= NG + 1 .and. &
                                                                (i <= NG + NXG .or. (i == NG + NXG + 1 .and. .not. per_x)))
               own_v = (i >= NG + 1 .and. i <= NG + NXG) .and. (j >= NG + 1 .and. &
                                                                (j <= NG + NYG .or. (j == NG + NYG + 1 .and. .not. per_y)))
               if (.not. own_u .and. j <= ny) ms%u_face_x_layer(i, j, k) = 1.0e3_wp*(i + j + k)
               if (.not. own_v .and. i <= nx) ms%v_face_y_layer(i, j, k) = -1.0e3_wp*(i + j + k)
            end do
         end do
      end do
   end subroutine fill_ms_state

   subroutine test_sample_driver(error)
      !! `ke_probe_sample` through a live one-tile state (doubly periodic, so
      !! the wrap-slot exclusion is exercised): a call outside the step
      !! window is a no-op, an in-window call lands (header, `have_prev`) and
      !! stores the direct-EFP region totals bit-for-bit, and a second
      !! identical sample reproduces them exactly (covering the dKE branch).
      !! The comparison is exact, not tolerance-based: the driver converts
      !! the same EFP partials the direct call produces, so it holds on any
      !! `wp` precision; agreement with the independent serial reference is
      !! already pinned by the region tests above.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ke_probe_t) :: probe, gated
      type(efp_t) :: kt(N_KE), ct(N_SPLIT)
      real(wp) :: full1, rim1, east1, full2, gated_full

      call grid%init(NXG, NYG, NG, 1.0_wp, 1.0_wp)
      ms%nz_ml = NZ
      call ms%init(grid)
      call fill_ms_state(ms, .true., .true.)
      !$omp target enter data map(to: ms)
      call ms%enter_data()
      call ensure_comm()
      call probe_partials(.true., .true., kt, ct)

      ! Window [2, 3]: the calls at steps 1 and 4 must be no-ops; step 2
      ! lands and its sample must survive the step-4 call untouched.
      gated = ke_probe_t()
      gated%enable = .true.
      gated%start_step = 2
      gated%end_step = 3
      gated%rim_band = RIM
      gated%east_band = EAST
      call ke_probe_sample(grid, ms, gated, "gated_out", 1, 1, .true., .true.)
      call ke_probe_sample(grid, ms, gated, "gated_in", 1, 2, .true., .true.)
      gated_full = gated%prev_full
      call ke_probe_sample(grid, ms, gated, "gated_out", 1, 4, .true., .true.)

      ! Window-free probe: two identical samples.
      probe = ke_probe_t()
      probe%enable = .true.
      probe%rim_band = RIM
      probe%east_band = EAST
      call ke_probe_sample(grid, ms, probe, "first", 1, 1, .true., .true.)
      full1 = probe%prev_full
      rim1 = probe%prev_rim
      east1 = probe%prev_east
      call ke_probe_sample(grid, ms, probe, "second", 1, 2, .true., .true.)
      full2 = probe%prev_full

      call ms%exit_data()
      !$omp target exit data map(delete: ms)
      call ms%destroy()

      call check(error, gated%have_prev .and. gated%header_done, &
                 "in-window sample must land")
      if (allocated(error)) return
      call check(error, gated%prev_full == gated_full, &
                 "out-of-window call must not touch the stored sample")
      if (allocated(error)) return
      call check(error, probe%header_done .and. probe%have_prev, &
                 "first sample must emit the header and land")
      if (allocated(error)) return
      call check(error, full1 == full2, &
                 "identical state must reproduce the sample bit-for-bit")
      if (allocated(error)) return
      call check(error, full1 == real(efp_to_real(kt(1)), wp), &
                 "prev_full must equal the direct full-region EFP total")
      if (allocated(error)) return
      call check(error, rim1 == real(efp_to_real(kt(2)), wp), &
                 "prev_rim must equal the direct rim-region EFP total")
      if (allocated(error)) return
      call check(error, east1 == real(efp_to_real(kt(3)), wp), &
                 "prev_east must equal the direct east-region EFP total")
   end subroutine test_sample_driver

   subroutine test_coradv_split_driver(error)
      !! `ke_probe_coradv_split` has no production caller, so drive it
      !! directly: a gate-closed call is a no-op, and a live call through a
      !! real metrics slot and a real coriolis scratch (filled to the kernel
      !! contract: `pv_flux_*` = F_tot, `ke_centre` current everywhere)
      !! completes and leaves the probe's sample state untouched.  A
      !! completes-and-unchanged smoke: the VALUES are pinned by the
      !! `coradv_split_efp_local` region checks; this driver only prints.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(coriolis_adv_t) :: cor
      type(ke_probe_t) :: probe
      integer :: i, j, k, nx, ny

      call grid%init(NXG, NYG, NG, 1.0_wp, 1.0_wp)
      call make_cartesian_metrics(metrics, grid)
      ms%nz_ml = NZ
      call ms%init(grid)
      call fill_ms_state(ms, .false., .false.)
      call cor%init(grid, NZ)
      nx = NXG + 2*NG
      ny = NYG + 2*NG
      do k = 1, NZ
         do j = 1, ny
            do i = 1, nx
               cor%ke_centre%data(i, j, k) = kf(i - NG, j - NG, k)
            end do
         end do
         do j = 1, ny
            do i = 1, nx + 1
               cor%pv_flux_x%data(i, j, k) = ff(i - NG, j - NG, k, 1)
            end do
         end do
         do j = 1, ny + 1
            do i = 1, nx
               cor%pv_flux_y%data(i, j, k) = ff(i - NG, j - NG, k, 2)
            end do
         end do
      end do
      !$omp target enter data map(to: ms)
      call ms%enter_data()
      call cor%enter_data()
      ! The scratch payloads map as `create` plus a device zero fill (`rdb_lazy_fill`), so the host
      ! fill above must be pushed explicitly.
      !$omp target update to(cor%ke_centre%data, cor%pv_flux_x%data, cor%pv_flux_y%data)
      call ensure_comm()

      probe = ke_probe_t()
      probe%enable = .true.
      probe%rim_band = RIM
      probe%east_band = EAST
      call ke_probe_coradv_split(grid, metrics, ms, cor, probe, 1, 1, DT, &
                                 .false., .false.)
      call ke_probe_coradv_split(grid, metrics, ms, cor, probe, 1, 2, DT, &
                                 .true., .true.)
      probe%enable = .false.
      call ke_probe_coradv_split(grid, metrics, ms, cor, probe, 1, 3, DT, &
                                 .false., .false.)

      call cor%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms)
      call ms%destroy()
      call cor%destroy()
      call destroy_cartesian_metrics(metrics)

      call check(error,.not. probe%have_prev .and. .not. probe%header_done, &
                 "coradv-split driver must not touch the sample state")
   end subroutine test_coradv_split_driver

end module test_ocean_ke_probe
