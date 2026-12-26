!! Unit tests for `ppm_h3` inside the windowed tracer-advection drain
!! (`[ocean.vmix] tracer_advection_scheme = "ppm_h3"`,
!! `dt_tracer_advect_ratio > 1`).  The drain moves per-pass VOLUMES
!! (`uhh`), not rates, so the tests drive `drain_swept_flux_x_h3` with
!! volumes and update `hTr`/`hprev` exactly as `continuity_tracer_drain`
!! does (`X -= (F(i+1) - F(i))*iareaT`):
!!
!!   * a uniform tracer stays uniform under a divergent (hprev-changing)
!!     windowed flow, to round-off;
!!   * a 1-D sine translated one revolution converges at better than 1.7
!!     order and beats the legacy drain reconstruction (`drain_parabola_x`
!!     + `drain_swept_flux_x`) on L1 (both reported);
!!   * a step profile under a divergent flow creates no new extrema;
!!   * (through the PRODUCTION `continuity_tracer_drain`) a periodic-x,
!!     diagonal-flow drain is translation-covariant in x: the same field
!!     shifted by half a period gives the shifted result, and the interior
!!     mass is conserved.  (The meridional centre-wrap argument slip
!!     `per_y, per_y` was verified INERT for this observable: `tr_work` is
!!     rebuilt from already-wrapped `hTr`/`hprev`, so its x ghosts agree
!!     either way and the interior answer is bit-identical.)
module test_ocean_tracer_ppm_h3_drain
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: iso_fortran_env, only: output_unit
   use rdb_constants, only: wp
   use rdb_continuity, only: drain_swept_flux_x_h3, drain_swept_flux_x, drain_parabola_x, &
                             drain_fill_conc, continuity_t, continuity_tracer_drain, &
                             continuity_batch_setup, advection_diag_request
   use rdb_ocean_load_tracers, only: ocean_load_tracers_register, ocean_load_tracers_seed
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, ocean_bc_state_init
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   implicit none
   private

   public :: collect_ocean_tracer_ppm_h3_drain_tests

   integer, parameter :: NG = 3
   integer, parameter :: NY = 2
   real(wp), parameter :: PI = 3.14159265358979323846_wp

contains

   subroutine collect_ocean_tracer_ppm_h3_drain_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("drain_uniform_stays_uniform", test_uniform), &
                  new_unittest("drain_sine_translation_order", test_sine), &
                  new_unittest("drain_step_no_new_extrema", test_step), &
                  new_unittest("drain_periodic_x_seam_halo", test_periodic_x_seam), &
                  new_unittest("drain_batched_equals_per_tracer", test_batched_equiv), &
                  new_unittest("drain_kept_fluxes_and_variance", test_kept) &
                  ]
   end subroutine collect_ocean_tracer_ppm_h3_drain_tests

   subroutine wrap_c(np, a)
      integer, intent(in) :: np
      real(wp), intent(inout) :: a(np + 2*NG, NY)
      a(1:NG, :) = a(np + 1:np + NG, :)
      a(NG + np + 1:np + 2*NG, :) = a(NG + 1:2*NG, :)
   end subroutine wrap_c

   subroutine one_pass(np, uhh, hprev, hTr, h3)
      !! One drain pass (zonal): flux from the chosen reconstruction, then
      !! the production update of hTr and hprev.  Periodic in x.
      integer, intent(in) :: np
      real(wp), intent(in) :: uhh(np + 2*NG + 1, NY, 1)
      real(wp), intent(inout) :: hprev(np + 2*NG, NY, 1), hTr(np + 2*NG, NY, 1)
      logical, intent(in) :: h3
      integer :: nx, i
      real(wp) :: divu(NY), divf(NY), hnew(NY)
      real(wp), allocatable :: areaT(:, :), iareaT(:, :), wet(:, :), tr(:, :, :), F(:, :, :)
      real(wp), allocatable :: pal(:, :, :), par(:, :, :), pa6(:, :, :)
      nx = np + 2*NG
      allocate (areaT(nx, NY), iareaT(nx, NY), wet(nx, NY), tr(nx, NY, 1), F(nx + 1, NY, 1))
      allocate (pal(nx, NY, 1), par(nx, NY, 1), pa6(nx, NY, 1))
      areaT = 1.0_wp
      iareaT = 1.0_wp
      wet = 1.0_wp
      tr = 0.0_wp
      F = 0.0_wp
      pal = 0.0_wp
      par = 0.0_wp
      pa6 = 0.0_wp
      call wrap_c(np, hprev(:, :, 1))
      call wrap_c(np, hTr(:, :, 1))
      if (h3) then
         !$acc data copyin(areaT, uhh, hprev, hTr, wet) create(tr) copyout(F)
         call drain_fill_conc(nx, NY, 1, hTr, tr)
         !$acc update self(tr)
         call wrap_c(np, tr(:, :, 1))
         !$acc update device(tr)
         call drain_swept_flux_x_h3(nx, NY, 1, areaT, uhh, hprev, tr, wet, F)
         ! the flux kernel is issued async(1): drain it before copyout reads F
         !$acc wait(1)
         !$acc end data
      else
         !$acc data copyin(areaT, uhh, hprev, hTr, wet) create(tr, pal, par, pa6) copyout(F)
         call drain_parabola_x(nx, NY, 1, wet, hTr, pal, par, pa6, uhh)
         !$acc update self(pal, par, pa6)
         call wrap_c(np, pal(:, :, 1))
         call wrap_c(np, par(:, :, 1))
         call wrap_c(np, pa6(:, :, 1))
         !$acc update device(pal, par, pa6)
         call drain_swept_flux_x(nx, NY, 1, areaT, uhh, hprev, pal, par, pa6, F)
         !$acc end data
      end if
      ! Concentration update (as drain_update_tracer_x): c is the prognostic.
      do i = 1, nx
         divu = (uhh(i + 1, :, 1) - uhh(i, :, 1))*iareaT(i, :)
         divf = (F(i + 1, :, 1) - F(i, :, 1))*iareaT(i, :)
         hnew = hprev(i, :, 1) - divu
         hTr(i, :, 1) = hTr(i, :, 1) + (hTr(i, :, 1)*divu - divf)/hnew
         hprev(i, :, 1) = hnew
      end do
      call wrap_c(np, hprev(:, :, 1))
      call wrap_c(np, hTr(:, :, 1))
   end subroutine one_pass

   subroutine div_flow(np, amp, uhh)
      !! Periodic divergent face volumes: |uhh| < 0.45, hprev changes by
      !! O(amp) each pass.
      integer, intent(in) :: np
      real(wp), intent(in) :: amp
      real(wp), intent(out) :: uhh(np + 2*NG + 1, NY, 1)
      integer :: i
      do i = 1, np + 2*NG + 1
         uhh(i, :, 1) = 0.25_wp + amp*sin(2.0_wp*PI*real(modulo(i - NG - 1, np), wp)/real(np, wp))
      end do
   end subroutine div_flow

   subroutine test_uniform(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: np = 48
      real(wp) :: uhh(np + 2*NG + 1, NY, 1), hprev(np + 2*NG, NY, 1), hTr(np + 2*NG, NY, 1)
      real(wp), parameter :: C0 = 7.5_wp
      real(wp) :: err, exc
      integer :: n
      exc = 0.0_wp
      hprev = 1.0_wp
      hTr = C0
      call div_flow(np, 0.15_wp, uhh)
      do n = 1, 12
         ! alternate the sign so hprev oscillates instead of drifting
         if (mod(n, 2) == 0) uhh = -uhh
         call one_pass(np, uhh, hprev, hTr, .true.)
         exc = max(exc, maxval(abs(hprev - 1.0_wp)))
      end do
      err = maxval(abs(hTr(NG + 1:NG + np, :, 1) - C0))/C0
      write (output_unit, '(a,es10.3,a,es10.3)') '  [drain h3] uniform rel err = ', err, &
         '  max hprev excursion = ', exc
      call check(error, exc > 0.01_wp, "flow must actually be divergent")
      if (allocated(error)) return
      call check(error, err < 1.0e-13_wp, "uniform tracer must stay uniform")
   end subroutine test_uniform

   function sine_l1(np, h3) result(l1)
      !! L1 error after one revolution of sin(2 pi x) at Courant 0.4.
      integer, intent(in) :: np
      logical, intent(in) :: h3
      real(wp) :: l1
      real(wp), parameter :: CU = 0.4_wp
      real(wp), allocatable :: uhh(:, :, :), hprev(:, :, :), hTr(:, :, :), ex(:)
      integer :: n, nsteps, i
      allocate (uhh(np + 2*NG + 1, NY, 1), hprev(np + 2*NG, NY, 1), hTr(np + 2*NG, NY, 1), ex(np))
      uhh = CU
      hprev = 1.0_wp
      do i = 1, np + 2*NG
         hTr(i, :, 1) = 1.0_wp + 0.5_wp*sin(2.0_wp*PI*(real(modulo(i - NG - 1, np), wp) + 0.5_wp)/real(np, wp))
      end do
      nsteps = nint(real(np, wp)/CU)
      do n = 1, nsteps
         call one_pass(np, uhh, hprev, hTr, h3)
      end do
      ! nsteps*CU = np exactly only when np/CU is an integer: np = 32,64,128
      ! and CU = 0.4 give 80, 160, 320.
      do i = 1, np
         ex(i) = 1.0_wp + 0.5_wp*sin(2.0_wp*PI*(real(i - 1, wp) + 0.5_wp)/real(np, wp))
      end do
      l1 = sum(abs(hTr(NG + 1:NG + np, 1, 1) - ex))/real(np, wp)
   end function sine_l1

   subroutine test_sine(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h32, h64, h128, l64, o1, o2
      h32 = sine_l1(32, .true.)
      h64 = sine_l1(64, .true.)
      h128 = sine_l1(128, .true.)
      l64 = sine_l1(64, .false.)
      o1 = log(h32/h64)/log(2.0_wp)
      o2 = log(h64/h128)/log(2.0_wp)
      write (output_unit, '(a,3es11.3,a,2f7.2)') '  [drain h3] sine L1 n=32/64/128 = ', h32, h64, h128, &
         '  order = ', o1, o2
      write (output_unit, '(a,es11.3,a,es11.3)') '  [drain] n=64 L1: legacy = ', l64, '  h3 = ', h64
      call check(error, min(o1, o2) > 1.7_wp, "h3 drain must converge at > 1.7 order")
      if (allocated(error)) return
      call check(error, h64 < l64, "h3 drain must beat the legacy drain scheme on L1")
   end subroutine test_sine

   subroutine test_step(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: np = 64
      real(wp) :: uhh(np + 2*NG + 1, NY, 1), hprev(np + 2*NG, NY, 1), hTr(np + 2*NG, NY, 1)
      real(wp) :: c, cmin, cmax
      integer :: i, n
      hprev = 1.0_wp
      do i = 1, np + 2*NG
         c = 0.0_wp
         if (modulo(i - NG - 1, np) >= np/4 .and. modulo(i - NG - 1, np) < np/2) c = 1.0_wp
         hTr(i, :, 1) = c
      end do
      call div_flow(np, 0.2_wp, uhh)
      cmin = 0.0_wp
      cmax = 1.0_wp
      do n = 1, 6
         if (mod(n, 2) == 0) uhh = -uhh
         call one_pass(np, uhh, hprev, hTr, .true.)
         cmin = min(cmin, minval(hTr(NG + 1:NG + np, :, 1)))
         cmax = max(cmax, maxval(hTr(NG + 1:NG + np, :, 1)))
      end do
      write (output_unit, '(a,2es11.3)') '  [drain h3] step min/max excursion = ', cmin, cmax - 1.0_wp
      call check(error, cmin > -1.0e-12_wp .and. cmax < 1.0_wp + 1.0e-12_wp, "no new extrema")
   end subroutine test_step

   subroutine run_periodic_drain(shift, hTr_out, mass0, mass1)
      !! Production windowed drain (ppm_h3, ratio 2) on a periodic-x,
      !! wall-y channel under a diagonal flow whose x-structure is shifted
      !! by `shift` cells.  Returns the interior salinity hTr (layer 1).
      integer, intent(in) :: shift
      real(wp), allocatable, intent(out) :: hTr_out(:, :)
      real(wp), intent(out) :: mass0, mass1
      integer, parameter :: NXP = 24, NYP = 8, NZ = 2, RATIO = 2
      real(wp), parameter :: H0 = 5.0_wp
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(ocean_metrics_t) :: metrics
      type(ocean_bc_state_t) :: bc
      integer :: nx, ny, i, j, k, i0, j0, j1
      real(wp) :: ph
      call grid%init(NXP, NYP, NG, 1.0_wp, 1.0_wp)
      call make_cartesian_metrics(metrics, grid)
      nx = grid%nx_total
      ny = grid%ny_total
      i0 = NG + 1
      j0 = NG + 1
      j1 = NG + NYP
      ms%nz_ml = NZ
      call ms%init(grid)
      ct%windowed_advection = .true.
      ct%tracer_h3 = .true.
      call ct%init(grid, nz_ml=NZ)
      call ocean_bc_state_init(bc, grid, NZ, n_tracers=size(ms%tracers))
      bc%periodic_x = .true.
      bc%periodic_y = .false.
      bc%north_fold = .false.
      ms%h_layer = H0
      do k = 1, NZ
         do j = 1, ny
            do i = 1, nx
               ph = 2.0_wp*PI*real(modulo(i - i0 + shift, NXP), wp)/real(NXP, wp)
               ms%tracers(ms%idx_salinity)%c(i, j, k) = (2.0_wp + sin(ph) + 0.4_wp*cos(3.0_wp*ph) &
                                                         + 0.05_wp*real(j - j0, wp))
               ms%tracers(ms%idx_temperature)%c(i, j, k) = 10.0_wp
            end do
         end do
      end do
      ! Zonal uniform + meridional x-structured transport (zero on walls).
      ct%uhtr = 1.0_wp
      ct%vhtr = 0.0_wp
      do j = j0 + 1, j1
         do i = 1, nx
            ph = 2.0_wp*PI*real(modulo(i - i0 + shift, NXP), wp)/real(NXP, wp)
            ct%vhtr(i, j, :) = 0.8_wp*(1.0_wp + 0.5_wp*sin(ph))
         end do
      end do
      ! c is the window-START concentration on hprev = h_end + div(vhtr)/area
      ! (uhtr is uniform in x: no zonal divergence); content is sum(h*c).
      mass0 = 0.0_wp
      do k = 1, NZ
         do j = j0, j1
            do i = i0, NG + NXP
               mass0 = mass0 + (H0 + ct%vhtr(i, j + 1, k) - ct%vhtr(i, j, k))* &
                       ms%tracers(ms%idx_salinity)%c(i, j, k)
            end do
         end do
      end do
      !$acc enter data copyin(ms)
      call ms%enter_data()
      !$acc enter data copyin(ct)
      call ct%enter_data()
      !$acc enter data copyin(metrics)
      call metrics%enter_data()
      !$acc enter data copyin(bc)
      call continuity_tracer_drain(grid, metrics, ct, ms, RATIO, bc=bc)
      !$acc exit data delete(bc)
      call metrics%exit_data()
      !$acc exit data delete(metrics)
      call ct%exit_data()
      !$acc exit data delete(ct)
      call ms%exit_data()
      !$acc exit data delete(ms)
      mass1 = sum(ms%h_layer(i0:NG + NXP, j0:j1, :)*ms%tracers(ms%idx_salinity)%c(i0:NG + NXP, j0:j1, :))
      allocate (hTr_out(NXP, NYP))
      hTr_out = ms%tracers(ms%idx_salinity)%c(i0:NG + NXP, j0:j1, 1)
      call ct%destroy()
      call ms%destroy()
      call destroy_cartesian_metrics(metrics)
   end subroutine run_periodic_drain

   subroutine test_periodic_x_seam(error)
      !! Periodic-x, windowed ppm_h3 drain, diagonal flow: translating the
      !! initial field and the flow by s cells must translate the answer,
      !! and the interior mass must close.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NXP = 24, NYP = 8, S = 7
      real(wp), allocatable :: a(:, :), b(:, :)
      real(wp) :: m0a, m1a, m0b, m1b, dmax, rel
      integer :: m
      call run_periodic_drain(0, a, m0a, m1a)
      call run_periodic_drain(S, b, m0b, m1b)
      dmax = 0.0_wp
      do m = 1, NXP
         dmax = max(dmax, maxval(abs(a(modulo(m - 1 + S, NXP) + 1, :) - b(m, :))))
      end do
      rel = max(abs(m1a - m0a)/m0a, abs(m1b - m0b)/m0b)
      write (output_unit, '(a,es10.3,a,es10.3)') '  [drain h3 periodic-x] shift mismatch = ', dmax, &
         '  mass rel err = ', rel
      call check(error, dmax < 1.0e-11_wp, "periodic-x drain must be translation covariant")
      if (allocated(error)) return
      call check(error, rel < 1.0e-12_wp, "periodic-x drain must conserve interior mass")
   end subroutine test_periodic_x_seam

   subroutine run_batch_drain(nbc, nload, c_out, bud_out, mass0, mass1)
      !! The periodic windowed ppm_h3 drain of `run_periodic_drain` (shift 0) with
      !! T, S and `nload` load tracers (`n_load_tracers`: registered, seeded as
      !! copies of S; load_002 then made uniform, load_003.. scaled).  `nbc` = 0
      !! keeps the per-tracer drain; `nbc` > 0 calls `continuity_batch_setup`
      !! (as `rdb_ocean_setup_vmix` does) so the tracers drain in packed batches
      !! of up to `nbc` slots.  Returns every tracer's interior c, both horizontal
      !! advection budgets, and each tracer's content before/after.
      integer, intent(in) :: nbc, nload
      real(wp), allocatable, intent(out) :: c_out(:, :, :, :), bud_out(:, :, :, :)
      real(wp), allocatable, intent(out) :: mass0(:), mass1(:)
      integer, parameter :: NXP = 24, NYP = 8, NZ = 2, RATIO = 2
      real(wp), parameter :: H0 = 5.0_wp
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(ocean_metrics_t) :: metrics
      type(ocean_bc_state_t) :: bc
      integer :: nx, ny, i, j, k, it, nt, i0, j0, j1
      real(wp) :: ph
      call grid%init(NXP, NYP, NG, 1.0_wp, 1.0_wp)
      call make_cartesian_metrics(metrics, grid)
      nx = grid%nx_total
      ny = grid%ny_total
      i0 = NG + 1
      j0 = NG + 1
      j1 = NG + NYP
      ms%nz_ml = NZ
      call ms%init(grid)
      call ocean_load_tracers_register(ms, grid, nload)
      nt = size(ms%tracers)
      ct%windowed_advection = .true.
      ct%tracer_h3 = .true.
      call ct%init(grid, nz_ml=NZ)
      if (nbc > 0) call continuity_batch_setup(ct, ms, nbc)
      call ocean_bc_state_init(bc, grid, NZ, n_tracers=nt)
      bc%periodic_x = .true.
      bc%periodic_y = .false.
      bc%north_fold = .false.
      ms%h_layer = H0
      do k = 1, NZ
         do j = 1, ny
            do i = 1, nx
               ph = 2.0_wp*PI*real(i - i0, wp)/real(NXP, wp)
               ms%tracers(ms%idx_salinity)%c(i, j, k) = (2.0_wp + sin(ph) + 0.4_wp*cos(3.0_wp*ph) &
                                                         + 0.05_wp*real(j - j0, wp))
               ms%tracers(ms%idx_temperature)%c(i, j, k) = 10.0_wp + 0.5_wp*cos(ph) + 0.1_wp*real(k, wp)
            end do
         end do
      end do
      call ocean_load_tracers_seed(ms)
      do it = 3, nt
         if (it == 4) then
            ms%tracers(it)%c = 3.0_wp
         else if (it > 4) then
            ms%tracers(it)%c = ms%tracers(it)%c*(1.0_wp + 0.2_wp*real(it, wp)) &
                               + 0.3_wp*ms%tracers(ms%idx_temperature)%c
         end if
      end do
      ct%uhtr = 1.0_wp
      ct%vhtr = 0.0_wp
      do j = j0 + 1, j1
         do i = 1, nx
            ph = 2.0_wp*PI*real(i - i0, wp)/real(NXP, wp)
            ct%vhtr(i, j, :) = 0.8_wp*(1.0_wp + 0.5_wp*sin(ph))
         end do
      end do
      allocate (c_out(NXP, NYP, NZ, nt), bud_out(NXP, NYP, NZ, 2), mass0(nt), mass1(nt))
      do it = 1, nt
         mass0(it) = 0.0_wp
         do k = 1, NZ
            do j = j0, j1
               do i = i0, NG + NXP
                  mass0(it) = mass0(it) + (H0 + ct%vhtr(i, j + 1, k) - ct%vhtr(i, j, k))*ms%tracers(it)%c(i, j, k)
               end do
            end do
         end do
      end do
      !$acc enter data copyin(ms)
      call ms%enter_data()
      !$acc enter data copyin(ct)
      call ct%enter_data()
      !$acc enter data copyin(metrics)
      call metrics%enter_data()
      !$acc enter data copyin(bc)
      call continuity_tracer_drain(grid, metrics, ct, ms, RATIO, bc=bc)
      do it = 1, nt
         !$acc update self(ms%tracers(it)%c)
      end do
      !$acc update self(ms%heat_budget_horiz_adv, ms%salt_budget_horiz_adv)
      !$acc exit data delete(bc)
      call metrics%exit_data()
      !$acc exit data delete(metrics)
      call ct%exit_data()
      !$acc exit data delete(ct)
      call ms%exit_data()
      !$acc exit data delete(ms)
      do it = 1, nt
         c_out(:, :, :, it) = ms%tracers(it)%c(i0:NG + NXP, j0:j1, :)
         mass1(it) = sum(ms%h_layer(i0:NG + NXP, j0:j1, :)*ms%tracers(it)%c(i0:NG + NXP, j0:j1, :))
      end do
      bud_out(:, :, :, 1) = ms%heat_budget_horiz_adv(i0:NG + NXP, j0:j1, :)
      bud_out(:, :, :, 2) = ms%salt_budget_horiz_adv(i0:NG + NXP, j0:j1, :)
      call ct%destroy()
      call ms%destroy()
      call destroy_cartesian_metrics(metrics)
   end subroutine run_batch_drain

   subroutine test_batched_equiv(error)
      !! The batched windowed ppm_h3 drain (`continuity_batch_setup`) must equal
      !! the per-tracer drain BITWISE, for 6 tracers (T, S, 4 load tracers) at
      !! `drain_tracer_batch` = 1, 4 (the second launch chunk holds 2 of 4 slots),
      !! 5 (1 of 5), 6 and 8 (wider than the tracer count), budgets included.
      !! Analytic checks on the per-tracer reference: a uniform tracer stays
      !! uniform, and every tracer's content closes.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NLOAD = 4, NB(5) = [1, 4, 5, 6, 8]
      real(wp), allocatable :: c_ref(:, :, :, :), b_ref(:, :, :, :), m0(:), m1(:)
      real(wp), allocatable :: c_new(:, :, :, :), b_new(:, :, :, :), n0(:), n1(:)
      integer :: ib, it
      checks: block
         call run_batch_drain(0, NLOAD, c_ref, b_ref, m0, m1)
         call check(error, size(c_ref, 4), 2 + NLOAD, "n_load_tracers registered N passive tracers")
         if (allocated(error)) exit checks
         do it = 1, size(c_ref, 4)
            call check(error, abs(m1(it) - m0(it)) <= 1.0e-12_wp*abs(m0(it)), "drain closes the content of every tracer")
            if (allocated(error)) exit checks
         end do
         call check(error, maxval(abs(c_ref(:, :, :, 4) - 3.0_wp)) < 1.0e-12_wp, "a uniform tracer stays uniform")
         if (allocated(error)) exit checks
         call check(error, maxval(abs(c_ref(:, :, :, 1) - c_ref(:, :, :, 3))) == 0.0_wp, &
                    "load_001 (seeded from S) drains exactly like S")
         if (allocated(error)) exit checks
         call check(error, maxval(abs(c_ref(:, :, :, 2) - 10.0_wp)) > 1.0e-3_wp, "the drain must move T (non-trivial)")
         if (allocated(error)) exit checks
         do ib = 1, size(NB)
            call run_batch_drain(NB(ib), NLOAD, c_new, b_new, n0, n1)
            do it = 1, size(c_ref, 4)
               call check(error, all(c_new(:, :, :, it) == c_ref(:, :, :, it)), &
                          "batched drain must equal the per-tracer drain bitwise (every tracer)")
               if (allocated(error)) exit checks
            end do
            call check(error, all(b_new == b_ref), "batched drain budgets must equal the per-tracer ones bitwise")
            if (allocated(error)) exit checks
         end do
      end block checks
   end subroutine test_batched_equiv

   subroutine test_kept(error)
      !! The per-tracer and the packed drain keep the same transports and variance production.
      type(error_type), allocatable, intent(out) :: error
      call kept_case(0, error)
      if (allocated(error)) return
      call kept_case(2, error)
   end subroutine test_kept

   subroutine kept_case(nbc, error)
      !! What the drain keeps for `T_adx_2d` and `*_varprod_adv`, in a channel periodic in x with walls
      !! in y (unit cells, 100 s window). Uniform T = 10: its zonal transport is 10 times the volume
      !! moved, and advection makes no variance. Structured S: each column changes by the convergence
      !! of the kept transport, and as the variance fluxes cancel over the closed channel, the
      !! production adds up to the change of `sum(h S^2)`, a loss.
      integer, intent(in) :: nbc
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NXP = 24, NYP = 8, NZ = 2, RATIO = 2
      real(wp), parameter :: H0 = 5.0_wp, WINDOW = 100.0_wp
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(ocean_metrics_t) :: metrics
      type(ocean_bc_state_t) :: bc
      integer :: nx, ny, i, j, k, i0, i1, j0, j1
      real(wp) :: ph, err_col, dcol, dvar, vsum
      character(len=16) :: tag
      write (tag, '(a,i0)') " nbc = ", nbc
      call grid%init(NXP, NYP, NG, 1.0_wp, 1.0_wp)
      call make_cartesian_metrics(metrics, grid)
      nx = grid%nx_total
      ny = grid%ny_total
      i0 = NG + 1
      i1 = NG + NXP
      j0 = NG + 1
      j1 = NG + NYP
      ms%nz_ml = NZ
      call ms%init(grid)
      ct%windowed_advection = .true.
      ct%tracer_h3 = .true.
      call ct%init(grid, nz_ml=NZ)
      if (nbc > 0) call continuity_batch_setup(ct, ms, nbc)
      call advection_diag_request(ct, 1, .true., nx, ny, NZ)
      call advection_diag_request(ct, 2, .true., nx, ny, NZ)
      ct%t_dyn_rel_adv = WINDOW
      call ocean_bc_state_init(bc, grid, NZ, n_tracers=size(ms%tracers))
      bc%periodic_x = .true.
      bc%periodic_y = .false.
      bc%north_fold = .false.
      ms%h_layer = H0
      do k = 1, NZ
         do j = 1, ny
            do i = 1, nx
               ph = 2.0_wp*PI*real(i - i0, wp)/real(NXP, wp)
               ms%tracers(ms%idx_salinity)%c(i, j, k) = 2.0_wp + sin(ph) + 0.4_wp*cos(3.0_wp*ph) &
                                                        + 0.05_wp*real(j - j0, wp) + 0.3_wp*real(k, wp)
               ms%tracers(ms%idx_temperature)%c(i, j, k) = 10.0_wp
            end do
         end do
      end do
      ct%uhtr = 1.0_wp
      ct%vhtr = 0.0_wp
      do j = j0 + 1, j1
         do i = 1, nx
            ph = 2.0_wp*PI*real(i - i0, wp)/real(NXP, wp)
            ct%vhtr(i, j, :) = 0.8_wp*(1.0_wp + 0.5_wp*sin(ph))
         end do
      end do
      !$acc enter data copyin(ms)
      call ms%enter_data()
      !$acc enter data copyin(ct)
      call ct%enter_data()
      !$acc enter data copyin(metrics)
      call metrics%enter_data()
      !$acc enter data copyin(bc)
      call continuity_tracer_drain(grid, metrics, ct, ms, RATIO, bc=bc)
      !$acc update self(ms%tracers(ms%idx_salinity)%c, ct%adv_h0)
      !$acc update self(ct%adv_diag(1)%fx_2d, ct%adv_diag(1)%varprod)
      !$acc update self(ct%adv_diag(2)%fx_2d, ct%adv_diag(2)%fy_2d, ct%adv_diag(2)%c0, ct%adv_diag(2)%varprod)
      !$acc exit data delete(bc)
      call metrics%exit_data()
      !$acc exit data delete(metrics)
      call ct%exit_data()
      !$acc exit data delete(ct)
      call ms%exit_data()
      !$acc exit data delete(ms)

      call check(error, maxval(abs(ct%adv_diag(1)%fx_2d(i0:i1, j0:j1) - 10.0_wp*real(NZ, wp)/WINDOW)) < 1.0e-13_wp, &
                 "zonal transport of a uniform tracer"//tag)
      if (.not. allocated(error)) then
         call check(error, maxval(abs(ct%adv_diag(1)%varprod(i0:i1, j0:j1, :))) < 1.0e-12_wp, &
                    "a uniform tracer has no variance to lose"//tag)
      end if
      associate (c0 => ct%adv_diag(2)%c0, c1 => ms%tracers(ms%idx_salinity)%c, h0 => ct%adv_h0, h1 => ms%h_layer, &
                 fx => ct%adv_diag(2)%fx_2d, fy => ct%adv_diag(2)%fy_2d)
         err_col = 0.0_wp
         do j = j0, j1
            do i = i0, i1
               dcol = sum(h1(i, j, :)*c1(i, j, :) - h0(i, j, :)*c0(i, j, :))/WINDOW
               err_col = max(err_col, abs(dcol + (fx(i + 1, j) - fx(i, j)) + (fy(i, j + 1) - fy(i, j))))
            end do
         end do
         dvar = sum(h1(i0:i1, j0:j1, :)*c1(i0:i1, j0:j1, :)**2 - h0(i0:i1, j0:j1, :)*c0(i0:i1, j0:j1, :)**2)/WINDOW
      end associate
      vsum = sum(ct%adv_diag(2)%varprod(i0:i1, j0:j1, :))
      write (output_unit, '(a,a,es10.3,a,2es13.5)') '  [drain kept]'//tag, '  column error = ', err_col, &
         '  variance production, change = ', vsum, dvar
      if (.not. allocated(error)) call check(error, err_col < 1.0e-13_wp, "column budget from the kept transports"//tag)
      if (.not. allocated(error)) call check(error, dvar < -1.0e-5_wp, "the case must lose variance"//tag)
      if (.not. allocated(error)) then
         call check(error, abs(vsum - dvar) < 1.0e-10_wp*abs(dvar) + 1.0e-13_wp, "production is not the variance change"//tag)
      end if
      call ct%destroy()
      call ms%destroy()
      call destroy_cartesian_metrics(metrics)
   end subroutine kept_case

end module test_ocean_tracer_ppm_h3_drain
