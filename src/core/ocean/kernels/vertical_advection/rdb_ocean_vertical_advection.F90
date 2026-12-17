!! Vertical tracer advection on the ocean multilayer C-grid.
!!
!! Two-piece kernel:
!!
!!   1. `compute_w_from_continuity` diagnoses `ms%w_interface` from the horizontal-continuity
!!      residual `ms%flux_h_layer`, integrating up from the bed (`w_interface(:, :, 1) = 0`). The
!!      surface value `w_interface(:, :, nz+1)` is then the free-surface displacement rate.
!!
!!   2. `tracer_advect_vertical` applies first-order upwind-in-z advection to every registered
!!      tracer; the registry indirection appears only in the wrapper.
!!
!! Convention (ROMS-style, bottom-up): `w_interface(:, :, k)` is the interface between layer k-1
!! (below) and layer k (above); `k = 1` (bed) is forced to zero, `k = nz+1` is the surface.
!!
!! Tracer flux at interface k = `w_interface(k) * Tr_face_upwind(k)`, so layer k updates as
!!   d(h*c)/dt = w_interface(k) * Tr_face(k) - w_interface(k+1) * Tr_face(k+1)  (positive w = up).
!!
!! Per-tracer gating: respects `tracer_t%do_vertical_exchange` (default true); forced and
!! diagnostic tracers can opt out at the registry level.
module rdb_ocean_vertical_advection
   use rdb_constants, only: H_VANISHED, wp, H_DIV_EPS
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_tracer, only: TRACER_BUDGET_HEAT, TRACER_BUDGET_SALT
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_field_pool, only: fld_pool, field_pool_reserve, field_pool_acquire, field_pool_release
   implicit none
   private

   public :: ocean_vertical_advection_t
   public :: compute_w_from_continuity
   public :: tracer_advect_vertical

   type :: ocean_vertical_advection_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.
      logical :: enforce_bed_bc = .true.
         !! When true the bed interface w is forced to zero before integration regardless of what
         !! `compute_w_from_continuity` is handed.  Disable only to inject a sub-bed flow source
         !! (test instrumentation).
   contains
      procedure, non_overridable :: init => ocean_vert_adv_init
      procedure, non_overridable :: destroy => ocean_vert_adv_destroy
      procedure, non_overridable :: enter_data => ocean_vert_adv_enter_data
      procedure, non_overridable :: exit_data => ocean_vert_adv_exit_data
      procedure, non_overridable :: bytes => ocean_vertical_advection_bytes
   end type ocean_vertical_advection_t

contains

   subroutine ocean_vert_adv_init(this, grid, nz_ml)
      class(ocean_vertical_advection_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      ! `F_face`, `h_pair_prev` are call scratch in the shared field pool.
      block
         integer(int64) :: o(2)
         integer(int64) :: ntot
         call vert_adv_fp_offsets(nx, ny, nz, o, ntot)
         call field_pool_reserve(ntot, 0_int64)
      end block
      this%is_init = .true.
   end subroutine ocean_vert_adv_init

   subroutine ocean_vert_adv_destroy(this)
      class(ocean_vertical_advection_t), intent(inout) :: this
      this%is_init = .false.
   end subroutine ocean_vert_adv_destroy

   subroutine ocean_vert_adv_enter_data(this)
      !! Type-bound wrapper; delegates to the non-polymorphic impl so the device-attach map base is
      !! the heap object, not a polymorphic stack box (AMD libomptarget cross-slot-overlap fix).
      class(ocean_vertical_advection_t), intent(inout) :: this
      select type (this)
      type is (ocean_vertical_advection_t)
         call ocean_vert_adv_enter_data_impl(this)
      end select
   end subroutine ocean_vert_adv_enter_data

   subroutine ocean_vert_adv_enter_data_impl(this)
      type(ocean_vertical_advection_t), intent(inout) :: this
   end subroutine ocean_vert_adv_enter_data_impl

   subroutine ocean_vert_adv_exit_data(this)
      class(ocean_vertical_advection_t), intent(inout) :: this
      select type (this)
      type is (ocean_vertical_advection_t)
         call ocean_vert_adv_exit_data_impl(this)
      end select
   end subroutine ocean_vert_adv_exit_data

   subroutine ocean_vert_adv_exit_data_impl(this)
      type(ocean_vertical_advection_t), intent(inout) :: this
   end subroutine ocean_vert_adv_exit_data_impl

   pure subroutine compute_w_from_continuity(grid, this, ms)
      !! Fill `ms%w_interface` by integrating the horizontal-continuity residual upward from the
      !! bed.  Eulerian z:
      !!
      !!   w_interface(:, :, 1)    = 0  (bed BC)
      !!   w_interface(:, :, k+1)  = w_interface(:, :, k) - flux_h_layer(k)
      !!
      !! With this w, dh/dt = -horizontal_div + (w(k) - w(k+1)) = 0, so layer thicknesses stay at
      !! their initial Eulerian z positions.  `continuity_compute_fluxes` must run first
      !! (`flux_h_layer` is the input).  The recurrence is data-dependent in k, so the loop is
      !! serial in k inside each column; columns are parallelised over `(j, i)`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vertical_advection_t), intent(in) :: this
      type(multilayer_state_t), intent(inout) :: ms

      integer :: nx, ny, nz
      logical :: enforce_bed

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      enforce_bed = this%enforce_bed_bc

      call vadv_w_impl(nx, ny, nz, enforce_bed, ms%flux_h_layer, ms%w_interface)
   end subroutine compute_w_from_continuity

   pure subroutine vadv_w_impl(nx, ny, nz, enforce_bed, flux_h_layer, w_interface)
      !! Flat explicit-shape impl of `compute_w_from_continuity` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components).
      integer, intent(in) :: nx, ny, nz
      logical, intent(in) :: enforce_bed
      real(wp), intent(in) :: flux_h_layer(nx, ny, nz)
      real(wp), intent(inout) :: w_interface(nx, ny, nz + 1)
      integer :: i, j, k

      do concurrent(j=1:ny, i=1:nx)
         if (enforce_bed) then
            w_interface(i, j, 1) = 0.0_wp
         end if
         do k = 1, nz
            w_interface(i, j, k + 1) = w_interface(i, j, k) - &
                                          flux_h_layer(i, j, k)
         end do
      end do
   end subroutine vadv_w_impl

   subroutine tracer_advect_vertical(grid, this, ms, dt, active)
      !! First-order upwind-in-z vertical advection of every registered tracer, then `h_layer` is
      !! updated by the same vertical mass-flux divergence, so a uniform `c` stays uniform however
      !! divergent `w` is.
      !!
      !! `h_layer` is snapshotted into `this%h_pair_prev` (`h-`), updated to `h+`, and every tracer
      !! takes the pair; the tracer kernel reads only `h-`. In Eulerian-z the h update exactly
      !! cancels the horizontal one from `continuity_tracer_step_split`, so `h_layer` stays at its
      !! initial z values. `do_vertical_exchange` lets diagnostic / forced tracers opt out.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vertical_advection_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: active
         !! Optional gate (thermo cadence).  Absent => kernel runs; present-and-false => early return.

      integer :: it
      integer(int64) :: fo(2)
      integer(int64) :: fn

      if (present(active)) then
         if (.not. active) return
      end if
      ! Call scratch (`F_face`, `h_pair_prev`): the shared field pool, held to the end of this call.
      call vert_adv_fp_offsets(grid%nx_total, grid%ny_total, ms%nz_ml, fo, fn)
      call field_pool_acquire(fn, 0_int64, "vert_adv")
      call copy_h_before(grid%nx_total, grid%ny_total, ms%nz_ml, ms%h_layer, fld_pool(fo(2)))
      call apply_w_to_h_layer(grid%nx_total, grid%ny_total, ms%nz_ml, dt, &
                              ms%w_interface, ms%h_layer)
      if (allocated(ms%tracers)) then
         do it = 1, size(ms%tracers)
            if (.not. ms%tracers(it)%do_vertical_exchange) cycle
            select case (ms%tracers(it)%budget_id)
            case (TRACER_BUDGET_HEAT)
               call tracer_advect_vertical_one_impl( &
                  grid%nx_total, grid%ny_total, ms%nz_ml, dt, &
                  fld_pool(fo(2)), ms%h_layer, ms%w_interface, ms%tracers(it)%c, &
                  fld_pool(fo(1)), budget=ms%heat_budget_vert_adv)
            case (TRACER_BUDGET_SALT)
               call tracer_advect_vertical_one_impl( &
                  grid%nx_total, grid%ny_total, ms%nz_ml, dt, &
                  fld_pool(fo(2)), ms%h_layer, ms%w_interface, ms%tracers(it)%c, &
                  fld_pool(fo(1)), budget=ms%salt_budget_vert_adv)
            case default
               call tracer_advect_vertical_one_impl( &
                  grid%nx_total, grid%ny_total, ms%nz_ml, dt, &
                  fld_pool(fo(2)), ms%h_layer, ms%w_interface, ms%tracers(it)%c, &
                  fld_pool(fo(1)))
            end select
         end do
      end if
      call field_pool_release("vert_adv")
   end subroutine tracer_advect_vertical

   pure subroutine vert_adv_fp_offsets(nx, ny, nz, o, ntot)
      !! Field-pool layout of the call scratch: `F_face (nx,ny,nz+1)`, `h_pair_prev (nx,ny,nz)`.
      integer, intent(in) :: nx, ny, nz
      integer(int64), intent(out) :: o(2)
      integer(int64), intent(out) :: ntot
      o(1) = 1
      o(2) = o(1) + int(nx, int64)*ny*(nz + 1)
      ntot = o(2) + int(nx, int64)*ny*nz - 1
   end subroutine vert_adv_fp_offsets

   pure subroutine copy_h_before(nx, ny, nz, h_layer, h_prev)
      !! `h_prev = h_layer` (explicit-shape device copy): the `h⁻` snapshot.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(inout) :: h_prev(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         h_prev(i, j, k) = h_layer(i, j, k)
      end do
   end subroutine copy_h_before

   pure subroutine apply_w_to_h_layer(nx, ny, nz, dt, w_interface, h_layer)
      !! `h_layer(k) += dt * (w(k) - w(k+1))` per cell.  Bed and surface interfaces feed through
      !! whatever w the caller set (zero at the bed after `compute_w_from_continuity` with
      !! `enforce_bed_bc = true`).  No h-floor: plain accumulation, so the caller must guard
      !! against negative thickness if the prescribed w + dt is large.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: w_interface(nx, ny, nz + 1)
      real(wp), intent(inout) :: h_layer(nx, ny, nz)

      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         h_layer(i, j, k) = h_layer(i, j, k) + &
                            dt*(w_interface(i, j, k) - w_interface(i, j, k + 1))
      end do
   end subroutine apply_w_to_h_layer

   pure subroutine tracer_advect_vertical_one_impl(nx, ny, nz, dt, &
                                                   h_before, h_after, w_interface, c, F_face, budget)
      !! Flat-impl first-order upwind-in-z vertical advection for one tracer, in two passes. A
      !! single pass races under `do concurrent`: each layer reads its neighbour's `c` while it is
      !! written.
      !!   Pass 1: `F_face(:, :, k)`, k = 1..nz+1, is the upwind tracer flux at interface k; bed and
      !!     surface faces are zero. Reads `c` only.
      !!   Pass 2: `c(k) += dt * (F_face(k) - F_face(k+1))`. Reads `F_face` only.
      !!
      !! The shared `F_face` scratch lives on `ocean_vertical_advection_t`. A vanished donor carries
      !! its last water's value, and its flux is weighted by `w`. `budget` (optional) accumulates
      !! the increment.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: h_before(nx, ny, nz)
         !! Thickness before the vertical update (`h-`); the upwind donor concentration is read
         !! against it.
      real(wp), intent(in) :: h_after(nx, ny, nz)
         !! Thickness after the vertical update (`h+`); retained for the pair's contract (the
         !! divide recomputes `h+` from `w_interface`).
      real(wp), intent(in) :: w_interface(nx, ny, nz + 1)
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: F_face(nx, ny, nz + 1)
      real(wp), intent(inout), optional :: budget(nx, ny, nz)

      integer :: i, j, k
      real(wp) :: w_at_k, T_donor, div_w, div_f, h_new

      ! ---- Pass 1: per-interface upwind tracer flux ----
      do concurrent(k=2:nz, j=1:ny, i=1:nx) &
         local(w_at_k, T_donor)
         w_at_k = w_interface(i, j, k)
         if (w_at_k >= 0.0_wp) then
            T_donor = c(i, j, k - 1)
         else
            T_donor = c(i, j, k)
         end if
         F_face(i, j, k) = w_at_k*T_donor
      end do
      ! Bed and surface fluxes: zero by closed BC.
      do concurrent(j=1:ny, i=1:nx)
         F_face(i, j, 1) = 0.0_wp
         F_face(i, j, nz + 1) = 0.0_wp
      end do

      ! ---- Pass 2: concentration update ----
      ! c+ = (c h- + dt (F_k - F_k+1))/h+ with h+ = h- + dt (w_k - w_k+1), the
      ! thickness `apply_w_to_h_layer` writes, written as
      ! c + dt (F_k - F_k+1 - (w_k - w_k+1) c)/h+: a uniform c is reproduced to
      ! round-off whatever h does (Griffies et al. 2020).  A layer the pass
      ! empties (h+ <= H_DIV_EPS) keeps its c.  The budget increment stays the
      ! exact flux divergence, independent of the divide.
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_w, div_f, h_new)
         div_w = w_interface(i, j, k) - w_interface(i, j, k + 1)
         div_f = F_face(i, j, k) - F_face(i, j, k + 1)
         h_new = h_before(i, j, k) + dt*div_w
         if (h_new > H_DIV_EPS) then
            c(i, j, k) = c(i, j, k) + dt*(div_f - div_w*c(i, j, k))/h_new
         end if
      end do
      if (present(budget)) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            budget(i, j, k) = budget(i, j, k) + &
                              dt*(F_face(i, j, k) - F_face(i, j, k + 1))
         end do
      end if
   end subroutine tracer_advect_vertical_one_impl

   pure function ocean_vertical_advection_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the vertical advection slot (0 when
      !! unallocated).
      class(ocean_vertical_advection_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = 0_int64
      ! `F_face`, `h_pair_prev` are field-pool call scratch (`tracer_advect_vertical`).
   end function ocean_vertical_advection_bytes

#include "rdb_tracer_conc.inc"

end module rdb_ocean_vertical_advection
