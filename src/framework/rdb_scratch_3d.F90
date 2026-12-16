!! Reusable 3D scratch-buffer type.
module rdb_scratch_3d
   !! Single owner for `(n1, n2, n3)` scratch arrays.  Every column-local kernel slot
   !! (continuity, coriolis_adv, pressure_force, lateral-mix vorticity scratch, KPP solve
   !! scratch) declares its per-step workspace as a `scratch_3d_buffer_t` rather than a bare
   !! `real(wp), allocatable :: foo(:, :, :)`.
   !!
   !! Why centralise:
   !!   1. **One allocation policy.**  The strided hybrid loop pattern sizes every column-local
   !!      scratch at `(stride, stride, nz_ml)` with `stride = ocean_state%column_stride`.
   !!
   !!      The pattern: a column-local kernel (anything with `nz`-sized scratch per `(i,j)`:
   !!      vmix/KPP, continuity-PPM, Coriolis with q at corners, vorticity-gradient, FV pressure
   !!      force) tiles the plane with a host loop and runs a `do concurrent` over each tile and
   !!      all layers, writing only into the tile's scratch:
   !!
   !!          do i_out = 1, nx, stride
   !!             do j_out = 1, ny, stride
   !!                do concurrent (k=1:nz_ml, j_in=1:min(stride, ny-j_out+1), &
   !!                               i_in=1:min(stride, nx-i_out+1))
   !!                   i = i_out + i_in - 1;  j = j_out + j_in - 1
   !!                   ! read state, write this%scratch%data(i_in, j_in, k)
   !!                end do
   !!             end do
   !!          end do
   !!
   !!      `stride = 1` is pure-column form (cache-friendly on CPUs); `stride = nx` is one
   !!      plane-wide launch (maximum GPU occupancy).  Reference: Kommera & Appelhans (NVIDIA,
   !!      CESM SEWG 2026), "One Codebase with Good Performance on both CPUs and GPUs, for
   !!      Column-based Loop Structures".
   !!   2. **One GPU-mapping site.**  `enter_data` / `exit_data` live on the type, so every slot
   !!      inherits the mapping.
   !!
   !! Device contract: after `enter_data` the device copy holds zero, so a buffer whose producer
   !! is SKIPPED for a step reads as zero on every toolchain; a buffer that called
   !! `keep_host_payload` instead holds its HOST payload (zero, or what a warm-restart read restored
   !! before the map), so a checkpointed buffer keeps its restored value.  Default buffers are mapped
   !! `create` and zeroed on the device (`rdb_lazy_fill`): their host copy is never written and is
   !! undefined on an offload build until an `update self`.  Gate: `tests/test_scratch_3d_device.F90`.
   use rdb_constants, only: wp
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_mem_report, only: arr_bytes
   use rdb_lazy_fill, only: alloc_fill, device_fill
   implicit none
   private

   public :: scratch_3d_buffer_t
   ! Non-polymorphic device-attach entry points.  Owning slots call these directly (with a
   ! `type(scratch_3d_buffer_t)` actual) so the OpenMP map base is the heap object, not a
   ! polymorphic stack box (AMD libomptarget cross-slot overlap).  The type-bound `enter_data` /
   ! `exit_data` are thin select-type wrappers over these.
   public :: scratch_3d_buffer_enter_data_impl
   public :: scratch_3d_buffer_exit_data_impl

   type :: scratch_3d_buffer_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.  Prefer this to `allocated(this%data)`: it tracks
         !! GPU device attachment too.

      ! ---- Declared shape ----
      integer :: n1 = 0
         !! First-dim size, typically `stride` (or `stride+1` on
         !! face-located buffers).
      integer :: n2 = 0
         !! Second-dim size, typically `stride`.
      integer :: n3 = 0
         !! Third-dim size, typically `nz_ml` (or `nz_ml+1` for
         !! layer-interface buffers).

      ! ---- Payload ----
      real(wp), allocatable :: data(:, :, :)
         !! The scratch storage.  Access in a kernel as `slot%scratch%data(i, j, k)`.  A *single*
         !! derived type (not an array of derived types), so the array-of-DT `!$acc` indirection
         !! problem does not apply.

      logical :: host_payload = .false.
         !! The HOST payload is meaningful before the device map (restart state, restored on the host
         !! before `enter_data`): set by `keep_host_payload`, it makes `enter_data` copy the host
         !! payload in.  Otherwise the payload is mapped with `create` and zeroed on the device, and
         !! the host pages are never touched (no resident host memory for a device-only buffer).

      ! ---- Optional name ----
      character(len=32) :: name = ""
         !! Human-readable tag for diagnostics ("kpp_bulk_ri_scratch", "ppm_h_face_left_x", ...).
   contains
      procedure, non_overridable :: init => scratch_3d_buffer_init
      procedure, non_overridable :: destroy => scratch_3d_buffer_destroy
      procedure, non_overridable :: enter_data => scratch_3d_buffer_enter_data
      procedure, non_overridable :: exit_data => scratch_3d_buffer_exit_data
      procedure, non_overridable :: bytes => scratch_3d_buffer_bytes
      procedure, non_overridable :: keep_host_payload => scratch_3d_buffer_keep_host_payload
   end type scratch_3d_buffer_t

contains

   subroutine scratch_3d_buffer_init(this, n1, n2, n3, name)
      !! Allocate the storage at (n1, n2, n3).  Zero-filled on a build that does not offload; on the
      !! offload build (`RDB_GPU_OFFLOAD`) the host pages are left untouched and `enter_data` zeroes the DEVICE copy
      !! (see `host_payload` / `keep_host_payload` for buffers whose host payload matters).
      class(scratch_3d_buffer_t), intent(inout) :: this
      integer, intent(in) :: n1, n2, n3
      character(len=*), intent(in), optional :: name
      this%n1 = n1
      this%n2 = n2
      this%n3 = n3
      if (present(name)) this%name = name
      allocate (this%data(n1, n2, n3))
      call alloc_fill(this%data, 0.0_wp)
      this%host_payload = .false.
      this%is_init = .true.
   end subroutine scratch_3d_buffer_init

   subroutine scratch_3d_buffer_destroy(this)
      class(scratch_3d_buffer_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%data)) deallocate (this%data)
      this%n1 = 0
      this%n2 = 0
      this%n3 = 0
      this%name = ""
      this%host_payload = .false.
   end subroutine scratch_3d_buffer_destroy

   subroutine scratch_3d_buffer_keep_host_payload(this)
      !! Declare the HOST payload meaningful before the device map (restart state): zero it on the
      !! host now, so a cold start maps zeros, and let a warm-restart read overwrite it before
      !! `enter_data` copies it in.  Call after `init`, before the restart read and the map.
      class(scratch_3d_buffer_t), intent(inout) :: this
      if (.not. allocated(this%data)) return
      this%data = 0.0_wp
      this%host_payload = .true.
   end subroutine scratch_3d_buffer_keep_host_payload

   subroutine scratch_3d_buffer_enter_data(this)
      !! Type-bound wrapper over the non-polymorphic impl (heap map base; see the public-decl
      !! comment above).
      class(scratch_3d_buffer_t), intent(inout) :: this
      select type (this)
      type is (scratch_3d_buffer_t)
         call scratch_3d_buffer_enter_data_impl(this)
      end select
   end subroutine scratch_3d_buffer_enter_data

   subroutine scratch_3d_buffer_enter_data_impl(this)
      !! Attach the scratch payload to the device: zeroed there (`create` + `device_fill`) by
      !! default, or the HOST payload (`copyin`) for a buffer that called `keep_host_payload`, i.e.
      !! zero on a cold start or whatever a warm-restart read restored before the map.  The zero is a
      !! contract: a consumer whose producer was SKIPPED this step must read zero on a cold start on
      !! every toolchain.  `type(...)` (not `class`) dummy on purpose:
      !! a by-reference non-polymorphic dummy aliases the heap object, so `copyin(this%data)`
      !! attaches against a heap base (no polymorphic stack box for AMD to reject).
      !!
      !! No-op when the payload was never allocated: slots may GATE a buffer's `init` on a runtime
      !! knob (see `ocean_pressure_force_t%scratch_gated`) and still call this unconditionally, and
      !! mapping an unallocated allocatable is not defined.
      type(scratch_3d_buffer_t), intent(inout) :: this
      if (.not. allocated(this%data)) return
      ! The device copy must start at ZERO: a producer may be SKIPPED for a step and leave its
      ! buffer to be read as "what the previous step produced" (MOM6's predictor does this with
      ! `diffu`; `split_scheme = "pred_corr"` skips the viscous recompute in stage 1), and on step 1
      ! there is no previous producer; a bare `create` on `-gpu=...,mem:separate` returns allocator
      ! leftovers.  Two ways to get it:
      !   * restart state (`keep_host_payload`: `hvisc_du_visc`/`hvisc_dv_visc` in
      !     `ocean_state_build_restart_registry`, restored on the host BEFORE the map): `copyin` of
      !     the host payload -- zero on a cold start, the restored value on a warm one;
      !   * every other buffer: `create` + a device-side zero fill (`rdb_lazy_fill`), so the host
      !     twin is never touched and costs no resident host memory.
      ! Both give the device the same values as the old `source = 0` + `copyin`.
      if (this%host_payload) then
         !$acc enter data copyin(this%data)
      else
         !$acc enter data create(this%data)
         call device_fill(this%data, 0.0_wp)
      end if
   end subroutine scratch_3d_buffer_enter_data_impl

   subroutine scratch_3d_buffer_exit_data(this)
      !! Type-bound wrapper — see scratch_3d_buffer_enter_data.
      class(scratch_3d_buffer_t), intent(inout) :: this
      select type (this)
      type is (scratch_3d_buffer_t)
         call scratch_3d_buffer_exit_data_impl(this)
      end select
   end subroutine scratch_3d_buffer_exit_data

   subroutine scratch_3d_buffer_exit_data_impl(this)
      !! Release the scratch payload from the device.  No `copyout`: scratch contents are per-step
      !! intermediates.  No-op when never allocated.
      type(scratch_3d_buffer_t), intent(inout) :: this
      if (.not. allocated(this%data)) return
      !$acc exit data delete(this%data)
   end subroutine scratch_3d_buffer_exit_data_impl

   pure function scratch_3d_buffer_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the 3D scratch buffer slot (0 when
      !! unallocated).
      class(scratch_3d_buffer_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%data)
   end function scratch_3d_buffer_bytes

end module rdb_scratch_3d
