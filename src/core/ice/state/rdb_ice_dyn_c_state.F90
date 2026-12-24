module rdb_ice_dyn_c_state
   !! State slot of the C-grid EVP dynamics (`[ocean.ice_dyn] dyn_scheme = "cice_c"`, CICE6 port) under the
   !! SIS2-derived ice state. Under the default `"sis2_c"` it is never initialised, so the default is
   !! bit-identical. Under `"cice_c"` it holds, allocated and mapped once (component arrays only):
   !!   * the solver work type `w` (`ice_evp_c_work_t`: T stresses, corner stress, masks, scratch);
   !!   * the coupling inputs at E and N (`fcorE`, `strairxE`, `uocnE`, `vocnE`, ...), rebuilt each step;
   !!   * `strocnT_x/y`, ice-ocean stress per ICE area at T (restart state). OWNED cells only: the ghost
   !!     ring is not refreshed and `wE`/`wN` are exchanged fold-blind, right only for the west/south
   !!     reads of `dync_strocnt_impl`;
   !!   * `ice_err`, the per-cell error words of the step;
   !!   * `emask_r/nmask_r`, real mirrors of the face ice masks (restart state: they set the start
   !!     velocity of a newly covered face).
   !!
   !! `ice_cgrid_metrics_t` lives in `ocean_state_t%ice_cgrid`; ice velocity is `u_ice`/`v_ice`.
   !!
   !! Restart: registered `optional` under `"cice_c"` only (`stresspT`, `stressmT`, `stress12U`, the mask
   !! mirrors, `strocnT_x/y`). `ice_dyn_scheme_id` is registered too, so a checkpoint from another core
   !! is REFUSED on read.
   !!
   !! Implicit drag (`implicit_ocean_drag` latched): `lam_u/uref_u/lam_v/uref_v` carry `lambda =
   !! a*Cw*cos(w)*|u_ocn - u_ice|` [m/s] and the ocean velocity the ice saw, on the ocean faces. Restart
   !! state (optional): a file without them resumes with `lambda = 0`. Allocated ONLY when latched, so
   !! allocation status separates "absent" from "zero".
   !!
   !! An open ocean boundary is land for the ice unless `[ocean.ice_obc]` opens it. Ice strength is Hibler
   !! (1979) on the aggregates (`kstrength = 0`), since this state has no category arrays for Rothrock.
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use rdb_constants, only: wp
   use rdb_ice_evp_c_prep, only: ice_evp_c_work_t
   use rdb_ice_params, only: ice_params_t
   use rdb_mem_report, only: arr_bytes
   implicit none
   private

   public :: ice_dyn_c_t

   type :: ice_dyn_c_t
      !! The slot.  `enable` is latched from the configuration BEFORE `init`.
      logical :: enable = .false.
         !! `dyn_scheme = "cice_c"` (and `ice%dynamics`).
      logical :: implicit_ocean_drag = .false.
         !! `[ocean.ice_dyn] implicit_ocean_drag` AND `enable`; latched before `init`.
      logical :: is_init = .false.
         !! True between `init` and `destroy`.
      integer :: nx = 0
      integer :: ny = 0
      real(wp) :: scheme_id = 1.0_wp
         !! Dynamics-scheme id carried in the checkpoint (`ice_dyn_scheme_id`):
         !! 1 = `"cice_c"`.  A file without the tag is the existing scheme (0).
      type(ice_params_t) :: p
         !! Parameter bundle (`ice_params_from_config`), mapped once.
      type(ice_evp_c_work_t) :: w
      real(wp), allocatable :: ssh(:, :)
         !! Sea-surface height `sum_k h_layer - b` at T [m], rebuilt every step.
      real(wp), allocatable :: fcorE(:, :), fcorN(:, :)
         !! Coriolis parameter at E and N [1/s].
      real(wp), allocatable :: strairxE(:, :), strairyN(:, :)
         !! Wind stress on the ice at E (x) and N (y): the ice-area-weighted
         !! snapshot of the wind stress felt by the ocean [N/m2].
      real(wp), allocatable :: ss_tltxE(:, :), ss_tltyN(:, :)
         !! Sea-surface slope along E (x) and N (y) [1].
      real(wp), allocatable :: uocnE(:, :), vocnE(:, :), uocnN(:, :), vocnN(:, :)
         !! Ocean surface velocity components at E and at N [m/s].
      real(wp), allocatable :: wE(:, :), wN(:, :)
         !! Face stress per ICE area, `strocnxE/aiE` and `strocnyN/aiN` (0 where
         !! the face concentration is below `puny`) [N/m2]; scratch of `strocnT`.
      real(wp), allocatable :: strocnT_x(:, :), strocnT_y(:, :)
         !! Ice-ocean stress on the ice per ICE area at T [N/m2] (restart state).
      real(wp), allocatable :: emask_r(:, :), nmask_r(:, :)
         !! 0/1 mirror of `w%iceEmask`, `w%iceNmask` (restart state).
      real(wp), allocatable :: lam_u(:, :), uref_u(:, :)
         !! Implicit ice-ocean drag on the u-faces, shape (nx+1, ny): rate `lambda` [m/s]
         !! (0 on a dry face) and the reference ocean velocity [m/s].  Allocated iff
         !! `implicit_ocean_drag`; restart state.
      real(wp), allocatable :: lam_v(:, :), uref_v(:, :)
         !! The same on the v-faces, shape (nx, ny+1).
      integer(int32), allocatable :: ice_err(:, :)
         !! Per-cell error words of the step.
   contains
      procedure :: init => dyn_c_init
      procedure :: destroy => dyn_c_destroy
      procedure :: enter_data => dyn_c_enter_data
      procedure :: exit_data => dyn_c_exit_data
      procedure :: bytes => dyn_c_bytes
   end type ice_dyn_c_t

contains

   subroutine dyn_c_init(this, nx, ny)
      !! Allocate and zero every array (host).  `this%p` must be set by the
      !! caller (`ice_params_from_config`); `kstrength = 0` is enforced
      !! at configure (Hibler strength, see the module note).
      class(ice_dyn_c_t), intent(inout) :: this
      integer, intent(in) :: nx, ny

      if (this%is_init) error stop "ice_dyn_c_t%init: already initialised"
      this%nx = nx
      this%ny = ny
      call this%w%init(nx, ny)
      allocate (this%ssh(nx, ny), source=0.0_wp)
      allocate (this%fcorE(nx, ny), this%fcorN(nx, ny), source=0.0_wp)
      allocate (this%strairxE(nx, ny), this%strairyN(nx, ny), source=0.0_wp)
      allocate (this%ss_tltxE(nx, ny), this%ss_tltyN(nx, ny), source=0.0_wp)
      allocate (this%uocnE(nx, ny), this%vocnE(nx, ny), source=0.0_wp)
      allocate (this%uocnN(nx, ny), this%vocnN(nx, ny), source=0.0_wp)
      allocate (this%wE(nx, ny), this%wN(nx, ny), source=0.0_wp)
      allocate (this%strocnT_x(nx, ny), this%strocnT_y(nx, ny), source=0.0_wp)
      allocate (this%emask_r(nx, ny), this%nmask_r(nx, ny), source=0.0_wp)
      allocate (this%ice_err(nx, ny), source=0_int32)
      if (this%implicit_ocean_drag) then
         allocate (this%lam_u(nx + 1, ny), this%uref_u(nx + 1, ny), source=0.0_wp)
         allocate (this%lam_v(nx, ny + 1), this%uref_v(nx, ny + 1), source=0.0_wp)
      end if
      this%is_init = .true.
   end subroutine dyn_c_init

   subroutine dyn_c_destroy(this)
      class(ice_dyn_c_t), intent(inout) :: this

      if (.not. this%is_init) return
      call this%w%destroy()
      deallocate (this%ssh, this%fcorE, this%fcorN, this%strairxE, this%strairyN)
      deallocate (this%ss_tltxE, this%ss_tltyN, this%uocnE, this%vocnE, this%uocnN, this%vocnN)
      deallocate (this%wE, this%wN, this%strocnT_x, this%strocnT_y, this%emask_r, this%nmask_r)
      deallocate (this%ice_err)
      if (allocated(this%lam_u)) deallocate (this%lam_u, this%uref_u, this%lam_v, this%uref_v)
      this%is_init = .false.
   end subroutine dyn_c_destroy

   pure function dyn_c_bytes(this) result(nb)
      !! Counted allocatable footprint (0 when the slot is not initialised).
      class(ice_dyn_c_t), intent(in) :: this
      integer(int64) :: nb

      nb = 0_int64
      if (.not. this%is_init) return
      nb = this%w%bytes() &
           + arr_bytes(this%ssh) &
           + arr_bytes(this%fcorE) + arr_bytes(this%fcorN) &
           + arr_bytes(this%strairxE) + arr_bytes(this%strairyN) &
           + arr_bytes(this%ss_tltxE) + arr_bytes(this%ss_tltyN) &
           + arr_bytes(this%uocnE) + arr_bytes(this%vocnE) &
           + arr_bytes(this%uocnN) + arr_bytes(this%vocnN) &
           + arr_bytes(this%wE) + arr_bytes(this%wN) &
           + arr_bytes(this%strocnT_x) + arr_bytes(this%strocnT_y) &
           + arr_bytes(this%emask_r) + arr_bytes(this%nmask_r) &
           + arr_bytes(this%lam_u) + arr_bytes(this%uref_u) &
           + arr_bytes(this%lam_v) + arr_bytes(this%uref_v) &
           + int(size(this%ice_err), int64)*int(storage_size(this%ice_err)/8, int64)
   end function dyn_c_bytes

   subroutine dyn_c_enter_data(this)
      !! Map every array once.  The logical face masks of `w` are rebuilt from
      !! their restart mirrors on the host first (cold start: all false).
      !! Delegates to a non-polymorphic impl so the map parent is the object
      !! itself, not the `class` descriptor box (ifx keeps that stack box
      !! mapped, and a later object there fails with "explicit extension").
      class(ice_dyn_c_t), intent(inout) :: this
      select type (this)
      type is (ice_dyn_c_t)
         call dyn_c_enter_data_impl(this)
      class default
         error stop "dyn_c_enter_data: unmapped dynamic type"
      end select
   end subroutine dyn_c_enter_data

   subroutine dyn_c_enter_data_impl(this)
      !! Non-polymorphic body of `dyn_c_enter_data`.
      type(ice_dyn_c_t), intent(inout) :: this
      if (.not. this%is_init) return
      ! [acc->omp] map the parent first: libomptarget refuses to extend
      ! a partially mapped struct (see map_parent_first in acc_to_omp.py).
#ifndef __INTEL_LLVM_COMPILER
      !$omp target enter data map(to: this)
#endif
      this%w%iceEmask = this%emask_r > 0.5_wp
      this%w%iceNmask = this%nmask_r > 0.5_wp
      call this%w%enter_data()
      !$omp target enter data map(to: this%p)
      !$omp target enter data map(to: this%ssh, this%fcorE, this%fcorN, this%strairxE, this%strairyN)
      !$omp target enter data map(to: this%ss_tltxE, this%ss_tltyN, this%uocnE, this%vocnE, this%uocnN, this%vocnN)
      !$omp target enter data map(to: this%wE, this%wN, this%strocnT_x, this%strocnT_y, this%emask_r, this%nmask_r)
      !$omp target enter data map(to: this%ice_err)
      if (allocated(this%lam_u)) then
         !$omp target enter data map(to: this%lam_u, this%uref_u, this%lam_v, this%uref_v)
      end if
   end subroutine dyn_c_enter_data_impl

   subroutine dyn_c_exit_data(this)
      !! Unmap.  The restart state is copied out; scratch is deleted.
      !! Delegates to a non-polymorphic impl so the map parent is the object
      !! itself, not the `class` descriptor box (ifx keeps that stack box
      !! mapped, and a later object there fails with "explicit extension").
      class(ice_dyn_c_t), intent(inout) :: this
      select type (this)
      type is (ice_dyn_c_t)
         call dyn_c_exit_data_impl(this)
      class default
         error stop "dyn_c_exit_data: unmapped dynamic type"
      end select
   end subroutine dyn_c_exit_data

   subroutine dyn_c_exit_data_impl(this)
      !! Non-polymorphic body of `dyn_c_exit_data`.
      type(ice_dyn_c_t), intent(inout) :: this
      if (.not. this%is_init) return
      !$omp target exit data map(delete: this%ssh, this%fcorE, this%fcorN, this%strairxE, this%strairyN)
      !$omp target exit data map(delete: this%ss_tltxE, this%ss_tltyN, this%uocnE, this%vocnE, this%uocnN, this%vocnN)
      !$omp target exit data map(delete: this%wE, this%wN, this%ice_err)
      !$omp target exit data map(always, from: this%strocnT_x, this%strocnT_y, this%emask_r, this%nmask_r)
      !$omp target exit data map(delete: this%p)
      if (allocated(this%lam_u)) then
         !$omp target exit data map(always, from: this%lam_u, this%uref_u, this%lam_v, this%uref_v)
      end if
      !$omp target update from(this%w%stresspT, this%w%stressmT, this%w%stress12U)
      call this%w%exit_data()
#ifndef __INTEL_LLVM_COMPILER
      !$omp target exit data map(release: this)
#endif
   end subroutine dyn_c_exit_data_impl

end module rdb_ice_dyn_c_state
