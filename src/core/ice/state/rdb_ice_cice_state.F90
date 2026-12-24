!! State slot of the CICE-port sea ice (Icepack layout; roundabout-original).
module rdb_ice_cice_state
   !! `ice_cice_state_t` is the prognostic state of the CICE-port ice (`[ocean.ice] scheme = "cice"`), as
   !! named structure-of-arrays with HORIZONTAL indices first, on the ghost extents `(nx_total, ny_total)`:
   !! `aicen, vicen, vsnon` (nx,ny,ncat): area fraction, ice and snow volume per CELL area [1, m, m];
   !! `Tsfcn` (nx,ny,ncat) [degC]; `qicen, sicen` (nx,ny,ncat,nilyr): layer enthalpy [J/m3], salinity [ppt];
   !! `qsnon` (nx,ny,ncat,nslyr): snow enthalpy [J/m3]; `aice0` open water; `aice, vice, vsno` cell
   !! aggregates; `*_init` start-of-step copies (scratch); `hin_max(0:ncat)` category bounds [m];
   !! `ice_err` per-cell error word.
   !!
   !! Layer order is TOP-DOWN (`k = 1` under the surface), the documented exception to the ocean's
   !! bottom-up rule (see `rdb_ice_dims`). `sicen` is stored though BL99 never changes it.
   !!
   !! Initialised only under `scheme = "cice"`; composed into `ocean_sea_ice_t%cice`. `init` takes an
   !! `ice_extents_t`; nothing here uses the grid or the restart registry.
   !!
   !! Device (`mem:separate`): `enter_data` maps the COMPONENT arrays and the parameter bundle `p` once.
   !! Kernels reach `p` only through sub-object dummies (`st%p%c`), never `this%p%c%rhoi` in a
   !! `do concurrent`; the parent aggregate is never mapped.
   !!
   !! Aggregates are not restart state: after a warm start they hold `init` values, so the driver calls
   !! `ice_update_state(.true.)` after `enter_data`. Ghost aggregates are valid only with `include_ghosts`.
   !!
   !! Restart: `ice_cice_register_restart` adds the persistent arrays under v2 tags, all `optional`, so
   !! `ice_cice_restart_resume` decides v2 read / SIS2 convert / cold start / refuse, since a SIS2 file
   !! would otherwise silently cold-start.
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use rdb_constants, only: wp
   use rdb_ice_aggregate, only: ice_aggregate_state_impl
   use rdb_ice_dims, only: ice_extents_t
   use rdb_ice_itd_params, only: ice_itd_bounds, ITD_BOUNDS_OK
   use rdb_ice_params, only: ice_params_t
   use rdb_ice_seed, only: ice_seed_uniform_impl, ICE_SEED_OK, ICE_SEED_BAD_EXTENT
   implicit none
   private

   public :: ice_cice_state_t
   public :: ice_update_state, ice_state_seed_uniform
   public :: ICE_STATE_VERSION
   public :: ICE_STATE_INIT_OK, ICE_STATE_INIT_BAD_PARAMS, ICE_STATE_INIT_BAD_BOUNDS

   real(wp), parameter :: ICE_STATE_VERSION = 2.0_wp
      !! Value of the `ice_state_version` restart scalar (1 = SIS2 state).

   integer, parameter :: ICE_STATE_INIT_OK = 0
      !! `init` allocated the slot.
   integer, parameter :: ICE_STATE_INIT_BAD_PARAMS = 1
      !! `p%bad` is set (unknown constants set or a structure outside the bounds).
   integer, parameter :: ICE_STATE_INIT_BAD_BOUNDS = 2
      !! The category bounds for `p%itd` could not be built (`ITD_BOUNDS_*`).

   type :: ice_cice_state_t
      !! The CICE-port ice state slot (see the module docstring).
      logical :: is_init = .false.
         !! True between `init` and `destroy`.
      logical :: mapped = .false.
         !! True between `enter_data` and `exit_data` (the arrays are on the device).
      integer :: nx = 0
         !! Total extent in x including ghosts (`nx_total`).
      integer :: ny = 0
         !! Total extent in y including ghosts (`ny_total`).
      integer :: nghost = 0
         !! Ghost width; the owned cells are `nghost+1 : nghost+nx_phys` (and y).
      integer :: nx_phys = 0
         !! Owned cells in x.
      integer :: ny_phys = 0
         !! Owned cells in y.
      integer :: i_offset_global = 0
         !! Global index offset of this tile in x (for `ice_err_reduce`).
      integer :: j_offset_global = 0
         !! Global index offset in y.
      integer :: nx_global = 0
         !! Global physical extent in x (for `ice_err_reduce`).
      integer :: ncat = 0
         !! Thickness categories.
      integer :: nilyr = 0
         !! Ice layers per category.
      integer :: nslyr = 0
         !! Snow layers per category.
      type(ice_params_t) :: p
         !! Parameter bundle the kernels read; mapped once by `enter_data`.
      real(wp) :: state_version = ICE_STATE_VERSION
         !! Host scalar written to the restart file as `ice_state_version`.
      real(wp) :: ncat_tag = 0.0_wp
         !! Host scalar `ice_ncat` (set by `init`), compared on read.
      real(wp) :: nilyr_tag = 0.0_wp
         !! Host scalar `ice_nilyr` (set by `init`), compared on read.
      real(wp) :: nslyr_tag = 0.0_wp
         !! Host scalar `ice_nslyr` (set by `init`), compared on read.

      real(wp), allocatable :: aicen(:, :, :)
         !! Category area fraction (nx,ny,ncat); no category 0.  Restart.
      real(wp), allocatable :: vicen(:, :, :)
         !! Ice volume per cell area [m] (nx,ny,ncat).  Restart.
      real(wp), allocatable :: vsnon(:, :, :)
         !! Snow volume per cell area [m] (nx,ny,ncat).  Restart.
      real(wp), allocatable :: Tsfcn(:, :, :)
         !! Surface temperature [degC] (nx,ny,ncat).  Restart.
      real(wp), allocatable :: qicen(:, :, :, :)
         !! Ice layer enthalpy [J/m3 of ice] (nx,ny,ncat,nilyr), `k = 1` TOP.  Restart.
      real(wp), allocatable :: sicen(:, :, :, :)
         !! Ice layer salinity [ppt] (nx,ny,ncat,nilyr), `k = 1` TOP.  Restart.
      real(wp), allocatable :: qsnon(:, :, :, :)
         !! Snow layer enthalpy [J/m3 of snow] (nx,ny,ncat,nslyr).  Restart.
      real(wp), allocatable :: aice0(:, :)
         !! Open-water fraction (nx,ny); rebuilt by `ice_update_state`.
      real(wp), allocatable :: aice(:, :)
         !! Total ice area fraction (nx,ny).
      real(wp), allocatable :: vice(:, :)
         !! Total ice volume per cell area [m] (nx,ny).
      real(wp), allocatable :: vsno(:, :)
         !! Total snow volume per cell area [m] (nx,ny).
      real(wp), allocatable :: aice_init(:, :)
         !! Start-of-step `aice` (nx,ny); scratch.
      real(wp), allocatable :: aicen_init(:, :, :)
         !! Start-of-step `aicen` (nx,ny,ncat); scratch.
      real(wp), allocatable :: vicen_init(:, :, :)
         !! Start-of-step `vicen` (nx,ny,ncat); scratch.
      real(wp), allocatable :: vsnon_init(:, :, :)
         !! Start-of-step `vsnon` (nx,ny,ncat); scratch.
      real(wp), allocatable :: Tsfcn_init(:, :, :)
         !! Start-of-step `Tsfcn` (nx,ny,ncat); scratch.
      real(wp), allocatable :: hin_max(:)
         !! Category bounds [m], `0:ncat`.
      integer(int32), allocatable :: ice_err(:, :)
         !! Per-cell error word (nx,ny), bits of `rdb_ice_errors`.
   contains
      procedure, non_overridable :: init => cice_state_init
      procedure, non_overridable :: destroy => cice_state_destroy
      procedure, non_overridable :: enter_data => cice_state_enter_data
      procedure, non_overridable :: exit_data => cice_state_exit_data
      procedure, non_overridable :: bytes => cice_state_bytes
   end type ice_cice_state_t

contains

   subroutine cice_state_init(this, ext, p, ierr)
      !! Allocate and zero the slot for the extents `ext` and the parameter bundle `p`
      !! (its `ncat`, `nilyr`, `nslyr`, category-bound knobs).  State arrays
      !! are zero, `aice0 = 1` (open water everywhere) and `hin_max` is built
      !! from `p%itd`; a zero state is NOT a thermodynamically valid ice state
      !! (zero enthalpy is warmer than any ice) -- seed it with
      !! `ice_state_seed_uniform` or read a restart before stepping.  `ierr` is
      !! `ICE_STATE_INIT_*`; on a non-zero value nothing is allocated.
      class(ice_cice_state_t), intent(inout) :: this
      type(ice_extents_t), intent(in) :: ext
      type(ice_params_t), intent(in) :: p
      integer, intent(out) :: ierr

      integer :: nx, ny, nc, nl, ns, status
      real(wp), allocatable :: hb(:)

      ierr = ICE_STATE_INIT_OK
      if (p%bad) then
         ierr = ICE_STATE_INIT_BAD_PARAMS
         return
      end if
      allocate (hb(0:p%ncat))
      call ice_itd_bounds(p, hb, status)
      if (status /= ITD_BOUNDS_OK) then
         ierr = ICE_STATE_INIT_BAD_BOUNDS
         return
      end if
      if (this%is_init) call this%destroy()

      nx = ext%nx
      ny = ext%ny
      nc = p%ncat
      nl = p%nilyr
      ns = p%nslyr
      this%nx = nx
      this%ny = ny
      this%nghost = ext%nghost
      this%nx_phys = ext%nx_phys
      this%ny_phys = ext%ny_phys
      this%i_offset_global = ext%i_offset_global
      this%j_offset_global = ext%j_offset_global
      this%nx_global = ext%nx_global
      this%ncat = nc
      this%nilyr = nl
      this%nslyr = ns
      this%p = p
      this%state_version = ICE_STATE_VERSION

      allocate (this%aicen(nx, ny, nc), this%vicen(nx, ny, nc), this%vsnon(nx, ny, nc), source=0.0_wp)
      allocate (this%Tsfcn(nx, ny, nc), source=0.0_wp)
      allocate (this%qicen(nx, ny, nc, nl), this%sicen(nx, ny, nc, nl), source=0.0_wp)
      allocate (this%qsnon(nx, ny, nc, ns), source=0.0_wp)
      allocate (this%aice0(nx, ny), source=1.0_wp)
      allocate (this%aice(nx, ny), this%vice(nx, ny), this%vsno(nx, ny), source=0.0_wp)
      allocate (this%aice_init(nx, ny), source=0.0_wp)
      allocate (this%aicen_init(nx, ny, nc), this%vicen_init(nx, ny, nc), &
                this%vsnon_init(nx, ny, nc), this%Tsfcn_init(nx, ny, nc), source=0.0_wp)
      allocate (this%hin_max(0:nc), source=0.0_wp)
      this%hin_max(0:nc) = hb(0:nc)
      allocate (this%ice_err(nx, ny), source=0_int32)
      this%ncat_tag = real(nc, wp)
      this%nilyr_tag = real(nl, wp)
      this%nslyr_tag = real(ns, wp)
      this%state_version = ICE_STATE_VERSION
      this%is_init = .true.
      this%mapped = .false.
   end subroutine cice_state_init

   subroutine cice_state_destroy(this)
      !! Reverse of `init` (unmap first).  Clears `is_init` before releasing.
      class(ice_cice_state_t), intent(inout) :: this

      if (this%mapped) call this%exit_data()
      this%is_init = .false.
      if (allocated(this%aicen)) deallocate (this%aicen)
      if (allocated(this%vicen)) deallocate (this%vicen)
      if (allocated(this%vsnon)) deallocate (this%vsnon)
      if (allocated(this%Tsfcn)) deallocate (this%Tsfcn)
      if (allocated(this%qicen)) deallocate (this%qicen)
      if (allocated(this%sicen)) deallocate (this%sicen)
      if (allocated(this%qsnon)) deallocate (this%qsnon)
      if (allocated(this%aice0)) deallocate (this%aice0)
      if (allocated(this%aice)) deallocate (this%aice)
      if (allocated(this%vice)) deallocate (this%vice)
      if (allocated(this%vsno)) deallocate (this%vsno)
      if (allocated(this%aice_init)) deallocate (this%aice_init)
      if (allocated(this%aicen_init)) deallocate (this%aicen_init)
      if (allocated(this%vicen_init)) deallocate (this%vicen_init)
      if (allocated(this%vsnon_init)) deallocate (this%vsnon_init)
      if (allocated(this%Tsfcn_init)) deallocate (this%Tsfcn_init)
      if (allocated(this%hin_max)) deallocate (this%hin_max)
      if (allocated(this%ice_err)) deallocate (this%ice_err)
      this%nx = 0
      this%ny = 0
      this%ncat = 0
      this%nilyr = 0
      this%nslyr = 0
   end subroutine cice_state_destroy

   subroutine cice_state_enter_data(this)
      !! Map the slot to the device (poly TBP delegating to a `type(...)` impl).
      class(ice_cice_state_t), intent(inout) :: this
      select type (this)
      type is (ice_cice_state_t)
         call cice_state_enter_data_impl(this)
      end select
   end subroutine cice_state_enter_data

   subroutine cice_state_enter_data_impl(this)
      !! `copyin` the persistent state, the aggregates, `hin_max`, `ice_err` and
      !! the parameter bundle; `copyin` the start-of-step copies too (host zeros, so
      !! a reader before the first `ice_save_init` sees zeros).  COMPONENT
      !! arrays only.  Restart reads and seeding land on the host first.
      type(ice_cice_state_t), intent(inout) :: this
      if (.not. this%is_init .or. this%mapped) return
      ! [acc->omp] map the parent first: libomptarget refuses to extend
      ! a partially mapped struct (see map_parent_first in acc_to_omp.py).
#ifndef __INTEL_LLVM_COMPILER
      !$omp target enter data map(to: this)
#endif
      !$omp target enter data map(to: this%p)
      !$omp target enter data map(to: this%aicen, this%vicen, this%vsnon, this%Tsfcn)
      !$omp target enter data map(to: this%qicen, this%sicen, this%qsnon)
      !$omp target enter data map(to: this%aice0, this%aice, this%vice, this%vsno)
      !$omp target enter data map(to: this%hin_max, this%ice_err)
      !$omp target enter data map(to: this%aice_init, this%aicen_init, this%vicen_init)
      !$omp target enter data map(to: this%vsnon_init, this%Tsfcn_init)
      this%mapped = .true.
   end subroutine cice_state_enter_data_impl

   subroutine cice_state_exit_data(this)
      !! Unmap the slot (poly TBP delegating to a `type(...)` impl).
      class(ice_cice_state_t), intent(inout) :: this
      select type (this)
      type is (ice_cice_state_t)
         call cice_state_exit_data_impl(this)
      end select
   end subroutine cice_state_exit_data

   subroutine cice_state_exit_data_impl(this)
      !! `copyout` the persistent state and the aggregates (post-run host
      !! inspection and the restart write read the host copy); `delete` the rest.
      type(ice_cice_state_t), intent(inout) :: this
      if (.not. this%is_init .or. .not. this%mapped) return
      !$omp target exit data map(always, from: this%aicen, this%vicen, this%vsnon, this%Tsfcn)
      !$omp target exit data map(always, from: this%qicen, this%sicen, this%qsnon)
      !$omp target exit data map(always, from: this%aice0, this%aice, this%vice, this%vsno)
      !$omp target exit data map(delete: this%hin_max, this%ice_err)
      !$omp target exit data map(delete: this%aice_init, this%aicen_init, this%vicen_init)
      !$omp target exit data map(delete: this%vsnon_init, this%Tsfcn_init)
      !$omp target exit data map(delete: this%p)
      this%mapped = .false.
#ifndef __INTEL_LLVM_COMPILER
      !$omp target exit data map(release: this)
#endif
   end subroutine cice_state_exit_data_impl

   pure function cice_state_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the slot (one term per array).  Counts with
      !! `storage_size`: this module lives in `rdb_ice_core_objs`, which cannot use `arr_bytes`.
      class(ice_cice_state_t), intent(in) :: this
      integer(int64) :: nbytes

      nbytes = 0_int64
      if (.not. this%is_init) return
      nbytes = rb(size(this%aicen, kind=int64), storage_size(this%aicen)) &
               + rb(size(this%vicen, kind=int64), storage_size(this%vicen)) &
               + rb(size(this%vsnon, kind=int64), storage_size(this%vsnon)) &
               + rb(size(this%Tsfcn, kind=int64), storage_size(this%Tsfcn)) &
               + rb(size(this%qicen, kind=int64), storage_size(this%qicen)) &
               + rb(size(this%sicen, kind=int64), storage_size(this%sicen)) &
               + rb(size(this%qsnon, kind=int64), storage_size(this%qsnon)) &
               + rb(size(this%aice0, kind=int64), storage_size(this%aice0)) &
               + rb(size(this%aice, kind=int64), storage_size(this%aice)) &
               + rb(size(this%vice, kind=int64), storage_size(this%vice)) &
               + rb(size(this%vsno, kind=int64), storage_size(this%vsno)) &
               + rb(size(this%aice_init, kind=int64), storage_size(this%aice_init)) &
               + rb(size(this%aicen_init, kind=int64), storage_size(this%aicen_init)) &
               + rb(size(this%vicen_init, kind=int64), storage_size(this%vicen_init)) &
               + rb(size(this%vsnon_init, kind=int64), storage_size(this%vsnon_init)) &
               + rb(size(this%Tsfcn_init, kind=int64), storage_size(this%Tsfcn_init)) &
               + rb(size(this%hin_max, kind=int64), storage_size(this%hin_max)) &
               + rb(size(this%ice_err, kind=int64), storage_size(this%ice_err))
   end function cice_state_bytes

   pure function rb(n, bits) result(b)
      !! Bytes of `n` elements of `bits` bits each.
      integer(int64), intent(in) :: n
      integer, intent(in) :: bits
      integer(int64) :: b
      b = n*int(bits, int64)/8_int64
   end function rb

   subroutine ice_update_state(this, include_ghosts)
      !! Rebuild `aice, vice, vsno, aice0` from the category state: ONE
      !! `do concurrent` sweep (`ice_aggregate_state_impl`, in place over the SoA
      !! arrays).  Over the OWNED cells, or the whole ghosted array when
      !! `include_ghosts` (then a ghost holds the aggregate of its own ghost
      !! state).  Thin host shim: unpacks the component arrays into the
      !! explicit-shape kernel.  On an offload build the slot must be mapped.
      type(ice_cice_state_t), intent(inout) :: this
      logical, intent(in) :: include_ghosts
      integer :: is, ie, js, je

      if (.not. this%is_init) return
      if (include_ghosts) then
         is = 1
         ie = this%nx
         js = 1
         je = this%ny
      else
         is = this%nghost + 1
         ie = this%nghost + this%nx_phys
         js = this%nghost + 1
         je = this%nghost + this%ny_phys
      end if
      call ice_aggregate_state_impl(this%nx, this%ny, this%ncat, is, ie, js, je, &
                                    this%aicen, this%vicen, this%vsnon, &
                                    this%aice, this%vice, this%vsno, this%aice0, this%ice_err)
   end subroutine ice_update_state

   subroutine ice_state_seed_uniform(this, aice_in, hi, hs, Tsfc, Tf, ierr)
      !! Seed every cell (ghosts included) with one uniform slab: concentration `aice_in`, mean ice
      !! thickness `hi` [m], snow depth `hs` [m], surface temperature `Tsfc` [degC], freezing point `Tf`
      !! [degC]. The slab goes into the category whose bounds contain `hi`. `ierr` is `ICE_SEED_*`.
      !!
      !! Host code by design (runs once at setup). Before `enter_data` the copyin carries the values up;
      !! on a mapped slot the host write is followed by `!$acc update device` of the component arrays.
      !! The aggregates are set on the host from the closed forms. Not `pure`.
      type(ice_cice_state_t), intent(inout) :: this
      real(wp), intent(in) :: aice_in, hi, hs, Tsfc, Tf
      integer, intent(out) :: ierr

      ierr = ICE_SEED_OK
      if (.not. this%is_init) then
         ierr = ICE_SEED_BAD_EXTENT   ! no slot
         return
      end if
      call ice_seed_uniform_impl(this%nx, this%ny, this%ncat, this%nilyr, this%nslyr, this%p, &
                                 this%hin_max, aice_in, hi, hs, Tsfc, Tf, &
                                 this%aicen, this%vicen, this%vsnon, this%Tsfcn, &
                                 this%qicen, this%sicen, this%qsnon, ierr)
      if (ierr /= ICE_SEED_OK) return
      this%aice = aice_in
      this%vice = aice_in*hi
      this%vsno = aice_in*hs
      this%aice0 = max(1.0_wp - aice_in, 0.0_wp)
      this%ice_err = 0_int32
      if (this%mapped) then
         !$omp target update to(this%aicen, this%vicen, this%vsnon, this%Tsfcn)
         !$omp target update to(this%qicen, this%sicen, this%qsnon)
         !$omp target update to(this%aice0, this%aice, this%vice, this%vsno, this%ice_err)
      end if
   end subroutine ice_state_seed_uniform

end module rdb_ice_cice_state
