!! Inputs and scratch of the CICE-port ice step, owned once (roundabout-original).
module rdb_ice_step_work
   !! `ice_step_work_t` holds the inputs the stage hooks fill (atmosphere, ocean) and the scratch of the
   !! stages the sequencer (`rdb_ice_step_cice`, ocean layer) calls itself: therm1 outputs, the cleanup
   !! tracer scratch, the ridging rates.  It lives in `rdb_ice_core_objs` so the ice-core host layers
   !! can take it as an argument; `init` reads only the extents and the salinity profile of an
   !! `ice_cice_state_t`.  `(nx, ny)` unless noted, ghosted extent.
   !!
   !! **Device lifecycle** (`mem:separate`): `enter_data` `copyin`s every COMPONENT array (never the
   !! aggregate type); `exit_data` deletes them.  The hooks write the input rows on the device.
   !!
   !! **Restart.**  `tau_x`, `tau_y` are persistent (the ice-ocean stress of the last dynamics step);
   !! `ice_work_register_restart` (module `rdb_ice_restart_register`, ocean layer) registers them as
   !! `ice_strocnTx`, `ice_strocnTy`.
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use rdb_constants, only: wp
   use rdb_ice_cice_state, only: ice_cice_state_t
   use rdb_ice_params, only: ice_salinity_profile
   implicit none
   private

   public :: ice_step_work_t
   public :: ICE_STEP_INIT_OK, ICE_STEP_INIT_BAD

   integer, parameter :: ICE_STEP_INIT_OK = 0
      !! `init` allocated the slot.
   integer, parameter :: ICE_STEP_INIT_BAD = 1
      !! `init` was given an uninitialised `cice`.

   type :: ice_step_work_t
      !! Inputs and scratch of the stages the sequencer calls itself, owned once
      !! (`init`), device-mapped once (`enter_data`).  `(nx, ny)` unless noted;
      !! ghosted extent.  The hooks fill the input rows; the stages read them.
      logical :: is_init = .false.
      logical :: mapped = .false.
      integer :: nx = 0
      integer :: ny = 0
      integer :: ncat = 0
      integer :: nilyr = 0
      integer :: nslyr = 0
      logical :: wet_set = .false.
         !! `set_wet` was called.
      real(wp) :: zlvl = 10.0_wp
         !! Height of the wind/temperature/humidity forcing [m] (set by `atm_prepare`).
      real(wp) :: zlvs = 10.0_wp
         !! Height of the snow-flux reference [m].
      ! ---- inputs ----
      real(wp), allocatable :: sw_down(:, :)
         !! Broadband downward shortwave [W m-2] (atmosphere).
      real(wp), allocatable :: uatm(:, :), vatm(:, :), wind(:, :)
         !! Wind components and speed [m s-1] (atmosphere).
      real(wp), allocatable :: potT(:, :), Qa(:, :), rhoa(:, :)
         !! Potential temperature [K], specific humidity [kg/kg], density [kg m-3].
      real(wp), allocatable :: flw(:, :)
         !! Downward longwave [W m-2].
      real(wp), allocatable :: fsnow(:, :), frain(:, :)
         !! Snowfall and rainfall [kg m-2 s-1] per cell area.
      real(wp), allocatable :: uvel(:, :), vvel(:, :)
         !! T-averaged ice velocity of the last step [m s-1] (`highfreq`).
      real(wp), allocatable :: Tf(:, :), sst(:, :)
         !! Ice-side freezing point and sea-surface temperature [degC] (ocean).
      real(wp), allocatable :: frzmlt(:, :), bank(:, :)
         !! Signed freezing/melt potential [W m-2] and the frazil bank [J m-2] (ocean).
      real(wp), allocatable :: bank_ocean(:, :)
         !! The ocean-side frazil bank [J m-2]: read by `ocean_import`, written back by `ocean_handoff`.
      real(wp), allocatable :: tau_x(:, :), tau_y(:, :)
         !! PERSISTENT: last step's ice-ocean stress per ICE area at T [N m-2]; written by `dynamics`,
         !! restart-registered by `ice_work_register_restart`, never zeroed by the sequencer.
      logical, allocatable :: wet(:, :)
         !! Ocean (wet) cells; set by `set_wet` (the setup's land mask), never defaulted.
      real(wp), allocatable :: salinz(:)
         !! Salinity profile of new ice `(nilyr)` (filled by `init` from the BL99 profile).
      ! ---- outputs and scratch ----
      real(wp), allocatable :: strair_x_T(:, :), strair_y_T(:, :)
         !! Wind stress on the ice, merged over the categories (therm1).
      real(wp), allocatable :: strairxn(:, :, :), strairyn(:, :, :)
         !! Per-category wind stress `(nx, ny, ncat)`.
      real(wp), allocatable :: fbot(:, :), rside(:, :), wlat(:, :)
         !! Basal heat flux, lateral-melt fraction (therm1 -> therm2) and its rate.
      integer(int32), allocatable :: ierr_n(:, :, :)
         !! Per-category error words of therm1 `(nx, ny, ncat)`.
      real(wp), allocatable :: Tsfc_c(:, :), qice_c(:, :, :), sice_c(:, :, :), qsno_c(:, :, :)
         !! Cell-mean tracer scratch of the cleanup (therm2, ridging).
      real(wp), allocatable :: rdg_conv(:, :), rdg_shear(:, :)
         !! Ridging convergence and shear rates [1/s] of this step's dynamics.
      integer(int32), allocatable :: niter(:, :)
         !! Ridging pass counts (ridging).
   contains
      procedure, non_overridable :: init => work_init
      procedure, non_overridable :: destroy => work_destroy
      procedure, non_overridable :: enter_data => work_enter_data
      procedure, non_overridable :: exit_data => work_exit_data
      procedure, non_overridable :: bytes => step_work_bytes
      procedure, non_overridable :: set_wet => work_set_wet
   end type ice_step_work_t

contains

   subroutine work_init(this, cice, ierr)
      !! Allocate the slot for the extents and the salinity profile of `cice`
      !! (host-zeroed; `wet` is NOT set: call `set_wet`).
      class(ice_step_work_t), intent(inout) :: this
      type(ice_cice_state_t), intent(in) :: cice
      integer, intent(out) :: ierr
      integer :: nx, ny, nc, nl, ns
      real(wp), allocatable :: sp(:)

      ierr = ICE_STEP_INIT_OK
      if (.not. cice%is_init) then
         ierr = ICE_STEP_INIT_BAD
         return
      end if
      if (this%is_init) call this%destroy()
      nx = cice%nx
      ny = cice%ny
      nc = cice%ncat
      nl = cice%nilyr
      ns = cice%nslyr
      this%nx = nx
      this%ny = ny
      this%ncat = nc
      this%nilyr = nl
      this%nslyr = ns
      allocate (this%sw_down(nx, ny), this%uatm(nx, ny), this%vatm(nx, ny), this%wind(nx, ny), source=0.0_wp)
      allocate (this%potT(nx, ny), this%Qa(nx, ny), this%rhoa(nx, ny), this%flw(nx, ny), source=0.0_wp)
      allocate (this%fsnow(nx, ny), this%frain(nx, ny), this%uvel(nx, ny), this%vvel(nx, ny), source=0.0_wp)
      allocate (this%Tf(nx, ny), this%sst(nx, ny), this%frzmlt(nx, ny), this%bank(nx, ny), source=0.0_wp)
      allocate (this%tau_x(nx, ny), this%tau_y(nx, ny), this%bank_ocean(nx, ny), source=0.0_wp)
      allocate (this%wet(nx, ny), source=.false.)
      this%wet_set = .false.
      allocate (this%strair_x_T(nx, ny), this%strair_y_T(nx, ny), source=0.0_wp)
      allocate (this%strairxn(nx, ny, nc), this%strairyn(nx, ny, nc), source=0.0_wp)
      allocate (this%fbot(nx, ny), this%rside(nx, ny), this%wlat(nx, ny), source=0.0_wp)
      allocate (this%ierr_n(nx, ny, nc), source=0_int32)
      allocate (this%Tsfc_c(nx, ny), source=0.0_wp)
      allocate (this%qice_c(nx, ny, nl), this%sice_c(nx, ny, nl), source=0.0_wp)
      allocate (this%qsno_c(nx, ny, ns), source=0.0_wp)
      allocate (this%rdg_conv(nx, ny), this%rdg_shear(nx, ny), source=0.0_wp)
      allocate (this%niter(nx, ny), source=0_int32)
      allocate (this%salinz(nl), source=0.0_wp)
      allocate (sp(nl + 1))
      call ice_salinity_profile(nl, cice%p%c%saltmax, cice%p%c%min_salin, sp)
      this%salinz(1:nl) = sp(1:nl)
      this%is_init = .true.
      this%mapped = .false.
   end subroutine work_init

   subroutine work_destroy(this)
      class(ice_step_work_t), intent(inout) :: this

      if (this%mapped) call this%exit_data()
      this%is_init = .false.
      if (allocated(this%sw_down)) deallocate (this%sw_down, this%uatm, this%vatm, this%wind)
      if (allocated(this%potT)) deallocate (this%potT, this%Qa, this%rhoa, this%flw)
      if (allocated(this%fsnow)) deallocate (this%fsnow, this%frain, this%uvel, this%vvel)
      if (allocated(this%Tf)) deallocate (this%Tf, this%sst, this%frzmlt, this%bank)
      if (allocated(this%tau_x)) deallocate (this%tau_x, this%tau_y, this%bank_ocean)
      if (allocated(this%wet)) deallocate (this%wet)
      if (allocated(this%strair_x_T)) deallocate (this%strair_x_T, this%strair_y_T)
      if (allocated(this%strairxn)) deallocate (this%strairxn, this%strairyn)
      if (allocated(this%fbot)) deallocate (this%fbot, this%rside, this%wlat)
      if (allocated(this%ierr_n)) deallocate (this%ierr_n)
      if (allocated(this%Tsfc_c)) deallocate (this%Tsfc_c)
      if (allocated(this%qice_c)) deallocate (this%qice_c, this%sice_c)
      if (allocated(this%qsno_c)) deallocate (this%qsno_c)
      if (allocated(this%rdg_conv)) deallocate (this%rdg_conv, this%rdg_shear)
      if (allocated(this%niter)) deallocate (this%niter)
      if (allocated(this%salinz)) deallocate (this%salinz)
      this%nx = 0
      this%ny = 0
   end subroutine work_destroy

   pure function step_work_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the slot (one term per array; `storage_size` based, as
      !! this module lives in `rdb_ice_core_objs`, which cannot use `arr_bytes`).
      class(ice_step_work_t), intent(in) :: this
      integer(int64) :: nbytes

      nbytes = 0_int64
      if (.not. this%is_init) return
      nbytes = rb(size(this%sw_down, kind=int64), storage_size(this%sw_down)) &
               + rb(size(this%uatm, kind=int64), storage_size(this%uatm)) &
               + rb(size(this%vatm, kind=int64), storage_size(this%vatm)) &
               + rb(size(this%wind, kind=int64), storage_size(this%wind)) &
               + rb(size(this%potT, kind=int64), storage_size(this%potT)) &
               + rb(size(this%Qa, kind=int64), storage_size(this%Qa)) &
               + rb(size(this%rhoa, kind=int64), storage_size(this%rhoa)) &
               + rb(size(this%flw, kind=int64), storage_size(this%flw)) &
               + rb(size(this%fsnow, kind=int64), storage_size(this%fsnow)) &
               + rb(size(this%frain, kind=int64), storage_size(this%frain)) &
               + rb(size(this%uvel, kind=int64), storage_size(this%uvel)) &
               + rb(size(this%vvel, kind=int64), storage_size(this%vvel)) &
               + rb(size(this%Tf, kind=int64), storage_size(this%Tf)) &
               + rb(size(this%sst, kind=int64), storage_size(this%sst)) &
               + rb(size(this%frzmlt, kind=int64), storage_size(this%frzmlt)) &
               + rb(size(this%bank, kind=int64), storage_size(this%bank)) &
               + rb(size(this%tau_x, kind=int64), storage_size(this%tau_x)) &
               + rb(size(this%bank_ocean, kind=int64), storage_size(this%bank_ocean)) &
               + rb(size(this%tau_y, kind=int64), storage_size(this%tau_y)) &
               + rb(size(this%wet, kind=int64), storage_size(this%wet)) &
               + rb(size(this%salinz, kind=int64), storage_size(this%salinz)) &
               + rb(size(this%strair_x_T, kind=int64), storage_size(this%strair_x_T)) &
               + rb(size(this%strair_y_T, kind=int64), storage_size(this%strair_y_T)) &
               + rb(size(this%strairxn, kind=int64), storage_size(this%strairxn)) &
               + rb(size(this%strairyn, kind=int64), storage_size(this%strairyn)) &
               + rb(size(this%fbot, kind=int64), storage_size(this%fbot)) &
               + rb(size(this%rside, kind=int64), storage_size(this%rside)) &
               + rb(size(this%wlat, kind=int64), storage_size(this%wlat)) &
               + rb(size(this%ierr_n, kind=int64), storage_size(this%ierr_n)) &
               + rb(size(this%Tsfc_c, kind=int64), storage_size(this%Tsfc_c)) &
               + rb(size(this%qice_c, kind=int64), storage_size(this%qice_c)) &
               + rb(size(this%sice_c, kind=int64), storage_size(this%sice_c)) &
               + rb(size(this%qsno_c, kind=int64), storage_size(this%qsno_c)) &
               + rb(size(this%rdg_conv, kind=int64), storage_size(this%rdg_conv)) &
               + rb(size(this%rdg_shear, kind=int64), storage_size(this%rdg_shear)) &
               + rb(size(this%niter, kind=int64), storage_size(this%niter))
   end function step_work_bytes

   pure function rb(n, bits) result(b)
      !! Bytes of `n` elements of `bits` bits each.
      integer(int64), intent(in) :: n
      integer, intent(in) :: bits
      integer(int64) :: b
      b = n*int(bits, int64)/8_int64
   end function rb

   subroutine work_set_wet(this, mask)
      !! The setup's land mask (`.true.` = ocean) into `wet`; pushes it to the device when mapped.
      class(ice_step_work_t), intent(inout) :: this
      logical, intent(in) :: mask(:, :)

      if (.not. this%is_init) return
      if (size(mask, 1) /= this%nx .or. size(mask, 2) /= this%ny) return
      this%wet = mask
      this%wet_set = .true.
      if (this%mapped) then
         !$omp target update to(this%wet)
      end if
   end subroutine work_set_wet

   subroutine work_enter_data(this)
      !! `copyin` every COMPONENT array (never the aggregate type); the inputs the
      !! hooks fill are written on the device by the hooks themselves.
      !! Delegates to a non-polymorphic impl so the map parent is the object
      !! itself, not the `class` descriptor box: ifx maps that stack box as
      !! the parent and never releases it, so a later object at the same
      !! stack address fails with "explicit extension not allowed".
      class(ice_step_work_t), intent(inout) :: this
      select type (this)
      type is (ice_step_work_t)
         call work_enter_data_impl(this)
      class default
         error stop "work_enter_data: unmapped dynamic type"
      end select
   end subroutine work_enter_data

   subroutine work_enter_data_impl(this)
      !! Non-polymorphic body of `work_enter_data`.
      type(ice_step_work_t), intent(inout) :: this

      if (.not. this%is_init .or. this%mapped) return
      ! [acc->omp] map the parent first: libomptarget refuses to extend
      ! a partially mapped struct (see map_parent_first in acc_to_omp.py).
#ifndef __INTEL_LLVM_COMPILER
      !$omp target enter data map(to: this)
#endif
      !$omp target enter data map(to: this%sw_down, this%uatm, this%vatm, this%wind, this%potT, this%Qa, this%rhoa, this%flw)
      !$omp target enter data map(to: this%fsnow, this%frain, this%uvel, this%vvel, this%Tf, this%sst, this%frzmlt, this%bank)
      !$omp target enter data map(to: this%tau_x, this%tau_y, this%bank_ocean, this%wet, this%salinz)
      !$omp target enter data map(to: this%strair_x_T, this%strair_y_T, this%strairxn, this%strairyn)
      !$omp target enter data map(to: this%fbot, this%rside, this%wlat, this%ierr_n)
      !$omp target enter data map(to: this%Tsfc_c, this%qice_c, this%sice_c, this%qsno_c)
      !$omp target enter data map(to: this%rdg_conv, this%rdg_shear, this%niter)
      this%mapped = .true.
   end subroutine work_enter_data_impl

   subroutine work_exit_data(this)
      !! Delegates to a non-polymorphic impl so the map parent is the object
      !! itself, not the `class` descriptor box: ifx maps that stack box as
      !! the parent and never releases it, so a later object at the same
      !! stack address fails with "explicit extension not allowed".
      class(ice_step_work_t), intent(inout) :: this
      select type (this)
      type is (ice_step_work_t)
         call work_exit_data_impl(this)
      class default
         error stop "work_exit_data: unmapped dynamic type"
      end select
   end subroutine work_exit_data

   subroutine work_exit_data_impl(this)
      !! Non-polymorphic body of `work_exit_data`.
      type(ice_step_work_t), intent(inout) :: this

      if (.not. this%is_init .or. .not. this%mapped) return
      !$omp target exit data map(delete: this%sw_down, this%uatm, this%vatm, this%wind, this%potT, this%Qa, this%rhoa, this%flw)
      !$omp target exit data map(delete: this%fsnow, this%frain, this%uvel, this%vvel, this%Tf, this%sst, this%frzmlt, this%bank)
      !$omp target exit data map(delete: this%tau_x, this%tau_y, this%bank_ocean, this%wet, this%salinz)
      !$omp target exit data map(delete: this%strair_x_T, this%strair_y_T, this%strairxn, this%strairyn)
      !$omp target exit data map(delete: this%fbot, this%rside, this%wlat, this%ierr_n)
      !$omp target exit data map(delete: this%Tsfc_c, this%qice_c, this%sice_c, this%qsno_c)
      !$omp target exit data map(delete: this%rdg_conv, this%rdg_shear, this%niter)
      this%mapped = .false.
#ifndef __INTEL_LLVM_COMPILER
      !$omp target exit data map(release: this)
#endif
   end subroutine work_exit_data_impl

end module rdb_ice_step_work
