!! Surface momentum stress for the ocean dynamical core. A 2D wind stress `tau_x, tau_y` (N/m^2)
!! is applied as a momentum source to the surface-most layer (`k = nz`, bottom-up convention).
!!
!! Tendency `du/dt = tau_x / (rho_0 * h_top)`, `h_top` averaged onto the face from the two
!! abutting cells. `tau_x` lives on east faces `(nx+1, ny)`, `tau_y` on north faces `(nx, ny+1)`.
!! `set_wind_stress_const` fills them uniformly; a varying wind sets the arrays before `enter_data`.
!!
!! ## Ice-shelf cover (`[ocean.cavity_dyn]`)
!!
!! No wind under an ice shelf. The mask is applied ONCE to the `tau` PAIR
!! (`ocean_surface_stress_apply_cover`), not to each view, because `tau` has three consumers:
!! the explicit source here, the implicit fold in `rdb_ocean_vdiff` and the MLE sampler in
!! `rdb_ocean_mle`. The FACE RULE is `[ocean.tdrag]`'s (`rdb_ocean_top_drag`): a face is covered
!! if either abutting cell is. CONTRACT: every `tau` writer re-applies the cover before
!! refreshing `stress_mag`.
!!
!! ## Upper-boundary stresses (`stress_mag` + `stress_shelf`)
!!
!!   * `stress_mag`: `|tau|` and only `|tau|`, rebuilt from `tau` by every writer of it.
!!   * `stress_shelf`: `|tau_top|` at an ice-shelf base (N/m^2, `>= 0`), refreshed by the driver.
!!     Kept separate because a fold into `stress_mag` would be wiped by the next `tau` refresh.
!!
!! `u_*^2 = (stress_mag + stress_shelf) / rho_0` is the one definition used by KPP and EPBL.
module rdb_ocean_surface_stress
   !! **Reproducibility.**  In this module the analytic wind-stress profiles (setup-time host
   !! loops) use `safe_sin`/`safe_cos` (`rdb_safe_math`).
   !!
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_safe_math, only: safe_sin, safe_cos
   use rdb_scratch_3d, only: scratch_3d_buffer_t, &
                             scratch_3d_buffer_enter_data_impl, &
                             scratch_3d_buffer_exit_data_impl
   implicit none
   private

   public :: ocean_surface_stress_t
   public :: ocean_surface_stress_compute_tendencies
   public :: ocean_surface_stress_apply_tendencies
   public :: ocean_surface_stress_set_derived
   public :: ocean_surface_stress_refresh_mag
   public :: ocean_surface_stress_apply_cover
   public :: ocean_surface_stress_set_shelf_from_ustar

   type :: ocean_surface_stress_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3) in the `tau / (rho_0 * h)` acceleration
         !! (top-layer and DIRECT_STRESS forms alike).  Assigned by
         !! `configure_ocean_reference_density` from the single rho0 of record (`[ocean.ic] rho_0`
         !! -> `eos%rho0`); the literal is only the pre-configure default.  Host scalar passed by
         !! value into the `surfstress_*_impl` kernels, so no `!$acc update device`.
      real(wp) :: h_min = 1.0e-3_wp
         !! Floor on the surface-layer thickness in the `1/h_top` division; keeps the kernel
         !! finite when the top layer pinches out.
      logical :: direct_stress = .false.
         !! MOM6 DIRECT_STRESS analogue.  When `.true.` the wind stress is distributed across the
         !! top `hmix_stress` metres (each layer in the slab takes a proportional share) rather
         !! than concentrated in the surface-most layer.  No effect (bit-identical) when the top
         !! layer is already thinner than `hmix_stress`.
      real(wp) :: hmix_stress = 0.0_wp
         !! Thickness (m) of the surface slab over which the stress is spread when
         !! `direct_stress = .true.`.  MOM6 production default 20 m.  Zero (default) keeps the
         !! surface-layer-only behaviour even if `direct_stress` is on.

      real(wp), allocatable :: tau_x(:, :)
         !! Zonal wind stress (N/m^2) on east faces, shape `(nx+1, ny)`.  Fill via
         !! `set_wind_stress_const` or assign the array directly.  Default zero.
      real(wp), allocatable :: tau_y(:, :)
         !! Meridional wind stress (N/m^2) on north faces, shape
         !! `(nx, ny+1)`.
      logical :: has_stress_mag = .false.
         !! True once `ocean_surface_stress_set_derived` has filled `stress_mag` at least once.
         !! Informational: no kernel gates on it (`stress_mag` is always allocated and zero-safe).
      real(wp), allocatable :: stress_mag(:, :)
         !! Cell-centred `|tau|` (Pa), shape `(nx_total, ny_total)`. **Always allocated.** Refreshed
         !! in step by every writer of the `tau` pair (setters, `ocean_surface_stress_set_derived`,
         !! data-forcing seam, sea-ice coupler; all via `ocean_surface_stress_refresh_mag`).
         !! KPP and EPBL read it as `u_*`, so a `tau` write that skips the refresh freezes both.
         !! Under a cavity, `ocean_surface_stress_apply_cover` must also re-apply the mask (see the
         !! module docstring). The ice-ocean stress is `stress_shelf`, not folded in here.
      real(wp), allocatable :: stress_shelf(:, :)
         !! Cell-centred ice-shelf base stress magnitude (N/m^2, `>= 0`), shape
         !! `(nx_total, ny_total)`. **Always allocated**, mapped and counted; zero without a cavity
         !! and where `cover_frac = 0`. NOT derived from `tau`: refreshed inline by the RK2 drivers
         !! from `ocean_top_drag_t%stress_top` (or by `engine_step_finalize` from the melt `u_*`,
         !! one outer step lagged). Consumers: KPP and EPBL as
         !! `u_* = sqrt((stress_mag + stress_shelf)/rho_0)`.

      type(scratch_3d_buffer_t) :: du_stress
         !! Surface stress tendency at east faces, shape (nx+1, ny, nz).  Only k=nz is non-zero.
      type(scratch_3d_buffer_t) :: dv_stress
         !! Surface stress tendency at north faces, shape
         !! (nx, ny+1, nz).
   contains
      procedure, non_overridable :: init => ocean_surfstress_init
      procedure, non_overridable :: destroy => ocean_surfstress_destroy
      procedure, non_overridable :: enter_data => ocean_surfstress_enter_data
      procedure, non_overridable :: exit_data => ocean_surfstress_exit_data
      procedure, non_overridable :: set_wind_stress_const => ocean_surfstress_set_const
      procedure, non_overridable :: set_wind_stress_2gyre => ocean_surfstress_set_2gyre
      procedure, non_overridable :: set_wind_stress_neverworld2 => ocean_surfstress_set_neverworld2
      procedure, non_overridable :: bytes => ocean_surface_stress_bytes
   end type ocean_surface_stress_t

contains

   subroutine ocean_surfstress_init(this, grid, nz_ml)
      class(ocean_surface_stress_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      allocate (this%tau_x(nx + 1, ny), source=0.0_wp)
      allocate (this%tau_y(nx, ny + 1), source=0.0_wp)
      allocate (this%stress_mag(nx, ny), source=0.0_wp)
      allocate (this%stress_shelf(nx, ny), source=0.0_wp)
      call this%du_stress%init(nx + 1, ny, nz, "ocean_surfstress_du_stress")
      call this%dv_stress%init(nx, ny + 1, nz, "ocean_surfstress_dv_stress")
      this%is_init = .true.
   end subroutine ocean_surfstress_init

   subroutine ocean_surfstress_destroy(this)
      class(ocean_surface_stress_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%tau_x)) deallocate (this%tau_x)
      if (allocated(this%tau_y)) deallocate (this%tau_y)
      if (allocated(this%stress_mag)) deallocate (this%stress_mag)
      if (allocated(this%stress_shelf)) deallocate (this%stress_shelf)
      call this%du_stress%destroy()
      call this%dv_stress%destroy()
   end subroutine ocean_surfstress_destroy

   subroutine ocean_surfstress_enter_data(this)
      !! Type-bound wrapper delegating to the non-polymorphic impl, so the device-attach map base
      !! is the heap object, not a polymorphic stack box (AMD libomptarget cross-slot-overlap
      !! fix).  Slot-header presence comes from the orchestrator's root copyin(state); only the
      !! leaf arrays + scratch are attached here.
      class(ocean_surface_stress_t), intent(inout) :: this
      select type (this)
      type is (ocean_surface_stress_t)
         call ocean_surfstress_enter_data_impl(this)
      end select
   end subroutine ocean_surfstress_enter_data

   subroutine ocean_surfstress_enter_data_impl(this)
      type(ocean_surface_stress_t), intent(inout) :: this
      !$omp target enter data map(to: this%tau_x, this%tau_y, this%stress_mag, &
      !$omp                   this%stress_shelf)
      ! Force the host wind values onto the device.  On OpenMP the root map(to:state) can leave
      ! tau_x/tau_y already "present", making the copyin above a no-op copy; `update device`
      ! pushes the values regardless.  Harmless on OpenACC.  `stress_mag` is filled host-side at
      ! configure by `ocean_surface_stress_set_derived` BEFORE this call, and the `update device`
      ! here is what pushes it (mem:separate: a missed push gives `stress_mag == 0` on the
      ! device and silently kills KPP/EPBL wind mixing).
      !$omp target update to(this%tau_x, this%tau_y, this%stress_mag, &
      !$omp                this%stress_shelf)
      call scratch_3d_buffer_enter_data_impl(this%du_stress)
      call scratch_3d_buffer_enter_data_impl(this%dv_stress)
   end subroutine ocean_surfstress_enter_data_impl

   subroutine ocean_surfstress_exit_data(this)
      class(ocean_surface_stress_t), intent(inout) :: this
      select type (this)
      type is (ocean_surface_stress_t)
         call ocean_surfstress_exit_data_impl(this)
      end select
   end subroutine ocean_surfstress_exit_data

   subroutine ocean_surfstress_exit_data_impl(this)
      type(ocean_surface_stress_t), intent(inout) :: this
      call scratch_3d_buffer_exit_data_impl(this%du_stress)
      call scratch_3d_buffer_exit_data_impl(this%dv_stress)
      !$omp target exit data map(delete: this%tau_x, this%tau_y, this%stress_mag, &
      !$omp                  this%stress_shelf)
   end subroutine ocean_surfstress_exit_data_impl

   subroutine ocean_surfstress_set_const(this, tau_x_val, tau_y_val)
      !! Fill `tau_x` / `tau_y` uniformly with the given scalars (the spatially-constant wind
      !! case).  Host only: call `enter_data` afterwards (or `!$acc update device` if already
      !! mapped).  Refreshes `stress_mag` in step, so every caller gets a consistent value with
      !! no separate call.
      class(ocean_surface_stress_t), intent(inout) :: this
      real(wp), intent(in) :: tau_x_val, tau_y_val
      this%tau_x = tau_x_val
      this%tau_y = tau_y_val
      call ocean_surfstress_refresh_stress_mag(this)
   end subroutine ocean_surfstress_set_const

   subroutine ocean_surfstress_set_2gyre(this, grid, taux_mag, j_offset, ny_global)
      !! Fill `tau_x` with the MOM6 2gyre profile,
      !! `tau_x = taux_mag · (1 − cos(2π · (y − y_south) / y_len))`, and zero `tau_y`.
      !! Physical-interior rows only; ghost rows stay zero so wall faces see no spurious
      !! stress. Host only: call `enter_data` afterwards.
      !!
      !! `j_offset` is this rank's global physical-row offset (`decomp%j_start - 1`); `ny_global` is
      !! the global meridional extent. Both default to the single-rank values (`0`, `grid%ny_phys`).
      class(ocean_surface_stress_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: taux_mag
      integer, intent(in), optional :: j_offset, ny_global
      real(wp), parameter :: TWO_PI = 8.0_wp*atan(1.0_wp)
      real(wp) :: y_rel
      integer :: i, j, j_phys, ng
      integer :: joff, nyg

      joff = 0
      if (present(j_offset)) joff = j_offset
      nyg = grid%ny_phys
      if (present(ny_global)) nyg = ny_global

      this%tau_x = 0.0_wp
      this%tau_y = 0.0_wp
      ng = grid%nghost
      do j = 1, size(this%tau_x, 2)
         j_phys = j - ng
         ! Every storage row inside the GLOBAL domain, ghost rows included: a ghost row beyond an
         ! MPI seam is a neighbour's physical row and must carry its stress (read by the
         ! stress/ustar stencils), not the zero a wall ghost gets.  Rows beyond the global edges
         ! stay 0.
         if (j_phys + joff < 1 .or. j_phys + joff > nyg) cycle
         ! Global meridional normalisation: (j_phys + joff) is the global physical row index;
         ! ny_global is the global extent.
         y_rel = (real(j_phys + joff, wp) - 0.5_wp)/real(nyg, wp)
         do i = 1, size(this%tau_x, 1)
            this%tau_x(i, j) = taux_mag*(1.0_wp - safe_cos(TWO_PI*y_rel))
         end do
      end do
      call ocean_surfstress_refresh_stress_mag(this)
   end subroutine ocean_surfstress_set_2gyre

   subroutine ocean_surfstress_set_neverworld2(this, grid, taux_mag, j_offset, ny_global)
      !! Fill `tau_x` with the **Neverworld2** zonal wind-stress profile (Marques et al. 2022, GMD),
      !! a 3-band function of `y = (j_phys − 0.5)/ny_phys ∈ [0,1]` scaled by the peak
      !! `taux_mag` (Pa), with `off = 0.02`, and zero poleward of `1−off`:
      !!   band 1  `y ≤ 0.29`:  `taux·[ (1/0.29)·y − (1/2π)·sin(2π·y/0.29) ]`
      !!   band 2  `y ≤ 0.8−off`:  `taux·[ 0.35 + 0.65·cos(π·(y−0.29)/(0.51−off)) ]`
      !!   band 3  `y ≤ 1−off`:  `taux·[ 1.5·((y−1+off) − (0.1/π)·sin(10π·(y−0.8+off))) ]`
      !! `tau_y` is zeroed. Every storage row inside the global domain is filled (seam ghosts too);
      !! rows past the global edges stay zero (land masking is applied downstream via `wet_mask`).
      !! Host only: call `enter_data` afterwards. `j_offset`, `ny_global` as for the 2gyre setter.
      class(ocean_surface_stress_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: taux_mag
      integer, intent(in), optional :: j_offset, ny_global
      real(wp), parameter :: PI = 4.0_wp*atan(1.0_wp)
      real(wp), parameter :: TWO_PI = 8.0_wp*atan(1.0_wp)
      real(wp), parameter :: OFF = 0.02_wp
      real(wp) :: y
      integer :: i, j, j_phys, ng
      integer :: joff, nyg

      joff = 0
      if (present(j_offset)) joff = j_offset
      nyg = grid%ny_phys
      if (present(ny_global)) nyg = ny_global

      this%tau_x = 0.0_wp
      this%tau_y = 0.0_wp
      ng = grid%nghost
      do j = 1, size(this%tau_x, 2)
         j_phys = j - ng
         ! Every storage row inside the GLOBAL domain (see the 2gyre setter).
         if (j_phys + joff < 1 .or. j_phys + joff > nyg) cycle
         ! Global meridional normalisation: (j_phys + joff) is the global physical row index;
         ! nyg is the global extent.
         y = (real(j_phys + joff, wp) - 0.5_wp)/real(nyg, wp)
         do i = 1, size(this%tau_x, 1)
            if (y <= 0.29_wp) then
               this%tau_x(i, j) = taux_mag*((1.0_wp/0.29_wp)*y &
                                            - (1.0_wp/TWO_PI)*safe_sin(TWO_PI*y/0.29_wp))
            else if (y <= 0.8_wp - OFF) then
               this%tau_x(i, j) = taux_mag*(0.35_wp + 0.65_wp*safe_cos(PI*(y - 0.29_wp)/(0.51_wp - OFF)))
            else if (y <= 1.0_wp - OFF) then
               this%tau_x(i, j) = taux_mag*(1.5_wp*((y - 1.0_wp + OFF) &
                                                    - (0.1_wp/PI)*safe_sin(10.0_wp*PI*(y - 0.8_wp + OFF))))
            end if
         end do
      end do
      call ocean_surfstress_refresh_stress_mag(this)
   end subroutine ocean_surfstress_set_neverworld2

   subroutine ocean_surface_stress_compute_tendencies(grid, this, ms)
      !! Fill `du_stress` / `dv_stress` with the surface stress acceleration
      !! `tau / (rho_0 * h_top)` at k = nz.  Outer shim: hoists the derived-type derefs
      !! (`this%tau_x`, `this%du_stress%data`, `ms%h_layer`, `ms%wet_mask`) to the host and
      !! dispatches to the flat impl.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_stress_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms

      if (this%direct_stress .and. this%hmix_stress > 0.0_wp) then
         call surfstress_distributed_impl( &
            ms%h_layer, ms%wet_mask, &
            this%tau_x, this%tau_y, &
            this%du_stress%data, this%dv_stress%data, &
            this%rho0, this%h_min, this%hmix_stress, &
            grid%nx_total, grid%ny_total, ms%nz_ml)
      else
         call surfstress_compute_impl( &
            ms%h_layer, ms%wet_mask, &
            this%tau_x, this%tau_y, &
            this%du_stress%data, this%dv_stress%data, &
            this%rho0, this%h_min, &
            grid%nx_total, grid%ny_total, ms%nz_ml)
      end if
   end subroutine ocean_surface_stress_compute_tendencies

   pure subroutine surfstress_distributed_impl(h_layer, wet_mask, tau_x, tau_y, &
                                               du_stress, dv_stress, &
                                               rho0, h_min, hmix_stress, &
                                               nx, ny, nz)
      !! DIRECT_STRESS branch: distribute the wind stress across the top `hmix_stress` metres.
      !! For each face, walk layers from k = nz (surface) down to k = 1, accumulating thickness;
      !! the surface boundary layer (SBL) is the set of layers whose top sits within
      !! `hmix_stress` of the free surface.  The acceleration per layer is
      !!
      !!     du_k/dt = (tau / (rho0 · hmix_stress)) · (h_in_sbl_k / h_face_k)
      !!
      !! so the total impulse per unit area is tau / rho0.  When `hmix_stress` is smaller than
      !! the top layer thickness the SBL is the surface-most layer and the formula collapses to
      !! `tau / (rho0 · h_face_nz)`, bit-identical to the single-layer kernel.
      integer, intent(in)    :: nx, ny, nz
      real(wp), intent(in)    :: h_layer(nx, ny, nz), wet_mask(nx, ny)
      real(wp), intent(in)    :: tau_x(nx + 1, ny), tau_y(nx, ny + 1)
      real(wp), intent(inout) :: du_stress(nx + 1, ny, nz), dv_stress(nx, ny + 1, nz)
      real(wp), intent(in)    :: rho0, h_min, hmix_stress
      integer :: i, j, k
      real(wp) :: inv_rho_hmix, cumul_h, h_face_k, h_in_sbl, mask_face

      inv_rho_hmix = 1.0_wp/(rho0*hmix_stress)

      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1)
         du_stress(i, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx)
         dv_stress(i, j, k) = 0.0_wp
      end do

      do concurrent(j=1:ny, i=2:nx) &
         local(k, cumul_h, h_face_k, h_in_sbl, mask_face)
         mask_face = min(wet_mask(i - 1, j), wet_mask(i, j))
         cumul_h = 0.0_wp
         do k = nz, 1, -1
            if (cumul_h >= hmix_stress) exit
            h_face_k = 0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k))
            if (h_face_k <= 0.0_wp) exit
            h_in_sbl = max(0.0_wp, min(h_face_k, hmix_stress - cumul_h))
            du_stress(i, j, k) = mask_face* &
                                 tau_x(i, j)*inv_rho_hmix* &
                                 (h_in_sbl/max(h_face_k, h_min))
            cumul_h = cumul_h + h_face_k
         end do
      end do
      do concurrent(j=2:ny, i=1:nx) &
         local(k, cumul_h, h_face_k, h_in_sbl, mask_face)
         mask_face = min(wet_mask(i, j - 1), wet_mask(i, j))
         cumul_h = 0.0_wp
         do k = nz, 1, -1
            if (cumul_h >= hmix_stress) exit
            h_face_k = 0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k))
            if (h_face_k <= 0.0_wp) exit
            h_in_sbl = max(0.0_wp, min(h_face_k, hmix_stress - cumul_h))
            dv_stress(i, j, k) = mask_face* &
                                 tau_y(i, j)*inv_rho_hmix* &
                                 (h_in_sbl/max(h_face_k, h_min))
            cumul_h = cumul_h + h_face_k
         end do
      end do
   end subroutine surfstress_distributed_impl

   pure subroutine surfstress_compute_impl(h_layer, wet_mask, tau_x, tau_y, &
                                           du_stress, dv_stress, &
                                           rho0, h_min, nx, ny, nz)
      !! Flat-array surface-stress kernel.  Explicit-shape dummies so NVHPC stdpar compiles the
      !! device kernel against static bounds.
      integer, intent(in)    :: nx, ny, nz
      real(wp), intent(in)    :: h_layer(nx, ny, nz), wet_mask(nx, ny)
      real(wp), intent(in)    :: tau_x(nx + 1, ny), tau_y(nx, ny + 1)
      real(wp), intent(inout) :: du_stress(nx + 1, ny, nz), dv_stress(nx, ny + 1, nz)
      real(wp), intent(in)    :: rho0, h_min
      integer :: i, j, k
      real(wp) :: inv_rho0, h_top_face

      inv_rho0 = 1.0_wp/rho0

      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1)
         du_stress(i, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx)
         dv_stress(i, j, k) = 0.0_wp
      end do

      ! Face wet-mask: stress acts only at faces between two ocean cells (`min(wet_left,
      ! wet_right)` zeros any face touching land).
      do concurrent(j=1:ny, i=2:nx) local(h_top_face)
         h_top_face = 0.5_wp*(h_layer(i - 1, j, nz) + h_layer(i, j, nz))
         h_top_face = max(h_top_face, h_min)
         du_stress(i, j, nz) = &
            min(wet_mask(i - 1, j), wet_mask(i, j))* &
            tau_x(i, j)*inv_rho0/h_top_face
      end do
      do concurrent(j=2:ny, i=1:nx) local(h_top_face)
         h_top_face = 0.5_wp*(h_layer(i, j - 1, nz) + h_layer(i, j, nz))
         h_top_face = max(h_top_face, h_min)
         dv_stress(i, j, nz) = &
            min(wet_mask(i, j - 1), wet_mask(i, j))* &
            tau_y(i, j)*inv_rho0/h_top_face
      end do
   end subroutine surfstress_compute_impl

   subroutine ocean_surface_stress_apply_tendencies(this, ms, dt, no_wait)
      !! Outer shim: flattens the derived-type derefs before the `do concurrent` body, with
      !! explicit-shape dimensions derived from `ms` and passed to the impl as scalars.
      !! `no_wait` (optional, default .false.): forwarded to the impl; when .true. the apply
      !! loops run on OpenACC queue 1 without a trailing sync, so the batched velocity-apply
      !! chain in `run_stage_split` `!$acc wait(1)`s ONCE.  Not `pure` because of the async/wait
      !! directives.
      type(ocean_surface_stress_t), intent(in) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: no_wait
      integer :: nx_cells, ny_cells, nz
      logical :: lwait
      lwait = .true.
      if (present(no_wait)) lwait = .not. no_wait
      nx_cells = size(ms%u_face_x_layer, 1) - 1
      ny_cells = size(ms%v_face_y_layer, 2) - 1
      nz = ms%nz_ml
      call surfstress_apply_impl(ms%u_face_x_layer, ms%v_face_y_layer, &
                                 this%du_stress%data, this%dv_stress%data, &
                                 dt, nx_cells, ny_cells, nz, lwait)
   end subroutine ocean_surface_stress_apply_tendencies

   subroutine surfstress_apply_impl(u_face, v_face, du_stress, dv_stress, &
                                    dt, nx, ny, nz, lwait)
      integer, intent(in)    :: nx, ny, nz
      real(wp), intent(inout) :: u_face(nx + 1, ny, nz), v_face(nx, ny + 1, nz)
      real(wp), intent(in)    :: du_stress(nx + 1, ny, nz), dv_stress(nx, ny + 1, nz)
      real(wp), intent(in)    :: dt
      logical, intent(in)    :: lwait
         !! .false. ⇒ leave the apply on queue 1 without syncing (batched).
      integer :: i, j, k
      ! [acc->omp] dropped CUDA-graph wrapper: kernels async(1)
      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1)
         u_face(i, j, k) = u_face(i, j, k) + dt*du_stress(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx)
         v_face(i, j, k) = v_face(i, j, k) + dt*dv_stress(i, j, k)
      end do
      ! [acc->omp] dropped CUDA-graph wrapper: end kernels
      if (lwait) then
         ! [acc->omp] dropped CUDA-graph wrapper: wait (1)
      end if
   end subroutine surfstress_apply_impl

   pure subroutine ocean_surface_stress_set_shelf_from_ustar(stress_shelf, ustar, &
                                                             rho0, nx, ny)
      !! Publish the ice-base stress from a friction velocity: `stress_shelf = rho_0 * u_*^2`.
      !! A change of variable, not a second drag law: the melt-only route into the `stress_shelf`
      !! seam (used only when the top drag is OFF and `[ocean.cavity_melt]` is on). It uses the melt
      !! slot's own `u_*`, solved with the SAME `C_d`, so it reaches KPP/EPBL ONE outer step late.
      !!
      !! The caller does the host-dereference: `ocean_engine_t` is not a mapped object, so an inline
      !! loop over `engine%state%...` in a `do concurrent` aborts under nvfortran.
      !! `u_*` is exactly zero off the cover (`cavity_melt_columns_2d`): `stress_shelf` stays zero.
      integer, intent(in) :: nx, ny
         !! Extents of BOTH arrays.  The caller gates on the melt slot's `enable`, which is
         !! exactly when `ustar` is full size, so a `(1,1)` placeholder never reaches here.
      real(wp), intent(in) :: rho0
         !! Reference density (kg/m^3) -- the single rho0 of record, by
         !! value from `ocean_surface_stress_t%rho0`.
      real(wp), intent(inout) :: stress_shelf(nx, ny)
         !! `ocean_surface_stress_t%stress_shelf` (N/m^2), overwritten.
      real(wp), intent(in) :: ustar(nx, ny)
         !! `ocean_cavity_flux_t%ustar` (m/s).

      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         stress_shelf(i, j) = rho0*ustar(i, j)*ustar(i, j)
      end do
   end subroutine ocean_surface_stress_set_shelf_from_ustar

   pure function ocean_surface_stress_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the surface stress slot (0 when unallocated).  One
      !! `arr_bytes` term per array: add a term here when a new allocatable joins the type.
      class(ocean_surface_stress_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%tau_x) &
               + arr_bytes(this%tau_y) &
               + arr_bytes(this%stress_mag) &
               + arr_bytes(this%stress_shelf) &
               + this%du_stress%bytes() &
               + this%dv_stress%bytes()
   end function ocean_surface_stress_bytes

   pure subroutine ocean_surface_stress_apply_cover(ss, cover_frac)
      !! Zero the wind-stress pair on every C-grid face touching an ice-covered cell, then refresh
      !! `stress_mag`. One call on purpose: a masked `tau` with a stale `stress_mag` would leave
      !! KPP/EPBL mixing on a wind that no longer reaches the water.
      !!
      !! FACE RULE: `open_face = min(1 - cover_left, 1 - cover_right)`, so a face closes if EITHER
      !! neighbour is covered. Rim faces take the one in-range neighbour's cover. Idempotent.
      !!
      !! Runs where the data lives: plain `do concurrent`, a host loop before `enter_data`, or a
      !! device kernel after.
      type(ocean_surface_stress_t), intent(inout) :: ss
      real(wp), intent(in) :: cover_frac(:, :)
         !! Ice-cover fraction at cell centres (`metrics%cover_frac`, binary 0/1), shape
         !! `(nx_total, ny_total)`.
      ! assumed-shape-ok: configure-time / per-forcing-bracket cadence,
      ! forwarded to an explicit-shape `_impl` before any device loop.
      integer :: nx, ny

      if (.not. allocated(ss%tau_x) .or. .not. allocated(ss%tau_y)) return
      nx = size(ss%tau_x, 1) - 1
      ny = size(ss%tau_x, 2)
      ! A placeholder-sized cover (the `use_cavity = .false.` (1,1)
      ! allocation) is not a mask — refuse it rather than mask a corner.
      if (size(cover_frac, 1) /= nx .or. size(cover_frac, 2) /= ny) return
      call ocean_surfstress_cover_impl(ss%tau_x, ss%tau_y, cover_frac, nx, ny)
      call ocean_surface_stress_refresh_mag(ss)
   end subroutine ocean_surface_stress_apply_cover

   pure subroutine ocean_surfstress_cover_impl(tau_x, tau_y, cover_frac, nx, ny)
      !! Flat `do concurrent` kernel behind `ocean_surface_stress_apply_cover`: explicit-shape
      !! dummies, integer dims first. Same rule as `top_drag_fill_face_cover_impl`, applied in place
      !! (stated once, in `rdb_ocean_top_drag`'s module docstring; kept identical by the test
      !! `cavity_cover_face_rule_matches_top_drag`).
      !!
      !!   * interior faces take the OR, `max(cover(i-1,j), cover(i,j))`, closing the calving-front
      !!     face to the wind exactly where the drag opens to it;
      !!   * RIM faces (`i = 1`, `i = nx+1`, `j = 1`, `j = ny+1`) are UNTOUCHED: a one-sided cover
      !!     would disagree with the drag and clobber a periodic `tau` ghost already wrapped by the
      !!     halo seam.
      integer, intent(in)    :: nx, ny
      real(wp), intent(inout) :: tau_x(nx + 1, ny), tau_y(nx, ny + 1)
      real(wp), intent(in)    :: cover_frac(nx, ny)
      integer :: i, j
      real(wp) :: cov
      do concurrent(j=1:ny, i=2:nx) local(cov)
         cov = max(cover_frac(i - 1, j), cover_frac(i, j))
         tau_x(i, j) = tau_x(i, j)*(1.0_wp - cov)
      end do
      do concurrent(j=2:ny, i=1:nx) local(cov)
         cov = max(cover_frac(i, j - 1), cover_frac(i, j))
         tau_y(i, j) = tau_y(i, j)*(1.0_wp - cov)
      end do
   end subroutine ocean_surfstress_cover_impl

   subroutine ocean_surface_stress_set_derived(grid, ss, cover_frac)
      !! Fill `stress_mag` from the current `tau_x`/`tau_y` (the MOM6 `set_derived_forcing_fields`
      !! analogue), the public entry point `configure_ocean_forcing` calls after the
      !! `wind_config` dispatch.  Host-side; the wind is configure-static, so one fill suffices.
      !! Not `pure`: writes into `ss`.  Call BEFORE `enter_data`, or follow with
      !! `!$acc update device(ss%stress_mag)` if already mapped.  Practically a defensive
      !! re-fill: every `set_wind_stress_*` setter already refreshes `stress_mag` in step
      !! (`ocean_surfstress_refresh_stress_mag`), so it is never stale relative to
      !! `tau_x`/`tau_y` at any call site.
      type(hgrid_t), intent(in) :: grid
         !! Kept in the public signature though the shape is taken from `tau_x`/`tau_y`; see
         !! `ocean_surfstress_refresh_stress_mag`.
      type(ocean_surface_stress_t), intent(inout) :: ss
      real(wp), intent(in), optional :: cover_frac(:, :)
         !! Ice-shelf cover fraction at cell centres (`metrics%cover_frac`).  Present: the `tau`
         !! pair is masked on every face touching a covered cell BEFORE `stress_mag` is rebuilt
         !! (`ocean_surface_stress_apply_cover`).  Absent: refresh only, byte-identical.
      ! assumed-shape-ok: configure-time / per-forcing-bracket cadence.
      if (present(cover_frac)) then
         call ocean_surface_stress_apply_cover(ss, cover_frac)
      else
         call ocean_surface_stress_refresh_mag(ss)
      end if
   end subroutine ocean_surface_stress_set_derived

   subroutine ocean_surfstress_refresh_stress_mag(this)
      !! Type-bound-facing shim behind every `set_wind_stress_*` setter: strips the polymorphic
      !! box (as `enter_data`) and delegates to `ocean_surface_stress_refresh_mag`.  Calling it
      !! inside each setter keeps `stress_mag` correct for every caller, including unit tests
      !! that build `ocean_surface_stress_t` directly.
      class(ocean_surface_stress_t), intent(inout) :: this
      select type (this)
      type is (ocean_surface_stress_t)
         call ocean_surface_stress_refresh_mag(this)
      end select
   end subroutine ocean_surfstress_refresh_stress_mag

   pure subroutine ocean_surface_stress_refresh_mag(ss)
      !! Recompute `stress_mag` from the CURRENT `tau_x`/`tau_y`, shape from the allocated arrays
      !! (the grid-free twin of `ocean_surface_stress_set_derived`). Runs where the data lives
      !! (`ocean_surfstress_derived_impl` is a plain `do concurrent`). A per-step caller pays no
      !! host round trip. Needed by the sea-ice stress coupler, which writes `tau` on the device
      !! every outer step: without the refresh KPP and EPBL would keep mixing on the configure-time
      !! wind under ice.
      type(ocean_surface_stress_t), intent(inout) :: ss
      integer :: nx, ny
      nx = size(ss%tau_x, 1) - 1
      ny = size(ss%tau_x, 2)
      call ocean_surfstress_derived_impl(ss%tau_x, ss%tau_y, ss%stress_mag, nx, ny)
      ss%has_stress_mag = .true.
   end subroutine ocean_surface_stress_refresh_mag

   pure subroutine ocean_surfstress_derived_impl(tau_x, tau_y, stress_mag, nx, ny)
      !! `stress_mag(i,j) = |tau|` at cell centres, using the same face-average op order as the
      !! inline KPP (`rdb_ocean_vmix.F90`) and EPBL (`rdb_ocean_epbl.F90`) computations it
      !! replaced, so the substitution at each call site is bit-identical.  Explicit-shape
      !! dummies, integer dims first (decl-order).
      integer, intent(in)    :: nx, ny
      real(wp), intent(in)    :: tau_x(nx + 1, ny), tau_y(nx, ny + 1)
      real(wp), intent(inout) :: stress_mag(nx, ny)
      integer :: i, j
      real(wp) :: tau_x_cell, tau_y_cell
      do concurrent(j=1:ny, i=1:nx) local(tau_x_cell, tau_y_cell)
         tau_x_cell = 0.5_wp*(tau_x(i, j) + tau_x(i + 1, j))
         tau_y_cell = 0.5_wp*(tau_y(i, j) + tau_y(i, j + 1))
         stress_mag(i, j) = sqrt(tau_x_cell*tau_x_cell + tau_y_cell*tau_y_cell)
      end do
   end subroutine ocean_surfstress_derived_impl

end module rdb_ocean_surface_stress
