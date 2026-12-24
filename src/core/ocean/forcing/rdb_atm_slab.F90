!! Slab atmosphere: one well-mixed layer of air with prognostic temperature and humidity.
module rdb_atm_slab
    !! A layer of constant height `h` lies over every cell and carries a temperature `T` (K) and a
    !! specific humidity `q` (kg/kg), after Deremble, Wienders and Dewar (2013, Mon. Wea. Rev.,
    !! CheapAML):
    !!
    !!     dT/dt = H/(rho cp h) - (T - T_r)/tau
    !!     dq/dt = E/(rho h)    - (q - q_r)/tau
    !!
    !! `T_r`, `q_r` are the file `tas`/`huss`, `tau` is `relax_time`, `rho` the ideal-gas density of the
    !! slab at the file `psl`. `H` (W/m^2) and `E` (kg/m^2/s) are POSITIVE UPWARD, into the air:
    !!     H = -(sf%q_sens + ice fsens),   E = -(sf%evap + ice evap),
    !! this step's values per cell area (the ocean part already carries the open-water weight).
    !!
    !! Seam: `atm_slab_publish` runs right after `atm_state_update` and overwrites `atm%tas`/`atm%huss`, so
    !! every consumer reads the slab through the same two arrays. `atm_slab_advance` runs after the ice step.
    !!
    !! `T` stands in for `tas` as it is: no adiabatic or profile correction between the slab and the bulk
    !! reference height. Radiation, wind, pressure and precipitation stay prescribed.
    !!
    !! Not related to the "slab-atmosphere restoring filler" of `rdb_ice_atm_forcing`.
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_atm_state, only: atm_state_t
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_bulk_flux, only: BULK_CP_AIR, BULK_GAS_CONST_AIR, BULK_TVQ_AIR
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_safe_math, only: safe_exp
   implicit none
   private

   public :: atm_slab_t
   public :: atm_slab_init
   public :: atm_slab_configure
   public :: atm_slab_publish
   public :: atm_slab_advance

   type :: atm_slab_t
      !! Slab state and per-step scratch. Every array is `(nx_total, ny_total)`, allocated and
      !! mapped only when `enable`.
      logical :: enable = .false.
         !! `[ocean.atm_slab] enable`. `.false.`: every procedure below is a no-op.
      logical :: on_device = .false.
      integer :: nx_total = 0, ny_total = 0
      real(wp) :: height = 0.0_wp
         !! Layer height (m).
      real(wp) :: relax_time = 0.0_wp
         !! Relaxation time (s); 0 holds the slab at the reference.
      real(wp) :: valid = 0.0_wp
         !! 1 once `temp`/`humi` hold a state, 0 before (cold start: the first publish assigns the
         !! reference). Restart scalar, OPTIONAL on read: an older checkpoint starts the slab cold.
      real(wp), allocatable :: temp(:, :)
         !! Slab temperature (K). RESTART state.
      real(wp), allocatable :: humi(:, :)
         !! Slab specific humidity (kg/kg). RESTART state.
      real(wp), allocatable :: temp_ref(:, :), humi_ref(:, :)
         !! The file `tas`/`huss` of this step, saved before the overwrite.
      real(wp), allocatable :: active(:, :)
         !! 1 where the slab evolves: wet and not under an ice shelf. 0 elsewhere, where it holds the
         !! reference at all times (land, shelf-covered cells, ghosts).
      real(wp), allocatable :: shf(:, :)
         !! `H`, sensible heat received from the surface (W/m^2, + upward).
      real(wp), allocatable :: evap(:, :)
         !! `E`, vapour received from the surface (kg/m^2/s, + upward).
      real(wp), allocatable :: relax_heat(:, :)
         !! Heat the relaxation added this step (W/m^2, + warms the air). Diagnostic.
   contains
      procedure, non_overridable :: enter_data => atm_slab_enter_data
      procedure, non_overridable :: exit_data => atm_slab_exit_data
      procedure, non_overridable :: bytes => atm_slab_bytes
      procedure, non_overridable :: destroy => atm_slab_destroy
   end type atm_slab_t

contains

   ! ======================================================================
   ! Lifecycle
   ! ======================================================================

   subroutine atm_slab_enter_data(this)
      !! Delegates to a non-polymorphic impl so the map parent is the object itself, not the
      !! `class` descriptor box (as `bulk_forcing_enter_data`).
      class(atm_slab_t), intent(inout) :: this
      select type (this)
      type is (atm_slab_t)
         call atm_slab_enter_data_impl(this)
      class default
         error stop "atm_slab_enter_data: unmapped dynamic type"
      end select
   end subroutine atm_slab_enter_data

   subroutine atm_slab_enter_data_impl(this)
      !! Non-polymorphic body of `atm_slab_enter_data`.
      type(atm_slab_t), intent(inout) :: this
      if (.not. this%enable) return
      !$acc enter data copyin(this%temp, this%humi, this%temp_ref, this%humi_ref, this%active)
      !$acc enter data copyin(this%shf, this%evap, this%relax_heat)
      this%on_device = .true.
   end subroutine atm_slab_enter_data_impl

   subroutine atm_slab_exit_data(this)
      !! Mirror of `atm_slab_enter_data`.
      class(atm_slab_t), intent(inout) :: this
      select type (this)
      type is (atm_slab_t)
         call atm_slab_exit_data_impl(this)
      class default
         error stop "atm_slab_exit_data: unmapped dynamic type"
      end select
   end subroutine atm_slab_exit_data

   subroutine atm_slab_exit_data_impl(this)
      !! Non-polymorphic body of `atm_slab_exit_data`.
      type(atm_slab_t), intent(inout) :: this
      if (.not. this%enable) return
      if (.not. this%on_device) return
      !$acc exit data delete(this%shf, this%evap, this%relax_heat)
      !$acc exit data delete(this%temp, this%humi, this%temp_ref, this%humi_ref, this%active)
      this%on_device = .false.
   end subroutine atm_slab_exit_data_impl

   pure function atm_slab_bytes(this) result(nbytes)
      class(atm_slab_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = 0_int64
      if (.not. this%enable) return
      nbytes = arr_bytes(this%temp) + arr_bytes(this%humi) + arr_bytes(this%temp_ref) &
               + arr_bytes(this%humi_ref) + arr_bytes(this%active) + arr_bytes(this%shf) &
               + arr_bytes(this%evap) + arr_bytes(this%relax_heat)
   end function atm_slab_bytes

   subroutine atm_slab_destroy(this)
      class(atm_slab_t), intent(inout) :: this
      if (this%on_device) call this%exit_data()
      if (allocated(this%temp)) deallocate (this%temp)
      if (allocated(this%humi)) deallocate (this%humi)
      if (allocated(this%temp_ref)) deallocate (this%temp_ref)
      if (allocated(this%humi_ref)) deallocate (this%humi_ref)
      if (allocated(this%active)) deallocate (this%active)
      if (allocated(this%shf)) deallocate (this%shf)
      if (allocated(this%evap)) deallocate (this%evap)
      if (allocated(this%relax_heat)) deallocate (this%relax_heat)
      this%enable = .false.
      this%valid = 0.0_wp
      this%nx_total = 0
      this%ny_total = 0
   end subroutine atm_slab_destroy

   ! ======================================================================
   ! Setup
   ! ======================================================================

   subroutine atm_slab_init(cfg, grid, this)
      !! Allocate the slab and latch its knobs. BEFORE the restart read, so that the registry finds
      !! `temp`/`humi` allocated. A no-op when `[ocean.atm_slab] enable = false`.
      type(config_t), intent(in) :: cfg
      type(hgrid_t), intent(in) :: grid
      type(atm_slab_t), intent(inout) :: this
      integer :: nx, ny

      this%enable = cfg%ocean%atm_slab%enable
      if (.not. this%enable) return
      this%height = cfg%ocean%atm_slab%height
      this%relax_time = cfg%ocean%atm_slab%relax_time
      this%valid = 0.0_wp
      nx = grid%nx_total
      ny = grid%ny_total
      this%nx_total = nx
      this%ny_total = ny
      allocate (this%temp(nx, ny), source=0.0_wp)
      allocate (this%humi(nx, ny), source=0.0_wp)
      allocate (this%temp_ref(nx, ny), source=0.0_wp)
      allocate (this%humi_ref(nx, ny), source=0.0_wp)
      allocate (this%active(nx, ny), source=0.0_wp)
      allocate (this%shf(nx, ny), source=0.0_wp)
      allocate (this%evap(nx, ny), source=0.0_wp)
      allocate (this%relax_heat(nx, ny), source=0.0_wp)
   end subroutine atm_slab_init

   subroutine atm_slab_configure(grid, metrics, this)
      !! Host-side, once, AFTER the land mask and the shelf cover are final and BEFORE `enter_data`:
      !! which owned cells evolve.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(atm_slab_t), intent(inout) :: this
      integer :: i, j, ng

      if (.not. this%enable) return
      ng = grid%nghost
      do j = ng + 1, ng + grid%ny_phys
         do i = ng + 1, ng + grid%nx_phys
            if (metrics%wet_T(i, j) > 0.5_wp) this%active(i, j) = 1.0_wp
            if (metrics%use_cavity) then
               if (metrics%cover_frac(i, j) > 0.0_wp) this%active(i, j) = 0.0_wp
            end if
         end do
      end do
   end subroutine atm_slab_configure

   ! ======================================================================
   ! Per step
   ! ======================================================================

   subroutine atm_slab_publish(grid, atm, this)
      !! Save the file `tas`/`huss` as this step's reference and put the slab in their place. Right
      !! after `atm_state_update` (which rewrites both arrays every step), before any consumer.
      !!
      !! With `relax_time = 0`, and on the first call of a cold start, the slab is ASSIGNED this
      !! step's reference, so `atm` keeps its bits. Physical cells only: `atm_state_t` has no valid
      !! ghosts.
      type(hgrid_t), intent(in) :: grid
      type(atm_state_t), intent(inout) :: atm
      type(atm_slab_t), intent(inout) :: this
      logical :: assign_ref

      if (.not. this%enable) return
      assign_ref = this%valid < 0.5_wp .or. this%relax_time <= 0.0_wp
      call atm_slab_publish_impl(grid%nx_total, grid%ny_total, grid%nghost, grid%nx_phys, grid%ny_phys, &
                                 assign_ref, this%active, atm%tas, atm%huss, &
                                 this%temp_ref, this%humi_ref, this%temp, this%humi)
      this%valid = 1.0_wp
   end subroutine atm_slab_publish

   pure subroutine atm_slab_publish_impl(nx, ny, ng, nxp, nyp, assign_ref, active, tas, huss, &
                                         temp_ref, humi_ref, temp, humi)
      !! Kernel of `atm_slab_publish`, physical cells.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      logical, intent(in) :: assign_ref
      real(wp), intent(in) :: active(nx, ny)
      real(wp), intent(inout) :: tas(nx, ny), huss(nx, ny)
      real(wp), intent(inout) :: temp_ref(nx, ny), humi_ref(nx, ny)
      real(wp), intent(inout) :: temp(nx, ny), humi(nx, ny)
      integer :: i, j

      do concurrent(j=ng + 1:ng + nyp, i=ng + 1:ng + nxp)
         temp_ref(i, j) = tas(i, j)
         humi_ref(i, j) = huss(i, j)
         if (assign_ref .or. active(i, j) < 0.5_wp) then
            temp(i, j) = tas(i, j)
            humi(i, j) = huss(i, j)
         else
            tas(i, j) = temp(i, j)
            huss(i, j) = humi(i, j)
         end if
      end do
   end subroutine atm_slab_publish_impl

   subroutine atm_slab_advance(grid, atm, sf, dt, this, ice_fsens, ice_evap)
      !! Advance the slab by one outer step with the surface fluxes of that step. After the ice step
      !! and before `engine_step_finalize` (which replaces the flux components by their interval means
      !! at `dt_therm_ratio > 1`). The air therefore answers the surface with a lag of one step.
      type(hgrid_t), intent(in) :: grid
      type(atm_state_t), intent(in) :: atm
      type(ocean_surface_flux_t), intent(in) :: sf
      real(wp), intent(in) :: dt
      type(atm_slab_t), intent(inout) :: this
      real(wp), intent(in), optional :: ice_fsens(grid%nx_total, grid%ny_total)
         !! Sensible heat into the sea ice (W/m^2 of cell area, + DOWN), owned cells.
      real(wp), intent(in), optional :: ice_evap(grid%nx_total, grid%ny_total)
         !! Vapour onto the sea ice (kg/m^2/s of cell area, + condensation), owned cells.
      integer :: nx, ny, ng, nxp, nyp
      real(wp) :: decay

      if (.not. this%enable) return
      nx = grid%nx_total
      ny = grid%ny_total
      ng = grid%nghost
      nxp = grid%nx_phys
      nyp = grid%ny_phys

      call atm_slab_gather_impl(nx, ny, ng, nxp, nyp, this%active, sf%q_sens, sf%evap, this%shf, this%evap)
      if (present(ice_fsens) .and. present(ice_evap)) then
         call atm_slab_gather_ice_impl(nx, ny, ng, nxp, nyp, this%active, ice_fsens, ice_evap, &
                                       this%shf, this%evap)
      end if

      decay = 0.0_wp
      if (this%relax_time > 0.0_wp) decay = safe_exp(-dt/this%relax_time)
      call atm_slab_column_impl(nx, ny, ng, nxp, nyp, dt, this%height, this%relax_time <= 0.0_wp, decay, &
                                this%active, atm%psl, this%shf, this%evap, this%temp_ref, this%humi_ref, &
                                this%temp, this%humi, this%relax_heat)
   end subroutine atm_slab_advance

   pure subroutine atm_slab_gather_impl(nx, ny, ng, nxp, nyp, active, q_sens, evap_ocn, shf, evap)
      !! Upward fluxes from the open water: the signs of `q_sens` and `evap` (both + into the ocean)
      !! are reversed. 0 on cells that do not evolve.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: active(nx, ny), q_sens(nx, ny), evap_ocn(nx, ny)
      real(wp), intent(inout) :: shf(nx, ny), evap(nx, ny)
      integer :: i, j

      do concurrent(j=ng + 1:ng + nyp, i=ng + 1:ng + nxp)
         if (active(i, j) > 0.5_wp) then
            shf(i, j) = -q_sens(i, j)
            evap(i, j) = -evap_ocn(i, j)
         else
            shf(i, j) = 0.0_wp
            evap(i, j) = 0.0_wp
         end if
      end do
   end subroutine atm_slab_gather_impl

   pure subroutine atm_slab_gather_ice_impl(nx, ny, ng, nxp, nyp, active, fsens, evap_ice, shf, evap)
      !! Add the upward fluxes from the sea ice (both arguments are + downward, per cell area).
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: active(nx, ny), fsens(nx, ny), evap_ice(nx, ny)
      real(wp), intent(inout) :: shf(nx, ny), evap(nx, ny)
      integer :: i, j

      do concurrent(j=ng + 1:ng + nyp, i=ng + 1:ng + nxp)
         if (active(i, j) > 0.5_wp) then
            shf(i, j) = shf(i, j) - fsens(i, j)
            evap(i, j) = evap(i, j) - evap_ice(i, j)
         end if
      end do
   end subroutine atm_slab_gather_ice_impl

   pure subroutine atm_slab_column_impl(nx, ny, ng, nxp, nyp, dt, height, hold, decay, &
                                        active, psl, shf, evap, temp_ref, humi_ref, temp, humi, relax_heat)
      !! One column step: surface fluxes (forward Euler), then the relaxation (exact). `rho` is taken
      !! once, before the fluxes, so the heat gained is `rho cp h dT = H dt`.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: dt, height
      logical, intent(in) :: hold
         !! `relax_time = 0`: assign the reference (no arithmetic on it).
      real(wp), intent(in) :: decay
         !! `exp(-dt/tau)`, formed on the host.
      real(wp), intent(in) :: active(nx, ny), psl(nx, ny), shf(nx, ny), evap(nx, ny)
      real(wp), intent(in) :: temp_ref(nx, ny), humi_ref(nx, ny)
      real(wp), intent(inout) :: temp(nx, ny), humi(nx, ny), relax_heat(nx, ny)
      integer :: i, j
      real(wp) :: rho, mass, t_new, q_new, t_rel, q_rel

      do concurrent(j=ng + 1:ng + nyp, i=ng + 1:ng + nxp) local(rho, mass, t_new, q_new, t_rel, q_rel)
         if (active(i, j) > 0.5_wp) then
            rho = psl(i, j)/(BULK_GAS_CONST_AIR*temp(i, j)*(1.0_wp + BULK_TVQ_AIR*humi(i, j)))
            mass = rho*height
            t_new = temp(i, j) + dt*shf(i, j)/(mass*BULK_CP_AIR)
            q_new = humi(i, j) + dt*evap(i, j)/mass
            if (hold) then
               t_rel = temp_ref(i, j)
               q_rel = humi_ref(i, j)
            else
               t_rel = temp_ref(i, j) + (t_new - temp_ref(i, j))*decay
               q_rel = humi_ref(i, j) + (q_new - humi_ref(i, j))*decay
            end if
            relax_heat(i, j) = mass*BULK_CP_AIR*(t_rel - t_new)/dt
            temp(i, j) = t_rel
            humi(i, j) = q_rel
         else
            temp(i, j) = temp_ref(i, j)
            humi(i, j) = humi_ref(i, j)
            relax_heat(i, j) = 0.0_wp
         end if
      end do
   end subroutine atm_slab_column_impl

end module rdb_atm_slab
