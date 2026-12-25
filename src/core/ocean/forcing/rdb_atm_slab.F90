!! Slab atmosphere: one well-mixed layer of air with prognostic temperature and humidity.
module rdb_atm_slab
    !! A layer of constant height `h` over every cell carries a temperature `T` (K) and a specific humidity `q`
    !! (kg/kg), after Deremble, Wienders and Dewar (2013, Mon. Wea. Rev., CheapAML):
    !!
    !!     dT/dt + u.grad(T) = H/(rho cp h) + (L_v/cp) C - (T - T_r)/tau
    !!     dq/dt + u.grad(q) = E/(rho h)    - C          - (q - q_r)/tau
    !!
    !! `T_r`, `q_r` are the file `tas`/`huss`, `tau` is `relax_time`, `rho` the ideal-gas density at the file `psl`.
    !! `H` (W/m^2) and `E` (kg/m^2/s) are POSITIVE UPWARD, into the air, this step's values per cell area:
    !!     H = -(sf%q_sens + ice fsens),   E = -(sf%evap + ice evap).
    !! `C` removes what exceeds saturation over water; it is reported, not rained out onto the ocean or the ice.
    !! With `flux_reference = "file"` the forcing is `H - H_ref`, `E - E_ref` (`rdb_atm_slab_input` reads them), so
    !! flux differences alone push the slab off `T_r`, `q_r`. The wind still carries the full `T`, `q`: where they
    !! vary along the wind or in time the slab keeps an offset from the files.
    !!
    !! Seam: `atm_slab_publish` runs right after `atm_state_update` and overwrites `atm%tas`/`atm%huss`, so every
    !! consumer reads the slab there. `atm_slab_advance` runs after the ice step: fluxes, advection, condensation,
    !! relaxation. The fluxes come first because they were computed from the published air: then
    !! `E = rho C_E U (q_s - q)` cannot carry `q` past `q_s` while `C_E U dt/h < 1` (`validate_config` checks it).
    !! `q >= 0` if the file `huss` is: a flux takes at most the vapour the cell holds (`atm_slab_flux_impl`), and no
    !! later part goes below 0.
    !!
    !! `T` stands in for `tas` as it is: no adiabatic or profile correction to the bulk reference height. Radiation,
    !! wind, pressure and precipitation stay prescribed. Not the "slab-atmosphere restoring filler" of
    !! `rdb_ice_atm_forcing`.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use rdb_atm_state, only: atm_state_t
   use rdb_config, only: config_t
   use rdb_constants, only: wp, H_DIV_EPS
   use rdb_error_ring, only: fail
   use rdb_grid, only: hgrid_t
   use rdb_grid_reduce, only: grid_allreduce_max, grid_allreduce_min
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_bulk_flux, only: bulk_flux_qsat_water, BULK_CP_AIR, BULK_GAS_CONST_AIR, &
                                  BULK_LATENT_VAPORIZATION, BULK_QSAT_COEF_B, BULK_TVQ_AIR
   use rdb_ocean_fold_apply, only: ocean_fold_wrap_centre_vector_pair
   use rdb_ocean_halo, only: ocean_halo_centre
   use rdb_ocean_halo_state, only: ocean_halo_exchange_centre_field
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_status, only: OCEAN_STATUS_ERR_SETUP
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_safe_math, only: safe_exp
   implicit none
   private

   public :: atm_slab_t
   public :: atm_slab_init
   public :: atm_slab_configure
   public :: atm_slab_publish
   public :: atm_slab_advance

   real(wp), parameter, public :: ATM_SLAB_CFL = 0.5_wp
      !! Largest Courant number per direction of a sub-step at the wind `wind_max`. At 1/2 a cell with
      !! outflow or inflow through both faces of a direction still gains no new extremum.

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
      logical :: advection = .false.
         !! `[ocean.atm_slab] advection`: carry the slab with the 10 m wind.
      logical :: condensation = .false.
         !! `[ocean.atm_slab] condensation`: remove supersaturation and release its latent heat.
      real(wp) :: wind_max = 0.0_wp
         !! Wind speed (m/s) the sub-steps are sized for; a stronger wind stops the run.
      real(wp) :: dt_max = 0.0_wp
         !! Outer step (s) the sub-steps are sized for.
      integer :: n_sub = 1
         !! Advection sub-steps per outer step, fixed at configure and equal on every rank.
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
         !! reference at all times (land, shelf-covered cells, ghosts beyond the edge of the domain).
         !! Ghosts at a tile seam, a periodic edge or the fold carry their owner's value.
      real(wp), allocatable :: shf(:, :)
         !! `H`, sensible heat received from the surface (W/m^2, + upward).
      real(wp), allocatable :: evap(:, :)
         !! `E`, vapour received from the surface (kg/m^2/s, + upward).
      real(wp), allocatable :: relax_heat(:, :)
         !! Heat the relaxation added this step (W/m^2, + warms the air). Diagnostic.
      real(wp), allocatable :: cond(:, :)
         !! Water condensed this step (kg/m^2/s). Diagnostic; 0 without `condensation`.
      real(wp), allocatable :: evap_clip(:, :)
         !! Vapour (kg/m^2/s, >= 0) withheld from a downward flux that asks for more than the cell holds. Diagnostic:
         !! the slab is given `evap + evap_clip` (`evap_dep + evap_clip` with a reference).
      real(wp), allocatable :: mass(:, :)
         !! Air mass `rho h` (kg/m^2) of the published air. Scratch of `atm_slab_advance`.
      logical :: has_ref = .false.
         !! `[ocean.atm_slab] flux_reference = "file"`: the next four arrays exist.
      integer :: shf_ref_id = 0, evap_ref_id = 0
         !! Fields of the shared reader (`rdb_atm_slab_input`).
      real(wp), allocatable :: shf_ref(:, :), evap_ref(:, :)
         !! `H_ref` (W/m^2), `E_ref` (kg/m^2/s), + upward, of this step. Rebuilt from the files at the top of
         !! every step, so not restart state.
      real(wp), allocatable :: shf_dep(:, :), evap_dep(:, :)
         !! The forcing the slab is given: `H - H_ref`, `E - E_ref`; 0 where not active.
      real(wp), allocatable :: u_c(:, :), v_c(:, :)
         !! Cell-centred wind on the model axes (m/s). Advection scratch, like the next three.
      real(wp), allocatable :: uflx(:, :), vflx(:, :)
         !! Wind times face length (m^2/s): `(nx_total+1, ny_total)` and `(nx_total, ny_total+1)`; face
         !! `i` is the west (south) face of cell `i`.
      real(wp), allocatable :: work(:, :)
         !! A field between the two sweeps of a sub-step.
   contains
      procedure, non_overridable :: enter_data => atm_slab_enter_data
      procedure, non_overridable :: exit_data => atm_slab_exit_data
      procedure, non_overridable :: bytes => atm_slab_bytes
      procedure, non_overridable :: destroy => atm_slab_destroy
   end type atm_slab_t

   ! Position-independent sin/cos for the grid-angle rotation of the wind (as `rdb_ocean_bulk_forcing`).
#include "rdb_safe_math_consts.inc"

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
      !$acc enter data copyin(this%shf, this%evap, this%relax_heat, this%cond, this%evap_clip, this%mass)
      if (this%advection) then
         !$acc enter data copyin(this%u_c, this%v_c, this%uflx, this%vflx, this%work)
      end if
      if (this%has_ref) then
         !$acc enter data copyin(this%shf_ref, this%evap_ref, this%shf_dep, this%evap_dep)
      end if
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
      if (this%advection) then
         !$acc exit data delete(this%u_c, this%v_c, this%uflx, this%vflx, this%work)
      end if
      if (this%has_ref) then
         !$acc exit data delete(this%shf_ref, this%evap_ref, this%shf_dep, this%evap_dep)
      end if
      !$acc exit data delete(this%shf, this%evap, this%relax_heat, this%cond, this%evap_clip, this%mass)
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
               + arr_bytes(this%evap) + arr_bytes(this%relax_heat) + arr_bytes(this%cond) &
               + arr_bytes(this%u_c) + arr_bytes(this%v_c) + arr_bytes(this%uflx) &
               + arr_bytes(this%vflx) + arr_bytes(this%work) + arr_bytes(this%shf_ref) &
               + arr_bytes(this%evap_ref) + arr_bytes(this%shf_dep) + arr_bytes(this%evap_dep) &
               + arr_bytes(this%evap_clip) + arr_bytes(this%mass)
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
      if (allocated(this%cond)) deallocate (this%cond)
      if (allocated(this%evap_clip)) deallocate (this%evap_clip)
      if (allocated(this%mass)) deallocate (this%mass)
      if (allocated(this%u_c)) deallocate (this%u_c)
      if (allocated(this%v_c)) deallocate (this%v_c)
      if (allocated(this%uflx)) deallocate (this%uflx)
      if (allocated(this%vflx)) deallocate (this%vflx)
      if (allocated(this%work)) deallocate (this%work)
      if (allocated(this%shf_ref)) deallocate (this%shf_ref)
      if (allocated(this%evap_ref)) deallocate (this%evap_ref)
      if (allocated(this%shf_dep)) deallocate (this%shf_dep)
      if (allocated(this%evap_dep)) deallocate (this%evap_dep)
      this%has_ref = .false.
      this%advection = .false.
      this%condensation = .false.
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
      this%advection = cfg%ocean%atm_slab%advection
      this%condensation = cfg%ocean%atm_slab%condensation
      this%has_ref = trim(cfg%ocean%atm_slab%flux_reference) == "file"
      this%wind_max = cfg%ocean%atm_slab%wind_max
      this%dt_max = cfg%dt_fixed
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
      allocate (this%cond(nx, ny), source=0.0_wp)
      allocate (this%evap_clip(nx, ny), source=0.0_wp)
      allocate (this%mass(nx, ny), source=0.0_wp)
      if (this%advection) then
         allocate (this%u_c(nx, ny), source=0.0_wp)
         allocate (this%v_c(nx, ny), source=0.0_wp)
         allocate (this%uflx(nx + 1, ny), source=0.0_wp)
         allocate (this%vflx(nx, ny + 1), source=0.0_wp)
         allocate (this%work(nx, ny), source=0.0_wp)
      end if
      if (this%has_ref) then
         allocate (this%shf_ref(nx, ny), source=0.0_wp)
         allocate (this%evap_ref(nx, ny), source=0.0_wp)
         allocate (this%shf_dep(nx, ny), source=0.0_wp)
         allocate (this%evap_dep(nx, ny), source=0.0_wp)
      end if
   end subroutine atm_slab_init

   subroutine atm_slab_configure(grid, metrics, bc, rank, this)
      !! Host-side, once, AFTER the land mask, the shelf cover, the halo and the fold are set up and BEFORE
      !! `enter_data`: which cells evolve, and the number of advection sub-steps
      !! `ceiling(wind_max dt/(CFL d_min))`. `d_min` is the smallest cell area over adjacent face length of
      !! the whole domain, so the count does not depend on the decomposition. Collective with advection.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_bc_state_t), intent(in) :: bc
      integer, intent(in) :: rank
      type(atm_slab_t), intent(inout) :: this
      integer :: i, j, ng
      real(wp) :: d_loc, d_min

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
      if (.not. this%advection) return

      call ocean_halo_exchange_centre_field(this%active, grid, bc, device_resident=.false.)
      d_loc = huge(1.0_wp)
      do j = ng + 1, ng + grid%ny_phys
         do i = ng + 1, ng + grid%nx_phys
            if (this%active(i, j) < 0.5_wp) cycle
            d_loc = min(d_loc, metrics%areaT(i, j)/max(metrics%dyCu(i, j), metrics%dyCu(i + 1, j), &
                                                       metrics%dxCv(i, j), metrics%dxCv(i, j + 1)))
         end do
      end do
      call grid_allreduce_min(grid, d_loc, d_min)
      this%n_sub = max(1, ceiling(this%wind_max*this%dt_max/(ATM_SLAB_CFL*d_min)))
      if (rank == 0) then
         call logger%info("Slab atmosphere: "//to_string(this%n_sub)//" advection sub-step(s) per outer step "// &
                          "(wind_max = "//to_string(this%wind_max)//" m/s, narrowest cell "// &
                          to_string(d_min)//" m)")
      end if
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

   subroutine atm_slab_advance(grid, metrics, bc, atm, sf, dt, this, ice_fsens, ice_evap, ierr)
      !! Advance the slab by one outer step with the surface fluxes of that step. After the ice step
      !! and before `engine_step_finalize` (which replaces the flux components by their interval means
      !! at `dt_therm_ratio > 1`). The air therefore answers the surface with a lag of one step.
      !!
      !! Order: surface fluxes, advection, condensation, relaxation (module header). With `relax_time = 0` the
      !! result is the reference, so the advection is skipped. Collective with advection.
      !! `shf` and `evap` always hold the full fluxes; with `has_ref` the slab is given `shf_dep`, `evap_dep`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_bc_state_t), intent(in) :: bc
      type(atm_state_t), intent(in) :: atm
      type(ocean_surface_flux_t), intent(in) :: sf
      real(wp), intent(in) :: dt
      type(atm_slab_t), intent(inout) :: this
      real(wp), intent(in), optional :: ice_fsens(grid%nx_total, grid%ny_total)
         !! Sensible heat into the sea ice (W/m^2 of cell area, + DOWN), owned cells.
      real(wp), intent(in), optional :: ice_evap(grid%nx_total, grid%ny_total)
         !! Vapour onto the sea ice (kg/m^2/s of cell area, + condensation), owned cells.
      integer, intent(out), optional :: ierr
         !! `OCEAN_STATUS_ERR_SETUP`, on every rank, when the wind exceeds `wind_max` anywhere or `dt` the
         !! configured step; the slab is then unchanged. Absent: `error stop`.
      integer :: nx, ny, ng, nxp, nyp
      logical :: ok, moves
      real(wp) :: decay

      if (present(ierr)) ierr = 0
      if (.not. this%enable) return
      nx = grid%nx_total
      ny = grid%ny_total
      ng = grid%nghost
      nxp = grid%nx_phys
      nyp = grid%ny_phys

      moves = this%advection .and. this%relax_time > 0.0_wp
      if (moves) then      ! before anything changes: a refused step leaves the slab alone
         call atm_slab_wind(grid, metrics, bc, atm, dt, this, ok, ierr)
         if (.not. ok) return
      end if

      call atm_slab_gather_impl(nx, ny, ng, nxp, nyp, this%active, sf%q_sens, sf%evap, this%shf, this%evap)
      if (present(ice_fsens) .and. present(ice_evap)) then
         call atm_slab_gather_ice_impl(nx, ny, ng, nxp, nyp, this%active, ice_fsens, ice_evap, &
                                       this%shf, this%evap)
      end if

      if (this%has_ref) then
         call atm_slab_depart_impl(nx, ny, ng, nxp, nyp, this%active, this%shf, this%evap, &
                                   this%shf_ref, this%evap_ref, this%shf_dep, this%evap_dep)
         call atm_slab_flux_impl(nx, ny, ng, nxp, nyp, dt, this%height, this%active, atm%psl, this%shf_dep, &
                                 this%evap_dep, this%temp, this%humi, this%mass, this%evap_clip)
      else
         call atm_slab_flux_impl(nx, ny, ng, nxp, nyp, dt, this%height, this%active, atm%psl, this%shf, &
                                 this%evap, this%temp, this%humi, this%mass, this%evap_clip)
      end if

      if (moves) call atm_slab_advect(grid, metrics, bc, dt, this)

      decay = 0.0_wp
      if (this%relax_time > 0.0_wp) decay = safe_exp(-dt/this%relax_time)
      call atm_slab_column_impl(nx, ny, ng, nxp, nyp, dt, this%relax_time <= 0.0_wp, decay, this%condensation, &
                                this%active, atm%psl, this%mass, this%temp_ref, this%humi_ref, &
                                this%temp, this%humi, this%relax_heat, this%cond)
   end subroutine atm_slab_advance

   ! ======================================================================
   ! Advection
   ! ======================================================================

   subroutine atm_slab_wind(grid, metrics, bc, atm, dt, this, ok, ierr)
      !! The face winds of this step (`uflx`, `vflx`), after the check that the sub-steps were sized for this wind
      !! and this step. `ok = .false.`, on every rank, when they were not.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_bc_state_t), intent(in) :: bc
      type(atm_state_t), intent(in) :: atm
      real(wp), intent(in) :: dt
      type(atm_slab_t), intent(inout) :: this
      logical, intent(out) :: ok
      integer, intent(out), optional :: ierr
      integer :: nx, ny, ng, nxp, nyp
      real(wp) :: speed_loc, speed

      if (present(ierr)) ierr = 0
      ok = .false.
      nx = grid%nx_total
      ny = grid%ny_total
      ng = grid%nghost
      nxp = grid%nx_phys
      nyp = grid%ny_phys

      if (dt > this%dt_max*(1.0_wp + 1.0e-9_wp)) then
         call fail("[ocean.atm_slab] an outer step of "//to_string(dt)//" s is longer than [time] dt_fixed = "// &
                   to_string(this%dt_max)//" s, which the advection sub-steps were sized for", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      call atm_slab_wind_centre_impl(nx, ny, ng, nxp, nyp, metrics%angle_dx, atm%uas, atm%vas, this%u_c, this%v_c)
      speed_loc = atm_slab_max_speed(nx, ny, ng, nxp, nyp, this%u_c, this%v_c)
      call grid_allreduce_max(grid, speed_loc, speed)
      ! The reduced value is the same on every rank, so every rank stops (or none).
      if (.not. (speed <= this%wind_max)) then
         call fail("[ocean.atm_slab] the 10 m wind reaches "//to_string(speed)//" m/s, above wind_max = "// &
                   to_string(this%wind_max)//" m/s (or it is not finite): the advection sub-steps are sized "// &
                   "for wind_max; raise it, or correct the wind files", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      call ocean_halo_centre(this%u_c)
      call ocean_halo_centre(this%v_c)
      call ocean_fold_wrap_centre_vector_pair(grid, bc, this%u_c, this%v_c)
      call atm_slab_transport_impl(nx, ny, metrics%dyCu, metrics%dxCv, this%u_c, this%v_c, this%uflx, this%vflx)
      ok = .true.
   end subroutine atm_slab_wind

   subroutine atm_slab_advect(grid, metrics, bc, dt, this)
      !! Carry `temp` and `humi` with the wind of this step (`atm_slab_wind`), held over the `n_sub` sub-steps.
      !!
      !! `ds/dt = -(div(U s) - s div(U))/A` with `U` the face wind times the face length: a constant field stays
      !! constant to the bit under any wind. Each sub-step is an x and a y sweep, their order alternating with
      !! the sub-step index, of the van Leer limited, time-centred face value (`atm_slab_face_value`): second
      !! order on smooth fields, and no new extremum at a Courant number of at most 1/2 per direction.
      !! It conserves the sum over cells exactly only when the wind is uniform along the grid lines.
      !!
      !! The first sweep also covers two ghost lines on either side, so one centre exchange per field and
      !! sub-step is enough. Ghosts beyond the edge of the domain hold the reference of the nearest owned cell.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(in) :: dt
      type(atm_slab_t), intent(inout) :: this
      integer :: isub
      real(wp) :: dt_sub

      call atm_slab_extend_impl(grid%nx_total, grid%ny_total, grid%nghost, grid%nx_phys, grid%ny_phys, &
                                this%temp_ref, this%temp)
      call atm_slab_extend_impl(grid%nx_total, grid%ny_total, grid%nghost, grid%nx_phys, grid%ny_phys, &
                                this%humi_ref, this%humi)
      dt_sub = dt/real(this%n_sub, wp)
      do isub = 1, this%n_sub
         call ocean_halo_exchange_centre_field(this%temp, grid, bc)
         call ocean_halo_exchange_centre_field(this%humi, grid, bc)
         call atm_slab_sweeps(grid, metrics, dt_sub, mod(isub, 2) == 1, this%active, this%uflx, this%vflx, &
                              this%work, this%temp)
         call atm_slab_sweeps(grid, metrics, dt_sub, mod(isub, 2) == 1, this%active, this%uflx, this%vflx, &
                              this%work, this%humi)
      end do
   end subroutine atm_slab_advect

   subroutine atm_slab_sweeps(grid, metrics, dt, x_first, active, uflx, vflx, work, s)
      !! One sub-step of one field: two one-dimensional sweeps, out of place through `work`. The first
      !! covers two ghost lines on each side across its direction, the second the owned cells.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      real(wp), intent(in) :: dt
      logical, intent(in) :: x_first
      real(wp), intent(in) :: active(grid%nx_total, grid%ny_total)
      real(wp), intent(in) :: uflx(grid%nx_total + 1, grid%ny_total), vflx(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(inout) :: work(grid%nx_total, grid%ny_total), s(grid%nx_total, grid%ny_total)
      integer :: nx, ny, i1, i2, j1, j2

      nx = grid%nx_total
      ny = grid%ny_total
      i1 = grid%nghost + 1
      i2 = grid%nghost + grid%nx_phys
      j1 = grid%nghost + 1
      j2 = grid%nghost + grid%ny_phys
      if (x_first) then
         call atm_slab_sweep_x_impl(nx, ny, i1, i2, j1 - 2, j2 + 2, dt, metrics%areaT, active, uflx, s, work)
         call atm_slab_sweep_y_impl(nx, ny, i1, i2, j1, j2, dt, metrics%areaT, active, vflx, work, s)
      else
         call atm_slab_sweep_y_impl(nx, ny, i1 - 2, i2 + 2, j1, j2, dt, metrics%areaT, active, vflx, s, work)
         call atm_slab_sweep_x_impl(nx, ny, i1, i2, j1, j2, dt, metrics%areaT, active, uflx, work, s)
      end if
   end subroutine atm_slab_sweeps

   pure subroutine atm_slab_wind_centre_impl(nx, ny, ng, nxp, nyp, angle_dx, uas, vas, u_c, v_c)
      !! The 10 m wind rotated to the model axes (the rotation of `bulk_forcing_core_impl`). `atm_state_t` has
      !! no valid ghosts, so each ghost takes the nearest physical cell; the exchange then overwrites the
      !! ghosts that have an owner.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: angle_dx(nx, ny), uas(nx, ny), vas(nx, ny)
      real(wp), intent(inout) :: u_c(nx, ny), v_c(nx, ny)
      integer :: i, j, ip, jp
      real(wp) :: cos_a, sin_a

      do concurrent(j=1:ny, i=1:nx) local(ip, jp, cos_a, sin_a)
         ip = min(max(i, ng + 1), ng + nxp)
         jp = min(max(j, ng + 1), ng + nyp)
         cos_a = rdb_sm_cos(angle_dx(ip, jp))
         sin_a = rdb_sm_sin(angle_dx(ip, jp))
         u_c(i, j) = cos_a*uas(ip, jp) + sin_a*vas(ip, jp)
         v_c(i, j) = -sin_a*uas(ip, jp) + cos_a*vas(ip, jp)
      end do
   end subroutine atm_slab_wind_centre_impl

   function atm_slab_max_speed(nx, ny, ng, nxp, nyp, u_c, v_c) result(speed)
      !! Largest wind speed over the physical cells of this rank; larger than any bound when one is not
      !! finite (a plain `max` would drop a NaN).
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: u_c(nx, ny), v_c(nx, ny)
      real(wp) :: speed, w
      integer :: i, j

      speed = 0.0_wp
      !$acc parallel loop collapse(2) reduction(max:speed) private(w) present(u_c, v_c)
      do j = ng + 1, ng + nyp
         do i = ng + 1, ng + nxp
            w = u_c(i, j)*u_c(i, j) + v_c(i, j)*v_c(i, j)
            if (.not. ieee_is_finite(w)) w = huge(w)
            speed = max(speed, sqrt(w))
         end do
      end do
   end function atm_slab_max_speed

   pure subroutine atm_slab_extend_impl(nx, ny, ng, nxp, nyp, src, dst)
      !! Ghosts of `dst` = `src` at the nearest physical cell; the physical cells of `dst` keep their value.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: src(nx, ny)
      real(wp), intent(inout) :: dst(nx, ny)
      integer :: i, j, ip, jp

      do concurrent(j=1:ny, i=1:nx) local(ip, jp)
         ip = min(max(i, ng + 1), ng + nxp)
         jp = min(max(j, ng + 1), ng + nyp)
         if (ip /= i .or. jp /= j) dst(i, j) = src(ip, jp)
      end do
   end subroutine atm_slab_extend_impl

   pure subroutine atm_slab_transport_impl(nx, ny, dy_u, dx_v, u_c, v_c, uflx, vflx)
      !! Face wind (mean of the two cells) times the full face length: the air crosses the coast, so no land
      !! mask. The outermost faces have one neighbour in the array and are not used.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: dy_u(nx + 1, ny), dx_v(nx, ny + 1), u_c(nx, ny), v_c(nx, ny)
      real(wp), intent(inout) :: uflx(nx + 1, ny), vflx(nx, ny + 1)
      integer :: i, j

      do concurrent(j=1:ny, i=2:nx)
         uflx(i, j) = 0.5_wp*(u_c(i - 1, j) + u_c(i, j))*dy_u(i, j)
      end do
      do concurrent(j=2:ny, i=1:nx)
         vflx(i, j) = 0.5_wp*(v_c(i, j - 1) + v_c(i, j))*dx_v(i, j)
      end do
   end subroutine atm_slab_transport_impl

   pure function atm_slab_face_value(s_up2, s_up, s_dn, swept, area_up) result(s_face)
      !! Time-mean value crossing a face over a step: the upwind cell plus `(1 - c)/2` of its van Leer (1974)
      !! limited difference, 0 at an extremum, with `c = swept/area_up` its Courant number (taken as 1 at
      !! most: an upwind land cell may be smaller than the sub-steps were sized for). The arguments follow
      !! the wind, so a mirrored field gives the same bits.
      !$acc routine seq
      real(wp), intent(in) :: s_up2, s_up, s_dn
      real(wp), intent(in) :: swept
         !! Area crossing the face in the step, `|U| dt`.
      real(wp), intent(in) :: area_up
      real(wp) :: s_face, d_up, d_dn, cour

      d_up = s_up - s_up2
      d_dn = s_dn - s_up
      cour = min(1.0_wp, swept/max(area_up, H_DIV_EPS))
      s_face = s_up
      if (d_up*d_dn > 0.0_wp) s_face = s_up + (1.0_wp - cour)*d_up*d_dn/(d_up + d_dn)
   end function atm_slab_face_value

   pure subroutine atm_slab_sweep_x_impl(nx, ny, i1, i2, j1, j2, dt, area, active, uflx, src, dst)
      !! `dst = src - dt/A [U_e (s_e - s) - U_w (s_w - s)]` on `(i1:i2, j1:j2)`; a copy where not active.
      !! Reads `src` two cells to either side in x.
      integer, intent(in) :: nx, ny, i1, i2, j1, j2
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: area(nx, ny), active(nx, ny), uflx(nx + 1, ny), src(nx, ny)
      real(wp), intent(inout) :: dst(nx, ny)
      integer :: i, j
      real(wp) :: s_w, s_e

      do concurrent(j=j1:j2, i=i1:i2) local(s_w, s_e)
         if (active(i, j) > 0.5_wp) then
            if (uflx(i, j) >= 0.0_wp) then
               s_w = atm_slab_face_value(src(i - 2, j), src(i - 1, j), src(i, j), uflx(i, j)*dt, area(i - 1, j))
            else
               s_w = atm_slab_face_value(src(i + 1, j), src(i, j), src(i - 1, j), -uflx(i, j)*dt, area(i, j))
            end if
            if (uflx(i + 1, j) >= 0.0_wp) then
               s_e = atm_slab_face_value(src(i - 1, j), src(i, j), src(i + 1, j), uflx(i + 1, j)*dt, area(i, j))
            else
               s_e = atm_slab_face_value(src(i + 2, j), src(i + 1, j), src(i, j), -uflx(i + 1, j)*dt, area(i + 1, j))
            end if
            dst(i, j) = src(i, j) - dt/area(i, j)*(uflx(i + 1, j)*(s_e - src(i, j)) - uflx(i, j)*(s_w - src(i, j)))
         else
            dst(i, j) = src(i, j)
         end if
      end do
   end subroutine atm_slab_sweep_x_impl

   pure subroutine atm_slab_sweep_y_impl(nx, ny, i1, i2, j1, j2, dt, area, active, vflx, src, dst)
      !! The y twin of `atm_slab_sweep_x_impl`.
      integer, intent(in) :: nx, ny, i1, i2, j1, j2
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: area(nx, ny), active(nx, ny), vflx(nx, ny + 1), src(nx, ny)
      real(wp), intent(inout) :: dst(nx, ny)
      integer :: i, j
      real(wp) :: s_s, s_n

      do concurrent(j=j1:j2, i=i1:i2) local(s_s, s_n)
         if (active(i, j) > 0.5_wp) then
            if (vflx(i, j) >= 0.0_wp) then
               s_s = atm_slab_face_value(src(i, j - 2), src(i, j - 1), src(i, j), vflx(i, j)*dt, area(i, j - 1))
            else
               s_s = atm_slab_face_value(src(i, j + 1), src(i, j), src(i, j - 1), -vflx(i, j)*dt, area(i, j))
            end if
            if (vflx(i, j + 1) >= 0.0_wp) then
               s_n = atm_slab_face_value(src(i, j - 1), src(i, j), src(i, j + 1), vflx(i, j + 1)*dt, area(i, j))
            else
               s_n = atm_slab_face_value(src(i, j + 2), src(i, j + 1), src(i, j), -vflx(i, j + 1)*dt, area(i, j + 1))
            end if
            dst(i, j) = src(i, j) - dt/area(i, j)*(vflx(i, j + 1)*(s_n - src(i, j)) - vflx(i, j)*(s_s - src(i, j)))
         else
            dst(i, j) = src(i, j)
         end if
      end do
   end subroutine atm_slab_sweep_y_impl

   ! ======================================================================
   ! Column
   ! ======================================================================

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

   pure subroutine atm_slab_depart_impl(nx, ny, ng, nxp, nyp, active, shf, evap, shf_ref, evap_ref, shf_dep, evap_dep)
      !! Flux received minus the reference; 0 on cells that do not evolve, where the reference is not read.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: active(nx, ny), shf(nx, ny), evap(nx, ny), shf_ref(nx, ny), evap_ref(nx, ny)
      real(wp), intent(inout) :: shf_dep(nx, ny), evap_dep(nx, ny)
      integer :: i, j

      do concurrent(j=ng + 1:ng + nyp, i=ng + 1:ng + nxp)
         if (active(i, j) > 0.5_wp) then
            shf_dep(i, j) = shf(i, j) - shf_ref(i, j)
            evap_dep(i, j) = evap(i, j) - evap_ref(i, j)
         else
            shf_dep(i, j) = 0.0_wp
            evap_dep(i, j) = 0.0_wp
         end if
      end do
   end subroutine atm_slab_depart_impl

   pure subroutine atm_slab_flux_impl(nx, ny, ng, nxp, nyp, dt, height, active, psl, shf, evap, temp, humi, &
                                      mass, evap_clip)
      !! Surface fluxes or their departures, forward Euler. `mass = rho h` is that of the air before them, so the
      !! heat gained is `mass cp dT = H dt`. A downward vapour flux takes at most what the cell holds; the rest is
      !! `evap_clip`. That acts almost only on `E - E_ref`, which knows nothing of `q`: a calm hour under a windy
      !! daily mean asks cold air for more than it has. A NaN is not caught here: it must stay visible.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: dt, height
      real(wp), intent(in) :: active(nx, ny), psl(nx, ny), shf(nx, ny), evap(nx, ny)
      real(wp), intent(inout) :: temp(nx, ny), humi(nx, ny), mass(nx, ny), evap_clip(nx, ny)
      integer :: i, j
      real(wp) :: rho, q_new

      do concurrent(j=ng + 1:ng + nyp, i=ng + 1:ng + nxp) local(rho, q_new)
         evap_clip(i, j) = 0.0_wp
         if (active(i, j) > 0.5_wp) then
            rho = psl(i, j)/(BULK_GAS_CONST_AIR*temp(i, j)*(1.0_wp + BULK_TVQ_AIR*humi(i, j)))
            mass(i, j) = rho*height
            temp(i, j) = temp(i, j) + dt*shf(i, j)/(mass(i, j)*BULK_CP_AIR)
            q_new = humi(i, j) + dt*evap(i, j)/mass(i, j)
            if (q_new < 0.0_wp) then
               evap_clip(i, j) = -q_new*mass(i, j)/dt
               q_new = 0.0_wp
            end if
            humi(i, j) = q_new
         end if
      end do
   end subroutine atm_slab_flux_impl

   pure subroutine atm_slab_column_impl(nx, ny, ng, nxp, nyp, dt, hold, decay, condensation, active, psl, mass, &
                                        temp_ref, humi_ref, temp, humi, relax_heat, cond)
      !! Condensation, then the relaxation (exact).
      !!
      !! Condensation is one linearised step, `dq = (q - q_s)/(1 + (L_v/cp) dq_s/dT)`, warming the air by
      !! `(L_v/cp) dq`; over water at every temperature. `q_s(T)` is convex, so the step lands on or slightly
      !! below saturation; only the change of `rho` with humidity can leave it above, by less than `0.61 q_s dq`.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: dt
      logical, intent(in) :: hold
         !! `relax_time = 0`: assign the reference (no arithmetic on it).
      real(wp), intent(in) :: decay
         !! `exp(-dt/tau)`, formed on the host.
      logical, intent(in) :: condensation
      real(wp), intent(in) :: active(nx, ny), psl(nx, ny), mass(nx, ny)
      real(wp), intent(in) :: temp_ref(nx, ny), humi_ref(nx, ny)
      real(wp), intent(inout) :: temp(nx, ny), humi(nx, ny), relax_heat(nx, ny), cond(nx, ny)
      integer :: i, j
      real(wp) :: rho, t_new, q_new, t_rel, q_rel, q_sat, dq

      do concurrent(j=ng + 1:ng + nyp, i=ng + 1:ng + nxp) &
         local(rho, t_new, q_new, t_rel, q_rel, q_sat, dq)
         if (active(i, j) > 0.5_wp) then
            t_new = temp(i, j)
            q_new = humi(i, j)
            dq = 0.0_wp
            if (condensation) then
               rho = psl(i, j)/(BULK_GAS_CONST_AIR*t_new*(1.0_wp + BULK_TVQ_AIR*q_new))
               q_sat = bulk_flux_qsat_water(t_new, rho)
               if (q_new > q_sat) then
                  dq = (q_new - q_sat)/(1.0_wp + (BULK_LATENT_VAPORIZATION/BULK_CP_AIR)*q_sat* &
                                        (BULK_QSAT_COEF_B/t_new + 1.0_wp)/t_new)
                  q_new = q_new - dq
                  t_new = t_new + (BULK_LATENT_VAPORIZATION/BULK_CP_AIR)*dq
               end if
            end if
            cond(i, j) = mass(i, j)*dq/dt
            if (hold) then
               t_rel = temp_ref(i, j)
               q_rel = humi_ref(i, j)
            else
               t_rel = temp_ref(i, j) + (t_new - temp_ref(i, j))*decay
               q_rel = humi_ref(i, j) + (q_new - humi_ref(i, j))*decay
            end if
            relax_heat(i, j) = mass(i, j)*BULK_CP_AIR*(t_rel - t_new)/dt
            temp(i, j) = t_rel
            humi(i, j) = q_rel
         else
            temp(i, j) = temp_ref(i, j)
            humi(i, j) = humi_ref(i, j)
            relax_heat(i, j) = 0.0_wp
            cond(i, j) = 0.0_wp
         end if
      end do
   end subroutine atm_slab_column_impl

#include "rdb_safe_math_core.inc"

#include "rdb_safe_math_trig.inc"

end module rdb_atm_slab
