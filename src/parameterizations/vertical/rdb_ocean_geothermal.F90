!! Geothermal bottom heat flux for the ocean core, the bed-side analogue of
!! `rdb_ocean_surface_flux`.  Stamps a constant `Q_geo` (W/m^2, positive into the ocean from
!! below) into the lowest massive layer (bottom-up stack: `k=1` bed).  Heat only.
!!
!! The increment to the content `h*T` (K*m) is thickness-independent,
!! `d(h*T) = Q_geo*dt/(rho0*cp)`, deposited through `rdb_conc_add_source`.  Under
!! `VCOORD_ZSTAR_FULL` the bed layer can pinch off, so the increment lands in the first layer
!! with `h_layer > h_min`, scanning up from `ms%k_bot(i,j)` (the first LIVE layer from the bed;
!! `k_bot == 1` off `z_fixed`).
module rdb_ocean_geothermal
   use rdb_constants, only: H_DIV_EPS, H_VANISHED, wp
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_surface_flux, only: SEAWATER_CP
   implicit none
   private

   public :: ocean_geothermal_t
   public :: ocean_geothermal_apply_tracers

   type :: ocean_geothermal_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.
      logical :: enable = .false.
         !! Master switch.  Default `.false.`: the kernel is a no-op.
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3), the `dt*Q_geo/(rho0*cp)` divisor.  Assigned by
         !! `configure_ocean_reference_density` from the single rho0 of record (`[ocean.ic] rho_0`
         !! -> `eos%rho0`) through its optional `geo` argument; the literal is only the
         !! pre-configure default.  Host scalar folded into `src_T`, so no device update.
      real(wp) :: cp = SEAWATER_CP
         !! Specific heat capacity (J/kg/K).
      real(wp) :: h_min = 1.0e-3_wp
         !! Thickness floor for the lowest-massive-layer scan.
      real(wp) :: q_geo_const = 0.0_wp
         !! Scalar constant bottom heat flux (W/m^2, positive into the
         !! ocean from below).  Typical geothermal ~0.05-0.1 W/m^2.
   contains
      procedure :: init => ocean_geothermal_init
      procedure :: destroy => ocean_geothermal_destroy
   end type ocean_geothermal_t

contains

   subroutine ocean_geothermal_init(this, grid)
      !! No-op shell mirroring the surface-flux init; sets `is_init`.
      class(ocean_geothermal_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      if (.false.) this%rho0 = real(grid%nx_total, wp)
      this%is_init = .true.
   end subroutine ocean_geothermal_init

   subroutine ocean_geothermal_destroy(this)
      !! No-op shell mirroring the surface-flux destroy.
      class(ocean_geothermal_t), intent(inout) :: this
      this%is_init = .false.
   end subroutine ocean_geothermal_destroy

   subroutine ocean_geothermal_apply_tracers(grid, geo, ms, dt, active)
      !! Add the geothermal bottom heat flux to the lowest massive layer, in content space:
      !! `d(h*T)/dt = Q_geo/(rho0*cp)` (K*m/s).  No-op when `geo` is absent, `.not. enable`,
      !! `q_geo_const == 0`, or no temperature tracer is registered.
      type(hgrid_t), intent(in) :: grid
      type(ocean_geothermal_t), intent(in), optional :: geo
         !! Absent: no geothermal forcing configured, no-op.
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: active
         !! Thermo-cadence gate.  Absent: runs; present and false: returns.

      integer :: nx, ny, nz, idx_T
      real(wp) :: src_T

      if (present(active)) then
         if (.not. active) return
      end if
      if (.not. present(geo)) return
      if (.not. geo%enable) return
      if (geo%q_geo_const == 0.0_wp) return
      if (.not. allocated(ms%tracers)) return

      idx_T = ms%idx_temperature
      if (idx_T <= 0) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      src_T = dt*geo%q_geo_const/(geo%rho0*geo%cp)

      ! Outer shim: `tracers(idx)%c` is dereferenced on the host (array-of-DT registry
      ! indirection blocks NVHPC device codegen).
      call apply_geothermal_src_impl(ms%tracers(idx_T)%c, &
                                     ms%heat_budget_geothermal, &
                                     ms%wet_mask, ms%h_layer, ms%k_bot, src_T, nz, &
                                     geo%h_min)
   end subroutine ocean_geothermal_apply_tracers

   pure subroutine apply_geothermal_src_impl(c, budget, wet_mask, h_layer, k_bot, src, nz, h_min)
      !! Stamp `src*wet_mask(i,j)` onto the lowest massive layer of a tracer's `c` (first `k` with
      !! `h_layer > h_min`, scanning `k = k_bot(i,j)..nz`) and mirror it into the budget
      !! contributor.  Flat impl over plain arrays.
      ! assumed-shape-ok: tracer registry outer-shim — caller host-dereferences
      ! ms%tracers(idx)%c before passing; size varies per tracer slot;
      ! called once per tracer per thermo step (per CLAUDE.md outer-shim pattern).
      real(wp), intent(inout) :: c(:, :, :)
      real(wp), intent(inout) :: budget(:, :, :)  ! assumed-shape-ok: tracer registry outer-shim; thermo cadence
      real(wp), intent(in)    :: wet_mask(:, :)  ! assumed-shape-ok: tracer registry outer-shim; thermo cadence
      real(wp), intent(in)    :: h_layer(:, :, :)  ! assumed-shape-ok: tracer registry outer-shim; thermo cadence
      integer, intent(in)     :: k_bot(:, :)  ! assumed-shape-ok: shaped like wet_mask (same caller); thermo cadence
      real(wp), intent(in)    :: src
      integer, intent(in)    :: nz
      real(wp), intent(in)    :: h_min
      integer :: i, j, nx, ny, k, k_dep
      real(wp) :: cell
      nx = size(c, 1)
      ny = size(c, 2)
      do concurrent(j=1:ny, i=1:nx) local(cell, k, k_dep)
         ! Scan up from the first live layer `k_bot`; falls back to `nz` if every layer is
         ! below the floor (deposits at the surface rather than dropping the energy).
         k_dep = nz
         do k = k_bot(i, j), nz
            if (h_layer(i, j, k) > h_min) then
               k_dep = k
               exit
            end if
         end do
         cell = src*wet_mask(i, j)
         c(i, j, k_dep) = rdb_conc_add_source(c(i, j, k_dep), h_layer(i, j, k_dep), cell)
         budget(i, j, k_dep) = budget(i, j, k_dep) + rdb_conc_accepted_source(h_layer(i, j, k_dep), cell)
      end do
   end subroutine apply_geothermal_src_impl

#include "rdb_tracer_conc.inc"

end module rdb_ocean_geothermal
