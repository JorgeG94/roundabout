!! Ideal-age tracer kernels for the ocean path.
module rdb_ocean_ideal_age
   !! Passive ideal-age tracer: interior tendency `dA/dt = 1` (s/s) at thermo cadence, surface
   !! layer held at a Dirichlet `A = A_young(t)` (0 by default). With advection and diffusion
   !! this gives the time since a parcel last touched the surface. Storage: `c_age` (s), like S/T.
   !!
   !! Call contract (`rdb_ocean_dyn.F90`, `run_stage[_split]`):
   !!   - `ocean_ideal_age_apply`: interior-aging SOURCE, once per RK2 stage, thermo-gated
   !!     (`dt = therm_dt`); the RK2 average gives one `+therm_dt` per outer step.
   !!   - `ocean_ideal_age_reset_surface`: surface Dirichlet BC, exactly ONCE per outer step,
   !!     AFTER `rk2_average`, `continuity_tracer_drain` and the ALE remap. Inside a stage the
   !!     average would halve it; before the remap it would be overwritten.
   !!
   !! Both no-op on `ms%idx_age <= 0`. Only flat arrays enter `do concurrent` (two-level
   !! derived-type indirection segfaults on the GPU).
   !!
   !! Divergences from MOM6 `ideal_age_example.F90`: units are SECONDS, not years; the reset
   !! runs after the ALE remap (a hard Dirichlet, not a relaxation).
   use rdb_safe_math, only: safe_exp
   use rdb_constants, only: H_VANISHED, H_DIV_EPS, wp
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   implicit none
   private

   public :: ocean_ideal_age_apply
   public :: ocean_ideal_age_age_step
   public :: ocean_ideal_age_reset_surface
   public :: ocean_ideal_age_reset_step
   public :: ocean_ideal_age_young_val

contains

#include "rdb_vanished_layer.inc"

   subroutine ocean_ideal_age_apply(grid, ms, dt, active)
      !! Driver-facing entry point for the interior-aging SOURCE term.  No-op on
      !! `ms%idx_age <= 0`, else delegates to `ocean_ideal_age_age_step`.  Call once per RK2
      !! stage with `dt = therm_dt` and `active = dyn%is_thermo_step()`.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: active
         !! Thermo-cadence gate.  Absent: runs; present and false: returns.

      if (present(active)) then
         if (.not. active) return
      end if
      if (ms%idx_age <= 0) return
      call ocean_ideal_age_age_step(ms%tracers(ms%idx_age)%c, ms%h_layer, &
                                    dt, grid%nx_total, grid%ny_total, ms%nz_ml)
   end subroutine ocean_ideal_age_apply

   pure subroutine ocean_ideal_age_age_step(c_age, h_layer, dt, nx, ny, nz)
      !! Interior aging, `k = 1 .. nz-1` (subsurface layers only; `k = nz` belongs to
      !! `ocean_ideal_age_reset_step`): `c_age(i,j,k) += dt`.  `dt` is the caller's `therm_dt`,
      !! a per-RK2-stage source; two stages + `rk2_average_field_3d` net one `+dt` per step.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(inout) :: c_age(nx, ny, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: dt

      integer :: i, j, k

      do concurrent(k=1:nz - 1, j=1:ny, i=1:nx)
         c_age(i, j, k) = c_age(i, j, k) + dt
      end do
   end subroutine ocean_ideal_age_age_step

   subroutine ocean_ideal_age_reset_surface(grid, ms, young_eff, active)
      !! Driver-facing entry point for the surface Dirichlet BC.  No-op on `ms%idx_age <= 0`,
      !! else delegates to `ocean_ideal_age_reset_step`.  Call exactly ONCE per outer step,
      !! after `rk2_average` and the ALE remap (see the module header).
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: young_eff
         !! Host-computed surface value (s), see `ocean_ideal_age_young_val`; computed once per
         !! outer step and passed by value (never `exp()` inside a `do concurrent` body).
      logical, intent(in), optional :: active
         !! Thermo-cadence gate.  Absent: runs; present and false: returns.

      if (present(active)) then
         if (.not. active) return
      end if
      if (ms%idx_age <= 0) return
      call ocean_ideal_age_reset_step(ms%tracers(ms%idx_age)%c, ms%h_layer, &
                                      young_eff, grid%nx_total, grid%ny_total, ms%nz_ml)
   end subroutine ocean_ideal_age_reset_surface

   pure subroutine ocean_ideal_age_reset_step(c_age, h_layer, young_eff, nx, ny, nz)
      !! Surface Dirichlet BC on the SURFACE layer only: the first LIVE layer at or below `nz`
      !! (`rdb_vl_first_live`), `nz` itself whenever the top layer is live: `c_age = young_eff`.
      !! A collapsed top layer (`h <= H_VANISHED`: rho / Lagrangian coordinates, wet/dry, an
      !! outcrop) holds no water, so resetting it would leave the real surface layer ageing.
      !! Dead layers above `k_sfc` are left untouched (they keep their last concentration and
      !! nothing reads it).  A column with no live layer resets `nz`.  `young_eff` is
      !! `A_young(t)` (s), a host scalar from `ocean_ideal_age_young_val`; the write is
      !! concentration times thickness, not a raw concentration.  Writes the full `1:nx, 1:ny`
      !! extent including ghosts/land (land `h_layer -> H_VANISHED` makes the product
      !! negligible; no kernel reads land age).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(inout) :: c_age(nx, ny, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: young_eff

      integer :: i, j, k_sfc

      do concurrent(j=1:ny, i=1:nx) local(k_sfc)
         k_sfc = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, nz)
         c_age(i, j, k_sfc) = young_eff
      end do
   end subroutine ocean_ideal_age_reset_step

   pure function ocean_ideal_age_young_val(young_val, sfc_growth_rate, t) result(young)
      !! Host-scalar evaluation of the surface-band age value `A_young(t)` (s), the surface
      !! ideal-age source of Thiele & Sarmiento (1990), with the `growth_rate == 0`
      !! short-circuit (no `exp`, no `t` dependence) that keeps the default bit-identical:
      !!   `young = young_val`                     if sfc_growth_rate == 0
      !!   `young = young_val * exp(sfc_growth_rate*t)`  otherwise
      !! (`exp` is `safe_exp`, the reproducible library).  `t` is model time (s) since run
      !! start; `young_val` (s) and `sfc_growth_rate` (1/s) are host scalars from `ocean_dyn_t`.
      !! Call once per outer step on the host, never inside a `do concurrent` body.
      real(wp), intent(in) :: young_val
      real(wp), intent(in) :: sfc_growth_rate
      real(wp), intent(in) :: t
      real(wp) :: young

      if (sfc_growth_rate == 0.0_wp) then
         young = young_val
      else
         young = young_val*safe_exp(sfc_growth_rate*t)
      end if
   end function ocean_ideal_age_young_val

#include "rdb_tracer_conc.inc"

end module rdb_ocean_ideal_age
