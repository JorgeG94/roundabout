!! The salinity every density evaluation reads: the salinity tracer, lightened by suspended ice.
module rdb_ocean_density_salinity
   !! Water carrying ice crystals is lighter than the water alone. With `c` the crystal mass fraction
   !! and `S` the salinity of the undisturbed parcel (ice included), the mixture has the specific volume
   !!
   !!     1/rho = (1 - c)/rho_l(S/(1 - c), T) + c/rho_ice
   !!
   !! because the salt of the frozen water stays in the liquid. To first order in `c` that is the
   !! equation of state at the DENSITY SALINITY `S_rho = S - c G(S)`, where the crystals' own buoyancy
   !! less the brine is `G = rho (rho/rho_ice - 1)/(d rho/d S) - S` at the surface freezing point. `G`
   !! is close to linear in `S`, so two constants of the run hold it (`ice_haline_fit`), and no
   !! equation of state changes, only the array it is handed.
   !!
   !! Contract: a shim that needs density or stratification calls `density_salinity(ms, s)` and
   !! passes `s`; one that needs SALT (fluxes, freezing point, budgets, double diffusion, transport)
   !! reads the tracer. Without suspended ice `s` IS the tracer: no copy, bit-identical.
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp
   use rdb_eos, only: eos_t, eos_density_derivs, eos_density_point, eos_freezing_point
   use rdb_multilayer_state, only: multilayer_state_t
   implicit none
   private

   public :: density_salinity, density_salinity_configure, density_salinity_cleanup
   public :: density_salinity_bytes, ice_haline_equivalent

   real(wp), parameter :: S_FIT(2) = [15.0_wp, 34.0_wp]
      !! Salinities at which the line through `G(S)` is exact.

   real(wp), allocatable, target, save :: s_density(:, :, :)
      !! `S_rho`, device-mapped while allocated. Rewritten by every `density_salinity` call, so it is
      !! never stale and needs no halo exchange or restart entry.

contains

   pure function ice_haline_equivalent(eos, rho_ice, s) result(g)
      !! `G(S)` of the module header: the salinity a unit mass fraction of ice takes off, 118 at 34 psu for
      !! Wright and Roquet. Taken at the surface: water compresses more than ice, so the lightening is 3%
      !! too weak at 300 m. Not finite if density ignores salinity.
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rho_ice, s
      real(wp) :: g, t_f, rho, drho_dt, drho_ds

      t_f = eos_freezing_point(eos, s, 0.0_wp)
      rho = eos_density_point(eos, t_f, s, 0.0_wp)
      call eos_density_derivs(eos, t_f, s, 0.0_wp, drho_dt, drho_ds)
      g = rho*(rho/rho_ice - 1.0_wp)/drho_ds - s
   end function ice_haline_equivalent

   pure subroutine ice_haline_fit(eos, rho_ice, g0, g1)
      !! The line `G = g0 + g1 S` through the points `S_FIT`; within 1% of `G` from 5 to 36 psu.
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rho_ice
      real(wp), intent(out) :: g0, g1
      real(wp) :: g(2)

      g(1) = ice_haline_equivalent(eos, rho_ice, S_FIT(1))
      g(2) = ice_haline_equivalent(eos, rho_ice, S_FIT(2))
      g1 = (g(2) - g(1))/(S_FIT(2) - S_FIT(1))
      g0 = g(2) - g1*S_FIT(2)
   end subroutine ice_haline_fit

   pure subroutine density_salinity_configure(ms, idx_ice, eos, rho_ice)
      !! Let the tracer at registry position `idx_ice` [kg ice / kg sea water] lighten the water.
      !! Call on the host once the equation of state has its final constants.
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: idx_ice
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rho_ice

      ms%idx_buoyant_ice = idx_ice
      call ice_haline_fit(eos, rho_ice, ms%buoyant_ice_g0, ms%buoyant_ice_g1)
   end subroutine density_salinity_configure

   subroutine density_salinity(ms, s)
      !! Point `s` at the salinity to hand to the equation of state, current with the tracers of `ms`
      !! including their ghosts. Valid until the tracers change or the next call. The caller's `ms`
      !! must be a `target` dummy, or `s` is undefined on return. Needs a registered
      !! salinity, and on a GPU a state that is already device-mapped.
      type(multilayer_state_t), intent(in), target :: ms
      real(wp), pointer, contiguous, intent(out) :: s(:, :, :)
      integer :: nx, ny, nz

      if (ms%idx_buoyant_ice <= 0) then
         s => ms%tracers(ms%idx_salinity)%c
         return
      end if
      nx = size(ms%tracers(ms%idx_salinity)%c, 1)
      ny = size(ms%tracers(ms%idx_salinity)%c, 2)
      nz = size(ms%tracers(ms%idx_salinity)%c, 3)
      call ensure_shape(nx, ny, nz)
      call density_salinity_impl(nx, ny, nz, ms%tracers(ms%idx_salinity)%c, &
                                 ms%tracers(ms%idx_buoyant_ice)%c, ms%buoyant_ice_g0, ms%buoyant_ice_g1, &
                                 s_density)
      s => s_density
   end subroutine density_salinity

   pure subroutine density_salinity_impl(nx, ny, nz, c_s, c_ice, g0, g1, s_rho)
      !! `S_rho = S - c (g0 + g1 S)`, ghosts included. Linear and unclamped: a transport undershoot
      !! (`c < 0`) keeps its sign and a non-finite value stays visible.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: c_s(nx, ny, nz), c_ice(nx, ny, nz)
      real(wp), intent(in) :: g0, g1
      real(wp), intent(inout) :: s_rho(nx, ny, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         s_rho(i, j, k) = c_s(i, j, k) - c_ice(i, j, k)*(g0 + g1*c_s(i, j, k))
      end do
   end subroutine density_salinity_impl

   subroutine ensure_shape(nx, ny, nz)
      !! Allocate and map `s_density` at the first call, or when another grid takes over.
      integer, intent(in) :: nx, ny, nz

      if (allocated(s_density)) then
         if (all(shape(s_density) == [nx, ny, nz])) return
         call density_salinity_cleanup()
      end if
      allocate (s_density(nx, ny, nz))
      !$omp target enter data map(alloc: s_density)
   end subroutine ensure_shape

   subroutine density_salinity_cleanup()
      !! Unmap and free the array (engine exit-data path); safe when never used.
      if (.not. allocated(s_density)) return
      !$omp target exit data map(delete: s_density)
      deallocate (s_density)
   end subroutine density_salinity_cleanup

   pure function density_salinity_bytes(ms) result(nbytes)
      !! Bytes of the array once in use (it is allocated by the first call), for the memory report.
      type(multilayer_state_t), intent(in) :: ms
      integer(int64) :: nbytes
      nbytes = 0_int64
      if (ms%idx_buoyant_ice <= 0) return
      nbytes = size(ms%tracers(ms%idx_salinity)%c, kind=int64)*(storage_size(0.0_wp)/8)
   end function density_salinity_bytes

end module rdb_ocean_density_salinity
