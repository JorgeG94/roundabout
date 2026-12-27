!! Fills of the diagnostics that carry MOM6 names and definitions (the ACCESS-OM3 output list).
module rdb_ocean_diag_mom6
   !! Every fill is a pure function of the current state, on the device, for the catalog entries of
   !! `rdb_ocean_diag_derived`. Names, units and signs are those of MOM6's `register_diag_field`
   !! calls (ACCESS-NRI/MOM6 2026.11); where the two models differ, the fill's docstring says how.
   !!
   !! **Kept from a kernel.** A quantity that exists only inside a kernel is stored by the slot that
   !! computes it, in an array `request_mom6_storage` allocates when the diagnostic is registered. It
   !! holds the last evaluation of the step.
   !!
   !! **No water.** A field of the water column is NaN on land (`wet_T`) and on vanished layers. A
   !! surface flux or a face field is zero there.
   !!
   !! **Water flux.** With `dt_therm_ratio > 1` the water components are read from the copy taken when
   !! the surface flux was assembled (`surface_flux%diag_water`), which is what the ocean spends.
   !!
   !! **Interfaces.** An interface field gives layer `k` its BOTTOM interface, as `Kd_interface` does;
   !! the free surface is dropped.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use, intrinsic :: iso_fortran_env, only: int64, real64
   use rdb_constants, only: wp, GRAVITY, H_VANISHED
   use rdb_continuity, only: advection_diag_request
   use rdb_efp, only: efp_t, EFP_DIGITS, efp_carry, efp_to_real, efp_decompose_impl
   use rdb_eos, only: eos_t, eos_density_point, TS_CONS_ABS
   use rdb_halo, only: halo_allreduce_efp_list
   use rdb_ocean_density_salinity, only: density_salinity
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ocean_surface_flux_diag, only: surface_flux_diag_water_plane, SFW_LPREC, SFW_FPREC, SFW_EVAP, &
                                          SFW_LRUNOFF, SFW_FRUNOFF, SFW_VPREC, SFW_ICE_MELT, &
                                          SFW_HEAT_LPREC, SFW_HEAT_FPREC
   use rdb_ocean_vmix, only: vmix_background_kt
   use rdb_teos10_convert, only: pt_from_ct
   implicit none
   private

   public :: fill_tob, fill_pbo, fill_pso, fill_speed, fill_zos, fill_zossq
   public :: fill_rhopot0, fill_rhopot2, fill_e
   public :: fill_difvso, fill_kd_bkgnd, fill_meke_ku, fill_kv_bbl_u, fill_kv_bbl_v
   public :: fill_chl_opac, fill_sw_pen
   public :: fill_friver, fill_ficeberg, fill_fsitherm, fill_precip
   public :: fill_net_massin, fill_net_massout, fill_massin_flux, fill_massout_flux
   public :: fill_hfrainds, fill_hfrunoffds
   public :: fill_umo_2d, fill_vmo_2d
   public :: fill_khh, fill_ahh, fill_kv_u, fill_kv_v, fill_taux_bot, fill_tauy_bot
   public :: fill_mstar, fill_mstar_lt, fill_kd_itidal_work, fill_rsdoabsorb
   public :: fill_t_adx_2d, fill_t_ady_2d, fill_t_diffx_2d, fill_t_diffy_2d
   public :: fill_t_varprod_adv, fill_s_varprod_adv, fill_t_varprod_remap, fill_s_varprod_remap
   public :: request_mom6_storage

   real(wp), parameter :: P_2000DBAR = 2.0e7_wp
      !! Reference pressure of `rhopot2` (Pa).
   integer, parameter :: MASS_IN = 1, MASS_OUT = -1
      !! Side of the fresh-water balance `mass_side_impl` adds up.

contains

#include "rdb_vanished_layer.inc"

   ! ------------------------------------------------------------------
   ! Water column
   ! ------------------------------------------------------------------

   subroutine fill_tob(state_handle, buf)
      !! Potential temperature of the deepest live layer (degC), converted from conservative
      !! temperature when the model carries it.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call tob_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), state%multilayer%nz_ml, state%multilayer%h_layer, &
          state%multilayer%tracers(state%multilayer%idx_temperature)%c, state%multilayer%tracers(state%multilayer%idx_salinity)%c, &
                       state%eos%ts_convention == TS_CONS_ABS, &
                       state%metrics%wet_T, ieee_value(0.0_wp, ieee_quiet_nan), buf)
      end select
   end subroutine fill_tob

   pure subroutine tob_impl(nx, ny, nz, h, t, s, cons, wet, qnan, buf)
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: wet(nx, ny)
      real(wp), intent(in) :: h(nx, ny, nz), t(nx, ny, nz), s(nx, ny, nz)
      logical, intent(in) :: cons
      real(wp), intent(in) :: qnan
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j, k
      do concurrent(j=1:ny, i=1:nx) local(k)
         k = rdb_vl_first_live_up(nx, ny, nz, h, i, j, 1)
         if (wet(i, j) <= 0.0_wp .or. .not. rdb_vl_is_live(h(i, j, k))) then
            buf(i, j, 1) = qnan
         else if (cons) then
            buf(i, j, 1) = pt_from_ct(s(i, j, k), t(i, j, k))
         else
            buf(i, j, 1) = t(i, j, k)
         end if
      end do
   end subroutine tob_impl

   subroutine fill_pbo(state_handle, buf)
      !! Pressure at the sea floor (Pa): the surface load plus the weight of the water at its in-situ
      !! density. As in MOM6 the density is taken at the Boussinesq pressure `rho0 g z`, here at the
      !! middle of each layer. An ice shelf's own weight is not included.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call pbo_compute(state, buf)
      end select
   end subroutine fill_pbo

   subroutine pbo_compute(state, buf)
      type(ocean_state_t), intent(in), target :: state
      real(wp), intent(inout) :: buf(:, :, :)
      real(wp), pointer, contiguous :: s_rho(:, :, :)
      call density_salinity(state%multilayer, s_rho)
      call pbo_impl(size(buf, 1), size(buf, 2), state%multilayer%nz_ml, state%multilayer%h_layer, &
                    state%multilayer%tracers(state%multilayer%idx_temperature)%c, s_rho, state%eos, &
                    state%metrics%wet_T, ieee_value(0.0_wp, ieee_quiet_nan), buf, state%surface_flux%p_surf)
   end subroutine pbo_compute

   pure subroutine pbo_impl(nx, ny, nz, h, t, s, eos, wet, qnan, buf, p_surf)
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: wet(nx, ny)
      real(wp), intent(in) :: h(nx, ny, nz), t(nx, ny, nz), s(nx, ny, nz)
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: qnan
      real(wp), intent(inout) :: buf(nx, ny, 1)
      real(wp), intent(in), optional :: p_surf(nx, ny)
         !! Surface load (Pa); absent (not allocated) in a run without surface fluxes: no load.
      integer :: i, j, k
      real(wp) :: z, mass
      do concurrent(j=1:ny, i=1:nx) local(k, z, mass)
         z = 0.0_wp
         mass = 0.0_wp
         do k = nz, 1, -1
            if (.not. rdb_vl_is_live(h(i, j, k))) cycle
            mass = mass + h(i, j, k)*eos_density_point(eos, t(i, j, k), s(i, j, k), &
                                                       eos%rho0*GRAVITY*(z + 0.5_wp*h(i, j, k)))
            z = z + h(i, j, k)
         end do
         if (wet(i, j) > 0.0_wp .and. z > 0.0_wp) then
            buf(i, j, 1) = GRAVITY*mass
            if (present(p_surf)) buf(i, j, 1) = p_surf(i, j) + GRAVITY*mass
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine pbo_impl

   subroutine fill_speed(state_handle, buf)
      !! Speed of the first live layer at the T cell (m/s), the mean of the squares on the two faces
      !! each way.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call speed_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), state%multilayer%nz_ml, state%multilayer%h_layer, state%multilayer%k_top, &
                         state%multilayer%u_face_x_layer, state%multilayer%v_face_y_layer, &
                         state%metrics%wet_T, ieee_value(0.0_wp, ieee_quiet_nan), buf)
      end select
   end subroutine fill_speed

   pure subroutine speed_impl(nx, ny, nz, h, k_top, u, v, wet, qnan, buf)
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: wet(nx, ny)
      real(wp), intent(in) :: h(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: u(nx + 1, ny, nz), v(nx, ny + 1, nz)
      real(wp), intent(in) :: qnan
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j, k
      do concurrent(j=1:ny, i=1:nx) local(k)
         k = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
         if (wet(i, j) > 0.0_wp .and. rdb_vl_is_live(h(i, j, k))) then
            buf(i, j, 1) = sqrt(0.5_wp*(u(i, j, k)**2 + u(i + 1, j, k)**2) + &
                                0.5_wp*(v(i, j, k)**2 + v(i, j + 1, k)**2))
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine speed_impl

   subroutine fill_zos(state_handle, buf)
      !! Dynamic sea level (m): the surface height with the depression under the surface load
      !! (`p_surf/(rho g)`, `rho` of the top layer at half the load) put back, less its global mean.
      !! The mean is a reproducing sum, one reduction per call, so every rank must request the field.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call zos_compute(state, 1, buf)
      end select
   end subroutine fill_zos

   subroutine fill_zossq(state_handle, buf)
      !! Square of `zos` (m2).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call zos_compute(state, 2, buf)
      end select
   end subroutine fill_zossq

   subroutine zos_compute(state, power, buf)
      !! `zos**power` into `buf`.
      type(ocean_state_t), intent(in), target :: state
      integer, intent(in) :: power
      real(wp), intent(inout) :: buf(:, :, :)
      real(wp), pointer, contiguous :: s_rho(:, :, :)
      type(efp_t) :: loc(2), glob(2)
      real(wp) :: area, mean
      integer :: nx, ny, ng

      nx = size(state%multilayer%h_layer, 1)
      ny = size(state%multilayer%h_layer, 2)
      ng = state%diag%grid%nghost
      call density_salinity(state%multilayer, s_rho)
      call ssh_ibc_impl(nx, ny, state%multilayer%nz_ml, state%multilayer%h_layer, state%barotropic%b, state%multilayer%k_top, &
                        state%multilayer%tracers(state%multilayer%idx_temperature)%c, s_rho, state%eos, &
                        buf, state%surface_flux%p_surf)
      loc(1) = area_sum(nx, ny, ng, .true., buf, state%metrics%areaT, state%metrics%wet_T)
      loc(2) = area_sum(nx, ny, ng, .false., buf, state%metrics%areaT, state%metrics%wet_T)
      call halo_allreduce_efp_list(loc, glob, 2)
      area = efp_to_real(glob(2))
      mean = 0.0_wp
      if (area > 0.0_wp) mean = efp_to_real(glob(1))/area
      call zos_finish_impl(nx, ny, state%metrics%wet_T, mean, power == 2, &
                           ieee_value(0.0_wp, ieee_quiet_nan), buf)
   end subroutine zos_compute

   pure subroutine ssh_ibc_impl(nx, ny, nz, h, depth, k_top, t, s, eos, buf, p_surf)
      !! Surface height with the surface load taken off.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h(nx, ny, nz), depth(nx, ny)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: t(nx, ny, nz), s(nx, ny, nz)
      type(eos_t), intent(in) :: eos
      real(wp), intent(inout) :: buf(nx, ny, 1)
      real(wp), intent(in), optional :: p_surf(nx, ny)
         !! Surface load (Pa); absent in a run without surface fluxes: no load.
      integer :: i, j, k
      real(wp) :: col, load
      do concurrent(j=1:ny, i=1:nx) local(k, col, load)
         load = 0.0_wp
         if (present(p_surf)) load = p_surf(i, j)
         col = 0.0_wp
         do k = 1, nz
            col = col + h(i, j, k)
         end do
         k = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
         buf(i, j, 1) = 0.0_wp
         if (rdb_vl_is_live(h(i, j, k))) then
            buf(i, j, 1) = (col - depth(i, j)) + load/ &
                           (GRAVITY*eos_density_point(eos, t(i, j, k), s(i, j, k), 0.5_wp*load))
         end if
      end do
   end subroutine ssh_ibc_impl

   function area_sum(nx, ny, ng, weigh, f, area, wet) result(tot)
      !! This rank's reproducing sum over its own wet cells of `f*area`, or of `area` alone.
      integer, intent(in) :: nx, ny, ng
      logical, intent(in) :: weigh
      real(wp), intent(in) :: f(nx, ny, 1), area(nx, ny), wet(nx, ny)
      type(efp_t) :: tot
      integer :: i, j
      integer(int64) :: e1, e2, e3, e4, e5, e6, epoison
      integer(int64) :: d1, d2, d3, d4, d5, d6, dpoison
      integer(int64) :: bins(EFP_DIGITS)
      real(wp) :: val

      e1 = 0_int64
      e2 = 0_int64
      e3 = 0_int64
      e4 = 0_int64
      e5 = 0_int64
      e6 = 0_int64
      epoison = 0_int64
      !$acc parallel loop collapse(2) reduction(+:e1,e2,e3,e4,e5,e6,epoison) &
      !$acc&         private(val, d1, d2, d3, d4, d5, d6, dpoison) present(f, area, wet)
      do j = ng + 1, ny - ng
         do i = ng + 1, nx - ng
            val = area(i, j)*wet(i, j)
            if (weigh) val = val*f(i, j, 1)
            call efp_decompose_impl(real(val, real64), d1, d2, d3, d4, d5, d6, dpoison)
            e1 = e1 + d1
            e2 = e2 + d2
            e3 = e3 + d3
            e4 = e4 + d4
            e5 = e5 + d5
            e6 = e6 + d6
            epoison = epoison + dpoison
         end do
      end do
      bins = [e1, e2, e3, e4, e5, e6]
      call efp_carry(bins)
      tot%v = bins
      tot%poison = epoison
   end function area_sum

   pure subroutine zos_finish_impl(nx, ny, wet, mean, square, qnan, buf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet(nx, ny)
      real(wp), intent(in) :: mean
      logical, intent(in) :: square
      real(wp), intent(in) :: qnan
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         if (wet(i, j) > 0.0_wp) then
            buf(i, j, 1) = buf(i, j, 1) - mean
            if (square) buf(i, j, 1) = buf(i, j, 1)*buf(i, j, 1)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine zos_finish_impl

   subroutine fill_rhopot0(state_handle, buf)
      !! Potential density referenced to the surface (kg/m3).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call rhopot_compute(state, 0.0_wp, buf)
      end select
   end subroutine fill_rhopot0

   subroutine fill_rhopot2(state_handle, buf)
      !! Potential density referenced to 2000 dbar (kg/m3).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call rhopot_compute(state, P_2000DBAR, buf)
      end select
   end subroutine fill_rhopot2

   subroutine rhopot_compute(state, p_ref, buf)
      type(ocean_state_t), intent(in), target :: state
      real(wp), intent(in) :: p_ref
      real(wp), intent(inout) :: buf(:, :, :)
      real(wp), pointer, contiguous :: s_rho(:, :, :)
      call density_salinity(state%multilayer, s_rho)
      call rhopot_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), state%multilayer%nz_ml, state%multilayer%h_layer, &
                       state%multilayer%tracers(state%multilayer%idx_temperature)%c, s_rho, state%eos, p_ref, &
                       state%metrics%wet_T, ieee_value(0.0_wp, ieee_quiet_nan), buf)
   end subroutine rhopot_compute

   pure subroutine rhopot_impl(nx, ny, nz, h, t, s, eos, p_ref, wet, qnan, buf)
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: wet(nx, ny)
      real(wp), intent(in) :: h(nx, ny, nz), t(nx, ny, nz), s(nx, ny, nz)
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: p_ref, qnan
      real(wp), intent(inout) :: buf(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         if (wet(i, j) > 0.0_wp .and. rdb_vl_is_live(h(i, j, k))) then
            buf(i, j, k) = eos_density_point(eos, t(i, j, k), s(i, j, k), p_ref)
         else
            buf(i, j, k) = qnan
         end if
      end do
   end subroutine rhopot_impl

   subroutine fill_e(state_handle, buf)
      !! Height of each layer's bottom interface relative to mean sea level (m, negative below it).
      !! The top interface of the column, which MOM6's `e` also holds, is `SSH`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call e_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), &
                     state%multilayer%nz_ml, state%multilayer%h_layer, state%barotropic%b, buf)
      end select
   end subroutine fill_e

   pure subroutine e_impl(nx, ny, nz, h, depth, buf)
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h(nx, ny, nz), depth(nx, ny)
      real(wp), intent(inout) :: buf(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: z
      do concurrent(j=1:ny, i=1:nx) local(k, z)
         z = -depth(i, j)
         do k = 1, nz
            buf(i, j, k) = z
            z = z + h(i, j, k)
         end do
      end do
   end subroutine e_impl

   ! ------------------------------------------------------------------
   ! Mixing coefficients the closures keep
   ! ------------------------------------------------------------------

   subroutine fill_difvso(state_handle, buf)
      !! Total vertical diffusivity for salt (m2/s), the twin of `Kd_interface` (MOM6 `difvso`).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call copy_interface_impl(size(buf, 1), size(buf, 2), size(buf, 3), state%vmix%ks, buf)
      end select
   end subroutine fill_difvso

   subroutine fill_kd_bkgnd(state_handle, buf)
      !! Background vertical diffusivity of tracers (m2/s), as the floor of `vmix_assemble` has it.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call vmix_background_kt(state%vmix, size(buf, 1), size(buf, 2), size(buf, 3), &
                                 state%metrics%geolatT, buf)
      end select
   end subroutine fill_kd_bkgnd

   pure subroutine copy_interface_impl(nx, ny, nz, src, buf)
      !! Layers' bottom interfaces of an interface field.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: src(nx, ny, nz + 1)
      real(wp), intent(inout) :: buf(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = src(i, j, k)
      end do
   end subroutine copy_interface_impl

   subroutine fill_meke_ku(state_handle, buf)
      !! Lateral viscosity from the mesoscale eddy energy (m2/s), MOM6's sign: positive damps. The slot
      !! `meke%ku` holds the opposite (positive returns energy).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call scaled_impl(size(buf, 1), size(buf, 2), -1.0_wp, state%meke%ku, buf)
      end select
   end subroutine fill_meke_ku

   subroutine fill_kv_bbl_u(state_handle, buf)
      !! Viscosity of the bottom boundary layer on the west face (m2/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_plane_impl(size(buf, 1), size(buf, 2), 1, 0, state%vdiff%kv_bbl_u, buf)
      end select
   end subroutine fill_kv_bbl_u

   subroutine fill_kv_bbl_v(state_handle, buf)
      !! Viscosity of the bottom boundary layer on the south face (m2/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_plane_impl(size(buf, 1), size(buf, 2), 0, 1, state%vdiff%kv_bbl_v, buf)
      end select
   end subroutine fill_kv_bbl_v

   pure subroutine face_plane_impl(nx, ny, sx, sy, src, buf)
      !! West (`sx = 1`) or south (`sy = 1`) faces of a 2-D face field.
      integer, intent(in) :: nx, ny, sx, sy
      real(wp), intent(in) :: src(nx + sx, ny + sy)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = src(i, j)
      end do
   end subroutine face_plane_impl

   pure subroutine scaled_impl(nx, ny, fac, src, buf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: fac
      real(wp), intent(in) :: src(nx, ny)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = fac*src(i, j)
      end do
   end subroutine scaled_impl

   ! ------------------------------------------------------------------
   ! Surface forcing
   ! ------------------------------------------------------------------

   subroutine fill_pso(state_handle, buf)
      !! Pressure at the top of the water (Pa): the assembled surface load.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call scaled_impl(size(buf, 1), size(buf, 2), 1.0_wp, state%surface_flux%p_surf, buf)
      end select
   end subroutine fill_pso

   subroutine fill_chl_opac(state_handle, buf)
      !! Chlorophyll the shortwave opacity is computed from (mg/m3).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call scaled_impl(size(buf, 1), size(buf, 2), 1.0_wp, state%surface_flux%sw_chl_field, buf)
      end select
   end subroutine fill_chl_opac

   subroutine fill_sw_pen(state_handle, buf)
      !! Shortwave that penetrates below the surface (W/m2): the sum of the penetrating bands.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      real(wp) :: fac
      select type (state => state_handle)
      class is (ocean_state_t)
         fac = state%surface_flux%sw_pen_frac
         if (state%surface_flux%sw_chl) fac = sum(state%surface_flux%sw_frac)
         call scaled_impl(size(buf, 1), size(buf, 2), fac, state%surface_flux%sw_net, buf)
      end select
   end subroutine fill_sw_pen

   subroutine fill_friver(state_handle, buf)
      !! Liquid runoff into the ocean (kg/m2/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call surface_flux_diag_water_plane(state%surface_flux, SFW_LRUNOFF, buf)
      end select
   end subroutine fill_friver

   subroutine fill_ficeberg(state_handle, buf)
      !! Frozen runoff and iceberg melt into the ocean (kg/m2/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call surface_flux_diag_water_plane(state%surface_flux, SFW_FRUNOFF, buf)
      end select
   end subroutine fill_ficeberg

   subroutine fill_fsitherm(state_handle, buf)
      !! Water from sea-ice melt, negative where ice forms (kg/m2/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call surface_flux_diag_water_plane(state%surface_flux, SFW_ICE_MELT, buf)
      end select
   end subroutine fill_fsitherm

   subroutine fill_precip(state_handle, buf)
      !! Liquid plus frozen precipitation into the ocean (kg/m2/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (allocated(state%surface_flux%diag_water)) then
            call sum2_impl(size(buf, 1), size(buf, 2), state%surface_flux%diag_water(1, 1, SFW_LPREC), &
                           state%surface_flux%diag_water(1, 1, SFW_FPREC), buf)
         else
            call sum2_impl(size(buf, 1), size(buf, 2), state%surface_flux%lprec, state%surface_flux%fprec, buf)
         end if
      end select
   end subroutine fill_precip

   subroutine fill_hfrainds(state_handle, buf)
      !! Heat content, relative to 0 degC, of liquid plus frozen precipitation (W/m2).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (allocated(state%surface_flux%diag_water)) then
            call sum2_impl(size(buf, 1), size(buf, 2), state%surface_flux%diag_water(1, 1, SFW_HEAT_LPREC), &
                           state%surface_flux%diag_water(1, 1, SFW_HEAT_FPREC), buf)
         else
            call sum2_impl(size(buf, 1), size(buf, 2), state%surface_flux%heat_content_lprec, &
                           state%surface_flux%heat_content_fprec, buf)
         end if
      end select
   end subroutine fill_hfrainds

   pure subroutine sum2_impl(nx, ny, a, b, buf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: a(nx, ny), b(nx, ny)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = a(i, j) + b(i, j)
      end do
   end subroutine sum2_impl

   subroutine fill_hfrunoffds(state_handle, buf)
      !! Heat content, relative to 0 degC, of liquid plus frozen runoff (W/m2). Runoff enters at the
      !! temperature of the surface layer, so that is the temperature used.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (allocated(state%surface_flux%diag_water)) then
            call hfrunoffds_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), &
                                 state%multilayer%nz_ml, state%multilayer%h_layer, state%multilayer%k_top, &
                                 state%multilayer%tracers(state%multilayer%idx_temperature)%c, &
                                 state%surface_flux%cp, state%surface_flux%diag_water(1, 1, SFW_LRUNOFF), &
                                 state%surface_flux%diag_water(1, 1, SFW_FRUNOFF), buf)
         else
            call hfrunoffds_impl(size(state%multilayer%h_layer, 1), size(state%multilayer%h_layer, 2), &
                                 state%multilayer%nz_ml, state%multilayer%h_layer, state%multilayer%k_top, &
                                 state%multilayer%tracers(state%multilayer%idx_temperature)%c, &
                                 state%surface_flux%cp, state%surface_flux%lrunoff, state%surface_flux%frunoff, buf)
         end if
      end select
   end subroutine fill_hfrunoffds

   pure subroutine hfrunoffds_impl(nx, ny, nz, h, k_top, t, cp, lrunoff, frunoff, buf)
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: t(nx, ny, nz)
      real(wp), intent(in) :: cp
      real(wp), intent(in) :: lrunoff(nx, ny), frunoff(nx, ny)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j, k
      do concurrent(j=1:ny, i=1:nx) local(k)
         k = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
         buf(i, j, 1) = 0.0_wp
         if (rdb_vl_is_live(h(i, j, k))) buf(i, j, 1) = cp*t(i, j, k)*(lrunoff(i, j) + frunoff(i, j))
      end do
   end subroutine hfrunoffds_impl

   subroutine fill_net_massin(state_handle, buf)
      !! Water entering the ocean (kg/m2/s): runoff, snowfall, and the positive part of rain, restoring,
      !! evaporation and sea-ice melt.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call mass_side(state, MASS_IN, 1.0_wp, buf)
      end select
   end subroutine fill_net_massin

   subroutine fill_net_massout(state_handle, buf)
      !! Water leaving the ocean (kg/m2/s, <= 0): the negative part of rain, restoring, evaporation and
      !! sea-ice melt.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call mass_side(state, MASS_OUT, 1.0_wp, buf)
      end select
   end subroutine fill_net_massout

   subroutine fill_massin_flux(state_handle, buf)
      !! `net_massin` over one thermodynamic step (kg/m2), as MOM6 hands it to the boundary flux code.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call mass_side(state, MASS_IN, state%surface_flux%diag_dt_therm, buf)
      end select
   end subroutine fill_massin_flux

   subroutine fill_massout_flux(state_handle, buf)
      !! `net_massout` over one thermodynamic step (kg/m2, <= 0).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call mass_side(state, MASS_OUT, state%surface_flux%diag_dt_therm, buf)
      end select
   end subroutine fill_massout_flux

   subroutine mass_side(state, side, fac, buf)
      type(ocean_state_t), intent(in) :: state
      integer, intent(in) :: side
      real(wp), intent(in) :: fac
      real(wp), intent(inout) :: buf(:, :, :)
      if (allocated(state%surface_flux%diag_water)) then
         call mass_side_impl(size(buf, 1), size(buf, 2), side == MASS_IN, fac, &
                             state%surface_flux%diag_water(1, 1, SFW_LPREC), state%surface_flux%diag_water(1, 1, SFW_FPREC), &
                             state%surface_flux%diag_water(1, 1, SFW_EVAP), state%surface_flux%diag_water(1, 1, SFW_LRUNOFF), &
                             state%surface_flux%diag_water(1, 1, SFW_FRUNOFF), state%surface_flux%diag_water(1, 1, SFW_VPREC), &
                             state%surface_flux%diag_water(1, 1, SFW_ICE_MELT), buf)
      else
         call mass_side_impl(size(buf, 1), size(buf, 2), side == MASS_IN, fac, state%surface_flux%lprec, &
                             state%surface_flux%fprec, state%surface_flux%evap, state%surface_flux%lrunoff, &
                             state%surface_flux%frunoff, state%surface_flux%vprec, state%surface_flux%seaice_melt, buf)
      end if
   end subroutine mass_side

   pure subroutine mass_side_impl(nx, ny, into, fac, lprec, fprec, evap, lrunoff, frunoff, vprec, melt, buf)
      integer, intent(in) :: nx, ny
      logical, intent(in) :: into
      real(wp), intent(in) :: fac
      real(wp), intent(in) :: lprec(nx, ny), fprec(nx, ny), evap(nx, ny), lrunoff(nx, ny)
      real(wp), intent(in) :: frunoff(nx, ny), vprec(nx, ny), melt(nx, ny)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         if (into) then
            buf(i, j, 1) = fac*(fprec(i, j) + lrunoff(i, j) + frunoff(i, j) + max(lprec(i, j), 0.0_wp) + &
                                max(vprec(i, j), 0.0_wp) + max(evap(i, j), 0.0_wp) + max(melt(i, j), 0.0_wp))
         else
            buf(i, j, 1) = fac*(min(lprec(i, j), 0.0_wp) + min(vprec(i, j), 0.0_wp) + &
                                min(evap(i, j), 0.0_wp) + min(melt(i, j), 0.0_wp))
         end if
      end do
   end subroutine mass_side_impl

   ! ------------------------------------------------------------------
   ! Transports
   ! ------------------------------------------------------------------

   subroutine fill_umo_2d(state_handle, buf)
      !! Vertical sum of `umo` (kg/s) through the west face: the last continuity call of the step.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_sum_impl(size(buf, 1), size(buf, 2), state%multilayer%nz_ml, 1, 0, state%eos%rho0, &
                            state%multilayer%mass_flux_x_layer, buf)
      end select
   end subroutine fill_umo_2d

   subroutine fill_vmo_2d(state_handle, buf)
      !! Vertical sum of `vmo` (kg/s) through the south face.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_sum_impl(size(buf, 1), size(buf, 2), state%multilayer%nz_ml, 0, 1, state%eos%rho0, &
                            state%multilayer%mass_flux_y_layer, buf)
      end select
   end subroutine fill_vmo_2d

   pure subroutine face_sum_impl(nx, ny, nz, sx, sy, fac, src, buf)
      !! `fac` times the vertical sum of a face field, on west (`sx = 1`) or south (`sy = 1`) faces.
      integer, intent(in) :: nx, ny, nz, sx, sy
      real(wp), intent(in) :: fac
      real(wp), intent(in) :: src(nx + sx, ny + sy, nz)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j, k
      real(wp) :: acc
      do concurrent(j=1:ny, i=1:nx) local(k, acc)
         acc = 0.0_wp
         do k = 1, nz
            acc = acc + src(i, j, k)
         end do
         buf(i, j, 1) = fac*acc
      end do
   end subroutine face_sum_impl

   subroutine fill_khh(state_handle, buf)
      !! Laplacian viscosity at the cell centre (m2/s), as last bounded and applied by the stress path.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call wet_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), state%metrics%wet_T, &
                              state%hvisc%kh_diag, ieee_value(0.0_wp, ieee_quiet_nan), buf)
      end select
   end subroutine fill_khh

   subroutine fill_ahh(state_handle, buf)
      !! Biharmonic viscosity at the cell centre (m4/s), after the joint bound with the Laplacian part.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call wet_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), state%metrics%wet_T, &
                              state%hvisc%ah_diag, ieee_value(0.0_wp, ieee_quiet_nan), buf)
      end select
   end subroutine fill_ahh

   subroutine fill_kv_u(state_handle, buf)
      !! Vertical viscosity of each layer on the west face (m2/s): MOM6's mean of the two couplings times
      !! the face thickness, from the last momentum solve. The boundary layer near the bed is included.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), 1, 0, state%vdiff%kv_face_u, buf)
      end select
   end subroutine fill_kv_u

   subroutine fill_kv_v(state_handle, buf)
      !! As `fill_kv_u`, on the south face.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), 0, 1, state%vdiff%kv_face_v, buf)
      end select
   end subroutine fill_kv_v

   subroutine fill_taux_bot(state_handle, buf)
      !! Stress of the water on the bed, west face (Pa): `rho0` times the bed piston times the velocity
      !! the last implicit solve left in the bed layer.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_plane_impl(size(buf, 1), size(buf, 2), 1, 0, state%vdiff%tau_bed_u, buf)
      end select
   end subroutine fill_taux_bot

   subroutine fill_tauy_bot(state_handle, buf)
      !! As `fill_taux_bot`, on the south face.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_plane_impl(size(buf, 1), size(buf, 2), 0, 1, state%vdiff%tau_bed_v, buf)
      end select
   end subroutine fill_tauy_bot

   subroutine fill_mstar(state_handle, buf)
      !! `mstar` the mixed-layer energetics used: mechanical energy over `rho0 u*^3`, Langmuir part included.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_plane_impl(size(buf, 1), size(buf, 2), 0, 0, state%epbl%mstar_used, buf)
      end select
   end subroutine fill_mstar

   subroutine fill_mstar_lt(state_handle, buf)
      !! Part of `mstar` the Langmuir enhancement added.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_plane_impl(size(buf, 1), size(buf, 2), 0, 0, state%epbl%mstar_lt, buf)
      end select
   end subroutine fill_mstar_lt

   subroutine fill_kd_itidal_work(state_handle, buf)
      !! Power each layer takes from the internal tide (W/m2).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), 0, 0, state%vmix_tidal%work, buf)
      end select
   end subroutine fill_kd_itidal_work

   subroutine fill_rsdoabsorb(state_handle, buf)
      !! Penetrating shortwave each layer absorbs (W/m2); the column sum is `SW_pen`.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), 0, 0, state%multilayer%sw_absorb, buf)
      end select
   end subroutine fill_rsdoabsorb

   subroutine fill_t_adx_2d(state_handle, buf)
      !! Heat the horizontal advection carries east through the west face, summed over the column (W), relative to
      !! 0 degC; the eddy-induced transport is included. From the last closed advection window.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_scaled_impl(size(buf, 1), size(buf, 2), 1, 0, state%surface_flux%rho0*state%surface_flux%cp, &
                               state%continuity%adv_diag(1)%fx_2d, .true., buf)
      end select
   end subroutine fill_t_adx_2d

   subroutine fill_t_ady_2d(state_handle, buf)
      !! Heat the horizontal advection carries north through the south face, summed over the column (W), relative to
      !! 0 degC; the eddy-induced transport is included. From the last closed advection window.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_scaled_impl(size(buf, 1), size(buf, 2), 0, 1, state%surface_flux%rho0*state%surface_flux%cp, &
                               state%continuity%adv_diag(1)%fy_2d, .true., buf)
      end select
   end subroutine fill_t_ady_2d

   subroutine fill_t_diffx_2d(state_handle, buf)
      !! Heat the lateral diffusion carries east through the west face, summed over the column (W): neutral plus
      !! along-layer.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call zero_plane_impl(size(buf, 1), size(buf, 2), buf)
         if (allocated(state%redi%heat_x)) then
            call face_scaled_impl(size(buf, 1), size(buf, 2), 1, 0, state%surface_flux%rho0*state%surface_flux%cp, &
                                  state%redi%heat_x, .false., buf)
         end if
         if (allocated(state%hdiff_tracer%heat_x)) then
            call face_scaled_impl(size(buf, 1), size(buf, 2), 1, 0, state%surface_flux%rho0*state%surface_flux%cp, &
                                  state%hdiff_tracer%heat_x, .false., buf)
         end if
      end select
   end subroutine fill_t_diffx_2d

   subroutine fill_t_diffy_2d(state_handle, buf)
      !! Heat the lateral diffusion carries north through the south face, summed over the column (W): neutral plus
      !! along-layer.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call zero_plane_impl(size(buf, 1), size(buf, 2), buf)
         if (allocated(state%redi%heat_y)) then
            call face_scaled_impl(size(buf, 1), size(buf, 2), 0, 1, state%surface_flux%rho0*state%surface_flux%cp, &
                                  state%redi%heat_y, .false., buf)
         end if
         if (allocated(state%hdiff_tracer%heat_y)) then
            call face_scaled_impl(size(buf, 1), size(buf, 2), 0, 1, state%surface_flux%rho0*state%surface_flux%cp, &
                                  state%hdiff_tracer%heat_y, .false., buf)
         end if
      end select
   end subroutine fill_t_diffy_2d

   subroutine fill_t_varprod_adv(state_handle, buf)
      !! Spurious production of temperature variance by the horizontal advection (degC2 m/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), 0, 0, state%continuity%adv_diag(1)%varprod, buf)
      end select
   end subroutine fill_t_varprod_adv

   subroutine fill_s_varprod_adv(state_handle, buf)
      !! As `fill_t_varprod_adv`, for salinity.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), 0, 0, state%continuity%adv_diag(2)%varprod, buf)
      end select
   end subroutine fill_s_varprod_adv

   subroutine fill_t_varprod_remap(state_handle, buf)
      !! Spurious production of temperature variance by the vertical remap (degC2 m/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), 0, 0, state%vcoord%varprod_t, buf)
      end select
   end subroutine fill_t_varprod_remap

   subroutine fill_s_varprod_remap(state_handle, buf)
      !! As `fill_t_varprod_remap`, for salinity.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call face_layers_impl(size(buf, 1), size(buf, 2), size(buf, 3), 0, 0, state%vcoord%varprod_s, buf)
      end select
   end subroutine fill_s_varprod_remap

   pure subroutine zero_plane_impl(nx, ny, buf)
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = 0.0_wp
      end do
   end subroutine zero_plane_impl

   pure subroutine face_scaled_impl(nx, ny, sx, sy, fac, src, fresh, buf)
      !! `fac` times the west (`sx = 1`) or south (`sy = 1`) faces of a 2-D face field, added to `buf`
      !! or replacing it (`fresh`).
      integer, intent(in) :: nx, ny, sx, sy
      real(wp), intent(in) :: fac
      real(wp), intent(in) :: src(nx + sx, ny + sy)
      logical, intent(in) :: fresh
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         if (fresh) buf(i, j, 1) = 0.0_wp
         buf(i, j, 1) = buf(i, j, 1) + fac*src(i, j)
      end do
   end subroutine face_scaled_impl

   pure subroutine wet_layers_impl(nx, ny, nz, wet, src, qnan, buf)
      !! A layered cell field, NaN on land.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: wet(nx, ny), src(nx, ny, nz)
      real(wp), intent(in) :: qnan
      real(wp), intent(inout) :: buf(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = src(i, j, k)
         if (wet(i, j) <= 0.0_wp) buf(i, j, k) = qnan
      end do
   end subroutine wet_layers_impl

   pure subroutine face_layers_impl(nx, ny, nz, sx, sy, src, buf)
      !! West (`sx = 1`) or south (`sy = 1`) faces of a layered face field; both 0 for a cell field.
      integer, intent(in) :: nx, ny, nz, sx, sy
      real(wp), intent(in) :: src(nx + sx, ny + sy, nz)
      real(wp), intent(inout) :: buf(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = src(i, j, k)
      end do
   end subroutine face_layers_impl

   subroutine request_mom6_storage(state, name)
      !! Allocate what diagnostic `name` keeps from inside a kernel, in the slot that fills it. Called at
      !! registration, before `enter_data` maps the slots; without a request nothing is allocated.
      type(ocean_state_t), intent(inout) :: state
      character(len=*), intent(in) :: name
      integer :: nx, ny, nz

      nx = size(state%multilayer%h_layer, 1)
      ny = size(state%multilayer%h_layer, 2)
      nz = state%multilayer%nz_ml
      select case (name)
      case ("Khh")
         if (.not. allocated(state%hvisc%kh_diag)) allocate (state%hvisc%kh_diag(nx, ny, nz), source=0.0_wp)
      case ("Ahh")
         if (.not. allocated(state%hvisc%ah_diag)) allocate (state%hvisc%ah_diag(nx, ny, nz), source=0.0_wp)
      case ("Kv_u", "Kv_v", "taux_bot", "tauy_bot")
         if (.not. allocated(state%vdiff%kv_face_u)) then
            allocate (state%vdiff%kv_face_u(nx + 1, ny, nz), state%vdiff%kv_face_v(nx, ny + 1, nz), source=0.0_wp)
            allocate (state%vdiff%tau_bed_u(nx + 1, ny), state%vdiff%tau_bed_v(nx, ny + 1), source=0.0_wp)
         end if
      case ("Kd_Itidal_Work")
         if (size(state%vmix_tidal%work) <= 1) then
            deallocate (state%vmix_tidal%work)
            allocate (state%vmix_tidal%work(nx, ny, nz), source=0.0_wp)
         end if
      case ("rsdoabsorb")
         if (.not. allocated(state%multilayer%sw_absorb)) then
            allocate (state%multilayer%sw_absorb(nx, ny, nz), source=0.0_wp)
         end if
      case ("T_adx_2d", "T_ady_2d")
         call advection_diag_request(state%continuity, 1, .false., nx, ny, nz)
      case ("T_varprod_adv")
         call advection_diag_request(state%continuity, 1, .true., nx, ny, nz)
      case ("S_varprod_adv")
         call advection_diag_request(state%continuity, 2, .true., nx, ny, nz)
      case ("T_diffx_2d", "T_diffy_2d")
         if (state%redi%enable .and. .not. allocated(state%redi%heat_x)) then
            allocate (state%redi%heat_x(nx + 1, ny), state%redi%heat_y(nx, ny + 1), source=0.0_wp)
         end if
         if (.not. allocated(state%hdiff_tracer%heat_x)) then
            allocate (state%hdiff_tracer%heat_x(nx + 1, ny), state%hdiff_tracer%heat_y(nx, ny + 1), source=0.0_wp)
         end if
      case ("T_varprod_remap")
         if (.not. allocated(state%vcoord%varprod_t)) allocate (state%vcoord%varprod_t(nx, ny, nz), source=0.0_wp)
      case ("S_varprod_remap")
         if (.not. allocated(state%vcoord%varprod_s)) allocate (state%vcoord%varprod_s(nx, ny, nz), source=0.0_wp)
      case default
         ! Computed from the state alone.
      end select
   end subroutine request_mom6_storage

end module rdb_ocean_diag_mom6
