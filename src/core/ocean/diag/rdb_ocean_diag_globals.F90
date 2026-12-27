!! Global totals and means of diagnostic fields: one number per output time.
module rdb_ocean_diag_globals
   !! A global scalar (`masso`, `thetaoga`, `total_hfds`, ...) is a catalog field whose vertical
   !! remap is a reduction from here: the fill writes one plane, the reduction leaves one number in
   !! the `(1, 1, 1)` output buffer, the same on every rank.
   !!
   !! Sums run over the owned wet cells (`metrics%wet_T`). They are EFP fixed-point sums
   !! (`rdb_efp`), so the value does not depend on the number of ranks. Every reduction is
   !! COLLECTIVE: all ranks have the same output list and intervals, so they reach each one
   !! together. A wet cell without a finite value poisons the sum, and the output is NaN.
   use, intrinsic :: iso_fortran_env, only: int64, real64
   use rdb_constants, only: wp, H_VANISHED
   use rdb_efp, only: efp_t, EFP_DIGITS, efp_carry, efp_to_real, efp_decompose_impl, efp_summands_guard
   use rdb_eos, only: TS_CONS_ABS
   use rdb_halo, only: halo_allreduce_efp_list
   use rdb_ocean_diag_mom6, only: fill_net_massin, fill_net_massout
   use rdb_ocean_sss_restore, only: sss_net_shift
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ocean_surface_flux_diag, only: SFD_NSLOT, SFD_LATENT, SFD_FUSION_SNOW, SFD_FUSION_RUNOFF, &
                                          SFW_LPREC, SFW_FPREC, SFW_EVAP, SFW_LRUNOFF, &
                                          SFW_FRUNOFF, SFW_VPREC, SFW_ICE_MELT, &
                                          surface_flux_diag_water_plane
   use rdb_teos10_convert, only: pt_from_ct, sp_from_sr
   implicit none
   private

   public :: reduce_total, reduce_area_mean, reduce_volume_mean
   public :: fill_global_evap, fill_global_lprec, fill_global_fprec, fill_global_massin_heat
   public :: fill_global_massout_heat, fill_global_wfo, fill_global_lat_evap, fill_global_salt_adjust
   public :: fill_global_mass, fill_global_heat, fill_global_salt, fill_global_sst
   public :: fill_global_sss

   integer, parameter :: WEIGHT_TOTAL = 0, WEIGHT_AREA = 1, WEIGHT_VOLUME = 2
      !! Divisor of the reduction: none, the area of the cells with water, their volume.

   integer, parameter :: COLUMN_ONE = 0, COLUMN_T = 1, COLUMN_S = 2
   integer, parameter :: COLUMN_PT_OF_CT = 3, COLUMN_SP_OF_SR = 4
      !! What `layer_value` returns: 1, the tracers as stored, or converted from TEOS-10.

contains

   subroutine reduce_total(state_handle, z_out, layer_buf, output_buf, is_extensive)
      !! `sum(A x)` over the ocean.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: z_out(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive
      call reduce_plane(state_handle, WEIGHT_TOTAL, layer_buf, output_buf)
   end subroutine reduce_total

   subroutine reduce_area_mean(state_handle, z_out, layer_buf, output_buf, is_extensive)
      !! `sum(A x)/sum(A)` over the cells that hold water.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: z_out(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive
      call reduce_plane(state_handle, WEIGHT_AREA, layer_buf, output_buf)
   end subroutine reduce_area_mean

   subroutine reduce_volume_mean(state_handle, z_out, layer_buf, output_buf, is_extensive)
      !! `sum(A x)/sum(A H)`: `x` is a column integral and `H` the thickness of the live layers.
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: z_out(:)
      real(wp), intent(in) :: layer_buf(:, :, :)
      real(wp), intent(inout) :: output_buf(:, :, :)
      logical, intent(in) :: is_extensive
      call reduce_plane(state_handle, WEIGHT_VOLUME, layer_buf, output_buf)
   end subroutine reduce_volume_mean

   subroutine reduce_plane(state_handle, weight, x, buf)
      !! Sum over all ranks, divide, and store the number where the output buffer lives.
      class(*), intent(in) :: state_handle
      integer, intent(in) :: weight
      real(wp), intent(in) :: x(:, :, :)  ! assumed-shape-ok: host shim, one call per sample
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: host shim, one call per sample
      type(efp_t) :: loc(2), glob(2)
      real(wp) :: val, den
      select type (state => state_handle)
      class is (ocean_state_t)
         loc(2)%v = 0_int64
         loc(2)%poison = 0_int64
         loc(1) = plane_sum(size(x, 1), size(x, 2), state%multilayer%nz_ml, state%diag%grid%nghost, WEIGHT_TOTAL, x, &
                            state%multilayer%h_layer, state%multilayer%k_top, state%metrics%areaT, state%metrics%wet_T)
         if (weight /= WEIGHT_TOTAL) then
            loc(2) = plane_sum(size(x, 1), size(x, 2), state%multilayer%nz_ml, state%diag%grid%nghost, weight, x, &
                               state%multilayer%h_layer, state%multilayer%k_top, state%metrics%areaT, state%metrics%wet_T)
         end if
         call halo_allreduce_efp_list(loc, glob, 2)
         val = real(efp_to_real(glob(1)), wp)
         if (weight /= WEIGHT_TOTAL) then
            den = real(efp_to_real(glob(2)), wp)
            if (den > 0.0_wp) val = val/den
         end if
         call constant_impl(size(buf, 1), size(buf, 2), val, buf)
      end select
   end subroutine reduce_plane

   function plane_sum(nx, ny, nz, ng, weight, x, h, k_top, areaT, wet) result(tot)
      !! This rank's EFP sum over its owned wet cells of `A x` (`WEIGHT_TOTAL`), of `A` where the
      !! column has a live layer (`WEIGHT_AREA`), or of `A` times the live thickness.
      integer, intent(in) :: nx, ny, nz, ng, weight
      real(wp), intent(in) :: x(nx, ny, 1), h(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: areaT(nx, ny), wet(nx, ny)
      type(efp_t) :: tot
      integer(int64) :: e1, e2, e3, e4, e5, e6, ep, d1, d2, d3, d4, d5, d6, dp
      integer(int64) :: bins(EFP_DIGITS)
      real(real64) :: v
      integer :: i, j, k

      call efp_summands_guard(nx - 2*ng, ny - 2*ng, "rdb_ocean_diag_globals")
      e1 = 0_int64
      e2 = 0_int64
      e3 = 0_int64
      e4 = 0_int64
      e5 = 0_int64
      e6 = 0_int64
      ep = 0_int64
      !$acc parallel loop collapse(2) reduction(+:e1,e2,e3,e4,e5,e6,ep) &
      !$acc&         private(v, k, d1, d2, d3, d4, d5, d6, dp) present(x, h, k_top, areaT, wet)
      do j = ng + 1, ny - ng
         do i = ng + 1, nx - ng
            if (wet(i, j) <= 0.5_wp) cycle
            if (weight == WEIGHT_TOTAL) then
               v = real(x(i, j, 1), real64)
            else if (weight == WEIGHT_AREA) then
               k = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
               v = 0.0_real64
               if (rdb_vl_is_live(h(i, j, k))) v = 1.0_real64
            else
               v = 0.0_real64
               !$acc loop seq
               do k = 1, nz
                  if (rdb_vl_is_live(h(i, j, k))) v = v + real(h(i, j, k), real64)
               end do
            end if
            v = v*real(areaT(i, j), real64)
            call efp_decompose_impl(v, d1, d2, d3, d4, d5, d6, dp)
            e1 = e1 + d1
            e2 = e2 + d2
            e3 = e3 + d3
            e4 = e4 + d4
            e5 = e5 + d5
            e6 = e6 + d6
            ep = ep + dp
         end do
      end do
      bins = [e1, e2, e3, e4, e5, e6]
      call efp_carry(bins)
      tot%v = bins
      tot%poison = ep
   end function plane_sum

   subroutine fill_global_evap(state_handle, buf)
      !! Evaporation (kg/m2/s, negative when water leaves).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call surface_flux_diag_water_plane(state%surface_flux, SFW_EVAP, buf)
      end select
   end subroutine fill_global_evap

   subroutine fill_global_lprec(state_handle, buf)
      !! Liquid precipitation (kg/m2/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call surface_flux_diag_water_plane(state%surface_flux, SFW_LPREC, buf)
      end select
   end subroutine fill_global_lprec

   subroutine fill_global_fprec(state_handle, buf)
      !! Frozen precipitation (kg/m2/s).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call surface_flux_diag_water_plane(state%surface_flux, SFW_FPREC, buf)
      end select
   end subroutine fill_global_fprec

   subroutine fill_global_massin_heat(state_handle, buf)
      !! Heat content, relative to 0 degC, of the water that enters (W/m2).
      !! Water that moves as mass takes the temperature of the first live layer.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (state%surface_flux%fw_mass) then
            call fill_net_massin(state_handle, buf)
            call times_surface_impl(size(buf, 1), size(buf, 2), state%multilayer%nz_ml, state%surface_flux%cp, &
                                    state%multilayer%h_layer, state%multilayer%k_top, &
                                    state%multilayer%tracers(state%multilayer%idx_temperature)%c, buf)
         else
            call copy_plane_impl(size(buf, 1), size(buf, 2), state%surface_flux%heat_content_massin, buf)
         end if
      end select
   end subroutine fill_global_massin_heat

   subroutine fill_global_massout_heat(state_handle, buf)
      !! Heat content, relative to 0 degC, of the water that leaves (W/m2, negative when warm).
      !! Water that moves as mass takes the temperature of the first live layer.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (state%surface_flux%fw_mass) then
            call fill_net_massout(state_handle, buf)
            call times_surface_impl(size(buf, 1), size(buf, 2), state%multilayer%nz_ml, state%surface_flux%cp, &
                                    state%multilayer%h_layer, state%multilayer%k_top, &
                                    state%multilayer%tracers(state%multilayer%idx_temperature)%c, buf)
         else
            call copy_plane_impl(size(buf, 1), size(buf, 2), state%surface_flux%heat_content_massout, buf)
         end if
      end select
   end subroutine fill_global_massout_heat

   subroutine fill_global_wfo(state_handle, buf)
      !! All the water that crosses the surface (kg/m2/s): rain, snow, evaporation, runoff, salt restoring, ice melt.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         if (allocated(state%surface_flux%diag_water)) then
            call water_impl(size(buf, 1), size(buf, 2), state%surface_flux%diag_water(1, 1, SFW_LPREC), &
                            state%surface_flux%diag_water(1, 1, SFW_FPREC), state%surface_flux%diag_water(1, 1, SFW_EVAP), &
                            state%surface_flux%diag_water(1, 1, SFW_LRUNOFF), state%surface_flux%diag_water(1, 1, SFW_FRUNOFF), &
                            state%surface_flux%diag_water(1, 1, SFW_VPREC), state%surface_flux%diag_water(1, 1, SFW_ICE_MELT), buf)
         else
            call water_impl(size(buf, 1), size(buf, 2), state%surface_flux%lprec, state%surface_flux%fprec, &
                            state%surface_flux%evap, state%surface_flux%lrunoff, state%surface_flux%frunoff, &
                            state%surface_flux%vprec, state%surface_flux%seaice_melt, buf)
         end if
      end select
   end subroutine fill_global_wfo

   subroutine fill_global_lat_evap(state_handle, buf)
      !! Latent heat of evaporation (W/m2): `hflso` less the two melting parts.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call lat_evap_impl(size(buf, 1), size(buf, 2), state%surface_flux%diag_flux, buf)
      end select
   end subroutine fill_global_lat_evap

   subroutine fill_global_salt_adjust(state_handle, buf)
      !! The mean the salt restoring subtracts to have no net salt flux (kg/m2/s); 0 when it balances by scaling.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call constant_impl(size(buf, 1), size(buf, 2), 1.0e-3_wp*sss_net_shift, buf)
      end select
   end subroutine fill_global_salt_adjust

   subroutine fill_global_mass(state_handle, buf)
      !! Mass of the water column (kg/m2): `rho0` times the thickness of its live layers.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      select type (state => state_handle)
      class is (ocean_state_t)
         call column_impl(size(buf, 1), size(buf, 2), state%multilayer%nz_ml, COLUMN_ONE, state%eos%rho0, &
                          state%multilayer%h_layer, state%multilayer%h_layer, state%multilayer%h_layer, buf)
      end select
   end subroutine fill_global_mass

   subroutine fill_global_heat(state_handle, buf)
      !! Potential temperature times thickness, summed over the column (degC m).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call temp_salt_plane(state_handle, .true., .false., buf)
   end subroutine fill_global_heat

   subroutine fill_global_salt(state_handle, buf)
      !! Practical salinity times thickness, summed over the column (psu m).
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call temp_salt_plane(state_handle, .false., .false., buf)
   end subroutine fill_global_salt

   subroutine fill_global_sst(state_handle, buf)
      !! Potential temperature of the first live layer (degC); 0 where there is none.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call temp_salt_plane(state_handle, .true., .true., buf)
   end subroutine fill_global_sst

   subroutine fill_global_sss(state_handle, buf)
      !! Practical salinity of the first live layer (psu); 0 where there is none.
      class(*), intent(in) :: state_handle
      real(wp), intent(inout) :: buf(:, :, :)
      call temp_salt_plane(state_handle, .false., .true., buf)
   end subroutine fill_global_sss

   subroutine temp_salt_plane(state_handle, temp, surface, buf)
      !! The four planes above: temperature or salinity, at the surface or summed over the column.
      class(*), intent(in) :: state_handle
      logical, intent(in) :: temp, surface
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: it, is, what, nz
      select type (state => state_handle)
      class is (ocean_state_t)
         it = state%multilayer%idx_temperature
         is = state%multilayer%idx_salinity
         nz = state%multilayer%nz_ml
         if (temp) then
            what = COLUMN_T
            if (state%eos%ts_convention == TS_CONS_ABS) what = COLUMN_PT_OF_CT
         else
            what = COLUMN_S
            if (state%eos%ts_convention == TS_CONS_ABS) what = COLUMN_SP_OF_SR
         end if
         if (surface) then
            call surface_impl(size(buf, 1), size(buf, 2), nz, what, state%multilayer%h_layer, state%multilayer%k_top, &
                              state%multilayer%tracers(it)%c, state%multilayer%tracers(is)%c, buf)
         else
            call column_impl(size(buf, 1), size(buf, 2), nz, what, 1.0_wp, state%multilayer%h_layer, &
                             state%multilayer%tracers(it)%c, state%multilayer%tracers(is)%c, buf)
         end if
      end select
   end subroutine temp_salt_plane

   pure function layer_value(what, t, s) result(x)
      !! The quantity `what` (`COLUMN_*`) of a layer with tracers `t`, `s`.
      !$acc routine seq
      integer, intent(in) :: what
      real(wp), intent(in) :: t, s
      real(wp) :: x
      if (what == COLUMN_T) then
         x = t
      else if (what == COLUMN_S) then
         x = s
      else if (what == COLUMN_PT_OF_CT) then
         x = pt_from_ct(s, t)
      else if (what == COLUMN_SP_OF_SR) then
         x = sp_from_sr(s)
      else
         x = 1.0_wp
      end if
   end function layer_value

   pure subroutine column_impl(nx, ny, nz, what, fac, h, t, s, buf)
      !! `fac sum(h x)` over the live layers.
      integer, intent(in) :: nx, ny, nz, what
      real(wp), intent(in) :: fac
      real(wp), intent(in) :: h(nx, ny, nz), t(nx, ny, nz), s(nx, ny, nz)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j, k
      real(wp) :: acc
      do concurrent(j=1:ny, i=1:nx) local(k, acc)
         acc = 0.0_wp
         do k = 1, nz
            if (rdb_vl_is_live(h(i, j, k))) acc = acc + h(i, j, k)*layer_value(what, t(i, j, k), s(i, j, k))
         end do
         buf(i, j, 1) = fac*acc
      end do
   end subroutine column_impl

   pure subroutine surface_impl(nx, ny, nz, what, h, k_top, t, s, buf)
      integer, intent(in) :: nx, ny, nz, what
      real(wp), intent(in) :: h(nx, ny, nz), t(nx, ny, nz), s(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j, k
      do concurrent(j=1:ny, i=1:nx) local(k)
         k = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
         buf(i, j, 1) = 0.0_wp
         if (rdb_vl_is_live(h(i, j, k))) buf(i, j, 1) = layer_value(what, t(i, j, k), s(i, j, k))
      end do
   end subroutine surface_impl

   pure subroutine times_surface_impl(nx, ny, nz, fac, h, k_top, t, buf)
      !! `buf <- fac t buf` with `t` of the first live layer; 0 where there is none.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: fac
      real(wp), intent(in) :: h(nx, ny, nz), t(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j, k
      do concurrent(j=1:ny, i=1:nx) local(k)
         k = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
         if (rdb_vl_is_live(h(i, j, k))) then
            buf(i, j, 1) = fac*t(i, j, k)*buf(i, j, 1)
         else
            buf(i, j, 1) = 0.0_wp
         end if
      end do
   end subroutine times_surface_impl

   pure subroutine copy_plane_impl(nx, ny, src, buf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: src(nx, ny)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = src(i, j)
      end do
   end subroutine copy_plane_impl

   pure subroutine constant_impl(nx, ny, val, buf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: val
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = val
      end do
   end subroutine constant_impl

   pure subroutine water_impl(nx, ny, lprec, fprec, evap, lrunoff, frunoff, vprec, melt, buf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: lprec(nx, ny), fprec(nx, ny), evap(nx, ny), lrunoff(nx, ny)
      real(wp), intent(in) :: frunoff(nx, ny), vprec(nx, ny), melt(nx, ny)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = lprec(i, j) + fprec(i, j) + evap(i, j) + lrunoff(i, j) + frunoff(i, j) + vprec(i, j) + melt(i, j)
      end do
   end subroutine water_impl

   pure subroutine lat_evap_impl(nx, ny, flux, buf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: flux(nx, ny, SFD_NSLOT)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = flux(i, j, SFD_LATENT) - flux(i, j, SFD_FUSION_SNOW) - flux(i, j, SFD_FUSION_RUNOFF)
      end do
   end subroutine lat_evap_impl

#include "rdb_vanished_layer.inc"

end module rdb_ocean_diag_globals
