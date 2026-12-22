!! Ocean-side melt-potential provider for the sea ice (`frzmlt`; roundabout-original).
module rdb_ice_melt_potential
   !! One signed heat-flux field per cell for the sea ice, `frzmlt` [W m-2]:
   !!   `frzmlt > 0`: freezing potential, the standing frazil bank `frazil_heat` [J m-2] over the step;
   !!   `frzmlt < 0`: melt potential, upper-ocean heat above the freezing point.
   !! The signs are exclusive per cell and the bank wins.
   !!
   !! Melt potential `MP = rho*Cp*sum_k dh_k*(T_k - T_f(S_k, p=0))` [J m-2] (after Adcroft et al. 2019),
   !! summed down from the first live layer over `min(hfreeze, h_bl)` metres. `h_bl` is the boundary-layer
   !! depth of the active scheme (KPP `vmix%bl_depth`, EPBL `epbl%mld`); with none, the fixed `hfreeze`.
   !! `MP` is stored raw; `frzmlt = -MP/dt` only where `MP > 0` and the bank is not positive.
   !! `T_f` is the OCEAN EOS liquidus, as in the frazil clamp.
   !!
   !! Contract (heat counted once):
   !!  1. A PROVIDER: it changes no ocean state and debits nothing.
   !!  2. The ocean is debited only through the ice's `fhocn`, never by `-frzmlt`.
   !!  3. Frazil heat was paid when the bank was filled; new ice from the bank must not re-debit it.
   !!  4. The EOS liquidus here and the ice's linear `-depressT*S` (`Tf` on import) are not
   !!     interchangeable; the ice side clamps, not reconciles.
   !!  5. `frzmlt = bank/dt` needs `dt` = the bank's accumulation window (SIS2: once per thermo step,
   !!     before the uptake; CICE hooks: every ice step).
   !!  6. Ghosts of `frzmlt`/`melt_potential` are NOT filled.
   !!  7. Outputs exist only when `[ocean.ice] hfreeze > 0`. With `ice_mask` (0 under an ice shelf)
   !!     both are 0 there: the heat under a shelf is the shelf's, not the sea ice's.
   !!
   !! Non-finite input gives NaN for both outputs of that cell, never a silent zero. Off by default.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use rdb_constants, only: wp, RHO_WATER, H_VANISHED
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_eos, only: eos_t, eos_freezing_point
   implicit none
   private

   public :: ice_melt_potential

contains

   pure subroutine ice_melt_potential(grid, eos, ms, frazil_heat, hfreeze, dt, &
                                      melt_potential, frzmlt, h_bl, ice_mask)
      !! Outer shim: dereference the tracer registry on the host, build the
      !! NaN scalar, forward bare explicit-shape arrays to the device kernel.
      !! No-op when T or S is unregistered.
      type(hgrid_t), intent(in) :: grid
      type(eos_t), intent(in) :: eos
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: frazil_heat(:, :)
         !! Frazil bank [J m-2] (`ocean_sea_ice_t%frazil_heat`).
      real(wp), intent(in) :: hfreeze
         !! Depth cap [m], > 0.
      real(wp), intent(in) :: dt
         !! Step [s], > 0.
      real(wp), intent(inout) :: melt_potential(:, :)
         !! Out: raw melt potential [J m-2].
      real(wp), intent(inout) :: frzmlt(:, :)
         !! Out: signed `frzmlt` [W m-2].
      real(wp), intent(in), optional :: h_bl(:, :)
         !! Boundary-layer depth [m]; absent => fixed `hfreeze`.
      real(wp), intent(in), optional :: ice_mask(:, :)
         !! Where sea ice may exist (0/1); absent: `ms%wet_mask`.  The CICE-port scheme passes its
         !! `hm`, which is 0 under an ice shelf.

      integer :: idx_T, idx_S
      real(wp) :: nan

      idx_T = ms%idx_temperature
      idx_S = ms%idx_salinity
      if (idx_T <= 0 .or. idx_S <= 0) return
      nan = ieee_value(1.0_wp, ieee_quiet_nan)

      if (present(h_bl) .and. present(ice_mask)) then
         call ice_melt_potential_impl(ms%tracers(idx_T)%c, ms%tracers(idx_S)%c, &
                                      ms%h_layer, ice_mask, frazil_heat, h_bl, &
                                      .true., hfreeze, dt, nan, eos, &
                                      melt_potential, frzmlt, grid%nghost, &
                                      ms%nz_ml, grid%nx_total, grid%ny_total)
      else if (present(h_bl)) then
         call ice_melt_potential_impl(ms%tracers(idx_T)%c, ms%tracers(idx_S)%c, &
                                      ms%h_layer, ms%wet_mask, frazil_heat, h_bl, &
                                      .true., hfreeze, dt, nan, eos, &
                                      melt_potential, frzmlt, grid%nghost, &
                                      ms%nz_ml, grid%nx_total, grid%ny_total)
      else if (present(ice_mask)) then
         call ice_melt_potential_impl(ms%tracers(idx_T)%c, ms%tracers(idx_S)%c, &
                                      ms%h_layer, ice_mask, frazil_heat, frazil_heat, &
                                      .false., hfreeze, dt, nan, eos, &
                                      melt_potential, frzmlt, grid%nghost, &
                                      ms%nz_ml, grid%nx_total, grid%ny_total)
      else
         call ice_melt_potential_impl(ms%tracers(idx_T)%c, ms%tracers(idx_S)%c, &
                                      ms%h_layer, ms%wet_mask, frazil_heat, frazil_heat, &
                                      .false., hfreeze, dt, nan, eos, &
                                      melt_potential, frzmlt, grid%nghost, &
                                      ms%nz_ml, grid%nx_total, grid%ny_total)
      end if
   end subroutine ice_melt_potential

   pure subroutine ice_melt_potential_impl(c_T, c_S, h_layer, wet_mask, bank, h_bl, &
                                           use_hbl, hfreeze, dt, nan, eos, &
                                           melt_potential, frzmlt, nghost, nz, nx, ny)
      !! Device kernel over PHYSICAL cells (ghosts untouched).  One thread
      !! per column; the layer loop is sequential inside it.  Dry cells and
      !! land write zeros.
      integer, intent(in) :: nghost, nz, nx, ny
      real(wp), intent(in) :: c_T(nx, ny, nz)
      real(wp), intent(in) :: c_S(nx, ny, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: bank(nx, ny)
      real(wp), intent(in) :: h_bl(nx, ny)
      logical, intent(in) :: use_hbl
      real(wp), intent(in) :: hfreeze, dt, nan
      type(eos_t), intent(in) :: eos
      real(wp), intent(inout) :: melt_potential(nx, ny)
      real(wp), intent(inout) :: frzmlt(nx, ny)

      integer :: i, j, k, i_lo, i_hi, j_lo, j_hi
      real(wp) :: depth, rem, h, dh, t_k, s_k, mp, b, rcp
      logical :: bad

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      rcp = RHO_WATER*eos%c_p

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) &
         local(k, depth, rem, h, dh, t_k, s_k, mp, b, bad)
         mp = 0.0_wp
         b = 0.0_wp
         melt_potential(i, j) = 0.0_wp
         frzmlt(i, j) = 0.0_wp
         if (wet_mask(i, j) > 0.5_wp) then
            bad = .false.
            depth = hfreeze
            if (use_hbl) then
               if (.not. ieee_is_finite(h_bl(i, j))) then
                  bad = .true.
               else
                  depth = min(hfreeze, max(h_bl(i, j), 0.0_wp))
               end if
            end if
            b = bank(i, j)
            if (.not. ieee_is_finite(b)) bad = .true.
            rem = depth
            ! Scan from the surface layer down; a vanished layer is skipped
            ! (the first-live rule), but a NON-FINITE thickness is an error,
            ! not a skipped layer, so the scan checks it itself.
            do k = nz, 1, -1
               if (rem <= 0.0_wp) exit
               h = h_layer(i, j, k)
               if (.not. ieee_is_finite(h)) then
                  bad = .true.
                  exit
               end if
               if (.not. rdb_vl_is_live(h)) cycle
               t_k = c_T(i, j, k)
               s_k = c_S(i, j, k)
               if (.not. (ieee_is_finite(t_k) .and. ieee_is_finite(s_k))) then
                  bad = .true.
                  exit
               end if
               dh = min(h, rem)
               mp = mp + dh*(t_k - eos_freezing_point(eos, s_k, 0.0_wp))
               rem = rem - dh
            end do
            mp = rcp*mp
            if (bad) then
               melt_potential(i, j) = nan
               frzmlt(i, j) = nan
            else
               melt_potential(i, j) = mp
               if (b > 0.0_wp) then
                  frzmlt(i, j) = b/dt
               else if (mp > 0.0_wp) then
                  frzmlt(i, j) = -mp/dt
               end if
            end if
         end if
      end do
   end subroutine ice_melt_potential_impl

#include "rdb_vanished_layer.inc"

end module rdb_ice_melt_potential
