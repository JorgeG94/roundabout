!! Ocean-side frazil accumulator (SIS2 port).
module rdb_ice_frazil
   !! Clamp the ocean SURFACE layer at the seawater freezing point and BANK the removed supercooling
   !! deficit for the sea-ice model (the MOM6/SIS2 frazil limiter on the ocean side of the coupling
   !! seam).
   !!
   !! Physics: after a full outer dynamics step the surface layer (k = nz, bottom-up convention) can be
   !! advected/mixed below the salinity-dependent freezing point `T_f = eos_freezing_point(S, p)`.
   !! Liquid seawater cannot supercool at leading order: the deficit freezes out as frazil crystals
   !! whose latent-heat release warms the water back to T_f.  This kernel raises the surface tracer
   !! temperature to T_f and deposits the heat spent,
   !!
   !!   deficit = ρ·Cp·h_surf·(T_f − T)⁺   [J/m²],
   !!
   !! into the persistent `frazil_heat` bank on the ice slot.  ENERGY CONSERVING by construction: the
   !! sensible heat ADDED to the ocean equals the latent heat the ice model spends forming new ice from
   !! the same bank.
   !!
   !! The matching content increment `h·(T_f − T)` (K·m) is mirrored into the slot's
   !! `heat_budget_frazil` contributor so the global heat budget (`rdb_ocean_budgets`) closes.
   !!
   !! **Ice-shelf cavity.** With `ice_mask` (0 under the shelf) nothing is clamped or banked there: the
   !! deficit stays in the water and the basal-melt solve freezes it onto the shelf (`heat_cavity > 0`),
   !! so it is counted once. MOM6 instead clamps there and gives that frazil to the shelf.
   !!
   !! Runs ONCE per outer step on the FINAL (post-RK2-average, post-remap) tracer state: clamping inside
   !! the RK2 stages would not bound the averaged result.  Gated at the driver on `state%ice%enable`.
   use rdb_constants, only: wp, RHO_WATER, H_VANISHED, H_DIV_EPS, GRAVITY
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_eos, only: eos_t, eos_freezing_point
   implicit none
   private

   public :: ice_frazil_accumulate
   public :: ice_frazil_accumulate_column

contains

   pure subroutine ice_frazil_accumulate(grid, eos, ms, frazil_heat, &
                                         heat_budget_frazil, ice_mask)
      !! Outer shim (outer-shim + flat-impl pattern): dereference the tracer registry
      !! (`ms%tracers(idx)%c`) on the HOST and forward bare arrays to the device kernel (NVHPC stdpar
      !! cannot follow the array-of-derived-types indirection inside a do-concurrent body).  No-op when
      !! either S or T is unregistered.
      type(hgrid_t), intent(in) :: grid
      type(eos_t), intent(in) :: eos
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(inout) :: frazil_heat(:, :)
         !! Persistent supercooling bank (J/m²) on the ice slot —
         !! `ocean_sea_ice_t%frazil_heat`, device-mapped by the slot's
         !! `enter_data`.
      real(wp), intent(inout) :: heat_budget_frazil(:, :, :)
         !! Heat-budget contributor accumulator (K·m per cell) —
         !! `ocean_sea_ice_t%heat_budget_frazil`.
      real(wp), intent(in), optional :: ice_mask(:, :)
         !! Where sea ice may exist (0/1); absent: `ms%wet_mask`.  The CICE-port scheme passes its
         !! `hm`, which is 0 under an ice shelf.

      integer :: idx_T, idx_S

      idx_T = ms%idx_temperature
      idx_S = ms%idx_salinity
      if (idx_T <= 0 .or. idx_S <= 0) return

      if (present(ice_mask)) then
         call ice_frazil_accumulate_impl(ms%tracers(idx_T)%c, &
                                         ms%tracers(idx_S)%c, &
                                         ms%h_layer, ice_mask, &
                                         frazil_heat, heat_budget_frazil, &
                                         eos, grid%nghost, &
                                         ms%nz_ml, grid%nx_total, grid%ny_total)
      else
         call ice_frazil_accumulate_impl(ms%tracers(idx_T)%c, &
                                         ms%tracers(idx_S)%c, &
                                         ms%h_layer, ms%wet_mask, &
                                         frazil_heat, heat_budget_frazil, &
                                         eos, grid%nghost, &
                                         ms%nz_ml, grid%nx_total, grid%ny_total)
      end if
   end subroutine ice_frazil_accumulate

   pure subroutine ice_frazil_accumulate_impl(c_T, c_S, h_layer, wet_mask, &
                                              frazil_heat, heat_budget_frazil, &
                                              eos, nghost, nz, nx, ny)
      !! Device kernel over PHYSICAL surface cells (ghosts excluded: their wrap / exchange rebuilds
      !! them, so clamping them would double-count the bank). Per wet cell at `k = nz`, with
      !! `T_f = eos_freezing_point(S, 0)`: if `T < T_f`, `frazil_heat += rho*Cp*h*(T_f - T)` and
      !! `c_T = T_f`. Under `cons_abs` T, S, T_f are CT, SA and the CT liquidus, with no conversion.
      !! Surface pressure is 0 (as the surface-flux kernels). Vanished columns and land are skipped.
      !! The conditional write is an inner `if`, not a `do concurrent` mask header (`dc_audit.py --strict`).
      integer, intent(in) :: nghost, nz, nx, ny
      real(wp), intent(inout) :: c_T(nx, ny, nz)
      real(wp), intent(in) :: c_S(nx, ny, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(inout) :: frazil_heat(nx, ny)
      real(wp), intent(inout) :: heat_budget_frazil(nx, ny, 1)
      type(eos_t), intent(in) :: eos

      integer :: i, j, k_sfc, i_lo, i_hi, j_lo, j_hi
      real(wp) :: h, t_sfc, s_sfc, t_f, d_htr, c_p

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      c_p = eos%c_p

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(k_sfc, h, t_sfc, s_sfc, t_f, d_htr)
         k_sfc = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, nz)
         h = h_layer(i, j, k_sfc)
         if (wet_mask(i, j) > 0.5_wp .and. rdb_vl_is_live(h)) then
            t_sfc = c_T(i, j, k_sfc)
            s_sfc = c_S(i, j, k_sfc)
            t_f = eos_freezing_point(eos, s_sfc, 0.0_wp)
            if (t_sfc < t_f) then
               d_htr = h*(t_f - t_sfc)
               frazil_heat(i, j) = frazil_heat(i, j) &
                                   + RHO_WATER*c_p*d_htr
               heat_budget_frazil(i, j, 1) = heat_budget_frazil(i, j, 1) + d_htr
               ! Exact clamp: T_after == T_f.
               c_T(i, j, k_sfc) = t_f
            end if
         end if
      end do
   end subroutine ice_frazil_accumulate_impl

   pure subroutine ice_frazil_accumulate_column(grid, eos, ms, frazil_heat, &
                                                heat_budget_frazil, &
                                                pressure_dependent, reclaim, ice_mask)
      !! Full-column, optionally pressure-dependent frazil with reclaim (`[ocean.ice] frazil_column`; OM3
      !! `FRAZIL` + `PRESSURE_DEPENDENT_FRAZIL` + `RECLAIM_FRAZIL`).  Outer shim: dereferences the tracer
      !! registry on the host and forwards bare arrays to `ice_frazil_accumulate_column_impl`.  No-op when
      !! S or T is unregistered.  The surface-only `ice_frazil_accumulate` is the default path.
      type(hgrid_t), intent(in) :: grid
      type(eos_t), intent(in) :: eos
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(inout) :: frazil_heat(:, :)
         !! Persistent frazil bank F (J/m2), `ocean_sea_ice_t%frazil_heat`.
      real(wp), intent(inout) :: heat_budget_frazil(:, :, :)
         !! Heat-budget contributor (K.m per cell).
      logical, intent(in) :: pressure_dependent
         !! Evaluate T_f at the layer-centre hydrostatic pressure.
      logical, intent(in) :: reclaim
         !! Spend the standing bank F on a warm surface layer first.
      real(wp), intent(in), optional :: ice_mask(:, :)
         !! Where sea ice may exist (0/1); absent: `ms%wet_mask`.  The CICE-port scheme passes its
         !! `hm`, which is 0 under an ice shelf.

      integer :: idx_T, idx_S

      idx_T = ms%idx_temperature
      idx_S = ms%idx_salinity
      if (idx_T <= 0 .or. idx_S <= 0) return

      if (present(ice_mask)) then
         call ice_frazil_accumulate_column_impl(ms%tracers(idx_T)%c, &
                                                ms%tracers(idx_S)%c, &
                                                ms%h_layer, ice_mask, &
                                                frazil_heat, heat_budget_frazil, &
                                                eos, pressure_dependent, reclaim, &
                                                grid%nghost, ms%nz_ml, &
                                                grid%nx_total, grid%ny_total)
      else
         call ice_frazil_accumulate_column_impl(ms%tracers(idx_T)%c, &
                                                ms%tracers(idx_S)%c, &
                                                ms%h_layer, ms%wet_mask, &
                                                frazil_heat, heat_budget_frazil, &
                                                eos, pressure_dependent, reclaim, &
                                                grid%nghost, ms%nz_ml, &
                                                grid%nx_total, grid%ny_total)
      end if
   end subroutine ice_frazil_accumulate_column

   pure subroutine ice_frazil_accumulate_column_impl(c_T, c_S, h_layer, wet_mask, &
                                                     frazil_heat, heat_budget_frazil, &
                                                     eos, pressure_dependent, reclaim, &
                                                     nghost, nz, nx, ny)
      !! Device kernel, one thread per PHYSICAL wet column, serial in k. T, S, T_f are CT, SA and the CT
      !! liquidus under `cons_abs` (potential T, practical S otherwise). `hc = rho c_p h`.
      !! Pressure: with `pressure_dependent`, layer-centre `p_k = g rho0 (sum_{m>k} h_m + h_k/2)`; else 0.
      !! 1. Reclaim: if the bank `F > 0` and the surface layer is above `T_f`, it cools by `F/hc` (or
      !!    to `T_f` with F reduced), so the bank is spent against surface warmth first.
      !! 2. Bottom-up sweep, carry `c` (J/m2). A VANISHED layer (`h <= H_VANISHED`) can only freeze;
      !!    warmer layers absorb the carry, so frazil formed at depth is re-melted above. `H_DIV_EPS`
      !!    layers are skipped.
      !! 3. Hand-off `F += c` (J/m2, positive = heat the ice must spend). The column's ocean heat change
      !!    is `c_final - F_reclaimed`; `heat_budget_frazil` accumulates `sum(h*Delta c_T)` for `src`.
      integer, intent(in) :: nghost, nz, nx, ny
      real(wp), intent(inout) :: c_T(nx, ny, nz)
      real(wp), intent(in) :: c_S(nx, ny, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(inout) :: frazil_heat(nx, ny)
      real(wp), intent(inout) :: heat_budget_frazil(nx, ny, 1)
      type(eos_t), intent(in) :: eos
      logical, intent(in) :: pressure_dependent, reclaim

      integer :: i, j, k, m, k_sfc, i_lo, i_hi, j_lo, j_hi
      real(wp) :: h, t_k, s_k, t_f, p_k, hc, c, f_bank, dsum, gr, new_t, c_p

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      gr = GRAVITY*eos%rho0
      c_p = eos%c_p

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) &
         local(k, m, k_sfc, h, t_k, s_k, t_f, p_k, hc, c, f_bank, dsum, new_t)
         k_sfc = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, nz)
         if (wet_mask(i, j) > 0.5_wp .and. rdb_vl_is_live(h_layer(i, j, k_sfc))) then
            c = 0.0_wp
            dsum = 0.0_wp
            f_bank = frazil_heat(i, j)

            ! ---- 1. reclaim on the surface layer ----
            if (reclaim .and. f_bank > 0.0_wp) then
               h = h_layer(i, j, k_sfc)
               t_k = c_T(i, j, k_sfc)
               s_k = c_S(i, j, k_sfc)
               p_k = 0.0_wp
               if (pressure_dependent) p_k = 0.5_wp*gr*h
               t_f = eos_freezing_point(eos, s_k, p_k)
               if (t_k > t_f) then
                  hc = RHO_WATER*c_p*h
                  if (f_bank <= hc*(t_k - t_f)) then
                     new_t = t_k - f_bank/hc
                     f_bank = 0.0_wp
                  else
                     f_bank = f_bank - hc*(t_k - t_f)
                     new_t = t_f
                  end if
                  dsum = dsum + h*(new_t - t_k)
                  c_T(i, j, k_sfc) = new_t
               end if
            end if

            ! ---- 2. bottom-up sweep with the carry ----
            do k = 1, nz
               h = h_layer(i, j, k)
               if (h <= H_DIV_EPS) cycle
               t_k = c_T(i, j, k)
               if (t_k < 1.0_wp .or. c > 0.0_wp) then
                  s_k = c_S(i, j, k)
                  p_k = 0.0_wp
                  if (pressure_dependent) then
                     p_k = 0.5_wp*gr*h_layer(i, j, nz)
                     do m = nz - 1, k, -1
                        p_k = p_k + 0.5_wp*gr*(h_layer(i, j, m + 1) + h_layer(i, j, m))
                     end do
                  end if
                  t_f = eos_freezing_point(eos, s_k, p_k)
                  hc = RHO_WATER*c_p*h
                  if (.not. rdb_vl_is_live(h)) then
                     if (t_k < t_f) then
                        c = c + hc*(t_f - t_k)
                        dsum = dsum + h*(t_f - t_k)
                        c_T(i, j, k) = t_f
                     end if
                  else if (c > 0.0_wp .or. t_k < t_f) then
                     if (c + hc*(t_f - t_k) < 0.0_wp) then
                        new_t = t_k - c/hc
                        c = 0.0_wp
                     else
                        c = c + hc*(t_f - t_k)
                        new_t = t_f
                     end if
                     dsum = dsum + h*(new_t - t_k)
                     c_T(i, j, k) = new_t
                  end if
               end if
            end do

            ! ---- 3. hand-off ----
            frazil_heat(i, j) = f_bank + c
            heat_budget_frazil(i, j, 1) = heat_budget_frazil(i, j, 1) + dsum
         end if
      end do
   end subroutine ice_frazil_accumulate_column_impl

#include "rdb_vanished_layer.inc"

#include "rdb_tracer_conc.inc"

end module rdb_ice_frazil
