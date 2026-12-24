!! New (frazil) sea ice formed in open water from the ocean's freezing
!! potential, partitioned between category 1 and the existing ice.
module rdb_ice_new_ice
   ! SPDX-License-Identifier: BSD-3-Clause
   !
   ! Ported from CICE/Icepack (CICE Consortium, https://github.com/CICE-Consortium).
   ! Upstream: Icepack 9a1f3e4 (Icepack 1.5.3+14), module icepack_therm_itd
   ! (add_new_ice, the Bitz-Lipscomb branch).
   ! Translated to roundabout's do-concurrent/GPU form (pure per-cell routines,
   ! integer error flags, no optional arguments or allocatables) and modified by
   ! the roundabout developers; see NOTICE for the full notice.
   !
   ! Copyright 1998-2026, Triad National Security, LLC. All rights reserved.
   ! Redistribution and use in source and binary forms, with or without
   ! modification, are permitted under the BSD-3-Clause conditions reproduced in
   ! NOTICE. THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS
   ! AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES ARE
   ! DISCLAIMED (full disclaimer in NOTICE).
   !
   ! Original authors (from the upstream headers): William H. Lipscomb,
   ! Elizabeth C. Hunke (LANL), C. M. Bitz (UW).
   ! Physics: Bitz and Lipscomb (1999, JGR 104 15669); Lipscomb (2001, JGR 106).
   !
   !! **Physics.** The ocean has booked the latent heat of the frazil already; the ice gets the freezing potential
   !! `frzmlt` [W m-2, > 0] as a new-ice volume per cell area `V = frzmlt*dt/(rhoi*Lfresh)` (enthalpy
   !! `qi0new = -rhoi*Lfresh`, Bitz and Lipscomb 1999). It NEVER writes `fhocn`: the heat is not charged twice.
   !!
   !! **Partition** (`hi0max = 0.9*hin_max(1)`; `aice0` open water): if `aice0 > puny`, `hi0new = max(V/aice0, hfrazilmin)`;
   !! where `hi0new > hi0max` and ice is present, the new ice fills ALL open water at `hi0max` and the surplus spreads
   !! as uniform thickness `hsurp = vsurp/aice` over the existing categories. Otherwise the new ice covers `V/hi0new`
   !! (`hfrazilmin` bounds the AREA, never the volume). If `aice0 <= puny`, the whole volume spreads, `hsurp = V/aice`.
   !! New area and volume go into category 1; `Tsfc` is the area-weighted mean with `Tf`, capped at 0. The spread runs FIRST.
   !!
   !! **Fluxes** (per unit CELL area and second; every producer ADDS). With `update_ocn_f`: `fresh += -rhoi*V/dt`,
   !! `fsalt += ice_ref_salinity*1e-3*(-rhoi*V/dt)`. Without it both are zero, and the ice gains mass and salt the
   !! ocean never loses: legal but NOT conservative (`[ocean.forcing] freshwater = "mass"` refuses it). `frazil_vol += V`
   !! (ONE call per step is the contract).
   !!
   !! **Bank (roundabout addition).** The ocean-side frazil clamp banks its heat. `ice_new_ice_step` spends it where
   !! `frzmlt > 0`, the cell is wet and no fatal bit is raised (bank reset to 0); a dry or fatal cell keeps its bank.
   !!
   !! **Errors.** For `frzmlt <= 0` nothing is touched (a NaN `frzmlt` sets `ICE_ERR_NONFINITE`). Otherwise a non-finite
   !! state or `Tf` sets `ICE_ERR_NONFINITE`; `aicen < -puny` at entry or open water `< -puny` at exit sets
   !! `ICE_ERR_NEW_ICE_AREA`. Entry failures leave the cell untouched; the exit failure leaves outputs UNSPECIFIED (fatal).
   !!
   !! Dropped upstream branches (inert here): mushy thermodynamics, `cpl_frazil = "external"`,
   !! `saltflux_option = "prognostic"` (refused), floe-size distribution, tracers, BGC, `conserv_check`.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int32
   use rdb_constants, only: wp
   use rdb_ice_cice_state, only: ice_cice_state_t
   use rdb_ice_errors, only: ICE_ERR_NONFINITE, ICE_ERR_NEW_ICE_AREA, ICE_ERR_FATAL_MASK
   use rdb_ice_flux_state, only: ice_flux_t
   use rdb_ice_step_work, only: ice_step_work_t
   implicit none
   private

   public :: ice_add_new_ice_cell, ice_new_ice_step
   public :: NEW_ICE_HI0MAX_FRAC

   real(wp), parameter :: NEW_ICE_HI0MAX_FRAC = 0.9_wp
      !! `hi0max = NEW_ICE_HI0MAX_FRAC*hin_max(1)` (not too close to the bound).
   real(wp), parameter :: NEW_ICE_BIGNUM = 1.0e30_wp
      !! `hi0max` for a single category (upstream `bignum`).

contains

   pure subroutine ice_add_new_ice_cell(i, j, nx, ny, ncat, nilyr, dt, frzmlt, Tf, hin_max1, &
                                        rhoi, Lfresh, puny, hfrazilmin, ice_ref_salinity, update_ocn_f, &
                                        salinz, aicen, vicen, Tsfcn, qicen, sicen, aice0, &
                                        fresh, fsalt, frazil_vol, ierr)
      !! Add new ice of freezing potential `frzmlt` [W m-2] to cell `(i, j)` (module header). `hin_max1 = hin_max(1)`;
      !! `salinz(nilyr)` is the BL99 new-ice salinity profile. `Tf` is the ICE-side freezing temperature (linear
      !! `-depressT*sss`). `aice` and open water are RECOMPUTED here; the incoming `aice0` is never read, and is
      !! written (post-fill open water) when `frzmlt > 0` and no entry error occurs. `aicen, vicen, Tsfcn, qicen,
      !! sicen` are updated in place; `fresh, fsalt, frazil_vol` ADD.
      !$omp declare target
      integer, value :: i, j
      integer, intent(in) :: nx, ny, ncat, nilyr
      real(wp), intent(in) :: dt, frzmlt, Tf, hin_max1, rhoi, Lfresh, puny, hfrazilmin, ice_ref_salinity
      logical, intent(in) :: update_ocn_f
      real(wp), intent(in) :: salinz(nilyr)
      real(wp), intent(inout) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), Tsfcn(nx, ny, ncat)
      real(wp), intent(inout) :: qicen(nx, ny, ncat, nilyr), sicen(nx, ny, ncat, nilyr)
      real(wp), intent(inout) :: aice0(nx, ny), fresh(nx, ny), fsalt(nx, ny), frazil_vol(nx, ny)
      integer(int32), intent(inout) :: ierr(nx, ny)
      integer :: n, k
      logical :: bad
      real(wp) :: aice, hi0max, qi0new, vi0new, ai0mod, hi0new, ai0new, hsurp, vsurp, vtmp
      real(wp) :: dfresh, dfsalt, area1, vice1, dan, vin1, a0, vfrz

      if (.not. ieee_is_finite(frzmlt)) then
         ierr(i, j) = ior(ierr(i, j), ICE_ERR_NONFINITE)
         return
      end if
      if (.not. (frzmlt > 0.0_wp)) return          ! fnew = 0: bitwise no-op

      ! Entry guard: every input read is checked before anything is written.
      bad = .not. (ieee_is_finite(Tf) .and. ieee_is_finite(Tsfcn(i, j, 1)))
      do n = 1, ncat
         if (.not. (ieee_is_finite(aicen(i, j, n)) .and. ieee_is_finite(vicen(i, j, n)))) bad = .true.
         do k = 1, nilyr
            if (.not. (ieee_is_finite(qicen(i, j, n, k)) .and. ieee_is_finite(sicen(i, j, n, k)))) bad = .true.
         end do
      end do
      if (bad) then
         ierr(i, j) = ior(ierr(i, j), ICE_ERR_NONFINITE)
         return
      end if
      bad = .false.
      aice = 0.0_wp
      do n = 1, ncat
         if (aicen(i, j, n) < -puny) bad = .true.
         aice = aice + aicen(i, j, n)
      end do
      if (bad) then
         ierr(i, j) = ior(ierr(i, j), ICE_ERR_NEW_ICE_AREA)
         return
      end if
      a0 = max(1.0_wp - aice, 0.0_wp)

      if (ncat > 1) then
         hi0max = hin_max1*NEW_ICE_HI0MAX_FRAC
      else
         hi0max = NEW_ICE_BIGNUM
      end if
      qi0new = -rhoi*Lfresh
      vi0new = -frzmlt*dt/qi0new                    ! qi0new < 0
      vfrz = vi0new                                 ! volume before the partition

      ! Partition of the volume (scalars only; nothing is written yet).
      hsurp = 0.0_wp
      hi0new = 0.0_wp
      ai0new = 0.0_wp
      vin1 = 0.0_wp
      dan = 0.0_wp
      if (vi0new > 0.0_wp) then
         ai0mod = a0
         if (ai0mod > puny) then
            hi0new = max(vi0new/ai0mod, hfrazilmin)
            if (hi0new > hi0max .and. ai0mod + puny < 1.0_wp) then
               hi0new = hi0max
               ai0new = ai0mod
               vsurp = vi0new - ai0new*hi0new
               hsurp = vsurp/aice
               vi0new = ai0new*hi0new
            else
               ai0new = vi0new/hi0new
            end if
         else                                        ! closed ice: spread everything
            hsurp = vi0new/aice
            vi0new = 0.0_wp
         end if
         dan = ai0new
         vin1 = vi0new
      end if

      ! Fluxes to the ocean: mass and salt only, never heat.
      frazil_vol(i, j) = frazil_vol(i, j) + vfrz
      dfresh = 0.0_wp
      if (update_ocn_f) dfresh = -rhoi*vfrz/dt
      dfsalt = ice_ref_salinity*0.001_wp*dfresh
      fresh(i, j) = fresh(i, j) + dfresh
      fsalt(i, j) = fsalt(i, j) + dfsalt

      if (hsurp > 0.0_wp) then                       ! spread over every category
         do n = 1, ncat
            vsurp = hsurp*aicen(i, j, n)
            vtmp = vicen(i, j, n) + vsurp
            vicen(i, j, n) = vtmp
            do k = 1, nilyr
               vsurp = hsurp*aicen(i, j, n)
               vtmp = vicen(i, j, n) - vsurp
               if (vicen(i, j, n) > 0.0_wp) then
                  qicen(i, j, n, k) = (qicen(i, j, n, k)*vtmp + qi0new*vsurp)/vicen(i, j, n)
                  sicen(i, j, n, k) = (sicen(i, j, n, k)*vtmp + salinz(k)*vsurp)/vicen(i, j, n)
               end if
            end do
         end do
      end if

      if (dan > 0.0_wp .and. vin1 > 0.0_wp) then      ! new ice into category 1
         area1 = aicen(i, j, 1)
         vice1 = vicen(i, j, 1)
         aicen(i, j, 1) = aicen(i, j, 1) + dan
         a0 = a0 - dan
         vicen(i, j, 1) = vicen(i, j, 1) + vin1
         Tsfcn(i, j, 1) = (Tsfcn(i, j, 1)*area1 + Tf*dan)/aicen(i, j, 1)
         Tsfcn(i, j, 1) = min(Tsfcn(i, j, 1), 0.0_wp)
         do k = 1, nilyr
            if (vicen(i, j, 1) > 0.0_wp) then
               qicen(i, j, 1, k) = (qicen(i, j, 1, k)*vice1 + qi0new*vin1)/vicen(i, j, 1)
               sicen(i, j, 1, k) = (sicen(i, j, 1, k)*vice1 + salinz(k)*vin1)/vicen(i, j, 1)
            end if
         end do
      end if
      aice0(i, j) = a0
      if (a0 < -puny) ierr(i, j) = ior(ierr(i, j), ICE_ERR_NEW_ICE_AREA)
   end subroutine ice_add_new_ice_cell

   subroutine ice_new_ice_step(cice, flux, work, i_lo, i_hi, j_lo, j_hi, dt)
      !! Step driver over the owned cells `i_lo:i_hi, j_lo:j_hi`: new ice where `work%wet` and
      !! `work%frzmlt > 0`, then the bank reset described in the module header (a cell already
      !! carrying a fatal bit is not processed and keeps its bank; the reset is gated on the
      !! WHOLE error word, so a fatal bit raised by this call keeps it too).
      !! Reads `cice%p`, `cice%hin_max` and `work%salinz, wet, frzmlt, Tf`; updates `work%bank`, the
      !! category state `cice%aicen, vicen, Tsfcn, qicen, sicen`, `cice%aice0`, `cice%ice_err` and the
      !! fluxes `flux%fresh, fsalt, frazil_vol`.  The objects are unpacked into the explicit-shape
      !! kernel here.  `cice%hin_max` is read on the HOST (static after setup); every other
      !! array must be device-present on an offload build.  `cice%p` is read on the host (scalars go
      !! into the kernel).
      type(ice_cice_state_t), intent(inout) :: cice
      type(ice_flux_t), intent(inout) :: flux
      type(ice_step_work_t), intent(inout) :: work
      integer, intent(in) :: i_lo, i_hi, j_lo, j_hi
      real(wp), intent(in) :: dt

      call new_ice_impl(cice%nx, cice%ny, cice%ncat, cice%nilyr, i_lo, i_hi, j_lo, j_hi, dt, &
                        cice%p%c%rhoi, cice%p%c%Lfresh, cice%p%c%puny, &
                        cice%p%thermo%hfrazilmin, cice%p%thermo%ice_ref_salinity, cice%p%thermo%update_ocn_f, &
                        cice%hin_max(1), &
                        work%salinz, work%wet, work%frzmlt, work%bank, work%Tf, cice%aicen, cice%vicen, &
                        cice%Tsfcn, cice%qicen, cice%sicen, cice%aice0, &
                        flux%fresh, flux%fsalt, flux%frazil_vol, cice%ice_err)
   end subroutine ice_new_ice_step

   subroutine new_ice_impl(nx, ny, ncat, nilyr, i_lo, i_hi, j_lo, j_hi, dt, rhoi, Lfresh, puny, &
                           hfrazilmin, sref, update_ocn_f, hin_max1, salinz, wet, frzmlt, bank, Tf, &
                           aicen, vicen, Tsfcn, qicen, sicen, aice0, fresh, fsalt, frazil_vol, ierr)
      integer, intent(in) :: nx, ny, ncat, nilyr, i_lo, i_hi, j_lo, j_hi
      real(wp), intent(in) :: dt, rhoi, Lfresh, puny, hfrazilmin, sref, hin_max1
      logical, intent(in) :: update_ocn_f
      real(wp), intent(in) :: salinz(nilyr)
      logical, intent(in) :: wet(nx, ny)
      real(wp), intent(in) :: frzmlt(nx, ny), Tf(nx, ny)
      real(wp), intent(inout) :: bank(nx, ny)
      real(wp), intent(inout) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), Tsfcn(nx, ny, ncat)
      real(wp), intent(inout) :: qicen(nx, ny, ncat, nilyr), sicen(nx, ny, ncat, nilyr)
      real(wp), intent(inout) :: aice0(nx, ny), fresh(nx, ny), fsalt(nx, ny), frazil_vol(nx, ny)
      integer(int32), intent(inout) :: ierr(nx, ny)
      integer :: i, j

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi)
         if (wet(i, j) .and. iand(ierr(i, j), ICE_ERR_FATAL_MASK) == 0_int32) then
            call ice_add_new_ice_cell(i, j, nx, ny, ncat, nilyr, dt, frzmlt(i, j), Tf(i, j), hin_max1, &
                                      rhoi, Lfresh, puny, hfrazilmin, sref, update_ocn_f, salinz, &
                                      aicen, vicen, Tsfcn, qicen, sicen, aice0, fresh, fsalt, frazil_vol, ierr)
            if (frzmlt(i, j) > 0.0_wp .and. iand(ierr(i, j), ICE_ERR_FATAL_MASK) == 0_int32) then
               bank(i, j) = 0.0_wp
            end if
         end if
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine new_ice_impl

end module rdb_ice_new_ice
