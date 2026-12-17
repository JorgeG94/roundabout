!! Thermodynamic tail of an ice step (`therm2`): rain, thickness-distribution
!! remap, new ice, lateral melt and clean-up, in staged launches over the SoA state.
module rdb_ice_therm2
   ! SPDX-License-Identifier: BSD-3-Clause
   !
   ! Ported from CICE/Icepack (CICE Consortium, https://github.com/CICE-Consortium).
   ! Upstream: Icepack 9a1f3e4 (Icepack 1.5.3+14), module icepack_therm_itd
   ! (icepack_step_therm2: the ORDER of the stages and their conditions; the stages
   ! themselves live in the modules that own them).
   ! Translated to roundabout's do-concurrent/GPU form (one pure per-cell routine
   ! over the SoA state, integer error flags, no optional arguments or
   ! allocatables) and modified by the roundabout developers; see NOTICE for the
   ! full notice.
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
   ! Physics: Lipscomb (2001, JGR 106 13989); Bitz and Lipscomb (1999, JGR 104
   ! 15669); Maykut and Perovich (1987, JGR 92 7032); Steele (1992, JGR 97 17729).
   !
   !! Thermodynamic tail of an ice step, per owned wet cell in upstream order: (1) rain, `fresh += frain*aice`
   !! (rain is never stored in the ice); (2) linear thickness-distribution remap (`ice_linear_itd_cell`) from the
   !! start-of-step `aicen_init, vicen_init`; (3) new ice where `frzmlt > 0`; (4) lateral melt with `rside`
   !! from therm1; (5) clean-up (`ice_cleanup_itd_cell`): rebin, zap vanishing categories and bad snow, then the
   !! cell aggregates. `frzmlt` is one signed field: only its positive part (the banked freezing potential) is read.
   !! New ice spends `frzmlt*dt` and never writes `fhocn` (the ocean already paid the latent heat).
   !! Four `do concurrent (j, i)` sweeps, staged so each kernel keeps its own register footprint. A cell already
   !! carrying a FATAL bit is skipped; a counted `ICE_ERR_REMAP_FALLBACK` is not.
   !! The ICE-side freezing temperature `Tf` is `-depressT*sss`. The ocean is debited only through `fhocn`.
   use, intrinsic :: iso_fortran_env, only: int32
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp
   use rdb_ice_errors, only: ICE_ERR_NONFINITE, ICE_ERR_FATAL_MASK
   use rdb_ice_cice_state, only: ice_cice_state_t
   use rdb_ice_flux_state, only: ice_flux_t
   use rdb_ice_step_work, only: ice_step_work_t
   use rdb_ice_itd_linear, only: ice_linear_itd_cell
   use rdb_ice_new_ice, only: ice_add_new_ice_cell
   use rdb_ice_lateral_melt, only: ice_lateral_melt_cell
   use rdb_ice_itd_cleanup, only: ice_cleanup_itd_cell
   implicit none
   private

   public :: ice_step_therm2
   public :: ICE_THERM2_ALL, ICE_THERM2_REMAP, ICE_THERM2_NEWICE, ICE_THERM2_LATERAL, ICE_THERM2_CLEANUP

   integer, parameter :: ICE_THERM2_ALL = 0
      !! `stage` selector: every sweep (the production call).
   integer, parameter :: ICE_THERM2_REMAP = 1
      !! `stage` selector: the rain term and the remap only (sweep A).
   integer, parameter :: ICE_THERM2_NEWICE = 2
      !! `stage` selector: new ice only (sweep B).
   integer, parameter :: ICE_THERM2_LATERAL = 3
      !! `stage` selector: lateral melt only (sweep C).
   integer, parameter :: ICE_THERM2_CLEANUP = 4
      !! `stage` selector: the clean-up and the aggregates only (sweep D).
   public :: ice_therm2_remap_cell, ice_therm2_newice_cell, ice_therm2_lateral_cell, ice_therm2_cleanup_cell

contains

   pure subroutine ice_therm2_remap_cell(i, j, nx, ny, ncat, nilyr, nslyr, do_linear_itd, rhos, Lfresh, hi_min, puny, &
                                         hin_max, Tf, frzmlt, frain, rside, aice, aicen_init, vicen_init, &
                                         aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, fresh, ierr)
      !! Stage A for cell `(i, j)`: finite check of `aice, frain, rside, frzmlt, Tf` and of the area sum
      !! (`ICE_ERR_NONFINITE`, cell untouched), the rain term `fresh += frain*aice` with the ENTRY
      !! aggregate `aice(i, j)` (read only), then the linear remap where `do_linear_itd` and the area
      !! sum exceeds `puny`.  Skipped for a cell with a fatal bit.
      !$omp declare target
      integer, value :: i, j
      integer, intent(in) :: nx, ny, ncat, nilyr, nslyr
      logical, intent(in) :: do_linear_itd
      real(wp), intent(in) :: rhos, Lfresh, hi_min, puny
      real(wp), intent(in) :: hin_max(0:ncat)
      real(wp), intent(in) :: Tf, frzmlt, frain, rside
      real(wp), intent(in) :: aice(nx, ny), aicen_init(nx, ny, ncat), vicen_init(nx, ny, ncat)
      real(wp), intent(inout) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), vsnon(nx, ny, ncat)
      real(wp), intent(inout) :: Tsfcn(nx, ny, ncat), qicen(nx, ny, ncat, nilyr)
      real(wp), intent(inout) :: sicen(nx, ny, ncat, nilyr), qsnon(nx, ny, ncat, nslyr)
      real(wp), intent(inout) :: fresh(nx, ny)
      integer(int32), intent(inout) :: ierr(nx, ny)

      integer :: n
      real(wp) :: a_in, tot, aice_l, aice0_l

      if (iand(ierr(i, j), ICE_ERR_FATAL_MASK) /= 0_int32) return
      a_in = aice(i, j)
      if (.not. (ieee_is_finite(a_in) .and. ieee_is_finite(frain) .and. ieee_is_finite(rside) .and. &
                 ieee_is_finite(frzmlt) .and. ieee_is_finite(Tf))) then
         ierr(i, j) = ior(ierr(i, j), ICE_ERR_NONFINITE)
         return
      end if
      fresh(i, j) = fresh(i, j) + frain*a_in
      tot = 0.0_wp
      do n = 1, ncat
         tot = tot + aicen(i, j, n)
      end do
      if (.not. ieee_is_finite(tot)) then
         ierr(i, j) = ior(ierr(i, j), ICE_ERR_NONFINITE)
         return
      end if
      if (do_linear_itd .and. tot > puny) then
         call ice_linear_itd_cell(i, j, nx, ny, ncat, nilyr, nslyr, hin_max, aicen_init, vicen_init, &
                                  aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, &
                                  Tf, rhos, Lfresh, hi_min, puny, .false., aice_l, aice0_l, ierr)
      end if
   end subroutine ice_therm2_remap_cell

   pure subroutine ice_therm2_newice_cell(i, j, nx, ny, ncat, nilyr, dt, rhoi, Lfresh, puny, sref, hfrazilmin, &
                                          update_ocn_f, hin_max, salinz, Tf, frzmlt, bank, aicen, vicen, Tsfcn, qicen, &
                                          sicen, aice0, fresh, fsalt, frazil_vol, ierr)
      !! Stage B: new ice where `frzmlt > 0` (the bank is reset only when no fatal bit is left), skipped
      !! for a cell with a fatal bit.
      !$omp declare target
      integer, value :: i, j
      integer, intent(in) :: nx, ny, ncat, nilyr
      real(wp), intent(in) :: dt, rhoi, Lfresh, puny, sref, hfrazilmin
      logical, intent(in) :: update_ocn_f
      real(wp), intent(in) :: hin_max(0:ncat), salinz(nilyr)
      real(wp), intent(in) :: Tf, frzmlt
      real(wp), intent(inout) :: bank(nx, ny)
      real(wp), intent(inout) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), Tsfcn(nx, ny, ncat)
      real(wp), intent(inout) :: qicen(nx, ny, ncat, nilyr), sicen(nx, ny, ncat, nilyr)
      real(wp), intent(inout) :: aice0(nx, ny), fresh(nx, ny), fsalt(nx, ny), frazil_vol(nx, ny)
      integer(int32), intent(inout) :: ierr(nx, ny)

      if (iand(ierr(i, j), ICE_ERR_FATAL_MASK) /= 0_int32) return
      if (frzmlt > 0.0_wp) then
         call ice_add_new_ice_cell(i, j, nx, ny, ncat, nilyr, dt, frzmlt, Tf, hin_max(1), rhoi, Lfresh, puny, &
                                   hfrazilmin, sref, update_ocn_f, salinz, aicen, vicen, Tsfcn, qicen, sicen, &
                                   aice0, fresh, fsalt, frazil_vol, ierr)
         if (iand(ierr(i, j), ICE_ERR_FATAL_MASK) == 0_int32) bank(i, j) = 0.0_wp
      end if
   end subroutine ice_therm2_newice_cell

   pure subroutine ice_therm2_lateral_cell(i, j, nx, ny, ncat, nilyr, nslyr, dt, rhoi, rhos, sref, puny, rside, &
                                           aicen, vicen, vsnon, qicen, qsnon, fresh, fsalt, fhocn, meltl, ierr)
      !! Stage C: lateral melt where `rside /= 0` and the cell holds anything, skipped for a fatal cell.
      !$omp declare target
      integer, value :: i, j
      integer, intent(in) :: nx, ny, ncat, nilyr, nslyr
      real(wp), intent(in) :: dt, rhoi, rhos, sref, puny, rside
      real(wp), intent(inout) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), vsnon(nx, ny, ncat)
      real(wp), intent(in) :: qicen(nx, ny, ncat, nilyr), qsnon(nx, ny, ncat, nslyr)
      real(wp), intent(inout) :: fresh(nx, ny), fsalt(nx, ny), fhocn(nx, ny), meltl(nx, ny)
      integer(int32), intent(inout) :: ierr(nx, ny)

      integer :: n
      logical :: empty

      if (iand(ierr(i, j), ICE_ERR_FATAL_MASK) /= 0_int32) return
      if (rside == 0.0_wp) return
      empty = .true.
      do n = 1, ncat
         if (.not. (aicen(i, j, n) == 0.0_wp .and. vicen(i, j, n) == 0.0_wp .and. vsnon(i, j, n) == 0.0_wp)) empty = .false.
      end do
      if (empty .and. rside >= 0.0_wp .and. rside <= 1.0_wp) return      ! bitwise a no-op; a bad rside still flags
      call ice_lateral_melt_cell(i, j, nx, ny, ncat, nilyr, nslyr, rside, dt, rhoi, rhos, sref, puny, &
                                 aicen, vicen, vsnon, qicen, qsnon, fresh, fsalt, fhocn, meltl, ierr)
   end subroutine ice_therm2_lateral_cell

   pure subroutine ice_therm2_cleanup_cell(i, j, nx, ny, ncat, nilyr, nslyr, hin_max, dt, Tf, rhoi, rhos, Lfresh, cp_ice, &
                                           hs_min, puny, area_min, mass_min, sref, aicen, vicen, vsnon, Tsfcn, qicen, &
                                           sicen, qsnon, aice, vice, vsno, aice0, Tsfc_c, qice_c, sice_c, qsno_c, &
                                           fresh, fsalt, fhocn, ierr)
      !! Stage D: the clean-up (rebin on, `limit_aice` on) and the one aggregate of the step, skipped for a
      !! fatal cell.
      !$omp declare target
      integer, value :: i, j
      integer, intent(in) :: nx, ny, ncat, nilyr, nslyr
      real(wp), intent(in) :: hin_max(0:ncat)
      real(wp), intent(in) :: dt, Tf, rhoi, rhos, Lfresh, cp_ice, hs_min, puny, area_min, mass_min, sref
      real(wp), intent(inout) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), vsnon(nx, ny, ncat)
      real(wp), intent(inout) :: Tsfcn(nx, ny, ncat), qicen(nx, ny, ncat, nilyr)
      real(wp), intent(inout) :: sicen(nx, ny, ncat, nilyr), qsnon(nx, ny, ncat, nslyr)
      real(wp), intent(inout) :: aice(nx, ny), vice(nx, ny), vsno(nx, ny), aice0(nx, ny)
      real(wp), intent(inout) :: Tsfc_c(nx, ny), qice_c(nx, ny, nilyr), sice_c(nx, ny, nilyr), qsno_c(nx, ny, nslyr)
      real(wp), intent(inout) :: fresh(nx, ny), fsalt(nx, ny), fhocn(nx, ny)
      integer(int32), intent(inout) :: ierr(nx, ny)

      if (iand(ierr(i, j), ICE_ERR_FATAL_MASK) /= 0_int32) return
      call ice_cleanup_itd_cell(i, j, nx, ny, ncat, nilyr, nslyr, hin_max, dt, Tf, rhoi, rhos, Lfresh, cp_ice, &
                                hs_min, puny, area_min, mass_min, sref, .true., .true., .true., &
                                aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, &
                                aice, vice, vsno, aice0, Tsfc_c, qice_c, sice_c, qsno_c, &
                                fresh, fsalt, fhocn, ierr)
   end subroutine ice_therm2_cleanup_cell

   subroutine ice_step_therm2(cice, flux, work, i_lo, i_hi, j_lo, j_hi, dt, fuse_bc, stage)
      !! Host shim of the `therm2` sweeps over the owned cells `i_lo:i_hi, j_lo:j_hi` (see the module
      !! header).  Reads `cice%p`, `cice%hin_max`, `cice%aicen_init, vicen_init`, `work%salinz, wet, Tf,
      !! frzmlt, frain, rside`; updates the category state `cice%aicen ... qsnon`, the aggregates
      !! `cice%aice, vice, vsno, aice0`, the cell error word `cice%ice_err`, the per-cell cleanup
      !! scratch `work%Tsfc_c, qice_c, sice_c, qsno_c`, the new-ice bank `work%bank` and the fluxes
      !! `flux%fresh, fsalt, fhocn, meltl, frazil_vol`.  The objects are unpacked into the explicit-shape
      !! kernel here.  Every array must be device-present on an offload build; the parameter bundle is
      !! read on the host.  The remap runs when `cice%p%itd%kitd == 1`.
      !! `fuse_bc` (default `.true.`): run the new ice and the lateral melt in ONE
      !! sweep (three launches; `.false.` gives four).  A non-finite or non-positive `dt` flags every owned cell and does nothing else.
      type(ice_cice_state_t), intent(inout) :: cice
      type(ice_flux_t), intent(inout) :: flux
      type(ice_step_work_t), intent(inout) :: work
      integer, intent(in) :: i_lo, i_hi, j_lo, j_hi
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: fuse_bc
      integer, intent(in), optional :: stage
         !! `ICE_THERM2_*`: run only that sweep (the conservation ledger probes the state between the sweeps;
         !! the four calls in order are bitwise the one full call, every sweep being per cell).  Default: all.
      logical :: fuse
      integer :: stg

      fuse = .true.
      if (present(fuse_bc)) fuse = fuse_bc
      stg = ICE_THERM2_ALL
      if (present(stage)) stg = stage
      if (stg /= ICE_THERM2_ALL) fuse = .false.
      if (.not. (ieee_is_finite(dt) .and. dt > 0.0_wp)) then
         call flag_all(cice%nx, cice%ny, i_lo, i_hi, j_lo, j_hi, cice%ice_err)
         return
      end if
      call therm2_impl(cice%nx, cice%ny, cice%ncat, cice%nilyr, cice%nslyr, i_lo, i_hi, j_lo, j_hi, dt, &
                       cice%p%itd%kitd == 1, fuse, stg, &
                       cice%p%c%rhoi, cice%p%c%rhos, cice%p%c%Lfresh, cice%p%c%cp_ice, cice%p%c%hs_min, &
                       cice%p%c%puny, cice%p%c%itd_area_min, &
                       cice%p%c%itd_mass_min, cice%p%thermo%ice_ref_salinity, cice%p%thermo%hfrazilmin, &
                       cice%p%thermo%hi_min, &
                       cice%p%thermo%update_ocn_f, cice%hin_max, work%salinz, work%wet, work%Tf, work%frzmlt, &
                       work%frain, work%rside, work%bank, &
                       cice%aicen_init, cice%vicen_init, cice%aicen, cice%vicen, cice%vsnon, cice%Tsfcn, &
                       cice%qicen, cice%sicen, cice%qsnon, &
                       cice%aice, cice%vice, cice%vsno, cice%aice0, work%Tsfc_c, work%qice_c, work%sice_c, &
                       work%qsno_c, &
                       flux%fresh, flux%fsalt, flux%fhocn, flux%meltl, flux%frazil_vol, cice%ice_err)
   end subroutine ice_step_therm2

   subroutine flag_all(nx, ny, i_lo, i_hi, j_lo, j_hi, ierr)
      integer, intent(in) :: nx, ny, i_lo, i_hi, j_lo, j_hi
      integer(int32), intent(inout) :: ierr(nx, ny)
      integer :: i, j

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi)
         ierr(i, j) = ior(ierr(i, j), ICE_ERR_NONFINITE)
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine flag_all

   subroutine therm2_impl(nx, ny, ncat, nilyr, nslyr, i_lo, i_hi, j_lo, j_hi, dt, do_linear_itd, fuse_bc, stg, &
                          rhoi, rhos, Lfresh, cp_ice, hs_min, puny, area_min, mass_min, sref, &
                          hfrazilmin, hi_min, update_ocn_f, hin_max, salinz, wet, Tf, frzmlt, frain, rside, bank, &
                          aicen_init, vicen_init, aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, &
                          aice, vice, vsno, aice0, Tsfc_c, qice_c, sice_c, qsno_c, &
                          fresh, fsalt, fhocn, meltl, frazil_vol, ierr)
      integer, intent(in) :: nx, ny, ncat, nilyr, nslyr, i_lo, i_hi, j_lo, j_hi, stg
      real(wp), intent(in) :: dt
      logical, intent(in) :: do_linear_itd, fuse_bc, update_ocn_f
      real(wp), intent(in) :: rhoi, rhos, Lfresh, cp_ice, hs_min, puny, area_min, mass_min, sref, hfrazilmin, hi_min
      real(wp), intent(in) :: hin_max(0:ncat), salinz(nilyr)
      logical, intent(in) :: wet(nx, ny)
      real(wp), intent(in) :: Tf(nx, ny), frzmlt(nx, ny), frain(nx, ny), rside(nx, ny)
      real(wp), intent(inout) :: bank(nx, ny)
      real(wp), intent(in) :: aicen_init(nx, ny, ncat), vicen_init(nx, ny, ncat)
      real(wp), intent(inout) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), vsnon(nx, ny, ncat)
      real(wp), intent(inout) :: Tsfcn(nx, ny, ncat), qicen(nx, ny, ncat, nilyr)
      real(wp), intent(inout) :: sicen(nx, ny, ncat, nilyr), qsnon(nx, ny, ncat, nslyr)
      real(wp), intent(inout) :: aice(nx, ny), vice(nx, ny), vsno(nx, ny), aice0(nx, ny)
      real(wp), intent(inout) :: Tsfc_c(nx, ny), qice_c(nx, ny, nilyr), sice_c(nx, ny, nilyr), qsno_c(nx, ny, nslyr)
      real(wp), intent(inout) :: fresh(nx, ny), fsalt(nx, ny), fhocn(nx, ny), meltl(nx, ny), frazil_vol(nx, ny)
      integer(int32), intent(inout) :: ierr(nx, ny)
      integer :: i, j

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      ! A: finite check, rain, remap
      if (stg == ICE_THERM2_ALL .or. stg == ICE_THERM2_REMAP) then
         do concurrent(j=j_lo:j_hi, i=i_lo:i_hi)
            if (wet(i, j)) then
               call ice_therm2_remap_cell(i, j, nx, ny, ncat, nilyr, nslyr, do_linear_itd, rhos, Lfresh, hi_min, puny, &
                                          hin_max, Tf(i, j), frzmlt(i, j), frain(i, j), rside(i, j), aice, aicen_init, &
                                          vicen_init, aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, fresh, ierr)
            end if
         end do
      end if
      if (fuse_bc) then
         ! B + C in one sweep
         do concurrent(j=j_lo:j_hi, i=i_lo:i_hi)
            if (wet(i, j)) then
               call ice_therm2_newice_cell(i, j, nx, ny, ncat, nilyr, dt, rhoi, Lfresh, puny, sref, hfrazilmin, &
                                           update_ocn_f, hin_max, salinz, Tf(i, j), frzmlt(i, j), bank, aicen, vicen, &
                                           Tsfcn, qicen, sicen, aice0, fresh, fsalt, frazil_vol, ierr)
               call ice_therm2_lateral_cell(i, j, nx, ny, ncat, nilyr, nslyr, dt, rhoi, rhos, sref, puny, rside(i, j), &
                                            aicen, vicen, vsnon, qicen, qsnon, fresh, fsalt, fhocn, meltl, ierr)
            end if
         end do
      else
         ! B: new ice
         if (stg == ICE_THERM2_ALL .or. stg == ICE_THERM2_NEWICE) then
            do concurrent(j=j_lo:j_hi, i=i_lo:i_hi)
               if (wet(i, j)) then
                  call ice_therm2_newice_cell(i, j, nx, ny, ncat, nilyr, dt, rhoi, Lfresh, puny, sref, hfrazilmin, &
                                              update_ocn_f, hin_max, salinz, Tf(i, j), frzmlt(i, j), bank, aicen, vicen, &
                                              Tsfcn, qicen, sicen, aice0, fresh, fsalt, frazil_vol, ierr)
               end if
            end do
         end if
         ! C: lateral melt
         if (stg == ICE_THERM2_ALL .or. stg == ICE_THERM2_LATERAL) then
            do concurrent(j=j_lo:j_hi, i=i_lo:i_hi)
               if (wet(i, j)) then
                  call ice_therm2_lateral_cell(i, j, nx, ny, ncat, nilyr, nslyr, dt, rhoi, rhos, sref, puny, rside(i, j), &
                                               aicen, vicen, vsnon, qicen, qsnon, fresh, fsalt, fhocn, meltl, ierr)
               end if
            end do
         end if
      end if
      ! D: clean-up and the aggregates
      if (stg == ICE_THERM2_ALL .or. stg == ICE_THERM2_CLEANUP) then
         do concurrent(j=j_lo:j_hi, i=i_lo:i_hi)
            if (wet(i, j)) then
               call ice_therm2_cleanup_cell(i, j, nx, ny, ncat, nilyr, nslyr, hin_max, dt, Tf(i, j), rhoi, rhos, Lfresh, &
                                            cp_ice, hs_min, puny, area_min, mass_min, sref, aicen, vicen, vsnon, Tsfcn, &
                                            qicen, sicen, qsnon, aice, vice, vsno, aice0, Tsfc_c, qice_c, sice_c, qsno_c, &
                                            fresh, fsalt, fhocn, ierr)
            end if
         end do
      end if
      ! [acc->omp] dropped clause-less end target data
   end subroutine therm2_impl

end module rdb_ice_therm2
