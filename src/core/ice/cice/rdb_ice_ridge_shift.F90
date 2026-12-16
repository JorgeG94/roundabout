!! Ridging step: redistribution of ice area, volume, snow and tracers between thickness categories, the closing and
!! opening limiters and the convergence iteration (Thorndike et al. 1975; Lipscomb et al. 2007).
module rdb_ice_ridge_shift
   ! SPDX-License-Identifier: BSD-3-Clause
   !
   ! Ported from CICE/Icepack (CICE Consortium, https://github.com/CICE-Consortium).
   ! Upstream: Icepack 9a1f3e4 (Icepack 1.5.3+14), module icepack_mechred
   ! (ridge_ice, ridge_prep, ridge_shift).
   ! Translated to roundabout's do-concurrent/GPU form and modified by the
   ! roundabout developers; see NOTICE for the full notice.
   !
   ! Copyright 1998-2026, Triad National Security, LLC. All rights reserved.
   ! Redistribution and use in source and binary forms, with or without
   ! modification, are permitted under the BSD-3-Clause conditions reproduced in
   ! NOTICE. THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS
   ! AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES ARE
   ! DISCLAIMED (full disclaimer in NOTICE).
   !
   ! Original authors (from the upstream headers): William H. Lipscomb and
   ! Elizabeth C. Hunke (LANL).
   ! Physics: Thorndike et al. (1975, JGR 80 4501); Hibler (1980, MWR 108 1943);
   ! Flato and Hibler (1995, JGR 100 18611); Lipscomb et al. (2007, JGR 112 C03S91).
   !
   !! `ice_ridge_ice_cell` redistributes one cell in place. Net closing is
   !! `Cs*rdg_shear + rdg_conv` (`Cs = 0.25`; Flato and Hibler 1995),
   !! adjusted for `divu_adv = (1-asum)/dt`; opening removes the remaining
   !! area misfit. Up to `itermax` passes limit losses so no participating
   !! category or open water loses more area than it holds, then redistribute
   !! ridge area and volume. Open-water area below `-puny` is
   !! `ICE_ERR_RIDGE_AICE0`; a smaller negative is clipped to zero.
   !! `krdg_redist = 0` uses the uniform Hibler
   !! (1980) distribution; `= 1` uses the negative-exponential Lipscomb
   !! et al. (2007) form (exponent capped at 100, top-category tail).
   !! Half the ridged snow is retained (`fsnowrdg = 0.5`); the rest is
   !! booked as positive `fresh` and negative `fhocn`. Ridging does not
   !! change `fsalt`. Tracers follow their extensive area, ice-volume or
   !! snow-volume carriers, then intensive values are rederived.
   !!
   !! On success, `fresh` and `fhocn` are accumulated per cell area and
   !! `ndtd*dt`; `dardg1dt`, `dardg2dt`, `dvirdgdt` (m/s), and `opening`
   !! (1/s) accumulate over passes. Only `ndtd = 1` is supported. A cell
   !! converges when `abs(asum-1) <= puny`; otherwise the updated state is
   !! retried up to `itermax` and failure returns `ICE_ERR_RIDGE_NOCONV`.
   !! Quiescent and exactly ice-free cells return unchanged with `niter=0`
   !! (the ice-free case may book `opening`); these early-outs do not read
   !! tracers. `ICE_NCAT_MAX` is 8.
   !!
   !!
   !!
   !! Redistribution keeps the upstream per-destination source accumulation
   !! order for bitwise-equivalent arithmetic. Donor tracer values are gathered
   !! before each tracer is written; `farea`/`fvol` are reused for all tracers.
   !!
   !! Non-finite inputs/tracers or invalid dimensions return
   !! `ICE_ERR_NONFINITE` before state changes. `ICE_ERR_RIDGE_AICE0`,
   !! `ICE_ERR_RIDGE_OVERSHOOT`, `ICE_ERR_RIDGE_DEGENERATE` (`aksum <= 0`
   !! with positive closing), and `ICE_ERR_RIDGE_NOCONV` are fatal: fluxes
   !! and diagnostics are not booked, and callers must not use the resulting
   !! cell state. A non-positive `aksum` with opening only takes zero closing.
   !!
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use rdb_constants, only: wp
   use rdb_ice_dims, only: ICE_NCAT_MAX
   use rdb_ice_errors, only: ICE_ERR_NONFINITE, ICE_ERR_RIDGE_NOCONV, ICE_ERR_RIDGE_AICE0, ICE_ERR_RIDGE_OVERSHOOT, &
                             ICE_ERR_RIDGE_DEGENERATE
   use rdb_ice_params, only: ice_ridge_params_t, ice_ntrcr, ice_trcr_get, ice_trcr_set, ice_trcr_depend, ice_intensive
   use rdb_ice_ridge_itd, only: ridge_itd_cell, RIDGE_CS, RIDGE_FSNOWRDG, RIDGE_EXP_ARGMAX, RIDGE_BIG
   implicit none
   private

   public :: ice_ridge_ice_cell, ridge_redist_fractions

#include "rdb_safe_math_consts.inc"

contains

#include "rdb_safe_math_core.inc"

   pure subroutine ridge_redist_fractions(kredist, nr, ncat, hrmin, hrmax, hrexp, hlo, hhi, farea, fvol)
      !! Fractions `farea`, `fvol` of the new ridge area and volume (of a ridging category with `hrmin`, `hrmax`
      !! [`kredist = 0`] or `hrmin`, `hrexp` [`kredist = 1`]) that land in category `nr` of `ncat`, whose
      !! bounds are `hlo = hin_max(nr-1)` and `hhi = hin_max(nr)` (the top category's `hhi` is replaced by
      !! `RIDGE_BIG` here).  Over `nr = 1..ncat` each sums to 1.
      !$acc routine seq
      ! plain `intent(in)`, not `value`: nvfortran 26.5 `-O2`+ on the CPU drops the copy-in of `value` dummies of a
      ! routine that is inlined into its caller AND itself inlines another function (`rdb_sm_exp`), so
      ! `kredist`/`nr`/`ncat` read garbage here and ridging never converged (ICE_ERR_RIDGE_NOCONV).
      integer, intent(in) :: kredist, nr, ncat
      real(wp), intent(in) :: hrmin, hrmax, hrexp, hlo, hhi
      real(wp), intent(out) :: farea, fvol
      real(wp) :: hL, hR, dhr, dhr2, hi1, hexp, expL, expR, expL_arg, expR_arg, hb

      if (kredist == 0) then
         hb = hhi
         if (nr == ncat) hb = RIDGE_BIG
         dhr = hrmax - hrmin
         dhr2 = hrmax*hrmax - hrmin*hrmin
         if (hrmin >= hb .or. hrmax <= hlo) then
            hL = 0.0_wp
            hR = 0.0_wp
         else
            hL = max(hrmin, hlo)
            hR = min(hrmax, hb)
         end if
         farea = (hR - hL)/dhr
         fvol = (hR*hR - hL*hL)/dhr2
      else
         hi1 = hrmin
         hexp = hrexp
         if (nr < ncat) then
            if (hi1 >= hhi) then
               farea = 0.0_wp
               fvol = 0.0_wp
            else
               hL = max(hi1, hlo)
               hR = hhi
               expL_arg = min(((hL - hi1)/hexp), RIDGE_EXP_ARGMAX)
               expR_arg = min(((hR - hi1)/hexp), RIDGE_EXP_ARGMAX)
               expL = rdb_sm_exp(-(expL_arg))
               expR = rdb_sm_exp(-(expR_arg))
               farea = expL - expR
               fvol = ((hL + hexp)*expL - (hR + hexp)*expR)/(hi1 + hexp)
            end if
         else
            hL = max(hi1, hlo)
            expL_arg = min(((hL - hi1)/hexp), RIDGE_EXP_ARGMAX)
            expL = rdb_sm_exp(-(expL_arg))
            farea = expL
            fvol = (hL + hexp)*expL/(hi1 + hexp)
         end if
      end if
   end subroutine ridge_redist_fractions

   pure subroutine ice_ridge_ice_cell(i, j, nx, ny, ncat, nilyr, nslyr, rp, puny, rhos, dt, ndtd, itermax, hin_max, Tf, &
                                      rdg_conv, rdg_shear, aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, aice0, &
                                      fresh, fhocn, dardg1dt, dardg2dt, dvirdgdt, opening, ierr, niter)
      !! Ridging of cell `(i, j)` of the SoA state (`aicen, vicen, vsnon (nx,ny,ncat)`, `Tsfcn`, `qicen, sicen
      !! (nx,ny,ncat,nilyr)`, `qsnon (nx,ny,ncat,nslyr)`, `aice0 (nx,ny)`) IN PLACE; see the module note for the
      !! algorithm, the early-outs and the errors.  `dt` is the dynamics step, `ndtd` the number of dynamics
      !! subcycles per thermodynamic step (the fluxes are per second of `ndtd dt`), `itermax` the pass cap
      !! (production `RIDGE_NITERMAX = 20`; a smaller value is the non-convergence test hook), `hin_max(0:ncat)` the
      !! category bounds, `Tf` the cell freezing point (the value of an empty area tracer), `rdg_conv`, `rdg_shear`
      !! [1/s] the deformation rates.  The booked outputs are `fresh`, `fhocn` and the four diagnostics `dardg1dt`,
      !! `dardg2dt`, `dvirdgdt`, `opening` (all added to the `(nx,ny)` cell arrays) and `niter(i,j)`-style scalar
      !! `niter` (0 = early-out, else the number of passes run).  `ierr(i,j)` receives the bits.
      !$acc routine seq
      integer, value :: i, j
      integer, intent(in) :: ndtd, itermax
      integer, intent(in) :: nx, ny, ncat, nilyr, nslyr
      type(ice_ridge_params_t), intent(in) :: rp
      real(wp), intent(in) :: puny, rhos, dt
      real(wp), intent(in) :: hin_max(0:ncat)
      real(wp), intent(in) :: Tf, rdg_conv, rdg_shear
      real(wp), intent(inout) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), vsnon(nx, ny, ncat)
      real(wp), intent(inout) :: Tsfcn(nx, ny, ncat), qicen(nx, ny, ncat, nilyr)
      real(wp), intent(inout) :: sicen(nx, ny, ncat, nilyr), qsnon(nx, ny, ncat, nslyr)
      real(wp), intent(inout) :: aice0(nx, ny)
      real(wp), intent(inout) :: fresh(nx, ny), fhocn(nx, ny), dardg1dt(nx, ny), dardg2dt(nx, ny), dvirdgdt(nx, ny)
      real(wp), intent(inout) :: opening(nx, ny)
      integer(int32), intent(inout) :: ierr(nx, ny)
      integer, intent(out) :: niter

      integer :: n, m, k, it, kdep, kredist, pass, ntr, nrdg
      logical :: iterate_ridging, empty
      logical :: rdg(ICE_NCAT_MAX)
      real(wp) :: an(ICE_NCAT_MAX), vn(ICE_NCAT_MAX), sn(ICE_NCAT_MAX)
      real(wp) :: an2(ICE_NCAT_MAX), vn2(ICE_NCAT_MAX), sn2(ICE_NCAT_MAX)
      real(wp) :: apartic(0:ICE_NCAT_MAX), hrmin(ICE_NCAT_MAX), hrmax(ICE_NCAT_MAX), hrexp(ICE_NCAT_MAX), krdg(ICE_NCAT_MAX)
      real(wp) :: ardg1n(ICE_NCAT_MAX), ardg2n(ICE_NCAT_MAX), virdgn(ICE_NCAT_MAX), vsrdgn(ICE_NCAT_MAX)
      real(wp) :: fa(ICE_NCAT_MAX, ICE_NCAT_MAX), fv(ICE_NCAT_MAX, ICE_NCAT_MAX), xd(ICE_NCAT_MAX)
      real(wp) :: a0, asum, aksum, closing_net, divu_adv, opning, closing_gross, tmpfac, wk1, aopen
      real(wp) :: ardg1, ardg2, virdg, msnow_mlt, esnow_mlt, afrac, esrdgn, poison, dti
      real(wp) :: x_a, x_v, x_s, ext, work, base, rem, coef, empty_value, newv, farea_, fvol_, hlo, hhi
      real(wp), parameter :: ONE = 1.0_wp, ZERO = 0.0_wp

      niter = 0
      if (ncat < 1 .or. ncat > ICE_NCAT_MAX .or. nilyr < 1 .or. nslyr < 1 .or. itermax < 1 .or. ndtd < 1) then
         ierr(i, j) = ior(ierr(i, j), ICE_ERR_NONFINITE)
         return
      end if

      ! state and rates, finiteness first (a NaN would make every later comparison false)
      a0 = aice0(i, j)
      poison = a0 + rdg_conv + rdg_shear + Tf + dt
      do n = 1, ncat
         an(n) = aicen(i, j, n)
         vn(n) = vicen(i, j, n)
         sn(n) = vsnon(i, j, n)
         poison = poison + an(n) + vn(n) + sn(n)
      end do
      if (.not. ieee_is_finite(poison) .or. .not. (dt > ZERO)) then
         ierr(i, j) = ior(ierr(i, j), ICE_ERR_NONFINITE)
         return
      end if

      ! opening and closing rates (ridge_prep)
      asum = a0
      do n = 1, ncat
         asum = asum + an(n)
      end do
      closing_net = RIDGE_CS*rdg_shear + rdg_conv
      divu_adv = (ONE - asum)/dt
      if (divu_adv < ZERO) closing_net = max(closing_net, -divu_adv)
      opning = closing_net + divu_adv

      ! exact early-outs: nothing closes or opens; no ice and the area is exactly 1
      if (closing_net == ZERO .and. opning == ZERO) return
      if (asum == ONE) then
         empty = .true.
         do n = 1, ncat
            if (an(n) /= ZERO .or. vn(n) /= ZERO .or. sn(n) /= ZERO) empty = .false.
         end do
         if (empty) then
            ! Ice-free cell under deformation: the state is left alone (upstream would move `aice0` by an ulp), but
            ! the opening diagnostic is booked exactly as upstream forms it: the net closing becomes the gross
            ! closing through the open-water participation, is cut so that no more than the open water is removed,
            ! and the opening is cut in step (`opening = min(c, aice0/dt)` for a convergence `c`).
            call ridge_itd_cell(ncat, rp, puny, a0, an, vn, aksum, apartic, hrmin, hrmax, hrexp, krdg)
            if (aksum > ZERO) then
               closing_gross = closing_net/aksum
               if (apartic(0) > ZERO) then
                  wk1 = apartic(0)*closing_gross*dt
                  if (wk1 > a0) then
                     tmpfac = a0/wk1
                     opning = opning*tmpfac
                  end if
               end if
               opening(i, j) = opening(i, j) + (opning*dt)*(ONE/dt)
            end if
            return
         end if
      end if

      ! tracers of a ridging cell must be finite too
      poison = ZERO
      do n = 1, ncat
         poison = poison + Tsfcn(i, j, n)
         do k = 1, nilyr
            poison = poison + qicen(i, j, n, k) + sicen(i, j, n, k)
         end do
         do k = 1, nslyr
            poison = poison + qsnon(i, j, n, k)
         end do
      end do
      if (.not. ieee_is_finite(poison)) then
         ierr(i, j) = ior(ierr(i, j), ICE_ERR_NONFINITE)
         return
      end if

      kredist = rp%krdg_redist
      ntr = ice_ntrcr(nilyr, nslyr)
      ardg1 = ZERO
      ardg2 = ZERO
      virdg = ZERO
      aopen = ZERO
      msnow_mlt = ZERO
      esnow_mlt = ZERO

      do pass = 1, itermax
         niter = pass

         ! thickness distribution of the ridging ice and of the new ridges
         call ridge_itd_cell(ncat, rp, puny, a0, an, vn, aksum, apartic, hrmin, hrmax, hrexp, krdg)

         ! gross closing rate; the ridging step proper (ridge_shift)
         closing_gross = ZERO
         if (aksum > ZERO) closing_gross = closing_net/aksum
         if (.not. (aksum > ZERO) .and. closing_net > ZERO) then
            ierr(i, j) = ior(ierr(i, j), ICE_ERR_RIDGE_DEGENERATE)
            return
         end if

         ! no more than all of the open water or of a category is removed; the opening is cut in step
         if (apartic(0) > ZERO) then
            wk1 = apartic(0)*closing_gross*dt
            if (wk1 > a0) then
               tmpfac = a0/wk1
               closing_gross = closing_gross*tmpfac
               opning = opning*tmpfac
            end if
         end if
         do n = 1, ncat
            if (an(n) > puny .and. apartic(n) > ZERO) then
               wk1 = apartic(n)*closing_gross*dt
               if (wk1 > an(n)) then
                  tmpfac = an(n)/wk1
                  closing_gross = closing_gross*tmpfac
                  opning = opning*tmpfac
               end if
            end if
         end do

         ! open water
         a0 = a0 - apartic(0)*closing_gross*dt + opning*dt
         if (a0 < -puny) then
            ierr(i, j) = ior(ierr(i, j), ICE_ERR_RIDGE_AICE0)
            return
         end if
         if (a0 < ZERO) a0 = ZERO
         aopen = opning*dt

         ! area, volume and snow of the ridging ice of each category
         nrdg = 0
         do n = 1, ncat
            rdg(n) = .false.
            ardg1n(n) = ZERO
            ardg2n(n) = ZERO
            virdgn(n) = ZERO
            vsrdgn(n) = ZERO
            if (an(n) > puny .and. apartic(n) > ZERO .and. closing_gross > ZERO) then
               ardg1n(n) = apartic(n)*closing_gross*dt
               if (ardg1n(n) > an(n) + puny) then
                  ierr(i, j) = ior(ierr(i, j), ICE_ERR_RIDGE_OVERSHOOT)
                  return
               end if
               ardg1n(n) = min(an(n), ardg1n(n))
               ardg2n(n) = ardg1n(n)/krdg(n)
               afrac = ardg1n(n)/an(n)
               virdgn(n) = vn(n)*afrac
               vsrdgn(n) = sn(n)*afrac
               rdg(n) = .true.
               nrdg = nrdg + 1
               ardg1 = ardg1 + ardg1n(n)
               ardg2 = ardg2 + ardg2n(n)
               virdg = virdg + virdgn(n)
               ! the part of the snow that does not stay on the ridge goes into the ocean
               msnow_mlt = msnow_mlt + rhos*vsrdgn(n)*(ONE - RIDGE_FSNOWRDG)
               do k = 1, nslyr
                  esrdgn = vsrdgn(n)*qsnon(i, j, n, k)/real(nslyr, wp)
                  esnow_mlt = esnow_mlt + esrdgn*(ONE - RIDGE_FSNOWRDG)
               end do
            end if
         end do

         ! new area, ice volume and snow volume of every category (destination order)
         do m = 1, ncat
            x_a = an(m)
            x_v = vn(m)
            x_s = sn(m)
            do n = 1, ncat
               if (rdg(n)) then
                  if (n == m) then
                     x_a = x_a - ardg1n(n)
                     x_v = x_v - virdgn(n)
                     x_s = x_s - vsrdgn(n)
                  end if
                  hlo = hin_max(m - 1)
                  hhi = hin_max(m)
                  call ridge_redist_fractions(kredist, m, ncat, hrmin(n), hrmax(n), hrexp(n), hlo, hhi, farea_, fvol_)
                  fa(n, m) = farea_
                  fv(n, m) = fvol_
                  x_a = x_a + farea_*ardg2n(n)
                  x_v = x_v + fvol_*virdgn(n)
                  x_s = x_s + fvol_*vsrdgn(n)*RIDGE_FSNOWRDG
               end if
            end do
            an2(m) = x_a
            vn2(m) = x_v
            sn2(m) = x_s
         end do

         ! tracers, one at a time: gather every donor value, then write every destination
         do it = 1, ntr
            kdep = ice_trcr_depend(it, nilyr, nslyr)
            empty_value = ZERO
            if (it == 1) empty_value = Tf
            do n = 1, ncat
               xd(n) = ice_trcr_get(it, i, j, n, nx, ny, ncat, nilyr, nslyr, Tsfcn, qicen, sicen, qsnon)
            end do
            do m = 1, ncat
               if (kdep == 0) then
                  base = an(m)
               else if (kdep == 1) then
                  base = vn(m)
               else
                  base = sn(m)
               end if
               ext = xd(m)*base
               do n = 1, ncat
                  if (rdg(n)) then
                     if (n == m) then
                        if (kdep == 0) then
                           rem = ardg1n(n)
                        else if (kdep == 1) then
                           rem = virdgn(n)
                        else
                           rem = vsrdgn(n)
                        end if
                        work = rem*xd(n)
                        ext = ext - work
                     end if
                     if (kdep == 0) then
                        coef = ardg2n(n)*fa(n, m)
                     else if (kdep == 1) then
                        coef = virdgn(n)*fv(n, m)
                     else
                        coef = vsrdgn(n)*fv(n, m)*RIDGE_FSNOWRDG
                     end if
                     work = coef*xd(n)
                     ext = ext + work
                  end if
               end do
               newv = ice_intensive(ext, kdep, an2(m), vn2(m), sn2(m), puny, empty_value)
               call ice_trcr_set(it, i, j, m, nx, ny, ncat, nilyr, nslyr, newv, Tsfcn, qicen, sicen, qsnon)
            end do
         end do

         ! commit the pass
         do n = 1, ncat
            an(n) = an2(n)
            vn(n) = vn2(n)
            sn(n) = sn2(n)
            aicen(i, j, n) = an(n)
            vicen(i, j, n) = vn(n)
            vsnon(i, j, n) = sn(n)
         end do
         aice0(i, j) = a0

         ! total area 1?  If not (a limiter cut the rates), ridge again with the rates of the misfit
         asum = a0
         do n = 1, ncat
            asum = asum + an(n)
         end do
         if (abs(asum - ONE) < puny) then
            iterate_ridging = .false.
            closing_net = ZERO
            opning = ZERO
         else
            iterate_ridging = .true.
            divu_adv = (ONE - asum)/dt
            closing_net = max(ZERO, -divu_adv)
            opning = max(ZERO, divu_adv)
         end if
         if (.not. iterate_ridging) exit
         if (pass == itermax) then
            ierr(i, j) = ior(ierr(i, j), ICE_ERR_RIDGE_NOCONV)
            return
         end if
      end do

      ! diagnostics, then the snow thrown into the ocean (per second of the thermodynamic step)
      dti = ONE/dt
      dardg1dt(i, j) = dardg1dt(i, j) + ardg1*dti
      dardg2dt(i, j) = dardg2dt(i, j) + ardg2*dti
      dvirdgdt(i, j) = dvirdgdt(i, j) + virdg*dti
      opening(i, j) = opening(i, j) + aopen*dti
      dti = ONE/(real(ndtd, wp)*dt)
      fresh(i, j) = fresh(i, j) + msnow_mlt*dti
      fhocn(i, j) = fhocn(i, j) + esnow_mlt*dti
   end subroutine ice_ridge_ice_cell

end module rdb_ice_ridge_shift
