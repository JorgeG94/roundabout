!! First-order donor-cell (upwind) advection of the packed sea-ice transport
!! fields on the C grid (Lipscomb and Hunke 2004 for the tracer hierarchy).
module rdb_ice_upwind
   ! SPDX-License-Identifier: BSD-3-Clause
   !
   ! Ported from CICE/Icepack (CICE Consortium, https://github.com/CICE-Consortium).
   ! Upstream: CICE 2d271f5, module ice_transport_driver (the upwind option: edge-velocity flux and cell update, tracer recovery).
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
   ! Original authors (from the upstream header): William H. Lipscomb (LANL),
   ! Elizabeth C. Hunke (LANL).
   ! Physics: donor-cell scheme; Lipscomb and Hunke (2004, Mon. Wea. Rev. 132 1341)
   ! and Dukowicz and Baumgardner (2000, J. Comput. Phys. 160 318) for the
   ! tracer hierarchy.
   !
   !! Donor-cell (upwind) advection of the EXTENSIVE products of the packed fields: area `aim`, ice volume `aim*hi`,
   !! snow volume `aim*hs`, and each state tracer times the field it densifies. Each product obeys
   !! `P_new = P - ((Fe - Fw) + (Fn - Fs))/tarea` with the donor-cell face flux `F = (dt/2) L ((u+|u|) P_west +
   !! (u-|u|) P_east)`, `u` the face-normal velocity times the face mask. Intensive tracers are recovered base
   !! first (`hi = vice/aim`, area tracers `P/aim` where `aim > puny`, volume tracers `P/V` where `V > 0`); a cell
   !! with zero net and base flux keeps its OLD values, so zero velocity is a bitwise no-op.
   !! Velocities are the C-grid face values: `u(i+1,j)` the east face of `(i,j)`, `v(i,j+1)` its north face; `HTE, HTN`
   !! are the face lengths and `epm, npm` the 0/1 face masks. Updates `is:ie, js:je` and reads the packed fields one
   !! cell wider.
   !! GPU shape: ONE `do concurrent (n = 0:ncat, j, i)` launch, the tracer loop sequential inside the thread (a
   !! dependent reads its base's new product). Only `depend <= 2` is carried; `depend > 2` is refused
   !! (`UPWIND_CFG_DEPEND`). Volumes of negligible areas survive (packed with `thick_floor = UPWIND_THICK_FLOOR`).
   !! Counters: `nbad` counts non-finite new products; `nneg` counts categories whose new area is below `-puny`,
   !! which can happen only outside `dt (|u|/dx + |v|/dy) <= 1` per cell.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp
   use rdb_ice_transport_pack, only: transport_workspace_t
   implicit none
   private

   public :: UPWIND_CFG_OK, UPWIND_CFG_DEPEND, UPWIND_CFG_WORKSPACE, UPWIND_THICK_FLOOR, upwind_table_ok
   public :: upwind_advect, upwind_advect_impl
   public :: upwind_empty_tsfc, upwind_empty_tsfc_impl

   integer, parameter :: UPWIND_CFG_OK = 0
      !! Configuration accepted.
   integer, parameter :: UPWIND_CFG_DEPEND = 1
      !! The tracer table has a dependent of a parent tracer (`depend > 2`).
   integer, parameter :: UPWIND_CFG_WORKSPACE = 2
      !! A workspace is not initialised, or the two do not have the same extents/table.

   real(wp), parameter :: UPWIND_THICK_FLOOR = 1.0e-100_wp
      !! Smallest area the thickness quotient `P/aim` is formed for, and the
      !! `thick_floor` the driver gives the pack so the volume of a category of
      !! negligible area survives: it only keeps the quotient of a numerically
      !! cancelled cell (`aim` ~ 1e-17 of round-off) from overflowing; every
      !! physical sliver is far above it.

contains

   pure function upw(y1, y2, a, h, dt) result(f)
      !! Donor-cell flux through a face of length `h` with normal velocity
      !! `a` between a cell holding `y1` (behind the face) and one holding
      !! `y2` (ahead of it).  Scalars only: it inlines into the kernel.
      !$omp declare target
      real(wp), intent(in) :: y1, y2, a, h, dt
      real(wp) :: f

      f = 0.5_wp*dt*h*((a + abs(a))*y1 + (a - abs(a))*y2)
   end function upw

   pure function upwind_table_ok(ws) result(ok)
      !! `.true.` when the tracer table of `ws` is one the kernel carries
      !! (`depend <= 2`).  Host check, cheap: run it before any launch.
      type(transport_workspace_t), intent(in) :: ws
      logical :: ok
      ok = ws%is_init
      if (ok) ok = .not. any(ws%tab%depend(1:ws%ntrace) > 2)
   end function upwind_table_ok

   subroutine upwind_advect(ws, wso, is, ie, js, je, dt, puny, u, v, HTE, HTN, tarea, epm, npm, nbad, nneg, cfg)
      !! Advect the packed fields of `ws` into `wso` over the cells
      !! `is:ie, js:je` (one launch).  `wso` must be initialised with the same
      !! extents and table; it is written only on the range.  Everything must
      !! be device-present on an offload build.  `cfg /= UPWIND_CFG_OK`:
      !! nothing was run.
      type(transport_workspace_t), intent(in) :: ws
      type(transport_workspace_t), intent(inout) :: wso
      integer, intent(in) :: is, ie, js, je
      real(wp), intent(in) :: dt, puny
      real(wp), intent(in) :: u(ws%nx + 1, ws%ny), v(ws%nx, ws%ny + 1)
      real(wp), intent(in) :: HTE(ws%nx, ws%ny), HTN(ws%nx, ws%ny), tarea(ws%nx, ws%ny)
      real(wp), intent(in) :: epm(ws%nx, ws%ny), npm(ws%nx, ws%ny)
      integer, intent(out) :: nbad, nneg, cfg

      nbad = 0
      nneg = 0
      cfg = UPWIND_CFG_OK
      if (.not. (ws%is_init .and. wso%is_init)) then
         cfg = UPWIND_CFG_WORKSPACE
         return
      end if
      if (ws%nx /= wso%nx .or. ws%ny /= wso%ny .or. ws%ncat /= wso%ncat .or. ws%ntrace /= wso%ntrace) then
         cfg = UPWIND_CFG_WORKSPACE
         return
      end if
      if (any(ws%tab%depend(1:ws%ntrace) > 2)) then
         cfg = UPWIND_CFG_DEPEND
         return
      end if
      call upwind_advect_impl(ws%nx, ws%ny, ws%ncat, ws%ntrace, is, ie, js, je, dt, puny, &
                              ws%tab%depend(1:ws%ntrace), u, v, HTE, HTN, tarea, epm, npm, &
                              ws%aim, ws%trm, wso%aim, wso%trm, nbad, nneg)
   end subroutine upwind_advect

   pure subroutine upwind_advect_impl(nx, ny, ncat, ntrace, is, ie, js, je, dt, puny, depend, u, v, HTE, HTN, tarea, &
                                      epm, npm, aim, trm, aimo, trmo, nbad, nneg)
      !! Flat kernel behind `upwind_advect` (see the module docstring).
      integer, intent(in) :: nx, ny, ncat, ntrace, is, ie, js, je
      real(wp), intent(in) :: dt, puny
      integer, intent(in) :: depend(ntrace)
      real(wp), intent(in) :: u(nx + 1, ny), v(nx, ny + 1)
      real(wp), intent(in) :: HTE(nx, ny), HTN(nx, ny), tarea(nx, ny), epm(nx, ny), npm(nx, ny)
      real(wp), intent(in) :: aim(nx, ny, 0:ncat), trm(nx, ny, ntrace, ncat)
      real(wp), intent(inout) :: aimo(nx, ny, 0:ncat), trmo(nx, ny, ntrace, ncat)
      integer, intent(out) :: nbad, nneg
      integer :: i, j, n, nt, d
      real(wp) :: ue, uw, vn, vs, he, hw, hn, hs_, tar
      real(wp) :: ac, ae, aw, an, as_, nfa, anew
      real(wp) :: pc, pe, pw, pn, ps, nf, pnew, bnew, bnf, tnew, nf1, nf2, pn1, pn2

      nbad = 0
      nneg = 0
      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(n=0:ncat, j=js:je, i=is:ie) local(ue, uw, vn, vs, he, hw, hn, hs_, tar, ac, ae, aw, an, as_, &
                                                      nfa, anew, nt, d, pc, pe, pw, pn, ps, nf, pnew, bnew, bnf, &
                                                      tnew, nf1, nf2, pn1, pn2) reduce(+:nbad, nneg)
         ue = u(i + 1, j)*epm(i, j)
         uw = u(i, j)*epm(i - 1, j)
         vn = v(i, j + 1)*npm(i, j)
         vs = v(i, j)*npm(i, j - 1)
         he = HTE(i, j)
         hw = HTE(i - 1, j)
         hn = HTN(i, j)
         hs_ = HTN(i, j - 1)
         tar = tarea(i, j)
         ac = aim(i, j, n)
         ae = aim(i + 1, j, n)
         aw = aim(i - 1, j, n)
         an = aim(i, j + 1, n)
         as_ = aim(i, j - 1, n)
         nfa = (upw(ac, ae, ue, he, dt) - upw(aw, ac, uw, hw, dt)) + (upw(ac, an, vn, hn, dt) - upw(as_, ac, vs, hs_, dt))
         anew = ac - nfa/tar
         aimo(i, j, n) = anew
         if (.not. ieee_is_finite(anew)) nbad = nbad + 1
         if (anew < -puny) nneg = nneg + 1
         if (n >= 1) then
            nf1 = 0.0_wp
            nf2 = 0.0_wp
            pn1 = 0.0_wp
            pn2 = 0.0_wp
            !$acc loop seq
            do nt = 1, ntrace
               d = depend(nt)
               if (d == 0) then
                  pc = ac*trm(i, j, nt, n)
                  pe = ae*trm(i + 1, j, nt, n)
                  pw = aw*trm(i - 1, j, nt, n)
                  pn = an*trm(i, j + 1, nt, n)
                  ps = as_*trm(i, j - 1, nt, n)
               else
                  pc = (ac*trm(i, j, d, n))*trm(i, j, nt, n)
                  pe = (ae*trm(i + 1, j, d, n))*trm(i + 1, j, nt, n)
                  pw = (aw*trm(i - 1, j, d, n))*trm(i - 1, j, nt, n)
                  pn = (an*trm(i, j + 1, d, n))*trm(i, j + 1, nt, n)
                  ps = (as_*trm(i, j - 1, d, n))*trm(i, j - 1, nt, n)
               end if
               nf = (upw(pc, pe, ue, he, dt) - upw(pw, pc, uw, hw, dt)) + (upw(pc, pn, vn, hn, dt) - upw(ps, pc, vs, hs_, dt))
               pnew = pc - nf/tar
               if (.not. ieee_is_finite(pnew)) nbad = nbad + 1
               if (d == 0) then
                  bnew = anew
                  bnf = nfa
               else if (d == 1) then
                  bnew = pn1
                  bnf = nf1
               else
                  bnew = pn2
                  bnf = nf2
               end if
               if (nt == 1) then
                  pn1 = pnew
                  nf1 = nf
               else if (nt == 2) then
                  pn2 = pnew
                  nf2 = nf
               end if
               if (nf == 0.0_wp .and. bnf == 0.0_wp) then
                  tnew = trm(i, j, nt, n)
               else if (nt <= 2) then
                  if (bnew > UPWIND_THICK_FLOOR) then
                     tnew = pnew/bnew
                  else
                     tnew = 0.0_wp
                  end if
               else if (d == 0) then
                  if (bnew > puny) then
                     tnew = pnew/bnew
                  else
                     tnew = 0.0_wp
                  end if
               else
                  if (bnew > 0.0_wp) then
                     tnew = pnew/bnew
                  else
                     tnew = 0.0_wp
                  end if
               end if
               trmo(i, j, nt, n) = tnew
            end do
         end if
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine upwind_advect_impl

   subroutine upwind_empty_tsfc(nx, ny, ncat, is, ie, js, je, puny, Tf, hm, aicen, Tsfcn)
      !! Surface temperature of the categories that hold no ice after the
      !! unpack: `Tsfc = Tf` where `aicen <= puny` (the unpack leaves the
      !! tracers of an empty category untouched), and `Tsfc = 0` on land
      !! (`hm <= 0.5`), over `is:ie, js:je` (one launch).
      integer, intent(in) :: nx, ny, ncat, is, ie, js, je
      real(wp), intent(in) :: puny
      real(wp), intent(in) :: Tf(nx, ny), hm(nx, ny), aicen(nx, ny, ncat)
      real(wp), intent(inout) :: Tsfcn(nx, ny, ncat)

      call upwind_empty_tsfc_impl(nx, ny, ncat, is, ie, js, je, puny, Tf, hm, aicen, Tsfcn)
   end subroutine upwind_empty_tsfc

   pure subroutine upwind_empty_tsfc_impl(nx, ny, ncat, is, ie, js, je, puny, Tf, hm, aicen, Tsfcn)
      integer, intent(in) :: nx, ny, ncat, is, ie, js, je
      real(wp), intent(in) :: puny
      real(wp), intent(in) :: Tf(nx, ny), hm(nx, ny), aicen(nx, ny, ncat)
      real(wp), intent(inout) :: Tsfcn(nx, ny, ncat)
      integer :: i, j, n

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(n=1:ncat, j=js:je, i=is:ie)
         if (aicen(i, j, n) <= puny) Tsfcn(i, j, n) = Tf(i, j)
         if (hm(i, j) <= 0.5_wp) Tsfcn(i, j, n) = 0.0_wp
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine upwind_empty_tsfc_impl

end module rdb_ice_upwind
