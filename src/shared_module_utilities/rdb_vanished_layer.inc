! -*- f90 -*-  (vim: set ft=fortran: )
! `#include` in a module's `contains` for the live-layer predicate or donor read: a module-LOCAL
! private copy that NVHPC can inline into `do concurrent` kernels (no cross-module inlining).
! Fillers (`h <= H_VANISHED`) keep their last concentration `c`, right for transport. Only a
! consumer integrating `c` over depth the filler does not occupy (FV-MOM6 cross-face Boole, BBL
! stratification, Redi) reads the donor substitution (`rdb_vl_column_conc`). Other consumers
! substitute differently and must never go through `rdb_vl_column_conc`: their table is in
! `docs/codebase/CONTRACTS.md` ("One definition, many consumers"); add any new one there.
! Everything here is `pure` and device-callable; do NOT add state, logging or anything impure.
! The consuming module must already `use rdb_constants, only: wp, H_VANISHED`.

   pure logical function rdb_vl_is_live(h)
      !$omp declare target
      !! THE live-layer predicate.  A layer at or below `H_VANISHED` is a
      !! vanished / inert filler: it holds no water of its own.  The test is a STRICT `>` — a layer
      !! sitting exactly ON the marker reads as vanished, which is what the
      !! geometric vcoord families rely on (`rdb_vcoord :: vcoord_h_min_role`).
      real(wp), intent(in) :: h
         !! Layer thickness (m).
      rdb_vl_is_live = h > H_VANISHED
   end function rdb_vl_is_live

   pure integer function rdb_vl_first_live(nx, ny, nz, h_layer, i, j, kstart)
      !$omp declare target
      !! The first LIVE layer counting DOWN from `kstart` in column `(i,j)`: where a surface flux
      !! lands and whose `c` is the sea-surface value. `kstart` is the static first-live index
      !! `ms%k_top` (or `nz`); a column whose layer `kstart` is live returns `kstart` after one test
      !! (bit-identical to the static case). A top layer that collapses at run time (rho or
      !! Lagrangian coordinates, wet/dry, outcrop) is skipped, so the deposit is not refused and
      !! booked as 0. A column with NO live layer returns `kstart`.
      integer, intent(in) :: nx, ny, nz
         !! Array extents; `k = nz` is the surface.
      real(wp), intent(in) :: h_layer(nx, ny, nz)
         !! Layer thicknesses (m).
      integer, value :: i, j
         !! Column (by value: a `do concurrent` index must not be passed by
         !! reference to a device helper).
      integer, value :: kstart
         !! Layer to start the downward scan from.
      integer :: k_fl

      rdb_vl_first_live = kstart
      do k_fl = kstart, 1, -1
         ! The live test is written out (the same strict `>` as
         ! `rdb_vl_is_live`), not called: nvfortran 26.5 at -O2 and up drops
         ! the copy-in of this function's `value` dummies when it inlines a
         ! function that itself inlines another AND the array actual is a
         ! derived-type component (`ms%h_layer`), so `i`, `j` and `kstart`
         ! were read uninitialised (KPP wrong, EPBL hung, CPU build).
         if (h_layer(i, j, k_fl) > H_VANISHED) then
            rdb_vl_first_live = k_fl
            exit
         end if
      end do
   end function rdb_vl_first_live

   pure integer function rdb_vl_first_live_up(nx, ny, nz, h_layer, i, j, kstart)
      !$omp declare target
      !! The first LIVE layer counting UP from `kstart` in column `(i,j)`: the bed-side twin of
      !! `rdb_vl_first_live`. `kstart` is `1` (the bed row), or `ms%k_bot` where that is filled (it is
      !! only under `z_fixed`); a column whose layer `kstart` is live returns `kstart` after one test.
      !! Bed fillers (`h <= H_VANISHED`) are skipped, so a bottom flux lands in a layer that exists. A
      !! column with NO live layer returns `kstart`.
      integer, intent(in) :: nx, ny, nz
         !! Array extents; `k = 1` is the bed.
      real(wp), intent(in) :: h_layer(nx, ny, nz)
         !! Layer thicknesses (m).
      integer, value :: i, j
         !! Column (by value: a `do concurrent` index must not be passed by reference to a device helper).
      integer, value :: kstart
         !! Layer to start the upward scan from.
      integer :: k_fl

      rdb_vl_first_live_up = kstart
      do k_fl = kstart, nz
         ! The live test is written out (the strict `>` of `rdb_vl_is_live`), not called: see the
         ! note in `rdb_vl_first_live`.
         if (h_layer(i, j, k_fl) > H_VANISHED) then
            rdb_vl_first_live_up = k_fl
            exit
         end if
      end do
   end function rdb_vl_first_live_up

   pure subroutine rdb_vl_column_conc(nz, h_col, c_in, c_col)
      !$omp declare target
      !! 1-D entry point of `rdb_vl_column_conc_l` (`ld_vl = 1`): the donor
      !! substitution on a plain column.  Same body, same bits.
      integer, intent(in) :: nz
         !! Number of layers in the column; `k = 1` is the bed.
      real(wp), intent(in) :: h_col(nz)
         !! Layer thicknesses (m).
      real(wp), intent(in) :: c_in(nz)
         !! Stored layer concentration.
      real(wp), intent(out) :: c_col(nz)
         !! Layer concentration with fillers replaced by their donor's.
      call rdb_vl_column_conc_l(1, nz, h_col(1), c_in(1), c_col(1))
   end subroutine rdb_vl_column_conc

   pure subroutine rdb_vl_column_conc_l(ld_vl, nz, h_col, c_in, c_col)
      !$omp declare target
      !! DONOR-SUBSTITUTED concentration of every layer of a column: `c` on a live layer; on a
      !! vanished layer, the concentration of its DONOR (the nearest live layer above, or the
      !! topmost live layer for fillers reaching the column top). A column with no live layer reads
      !! `0`.
      !!
      !! A filler's stored `c` is right for transport (weighted by its own thickness) but wrong for
      !! a consumer integrating it over depth the filler does not occupy (FV-MOM6 cross-face Boole,
      !! BBL stratification); those read through this substitution.
      integer, intent(in) :: ld_vl
         !! Layer stride: 1 for a plain column, `WS_LANES` for one lane of a
         !! warp-blocked workspace (`rdb_constants :: WS_LANES`), `nx*ny` for
         !! a column of a 3-D field updated in place.
      integer, intent(in) :: nz
         !! Number of layers in the column; `k = 1` is the bed.
      real(wp), intent(in) :: h_col((nz - 1)*ld_vl + 1)
         !! Layer thicknesses (m), layer `k` at `(k - 1)*ld_vl + 1`.  Declared
         !! to the last element read, so a strided column of a 3-D field
         !! (`ld_vl = nx*ny`, passed `h(i, j, 1)`) conforms for every `(i, j)`.
      real(wp), intent(in) :: c_in((nz - 1)*ld_vl + 1)
         !! Stored layer concentration, same layout.
      real(wp), intent(inout) :: c_col((nz - 1)*ld_vl + 1)
         !! Layer concentration with fillers replaced by their donor's.  `inout`,
         !! not `out`: a strided dummy spans the other columns' elements between
         !! its strides, which `intent(out)` would make undefined on entry — in a
         !! `do concurrent` over columns, another iteration's data.
      integer :: k_vl, k_top_vl, k_don_vl

      k_top_vl = 0
      do k_vl = nz, 1, -1
         if (h_col((k_vl - 1)*ld_vl + 1) > H_VANISHED) then
            k_top_vl = k_vl
            exit
         end if
      end do
      if (k_top_vl == 0) then
         do k_vl = 1, nz
            c_col((k_vl - 1)*ld_vl + 1) = 0.0_wp
         end do
         return
      end if
      ! Walk DOWN: `k_don_vl` is the nearest live layer above `k_vl` — or the
      ! topmost live layer while the walk is still in the run above it.
      k_don_vl = k_top_vl
      do k_vl = nz, 1, -1
         if (h_col((k_vl - 1)*ld_vl + 1) > H_VANISHED) then
            c_col((k_vl - 1)*ld_vl + 1) = c_in((k_vl - 1)*ld_vl + 1)
            k_don_vl = k_vl
         else
            c_col((k_vl - 1)*ld_vl + 1) = c_in((k_don_vl - 1)*ld_vl + 1)
         end if
      end do
   end subroutine rdb_vl_column_conc_l
