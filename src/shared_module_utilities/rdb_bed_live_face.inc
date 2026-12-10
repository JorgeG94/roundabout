! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_bed_live_face.inc -- the "is this layer live at this face" RULE used to find `kb_live`,
! the first LIVE layer at/above a face's static bed index (`ms%k_bot_u/v`, filled once at
! configure from the `eta=0` target; see "Vertical Layer Convention" in CLAUDE.md).  Under a
! `z_fixed`-family vcoord a free-surface drawdown can vanish the nominal bed sliver `kb` points
! at (thickness <= `H_VANISHED` on one or both sides of the face) without moving `kb`.
! Everything that applies bed drag or BBL physics to "the bed row" -- `rdb_ocean_bottom_drag`'s
! explicit/implicit-fold drag and HBBL band walk, and `rdb_ocean_vdiff`'s bed-BC row placement in
! `diffuse_velocity_columns_impl` -- must walk up from `kb` to the same `kb_live`, or the drag
! law samples one row while the solver glues the bed BC to another (#178).
!
! Two regimes, matching `diffuse_velocity_columns_impl`'s own `hvel(k)` construction:
!
!   zlevel_faces (`[vcoord] zfixed_closed_faces`): the face column is the OVERLAP of its two
!     abutting cell columns, so a layer vanished on EITHER side decouples the face (MIN of the
!     two thicknesses).
!
!   otherwise: every row is live, `kb_live = kb`.  Nothing decouples the static bed row from
!     the live column there, so the result is bit-identical for every non-closed-face
!     configuration, including `zstar_full`'s dynamic bed pinch.
!
! Needs from the consuming module: `wp` (`rdb_constants`) and `#include "rdb_vanished_layer.inc"`;
! the liveness verdict is `rdb_vl_is_live`, never a hand-rolled `> H_VANISHED` (the
! `vanished-layer` pre-commit hook enforces this).
pure function rdb_blf_is_live(hl, hr, zlevel_faces) result(is_live)
   !$acc routine seq
   real(wp), intent(in) :: hl, hr
      !! The two abutting cells' layer thickness at this face/layer.
   logical, intent(in) :: zlevel_faces
   logical :: is_live

   if (zlevel_faces) then
      is_live = rdb_vl_is_live(min(hl, hr))
   else
      ! Off closed faces the static bed row stays the bed row (`kb_live = kb`); `hl`/`hr` are
      ! deliberately unread.
      is_live = .true.
   end if
end function rdb_blf_is_live
