! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_bed_live_face.inc: the RULE that finds `kb_live`, the first LIVE layer at/above a face's
! static bed index (`ms%k_bot_u/v`). Under a `z_fixed`-family vcoord a drawdown can vanish that
! bed sliver without moving `kb`. Bed drag, BBL walks and the bed-BC row must all use the same
! `kb_live`, or the drag samples one row and the BC another (#178). Under `zfixed_closed_faces`
! a vanished layer on EITHER side decouples the face (MIN of the two); otherwise `kb_live = kb`.
! Needs `wp` and `rdb_vanished_layer.inc`; use `rdb_vl_is_live`, never a hand-rolled test.
pure function rdb_blf_is_live(hl, hr, zlevel_faces) result(is_live)
   !$omp declare target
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
