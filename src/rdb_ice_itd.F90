!! Ice-thickness-distribution (ITD) restore: adjust_ice_categories.
module rdb_ice_itd
   !! Port of SIS2 `adjust_ice_categories` (`SIS_transport.F90:611-891`, Apache-2.0). SIS2 ships the
   !! "move all of it" WHOLE-CATEGORY shift, not the Lipscomb (2001) linear remap: when a category's
   !! mean mass crosses a bin boundary, its entire area and mass move to the adjacent category, merged
   !! by an area-weighted thickness average with upwind mass-weighted tracer mixing (mass and area
   !! conserving; equivalent to SIS2's `advect_tracers_thicker`).
   !!
   !! Ported with `ice_cover_discard = -1`, `ocean_part_min = 0`, `inconsistent_cover_bug = .false.`
   !! (open-water resum on).
   !!
   !! Steps per cell (same category array; order matters):
   !!   1. Massless cleanup: `m_ice <= 0` returns area to open water (applied in the resum).
   !!   2. Upward pass, `c = 1..ncat-1`: mass above `mh_lim(c+1)` moves all area and mass to `c+1`.
   !!   3. Downward pass, `c = ncat..2`: mass below `mh_lim(c)` moves all area and mass to `c-1`.
   !!   4. Cat-1 compress: `part(1) *= m_ice(1)/mh_lim(1)`, pinning `m_ice(1)` at the floor.
   !!   5. Open-water resum, only if step 1 or 4 fired: `part(0) = max(1 - sum part(c), 0)`.
   !!
   !! Not ported: melt ponds, the `t_surf` remap, `ice_cover_discard`, FATAL input checks (negative
   !! mass is treated as massless), and the `do_j` early exit (the per-cell `if` is the DC equivalent).
   !! Ridging is not here: `compress_ice` (`rdb_ice_transport`) is SIS2's `DO_RIDGING=.false.` path.
   !! ncat==1 short-circuit (bit-identity contract, see `rdb_ice_state`): the shim returns when
   !! `ice%ncat == 1`, so lumped mode never runs this module.
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ice_state, only: ocean_sea_ice_t, ice_select_mask
   use rdb_multilayer_state, only: multilayer_state_t
   implicit none
   private

   public :: ice_adjust_categories

contains

   subroutine ice_adjust_categories(grid, ms, ice)
      !! Outer shim (outer-shim + flat-impl pattern).  No-op when the ice slot is not live (`is_init`
      !! gate) or when `ice%ncat == 1` (bit-identity contract, see module docstring).  A pure area/mass
      !! reshuffle: no `dt`/`eos`.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(in), target :: ms
         !! READ-ONLY: only `wet_mask` is read (the gate).
      type(ocean_sea_ice_t), intent(inout), target :: ice
      real(wp), pointer, contiguous :: open_t(:, :)
         !! Where sea ice may exist (`ice_select_mask`).

      if (.not. ice%is_init) return
      if (ice%ncat == 1) return

      call ice_select_mask(ice, ms%wet_mask, open_t)
      call ice_adjust_categories_impl(open_t, ice%part_size, ice%m_ice, ice%m_snow, &
                                      ice%enth_ice, ice%enth_snow, ice%sal_ice, ice%mh_lim, &
                                      grid%nghost, ice%ncat, ice%nk_ice, &
                                      grid%nx_total, grid%ny_total)
   end subroutine ice_adjust_categories

   pure subroutine ice_adjust_categories_impl(wet_mask, part_size, m_ice, m_snow, &
                                              enth_ice, enth_snow, sal_ice, mh_lim, &
                                              nghost, ncat, nk, nx, ny)
      !! Device kernel: ONE `do concurrent(j, i)` over PHYSICAL cells (ghosts excluded), `wet_mask > 0.5`
      !! inner gate (never a masked DC header), serial `cat` loops inside; each cell touches only its own
      !! `(i, j, :)` slice.  Scalar temporaries only (no per-cell gather into category-sized arrays:
      !! register pressure, and no compile-time `ncat` cap).
      integer, intent(in) :: nghost, ncat, nk, nx, ny
         !! Grid + category + layer extents (declared first — decl-order).
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(inout) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(inout) :: m_ice(nx, ny, ncat)
      real(wp), intent(inout) :: m_snow(nx, ny, ncat)
      real(wp), intent(inout) :: enth_ice(nx, ny, ncat, nk)
      real(wp), intent(inout) :: enth_snow(nx, ny, ncat, 1)
      real(wp), intent(inout) :: sal_ice(nx, ny, ncat, nk)
      real(wp), intent(in) :: mh_lim(ncat + 1)

      integer :: i, j, i_lo, i_hi, j_lo, j_hi
      integer :: cat, lay
      logical :: resum
      real(wp) :: part_trans, part_sum
      real(wp) :: mca_ice_src, mca_ice_dst, mca_snow_src, mca_snow_dst, mnew, msnew

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(cat, lay, resum, part_trans, part_sum, &
                                                    mca_ice_src, mca_ice_dst, mca_snow_src, &
                                                    mca_snow_dst, mnew, msnew)
         if (wet_mask(i, j) > 0.5_wp) then
            resum = .false.

            ! ---- 1. Massless cleanup (SIS2:664-685) ----
            do cat = 1, ncat
               if (m_ice(i, j, cat) <= 0.0_wp) then
                  if (part_size(i, j, cat) > 0.0_wp) resum = .true.
                  part_size(i, j, cat) = 0.0_wp
               end if
            end do

            ! ---- 2. Upward pass, c = 1..ncat-1 ascending (SIS2:714-767) ----
            do cat = 1, ncat - 1
               if (part_size(i, j, cat)*m_ice(i, j, cat) > 0.0_wp .and. &
                   m_ice(i, j, cat) > mh_lim(cat + 1)) then
                  part_trans = part_size(i, j, cat)
                  mca_snow_src = part_size(i, j, cat)*m_snow(i, j, cat)
                  mca_snow_dst = part_size(i, j, cat + 1)*m_snow(i, j, cat + 1)
                  mca_ice_src = part_trans*m_ice(i, j, cat)
                  mca_ice_dst = part_size(i, j, cat + 1)*m_ice(i, j, cat + 1)

                  m_ice(i, j, cat + 1) = (part_trans*m_ice(i, j, cat) &
                                          + part_size(i, j, cat + 1)*m_ice(i, j, cat + 1)) &
                                         /(part_trans + part_size(i, j, cat + 1))
                  m_ice(i, j, cat) = mh_lim(cat + 1)
                  part_size(i, j, cat + 1) = part_size(i, j, cat + 1) + part_trans
                  part_size(i, j, cat) = part_size(i, j, cat) - part_trans

                  m_snow(i, j, cat) = 0.0_wp
                  if (part_size(i, j, cat + 1) > 0.0_wp) then
                     m_snow(i, j, cat + 1) = (mca_snow_src + mca_snow_dst)/part_size(i, j, cat + 1)
                  else
                     m_snow(i, j, cat + 1) = 0.0_wp
                  end if

                  mnew = mca_ice_src + mca_ice_dst
                  if (mca_ice_src > 0.0_wp .and. mnew > 0.0_wp) then
                     do lay = 1, nk
                        enth_ice(i, j, cat + 1, lay) = (mca_ice_src*enth_ice(i, j, cat, lay) &
                                                        + mca_ice_dst*enth_ice(i, j, cat + 1, lay)) &
                                                       /mnew
                        sal_ice(i, j, cat + 1, lay) = (mca_ice_src*sal_ice(i, j, cat, lay) &
                                                       + mca_ice_dst*sal_ice(i, j, cat + 1, lay)) &
                                                      /mnew
                     end do
                  end if
                  msnew = mca_snow_src + mca_snow_dst
                  if (mca_snow_src > 0.0_wp .and. msnew > 0.0_wp) then
                     enth_snow(i, j, cat + 1, 1) = (mca_snow_src*enth_snow(i, j, cat, 1) &
                                                    + mca_snow_dst*enth_snow(i, j, cat + 1, 1)) &
                                                   /msnew
                  end if
               end if
            end do

            ! ---- 3. Downward pass, c = ncat..2 descending (SIS2:786-839) ----
            do cat = ncat, 2, -1
               if (part_size(i, j, cat)*m_ice(i, j, cat) > 0.0_wp .and. &
                   m_ice(i, j, cat) < mh_lim(cat)) then
                  part_trans = part_size(i, j, cat)
                  mca_snow_src = part_size(i, j, cat)*m_snow(i, j, cat)
                  mca_snow_dst = part_size(i, j, cat - 1)*m_snow(i, j, cat - 1)
                  mca_ice_src = part_trans*m_ice(i, j, cat)
                  mca_ice_dst = part_size(i, j, cat - 1)*m_ice(i, j, cat - 1)

                  m_ice(i, j, cat - 1) = (part_trans*m_ice(i, j, cat) &
                                          + part_size(i, j, cat - 1)*m_ice(i, j, cat - 1)) &
                                         /(part_trans + part_size(i, j, cat - 1))
                  m_ice(i, j, cat) = mh_lim(cat)
                  part_size(i, j, cat - 1) = part_size(i, j, cat - 1) + part_trans
                  part_size(i, j, cat) = part_size(i, j, cat) - part_trans

                  m_snow(i, j, cat) = 0.0_wp
                  if (part_size(i, j, cat - 1) > 0.0_wp) then
                     m_snow(i, j, cat - 1) = (mca_snow_src + mca_snow_dst)/part_size(i, j, cat - 1)
                  else
                     m_snow(i, j, cat - 1) = 0.0_wp
                  end if

                  mnew = mca_ice_src + mca_ice_dst
                  if (mca_ice_src > 0.0_wp .and. mnew > 0.0_wp) then
                     do lay = 1, nk
                        enth_ice(i, j, cat - 1, lay) = (mca_ice_src*enth_ice(i, j, cat, lay) &
                                                        + mca_ice_dst*enth_ice(i, j, cat - 1, lay)) &
                                                       /mnew
                        sal_ice(i, j, cat - 1, lay) = (mca_ice_src*sal_ice(i, j, cat, lay) &
                                                       + mca_ice_dst*sal_ice(i, j, cat - 1, lay)) &
                                                      /mnew
                     end do
                  end if
                  msnew = mca_snow_src + mca_snow_dst
                  if (mca_snow_src > 0.0_wp .and. msnew > 0.0_wp) then
                     enth_snow(i, j, cat - 1, 1) = (mca_snow_src*enth_snow(i, j, cat, 1) &
                                                    + mca_snow_dst*enth_snow(i, j, cat - 1, 1)) &
                                                   /msnew
                  end if
               end if
            end do

            ! ---- 4. Cat-1 minimum-thickness compress (SIS2:850-864) ----
            if (mh_lim(1) > 0.0_wp) then
               if (m_ice(i, j, 1)*part_size(i, j, 1) > 0.0_wp .and. m_ice(i, j, 1) < mh_lim(1)) then
                  part_size(i, j, 1) = part_size(i, j, 1)*(m_ice(i, j, 1)/mh_lim(1))
                  if (m_ice(i, j, 1) > 0.0_wp) then
                     m_snow(i, j, 1) = m_snow(i, j, 1)*(mh_lim(1)/m_ice(i, j, 1))
                  end if
                  m_ice(i, j, 1) = mh_lim(1)
                  resum = .true.
               end if
            end if

            ! ---- 5. Open-water resum (SIS2:874-889) ----
            if (resum) then
               part_sum = 0.0_wp
               do cat = 1, ncat
                  part_sum = part_sum + part_size(i, j, cat)
               end do
               part_size(i, j, 0) = max(1.0_wp - part_sum, 0.0_wp)
            end if
         end if
      end do
   end subroutine ice_adjust_categories_impl

end module rdb_ice_itd
