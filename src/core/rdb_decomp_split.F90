!! The x split of the process grid: which global columns each tile column `rx` owns.
!!
!! Default: the even split, remainder to the WEST tiles (`base + 1` for `rx < rem`).  With
!! `[mpi] x_widths` set, the widths are explicit (one per tile column, summing to `nx`), so
!! tiles over costly ocean (e.g. the kappa-shear-heavy strips of a global grid) can be made
!! narrower than tiles over land.  Every consumer of the split -- `decomp_init` and the
!! owner-routed north-fold plan (`rdb_ocean_fold_plan`) -- reads it HERE, so the two can never
!! disagree about who owns a column.  No dependencies: the fold plan stays pure index math.
module rdb_decomp_split
   implicit none
   private

   public :: decomp_split_set_widths
   public :: decomp_split_clear
   public :: decomp_split_is_custom
   public :: decomp_split_extent
   public :: decomp_split_owner

   integer, allocatable, save :: x_start(:)
      !! First global column of each tile column (1-based), `size = px + 1`, `x_start(px+1) = nx + 1`.
   integer, save :: split_nx = -1
      !! Global width the custom table was built for.

contains

   subroutine decomp_split_set_widths(nx, widths)
      !! Install explicit tile-column widths (caller has validated: positive, summing to `nx`).
      integer, intent(in) :: nx
      integer, intent(in) :: widths(:)
      integer :: r
      if (allocated(x_start)) deallocate (x_start)
      allocate (x_start(size(widths) + 1))
      x_start(1) = 1
      do r = 1, size(widths)
         x_start(r + 1) = x_start(r) + widths(r)
      end do
      split_nx = nx
   end subroutine decomp_split_set_widths

   subroutine decomp_split_clear()
      !! Back to the even split.
      if (allocated(x_start)) deallocate (x_start)
      split_nx = -1
   end subroutine decomp_split_clear

   pure logical function decomp_split_is_custom(nx, px) result(yes)
      !! The custom table applies to an `nx`-wide row cut into `px` tiles.
      integer, intent(in) :: nx, px
      yes = .false.
      if (allocated(x_start)) yes = (split_nx == nx .and. size(x_start) == px + 1)
   end function decomp_split_is_custom

   pure subroutine decomp_split_extent(nx, px, rx, a, w)
      !! First global column `a` (1-based) and width `w` of tile column `rx` (0-based).
      integer, intent(in) :: nx, px, rx
      integer, intent(out) :: a, w
      integer :: base, rem
      if (decomp_split_is_custom(nx, px)) then
         a = x_start(rx + 1)
         w = x_start(rx + 2) - x_start(rx + 1)
         return
      end if
      base = nx/px
      rem = mod(nx, px)
      if (rx < rem) then
         w = base + 1
         a = rx*(base + 1) + 1
      else
         w = base
         a = rem*(base + 1) + (rx - rem)*base + 1
      end if
   end subroutine decomp_split_extent

   pure function decomp_split_owner(nx, px, c) result(rx)
      !! Tile column (0-based) holding global column `c` (1..nx).
      integer, intent(in) :: nx, px, c
      integer :: rx
      integer :: base, rem, r
      if (decomp_split_is_custom(nx, px)) then
         rx = px - 1
         do r = 1, px
            if (c < x_start(r + 1)) then
               rx = r - 1
               exit
            end if
         end do
         return
      end if
      base = nx/px
      rem = mod(nx, px)
      if (c <= rem*(base + 1)) then
         rx = (c - 1)/(base + 1)
      else
         rx = rem + (c - 1 - rem*(base + 1))/base
      end if
   end function decomp_split_owner

end module rdb_decomp_split
