!! Structured grid metadata
module rdb_grid
   !! Pure metadata describing a structured Cartesian grid: physical and
   !! ghosted dimensions, ghost width, and cell sizes. No allocatables,
   !! no GPU mapping needed.
   use rdb_constants, only: wp
   implicit none
   private

   public :: hgrid_t

   type :: hgrid_t
      integer  :: nx_total = 0
         !! Total cells in x including ghosts (nx_phys + 2*nghost)
      integer  :: ny_total = 0
         !! Total cells in y including ghosts
      integer  :: nx_phys = 0
         !! Physical (interior) cells in x
      integer  :: ny_phys = 0
         !! Physical (interior) cells in y
      integer  :: nghost = 2
         !! Ghost cell width on each side
      real(wp) :: dx = 0.0_wp
         !! Cell size in x (m)
      real(wp) :: dy = 0.0_wp
         !! Cell size in y (m)
      integer  :: i_offset_global = 0
         !! Global index offset for this subdomain: i_global = i_phys_local + i_offset_global
         !! (0 on a single-rank grid; formula fills add it when converting a local loop index
         !! to a physical coordinate)
      integer  :: j_offset_global = 0
         !! Global index offset in y (see i_offset_global)
      integer  :: nx_global = 0
         !! GLOBAL physical (interior) cells in x, i.e. the undecomposed domain extent.
         !! Equals `nx_phys` on a single rank; under MPI it is the sum over the rank row.
         !! Formula fills (bathymetry, IC seeders) that normalise a position by the domain
         !! size read it from here, so a fill cannot silently rebuild its pattern per tile.
      integer  :: ny_global = 0
         !! GLOBAL physical (interior) cells in y (see nx_global)
   contains
      procedure, non_overridable :: init => grid_init
   end type hgrid_t

contains

   subroutine grid_init(this, nx_phys, ny_phys, nghost, dx, dy)
      class(hgrid_t), intent(inout) :: this
      integer, intent(in) :: nx_phys, ny_phys, nghost
      real(wp), intent(in) :: dx, dy

      this%nx_phys = nx_phys
      this%ny_phys = ny_phys
      this%nghost = nghost
      this%dx = dx
      this%dy = dy
      this%nx_total = nx_phys + 2*nghost
      this%ny_total = ny_phys + 2*nghost
      ! Global extents default to the local ones (single rank); the MPI driver overwrites
      ! both from `decomp%nx_global` / `decomp%ny_global` right after this call.
      this%nx_global = nx_phys
      this%ny_global = ny_phys
   end subroutine grid_init

end module rdb_grid
