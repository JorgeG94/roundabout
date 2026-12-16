!! Ocean grid to ice-core extents (roundabout-original).
module rdb_ice_grid_extents
   !! The one place the CICE-port ice state slots meet the ocean grid type: `ice_extents_from_grid`
   !! copies the horizontal extents `init` needs out of an `hgrid_t` into the plain-integer
   !! `ice_extents_t` of the ice core (`rdb_ice_dims`), which never uses the grid itself.
   use rdb_grid, only: hgrid_t
   use rdb_ice_dims, only: ice_extents_t
   implicit none
   private

   public :: ice_extents_from_grid

contains

   pure function ice_extents_from_grid(grid) result(ext)
      !! The extents of `grid`: total (ghosted) and owned sizes, the ghost width, this tile's global
      !! offsets and the global x extent.
      type(hgrid_t), intent(in) :: grid
      type(ice_extents_t) :: ext

      ext%nx = grid%nx_total
      ext%ny = grid%ny_total
      ext%nghost = grid%nghost
      ext%nx_phys = grid%nx_phys
      ext%ny_phys = grid%ny_phys
      ext%i_offset_global = grid%i_offset_global
      ext%j_offset_global = grid%j_offset_global
      ext%nx_global = grid%nx_global
   end function ice_extents_from_grid

end module rdb_ice_grid_extents
