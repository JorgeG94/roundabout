!! File inputs of the landfast-ice slot (`[ocean.ice_fast]`; roundabout-original).
module rdb_ice_fast_input
   !! The reading half of `rdb_ice_fast`, NetCDF builds only. `ice_fast_input_configure` runs in the configure
   !! phase, before `ocean_state_enter_data`: it reads the static grounded-iceberg field `berg_lambda` [1/m]
   !! (summed iceberg width per unit cell area) from a model-grid file into the host array the device map then
   !! copies. The file holds the field as `(x, y, t)` with a time coordinate variable, record 1 is read, and
   !! nothing is interpolated: the file must have the size of the model grid.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp
   use rdb_config, only: config_t
   use rdb_grid, only: hgrid_t
   use rdb_grid_reduce, only: grid_allreduce_max
   use rdb_ocean_data_input, only: ocean_data_input_load_static_2d
   use rdb_ice_fast, only: ice_fast_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   use rdb_error_ring, only: fail
   implicit none
   private

   public :: ice_fast_input_configure

contains

   subroutine ice_fast_input_configure(cfg, grid, fast, ierr)
      !! Load the iceberg field and refuse a value it cannot mean: every owned value must be finite and in
      !! [0, 1] 1/m, land included (the preprocessing writes 0 there), so a fill value never becomes an iceberg.
      !! The verdict is reduced over the ranks, so all of them refuse together. No-op unless the slot is live.
      type(config_t), intent(in) :: cfg
      type(hgrid_t), intent(in) :: grid
      type(ice_fast_t), intent(inout) :: fast
      integer, intent(out), optional :: ierr
      integer :: ierr_l, i, j
      logical :: ok

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. fast%is_init) return
      call ocean_data_input_load_static_2d(trim(cfg%ocean%ice_fast%berg_file), &
                                           trim(cfg%ocean%ice_fast%berg_var), grid, grid%nx_total, &
                                           grid%ny_total, grid%nghost + 1, grid%nghost + 1, &
                                           fast%berg_lambda, whole_grid=.true., ierr=ierr_l)
      if (any_rank(grid, ierr_l /= OCEAN_STATUS_OK)) then
         call fail("ice_fast_input_configure: [ocean.ice_fast] berg_file could not be read", ierr, &
                   OCEAN_STATUS_ERR_SETUP)
         return
      end if
      ok = .true.
      do j = grid%nghost + 1, grid%nghost + grid%ny_phys
         do i = grid%nghost + 1, grid%nghost + grid%nx_phys
            if (.not. ieee_is_finite(fast%berg_lambda(i, j))) then
               ok = .false.
            else if (fast%berg_lambda(i, j) < 0.0_wp .or. fast%berg_lambda(i, j) > 1.0_wp) then
               ok = .false.
            end if
         end do
      end do
      if (any_rank(grid,.not. ok)) then
         call fail("ice_fast_input_configure: [ocean.ice_fast] berg_file holds a value outside [0, 1] 1/m "// &
                   "(write 0, not a fill value, on land and where there is no iceberg)", ierr, &
                   OCEAN_STATUS_ERR_SETUP)
      end if
   end subroutine ice_fast_input_configure

   function any_rank(grid, bad) result(verdict)
      !! `.true.` on every rank when `bad` holds on at least one (collective).
      type(hgrid_t), intent(in) :: grid
      logical, intent(in) :: bad
      logical :: verdict
      real(wp) :: worst

      call grid_allreduce_max(grid, merge(1.0_wp, 0.0_wp, bad), worst)
      verdict = worst > 0.5_wp
   end function any_rank

end module rdb_ice_fast_input
