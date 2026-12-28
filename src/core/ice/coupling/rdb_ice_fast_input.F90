!! File inputs of the landfast-ice slot (`[ocean.ice_fast]`; roundabout-original).
module rdb_ice_fast_input
   !! The reading half of `rdb_ice_fast`, NetCDF builds only. `ice_fast_input_configure` runs in the configure
   !! phase, before `ocean_state_enter_data`: it reads the static grounded-iceberg field `berg_lambda` [1/m]
   !! (summed iceberg width per unit cell area) from a model-grid file into the host array the device map then
   !! copies. The file holds the field as `(x, y, t)` with a time coordinate variable, record 1 is read, and
   !! nothing is interpolated: the file (`tools/ice_bergs_to_model.py` writes it) must have the size of the model grid.
   !! With `map_file` it registers the
   !! landfast fraction in the shared data reader instead (windowed per rank, device-resident, interpolated in time),
   !! and `ice_fast_input_apply` blends it into the slot once per step, right after `ocean_data_input_update_all(t)`,
   !! and rebuilds the mask. A time outside the axis stops the run: maps are never held past their last record, and a
   !! file with a single record needs `map_time_mode = "static"`. The axis counts from model time 0; the reference
   !! date in its units is not read.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_logger, only: logger => global_logger
   use pic_types, only: dp
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_error_ring, only: fail
   use rdb_grid, only: hgrid_t
   use rdb_grid_reduce, only: grid_allreduce_max
   use rdb_ice_cgrid_metrics, only: ice_cgrid_metrics_t
   use rdb_ice_fast, only: ice_fast_t, ice_fast_map_apply
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_data_input, only: ocean_data_input_t, ocean_data_input_load_static_2d, &
                                   ocean_data_input_register_2d, ocean_data_input_update_2d, DATA_OOR_ERROR
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   implicit none
   private

   public :: ice_fast_input_configure, ice_fast_input_apply

contains

   subroutine ice_fast_input_configure(cfg, reader, grid, fast, ierr)
      !! Load the iceberg field and refuse a value it cannot mean: every owned value must be finite and in
      !! [0, 1] 1/m, land included (the preprocessing writes 0 there), so a fill value never becomes an iceberg.
      !! The verdict is reduced over the ranks, so all of them refuse together. No-op unless the slot is live.
      type(config_t), intent(in) :: cfg
      type(ocean_data_input_t), intent(inout) :: reader
      type(hgrid_t), intent(in) :: grid
      type(ice_fast_t), intent(inout) :: fast
      integer, intent(out), optional :: ierr
      integer :: ierr_l, i, j
      logical :: ok

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. fast%is_init) return
      if (fast%map) then
         call ocean_data_input_register_2d(reader, trim(cfg%ocean%ice_fast%map_file), &
                                           trim(cfg%ocean%ice_fast%map_var), grid, grid%nx_total, grid%ny_total, &
                                           grid%nghost + 1, grid%nghost + 1, fast%map_id, &
                                           time_mode=trim(cfg%ocean%ice_fast%map_time_mode), &
                                           cycle_period=real(cfg%ocean%ice_fast%map_cycle_period, dp), oor=DATA_OOR_ERROR, &
                                           whole_grid=.true., ierr=ierr_l)
         if (any_rank(grid, ierr_l /= OCEAN_STATUS_OK)) then
            call fail("ice_fast_input_configure: [ocean.ice_fast] map_file could not be registered", ierr, &
                      OCEAN_STATUS_ERR_SETUP)
            return
         end if
         ! the shared reader holds a single record for ever, whatever the mode
         if (reader%fields(fast%map_id)%nt == 1 .and. trim(cfg%ocean%ice_fast%map_time_mode) /= "static") then
            call fail("ice_fast_input_configure: [ocean.ice_fast] map_file has one record, which would be held for "// &
                      "the whole run; set map_time_mode = 'static' if that is meant", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         if (len_trim(cfg%ocean%ice_fast%berg_file) > 0 .and. grid%i_offset_global == 0 .and. &
             grid%j_offset_global == 0) then      ! one rank prints
            call logger%warning("[ocean.ice_fast] map_file is given: berg_file is ignored (the observed map is "// &
                                "the only landfast ice)")
         end if
         return
      end if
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

   subroutine ice_fast_input_apply(fast, reader, grid, bc, cm, t)
      !! The landfast map of time `t` [s of model time] into the slot. A no-op without a map.
      type(ice_fast_t), intent(inout) :: fast
      type(ocean_data_input_t), intent(in) :: reader
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(ice_cgrid_metrics_t), intent(in) :: cm
      real(dp), intent(in) :: t

      if (.not. fast%is_init .or. .not. fast%map) return
      call ocean_data_input_update_2d(reader, fast%map_id, t, fast%nx, fast%ny, fast%map_frac)
      call ice_fast_map_apply(fast, grid, bc, cm)
   end subroutine ice_fast_input_apply

end module rdb_ice_fast_input
