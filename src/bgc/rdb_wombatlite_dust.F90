!! WOMBAT-lite dust iron: the registration of the dust-flux file and the per-step read into the slot.
module rdb_wombatlite_dust
   !! Dust iron deposition (`[ocean.wombatlite] dust_file`), the reading half. Hamilton et al. (2020, Global
   !! Biogeochem. Cycles 34, e2019GB006448) give a monthly climatology of the soluble iron flux from dust and
   !! other aerosols; it is read as `dust_var` (default `SFe`, mol Fe m-2 s-1) from a model-grid file by the shared
   !! reader (`rdb_ocean_data_input`: windowed per rank, device-resident, a pure function of the model time).
   !!
   !! **Time.** With `[time] start_date` the field is read in the calendar-year cyclic mode of the reader
   !! (`clim_start_date`): the 12 monthly records of a 365-day year are matched to the calendar month by month,
   !! so a leap year does not slip them (only February is stretched, `calendar_clim365_time`). Without `start_date`
   !! it is the plain cyclic 365-day period. Either way the file axis is ONE year of records with CF time `units`,
   !! every stamp mapped onto the 365-day year through the reference date (e.g. "days since 1900-01-01" with the
   !! records in 2000, or "days since 2001-07-01" with stamps from 15.5 d); two years, or no units, are refused (see
   !! the `ocean_data_input` docstring).
   !!
   !! **Sign.** The file's flux is positive INTO the ocean; OM3's data-table factor of -1.0 cancels the reference
   !! framework's own -1.0, so the net is `+SFe`. `dust_factor` is the NET multiplier, default +1.0.
   !!
   !! **Per step.** `wombatlite_dust_apply` runs once per outer step right after `ocean_data_input_update_all(t)`
   !! (the reader's freshness contract) and the sea-ice / bulk-forcing fill: it blends the bracket into
   !! `wl%dust_raw`, forms `dust_factor * SFe` on wet cells (a land value of the file is ignored), weights by the
   !! open-water fraction with `dust_under_ice = "open_water"` (default `"full"`: OM3 parity), and folds it into the
   !! window mean the thermo interval's source call deposits (`rdb_wombatlite :: ocean_wombatlite_source`). The
   !! window holds the steps since the previous source call: with `diabatic_first` and a thermo ratio N the first
   !! call (step 0) holds ONE sample for the whole N-step interval and the last N-1 steps of a run are never
   !! deposited; the total deposit time is right (the runoff loads and gases share this). Owned cells only, so no
   !! seam exchange is needed. NetCDF builds only.
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_types, only: dp
   use rdb_calendar, only: CLIM365_YEAR_SECONDS
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_error_ring, only: fail
   use rdb_grid, only: hgrid_t
   use rdb_ocean_data_input, only: ocean_data_input_t, ocean_data_input_register_2d, ocean_data_input_update_2d, &
                                   DATA_OOR_ERROR
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   use rdb_wombatlite_inputs, only: wl_dust_accumulate_impl, wl_dust_accumulate_ow_impl
   use rdb_wombatlite_types, only: ocean_wombatlite_t
   implicit none
   private

   public :: wombatlite_dust_configure, wombatlite_dust_apply

contains

   subroutine wombatlite_dust_configure(cfg, reader, grid, wl, ierr)
      !! Register the dust field in the reader (the configure phase, before `ocean_state_enter_data`, as
      !! `sw_chl_configure`) and latch the knobs on the slot. No-op unless `wl%dust`. `ierr` is set (message
      !! logged) on a missing file or variable, a bad axis, or a time axis that is not one year of records (see
      !! the module docstring).
      type(config_t), intent(in) :: cfg
      type(ocean_data_input_t), intent(inout) :: reader
      type(hgrid_t), intent(in) :: grid
      type(ocean_wombatlite_t), intent(inout) :: wl
      integer, intent(out), optional :: ierr
      integer :: ierr_l

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. wl%dust) return
      if (.not. allocated(wl%dust_raw)) then
         call fail("wombatlite_dust_configure: dust on but the slot has no dust fields (sources off?)", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      wl%dust_factor = cfg%ocean%wombatlite%dust_factor
      wl%dust_open_water = trim(cfg%ocean%wombatlite%dust_under_ice) == "open_water"
      if (len_trim(cfg%start_date) > 0) then
         call ocean_data_input_register_2d(reader, trim(cfg%ocean%wombatlite%dust_file), &
                                           trim(cfg%ocean%wombatlite%dust_var), grid, grid%nx_total, &
                                           grid%ny_total, grid%nghost + 1, grid%nghost + 1, wl%dust_id, &
                                           oor=DATA_OOR_ERROR, clim_start_date=trim(cfg%start_date), ierr=ierr_l)
      else
         call ocean_data_input_register_2d(reader, trim(cfg%ocean%wombatlite%dust_file), &
                                           trim(cfg%ocean%wombatlite%dust_var), grid, grid%nx_total, &
                                           grid%ny_total, grid%nghost + 1, grid%nghost + 1, wl%dust_id, &
                                           time_mode="cyclic", cycle_period=CLIM365_YEAR_SECONDS, &
                                           oor=DATA_OOR_ERROR, clim_axis=.true., ierr=ierr_l)
      end if
      if (ierr_l /= OCEAN_STATUS_OK) then
         if (present(ierr)) then
            ierr = ierr_l
            return
         end if
         error stop "wombatlite_dust_configure: dust registration failed"
      end if
      call global_logger%info("WOMBATlite:       dust iron from "//trim(cfg%ocean%wombatlite%dust_file)//" ("// &
                              trim(cfg%ocean%wombatlite%dust_var)//"), factor "//to_string(wl%dust_factor)// &
                              " (net, +1 = +SFe into the ocean), under ice: "// &
                              trim(cfg%ocean%wombatlite%dust_under_ice))
   end subroutine wombatlite_dust_configure

   subroutine wombatlite_dust_apply(wl, reader, grid, wet_mask, open_water, t, dt)
      !! Once per outer step, right after `ocean_data_input_update_all(t)` and the fill of the open-water fraction:
      !! blend the dust bracket for `t` into `wl%dust_raw`, form the step's flux (wet cells, factor, open water) and
      !! fold it into the window mean `wl%dust_acc` over the owned cells (`w = dt/(t_acc + dt)`, `dt` this step),
      !! then advance the window counters. No-op unless `wl%dust`. `open_water` (the bulk forcing's open-water
      !! fraction) is needed, and used, only with `dust_under_ice = "open_water"`.
      type(ocean_wombatlite_t), intent(inout) :: wl
      type(ocean_data_input_t), intent(in) :: reader
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: wet_mask(grid%nx_total, grid%ny_total)
      real(wp), intent(in), optional :: open_water(grid%nx_total, grid%ny_total)
      real(dp), intent(in) :: t
      real(wp), intent(in) :: dt
      integer :: nx, ny, ng
      real(wp) :: w

      if (.not. wl%dust) return
      nx = grid%nx_total
      ny = grid%ny_total
      ng = grid%nghost
      call ocean_data_input_update_2d(reader, wl%dust_id, t, nx, ny, wl%dust_raw)
      w = dt/(wl%dust_t_acc + dt)
      if (wl%dust_open_water) then
         if (.not. present(open_water)) then
            error stop "wombatlite_dust_apply: dust_under_ice = open_water but no open-water fraction"
         end if
         call wl_dust_accumulate_ow_impl(nx, ny, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, w, &
                                         wl%dust_factor, wl%dust_raw, wet_mask, open_water, wl%dust_acc)
      else
         call wl_dust_accumulate_impl(nx, ny, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, w, &
                                      wl%dust_factor, wl%dust_raw, wet_mask, wl%dust_acc)
      end if
      wl%dust_t_acc = wl%dust_t_acc + dt
      wl%dust_n_acc = wl%dust_n_acc + 1.0_wp
   end subroutine wombatlite_dust_apply

end module rdb_wombatlite_dust
