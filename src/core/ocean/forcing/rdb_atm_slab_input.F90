!! File inputs of the slab atmosphere: the reference surface fluxes (`[ocean.atm_slab] flux_reference = "file"`).
module rdb_atm_slab_input
   !! The reading half of `rdb_atm_slab`, NetCDF builds only. `atm_slab_input_configure` registers the reference
   !! sensible heat and vapour flux in the shared data reader (configure phase, before `ocean_state_enter_data`);
   !! `atm_slab_input_apply` blends them into the slab's slots once per step, after `ocean_data_input_update_all(t)`.
   !!
   !! **Files.** `(x, y, time)` on the model grid, whole grid, in the units and signs of the diagnostics `aslab_shf`
   !! (W/m^2) and `aslab_evap` (kg/m^2/s): + upward, cell mean over water and ice. The diagnostics are the FULL
   !! fluxes also in a run with a reference, so such a run compares with its reference file directly
   !! (`docs/howto/prepare_slab_reference_files.md`).
   !!
   !! **Time.** Linear between the records, which are the means of their intervals stamped at the centre. The slab
   !! receives the mean flux of a step, so `"linear"` reads the reference at the middle of the step: a file with one
   !! record per step returns the record itself. `"cyclic"` is the calendar-year mode of the reader
   !! (`clim_start_date`: one 365-day year, matched by date) and reads at the start of the step. `"static"` holds
   !! record 1. No record is held in silence: a run that ends after the last one is refused, a start before the first
   !! one stops the first step, and a single record needs `"static"`.
   !!
   !! **Restart.** The slots are rebuilt from the files at the top of every step: nothing here is restart state.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_logger, only: logger => global_logger
   use rdb_atm_slab, only: atm_slab_t
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_error_ring, only: fail
   use rdb_grid, only: hgrid_t
   use rdb_grid_reduce, only: grid_allreduce_max
   use rdb_ocean_data_input, only: ocean_data_input_t, ocean_data_input_register_2d, ocean_data_input_update_2d, &
                                   DATA_OOR_ERROR, DATA_TIME_LINEAR, DATA_TIME_STATIC
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   implicit none
   private

   public :: atm_slab_input_configure, atm_slab_input_apply

   real(wp), parameter :: SHF_REF_MAX = 1.0e5_wp, EVAP_REF_MAX = 0.1_wp      ! W/m^2, kg/m^2/s
      !! Far above any surface flux: a larger value on an active cell is a fill value, not a flux.
   integer, parameter :: BAD_REGISTER = 1, BAD_ONE_RECORD = 2, BAD_SHORT = 3
      !! Verdicts on a file: not readable, one record that is not `"static"`, ends before the run.

contains

   subroutine atm_slab_input_configure(cfg, reader, grid, slab, ierr)
      !! Register the two fields. The verdict on each is reduced over the ranks, so all of them refuse together.
      !! No-op without a reference.
      type(config_t), intent(in) :: cfg
      type(ocean_data_input_t), intent(inout) :: reader
      type(hgrid_t), intent(in) :: grid
      type(atm_slab_t), intent(inout) :: slab
      integer, intent(out), optional :: ierr
      integer :: ierr_l

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. slab%has_ref) return
      call register_ref(cfg, reader, grid, "shf_ref_file", trim(cfg%ocean%atm_slab%shf_ref_file), &
                        trim(cfg%ocean%atm_slab%shf_ref_var), slab%shf_ref_id, ierr)
      ierr_l = OCEAN_STATUS_OK
      if (present(ierr)) ierr_l = ierr
      if (ierr_l /= OCEAN_STATUS_OK) return
      call register_ref(cfg, reader, grid, "evap_ref_file", trim(cfg%ocean%atm_slab%evap_ref_file), &
                        trim(cfg%ocean%atm_slab%evap_ref_var), slab%evap_ref_id, ierr)
      if (present(ierr)) ierr_l = ierr
      if (ierr_l /= OCEAN_STATUS_OK) return
      if (cfg%ocean%atm_slab%relax_time <= 0.0_wp .and. grid%i_offset_global == 0 .and. &
          grid%j_offset_global == 0) then      ! one rank prints
         call logger%warning("[ocean.atm_slab] flux_reference = 'file' has no effect with relax_time = 0: the slab "// &
                             "is held at the file values")
      end if
   end subroutine atm_slab_input_configure

   subroutine register_ref(cfg, reader, grid, knob, path, var, id, ierr)
      !! One field, whose file the input names with `knob`.
      type(config_t), intent(in) :: cfg
      type(ocean_data_input_t), intent(inout) :: reader
      type(hgrid_t), intent(in) :: grid
      character(len=*), intent(in) :: knob, path, var
      integer, intent(inout) :: id
      integer, intent(inout), optional :: ierr
      integer :: ierr_l, bad
      real(wp) :: worst

      if (trim(cfg%ocean%atm_slab%ref_time_mode) == "cyclic") then
         call ocean_data_input_register_2d(reader, path, var, grid, grid%nx_total, grid%ny_total, &
                                           grid%nghost + 1, grid%nghost + 1, id, oor=DATA_OOR_ERROR, &
                                           clim_start_date=trim(cfg%start_date), whole_grid=.true., ierr=ierr_l)
      else
         call ocean_data_input_register_2d(reader, path, var, grid, grid%nx_total, grid%ny_total, &
                                           grid%nghost + 1, grid%nghost + 1, id, &
                                           time_mode=trim(cfg%ocean%atm_slab%ref_time_mode), &
                                           t_offset=0.5_wp*cfg%dt_fixed, oor=DATA_OOR_ERROR, whole_grid=.true., &
                                           start_date=trim(cfg%start_date), ierr=ierr_l)
      end if
      bad = 0
      if (ierr_l /= OCEAN_STATUS_OK) then
         bad = BAD_REGISTER
      else
         associate (fld => reader%fields(id))
            if (fld%time_mode /= DATA_TIME_STATIC .and. fld%nt == 1) then
               bad = BAD_ONE_RECORD
            else if (fld%time_mode == DATA_TIME_LINEAR) then
               ! the last step reads at `t_end - dt` plus the offset
               if (cfg%t_end - cfg%dt_fixed + fld%t_offset > fld%t_axis(fld%nt)) bad = BAD_SHORT
            end if
         end associate
      end if
      call grid_allreduce_max(grid, real(bad, wp), worst)
      select case (nint(worst))
      case (BAD_SHORT)
         call fail("atm_slab_input_configure: [ocean.atm_slab] "//knob//" ends before the run ([time] t_end); add "// &
                   "records, or use ref_time_mode = 'cyclic'", ierr, OCEAN_STATUS_ERR_SETUP)
      case (BAD_ONE_RECORD)
         call fail("atm_slab_input_configure: [ocean.atm_slab] "//knob//" has one record, which would be held for "// &
                   "the whole run; set ref_time_mode = 'static' if that is meant", ierr, OCEAN_STATUS_ERR_SETUP)
      case (BAD_REGISTER)
         call fail("atm_slab_input_configure: [ocean.atm_slab] "//knob//" could not be registered", ierr, &
                   OCEAN_STATUS_ERR_SETUP)
      case default     ! 0: the file can be used
      end select
   end subroutine register_ref

   subroutine atm_slab_input_apply(slab, reader, grid, t, ierr)
      !! The reference fluxes of the step that starts at `t` [s of model time]. A missing or non-finite value on a
      !! cell where the slab evolves is an error on every rank; the other cells are not looked at. Collective; a
      !! no-op without a reference.
      type(atm_slab_t), intent(inout) :: slab
      type(ocean_data_input_t), intent(in) :: reader
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: t
      integer, intent(inout), optional :: ierr
         !! `OCEAN_STATUS_ERR_SETUP` on such a value; absent: `error stop`.
      real(wp) :: bad_shf, bad_evap, bad, worst

      if (.not. slab%has_ref) return
      call ocean_data_input_update_2d(reader, slab%shf_ref_id, t, slab%nx_total, slab%ny_total, slab%shf_ref)
      call ocean_data_input_update_2d(reader, slab%evap_ref_id, t, slab%nx_total, slab%ny_total, slab%evap_ref)
      bad_shf = any_bad(slab%nx_total, slab%ny_total, grid%nghost, grid%nx_phys, grid%ny_phys, slab%active, &
                        slab%shf_ref, SHF_REF_MAX)
      bad_evap = any_bad(slab%nx_total, slab%ny_total, grid%nghost, grid%nx_phys, grid%ny_phys, slab%active, &
                         slab%evap_ref, EVAP_REF_MAX)
      bad = max(2.0_wp*bad_shf, bad_evap)
      ! The reduced value is the same on every rank, so every rank stops (or none).
      call grid_allreduce_max(grid, bad, worst)
      if (worst > 1.5_wp) then
         call fail("[ocean.atm_slab] shf_ref_file holds a missing or non-finite value on a wet cell (the file must "// &
                   "cover every ocean cell outside the ice shelves)", ierr, OCEAN_STATUS_ERR_SETUP)
      else if (worst > 0.5_wp) then
         call fail("[ocean.atm_slab] evap_ref_file holds a missing or non-finite value on a wet cell (the file must "// &
                   "cover every ocean cell outside the ice shelves)", ierr, OCEAN_STATUS_ERR_SETUP)
      end if
   end subroutine atm_slab_input_apply

   function any_bad(nx, ny, ng, nxp, nyp, active, f, f_max) result(bad)
      !! 1 when `f` is not finite, or larger than `f_max`, on an active cell of this rank, else 0.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: active(nx, ny), f(nx, ny), f_max
      real(wp) :: bad, here
      integer :: i, j

      bad = 0.0_wp
      !$acc parallel loop collapse(2) reduction(max:bad) private(here) present(active, f)
      do j = ng + 1, ng + nyp
         do i = ng + 1, ng + nxp
            here = 0.0_wp
            if (active(i, j) > 0.5_wp) then
               if (.not. ieee_is_finite(f(i, j))) then
                  here = 1.0_wp
               else if (abs(f(i, j)) > f_max) then
                  here = 1.0_wp
               end if
            end if
            bad = max(bad, here)
         end do
      end do
   end function any_bad

end module rdb_atm_slab_input
