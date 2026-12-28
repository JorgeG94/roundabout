!! File inputs of the ice beyond the open edges (`[ocean.ice_obc] <edge>_file`; roundabout-original).
module rdb_ice_obc_input
   !! The reading half of `rdb_ice_obc`, NetCDF builds only. `ice_obc_input_configure` registers the variables of
   !! every edge of mode `"file"` in the shared data reader (configure phase, before `ocean_state_enter_data`), on the
   !! ranks that own a part of the edge, each of which reads the whole line. `ice_obc_input_apply` runs once per step
   !! after `ocean_data_input_update_all(t)`: it blends the records to the start of the step on the device, builds the
   !! columns and refills the ghosts.
   !!
   !! **File.** `(1, ny, t)` for west and east, `(nx, 1, t)` for south and north, on the cells of the edge row, with a
   !! finite value on every wet one. The volumes are per CELL area, so the blend of two records conserves them.
   !! One thickness per cell: the ice enters as one slab, in the category that holds it.
   !!
   !! **Time.** With `[time] start_date` and CF units with a reference date the records are read at their dates;
   !! otherwise the axis counts from model time 0. No record is held in silence: a run that ends after the last one is
   !! refused, a start before the first one stops the first step, and a single record needs `time_mode = "static"`.
   !!
   !! **Restart.** The ghosts are rebuilt from the files at the top of every step, before anything reads them, so
   !! nothing of the lines is restart state.
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use pic_types, only: dp
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_error_ring, only: fail
   use rdb_grid, only: hgrid_t
   use rdb_grid_reduce, only: grid_allreduce_max
   use rdb_halo, only: halo_allreduce_sum_i8
   use rdb_ice_cice_state, only: ice_update_state
   use rdb_ice_obc, only: ice_obc_t, ice_obc_line_t, ice_obc_line_build, ice_obc_fill_state
   use rdb_ice_state, only: ocean_sea_ice_t, ice_aggregates_fill
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_data_input, only: ocean_data_input_t, ocean_data_input_register_segment_2d, &
                                   ocean_data_input_update_2d, DATA_OOR_ERROR, DATA_EDGE_WEST, DATA_EDGE_EAST, &
                                   DATA_EDGE_SOUTH, DATA_EDGE_NORTH, DATA_TIME_LINEAR, DATA_TIME_STATIC
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   implicit none
   private

   public :: ice_obc_input_configure, ice_obc_input_apply

   integer, parameter :: EDGE(4) = [DATA_EDGE_WEST, DATA_EDGE_EAST, DATA_EDGE_SOUTH, DATA_EDGE_NORTH]
      !! Edge tag of `obc%line(k)`.
   integer, parameter :: BAD_REGISTER = 1, BAD_ONE_RECORD = 2, BAD_SHORT = 3
      !! Verdicts on a file: not readable, one record that is not `"static"`, ends before the run.
   character(len=5), parameter :: EDGE_NAME(4) = [character(len=5) :: "west", "east", "south", "north"]

contains

   subroutine ice_obc_input_configure(cfg, reader, grid, obc, ierr)
      !! Register the files. The verdict on each edge is reduced over the ranks, so all of them refuse together.
      type(config_t), intent(in) :: cfg
      type(ocean_data_input_t), intent(inout) :: reader
      type(hgrid_t), intent(in) :: grid
      type(ice_obc_t), intent(inout) :: obc
      integer, intent(out), optional :: ierr
      character(len=len(cfg%ocean%ice_obc%west%file)) :: path(4)
      real(wp) :: worst
      integer :: k, bad

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. obc%any_file) return
      path = [cfg%ocean%ice_obc%west%file, cfg%ocean%ice_obc%east%file, cfg%ocean%ice_obc%south%file, &
              cfg%ocean%ice_obc%north%file]
      do k = 1, 4
         if (.not. obc%line(k)%file) cycle
         bad = 0
         if (obc%line(k)%n > 0) call register_line(cfg, reader, grid, EDGE(k), trim(path(k)), obc%line(k), bad)
         call grid_allreduce_max(grid, real(bad, wp), worst)
         select case (nint(worst))
         case (BAD_SHORT)
            call fail("ice_obc_input_configure: [ocean.ice_obc] "//trim(EDGE_NAME(k))//"_file ends before the run "// &
                      "([time] t_end); add records, or use time_mode = 'cyclic'", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         case (BAD_ONE_RECORD)
            call fail("ice_obc_input_configure: [ocean.ice_obc] "//trim(EDGE_NAME(k))//"_file has one record, which "// &
                      "would be held for the whole run; set time_mode = 'static' if that is meant", ierr, &
                      OCEAN_STATUS_ERR_SETUP)
            return
         case (BAD_REGISTER)
            call fail("ice_obc_input_configure: [ocean.ice_obc] "//trim(EDGE_NAME(k))//"_file could not be registered", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         case default     ! 0: the file can be used
         end select
      end do
   end subroutine ice_obc_input_configure

   subroutine register_line(cfg, reader, grid, tag, path, line, bad)
      !! The variables of one edge. `bad`: 0 or a `BAD_*`.
      type(config_t), intent(in) :: cfg
      type(ocean_data_input_t), intent(inout) :: reader
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: tag
      character(len=*), intent(in) :: path
      type(ice_obc_line_t), intent(inout) :: line
      integer, intent(out) :: bad
      integer :: n1, n2

      bad = 0
      call line_shape(tag, line%n, n1, n2)
      call register_var(trim(cfg%ocean%ice_obc%var_conc), line%id_a)
      call register_var(trim(cfg%ocean%ice_obc%var_vice), line%id_v)
      call register_var(trim(cfg%ocean%ice_obc%var_vsno), line%id_s)
      call register_var(trim(cfg%ocean%ice_obc%var_tsfc), line%id_t)

   contains

      subroutine register_var(var, id)
         !! One variable; an empty name leaves `id = 0`.
         character(len=*), intent(in) :: var
         integer, intent(inout) :: id
         integer :: e

         if (bad /= 0 .or. len(var) == 0) return
         call ocean_data_input_register_segment_2d(reader, path, var, grid, tag, n1, n2, id, &
                                                   time_mode=trim(cfg%ocean%ice_obc%time_mode), &
                                                   cycle_period=real(cfg%ocean%ice_obc%cycle_period, dp), oor=DATA_OOR_ERROR, &
                                                   whole_line=.true., start_date=trim(cfg%start_date), ierr=e)
         if (e /= OCEAN_STATUS_OK) then
            bad = BAD_REGISTER
            return
         end if
         associate (fld => reader%fields(id))
            if (fld%time_mode == DATA_TIME_STATIC) return
            if (fld%nt == 1) then
               bad = BAD_ONE_RECORD
            else if (fld%time_mode == DATA_TIME_LINEAR .and. cfg%t_end > fld%t_axis(fld%nt) - fld%t_offset) then
               bad = BAD_SHORT
            end if
         end associate
      end subroutine register_var

   end subroutine register_line

   pure subroutine line_shape(tag, n, n1, n2)
      !! Extents of a line of `n` cells in the reader: `(1, n)` for west and east, `(n, 1)` for south and north.
      integer, intent(in) :: tag, n
      integer, intent(out) :: n1, n2

      n1 = n
      n2 = 1
      if (tag == DATA_EDGE_WEST .or. tag == DATA_EDGE_EAST) then
         n1 = 1
         n2 = n
      end if
   end subroutine line_shape

   subroutine ice_obc_input_apply(obc, reader, grid, bc, hm, ice, t)
      !! The ice beyond the edges at time `t` [s of model time]: lines, columns, ghosts, and the aggregates over
      !! them. A value on a wet cell that is no ice state stops the run on every rank. A no-op without a file.
      type(ice_obc_t), intent(inout) :: obc
      type(ocean_data_input_t), intent(in) :: reader
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(in) :: hm(grid%nx_total, grid%ny_total)
         !! Open mask of the T cells, `ice_cgrid_metrics_t%hm`.
      type(ocean_sea_ice_t), intent(inout) :: ice
      real(dp), intent(in) :: t
      integer(int64) :: nloc, nbad
      integer :: k

      if (.not. obc%any_file) return
      do k = 1, 4
         if (obc%line(k)%n > 0) call update_line(reader, EDGE(k), t, obc%line(k))
      end do
      call ice_obc_line_build(obc, grid, ice%cice, hm, nloc)
      call halo_allreduce_sum_i8(nloc, nbad)
      if (nbad > 0_int64) then
         call logger%error("ice_obc: "//to_string(nbad)//" wet cells beyond the open edges hold a value that is no "// &
                           "ice state in a file of [ocean.ice_obc] (concentration 0 to 1, ice and snow volume per "// &
                           "cell area in m, temperature in degC, no fill values)")
         error stop "ice_obc_input_apply: bad value in an edge file"
      end if
      call ice_obc_fill_state(obc, grid, bc, hm, ice%cice)
      call ice_update_state(ice%cice, .true.)
      call ice_aggregates_fill(ice)
   end subroutine ice_obc_input_apply

   subroutine update_line(reader, tag, t, line)
      !! The values of one line at time `t`, on the device.
      type(ocean_data_input_t), intent(in) :: reader
      integer, intent(in) :: tag
      real(dp), intent(in) :: t
      type(ice_obc_line_t), intent(inout) :: line
      integer :: n1, n2

      call line_shape(tag, line%n, n1, n2)
      call ocean_data_input_update_2d(reader, line%id_a, t, n1, n2, line%a)
      call ocean_data_input_update_2d(reader, line%id_v, t, n1, n2, line%v)
      if (line%id_s > 0) then
         call ocean_data_input_update_2d(reader, line%id_s, t, n1, n2, line%s)
      else
         call linear_impl(line%n, line%h_snow, 0.0_wp, line%a, line%s)
      end if
      if (line%id_t > 0) then
         call ocean_data_input_update_2d(reader, line%id_t, t, n1, n2, line%t)
      else
         call linear_impl(line%n, 0.0_wp, line%t_ice, line%a, line%t)
      end if
   end subroutine update_line

   pure subroutine linear_impl(n, slope, offset, f, g)
      !! `g = slope f + offset`; `g = offset` for a zero slope, whatever `f` holds.
      integer, intent(in) :: n
      real(wp), intent(in) :: slope, offset
      real(wp), intent(in) :: f(n)
      real(wp), intent(inout) :: g(n)
      integer :: i

      do concurrent(i=1:n)
         g(i) = offset
         if (slope /= 0.0_wp) g(i) = slope*f(i) + offset
      end do
   end subroutine linear_impl

end module rdb_ice_obc_input
