!! File inputs of the ocean beyond the open edges (`[ocean.obc_data] <edge>_file`; roundabout-original).
module rdb_ocean_obc_input
   !! The reading half of `rdb_ocean_obc`, NetCDF builds only. `ocean_obc_input_configure` registers the variables
   !! of every edge with a file in the shared data reader and allocates the boundary data (after the edges are
   !! configured, before `ocean_state_enter_data`), on the ranks that own a part of the edge, each of which reads
   !! the whole line. `ocean_obc_input_apply` runs once per step after `ocean_data_input_update_all(t)`: it blends
   !! the records to the start of the step on the device and puts them on the layers of the edge cells.
   !!
   !! **File.** `(1, ny, nz, t)` for west and east, `(nx, 1, nz, t)` for south and north, the sea level without the
   !! `nz`; `depth(nz)` in m, positive down, increasing. Finite on every level of every wet cell of the edge, also
   !! below the bed of the source (`tools/ocean_edge_to_model.f90` fills it).
   !!
   !! **Time.** As the sea ice files (`rdb_ice_obc_input`): dated with `[time] start_date` and CF units with a
   !! reference date, else counted from model time 0. No record is held in silence.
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
   use rdb_io_netcdf, only: nc_open_read, nc_close, nc_get_dim_len, nc_get_varid, nc_get_var_1d
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, ocean_bc_face_tag_t, OBC_OPEN, OBC_TIDAL
   use rdb_ocean_data_input, only: ocean_data_input_t, ocean_data_input_register_segment_2d, &
                                   ocean_data_input_register_segment_3d, ocean_data_input_update_2d, &
                                   ocean_data_input_update_3d, DATA_OOR_ERROR, DATA_EDGE_WEST, DATA_EDGE_EAST, &
                                   DATA_EDGE_SOUTH, DATA_EDGE_NORTH, DATA_TIME_LINEAR, DATA_TIME_STATIC
   use rdb_ocean_obc, only: ocean_obc_t, ocean_obc_line_t, ocean_obc_line_alloc, ocean_obc_build
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   implicit none
   private

   public :: ocean_obc_input_configure, ocean_obc_input_apply

   integer, parameter :: EDGE(4) = [DATA_EDGE_WEST, DATA_EDGE_EAST, DATA_EDGE_SOUTH, DATA_EDGE_NORTH]
      !! Edge tag of `obc%line(k)`.
   character(len=5), parameter :: EDGE_NAME(4) = [character(len=5) :: "west", "east", "south", "north"]
   integer, parameter :: BAD_REGISTER = 1, BAD_DEPTH = 2, BAD_ONE_RECORD = 3, BAD_SHORT = 4, &
                         BAD_EARLY = 5
      !! Verdicts on a file: not readable, no usable depth axis, one record that is not `"static"`, ends before
      !! the run, starts after it.

contains

   subroutine ocean_obc_input_configure(cfg, reader, grid, ms, bc, obc, t_start, ierr)
      !! Register the files and allocate the boundary data. The verdict on each edge is reduced over the ranks, so
      !! all of them refuse together. A no-op without a file.
      type(config_t), intent(in) :: cfg
      type(ocean_data_input_t), intent(inout) :: reader
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_bc_state_t), intent(inout) :: bc
      type(ocean_obc_t), intent(inout) :: obc
      real(dp), intent(in) :: t_start
         !! Model time the run starts at, 0 or that of the restart [s].
      integer, intent(out), optional :: ierr
      character(len=len(cfg%ocean%obc_data%west_file)) :: path(4)
      character(len=:), allocatable :: what
      logical :: has(4)
      real(wp) :: worst
      integer :: k, bad
      integer :: tag(4)

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      path = [cfg%ocean%obc_data%west_file, cfg%ocean%obc_data%east_file, cfg%ocean%obc_data%south_file, &
              cfg%ocean%obc_data%north_file]
      obc%any_file = any(len_trim(path) > 0)
      if (.not. obc%any_file) return
      if (cfg%ocean%bt%n_inner < 1) then
         call fail("ocean_obc_input_configure: [ocean.obc_data] needs the split barotropic solve ([ocean.bt] "// &
                   "n_inner >= 1 or auto_n_inner = true)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      obc%ssh_offset = cfg%ocean%obc_data%ssh_offset
      has = [bc%has_west, bc%has_east, bc%has_south, bc%has_north]
      ! the tags of the run: a staged topology can have made an edge periodic after `validate_config`
      tag = [bc%west%bc_type, bc%east%bc_type, bc%south%bc_type, bc%north%bc_type]
      do k = 1, 4
         if (len_trim(path(k)) == 0) cycle
         if (tag(k) /= OBC_OPEN .and. tag(k) /= OBC_TIDAL) then
            call fail("ocean_obc_input_configure: [ocean.obc_data] "//trim(EDGE_NAME(k))//"_file is set but the edge "// &
                      "is neither 'open' nor 'tidal'", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         bad = 0
         if (has(k)) call register_line(cfg, reader, grid, EDGE(k), trim(path(k)), t_start, obc%line(k), bad)
         call grid_allreduce_max(grid, real(bad, wp), worst)
         what = "ocean_obc_input_configure: [ocean.obc_data] "//trim(EDGE_NAME(k))//"_file "
         select case (nint(worst))
         case (BAD_EARLY)
            call fail(what//"starts after the run; add a record at or before its first step", ierr, &
                      OCEAN_STATUS_ERR_SETUP)
            return
         case (BAD_SHORT)
            call fail(what//"ends before the run ([time] t_end); add records, or use time_mode = 'cyclic'", ierr, &
                      OCEAN_STATUS_ERR_SETUP)
            return
         case (BAD_ONE_RECORD)
            call fail(what//"has one record, which would be held for the whole run; set time_mode = 'static' if "// &
                      "that is meant", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         case (BAD_DEPTH)
            call fail(what//"has no usable depth axis: a coordinate variable '"// &
                      trim(cfg%ocean%obc_data%var_depth)//"' in m, >= 0 and increasing downwards", ierr, &
                      OCEAN_STATUS_ERR_SETUP)
            return
         case (BAD_REGISTER)
            call fail(what//"could not be registered", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         case default     ! 0: the file can be used
         end select
      end do
      call alloc_data(obc%line(1), grid%ny_total, ms%nz_ml, bc%n_tracers, bc%west, bc%data_tracer_west, &
                      bc%data_u_west, bc%data_ub_west, bc%data_eta_west)
      call alloc_data(obc%line(2), grid%ny_total, ms%nz_ml, bc%n_tracers, bc%east, bc%data_tracer_east, &
                      bc%data_u_east, bc%data_ub_east, bc%data_eta_east)
      call alloc_data(obc%line(3), grid%nx_total, ms%nz_ml, bc%n_tracers, bc%south, bc%data_tracer_south, &
                      bc%data_v_south, bc%data_vb_south, bc%data_eta_south)
      call alloc_data(obc%line(4), grid%nx_total, ms%nz_ml, bc%n_tracers, bc%north, bc%data_tracer_north, &
                      bc%data_v_north, bc%data_vb_north, bc%data_eta_north)
   end subroutine ocean_obc_input_configure

   subroutine alloc_data(line, nl, nz, nt, edge_bc, tr, u, ub, eta)
      !! The boundary data of one edge: the constants for the tracers, an exterior at rest. `u` only for a file
      !! with a velocity: the baroclinic step tells by it whether to relax the layers.
      type(ocean_obc_line_t), intent(in) :: line
      integer, intent(in) :: nl, nz, nt
      type(ocean_bc_face_tag_t), intent(in) :: edge_bc
      real(wp), allocatable, intent(inout) :: tr(:, :, :), u(:, :), ub(:), eta(:)
      integer :: it

      if (line%n == 0) return
      allocate (tr(nl, nz, nt), ub(nl), eta(nl), source=0.0_wp)
      if (line%id_u > 0) allocate (u(nl, nz), source=0.0_wp)
      if (.not. allocated(edge_bc%clamped_tracer)) return
      do it = 1, min(nt, size(edge_bc%clamped_tracer))
         tr(:, :, it) = edge_bc%clamped_tracer(it)
      end do
   end subroutine alloc_data

   subroutine register_line(cfg, reader, grid, tag, path, t_start, line, bad)
      !! The variables of one edge. `bad`: 0 or a `BAD_*`.
      type(config_t), intent(in) :: cfg
      type(ocean_data_input_t), intent(inout) :: reader
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: tag
      character(len=*), intent(in) :: path
      real(dp), intent(in) :: t_start
      type(ocean_obc_line_t), intent(inout) :: line
      integer, intent(out) :: bad
      real(wp), allocatable :: z(:)
      integer :: n, n1, n2, nz

      bad = 0
      n = grid%nx_global
      if (tag == DATA_EDGE_WEST .or. tag == DATA_EDGE_EAST) n = grid%ny_global
      nz = 1
      if (len_trim(cfg%ocean%obc_data%var_temp) + len_trim(cfg%ocean%obc_data%var_salt) + &
          len_trim(velocity_name(cfg, tag)) > 0) then
         call read_depth(path, trim(cfg%ocean%obc_data%var_depth), z, bad)
         if (bad /= 0) return
         nz = size(z)
      end if
      call ocean_obc_line_alloc(line, n, nz)
      if (allocated(z)) line%z = z
      call line_shape(tag, n, n1, n2)
      call register_var(trim(cfg%ocean%obc_data%var_temp), .true., line%id_t)
      call register_var(trim(cfg%ocean%obc_data%var_salt), .true., line%id_s)
      call register_var(velocity_name(cfg, tag), .true., line%id_u)
      call register_var(trim(cfg%ocean%obc_data%var_ssh), .false., line%id_eta)

   contains

      subroutine register_var(var, on_levels, id)
         !! One variable; an empty name leaves `id = 0`.
         character(len=*), intent(in) :: var
         logical, intent(in) :: on_levels
         integer, intent(inout) :: id
         integer :: e

         if (bad /= 0 .or. len(var) == 0) return
         if (on_levels) then
            call ocean_data_input_register_segment_3d(reader, path, var, grid, tag, nz, n1, n2, nz, id, &
                                                      time_mode=trim(cfg%ocean%obc_data%time_mode), &
                                                      cycle_period=real(cfg%ocean%obc_data%cycle_period, dp), &
                                                      oor=DATA_OOR_ERROR, whole_line=.true., &
                                                      start_date=trim(cfg%start_date), ierr=e)
         else
            call ocean_data_input_register_segment_2d(reader, path, var, grid, tag, n1, n2, id, &
                                                      time_mode=trim(cfg%ocean%obc_data%time_mode), &
                                                      cycle_period=real(cfg%ocean%obc_data%cycle_period, dp), &
                                                      oor=DATA_OOR_ERROR, whole_line=.true., &
                                                      start_date=trim(cfg%start_date), ierr=e)
         end if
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
            else if (fld%time_mode == DATA_TIME_LINEAR .and. t_start < fld%t_axis(1) - fld%t_offset) then
               bad = BAD_EARLY
            end if
         end associate
      end subroutine register_var

   end subroutine register_line

   pure function velocity_name(cfg, tag) result(name)
      !! The variable of the velocity across the edge `tag`.
      type(config_t), intent(in) :: cfg
      integer, intent(in) :: tag
      character(len=:), allocatable :: name

      name = trim(cfg%ocean%obc_data%var_v)
      if (tag == DATA_EDGE_WEST .or. tag == DATA_EDGE_EAST) name = trim(cfg%ocean%obc_data%var_u)
   end function velocity_name

   subroutine read_depth(path, var, z, bad)
      !! The depth of the levels, a coordinate variable (named as its dimension).
      character(len=*), intent(in) :: path, var
      real(wp), allocatable, intent(out) :: z(:)
      integer, intent(out) :: bad
      integer :: ncid, varid, nz, e, ec

      bad = BAD_REGISTER
      call nc_open_read(path, ncid, ierr=e)
      if (e /= 0) return
      bad = BAD_DEPTH
      call nc_get_dim_len(ncid, var, nz, ierr=e)
      if (e == 0) call nc_get_varid(ncid, var, varid, ierr=e)
      if (e == 0) then
         allocate (z(nz), source=0.0_wp)
         call nc_get_var_1d(ncid, varid, z, ierr=e)
      end if
      call nc_close(ncid, ierr=ec)
      if (e /= 0) return
      if (nz < 1) return
      if (.not. (z(1) >= 0.0_wp .and. z(nz) < 2.0e4_wp)) return
      if (.not. all(z(2:) > z(:nz - 1))) return
      bad = 0
   end subroutine read_depth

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

   subroutine ocean_obc_input_apply(obc, reader, grid, ms, bed, wet, bc, t)
      !! The boundary data at time `t` [s of model time] on the layers `ms%h_layer`. A value on a wet cell that is
      !! no ocean state stops the run on every rank. A no-op without a file.
      type(ocean_obc_t), intent(inout) :: obc
      type(ocean_data_input_t), intent(in) :: reader
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: bed(grid%nx_total, grid%ny_total)
         !! Depth of the bed below the resting sea level [m].
      real(wp), intent(in) :: wet(grid%nx_total, grid%ny_total)
      type(ocean_bc_state_t), intent(inout) :: bc
      real(dp), intent(in) :: t
      integer(int64) :: nloc, nbad
      integer :: k

      if (.not. obc%any_file) return
      do k = 1, 4
         if (obc%line(k)%n > 0) call update_line(reader, EDGE(k), t, obc%line(k))
      end do
      call ocean_obc_build(obc, grid, bc, ms%nz_ml, ms%h_layer, bed, wet, ms%idx_temperature, ms%idx_salinity, &
                           ms%idx_pseudo_salt, nloc)
      call halo_allreduce_sum_i8(nloc, nbad)
      if (nbad > 0_int64) then
         call logger%error("ocean_obc: "//to_string(nbad)//" values on wet cells of the open edges are no ocean "// &
                           "state in a file of [ocean.obc_data] (temperature in degC, salinity in g/kg, velocity "// &
                           "in m/s, sea level in m, no fill values on any level)")
         error stop "ocean_obc_input_apply: bad value in an edge file"
      end if
   end subroutine ocean_obc_input_apply

   subroutine update_line(reader, tag, t, line)
      !! The values of one line at time `t`, on the device.
      type(ocean_data_input_t), intent(in) :: reader
      integer, intent(in) :: tag
      real(dp), intent(in) :: t
      type(ocean_obc_line_t), intent(inout) :: line
      integer :: n1, n2

      call line_shape(tag, line%n, n1, n2)
      if (line%id_t > 0) call ocean_data_input_update_3d(reader, line%id_t, t, n1, n2, line%nz, line%t)
      if (line%id_s > 0) call ocean_data_input_update_3d(reader, line%id_s, t, n1, n2, line%nz, line%s)
      if (line%id_u > 0) call ocean_data_input_update_3d(reader, line%id_u, t, n1, n2, line%nz, line%u)
      if (line%id_eta > 0) call ocean_data_input_update_2d(reader, line%id_eta, t, n1, n2, line%eta)
   end subroutine update_line

end module rdb_ocean_obc_input
