!! NetCDF emit hook for the ocean diagnostics registry.
module rdb_ocean_diag_netcdf
    !! Writes the diag manager's per-fire output to NetCDF: one file per process (`open_stream`), or
    !! one file for the run through the I/O server (`open_run_stream`, `[output] use_io_server`).
    !! Each diag var carries its own `time_<name>` unlimited dim + coord var, so vars firing at
    !! different cadences stay independent. CF-1.8 attributes.
   !!
   !! Usage:
   !!     call open_stream(state%diag, "rdb_diag.nc")
   !!     ! ... step the diag manager as usual ...
   !!     call close_stream(state%diag)
   !!
    !! After `open_stream`, the diag manager emits a slice on every cadence-fire via the
    !! `emit_post_fire` pointer bound here.
   use, intrinsic :: iso_fortran_env, only: real32, real64
   use netcdf, only: nf90_put_var, nf90_sync, nf90_open, nf90_close, nf90_nowrite, nf90_noerr, &
                     nf90_inquire, nf90_inquire_dimension, nf90_max_name
   use pic_logger, only: logger => global_logger
   use rdb_calendar, only: date_to_string
   use rdb_constants, only: wp
   use rdb_decomp, only: decomp_t
   use rdb_io_netcdf, only: nc_check, nc_close, nc_create_from_schema, &
                            nc_put_var_3d_slice, nc_put_var_4d_slice, &
                            nc_put_var_3d_slice_r4, nc_put_var_4d_slice_r4, NC_WP, NC_R4
   use rdb_io_schema, only: io_schema_t, IO_AXIS_X, IO_AXIS_Y
   use rdb_io_server, only: io_client_open, io_client_put, io_client_put_values, io_client_close, &
                            IO_LANE_DIAG
   use rdb_ocean_diag, only: ocean_diag_t, diag_var_t, DIAG_MISSING_VALUE, DIAG_VGRID_GLOBAL, cadence_is_monthly
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_IO
   implicit none
   private

   public :: open_stream, open_run_stream, close_stream
   public :: diag_xtype_from_name
   public :: diag_file_has_frames

contains

   function diag_xtype_from_name(name) result(xtype)
        !! Map the `[ocean.diag] output_precision` string onto a NetCDF element type for the
        !! diagnostic DATA variables.
        !!
        !! `"double"` (default, or empty) => `NC_WP`; `"single"` => `NC_R4` (half the bytes per
        !! frame). The input schema validates the value; an unknown string warns and falls back to
        !! `NC_WP` (never silently downgrades). This governs the diagnostic stream ONLY: restarts,
        !! gauges and console conservation totals cannot be single precision.
      character(len=*), intent(in) :: name
      integer :: xtype

      select case (trim(name))
      case ("", "double")
         xtype = NC_WP
      case ("single")
         xtype = NC_R4
      case default
         call logger%warning("[ocean.diag] output_precision = '"//trim(name)// &
                             "' not recognised; writing double precision")
         xtype = NC_WP
      end select
   end function diag_xtype_from_name

   function diag_file_has_frames(filename) result(has_frames)
      !! `.true.` when `filename` exists and holds at least one record of any diagnostic, or cannot
      !! be read (never judged empty). `.false.` when it is absent or a stream closed before its
      !! first fire, as a setup refused after `open_stream` leaves behind.
      character(len=*), intent(in) :: filename
      logical :: has_frames
      character(len=nf90_max_name) :: dim_name
      integer :: ncid, ndims, dimid, dim_len, discard

      inquire (file=filename, exist=has_frames)
      if (.not. has_frames) return
      if (nf90_open(filename, nf90_nowrite, ncid) /= nf90_noerr) return
      if (nf90_inquire(ncid, nDimensions=ndims) == nf90_noerr) then
         has_frames = .false.
         do dimid = 1, ndims
            if (nf90_inquire_dimension(ncid, dimid, name=dim_name, len=dim_len) /= nf90_noerr) then
               has_frames = .true.
            else if (index(dim_name, "time_") == 1 .and. dim_len > 0) then
               has_frames = .true.
            end if
         end do
      end if
      discard = nf90_close(ncid)
   end function diag_file_has_frames

   subroutine open_stream(diag, filename, deflate_level, &
                          px, py, i_start, j_start, &
                          nx_global, ny_global, nx_local, ny_local, nghost, &
                          output_precision, ierr)
        !! Create the NetCDF file and define dims and vars for every registered diag var, and bind
        !! the post-fire emit hook. Call AFTER all `register` calls (later vars are not written).
        !!
        !! `deflate_level` (0-9, default 0 = off) gzips the data vars (level 1 is usually optimal).
        !! Optional decomposition attrs (`px`, `i_start`, ..., `nghost`) are written as global
        !! attributes for `tools/merge_output.py`.
        !!
        !! `ierr` present: any failure closes the partial file, logs the NetCDF reason, sets `ierr =
        !! OCEAN_STATUS_ERR_IO` and returns with `is_open = .false.`. Absent: `error stop`.
      class(ocean_diag_t), intent(inout) :: diag
      character(len=*), intent(in) :: filename
      integer, intent(in), optional :: deflate_level
      integer, intent(in), optional :: px
         !! Number of ranks in the x direction (process grid).
      integer, intent(in), optional :: py
         !! Number of ranks in the y direction (process grid).
      integer, intent(in), optional :: i_start
         !! 1-based global column index of this rank's first physical cell.
      integer, intent(in), optional :: j_start
         !! 1-based global row index of this rank's first physical cell.
      integer, intent(in), optional :: nx_global
         !! Total number of physical columns in the global domain.
      integer, intent(in), optional :: ny_global
         !! Total number of physical rows in the global domain.
      integer, intent(in), optional :: nx_local
         !! Number of physical columns on this rank (excluding ghost cells).
      integer, intent(in), optional :: ny_local
         !! Number of physical rows on this rank (excluding ghost cells).
      integer, intent(in), optional :: nghost
         !! Number of ghost cells on each side of the local domain.
      character(len=*), intent(in), optional :: output_precision
          !! `"double"` (default / absent) or `"single"`: element type of the DATA variables. Time
          !! coordinate variables stay `NC_WP` regardless (a handful of values per frame, routinely
          !! differenced).
      integer, intent(out), optional :: ierr
          !! Non-zero (`OCEAN_STATUS_ERR_IO`) on any NetCDF failure when present; absent ⇒
          !! `error stop`.
      type(io_schema_t) :: schema
      integer, allocatable :: dimids(:), varids(:)
      integer :: i, n1, n2, n3_max, x_axis, y_axis, local_ierr

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (diag%nc_stream%is_open) return

      call describe_file(diag, filename, output_precision, schema)
      ! Decomposition window attrs, written only in multi-rank runs. The merge tool uses these to
      ! place each rank's physical-cell slice into the global array, trimming the `nghost` halo on
      ! each side before stitching.
      if (present(px)) call schema%att_int(0, "px", px)
      if (present(py)) call schema%att_int(0, "py", py)
      if (present(i_start)) call schema%att_int(0, "i_start", i_start)
      if (present(j_start)) call schema%att_int(0, "j_start", j_start)
      if (present(nx_global)) call schema%att_int(0, "nx_global", nx_global)
      if (present(ny_global)) call schema%att_int(0, "ny_global", ny_global)
      if (present(nx_local)) call schema%att_int(0, "nx_local", nx_local)
      if (present(ny_local)) call schema%att_int(0, "ny_local", ny_local)
      if (present(nghost)) call schema%att_int(0, "nghost", nghost)

      if (diag%nvars > 0) then
         ! Spatial dims from var 1 (all vars share the same horizontal extent; a global scalar has it
         ! in the plane it reduces).
         if (diag%vars(1)%output_vgrid == DIAG_VGRID_GLOBAL) then
            n1 = size(diag%vars(1)%layer_buffer, 1)
            n2 = size(diag%vars(1)%layer_buffer, 2)
         else
            n1 = size(diag%vars(1)%output_buffer, 1)
            n2 = size(diag%vars(1)%output_buffer, 2)
         end if
         call schema%add_axis("x", n1, x_axis)
         call schema%add_axis("y", n2, y_axis)
         call describe_vars(diag, schema, x_axis, y_axis, deflate_level)
      end if

      call nc_create_from_schema(schema, diag%nc_stream%ncid, dimids, varids, local_ierr)
      if (.not. diag_io_ok(local_ierr, ierr)) return
      do i = 1, diag%nvars
         diag%vars(i)%nc_varid = varids(diag%vars(i)%nc_varid)
         diag%vars(i)%nc_time_varid = varids(diag%vars(i)%nc_time_varid)
      end do

      ! Single-precision staging buffer. One shared scratch covering the largest registered
      ! `output_buffer`: every var shares (n1, n2), so only the vertical extent varies and
      ! `n3_max` bounds them all. Hence `open_stream` must run after every `register`.
      if (diag%nc_stream%xtype == NC_R4 .and. diag%nvars > 0) then
         n3_max = 1
         do i = 1, diag%nvars
            n3_max = max(n3_max, size(diag%vars(i)%output_buffer, 3))
         end do
         if (allocated(diag%nc_stream%stage)) deallocate (diag%nc_stream%stage)
         allocate (diag%nc_stream%stage(n1, n2, n3_max))
      end if

      diag%nc_stream%is_open = .true.
      diag%emit_post_fire => nc_emit_post_fire
   end subroutine open_stream

   subroutine open_run_stream(diag, filename, decomp, nghost, deflate_level, output_precision)
      !! Have the I/O server create one file for the whole run, over the physical cells of the whole
      !! domain, and bind the emit hook that sends it each slice. Call AFTER all `register` calls, on
      !! every compute rank. A file the server cannot create aborts the job.
      class(ocean_diag_t), intent(inout) :: diag
      character(len=*), intent(in) :: filename
      type(decomp_t), intent(in) :: decomp
      integer, intent(in) :: nghost
         !! Ghost cells on each side of the local buffers; the file has none.
      integer, intent(in) :: deflate_level
         !! 0 for no compression.
      character(len=*), intent(in) :: output_precision
         !! As in `open_stream`.
      type(io_schema_t) :: schema
      integer :: x_axis, y_axis

      if (diag%nc_stream%is_open) return
      call describe_file(diag, filename, output_precision, schema)
      call schema%add_axis("x", decomp%nx_global, x_axis, split=IO_AXIS_X)
      call schema%add_axis("y", decomp%ny_global, y_axis, split=IO_AXIS_Y)
      call describe_vars(diag, schema, x_axis, y_axis, deflate_level)
      call io_client_open(diag%nc_stream%server, schema, decomp, IO_LANE_DIAG)
      diag%nc_stream%nghost = nghost
      diag%nc_stream%is_open = .true.
      diag%emit_post_fire => server_emit_post_fire
   end subroutine open_run_stream

   subroutine describe_file(diag, filename, output_precision, schema)
      !! Name and global attributes; resolves the element type of the stream.
      class(ocean_diag_t), intent(inout) :: diag
      character(len=*), intent(in) :: filename
      character(len=*), intent(in), optional :: output_precision
      type(io_schema_t), intent(out) :: schema

      diag%nc_stream%filename = filename
      diag%nc_stream%xtype = NC_WP
      if (present(output_precision)) diag%nc_stream%xtype = diag_xtype_from_name(output_precision)
      schema%filename = filename
      call schema%att_text(0, "Conventions", "CF-1.8")
      call schema%att_text(0, "title", "Roundabout ocean-path diagnostics")
      ! The date of time 0. The `units` of the time variables stay "seconds since simulation start".
      if (diag%has_start_date) then
         call schema%att_text(0, "start_date", date_to_string(diag%start_date))
         call schema%att_text(0, "calendar", "proleptic_gregorian")
      end if
   end subroutine describe_file

   subroutine describe_vars(diag, schema, x_axis, y_axis, deflate_level)
      !! Add every registered variable and its time coordinate, and leave their schema indices in
      !! `nc_varid` / `nc_time_varid`.
      class(ocean_diag_t), intent(inout) :: diag
      type(io_schema_t), intent(inout) :: schema
      integer, intent(in) :: x_axis, y_axis
      integer, intent(in), optional :: deflate_level
      integer :: i, n3, dl, t_axis, z_axis

      dl = 0
      if (present(deflate_level)) dl = max(0, min(9, deflate_level))
      do i = 1, diag%nvars
         associate (v => diag%vars(i))
            n3 = size(v%output_buffer, 3)

            ! Per-var time dim + coord var (unlimited).
            call schema%add_axis("time_"//trim(v%name), 0, t_axis)
            call schema%add_var("time_"//trim(v%name), NC_WP, [t_axis], v%nc_time_varid)
            call schema%att_text(v%nc_time_varid, "units", "seconds since simulation start")
            call schema%att_text(v%nc_time_varid, "long_name", "time")

            ! Data var: (time) for a global scalar, always double; (x, y, time) for 2D;
            ! (x, y, z_<name>, time) for 3D.
            if (v%output_vgrid == DIAG_VGRID_GLOBAL) then
               call schema%add_var(trim(v%name), NC_WP, [t_axis], v%nc_varid)
            else if (n3 == 1) then
               call schema%add_var(trim(v%name), diag%nc_stream%xtype, [x_axis, y_axis, t_axis], &
                                   v%nc_varid, deflate=dl)
            else
               call schema%add_axis("z_"//trim(v%name), n3, z_axis)
               call schema%add_var(trim(v%name), diag%nc_stream%xtype, [x_axis, y_axis, z_axis, t_axis], &
                                   v%nc_varid, deflate=dl)
            end if

            if (len_trim(v%units) > 0) call schema%att_text(v%nc_varid, "units", trim(v%units))
            if (len_trim(v%long_name) > 0) call schema%att_text(v%nc_varid, "long_name", trim(v%long_name))
            if (len_trim(v%standard_name) > 0) then
               call schema%att_text(v%nc_varid, "standard_name", trim(v%standard_name))
            end if
            if (cadence_is_monthly(v%dt_out)) call schema%att_text(v%nc_varid, "output_cadence", "calendar month")
            if (v%has_missing) then
               ! Vanished (no-water) target cells carry the sentinel; advertise it both ways so
               ! CF-aware (_FillValue) and legacy (missing_value) tools mask below-bottom / dry
               ! cells. `att_real` writes it in the element type of the variable, so it is the same
               ! value the data conversion produces for a sentinel cell.
               call schema%att_real(v%nc_varid, "_FillValue", DIAG_MISSING_VALUE)
               call schema%att_real(v%nc_varid, "missing_value", DIAG_MISSING_VALUE)
            end if
            v%nc_time_index = 0
         end associate
      end do
   end subroutine describe_vars

   function diag_io_ok(local_ierr, ierr) result(ok)
       !! Translate the status of `nc_create_from_schema` (0 = ok) into the caller's `ierr` contract:
       !! `.true.` on success; on failure, `.false.` with `ierr = OCEAN_STATUS_ERR_IO` when `ierr` is
       !! present, or `error stop` when it is omitted. The NetCDF reason is logged already.
      integer, intent(in) :: local_ierr
      integer, intent(out), optional :: ierr
      logical :: ok

      ok = (local_ierr == 0)
      if (ok) return

      if (present(ierr)) then
         ierr = OCEAN_STATUS_ERR_IO
         return
      end if

      error stop "NetCDF operation failed"
   end function diag_io_ok

   subroutine close_stream(diag)
      !! Flush + close the NetCDF file.  Idempotent.
      class(ocean_diag_t), intent(inout) :: diag
      if (.not. diag%nc_stream%is_open) return
      if (diag%nc_stream%server%is_open) then
         call io_client_close(diag%nc_stream%server)
      else
         call nc_close(diag%nc_stream%ncid)
      end if
      diag%nc_stream%is_open = .false.
      diag%nc_stream%ncid = -1
      if (allocated(diag%nc_stream%stage)) deallocate (diag%nc_stream%stage)
      nullify (diag%emit_post_fire)
   end subroutine close_stream

   subroutine nc_emit_post_fire(diag, ivar, t)
      !! Post-fire emit hook.  Appends one slice + time value for the
      !! var that just fired.  Bound to `diag%emit_post_fire` by
      !! `open_stream`.
      class(*), intent(inout) :: diag
      integer, intent(in) :: ivar
      real(wp), intent(in) :: t
      integer :: n1, n2, n3, ti

      select type (d => diag)
      class is (ocean_diag_t)
         if (.not. d%nc_stream%is_open) return
         if (ivar < 1 .or. ivar > d%nvars) return
         associate (v => d%vars(ivar))
            if (v%nc_varid < 0) return
            v%nc_time_index = v%nc_time_index + 1
            ti = v%nc_time_index

            call nc_check(nf90_put_var(d%nc_stream%ncid, v%nc_time_varid, &
                                       [t], start=[ti], count=[1]), &
                          "writing diag time coord for "//trim(v%name))

            n3 = size(v%output_buffer, 3)
            if (v%output_vgrid == DIAG_VGRID_GLOBAL) then
               call nc_check(nf90_put_var(d%nc_stream%ncid, v%nc_varid, v%output_buffer(:, 1, 1), &
                                          start=[ti], count=[1]), "writing "//trim(v%name))
            else if (d%nc_stream%xtype == NC_R4 .and. allocated(d%nc_stream%stage)) then
               ! Convert fp64 -> fp32 in the shared host staging buffer, then hand real32 data to
               ! a real32 variable. Handing the fp64 buffer straight to an NF90_FLOAT variable
               ! would work (netcdf converts internally) but doubles the bytes crossing into the
               ! library, which the knob exists to avoid.
               n1 = size(v%output_buffer, 1)
               n2 = size(v%output_buffer, 2)
               d%nc_stream%stage(1:n1, 1:n2, 1:n3) = &
                  real(v%output_buffer(1:n1, 1:n2, 1:n3), real32)
               if (n3 == 1) then
                  call nc_put_var_3d_slice_r4(d%nc_stream%ncid, v%nc_varid, &
                                              d%nc_stream%stage(1:n1, 1:n2, 1), ti)
               else
                  call nc_put_var_4d_slice_r4(d%nc_stream%ncid, v%nc_varid, &
                                              d%nc_stream%stage(1:n1, 1:n2, 1:n3), ti)
               end if
            else if (n3 == 1) then
               call nc_put_var_3d_slice(d%nc_stream%ncid, v%nc_varid, &
                                        v%output_buffer(:, :, 1), ti)
            else
               call nc_put_var_4d_slice(d%nc_stream%ncid, v%nc_varid, &
                                        v%output_buffer, ti)
            end if

            ! Flush the HDF5 metadata cache so frames survive an abort
            ! (e.g. the h-guard ERROR STOP): without this, a killed run
            ! leaves every record dim at 0 and the written data orphaned.
            call nc_check(nf90_sync(d%nc_stream%ncid), &
                          "syncing diag stream after "//trim(v%name))
         end associate
      end select
   end subroutine nc_emit_post_fire

   subroutine server_emit_post_fire(diag, ivar, t)
      !! `nc_emit_post_fire` for a file the I/O server writes: send one slice + time value. Bound to
      !! `diag%emit_post_fire` by `open_run_stream`. The server syncs the file.
      class(*), intent(inout) :: diag
      integer, intent(in) :: ivar
      real(wp), intent(in) :: t

      select type (d => diag)
      class is (ocean_diag_t)
         if (.not. d%nc_stream%is_open) return
         if (ivar < 1 .or. ivar > d%nvars) return
         associate (v => d%vars(ivar))
            if (v%nc_varid < 0) return
            v%nc_time_index = v%nc_time_index + 1
            call io_client_put_values(d%nc_stream%server, v%nc_time_varid, v%nc_time_index, [real(t, real64)])
            if (v%output_vgrid == DIAG_VGRID_GLOBAL) then
               call io_client_put_values(d%nc_stream%server, v%nc_varid, v%nc_time_index, &
                                         real(v%output_buffer(:, 1, 1), real64))
            else
               call io_client_put(d%nc_stream%server, v%nc_varid, v%nc_time_index, v%output_buffer, &
                                  shift=d%nc_stream%nghost)
            end if
         end associate
      end select
   end subroutine server_emit_post_fire

end module rdb_ocean_diag_netcdf
