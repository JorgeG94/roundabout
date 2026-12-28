!! Serial NetCDF emit hook for the ocean diagnostics registry.
module rdb_ocean_diag_netcdf
    !! Writes the diag manager's per-fire output to a per-rank NetCDF file. Serial only (one file
    !! per process). Each diag var carries its own `time_<name>` unlimited dim + coord var, so vars
    !! firing at different cadences stay independent. CF-1.8 attributes.
   !!
   !! Usage:
   !!     call open_stream(state%diag, "rdb_diag.nc")
   !!     ! ... step the diag manager as usual ...
   !!     call close_stream(state%diag)
   !!
    !! After `open_stream`, the diag manager emits a slice on every cadence-fire via the
    !! `emit_post_fire` pointer bound here.
   use, intrinsic :: iso_fortran_env, only: int32, real32
   use netcdf, only: nf90_put_var, nf90_double, nf90_unlimited, nf90_global, nf90_sync, &
                     nf90_open, nf90_close, nf90_nowrite, nf90_noerr, nf90_inquire, &
                     nf90_inquire_dimension, nf90_max_name
   use pic_logger, only: logger => global_logger
   use pic_types, only: dp
   use rdb_calendar, only: date_to_string
   use rdb_constants, only: wp
   use rdb_io_netcdf, only: nc_check, nc_create_file, nc_close, &
                            nc_def_dim, nc_def_var_3d, nc_def_var_4d, &
                            nc_enddef, nc_put_att, nc_put_att_real, &
                            nc_put_att_real_r4, &
                            nc_put_att_global, nc_put_att_global_int, &
                            nc_put_var_3d_slice, nc_put_var_4d_slice, &
                            nc_put_var_3d_slice_r4, nc_put_var_4d_slice_r4, &
                            rdb_def_var_1d, NC_WP, NC_R4
   use rdb_ocean_diag, only: ocean_diag_t, diag_var_t, DIAG_MISSING_VALUE, DIAG_VGRID_GLOBAL, cadence_is_monthly
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_IO
   implicit none
   private

   public :: open_stream, close_stream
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
      integer :: i, n1, n2, n3, dl, n3_max
      integer :: local_ierr

      character(len=80) :: time_dim_name, z_dim_name

      if (present(ierr)) ierr = OCEAN_STATUS_OK

      dl = 0
      if (present(deflate_level)) dl = max(0, min(9, deflate_level))

      if (diag%nc_stream%is_open) return
      diag%nc_stream%filename = filename

      diag%nc_stream%xtype = NC_WP
      if (present(output_precision)) then
         diag%nc_stream%xtype = diag_xtype_from_name(output_precision)
      end if

      call nc_create_file(filename, diag%nc_stream%ncid, ierr=local_ierr)
      if (.not. diag_io_ok(local_ierr, ierr)) return
      call nc_put_att_global(diag%nc_stream%ncid, "Conventions", "CF-1.8", ierr=local_ierr)
      if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      call nc_put_att_global(diag%nc_stream%ncid, "title", &
                             "Roundabout ocean-path diagnostics", ierr=local_ierr)
      if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      ! The date of time 0. The `units` of the time variables stay "seconds since simulation start".
      if (diag%has_start_date) then
         call nc_put_att_global(diag%nc_stream%ncid, "start_date", date_to_string(diag%start_date), ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
         call nc_put_att_global(diag%nc_stream%ncid, "calendar", "proleptic_gregorian", ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if

      ! Decomposition window attrs, written only in multi-rank runs. The merge tool uses these to
      ! place each rank's physical-cell slice into the global array, trimming the `nghost` halo on
      ! each side before stitching.
      if (present(px)) then
         call nc_put_att_global_int(diag%nc_stream%ncid, "px", px, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if
      if (present(py)) then
         call nc_put_att_global_int(diag%nc_stream%ncid, "py", py, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if
      if (present(i_start)) then
         call nc_put_att_global_int(diag%nc_stream%ncid, "i_start", i_start, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if
      if (present(j_start)) then
         call nc_put_att_global_int(diag%nc_stream%ncid, "j_start", j_start, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if
      if (present(nx_global)) then
         call nc_put_att_global_int(diag%nc_stream%ncid, "nx_global", nx_global, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if
      if (present(ny_global)) then
         call nc_put_att_global_int(diag%nc_stream%ncid, "ny_global", ny_global, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if
      if (present(nx_local)) then
         call nc_put_att_global_int(diag%nc_stream%ncid, "nx_local", nx_local, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if
      if (present(ny_local)) then
         call nc_put_att_global_int(diag%nc_stream%ncid, "ny_local", ny_local, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if
      if (present(nghost)) then
         call nc_put_att_global_int(diag%nc_stream%ncid, "nghost", nghost, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if

      ! Spatial dims from var 1 (all vars share the same horizontal extent; a global scalar has it
      ! in the plane it reduces).
      if (diag%nvars > 0) then
         if (diag%vars(1)%output_vgrid == DIAG_VGRID_GLOBAL) then
            n1 = size(diag%vars(1)%layer_buffer, 1)
            n2 = size(diag%vars(1)%layer_buffer, 2)
         else
            n1 = size(diag%vars(1)%output_buffer, 1)
            n2 = size(diag%vars(1)%output_buffer, 2)
         end if
         call nc_def_dim(diag%nc_stream%ncid, "x", n1, diag%nc_stream%x_dimid, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
         call nc_def_dim(diag%nc_stream%ncid, "y", n2, diag%nc_stream%y_dimid, ierr=local_ierr)
         if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
      end if

      do i = 1, diag%nvars
         associate (v => diag%vars(i))
            n3 = size(v%output_buffer, 3)

            ! Per-var time dim + coord var (unlimited).
            write (time_dim_name, "(A,A)") "time_", trim(v%name)
            call nc_def_dim(diag%nc_stream%ncid, trim(time_dim_name), &
                            nf90_unlimited, v%nc_time_dimid, ierr=local_ierr)
            if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            call rdb_def_var_1d(diag%nc_stream%ncid, trim(time_dim_name), &
                                v%nc_time_dimid, v%nc_time_varid, xtype=nf90_double, ierr=local_ierr)
            if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            call nc_put_att(diag%nc_stream%ncid, v%nc_time_varid, &
                            "units", "seconds since simulation start", ierr=local_ierr)
            if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            call nc_put_att(diag%nc_stream%ncid, v%nc_time_varid, &
                            "long_name", "time", ierr=local_ierr)
            if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return

            ! Data var: (time) for a global scalar, always double; (x, y, time) for 2D;
            ! (x, y, z_<name>, time) for 3D.
            if (v%output_vgrid == DIAG_VGRID_GLOBAL) then
               call rdb_def_var_1d(diag%nc_stream%ncid, trim(v%name), v%nc_time_dimid, v%nc_varid, ierr=local_ierr)
               if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            else if (n3 == 1) then
               call nc_def_var_3d(diag%nc_stream%ncid, trim(v%name), &
                                  [diag%nc_stream%x_dimid, diag%nc_stream%y_dimid, &
                                   v%nc_time_dimid], v%nc_varid, &
                                  deflate_level=dl, xtype=diag%nc_stream%xtype, ierr=local_ierr)
               if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            else
               write (z_dim_name, "(A,A)") "z_", trim(v%name)
               call nc_def_dim(diag%nc_stream%ncid, trim(z_dim_name), &
                               n3, v%nc_z_dimid, ierr=local_ierr)
               if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
               call nc_def_var_4d(diag%nc_stream%ncid, trim(v%name), &
                                  [diag%nc_stream%x_dimid, diag%nc_stream%y_dimid, &
                                   v%nc_z_dimid, v%nc_time_dimid], v%nc_varid, &
                                  deflate_level=dl, xtype=diag%nc_stream%xtype, ierr=local_ierr)
               if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            end if

            if (len_trim(v%units) > 0) then
               call nc_put_att(diag%nc_stream%ncid, v%nc_varid, "units", trim(v%units), ierr=local_ierr)
               if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            end if
            if (len_trim(v%long_name) > 0) then
               call nc_put_att(diag%nc_stream%ncid, v%nc_varid, "long_name", trim(v%long_name), ierr=local_ierr)
               if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            end if
            if (len_trim(v%standard_name) > 0) then
               call nc_put_att(diag%nc_stream%ncid, v%nc_varid, &
                               "standard_name", trim(v%standard_name), ierr=local_ierr)
               if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            end if
            if (cadence_is_monthly(v%dt_out)) then
               call nc_put_att(diag%nc_stream%ncid, v%nc_varid, "output_cadence", "calendar month", ierr=local_ierr)
               if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
            end if
            if (v%has_missing) then
               ! Vanished (no-water) target cells carry the sentinel; advertise it both ways so
               ! CF-aware (_FillValue) and legacy (missing_value) tools mask below-bottom / dry
               ! cells.
               !
               ! NetCDF REJECTS a `_FillValue` whose type differs from the variable's, so the
               ! attribute follows `xtype`. The real32 branch writes `real(DIAG_MISSING_VALUE,
               ! real32)`, the same value the data conversion produces for a sentinel cell.
               if (diag%nc_stream%xtype == NC_R4) then
                  call nc_put_att_real_r4(diag%nc_stream%ncid, v%nc_varid, &
                                          "_FillValue", real(DIAG_MISSING_VALUE, real32), ierr=local_ierr)
                  if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
                  call nc_put_att_real_r4(diag%nc_stream%ncid, v%nc_varid, &
                                          "missing_value", real(DIAG_MISSING_VALUE, real32), ierr=local_ierr)
                  if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
               else
                  call nc_put_att_real(diag%nc_stream%ncid, v%nc_varid, &
                                       "_FillValue", DIAG_MISSING_VALUE, ierr=local_ierr)
                  if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
                  call nc_put_att_real(diag%nc_stream%ncid, v%nc_varid, &
                                       "missing_value", DIAG_MISSING_VALUE, ierr=local_ierr)
                  if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return
               end if
            end if

            v%nc_time_index = 0
         end associate
      end do

      call nc_enddef(diag%nc_stream%ncid, ierr=local_ierr)
      if (.not. diag_io_ok(local_ierr, ierr, diag%nc_stream%ncid)) return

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

   function diag_io_ok(local_ierr, ierr, ncid) result(ok)
       !! Translate a raw `nc_check`-style status (0 = ok) from one of the `nc_*` calls in
       !! `open_stream` into the caller's `ierr` contract: `.true.` on success; on failure,
       !! `.false.` with `ierr = OCEAN_STATUS_ERR_IO` when `ierr` is present (closing `ncid` first,
       !! when given, so a mid-create failure does not leak the file handle), or `error stop` with
       !! `nc_check`'s generic text when `ierr` is omitted. Mirrors `rdb_bathymetry`'s
       !! `bathy_io_ok`.
      integer, intent(in) :: local_ierr
      integer, intent(out), optional :: ierr
      integer, intent(in), optional :: ncid
      logical :: ok

      integer :: discard_ierr

      ok = (local_ierr == 0)
      if (ok) return

      if (present(ierr)) then
         if (present(ncid)) call nc_close(ncid, ierr=discard_ierr)
         ierr = OCEAN_STATUS_ERR_IO
         return
      end if

      error stop "NetCDF operation failed"
   end function diag_io_ok

   subroutine close_stream(diag)
      !! Flush + close the NetCDF file.  Idempotent.
      class(ocean_diag_t), intent(inout) :: diag
      if (.not. diag%nc_stream%is_open) return
      call nc_close(diag%nc_stream%ncid)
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
      real(dp), intent(in) :: t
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

end module rdb_ocean_diag_netcdf
