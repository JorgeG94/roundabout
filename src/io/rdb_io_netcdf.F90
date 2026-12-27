!! Thin wrapper around netcdf-fortran (nf90_*) with error checking
module rdb_io_netcdf
   !! NetCDF read/write primitives and an error-checking helper.
   use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char, c_ptr, c_loc
   use, intrinsic :: iso_fortran_env, only: real32
   use netcdf, only: nf90_noerr, nf90_strerror, nf90_create, nf90_open, &
                     nf90_close, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, &
                     nf90_put_var, nf90_get_var, nf90_inq_dimid, nf90_inquire_dimension, &
                     nf90_inq_varid, nf90_get_att, nf90_def_var_deflate, &
                     nf90_clobber, nf90_netcdf4, nf90_nowrite, nf90_write, &
                     nf90_unlimited, nf90_double, nf90_float, nf90_int, nf90_global, &
                     nf90_def_var_chunking, nf90_chunked
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use rdb_constants, only: wp
   use rdb_error_ring, only: fail
   use rdb_io_schema, only: io_schema_t, io_att_t, IO_AXIS_X, IO_AXIS_Y, IO_ITEM_AXIS, IO_ITEM_VAR, &
                            IO_ATT_TEXT, IO_ATT_INT, IO_MAX_VAR_DIMS
   implicit none
   private

   public :: nc_check
   public :: ensure_directory_exists
   public :: nc_create_file
   public :: nc_create_from_schema
   public :: nc_open_read
   public :: nc_open_write
   public :: nc_close
   public :: nc_def_dim
   public :: nc_def_var_2d
   public :: nc_def_var_3d
   public :: nc_put_att
   public :: nc_put_att_real
   public :: nc_put_att_int
   public :: nc_put_att_global
   public :: nc_put_att_global_int
   public :: nc_get_att_int
   public :: nc_enddef
   public :: nc_put_var_2d
   public :: nc_put_var_3d_slice
   public :: nc_get_var_2d
   public :: nc_get_var_3d
   public :: nc_get_var_1d
   public :: nc_get_dim_len
   public :: nc_get_varid
   public :: rdb_def_var_1d
   public :: rdb_put_var_1d
   public :: rdb_put_var_2d_slice
   public :: nc_def_var_4d
   public :: nc_put_var_4d_slice
   public :: nc_get_var_slab_3d
   public :: nc_get_var_slab_2d
   public :: nc_get_att_text
   public :: nc_put_att_real_r4
   public :: nc_put_var_3d_slice_r4
   public :: nc_put_var_4d_slice_r4
   public :: NC_WP
   public :: NC_R4
   public :: output_rank_filename
   public :: output_filename
   public :: rename_file

#ifdef RDB_DOUBLE_PRECISION
   integer, parameter :: NC_WP = nf90_double
      !! NetCDF type matching working precision
#else
   integer, parameter :: NC_WP = nf90_float
      !! NetCDF type matching working precision
#endif

   integer, parameter :: NC_R4 = nf90_float
      !! Explicit 32-bit NetCDF element type, used ONLY by the ocean diagnostic stream when
      !! `[ocean.diag] output_precision="single"`.  Restarts, gauges and console/conservation
      !! totals stay on `NC_WP` (a lossy restart must not be requestable).  There is no `NC_R8`
      !! alias: `NC_WP` is the 64-bit spelling and tracks the build's working precision.

   integer, parameter :: CHUNK_MAX_CELLS = 1048576
      !! Largest horizontal chunk of a map over the whole domain (cells).  A chunk holds one level, so
      !! the level slabs of the I/O server are whole chunks.

contains

   subroutine nc_check(status, context, ierr)
      !! Check NetCDF return status and log error if it failed
      integer, intent(in) :: status
         !! Return code from nf90_* call
      character(len=*), intent(in) :: context
         !! Description of what was being attempted
      integer, intent(out), optional :: ierr
         !! Non-zero (the raw `nf90_*` status) on failure; absent => `error stop`.  The reason
         !! is always logged via `global_logger%error` first.

      if (status /= nf90_noerr) then
         call fail("NetCDF error in "//trim(context)//": "// &
                   trim(nf90_strerror(status)), ierr, status)
         return
      end if

      if (present(ierr)) ierr = nf90_noerr

   end subroutine nc_check

   subroutine nc_create_file(filename, ncid, ierr)
      !! Create a new NetCDF-4 file (overwrites if exists)
      character(len=*), intent(in) :: filename
      integer, intent(out) :: ncid
      integer, intent(out), optional :: ierr
         !! Non-zero on failure (e.g. a missing output directory); absent => `error stop`.

      call nc_check(nf90_create(trim(filename), &
                                ior(nf90_clobber, nf90_netcdf4), ncid), &
                    "creating "//trim(filename), ierr)

   end subroutine nc_create_file

   subroutine nc_create_from_schema(schema, ncid, dimids, varids, ierr)
      !! Create the file and define everything in `schema`, leaving it in data mode.
      type(io_schema_t), intent(in) :: schema
      integer, intent(out) :: ncid
      integer, allocatable, intent(out) :: dimids(:)
         !! NetCDF id of each `schema%axes`.
      integer, allocatable, intent(out) :: varids(:)
         !! NetCDF id of each `schema%vars`.
      integer, intent(out) :: ierr
         !! 0, or the NetCDF status of the first failure (logged; the partial file is closed).
      integer :: i, k, discard

      allocate (dimids(schema%n_axes), varids(schema%n_vars))
      dimids = -1
      varids = -1
      call nc_create_file(schema%filename, ncid, ierr=ierr)
      if (ierr /= 0) return
      do i = 1, schema%n_items
         k = schema%items(2, i)
         select case (schema%items(1, i))
         case (IO_ITEM_AXIS)
            call nc_check(nf90_def_dim(ncid, trim(schema%axes(k)%name), &
                                       merge(nf90_unlimited, schema%axes(k)%n, schema%axes(k)%n == 0), &
                                       dimids(k)), "defining dimension "//trim(schema%axes(k)%name), ierr)
         case (IO_ITEM_VAR)
            call define_var(schema, k, ncid, dimids, varids(k), ierr)
         case default
            call define_att(schema, schema%atts(k), ncid, varids, ierr)
         end select
         if (ierr /= 0) exit
      end do
      if (ierr == 0) call nc_check(nf90_enddef(ncid), "ending define mode", ierr)
      if (ierr /= 0) then
         call nc_close(ncid, ierr=discard)
         ncid = -1
      end if
   end subroutine nc_create_from_schema

   subroutine define_var(schema, k, ncid, dimids, varid, ierr)
      !! Define variable `k`, its chunks and its compression.
      type(io_schema_t), intent(in) :: schema
      integer, intent(in) :: k, ncid
      integer, intent(in) :: dimids(:)
      integer, intent(out) :: varid
      integer, intent(out) :: ierr
      integer :: d, nd
      integer :: chunks(IO_MAX_VAR_DIMS)

      associate (v => schema%vars(k))
         nd = v%ndims
         if (nd == 0) then
            call nc_check(nf90_def_var(ncid, trim(v%name), v%xtype, varid), "defining variable "//trim(v%name), ierr)
         else
            call nc_check(nf90_def_var(ncid, trim(v%name), v%xtype, [(dimids(v%axes(d)), d=1, nd)], varid), &
                          "defining variable "//trim(v%name), ierr)
         end if
         if (ierr /= 0) return
         if (chunk_by_level(schema, k)) then
            chunks = 1
            chunks(1) = schema%axes(v%axes(1))%n
            chunks(2) = schema%axes(v%axes(2))%n
            do while (chunks(1) > CHUNK_MAX_CELLS/chunks(2))
               if (chunks(1) >= chunks(2)) then
                  chunks(1) = (chunks(1) + 1)/2
               else
                  chunks(2) = (chunks(2) + 1)/2
               end if
            end do
            call nc_check(nf90_def_var_chunking(ncid, varid, nf90_chunked, chunks(1:nd)), &
                          "setting the chunks of "//trim(v%name), ierr)
            if (ierr /= 0) return
         end if
         if (v%deflate > 0) then
            call nc_check(nf90_def_var_deflate(ncid, varid, shuffle=1, deflate=1, deflate_level=v%deflate), &
                          "enabling compression for "//trim(v%name), ierr)
         end if
      end associate
   end subroutine define_var

   pure function chunk_by_level(schema, k) result(yes)
      !! Whether variable `k` is a map over the whole domain written record by record.  The NetCDF
      !! defaults would cut such a variable in the vertical, across the slabs the I/O server writes.
      type(io_schema_t), intent(in) :: schema
      integer, intent(in) :: k
      logical :: yes

      associate (v => schema%vars(k))
         yes = .false.
         if (v%ndims < 3) return
         yes = schema%axes(v%axes(1))%split == IO_AXIS_X .and. schema%axes(v%axes(2))%split == IO_AXIS_Y .and. &
               schema%axes(v%axes(v%ndims))%n == 0
      end associate
   end function chunk_by_level

   subroutine define_att(schema, att, ncid, varids, ierr)
      type(io_schema_t), intent(in) :: schema
      type(io_att_t), intent(in) :: att
      integer, intent(in) :: ncid
      integer, intent(in) :: varids(:)
      integer, intent(out) :: ierr
      integer :: varid, status

      varid = nf90_global
      if (att%ivar > 0) varid = varids(att%ivar)
      select case (att%kind)
      case (IO_ATT_TEXT)
         status = nf90_put_att(ncid, varid, trim(att%name), trim(att%text))
      case (IO_ATT_INT)
         status = nf90_put_att(ncid, varid, trim(att%name), att%ival)
      case default
         if (schema%vars(att%ivar)%xtype == NC_R4) then
            status = nf90_put_att(ncid, varid, trim(att%name), real(att%rval, real32))
         else
            status = nf90_put_att(ncid, varid, trim(att%name), att%rval)
         end if
      end select
      call nc_check(status, "writing attribute "//trim(att%name), ierr)
   end subroutine define_att

   subroutine nc_open_read(filename, ncid, ierr)
      !! Open an existing NetCDF file for reading
      character(len=*), intent(in) :: filename
      integer, intent(out) :: ncid
      integer, intent(out), optional :: ierr
         !! Non-zero on a missing/unreadable file; absent => `error stop`.

      call nc_check(nf90_open(trim(filename), nf90_nowrite, ncid), &
                    "opening "//trim(filename), ierr)

   end subroutine nc_open_read

   subroutine nc_open_write(filename, ncid, ierr)
      !! Open an existing NetCDF file for writing
      character(len=*), intent(in) :: filename
      integer, intent(out) :: ncid
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_open(trim(filename), nf90_write, ncid), &
                    "opening for write "//trim(filename), ierr)

   end subroutine nc_open_write

   subroutine nc_close(ncid, ierr)
      !! Close a NetCDF file
      integer, intent(in) :: ncid
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_close(ncid), "closing file", ierr)

   end subroutine nc_close

   subroutine nc_def_dim(ncid, name, length, dimid, ierr)
      !! Define a dimension (use nf90_unlimited for unlimited)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(in) :: length
      integer, intent(out) :: dimid
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_def_dim(ncid, name, length, dimid), &
                    "defining dimension "//trim(name), ierr)

   end subroutine nc_def_dim

   subroutine rdb_def_var_1d(ncid, name, dimid, varid, deflate_level, ierr)
      !! Define a 1D variable with working precision type
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(in) :: dimid
      integer, intent(out) :: varid
      integer, intent(in), optional :: deflate_level
         !! Compression level (0=none, 1-9=deflate). Enables shuffle when > 0.
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_def_var(ncid, name, NC_WP, [dimid], varid), &
                    "defining variable "//trim(name), ierr)
      if (present(ierr)) then
         if (ierr /= nf90_noerr) return
      end if

      if (present(deflate_level)) then
         if (deflate_level > 0) then
            call nc_check(nf90_def_var_deflate(ncid, varid, &
                                               shuffle=1, deflate=1, deflate_level=deflate_level), &
                          "enabling compression for "//trim(name), ierr)
         end if
      end if

   end subroutine rdb_def_var_1d

   subroutine rdb_put_var_1d(ncid, varid, data, ierr)
      !! Write a full 1D array
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(wp), intent(in) :: data(:)
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_var(ncid, varid, data), "writing 1D variable", ierr)

   end subroutine rdb_put_var_1d

   subroutine rdb_put_var_2d_slice(ncid, varid, data, time_index, ierr)
      !! Write a 1D slice into a 2D variable at a given time index
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(wp), intent(in) :: data(:)
      integer, intent(in) :: time_index
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_var(ncid, varid, data, &
                                 start=[1, time_index], &
                                 count=[size(data), 1]), &
                    "writing 2D slice", ierr)

   end subroutine rdb_put_var_2d_slice

   subroutine nc_def_var_2d(ncid, name, dimids, varid, deflate_level, ierr)
      !! Define a 2D variable with working precision type
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(in) :: dimids(2)
      integer, intent(out) :: varid
      integer, intent(in), optional :: deflate_level
         !! Compression level (0=none, 1-9=deflate). Enables shuffle when > 0.
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_def_var(ncid, name, NC_WP, dimids, varid), &
                    "defining variable "//trim(name), ierr)
      if (present(ierr)) then
         if (ierr /= nf90_noerr) return
      end if

      if (present(deflate_level)) then
         if (deflate_level > 0) then
            call nc_check(nf90_def_var_deflate(ncid, varid, &
                                               shuffle=1, deflate=1, deflate_level=deflate_level), &
                          "enabling compression for "//trim(name), ierr)
         end if
      end if

   end subroutine nc_def_var_2d

   subroutine nc_def_var_3d(ncid, name, dimids, varid, deflate_level, xtype, ierr)
      !! Define a 3D variable (x, y, time) with working precision type
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(in) :: dimids(3)
      integer, intent(out) :: varid
      integer, intent(in), optional :: deflate_level
         !! Compression level (0=none, 1-9=deflate). Enables shuffle when > 0.
      integer, intent(in), optional :: xtype
         !! NetCDF element type.  Absent => `NC_WP`.  The ocean diagnostic stream passes `NC_R4`
         !! for single-precision output; the caller then hands `nf90_put_var` real32 data (see
         !! `nc_put_var_3d_slice_r4`).
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.
      integer :: xt

      xt = NC_WP
      if (present(xtype)) xt = xtype

      call nc_check(nf90_def_var(ncid, name, xt, dimids, varid), &
                    "defining variable "//trim(name), ierr)
      if (present(ierr)) then
         if (ierr /= nf90_noerr) return
      end if

      if (present(deflate_level)) then
         if (deflate_level > 0) then
            call nc_check(nf90_def_var_deflate(ncid, varid, &
                                               shuffle=1, deflate=1, deflate_level=deflate_level), &
                          "enabling compression for "//trim(name), ierr)
         end if
      end if

   end subroutine nc_def_var_3d

   subroutine nc_put_att(ncid, varid, name, value, ierr)
      !! Write a character attribute to a variable
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      character(len=*), intent(in) :: name
      character(len=*), intent(in) :: value
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_att(ncid, varid, name, value), &
                    "writing attribute "//trim(name), ierr)

   end subroutine nc_put_att

   subroutine nc_put_att_real(ncid, varid, name, value, ierr)
      !! Write a real-valued attribute to a variable
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      character(len=*), intent(in) :: name
      real(wp), intent(in) :: value
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_att(ncid, varid, name, value), &
                    "writing attribute "//trim(name), ierr)

   end subroutine nc_put_att_real

   subroutine nc_put_att_real_r4(ncid, varid, name, value, ierr)
      !! Write a 32-bit real attribute to a variable.  NetCDF rejects a `_FillValue` whose type
      !! differs from the variable's, so an `NC_R4` variable needs its `_FillValue` /
      !! `missing_value` written through here, not `nc_put_att_real` (real64).
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      character(len=*), intent(in) :: name
      real(real32), intent(in) :: value
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_att(ncid, varid, name, value), &
                    "writing real32 attribute "//trim(name), ierr)

   end subroutine nc_put_att_real_r4

   subroutine nc_put_att_global(ncid, name, value, ierr)
      !! Write a global character attribute
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      character(len=*), intent(in) :: value
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_att(ncid, nf90_global, name, value), &
                    "writing global attribute "//trim(name), ierr)

   end subroutine nc_put_att_global

   subroutine nc_put_att_int(ncid, varid, name, value, ierr)
      !! Write an integer attribute to a variable
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      character(len=*), intent(in) :: name
      integer, intent(in) :: value
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_att(ncid, varid, name, value), &
                    "writing attribute "//trim(name), ierr)

   end subroutine nc_put_att_int

   subroutine nc_put_att_global_int(ncid, name, value, ierr)
      !! Write a global integer attribute
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(in) :: value
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_att(ncid, nf90_global, name, value), &
                    "writing global attribute "//trim(name), ierr)

   end subroutine nc_put_att_global_int

   subroutine nc_get_att_int(ncid, name, value, ierr)
      !! Read a global integer attribute
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(out) :: value
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_get_att(ncid, nf90_global, name, value), &
                    "reading global attribute "//trim(name), ierr)

   end subroutine nc_get_att_int

   subroutine nc_enddef(ncid, ierr)
      !! End define mode, switch to data mode
      integer, intent(in) :: ncid
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_enddef(ncid), "ending define mode", ierr)

   end subroutine nc_enddef

   subroutine nc_put_var_2d(ncid, varid, data, ierr)
      !! Write a full 2D array
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(wp), intent(in) :: data(:, :)
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_var(ncid, varid, data), "writing 2D variable", ierr)

   end subroutine nc_put_var_2d

   subroutine nc_put_var_3d_slice(ncid, varid, data, time_index, ierr)
      !! Write a 2D slice into a 3D variable at a given time index
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(wp), intent(in) :: data(:, :)
      integer, intent(in) :: time_index
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_var(ncid, varid, data, &
                                 start=[1, 1, time_index], &
                                 count=[size(data, 1), size(data, 2), 1]), &
                    "writing 3D slice", ierr)

   end subroutine nc_put_var_3d_slice

   subroutine nc_put_var_3d_slice_r4(ncid, varid, data, time_index, ierr)
      !! Write a 32-bit 2D slice into a 3D variable at a given time index.
      !! The real32 twin of `nc_put_var_3d_slice`: real64 data to an `NF90_FLOAT` variable is
      !! legal but doubles the host->library traffic, so the diag writer stages the conversion
      !! itself and calls this.
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(real32), intent(in) :: data(:, :)
      integer, intent(in) :: time_index
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_var(ncid, varid, data, &
                                 start=[1, 1, time_index], &
                                 count=[size(data, 1), size(data, 2), 1]), &
                    "writing 3D slice (real32)", ierr)

   end subroutine nc_put_var_3d_slice_r4

   subroutine nc_put_var_4d_slice_r4(ncid, varid, data, time_index, ierr)
      !! Write a 32-bit 3D slice into a 4D variable at a given time index.
      !! The real32 twin of `nc_put_var_4d_slice`.
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(real32), intent(in) :: data(:, :, :)
      integer, intent(in) :: time_index
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_var(ncid, varid, data, &
                                 start=[1, 1, 1, time_index], &
                                 count=[size(data, 1), size(data, 2), size(data, 3), 1]), &
                    "writing 4D slice (real32)", ierr)

   end subroutine nc_put_var_4d_slice_r4

   subroutine nc_get_var_2d(ncid, varid, data, ierr)
      !! Read a full 2D array
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(wp), intent(inout) :: data(:, :)
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_get_var(ncid, varid, data), "reading 2D variable", ierr)

   end subroutine nc_get_var_2d

   subroutine nc_get_var_3d(ncid, varid, data, ierr)
      !! Read a full 3D array.  The target's shape must match the file variable's Fortran
      !! storage order (the caller handles any C/Fortran dimension reversal, as `rdb_bathymetry`
      !! does for 2D).
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(wp), intent(inout) :: data(:, :, :)
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_get_var(ncid, varid, data), "reading 3D variable", ierr)

   end subroutine nc_get_var_3d

   subroutine nc_get_var_1d(ncid, varid, data, ierr)
      !! Read a full 1D array (the read sibling of `rdb_put_var_1d`).
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(wp), intent(inout) :: data(:)
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_get_var(ncid, varid, data), "reading 1D variable", ierr)

   end subroutine nc_get_var_1d

   subroutine nc_get_dim_len(ncid, name, length, ierr)
      !! Get the length of a named dimension
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(out) :: length
      integer, intent(out), optional :: ierr
         !! Non-zero on a missing dimension; absent => `error stop`.

      integer :: dimid

      call nc_check(nf90_inq_dimid(ncid, name, dimid), &
                    "finding dimension "//trim(name), ierr)
      if (present(ierr)) then
         if (ierr /= nf90_noerr) return
      end if
      call nc_check(nf90_inquire_dimension(ncid, dimid, len=length), &
                    "querying dimension "//trim(name), ierr)

   end subroutine nc_get_dim_len

   subroutine nc_def_var_4d(ncid, name, dimids, varid, deflate_level, xtype, ierr)
      !! Define a 4D variable (x, y, z, time) with working precision type
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(in) :: dimids(4)
      integer, intent(out) :: varid
      integer, intent(in), optional :: deflate_level
         !! Compression level (0=none, 1-9=deflate). Enables shuffle when > 0.
      integer, intent(in), optional :: xtype
         !! NetCDF element type.  Absent => `NC_WP`; see `nc_def_var_3d`.
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.
      integer :: xt

      xt = NC_WP
      if (present(xtype)) xt = xtype

      call nc_check(nf90_def_var(ncid, name, xt, dimids, varid), &
                    "defining variable "//trim(name), ierr)
      if (present(ierr)) then
         if (ierr /= nf90_noerr) return
      end if

      if (present(deflate_level)) then
         if (deflate_level > 0) then
            call nc_check(nf90_def_var_deflate(ncid, varid, &
                                               shuffle=1, deflate=1, deflate_level=deflate_level), &
                          "enabling compression for "//trim(name), ierr)
         end if
      end if

   end subroutine nc_def_var_4d

   subroutine nc_put_var_4d_slice(ncid, varid, data, time_index, ierr)
      !! Write a 3D slice into a 4D variable at a given time index
      integer, intent(in) :: ncid
      integer, intent(in) :: varid
      real(wp), intent(in) :: data(:, :, :)
      integer, intent(in) :: time_index
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_put_var(ncid, varid, data, &
                                 start=[1, 1, 1, time_index], &
                                 count=[size(data, 1), size(data, 2), size(data, 3), 1]), &
                    "writing 4D slice", ierr)

   end subroutine nc_put_var_4d_slice

   subroutine nc_get_var_slab_3d(ncid, varid, start, count, data, ierr)
      !! Strided slab read: `start`/`count` are the NetCDF start/count vectors in FORTRAN
      !! dimension order, with length matching the variable's rank (3 for a 2D-field-plus-time
      !! variable, 4 for a 3D-field-plus-time one).  `data` is always a plain 3D Fortran array;
      !! for the 2D-plus-time case pass a target with a trailing singleton extent
      !! (`data(:,:,1)`), since the netcdf-fortran generic dispatches on the RANK of `data`.
      integer, intent(in) :: ncid, varid
      integer, intent(in) :: start(:), count(:)
      real(wp), intent(inout) :: data(:, :, :)
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_get_var(ncid, varid, data, start=start, count=count), &
                    "reading NetCDF slab", ierr)

   end subroutine nc_get_var_slab_3d

   subroutine nc_get_var_slab_2d(ncid, varid, start, count, data, ierr)
      !! Windowed read of a 2D variable: `start`/`count` (length 2, FORTRAN
      !! dimension order) select the block that lands in `data`, whose
      !! shape must equal `count`.  The per-rank readers (bathymetry,
      !! supergrid) use it to load only the rows their tile needs.
      integer, intent(in) :: ncid, varid
      integer, intent(in) :: start(2), count(2)
      real(wp), intent(inout) :: data(:, :)
      integer, intent(out), optional :: ierr
         !! Non-zero on failure; absent => `error stop`.

      call nc_check(nf90_get_var(ncid, varid, data, start=start, count=count), &
                    "reading NetCDF 2D window", ierr)

   end subroutine nc_get_var_slab_2d

   subroutine nc_get_att_text(ncid, varid, name, value, ok)
      !! Read a character attribute from a variable (e.g. the CF `units` of a time axis).
      !! Not fail-loud: `ok` is `.false.` (and `value` blank) when the attribute is absent or
      !! the wrong type, so callers can fall back to a default.
      integer, intent(in) :: ncid, varid
      character(len=*), intent(in) :: name
      character(len=:), allocatable, intent(out) :: value
         !! Deferred-length (assumed-length `intent(out)` risks silent truncation, fortitude
         !! C072); filled from a local buffer sized for a CF `units` string.
      logical, intent(out) :: ok

      integer :: status, p0
      character(len=1024) :: buf

      buf = ""
      status = nf90_get_att(ncid, varid, name, buf)
      ok = (status == nf90_noerr)
      if (ok) then
         ! Some builds return a trailing NUL that `trim` does not strip: cut at the first NUL.
         p0 = index(buf, achar(0))
         if (p0 > 0) buf(p0:) = ""
         value = trim(buf)
      else
         value = ""
      end if

   end subroutine nc_get_att_text

   subroutine nc_get_varid(ncid, name, varid, ierr)
      !! Get the variable ID for a named variable
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(out) :: varid
      integer, intent(out), optional :: ierr
         !! Non-zero when no variable matches; absent => `error stop`.

      call nc_check(nf90_inq_varid(ncid, name, varid), &
                    "finding variable "//trim(name), ierr)

   end subroutine nc_get_varid

   function output_rank_filename(base_dir, prefix, rank) result(fname)
      !! Generate a per-rank filename: <base_dir>/<prefix>_rank_NNNNNN.nc
      character(len=*), intent(in) :: base_dir
         !! Output directory
      character(len=*), intent(in) :: prefix
         !! File prefix (e.g. "output" or "restart")
      integer, intent(in) :: rank
         !! MPI rank number
      character(len=512) :: fname

      write (fname, '(A,"/",A,"_rank_",I6.6,".nc")') &
         trim(base_dir), trim(prefix), rank

   end function output_rank_filename

   function output_filename(base_dir, prefix) result(fname)
      !! The file of the whole run, written by the I/O server: <base_dir>/<prefix>.nc
      character(len=*), intent(in) :: base_dir
         !! Output directory
      character(len=*), intent(in) :: prefix
         !! File prefix (e.g. "output" or "restart")
      character(len=512) :: fname

      fname = trim(base_dir)//"/"//trim(prefix)//".nc"
   end function output_filename

   subroutine ensure_directory_exists(path, ierr)
      !! Create `path` via libc `mkdir(2)` if it does not already exist (a single path
      !! component, not `mkdir -p`; a missing grandparent fails at the `inquire` re-check
      !! below).  The default `output_dir = "./output"` (`register_output`) may not exist in a
      !! fresh checkout, which would otherwise end in ENOENT at `nf90_create`.
      !!
      !! Never `error stop`s itself, present `ierr` or not: the caller decides how to fail
      !! (its own `nc_create_file(..., ierr=)` on the still-missing directory, or this
      !! routine's `ierr`).  `ierr` is a plain 0-ok/non-zero-failed flag, not an `nf90_*`
      !! status.
      character(len=*), intent(in) :: path
      integer, intent(out), optional :: ierr
         !! Non-zero iff `path` still does not exist after the `mkdir` attempt.  Absent is
         !! legal: the caller's own I/O call then fails loud.

      logical :: exists
      integer(c_int) :: rc
      character(kind=c_char), allocatable, target :: c_path(:)
      interface
         function c_mkdir(dirpath, mode) bind(C, name="mkdir") result(r)
            import :: c_ptr, c_int
            implicit none
            type(c_ptr), value, intent(in) :: dirpath
            integer(c_int), value, intent(in) :: mode
            integer(c_int) :: r
         end function c_mkdir
      end interface

      if (present(ierr)) ierr = 0
      if (len_trim(path) == 0) return

      inquire (file=trim(path), exist=exists)
      if (exists) return

      c_path = path_to_c_string(trim(path))
      rc = c_mkdir(c_loc(c_path), int(o'755', c_int))
      if (rc /= 0_c_int) then
         call logger%warning("ensure_directory_exists: mkdir('"//trim(path)// &
                             "') returned "//to_string(int(rc))// &
                             " -- the subsequent NetCDF create/open will "// &
                             "report the exact failure if the directory "// &
                             "is still missing")
      end if

      inquire (file=trim(path), exist=exists)
      if (.not. exists) then
         if (present(ierr)) ierr = -1
      end if

   end subroutine ensure_directory_exists

   integer function rename_file(oldpath, newpath) result(rc)
      !! Atomically rename `oldpath` -> `newpath` via libc `rename(2)`.
      !! Returns 0 on success, -1 on error.
      character(len=*), intent(in) :: oldpath, newpath
      ! Null-terminated C strings as `target` locals so `c_loc` can hand libc `rename` a pointer
      ! to each (c_ptr by value sidesteps assumed-size dummies).
      character(kind=c_char), allocatable, target :: c_old(:), c_new(:)
      interface
         function c_rename(old, new) bind(C, name="rename") result(r)
            import :: c_ptr, c_int
            implicit none
            type(c_ptr), value, intent(in) :: old
            type(c_ptr), value, intent(in) :: new
            integer(c_int) :: r
         end function c_rename
      end interface
      c_old = path_to_c_string(oldpath)
      c_new = path_to_c_string(newpath)
      rc = int(c_rename(c_loc(c_old), c_loc(c_new)))
   end function rename_file

   pure function path_to_c_string(s) result(c)
      !! Pack a Fortran string into a null-terminated c_char array for the libc bindings.
      character(len=*), intent(in) :: s
      character(kind=c_char), allocatable :: c(:)
      integer :: i, n
      n = len_trim(s)
      allocate (c(n + 1))
      do i = 1, n
         c(i) = s(i:i)
      end do
      c(n + 1) = c_null_char
   end function path_to_c_string

end module rdb_io_netcdf
