!! NetCDF read/write of the ocean restart registry.
module rdb_ocean_restart_io
   !! Walks a `restart_registry_t` and writes/reads each registered field as a FULL local array
   !! (interior + ghosts) to/from a per-rank NetCDF file, alongside the scalar checkpoint metadata
   !! (time, step counters), the decomposition attributes that gate a same-decomp resume, and the
   !! grid/vcoord/tracer metadata that gates a same-schema resume.
   !!
   !! Durability: the write goes to `<filename>.tmp`, then a POSIX `rename(2)` atomically swaps it
   !! into place, so a crash mid-write leaves the previous checkpoint intact.
   !!
   !! With an I/O server (`[output] use_io_server`) the same registry goes to ONE file for the whole
   !! domain instead (`ocean_restart_write_run`); the reader tells the two apart by an attribute.
   use, intrinsic :: iso_fortran_env, only: int64, real64
   use netcdf, only: nf90_put_var, nf90_get_var, nf90_inq_varid, nf90_double, nf90_int, nf90_noerr, &
                     nf90_open, nf90_get_att, nf90_nowrite, nf90_global, nf90_strerror, &
                     nf90_inquire_attribute, nf90_inquire_variable, nf90_inquire_dimension
   use pic_logger, only: logger => global_logger
   use pic_mpi_lib, only: bcast
   use pic_strings, only: to_string
   use rdb_comm_env, only: comm_env_compute_comm, comm_env_compute_rank
   use rdb_constants, only: wp
   use rdb_decomp, only: decomp_t
   use rdb_error_ring, only: error_ring_push
   use rdb_io_netcdf, only: nc_check, nc_create_from_schema, nc_open_read, nc_close, &
                            nc_get_att_int, rename_file, NC_WP
   use rdb_io_schema, only: io_schema_t, io_stream_t, IO_AXIS_FIXED, IO_AXIS_X, IO_AXIS_Y, &
                            IO_HOLD_ALL, IO_HOLD_WEST, IO_HOLD_EAST, IO_HOLD_SOUTH, IO_HOLD_NORTH
   use rdb_io_server, only: io_client_open, io_client_put, io_client_put_values, io_client_close, &
                            IO_LANE_RESTART
   use rdb_ocean_restart, only: restart_registry_t, restart_entry_t, RESTART_SCHEMA_VERSION, &
                                RESTART_WEST, RESTART_EAST, RESTART_SOUTH, RESTART_NORTH
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_IO
   implicit none
   private

   public :: ocean_restart_write_local
   public :: ocean_restart_write_run
   public :: ocean_restart_read_local
   public :: ocean_restart_check_decomp
   public :: ocean_restart_metadata_t

   character(len=*), parameter :: ATT_WHOLE_RUN = "whole_run"
      !! Global attribute of a file that holds the whole domain, not one rank's arrays.

   type :: restart_vars_t
      !! Schema index of each variable of a restart file.
      integer, allocatable :: entry(:)
         !! By registry entry.
      integer :: time = 0, step = 0, outer_step = 0
   end type restart_vars_t

   type :: ocean_restart_metadata_t
      !! Grid/coordinate/tracer fingerprint validated on read, distinct from the decomposition
      !! metadata (px/py/dims): a file with a different vertical resolution, ghost width, vcoord or
      !! tracer set is rejected loudly rather than mis-mapped.
      integer :: nz_ml = 0
         !! Multilayer layer count.
      integer :: nghost = 0
         !! Ghost width.
      integer :: vcoord_type = 0
         !! Vertical-coordinate enum (VCOORD_*).
      character(len=32) :: vcoord_name = ""
         !! Human-readable vcoord tag (for the mismatch message).
      integer :: n_tracers = 0
         !! Registered tracer count.
      integer :: idx_salinity = 0
         !! tracers(:) index of salinity (0 = none).
      integer :: idx_temperature = 0
         !! tracers(:) index of temperature (0 = none).
   end type ocean_restart_metadata_t

contains

   subroutine ocean_restart_write_local(filename, reg, decomp, meta, t, step, &
                                        outer_step_count, ierr)
      !! Write a per-rank ocean restart file from the registry durably (to `<filename>.tmp` then
      !! POSIX-rename).  Device sync (`!$acc update self`) on the device-mapped arrays must already
      !! have been done by the caller; this is pure host NetCDF I/O.
      !!
      !! `ierr`: when present, any internal `nc_*` failure or a failed final rename closes/discards
      !! the partial `.tmp` file, sets `ierr = OCEAN_STATUS_ERR_IO` and returns; absent, the
      !! failure is an `error stop`.
      character(len=*), intent(in) :: filename
      type(restart_registry_t), intent(in) :: reg
      type(decomp_t), intent(in) :: decomp
      type(ocean_restart_metadata_t), intent(in) :: meta
      real(wp), intent(in) :: t
      integer, intent(in) :: step
      integer, intent(in) :: outer_step_count
      integer, intent(out), optional :: ierr
         !! Non-zero (`OCEAN_STATUS_ERR_IO`) on any NetCDF or rename failure when present; absent
         !! => `error stop`.

      type(io_schema_t) :: schema
      type(restart_vars_t) :: vars
      integer, allocatable :: dimids(:), varids(:)
      character(len=:), allocatable :: tmpname
      integer :: ncid, e
      integer :: rc, local_ierr
      character(len=:), allocatable :: msg

      if (present(ierr)) ierr = OCEAN_STATUS_OK

      tmpname = trim(filename)//".tmp"
      call logger%info("Writing ocean restart file: "//trim(filename)// &
                       " ("//to_string(reg%n)//" fields)")

      call describe_restart(tmpname, reg, decomp, meta, .false., schema, vars)
      call nc_create_from_schema(schema, ncid, dimids, varids, local_ierr)
      if (.not. restart_io_ok(local_ierr, ierr)) return

      ! Write each FULL local array (interior + ghosts) / scalar.
      do e = 1, reg%n
         associate (en => reg%entries(e))
            select case (en%rank)
            case (0)
               call nc_check(nf90_put_var(ncid, varids(vars%entry(e)), en%p0), &
                             "writing restart scalar "//trim(en%tag), local_ierr)
            case (2)
               call nc_check(nf90_put_var(ncid, varids(vars%entry(e)), &
                                          en%p2(en%ng + 1:en%ng + en%nx_phys, en%ng + 1:en%ng + en%ny_phys)), &
                             "writing restart "//trim(en%tag), local_ierr)
            case default
               call nc_check(nf90_put_var(ncid, varids(vars%entry(e)), &
                                          en%p3(en%ng + 1:en%ng + en%nx_phys, en%ng + 1:en%ng + en%ny_phys, 1:en%nk)), &
                             "writing restart "//trim(en%tag), local_ierr)
            end select
         end associate
         if (.not. restart_io_ok(local_ierr, ierr, ncid)) return
      end do

      call nc_check(nf90_put_var(ncid, varids(vars%time), t), "writing restart time", local_ierr)
      if (.not. restart_io_ok(local_ierr, ierr, ncid)) return
      call nc_check(nf90_put_var(ncid, varids(vars%step), step), "writing restart n_steps", local_ierr)
      if (.not. restart_io_ok(local_ierr, ierr, ncid)) return
      call nc_check(nf90_put_var(ncid, varids(vars%outer_step), outer_step_count), &
                    "writing restart outer_step_count", local_ierr)
      if (.not. restart_io_ok(local_ierr, ierr, ncid)) return

      call nc_close(ncid, ierr=local_ierr)
      if (.not. restart_io_ok(local_ierr, ierr)) return

      ! Atomic swap: rename the complete tmp file over the target.  A crash before this point
      ! leaves the previous checkpoint untouched.
      rc = rename_file(tmpname, trim(filename))
      if (rc /= 0) then
         msg = "Failed to rename restart "//trim(tmpname)//" -> "// &
               trim(filename)//" (rc="//to_string(rc)//")"
         call error_ring_push(msg)
         call logger%error(msg)
         if (present(ierr)) then
            ierr = OCEAN_STATUS_ERR_IO
            return
         end if
         error stop "ocean_restart_write_local: rename failed"
      end if
      call logger%info("Ocean restart written at t = "//to_string(t)//" s")
   end subroutine ocean_restart_write_local

   subroutine ocean_restart_write_run(filename, reg, decomp, meta, t, step, outer_step_count)
      !! Send the registry to the I/O server, which writes ONE file for the whole domain (to
      !! `<filename>.tmp`, then renamed) while the run goes on. Device sync as for
      !! `ocean_restart_write_local`. Collective over the compute ranks; a write that fails aborts
      !! the job, there is no status to return, and a host scalar that differs between them stops it.
      character(len=*), intent(in) :: filename
      type(restart_registry_t), intent(in) :: reg
      type(decomp_t), intent(in) :: decomp
      type(ocean_restart_metadata_t), intent(in) :: meta
      real(wp), intent(in) :: t
      integer, intent(in) :: step
      integer, intent(in) :: outer_step_count
      type(io_schema_t) :: schema
      type(io_stream_t) :: stream
      type(restart_vars_t) :: vars
      integer :: e

      if (comm_env_compute_rank() == 0) then
         call logger%info("Sending ocean restart to the I/O server: "//trim(filename)// &
                          " ("//to_string(reg%n)//" fields)")
      end if
      call require_same_scalars(reg)
      call describe_restart(trim(filename)//".tmp", reg, decomp, meta, .true., schema, vars)
      schema%final_name = filename
      call io_client_open(stream, schema, decomp, IO_LANE_RESTART)
      do e = 1, reg%n
         associate (en => reg%entries(e))
            select case (en%rank)
            case (0)
               call io_client_put_values(stream, vars%entry(e), 0, [real(en%p0, real64)])
            case (2)
               call io_client_put(stream, vars%entry(e), 0, en%p2, shift=en%ng)
            case default
               call io_client_put(stream, vars%entry(e), 0, en%p3, shift=en%ng)
            end select
         end associate
      end do
      call io_client_put_values(stream, vars%time, 0, [real(t, real64)])
      call io_client_put_values(stream, vars%step, 0, [real(step, real64)])
      call io_client_put_values(stream, vars%outer_step, 0, [real(outer_step_count, real64)])
      call io_client_close(stream)
   end subroutine ocean_restart_write_run

   subroutine require_same_scalars(reg)
      !! Refuse a registry whose host scalars differ between the compute ranks: the file has room for
      !! one value, and compute rank 0's would silently replace the others on resume.
      type(restart_registry_t), intent(in) :: reg
      real(real64) :: mine(reg%n), root(reg%n)
      integer :: e

      mine = 0.0_real64
      do e = 1, reg%n
         if (reg%entries(e)%rank == 0) mine(e) = real(reg%entries(e)%p0, real64)
      end do
      root = mine
      call bcast(comm_env_compute_comm(), root, reg%n, 0)
      do e = 1, reg%n
         if (transfer(mine(e), 0_int64) == transfer(root(e), 0_int64)) cycle
         call logger%error("Restart scalar "//trim(reg%entries(e)%tag)//" is "//to_string(mine(e))// &
                           " on compute rank "//to_string(comm_env_compute_rank())//" and "//to_string(root(e))// &
                           " on rank 0. One file for the run holds one value; set [output] use_io_server = false.")
         error stop "ocean_restart_write_run: a scalar differs between ranks"
      end do
   end subroutine require_same_scalars

   subroutine describe_restart(filename, reg, decomp, meta, whole_run, schema, vars)
      !! Everything a restart file holds: one variable per registry entry, the step counters and the
      !! metadata a resume validates.
      character(len=*), intent(in) :: filename
      type(restart_registry_t), intent(in) :: reg
      type(decomp_t), intent(in) :: decomp
      type(ocean_restart_metadata_t), intent(in) :: meta
      logical, intent(in) :: whole_run
         !! `.true.`: over the whole domain. `.false.`: this rank's arrays.
      type(io_schema_t), intent(out) :: schema
      type(restart_vars_t), intent(out) :: vars
      character(len=32) :: num
      integer :: e
      integer :: axes(3)

      schema%filename = filename
      allocate (vars%entry(reg%n))
      do e = 1, reg%n
         associate (en => reg%entries(e))
            if (en%rank == 0) cycle  ! host scalars: no dims
            ! In a per-rank file, one x/y/z dim trio per entry index: the registry mixes layer (nk=nz)
            ! and interface (nk=nz+1) fields, and the file is tiny so the duplication costs nothing.
            write (num, "(I0)") e
            if (whole_run) then
               call add_run_axes(schema, en, decomp, axes)
            else
               call schema%add_axis("x"//trim(num), en%nx_phys, axes(1))
               call schema%add_axis("y"//trim(num), en%ny_phys, axes(2))
               if (en%rank == 3) call schema%add_axis("z"//trim(num), en%nk, axes(3))
            end if
            call schema%add_var(trim(en%tag), NC_WP, axes(1:en%rank), vars%entry(e), holder=holder_of(en%layout))
         end associate
      end do

      ! Host scalars (rank-0 persistent state) as NetCDF scalar vars.
      do e = 1, reg%n
         if (reg%entries(e)%rank /= 0) cycle
#ifdef FIX_SCALAR
         call schema%add_var(trim(reg%entries(e)%tag), nf90_double, index=vars%entry(e))
#else
         call schema%add_var(trim(reg%entries(e)%tag), nf90_double, [integer ::], vars%entry(e))
#endif
      end do

      ! Scalar metadata (rank-0 globals).
#ifdef FIX_SCALAR
      call schema%add_var("time", nf90_double, index=vars%time)
#else
      call schema%add_var("time", nf90_double, [integer ::], vars%time)
#endif
#ifdef FIX_SCALAR
      call schema%add_var("n_steps", nf90_int, index=vars%step)
#else
      call schema%add_var("n_steps", nf90_int, [integer ::], vars%step)
#endif
#ifdef FIX_SCALAR
      call schema%add_var("outer_step_count", nf90_int, index=vars%outer_step)
#else
      call schema%add_var("outer_step_count", nf90_int, [integer ::], vars%outer_step)
#endif

      ! Decomposition + schema metadata (validated on read).
      call schema%att_int(0, "schema_version", RESTART_SCHEMA_VERSION)
      if (whole_run) then
         call schema%att_int(0, ATT_WHOLE_RUN, 1)
         call schema%att_int(0, "nx_global", decomp%nx_global)
         call schema%att_int(0, "ny_global", decomp%ny_global)
      else
         call schema%att_int(0, "px", decomp%px)
         call schema%att_int(0, "py", decomp%py)
         call schema%att_int(0, "i_start", decomp%i_start)
         call schema%att_int(0, "j_start", decomp%j_start)
         call schema%att_int(0, "nx_global", decomp%nx_global)
         call schema%att_int(0, "ny_global", decomp%ny_global)
         call schema%att_int(0, "nx_local", decomp%nx_local)
         call schema%att_int(0, "ny_local", decomp%ny_local)
      end if

      ! Grid / vcoord / tracer metadata (validated on read).
      call schema%att_int(0, "nz_ml", meta%nz_ml)
      call schema%att_int(0, "nghost", meta%nghost)
      call schema%att_int(0, "vcoord_type", meta%vcoord_type)
      call schema%att_text(0, "vcoord_name", trim(meta%vcoord_name))
      call schema%att_int(0, "n_tracers", meta%n_tracers)
      call schema%att_int(0, "idx_salinity", meta%idx_salinity)
      call schema%att_int(0, "idx_temperature", meta%idx_temperature)
   end subroutine describe_restart

   subroutine add_run_axes(schema, en, decomp, axes)
      !! The dimensions of `en` over the whole domain, shared between the entries of the same shape.
      type(io_schema_t), intent(inout) :: schema
      type(restart_entry_t), intent(in) :: en
      type(decomp_t), intent(in) :: decomp
      integer, intent(out) :: axes(3)
      integer :: split(2), n_run(2), n_local(2), pad(2)
      integer :: d

      call entry_split(en%layout, split)
      call entry_run_shape(en, decomp, n_run)
      n_local = [en%nx_phys, en%ny_phys]
      axes = 0
      do d = 1, 2
         pad(d) = 0
         if (split(d) == IO_AXIS_X) pad(d) = n_local(d) - decomp%nx_local
         if (split(d) == IO_AXIS_Y) pad(d) = n_local(d) - decomp%ny_local
         if (pad(d) < 0) error stop "ocean restart: a registered array is smaller than the physical cells of its rank"
         ! The ghosts are the same number on both sides; an odd point is the closing face.
         call shared_axis(schema, split(d), n_run(d), pad(d)/2, pad(d) - pad(d)/2, axes(d))
      end do
      if (en%rank == 3) call shared_axis(schema, IO_AXIS_FIXED, en%nk, 0, 0, axes(3))
   end subroutine add_run_axes

   subroutine shared_axis(schema, split, n, pad_lo, pad_hi, index)
      !! The dimension with these properties, added on its first use as `x_<n>`, `y_<n>` or `n_<n>`.
      type(io_schema_t), intent(inout) :: schema
      integer, intent(in) :: split, n, pad_lo, pad_hi
      integer, intent(out) :: index
      character(len=1), parameter :: LETTER(IO_AXIS_FIXED:IO_AXIS_Y) = ["n", "x", "y"]
      character(len=32) :: name
      integer :: i

      do i = 1, schema%n_axes
         if (schema%axes(i)%split == split .and. schema%axes(i)%n == n) then
            index = i
            return
         end if
      end do
      write (name, "(A,A,I0)") LETTER(split), "_", n
      call schema%add_axis(trim(name), n, index, split=split, pad_lo=pad_lo, pad_hi=pad_hi)
   end subroutine shared_axis

   pure subroutine entry_split(layout, split)
      !! Which of the first two dimensions of an entry are split over the ranks.
      integer, intent(in) :: layout
      integer, intent(out) :: split(2)

      select case (layout)
      case (RESTART_WEST, RESTART_EAST)
         split = [IO_AXIS_Y, IO_AXIS_FIXED]
      case (RESTART_SOUTH, RESTART_NORTH)
         split = [IO_AXIS_X, IO_AXIS_FIXED]
      case default
         split = [IO_AXIS_X, IO_AXIS_Y]
      end select
   end subroutine entry_split

   pure subroutine entry_run_shape(en, decomp, n_run)
      !! Extents of the first two dimensions of an entry over the whole domain: what an array has
      !! beyond the physical cells of its rank (ghosts, a closing face) it has beyond the domain.
      type(restart_entry_t), intent(in) :: en
      type(decomp_t), intent(in) :: decomp
      integer, intent(out) :: n_run(2)
      integer :: split(2)
      integer :: d

      call entry_split(en%layout, split)
      n_run = [en%nx_phys, en%ny_phys]
      do d = 1, 2
         if (split(d) == IO_AXIS_X) n_run(d) = n_run(d) - decomp%nx_local + decomp%nx_global
         if (split(d) == IO_AXIS_Y) n_run(d) = n_run(d) - decomp%ny_local + decomp%ny_global
      end do
   end subroutine entry_run_shape

   pure function holder_of(layout) result(holder)
      !! The ranks that hold an entry.
      integer, intent(in) :: layout
      integer :: holder

      select case (layout)
      case (RESTART_WEST)
         holder = IO_HOLD_WEST
      case (RESTART_EAST)
         holder = IO_HOLD_EAST
      case (RESTART_SOUTH)
         holder = IO_HOLD_SOUTH
      case (RESTART_NORTH)
         holder = IO_HOLD_NORTH
      case default
         holder = IO_HOLD_ALL
      end select
   end function holder_of

   function restart_io_ok(local_ierr, ierr, ncid) result(ok)
      !! Translate a raw `nc_check`-style status (0 = ok) from an `nc_*` call in
      !! `ocean_restart_write_local` into the caller's `ierr` contract.  Mirrors `rdb_bathymetry`'s
      !! `bathy_io_ok` / `rdb_ocean_diag_netcdf`'s `diag_io_ok`: on failure closes `ncid` (when
      !! given) so no file handle leaks, sets `ierr = OCEAN_STATUS_ERR_IO` when present, else
      !! `error stop`s with the generic `nc_check` text.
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
   end function restart_io_ok

   subroutine ocean_restart_check_decomp(filename, decomp, ierr, meta)
      !! Validate schema + decomposition (+ optional grid/vcoord/tracer)
      !! metadata in `filename` against the live `decomp`/`meta`.
      !! `ierr` = 0 on match; 1 = schema, 2 = decomposition,
      !! 3 = grid/vcoord/tracer mismatch, 4 = the file cannot be read.
      character(len=*), intent(in) :: filename
      type(decomp_t), intent(in) :: decomp
      integer, intent(out) :: ierr
      type(ocean_restart_metadata_t), intent(in), optional :: meta

      integer :: ncid, file_schema, fpx, fpy, fnxg, fnyg, fnxl, fnyl
      integer :: fis, fjs
      integer :: fnz, fng, fvc, fntr, fidxs, fidxt
      integer :: status
      character(len=:), allocatable :: msg

      ierr = 0
      status = nf90_open(trim(filename), nf90_nowrite, ncid)
      if (status == nf90_noerr) then
         status = nf90_get_att(ncid, nf90_global, "schema_version", file_schema)
         if (status /= nf90_noerr) call nc_close(ncid)
      end if
      if (status /= nf90_noerr) then
         msg = "Cannot read "//trim(filename)//" as an ocean restart: "//trim(nf90_strerror(status))
         call error_ring_push(msg)
         call logger%error(msg)
         ierr = 4
         return
      end if
      if (file_schema /= RESTART_SCHEMA_VERSION) then
         msg = "Restart schema mismatch: file v"//to_string(file_schema)// &
               " but build expects v"//to_string(RESTART_SCHEMA_VERSION)
         call error_ring_push(msg)
         call logger%error(msg)
         ierr = 1
         call nc_close(ncid)
         return
      end if
      if (nf90_inquire_attribute(ncid, nf90_global, ATT_WHOLE_RUN) == nf90_noerr) then
         call nc_get_att_int(ncid, "nx_global", fnxg)
         call nc_get_att_int(ncid, "ny_global", fnyg)
         if (fnxg /= decomp%nx_global .or. fnyg /= decomp%ny_global) then
            msg = "Restart domain mismatch: file "//trim(filename)//" is "//to_string(fnxg)//" x "// &
                  to_string(fnyg)//" cells but the run is "//to_string(decomp%nx_global)//" x "// &
                  to_string(decomp%ny_global)
            call error_ring_push(msg)
            call logger%error(msg)
            ierr = 2
            call nc_close(ncid)
            return
         end if
         ! Any decomposition can read it: carry on with the run's own values below.
         fpx = decomp%px
         fpy = decomp%py
         fis = decomp%i_start
         fjs = decomp%j_start
         fnxl = decomp%nx_local
         fnyl = decomp%ny_local
      else
         call nc_get_att_int(ncid, "px", fpx)
         call nc_get_att_int(ncid, "py", fpy)
         call nc_get_att_int(ncid, "i_start", fis)
         call nc_get_att_int(ncid, "j_start", fjs)
         call nc_get_att_int(ncid, "nx_global", fnxg)
         call nc_get_att_int(ncid, "ny_global", fnyg)
         call nc_get_att_int(ncid, "nx_local", fnxl)
         call nc_get_att_int(ncid, "ny_local", fnyl)
      end if

      if (fpx /= decomp%px .or. fpy /= decomp%py .or. &
          fis /= decomp%i_start .or. fjs /= decomp%j_start .or. &
          fnxg /= decomp%nx_global .or. fnyg /= decomp%ny_global .or. &
          fnxl /= decomp%nx_local .or. fnyl /= decomp%ny_local) then
         msg = "Restart decomposition mismatch: file px="// &
               to_string(fpx)//" py="//to_string(fpy)// &
               " i_start="//to_string(fis)//" j_start="//to_string(fjs)// &
               " nx_local="//to_string(fnxl)//" ny_local="//to_string(fnyl)// &
               " but run has px="//to_string(decomp%px)// &
               " py="//to_string(decomp%py)// &
               " i_start="//to_string(decomp%i_start)// &
               " j_start="//to_string(decomp%j_start)// &
               " nx_local="//to_string(decomp%nx_local)// &
               " ny_local="//to_string(decomp%ny_local)// &
               ".  File: "//trim(filename)// &
               ".  Per-rank files resume on the same decomposition only; "// &
               "a run with [output] use_io_server writes one file any decomposition can read."
         call error_ring_push(msg)
         call logger%error(msg)
         ierr = 2
         call nc_close(ncid)
         return
      end if

      if (present(meta)) then
         call nc_get_att_int(ncid, "nz_ml", fnz)
         call nc_get_att_int(ncid, "nghost", fng)
         call nc_get_att_int(ncid, "vcoord_type", fvc)
         call nc_get_att_int(ncid, "n_tracers", fntr)
         call nc_get_att_int(ncid, "idx_salinity", fidxs)
         call nc_get_att_int(ncid, "idx_temperature", fidxt)
         if (fnz /= meta%nz_ml .or. fng /= meta%nghost .or. &
             fvc /= meta%vcoord_type .or. fntr /= meta%n_tracers .or. &
             fidxs /= meta%idx_salinity .or. fidxt /= meta%idx_temperature) then
            msg = "Restart grid/vcoord/tracer mismatch: file nz_ml="// &
                  to_string(fnz)//" nghost="//to_string(fng)// &
                  " vcoord_type="//to_string(fvc)// &
                  " n_tracers="//to_string(fntr)// &
                  " idx_S="//to_string(fidxs)//" idx_T="//to_string(fidxt)// &
                  " but run has nz_ml="//to_string(meta%nz_ml)// &
                  " nghost="//to_string(meta%nghost)// &
                  " vcoord_type="//to_string(meta%vcoord_type)// &
                  " ("//trim(meta%vcoord_name)//")"// &
                  " n_tracers="//to_string(meta%n_tracers)// &
                  " idx_S="//to_string(meta%idx_salinity)// &
                  " idx_T="//to_string(meta%idx_temperature)// &
                  ".  File: "//trim(filename)
            call error_ring_push(msg)
            call logger%error(msg)
            ierr = 3
         end if
      end if
      call nc_close(ncid)
   end subroutine ocean_restart_check_decomp

   subroutine ocean_restart_read_local(filename, reg, decomp, meta, t, step, &
                                       outer_step_count, ierr)
      !! Read a per-rank ocean restart into the registry's host arrays (FULL local extent) and
      !! return the scalar metadata.  Validates decomp + grid/vcoord/tracer metadata first and
      !! error-stops on mismatch unless `ierr` is present.  A REQUIRED field absent from the file
      !! is FATAL; only `optional` entries warn-and-seed.  Must run BEFORE `ocean_state_enter_data`
      !! so the H->D copy carries the restored values up.
      character(len=*), intent(in) :: filename
      type(restart_registry_t), intent(inout) :: reg
      type(decomp_t), intent(in) :: decomp
      type(ocean_restart_metadata_t), intent(in) :: meta
      real(wp), intent(out) :: t
      integer, intent(out) :: step
      integer, intent(out) :: outer_step_count
      integer, intent(out), optional :: ierr

      integer :: ncid, e, varid, status, check_err
      integer :: start(3)
      logical :: whole_run
      character(len=:), allocatable :: msg

      t = 0.0_wp
      step = 0
      outer_step_count = 0
      if (present(ierr)) ierr = 0

      call logger%info("Reading ocean restart file: "//trim(filename))

      call ocean_restart_check_decomp(filename, decomp, check_err, meta=meta)
      if (check_err /= 0) then
         if (present(ierr)) then
            ierr = check_err
            return
         end if
         error stop "ocean_restart_read_local: restart metadata mismatch (see log)"
      end if

      call nc_open_read(filename, ncid)
      whole_run = nf90_inquire_attribute(ncid, nf90_global, ATT_WHOLE_RUN) == nf90_noerr
      do e = 1, reg%n
         associate (en => reg%entries(e))
            status = nf90_inq_varid(ncid, trim(en%tag), varid)
            if (status /= nf90_noerr .and. en%tag(1:9) == "tracer_c_") then
               ! Legacy restart: tracers stored as content `h*c` under
               ! `tracer_hTr_<n>`.  Read it into the concentration array and
               ! flag the entry; the caller converts once `h_layer` is known.
               status = nf90_inq_varid(ncid, "tracer_hTr_"//trim(en%tag(10:)), varid)
               if (status == nf90_noerr) then
                  en%legacy_content = .true.
                  call logger%warning("Restart file holds legacy tracer content "// &
                                      "(tracer_hTr_"//trim(en%tag(10:))// &
                                      "); converting to concentration on read")
               end if
            end if
            if (status /= nf90_noerr) then
               if (en%optional) then
                  call logger%warning("Restart file lacks optional field "// &
                                      trim(en%tag)//"; leaving it at its seeded value")
                  cycle
               end if
               msg = "Restart file "//trim(filename)// &
                     " is missing REQUIRED field "//trim(en%tag)// &
                     "; refusing to cold-start half the state."
               call error_ring_push(msg)
               call logger%error(msg)
               call nc_close(ncid)
               if (present(ierr)) then
                  ierr = 1
                  return
               end if
               error stop "ocean_restart_read_local: missing required field"
            end if
            en%found = .true.
            start = 1
            if (whole_run) call run_file_start(ncid, varid, en, decomp, start)
            select case (en%rank)
            case (0)
               call nc_check(nf90_get_var(ncid, varid, en%p0), &
                             "reading restart scalar "//trim(en%tag))
            case (2)
               call nc_check(nf90_get_var(ncid, varid, &
                                          en%p2(en%ng + 1:en%ng + en%nx_phys, en%ng + 1:en%ng + en%ny_phys), &
                                          start=start(1:2), count=[en%nx_phys, en%ny_phys]), &
                             "reading restart "//trim(en%tag))
            case default
               call nc_check(nf90_get_var(ncid, varid, &
                                          en%p3(en%ng + 1:en%ng + en%nx_phys, en%ng + 1:en%ng + en%ny_phys, 1:en%nk), &
                                          start=start, count=[en%nx_phys, en%ny_phys, en%nk]), &
                             "reading restart "//trim(en%tag))
            end select
         end associate
      end do

      call nc_get_varid(ncid, "time", varid)
      call nc_check(nf90_get_var(ncid, varid, t), "reading restart time")
      call nc_get_varid(ncid, "n_steps", varid)
      call nc_check(nf90_get_var(ncid, varid, step), "reading restart n_steps")
      call nc_get_varid(ncid, "outer_step_count", varid)
      call nc_check(nf90_get_var(ncid, varid, outer_step_count), &
                    "reading restart outer_step_count")
      call nc_close(ncid)

      call logger%info("Ocean restart loaded: t = "//to_string(t)//" s, step = "// &
                       to_string(step))
   end subroutine ocean_restart_read_local

   subroutine run_file_start(ncid, varid, en, decomp, start)
      !! Where this rank's array begins in a variable over the whole domain. Its outer ghosts come from
      !! the file's, its seam ghosts from the cells of the neighbour that owns them.
      integer, intent(in) :: ncid, varid
      type(restart_entry_t), intent(in) :: en
      type(decomp_t), intent(in) :: decomp
      integer, intent(inout) :: start(3)
      integer :: split(2), n_run(2), dimids(3)
      integer :: n_file, d

      if (en%rank == 0) return
      call entry_split(en%layout, split)
      call entry_run_shape(en, decomp, n_run)
      call nc_check(nf90_inquire_variable(ncid, varid, dimids=dimids(1:en%rank)), "querying "//trim(en%tag))
      do d = 1, 2
         call nc_check(nf90_inquire_dimension(ncid, dimids(d), len=n_file), "querying "//trim(en%tag))
         if (n_file /= n_run(d)) then
            call logger%error("Restart field "//trim(en%tag)//": dimension "//to_string(d)//" is "// &
                              to_string(n_file)//" in the file, the run needs "//to_string(n_run(d)))
            error stop "ocean_restart_read_local: a field of another shape"
         end if
         if (split(d) == IO_AXIS_X) start(d) = decomp%i_start
         if (split(d) == IO_AXIS_Y) start(d) = decomp%j_start
      end do
   end subroutine run_file_start

   subroutine nc_get_varid(ncid, name, varid)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(out) :: varid
      call nc_check(nf90_inq_varid(ncid, name, varid), "looking up restart var "//name)
   end subroutine nc_get_varid

end module rdb_ocean_restart_io
