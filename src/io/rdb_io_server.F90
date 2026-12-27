!! I/O server: the compute ranks send their tiles, the server rank writes one file for the whole run.
module rdb_io_server
   !! With `[output] use_io_server` the last rank of every node with two ranks or more leaves the
   !! solver (`comm_env_setup_roles`) and runs `io_server_run`. The compute ranks call the
   !! `io_client_*` procedures, which only describe a file (`io_schema_t`) and hand over their part
   !! of each field, so any output of the model can go this way. Diagnostics and restarts do.
   !!
   !! **Order.** Compute rank 0 sends one command per call; every rank that holds a part of a field
   !! sends it as real messages. Every compute rank must make the same `io_client_*` calls in the
   !! same order. MPI keeps the messages of one sender in order, so the server matches tiles to
   !! commands by arrival and the tiles carry no header.
   !!
   !! **Overlap.** A send copies the tile and returns; the solver goes on while the server gathers,
   !! compresses and writes. The copies of one rank are capped by `io_configure`:
   !! a call that would pass it waits for the oldest ones.
   !!
   !! **Memory.** The server gathers a field in slabs of whole levels (at least one) of at most
   !! `slab_bytes`.
   !!
   !! **Files.** One file is written by one server. Files opened in different `lane`s go to
   !! different servers when the job has several (diagnostics and restarts, on two nodes or more).
   !!
   !! **Failure.** A write that fails aborts the job. Output still queued when a job aborts is lost.
   use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
   use netcdf, only: nf90_put_var, nf90_sync
   use pic_logger, only: logger => global_logger
   use pic_mpi_lib, only: comm_t, request_t, isend, wait, test, recv, iprobe, MPI_Status, &
                          comm_recv_integer_array_n, comm_recv_real_dp_array_n, comm_recv_real_sp_array_n
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use rdb_comm_env, only: comm_env_abort, comm_env_compute_rank, comm_env_compute_world_ranks, &
                           comm_env_io_comm, comm_env_io_server_ranks, comm_env_is_io_server, &
                           comm_env_n_io_servers, comm_env_rank
   use rdb_constants, only: wp
   use rdb_decomp, only: decomp_t
   use rdb_io_netcdf, only: nc_check, nc_close, nc_create_from_schema, rename_file, NC_R4
   use rdb_io_schema, only: io_schema_t, io_stream_t, io_tile_t, io_schema_unpack, io_axis_window, &
                            io_tile_holds, IO_AXIS_FIXED, IO_AXIS_X, IO_TILE_INTS
   implicit none
   private
   public :: trace

   public :: io_configure
   public :: io_client_active
   public :: io_client_open, io_client_put, io_client_put_values, io_client_close, io_client_finish
   public :: io_server_run
   public :: IO_LANE_DIAG, IO_LANE_RESTART

   integer, parameter :: IO_LANE_DIAG = 0
      !! Lane of the diagnostics files.
   integer, parameter :: IO_LANE_RESTART = 1
      !! Lane of the restart files.

   integer, parameter :: TAG_COMMAND = 1, TAG_SCHEMA = 2, TAG_DATA = 3
   integer, parameter :: OP_OPEN = 1, OP_PUT = 2, OP_PUT_VALUES = 3, OP_CLOSE = 4, OP_STOP = 5
   integer, parameter :: COMMAND_INTS = 5
      !! A command: operation, stream id, variable, record, number of values.
   integer(int64), parameter :: MAX_SLAB_BYTES = 268435456_int64
      !! Largest slab of levels gathered at once (256 MiB), and so the largest message.
   integer, parameter :: MAX_FIELD_DIMS = 3
      !! Dimensions of a field without the record dimension.
   real(wp), parameter :: MIB = 1048576.0_wp

   type :: pending_t
      !! A message in flight and the copy of the data it points at.
      type(request_t) :: request
      integer(int32), allocatable :: ints(:)
      real(real64), allocatable :: r8(:)
      real(real32), allocatable :: r4(:)
      integer(int64) :: bytes = 0_int64
      type(pending_t), pointer :: next => null()
   end type pending_t

   type :: server_file_t
      !! One open file on the server.
      integer :: id = 0
         !! Stream id, 0 for a free slot.
      integer :: ncid = -1
      logical :: dirty = .false.
         !! Written to since the last sync.
      type(io_schema_t) :: schema
      integer, allocatable :: varids(:)
      type(io_tile_t), allocatable :: tiles(:)
         !! Tile of each compute rank.
   end type server_file_t

   ! ---- Client state: the messages of this process, which outlive the call that sent them ----
   type(pending_t), pointer, save :: queue_head => null()
   type(pending_t), pointer, save :: queue_tail => null()
   integer(int64), save :: queue_bytes = 0_int64
   integer(int64), save :: queue_limit = 1073741824_int64
      !! Most bytes this rank keeps in copies (1 GiB unless configured).
   integer, save :: last_stream_id = 0

   ! ---- Both sides ----
   integer(int64), save :: slab_bytes = MAX_SLAB_BYTES
      !! Slab size in use; the same on every rank, since it cuts a field into messages.

   interface io_client_put
      !! Send this rank's part of a field.
      module procedure :: io_client_put_2d
      module procedure :: io_client_put_3d
   end interface io_client_put

contains

   subroutine trace(what, a, b, c)
      use, intrinsic :: iso_fortran_env, only: error_unit
      character(len=*), intent(in) :: what
      integer, intent(in), optional :: a, b, c
      integer :: v(3)
      v = -9
      if (present(a)) v(1) = a
      if (present(b)) v(2) = b
      if (present(c)) v(3) = c
      write (error_unit, "(A,I0,1X,A,3(1X,I0))") "TRACE r", comm_env_rank(), what, v
      flush (error_unit)
   end subroutine trace

   ! ================================ compute ranks ================================

   function io_client_active() result(active)
      !! Whether this process is a compute rank of a job with an I/O server. `.false.` while a test
      !! runs an engine on another communicator (`comm_env_push_compute_comm`).
      logical :: active

      active = comm_env_n_io_servers() > 0 .and. .not. comm_env_is_io_server()
   end function io_client_active

   subroutine io_configure(buffer_mb)
      !! Cap the memory one compute rank may hold in fields on their way to the server, and the slab
      !! the server gathers at once. Every rank, servers included, must pass the same value.
      integer, intent(in) :: buffer_mb
         !! MiB.

      queue_limit = int(buffer_mb, int64)*1048576_int64
      slab_bytes = min(MAX_SLAB_BYTES, queue_limit)
   end subroutine io_configure

   subroutine io_client_open(stream, schema, decomp, lane)
      !! Have a server create the file `schema` describes. The dimension lengths are those of the
      !! whole domain. Collective over the compute ranks.
      type(io_stream_t), intent(out) :: stream
      type(io_schema_t), intent(in) :: schema
      type(decomp_t), intent(in) :: decomp
      integer, intent(in) :: lane
         !! `IO_LANE_*`.
      integer, allocatable :: servers(:)
      integer(int32), allocatable :: msg(:)

      servers = comm_env_io_server_ranks()
      last_stream_id = last_stream_id + 1
      stream%id = last_stream_id
      stream%server = servers(modulo(lane, size(servers)) + 1)
      stream%tile = tile_of(decomp)
      stream%schema = schema
      stream%is_open = .true.

      call send_command(stream%server, [OP_OPEN, stream%id, 0, 0, 0])
      if (comm_env_compute_rank() == 0) then
         call schema%pack(msg)
         call send_ints(msg, stream%server, TAG_SCHEMA)
      end if
      call send_ints(stream%tile%to_ints(), stream%server, TAG_DATA)
   end subroutine io_client_open

   subroutine io_client_put_2d(stream, ivar, rec, field, shift)
      !! `io_client_put_3d` for a field without levels.
      type(io_stream_t), intent(in) :: stream
      integer, intent(in) :: ivar, rec
      real(wp), contiguous, intent(in) :: field(:, :)
      integer, intent(in) :: shift

      call put_field(stream, ivar, rec, field, size(field, 1), size(field, 2), 1, shift)
   end subroutine io_client_put_2d

   subroutine io_client_put_3d(stream, ivar, rec, field, shift)
      !! Send this rank's part of variable `ivar` at record `rec` (0: no record dimension).
      !! Collective over the compute ranks.
      type(io_stream_t), intent(in) :: stream
      integer, intent(in) :: ivar, rec
      real(wp), contiguous, intent(in) :: field(:, :, :)
         !! The local array, ghosts included.
      integer, intent(in) :: shift
         !! Cells of `field` on each side of a split dimension that the file does not have: the
         !! ghost width when the file holds physical cells only, 0 when it holds the ghosts too.

      call put_field(stream, ivar, rec, field, size(field, 1), size(field, 2), size(field, 3), shift)
   end subroutine io_client_put_3d

   subroutine put_field(stream, ivar, rec, field, n1, n2, n3, shift)
      !! Body of `io_client_put`: copy the part slab by slab and post it.
      type(io_stream_t), intent(in) :: stream
      integer, intent(in) :: ivar, rec, n1, n2, n3
      real(wp), intent(in) :: field(n1, n2, n3)
      integer, intent(in) :: shift
      integer, dimension(MAX_FIELD_DIMS) :: start, count, lo, n_file
      integer :: d, k0, nk, step, i, j, k, m
      type(pending_t), pointer :: p

      call send_command(stream%server, [OP_PUT, stream%id, ivar, rec, 0])
      associate (v => stream%schema%vars(ivar))
         if (.not. io_tile_holds(stream%tile, v%holder)) return
         call field_window(stream%schema, ivar, stream%tile, start, count, n_file)
         lo = start
         do d = 1, field_rank(stream%schema, ivar)
            associate (a => stream%schema%axes(v%axes(d)))
               if (a%split == IO_AXIS_FIXED) cycle
               lo(d) = start(d) + shift + 1 - merge(stream%tile%i_start, stream%tile%j_start, a%split == IO_AXIS_X)
            end associate
         end do
         if (any(lo < 1) .or. any(lo + count - 1 > [n1, n2, n3])) then
            error stop "io_client_put: the field does not cover this rank's part of the file"
         end if

         step = slab_levels(n_file, v%xtype)
         call trace('cli put ivar step n3', ivar, step, n_file(3))
         do k0 = 1, n_file(3), step
            nk = min(step, n_file(3) - k0 + 1)
            allocate (p)
            m = 0
            if (v%xtype == NC_R4) then
               allocate (p%r4(count(1)*count(2)*nk))
               do k = k0, k0 + nk - 1
                  do j = lo(2), lo(2) + count(2) - 1
                     do i = lo(1), lo(1) + count(1) - 1
                        m = m + 1
                        p%r4(m) = real(field(i, j, k), real32)
                     end do
                  end do
               end do
            else
               allocate (p%r8(count(1)*count(2)*nk))
               do k = k0, k0 + nk - 1
                  do j = lo(2), lo(2) + count(2) - 1
                     do i = lo(1), lo(1) + count(1) - 1
                        m = m + 1
                        p%r8(m) = real(field(i, j, k), real64)
                     end do
                  end do
               end do
            end if
            call post(p, stream%server, TAG_DATA)
         end do
      end associate
   end subroutine put_field

   subroutine io_client_put_values(stream, ivar, rec, values)
      !! Send values every rank knows (a time, a global sum, a counter): compute rank 0's are
      !! written, `size(values)` of them from record `rec` on (0: a variable without records).
      !! Collective over the compute ranks.
      type(io_stream_t), intent(in) :: stream
      integer, intent(in) :: ivar, rec
      real(real64), intent(in) :: values(:)
      type(pending_t), pointer :: p

      if (comm_env_compute_rank() /= 0) return
      call send_command(stream%server, [OP_PUT_VALUES, stream%id, ivar, rec, size(values)])
      allocate (p)
      p%r8 = values
      call post(p, stream%server, TAG_DATA)
   end subroutine io_client_put_values

   subroutine io_client_close(stream)
      !! Have the server close the file, and rename it when the schema says so, once everything sent
      !! before is written. Returns at once. Collective over the compute ranks.
      type(io_stream_t), intent(inout) :: stream

      if (.not. stream%is_open) return
      call send_command(stream%server, [OP_CLOSE, stream%id, 0, 0, 0])
      stream%is_open = .false.
   end subroutine io_client_close

   subroutine io_client_finish()
      !! Wait until every field has left this rank, then stop the servers. Call once, after the last
      !! output and before MPI is finalised. No-op without a server.
      integer, allocatable :: servers(:)
      integer :: i

      if (.not. io_client_active()) return
      servers = comm_env_io_server_ranks()
      call trace('cli finish')
      do i = 1, size(servers)
         call send_command(servers(i), [OP_STOP, 0, 0, 0, 0])
      end do
      do while (associated(queue_head))
         call retire_oldest()
      end do
      call trace('cli finished')
   end subroutine io_client_finish

   pure function tile_of(decomp) result(tile)
      !! The tile of the rank `decomp` belongs to.
      type(decomp_t), intent(in) :: decomp
      type(io_tile_t) :: tile

      tile%nx_global = decomp%nx_global
      tile%ny_global = decomp%ny_global
      tile%i_start = decomp%i_start
      tile%j_start = decomp%j_start
      tile%nx_local = decomp%nx_local
      tile%ny_local = decomp%ny_local
      tile%has_west = decomp%has_west
      tile%has_east = decomp%has_east
      tile%has_south = decomp%has_south
      tile%has_north = decomp%has_north
   end function tile_of

   subroutine send_command(server, command)
      !! Compute rank 0 speaks for all of them.
      integer, intent(in) :: server
      integer(int32), intent(in) :: command(COMMAND_INTS)

      if (comm_env_compute_rank() == 0) call send_ints(command, server, TAG_COMMAND)
   end subroutine send_command

   subroutine send_ints(values, server, tag)
      integer(int32), intent(in) :: values(:)
      integer, intent(in) :: server, tag
      type(pending_t), pointer :: p

      allocate (p)
      p%ints = values
      call post(p, server, tag)
   end subroutine send_ints

   subroutine post(p, server, tag)
      !! Start sending `p` and queue it, after making room under the limit.
      type(pending_t), pointer, intent(in) :: p
      integer, intent(in) :: server, tag
      type(comm_t) :: comm
      logical :: done

      comm = comm_env_io_comm()
      if (allocated(p%ints)) then
         p%bytes = 4_int64*size(p%ints, kind=int64)
      else if (allocated(p%r4)) then
         p%bytes = 4_int64*size(p%r4, kind=int64)
      else
         p%bytes = 8_int64*size(p%r8, kind=int64)
      end if
      do while (associated(queue_head))
         call test(queue_head%request, done)
         if (.not. done .and. queue_bytes + p%bytes <= queue_limit) exit
         call retire_oldest()
      end do

      if (allocated(p%ints)) then
         call isend(comm, p%ints, server, tag, p%request)
      else if (allocated(p%r4)) then
         call isend(comm, p%r4, server, tag, p%request)
      else
         call isend(comm, p%r8, server, tag, p%request)
      end if
      if (associated(queue_tail)) then
         queue_tail%next => p
      else
         queue_head => p
      end if
      queue_tail => p
      queue_bytes = queue_bytes + p%bytes
   end subroutine post

   subroutine retire_oldest()
      !! Wait for the oldest message and free its copy.
      type(pending_t), pointer :: p

      p => queue_head
      if (.not. p%request%is_null()) call wait(p%request)
      queue_head => p%next
      if (.not. associated(queue_head)) queue_tail => null()
      queue_bytes = queue_bytes - p%bytes
      deallocate (p)
   end subroutine retire_oldest

   ! ================================ geometry, both sides ================================

   pure function field_rank(schema, ivar) result(n)
      !! Dimensions of variable `ivar` without the record dimension.
      type(io_schema_t), intent(in) :: schema
      integer, intent(in) :: ivar
      integer :: n

      n = schema%vars(ivar)%ndims
      if (n > 0) then
         if (schema%axes(schema%vars(ivar)%axes(n))%n == 0) n = n - 1
      end if
   end function field_rank

   pure subroutine field_window(schema, ivar, tile, start, count, n_file)
      !! The part of variable `ivar` the rank of `tile` supplies, and the extents of the variable;
      !! dimensions the variable does not have count 1.
      type(io_schema_t), intent(in) :: schema
      integer, intent(in) :: ivar
      type(io_tile_t), intent(in) :: tile
      integer, dimension(MAX_FIELD_DIMS), intent(out) :: start, count, n_file
      integer :: d

      start = 1
      count = 1
      n_file = 1
      do d = 1, field_rank(schema, ivar)
         associate (a => schema%axes(schema%vars(ivar)%axes(d)))
            call io_axis_window(a, tile, start(d), count(d))
            n_file(d) = a%n
         end associate
      end do
   end subroutine field_window

   function slab_levels(n_file, xtype) result(n)
      !! Levels gathered at once.
      integer, intent(in) :: n_file(MAX_FIELD_DIMS)
      integer, intent(in) :: xtype
      integer :: n
      integer(int64) :: level_bytes

      level_bytes = int(n_file(1), int64)*int(n_file(2), int64)*merge(4_int64, 8_int64, xtype == NC_R4)
      n = int(min(int(n_file(3), int64), max(1_int64, slab_bytes/level_bytes)))
   end function slab_levels

   ! ================================ server ranks ================================

   subroutine io_server_run()
      !! Serve the compute ranks until they stop this server.
      type(server_file_t), allocatable :: files(:)
      integer, allocatable :: ranks(:)
      integer(int32) :: command(COMMAND_INTS)
      type(comm_t) :: comm
      type(MPI_Status) :: status
      type(timer_type) :: timer
      integer(int64) :: bytes
      integer :: k, n_fields
      real(wp) :: busy
      logical :: pending

      comm = comm_env_io_comm()
      ranks = comm_env_compute_world_ranks()
#ifdef FIX_FILES
      allocate (files(16))
#else
      allocate (files(0))
#endif
      bytes = 0_int64
      n_fields = 0
      busy = 0.0_wp
      call logger%info("I/O server on rank "//to_string(comm_env_rank())//" serves "// &
                       to_string(size(ranks))//" compute ranks")
      do
         ! Records survive an abort of the job once they are synced. Do it when there is nothing
         ! else to do, so a burst of fields costs one sync.
         call iprobe(comm, ranks(1), TAG_COMMAND, pending, status)
         if (.not. pending) call sync_files(files)

         call comm_recv_integer_array_n(comm, command, COMMAND_INTS, ranks(1), TAG_COMMAND)
         call trace('srv cmd', int(command(1)), int(command(3)), int(command(4)))
         if (command(1) == OP_STOP) exit
         call timer%start()
         if (command(1) == OP_OPEN) then
            call server_open(files, command(2), comm, ranks)
         else
            k = findloc(files%id, command(2), dim=1)
            if (k == 0) call server_fail("a command for a file that is not open")
            select case (command(1))
            case (OP_PUT)
               call server_put(files(k), command(3), command(4), comm, ranks, bytes)
               n_fields = n_fields + 1
            case (OP_PUT_VALUES)
               call server_put_values(files(k), command(3), command(4), command(5), comm, ranks(1))
            case (OP_CLOSE)
               call server_close(files(k))
            case default
               call server_fail("an unknown command")
            end select
         end if
         call timer%stop()
         busy = busy + real(timer%get_elapsed_time(), wp)
      end do

      do k = 1, size(files)
         if (files(k)%id /= 0) call server_close(files(k))
      end do
      call logger%info("I/O server on rank "//to_string(comm_env_rank())//" wrote "//to_string(n_fields)// &
                       " fields, "//to_string(real(bytes, wp)/MIB)//" MiB, busy "//to_string(busy)//" s")
   end subroutine io_server_run

   subroutine server_open(files, id, comm, ranks)
      !! Receive a schema and the tiles, and create the file.
      type(server_file_t), allocatable, intent(inout) :: files(:)
      integer, intent(in) :: id
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: ranks(:)
      type(server_file_t), allocatable :: grown(:)
      integer(int32), allocatable :: msg(:)
      integer(int32) :: tile_ints(IO_TILE_INTS)
      integer, allocatable :: dimids(:)
      type(MPI_Status) :: status
      integer :: k, r, ierr

      k = findloc(files%id, 0, dim=1)
      if (k == 0) then
         k = size(files) + 1
         allocate (grown(k))
         grown(1:k - 1) = files
         call trace('srv grown')
         call move_alloc(grown, files)
         call trace('srv moved')
      end if
      associate (f => files(k))
         call recv(comm, msg, ranks(1), TAG_SCHEMA, status)
         call trace('srv schema', size(msg))
         call io_schema_unpack(msg, f%schema)
         call trace('srv unpacked', f%schema%n_axes, f%schema%n_vars, f%schema%n_atts)
         if (allocated(f%tiles)) deallocate (f%tiles)
         allocate (f%tiles(size(ranks)))
         do r = 1, size(ranks)
            call comm_recv_integer_array_n(comm, tile_ints, IO_TILE_INTS, ranks(r), TAG_DATA)
            call f%tiles(r)%from_ints(tile_ints)
         end do
         call trace('srv tiles')
         call nc_create_from_schema(f%schema, f%ncid, dimids, f%varids, ierr)
         call trace('srv created', ierr)
         if (ierr /= 0) call server_fail("cannot create "//trim(f%schema%filename))
         f%id = id
         f%dirty = .false.
         call logger%info("I/O server writes "//trim(merge(f%schema%final_name, f%schema%filename, &
                                                           len_trim(f%schema%final_name) > 0)))
      end associate
   end subroutine server_open

   subroutine server_put(f, ivar, rec, comm, ranks, bytes)
      !! Gather one field slab by slab and write it.
      type(server_file_t), intent(inout) :: f
      integer, intent(in) :: ivar, rec
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: ranks(:)
      integer(int64), intent(inout) :: bytes
         !! Running total of the bytes written.
      real(real32), allocatable :: slab4(:, :, :), tile4(:)
      real(real64), allocatable :: slab8(:, :, :), tile8(:)
      integer, dimension(MAX_FIELD_DIMS) :: start, count, n_file
      integer, dimension(MAX_FIELD_DIMS + 1) :: at, n_at
      integer :: r, k0, nk, step, nd, n, status, ierr, i, j, k, m
      logical :: single

      single = f%schema%vars(ivar)%xtype == NC_R4
      call field_window(f%schema, ivar, f%tiles(1), start, count, n_file)
      step = slab_levels(n_file, f%schema%vars(ivar)%xtype)
      nd = field_rank(f%schema, ivar)
      call trace('srv put step n3 nd', step, n_file(3), nd)
      at = 1
      n_at = 1
#ifdef FIX_TILE
      n = 0
      do r = 1, size(ranks)
         call field_window(f%schema, ivar, f%tiles(r), start, count, n_file)
         n = max(n, count(1)*count(2)*step)
      end do
      if (single) then
         allocate (tile4(n))
      else
         allocate (tile8(n))
      end if
#endif
#ifdef FIX_SLAB
      if (single) then
         allocate (slab4(n_file(1), n_file(2), step))
      else
         allocate (slab8(n_file(1), n_file(2), step))
      end if
#endif
      do k0 = 1, n_file(3), step
         nk = min(step, n_file(3) - k0 + 1)
#ifndef FIX_SLAB
         if (single) then
            allocate (slab4(n_file(1), n_file(2), nk))
         else
            allocate (slab8(n_file(1), n_file(2), nk))
         end if
#endif
         do r = 1, size(ranks)
            if (.not. io_tile_holds(f%tiles(r), f%schema%vars(ivar)%holder)) cycle
            call field_window(f%schema, ivar, f%tiles(r), start, count, n_file)
            n = count(1)*count(2)*nk
            if (single) then
#ifndef FIX_TILE
               if (allocated(tile4)) then
                  if (size(tile4) < n) deallocate (tile4)
               end if
               if (.not. allocated(tile4)) allocate (tile4(n))
#endif
               call comm_recv_real_sp_array_n(comm, tile4, n, ranks(r), TAG_DATA)
               m = 0
               do k = 1, nk
                  do j = start(2), start(2) + count(2) - 1
                     do i = start(1), start(1) + count(1) - 1
                        m = m + 1
                        slab4(i, j, k) = tile4(m)
                     end do
                  end do
               end do
            else
#ifndef FIX_TILE
               if (allocated(tile8)) then
                  if (size(tile8) < n) deallocate (tile8)
               end if
               if (.not. allocated(tile8)) allocate (tile8(n))
#endif
               call comm_recv_real_dp_array_n(comm, tile8, n, ranks(r), TAG_DATA)
               m = 0
               do k = 1, nk
                  do j = start(2), start(2) + count(2) - 1
                     do i = start(1), start(1) + count(1) - 1
                        m = m + 1
                        slab8(i, j, k) = tile8(m)
                     end do
                  end do
               end do
            end if
         end do

         at(3) = k0
         n_at(1:3) = [n_file(1), n_file(2), nk]
         if (rec > 0) at(nd + 1) = rec  ! the record dimension is the last one; its count stays 1
         if (single) then
            status = nf90_put_var(f%ncid, f%varids(ivar), slab4, start=at, count=n_at)
            bytes = bytes + 4_int64*size(slab4, kind=int64)
#ifndef FIX_SLAB
            deallocate (slab4)
#endif
         else
            status = nf90_put_var(f%ncid, f%varids(ivar), slab8, start=at, count=n_at)
            bytes = bytes + 8_int64*size(slab8, kind=int64)
#ifndef FIX_SLAB
            deallocate (slab8)
#endif
         end if
         call nc_check(status, "writing "//trim(f%schema%vars(ivar)%name), ierr)
         if (ierr /= 0) call server_fail("cannot write to "//trim(f%schema%filename))
      end do
      f%dirty = .true.
   end subroutine server_put

   subroutine server_put_values(f, ivar, rec, n, comm, root)
      !! Write values compute rank 0 sent.
      type(server_file_t), intent(inout) :: f
      integer, intent(in) :: ivar, rec, n, root
      type(comm_t), intent(in) :: comm
      real(real64) :: values(n)
      integer :: ierr

      call comm_recv_real_dp_array_n(comm, values, n, root, TAG_DATA)
      if (f%schema%vars(ivar)%ndims == 0) then
         call nc_check(nf90_put_var(f%ncid, f%varids(ivar), values(1)), &
                       "writing "//trim(f%schema%vars(ivar)%name), ierr)
      else
         call nc_check(nf90_put_var(f%ncid, f%varids(ivar), values, start=[max(1, rec)], count=[n]), &
                       "writing "//trim(f%schema%vars(ivar)%name), ierr)
      end if
      if (ierr /= 0) call server_fail("cannot write to "//trim(f%schema%filename))
      f%dirty = .true.
   end subroutine server_put_values

   subroutine sync_files(files)
      !! Flush the files written to since their last sync.
      type(server_file_t), intent(inout) :: files(:)
      integer :: k, ierr

      do k = 1, size(files)
         if (files(k)%id == 0 .or. .not. files(k)%dirty) cycle
         call nc_check(nf90_sync(files(k)%ncid), "syncing "//trim(files(k)%schema%filename), ierr)
         if (ierr /= 0) call server_fail("cannot sync "//trim(files(k)%schema%filename))
         files(k)%dirty = .false.
      end do
   end subroutine sync_files

   subroutine server_close(f)
      !! Close the file, give it its final name and free the slot.
      type(server_file_t), intent(inout) :: f
      integer :: ierr

      call nc_close(f%ncid, ierr=ierr)
      if (ierr /= 0) call server_fail("cannot close "//trim(f%schema%filename))
      if (len_trim(f%schema%final_name) > 0) then
         if (rename_file(trim(f%schema%filename), trim(f%schema%final_name)) /= 0) then
            call server_fail("cannot rename "//trim(f%schema%filename)//" to "//trim(f%schema%final_name))
         end if
      end if
      f%id = 0
      f%ncid = -1
      f%dirty = .false.
   end subroutine server_close

   subroutine server_fail(what)
      !! The compute ranks have moved on and cannot be told, so a failed write ends the job.
      character(len=*), intent(in) :: what

      call logger%error("I/O server on rank "//to_string(comm_env_rank())//": "//what)
      call comm_env_abort(1)
   end subroutine server_fail

end module rdb_io_server
