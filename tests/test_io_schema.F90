!! Unit tests of `rdb_io_schema`: the message form of an output file's description, and the part of
!! a dimension each rank supplies.
!!
!! Cases:
!!   * `pack` then `io_schema_unpack` gives back every axis, variable and attribute, in order, past
!!     the first growth of each list.
!!   * The windows of all ranks of uneven decompositions cover each point of a split dimension once,
!!     ghosts and the closing face included.
!!   * An edge-held variable belongs to the ranks on that edge only.
module test_io_schema
   use, intrinsic :: iso_fortran_env, only: int32, real64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_io_schema, only: io_schema_t, io_axis_t, io_tile_t, io_schema_unpack, io_axis_window, io_tile_holds, &
                            IO_AXIS_X, IO_AXIS_Y, IO_HOLD_ALL, IO_HOLD_WEST, IO_HOLD_EAST, &
                            IO_HOLD_SOUTH, IO_HOLD_NORTH
   implicit none
   private

   public :: collect_io_schema_tests

contains

   subroutine collect_io_schema_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("pack_round_trip", test_pack_round_trip), &
                  new_unittest("windows_partition_axis", test_windows_partition_axis), &
                  new_unittest("tile_round_trip_and_edges", test_tile_round_trip_and_edges) &
                  ]
   end subroutine collect_io_schema_tests

   subroutine test_pack_round_trip(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N = 70
      type(io_schema_t) :: a, b
      integer(int32), allocatable :: msg(:)
      character(len=16) :: name
      integer :: i, ax, iv
      logical :: ok

      a%filename = "out/x.nc.tmp"
      a%final_name = "out/x.nc"
      call a%att_text(0, "title", "a file")
      do i = 1, N
         write (name, "(A,I0)") "d", i
         call a%add_axis(trim(name), 10*i, ax, split=modulo(i, 3), pad_lo=i, pad_hi=i + 1)
         call a%add_var("v"//trim(name), i, [ax, 1], iv, deflate=modulo(i, 10), holder=modulo(i, 5))
         call a%att_real(iv, "_FillValue", 0.1_wp*i)
         call a%att_int(iv, "level", i)
      end do

      call a%add_var("scalar", N, index=iv)

      call a%pack(msg)
      call io_schema_unpack(msg, b)

      ok = b%filename == a%filename .and. b%final_name == a%final_name .and. b%n_axes == N .and. &
           b%n_vars == N + 1 .and. b%vars(N + 1)%ndims == 0 .and. b%n_atts == 2*N + 1 .and. b%n_items == a%n_items
      call check(error, ok, "names or counts changed")
      if (allocated(error)) return
      call check(error, all(b%items(:, 1:b%n_items) == a%items(:, 1:a%n_items)), "definition order changed")
      if (allocated(error)) return
      do i = 1, N
         associate (p => a%axes(i), q => b%axes(i))
            ok = ok .and. p%name == q%name .and. p%n == q%n .and. p%split == q%split .and. &
                 p%pad_lo == q%pad_lo .and. p%pad_hi == q%pad_hi
         end associate
         associate (p => a%vars(i), q => b%vars(i))
            ok = ok .and. p%name == q%name .and. p%xtype == q%xtype .and. p%ndims == q%ndims .and. &
                 all(p%axes == q%axes) .and. p%deflate == q%deflate .and. p%holder == q%holder
         end associate
      end do
      call check(error, ok, "an axis or a variable changed")
      if (allocated(error)) return
      do i = 1, a%n_atts
         associate (p => a%atts(i), q => b%atts(i))
            ok = ok .and. p%name == q%name .and. p%ivar == q%ivar .and. p%kind == q%kind .and. &
                 p%text == q%text .and. p%ival == q%ival .and. &
                 all(transfer(p%rval, [0_int32]) == transfer(q%rval, [0_int32]))
         end associate
      end do
      call check(error, ok, "an attribute changed")
   end subroutine test_pack_round_trip

   subroutine test_windows_partition_axis(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: WIDTHS(3) = [5, 9, 4]
      integer, parameter :: PAD_LO(4) = [0, 0, 3, 3]
      integer, parameter :: PAD_HI(4) = [0, 1, 3, 4]
      type(io_axis_t) :: axis
      type(io_tile_t) :: tile
      integer, allocatable :: seen(:)
      integer :: c, d, r, start, count, first

      do d = IO_AXIS_X, IO_AXIS_Y
         do c = 1, size(PAD_LO)
            axis%split = d
            axis%pad_lo = PAD_LO(c)
            axis%pad_hi = PAD_HI(c)
            axis%n = sum(WIDTHS) + PAD_LO(c) + PAD_HI(c)
            allocate (seen(axis%n), source=0)
            first = 1
            do r = 1, size(WIDTHS)
               tile = io_tile_t(nx_global=sum(WIDTHS), ny_global=sum(WIDTHS), i_start=first, j_start=first, &
                                nx_local=WIDTHS(r), ny_local=WIDTHS(r), has_west=r == 1, has_south=r == 1, &
                                has_east=r == size(WIDTHS), has_north=r == size(WIDTHS))
               call io_axis_window(axis, tile, start, count)
               seen(start:start + count - 1) = seen(start:start + count - 1) + 1
               first = first + WIDTHS(r)
            end do
            call check(error, all(seen == 1), "a point of the file has no writer, or two")
            if (allocated(error)) return
            deallocate (seen)
         end do
      end do
   end subroutine test_windows_partition_axis

   subroutine test_tile_round_trip_and_edges(error)
      type(error_type), allocatable, intent(out) :: error
      type(io_tile_t) :: a, b
      logical :: held(5)

      a = io_tile_t(nx_global=40, ny_global=30, i_start=21, j_start=1, nx_local=20, ny_local=15, &
                    has_west=.false., has_east=.true., has_south=.true., has_north=.false.)
      call b%from_ints(a%to_ints())
      call check(error, all(a%to_ints() == b%to_ints()), "a tile changed in its message form")
      if (allocated(error)) return
      held = [io_tile_holds(b, IO_HOLD_ALL), io_tile_holds(b, IO_HOLD_WEST), io_tile_holds(b, IO_HOLD_EAST), &
              io_tile_holds(b, IO_HOLD_SOUTH), io_tile_holds(b, IO_HOLD_NORTH)]
      call check(error, all(held .eqv. [.true., .false., .true., .true., .false.]), "wrong holders")
   end subroutine test_tile_round_trip_and_edges

end module test_io_schema
