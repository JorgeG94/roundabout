!! Description of one output file (dimensions, variables, attributes) apart from the NetCDF library.
module rdb_io_schema
   !! `io_schema_t` lists what a file holds, in definition order.  The writers of the diagnostics
   !! and of the restarts build one and hand it either to `nc_create_from_schema` (the file is written
   !! by this process) or to the I/O server (`rdb_io_server`), which rebuilds it from the integer
   !! message of `pack` and creates the file on its own rank.
   !!
   !! A dimension may be split over the ranks.  `io_axis_window` gives the part of such a dimension
   !! one rank supplies.  Those parts never overlap and cover the dimension, so every element of a
   !! file has exactly one writer.
   use, intrinsic :: iso_fortran_env, only: int32, real64
   use rdb_constants, only: wp
   implicit none
   private

   public :: io_schema_t, io_axis_t, io_var_t, io_att_t, io_tile_t, io_stream_t
   public :: io_schema_unpack
   public :: io_axis_window
   public :: io_tile_holds
   public :: IO_AXIS_FIXED, IO_AXIS_X, IO_AXIS_Y
   public :: IO_HOLD_ALL, IO_HOLD_WEST, IO_HOLD_EAST, IO_HOLD_SOUTH, IO_HOLD_NORTH
   public :: IO_ITEM_AXIS, IO_ITEM_VAR, IO_ATT_TEXT, IO_ATT_INT
   public :: IO_MAX_VAR_DIMS, IO_TILE_INTS

   integer, parameter :: IO_NAME_LEN = 96
      !! Longest dimension, variable or attribute name.
   integer, parameter :: IO_TEXT_LEN = 256
      !! Longest text attribute.
   integer, parameter :: IO_MAX_VAR_DIMS = 4
      !! Most dimensions of one variable, record dimension included.

   integer, parameter :: IO_AXIS_FIXED = 0
      !! Every rank holds the whole dimension (layers, levels, a per-rank file's own cells).
   integer, parameter :: IO_AXIS_X = 1
      !! Split over the ranks in x.
   integer, parameter :: IO_AXIS_Y = 2
      !! Split over the ranks in y.

   integer, parameter :: IO_HOLD_ALL = 0
      !! Every rank holds a tile of the variable.
   integer, parameter :: IO_HOLD_WEST = 1
      !! Only the ranks on the west edge of the domain do (likewise the three below).
   integer, parameter :: IO_HOLD_EAST = 2
   integer, parameter :: IO_HOLD_SOUTH = 3
   integer, parameter :: IO_HOLD_NORTH = 4

   integer, parameter :: IO_ATT_TEXT = 1, IO_ATT_INT = 2, IO_ATT_REAL = 3
      !! Kinds of attribute value.
   integer, parameter :: IO_ITEM_AXIS = 1, IO_ITEM_VAR = 2, IO_ITEM_ATT = 3
      !! Kinds of definition.
   integer, parameter :: GROW = 32

   integer, parameter :: IO_TILE_INTS = 10
      !! Integers in the message form of `io_tile_t`.

   type :: io_tile_t
      !! The place of one rank in the decomposition.
      integer :: nx_global = 0, ny_global = 0
         !! Physical cells of the whole domain.
      integer :: i_start = 1, j_start = 1
         !! Global index of the first physical cell of the rank.
      integer :: nx_local = 0, ny_local = 0
         !! Physical cells of the rank.
      logical :: has_west = .true., has_east = .true., has_south = .true., has_north = .true.
         !! The rank touches that edge of the domain.
   contains
      procedure, non_overridable :: to_ints => tile_to_ints
      procedure, non_overridable :: from_ints => tile_from_ints
   end type io_tile_t

   type :: io_axis_t
      !! One dimension of the file.
      character(len=IO_NAME_LEN) :: name = ""
      integer :: n = 0
         !! Length in the file, `pad_lo` and `pad_hi` included; 0 for the record (unlimited) dimension.
      integer :: split = IO_AXIS_FIXED
         !! `IO_AXIS_*`.
      integer :: pad_lo = 0
         !! Points before the first physical cell of the domain (its ghost cells).
      integer :: pad_hi = 0
         !! Points after the last one (ghost cells, and the closing face of a face field).
   end type io_axis_t

   type :: io_var_t
      !! One variable of the file.
      character(len=IO_NAME_LEN) :: name = ""
      integer :: xtype = 0
         !! NetCDF element type (`NC_WP`, `NC_R4`, ...); opaque here, this module is NetCDF-free.
      integer :: ndims = 0
      integer :: axes(IO_MAX_VAR_DIMS) = 0
         !! Indices into `io_schema_t%axes`, fastest first.
      integer :: deflate = 0
         !! Compression level, 0 for none.
      integer :: holder = IO_HOLD_ALL
         !! `IO_HOLD_*`: the ranks that supply it.
   end type io_var_t

   type :: io_att_t
      integer :: ivar = 0
         !! Index into `io_schema_t%vars`, 0 for a global attribute.
      character(len=IO_NAME_LEN) :: name = ""
      integer :: kind = 0
         !! `IO_ATT_*`.
      character(len=IO_TEXT_LEN) :: text = ""
      integer :: ival = 0
      real(real64) :: rval = 0.0_real64
   end type io_att_t

   type :: io_schema_t
      !! One file: its path and everything defined in it, in the order it was added.
      character(len=512) :: filename = ""
         !! Path the file is created at.
      character(len=512) :: final_name = ""
         !! Path it is renamed to when it is closed; blank keeps `filename`.
      integer :: n_axes = 0, n_vars = 0, n_atts = 0, n_items = 0
      type(io_axis_t), allocatable :: axes(:)
      type(io_var_t), allocatable :: vars(:)
      type(io_att_t), allocatable :: atts(:)
      integer, allocatable :: items(:, :)
         !! `(1, i)` the kind (`IO_ITEM_*`) and `(2, i)` the index of definition `i`.
   contains
      procedure, non_overridable :: add_axis => schema_add_axis
      procedure, non_overridable :: add_var => schema_add_var
      procedure, non_overridable :: att_text => schema_att_text
      procedure, non_overridable :: att_int => schema_att_int
      procedure, non_overridable :: att_real => schema_att_real
      procedure, non_overridable :: pack => schema_pack
   end type io_schema_t

   type :: io_stream_t
      !! One file of the I/O server as the compute ranks see it. `rdb_io_server` opens, feeds and
      !! closes it; the type is here so NetCDF-free modules can hold one.
      logical :: is_open = .false.
      integer :: id = 0
      integer :: server = -1
         !! World rank of the server that writes it.
      type(io_tile_t) :: tile
      type(io_schema_t) :: schema
   end type io_stream_t

contains

   ! ---- Tiles ----

   pure function tile_to_ints(this) result(v)
      class(io_tile_t), intent(in) :: this
      integer(int32) :: v(IO_TILE_INTS)

      v = [this%nx_global, this%ny_global, this%i_start, this%j_start, this%nx_local, this%ny_local, &
           merge(1, 0, this%has_west), merge(1, 0, this%has_east), &
           merge(1, 0, this%has_south), merge(1, 0, this%has_north)]
   end function tile_to_ints

   subroutine tile_from_ints(this, v)
      class(io_tile_t), intent(out) :: this
      integer(int32), intent(in) :: v(IO_TILE_INTS)

      this%nx_global = v(1)
      this%ny_global = v(2)
      this%i_start = v(3)
      this%j_start = v(4)
      this%nx_local = v(5)
      this%ny_local = v(6)
      this%has_west = v(7) == 1
      this%has_east = v(8) == 1
      this%has_south = v(9) == 1
      this%has_north = v(10) == 1
   end subroutine tile_from_ints

   pure function io_tile_holds(tile, holder) result(holds)
      !! Whether the rank of `tile` supplies a variable with this `holder`.
      type(io_tile_t), intent(in) :: tile
      integer, intent(in) :: holder
      logical :: holds

      select case (holder)
      case (IO_HOLD_WEST)
         holds = tile%has_west
      case (IO_HOLD_EAST)
         holds = tile%has_east
      case (IO_HOLD_SOUTH)
         holds = tile%has_south
      case (IO_HOLD_NORTH)
         holds = tile%has_north
      case default
         holds = .true.
      end select
   end function io_tile_holds

   pure subroutine io_axis_window(axis, tile, start, count)
      !! The points `start .. start + count - 1` of the file dimension `axis` that the rank of `tile`
      !! supplies: its physical cells, plus the points outside the domain when it touches that edge.
      !! Seam ghosts are left to the neighbour that owns them.
      type(io_axis_t), intent(in) :: axis
      type(io_tile_t), intent(in) :: tile
      integer, intent(out) :: start
         !! First point, 1-based in the file.
      integer, intent(out) :: count
      integer :: last

      select case (axis%split)
      case (IO_AXIS_X)
         start = tile%i_start + axis%pad_lo
         last = start + tile%nx_local - 1
         if (tile%has_west) start = 1
         if (tile%has_east) last = tile%nx_global + axis%pad_lo + axis%pad_hi
         count = last - start + 1
      case (IO_AXIS_Y)
         start = tile%j_start + axis%pad_lo
         last = start + tile%ny_local - 1
         if (tile%has_south) start = 1
         if (tile%has_north) last = tile%ny_global + axis%pad_lo + axis%pad_hi
         count = last - start + 1
      case default
         start = 1
         count = axis%n
      end select
   end subroutine io_axis_window

   ! ---- Building ----

   subroutine schema_add_axis(this, name, n, index, split, pad_lo, pad_hi)
      !! Add a dimension of length `n` (0: the record dimension).
      class(io_schema_t), intent(inout) :: this
      character(len=*), intent(in) :: name
      integer, intent(in) :: n
      integer, intent(out) :: index
         !! Its index, for `add_var`.
      integer, intent(in), optional :: split, pad_lo, pad_hi
         !! See `io_axis_t`.
      type(io_axis_t), allocatable :: grown(:)

      if (.not. allocated(this%axes)) allocate (this%axes(GROW))
      if (this%n_axes == size(this%axes)) then
         allocate (grown(2*this%n_axes))
         grown(1:this%n_axes) = this%axes
         call move_alloc(grown, this%axes)
      end if
      this%n_axes = this%n_axes + 1
      index = this%n_axes
      this%axes(index)%name = fitted(name, IO_NAME_LEN)
      this%axes(index)%n = n
      if (present(split)) this%axes(index)%split = split
      if (present(pad_lo)) this%axes(index)%pad_lo = pad_lo
      if (present(pad_hi)) this%axes(index)%pad_hi = pad_hi
      call add_item(this, IO_ITEM_AXIS, index)
   end subroutine schema_add_axis

   subroutine schema_add_var(this, name, xtype, axes, index, deflate, holder)
      !! Add a variable over the dimensions `axes`.
      class(io_schema_t), intent(inout) :: this
      character(len=*), intent(in) :: name
      integer, intent(in) :: xtype
      integer, intent(in), optional :: axes(:)
         !! Indices from `add_axis`, fastest first, the record dimension last. Absent: a scalar.
      integer, intent(out) :: index
         !! Its index, for the attributes and the writes.
      integer, intent(in), optional :: deflate, holder
         !! See `io_var_t`.
      type(io_var_t), allocatable :: grown(:)

      if (.not. allocated(this%vars)) allocate (this%vars(GROW))
      if (this%n_vars == size(this%vars)) then
         allocate (grown(2*this%n_vars))
         grown(1:this%n_vars) = this%vars
         call move_alloc(grown, this%vars)
      end if
      this%n_vars = this%n_vars + 1
      index = this%n_vars
      this%vars(index)%name = fitted(name, IO_NAME_LEN)
      this%vars(index)%xtype = xtype
      if (present(axes)) then
         this%vars(index)%ndims = size(axes)
         this%vars(index)%axes(1:size(axes)) = axes
      end if
      if (present(deflate)) this%vars(index)%deflate = deflate
      if (present(holder)) this%vars(index)%holder = holder
      call add_item(this, IO_ITEM_VAR, index)
   end subroutine schema_add_var

   subroutine schema_att_text(this, ivar, name, value)
      !! Add a text attribute to variable `ivar` (0: a global one).
      class(io_schema_t), intent(inout) :: this
      integer, intent(in) :: ivar
      character(len=*), intent(in) :: name, value

      call new_att(this, ivar, name, IO_ATT_TEXT)
      this%atts(this%n_atts)%text = fitted(value, IO_TEXT_LEN)
   end subroutine schema_att_text

   subroutine schema_att_int(this, ivar, name, value)
      !! Add an integer attribute to variable `ivar` (0: a global one).
      class(io_schema_t), intent(inout) :: this
      integer, intent(in) :: ivar
      character(len=*), intent(in) :: name
      integer, intent(in) :: value

      call new_att(this, ivar, name, IO_ATT_INT)
      this%atts(this%n_atts)%ival = value
   end subroutine schema_att_int

   subroutine schema_att_real(this, ivar, name, value)
      !! Add a real attribute to variable `ivar`, stored in the element type of the variable (NetCDF
      !! refuses a `_FillValue` of another type).
      class(io_schema_t), intent(inout) :: this
      integer, intent(in) :: ivar
      character(len=*), intent(in) :: name
      real(wp), intent(in) :: value

      call new_att(this, ivar, name, IO_ATT_REAL)
      this%atts(this%n_atts)%rval = real(value, real64)
   end subroutine schema_att_real

   subroutine new_att(this, ivar, name, kind)
      class(io_schema_t), intent(inout) :: this
      integer, intent(in) :: ivar
      character(len=*), intent(in) :: name
      integer, intent(in) :: kind
      type(io_att_t), allocatable :: grown(:)

      if (.not. allocated(this%atts)) allocate (this%atts(GROW))
      if (this%n_atts == size(this%atts)) then
         allocate (grown(2*this%n_atts))
         grown(1:this%n_atts) = this%atts
         call move_alloc(grown, this%atts)
      end if
      this%n_atts = this%n_atts + 1
      this%atts(this%n_atts)%ivar = ivar
      this%atts(this%n_atts)%name = fitted(name, IO_NAME_LEN)
      this%atts(this%n_atts)%kind = kind
      call add_item(this, IO_ITEM_ATT, this%n_atts)
   end subroutine new_att

   subroutine add_item(this, kind, index)
      class(io_schema_t), intent(inout) :: this
      integer, intent(in) :: kind, index
      integer, allocatable :: grown(:, :)

      if (.not. allocated(this%items)) allocate (this%items(2, 4*GROW))
      if (this%n_items == size(this%items, 2)) then
         allocate (grown(2, 2*this%n_items))
         grown(:, 1:this%n_items) = this%items
         call move_alloc(grown, this%items)
      end if
      this%n_items = this%n_items + 1
      this%items(:, this%n_items) = [kind, index]
   end subroutine add_item

   function fitted(text, max_len) result(out)
      !! `text`, refused when it does not fit: a silently cut name would alias another one.
      character(len=*), intent(in) :: text
      integer, intent(in) :: max_len
      character(len=len(text)) :: out

      if (len_trim(text) > max_len) error stop "rdb_io_schema: a name or a text attribute is too long"
      out = text
   end function fitted

   ! ---- Message form ----

   subroutine schema_pack(this, msg)
      !! The schema as one integer message (`io_schema_unpack` is the inverse).
      class(io_schema_t), intent(in) :: this
      integer(int32), allocatable, intent(out) :: msg(:)
      integer, parameter :: AXIS_INTS = IO_NAME_LEN + 4
      integer, parameter :: VAR_INTS = IO_NAME_LEN + 4 + IO_MAX_VAR_DIMS
      integer, parameter :: ATT_INTS = IO_NAME_LEN + IO_TEXT_LEN + 5
      integer :: i, p

      allocate (msg(4 + 2*len(this%filename) + this%n_axes*AXIS_INTS + this%n_vars*VAR_INTS + &
                    this%n_atts*ATT_INTS + 2*this%n_items))
      p = 0
      call put_ints(msg, p, [this%n_axes, this%n_vars, this%n_atts, this%n_items])
      call put_text(msg, p, this%filename)
      call put_text(msg, p, this%final_name)
      do i = 1, this%n_axes
         associate (a => this%axes(i))
            call put_text(msg, p, a%name)
            call put_ints(msg, p, [a%n, a%split, a%pad_lo, a%pad_hi])
         end associate
      end do
      do i = 1, this%n_vars
         associate (v => this%vars(i))
            call put_text(msg, p, v%name)
            call put_ints(msg, p, [v%xtype, v%ndims, v%deflate, v%holder])
            call put_ints(msg, p, v%axes)
         end associate
      end do
      do i = 1, this%n_atts
         associate (a => this%atts(i))
            call put_text(msg, p, a%name)
            call put_text(msg, p, a%text)
            call put_ints(msg, p, [a%ivar, a%kind, a%ival])
            call put_ints(msg, p, transfer(a%rval, [0_int32]))
         end associate
      end do
      do i = 1, this%n_items
         call put_ints(msg, p, this%items(:, i))
      end do
   end subroutine schema_pack

   subroutine io_schema_unpack(msg, schema)
      !! Rebuild the schema `pack` wrote.
      integer(int32), intent(in) :: msg(:)
      type(io_schema_t), intent(out) :: schema
      integer :: i, p
      integer :: head(4), bits(2)

      p = 0
      call get_ints(msg, p, head)
      schema%n_axes = head(1)
      schema%n_vars = head(2)
      schema%n_atts = head(3)
      schema%n_items = head(4)
      allocate (schema%axes(head(1)), schema%vars(head(2)), schema%atts(head(3)), schema%items(2, head(4)))
      schema%filename = text_at(msg, p, len(schema%filename))
      p = p + len(schema%filename)
      schema%final_name = text_at(msg, p, len(schema%final_name))
      p = p + len(schema%final_name)
      do i = 1, schema%n_axes
         schema%axes(i)%name = text_at(msg, p, len(schema%axes(i)%name))
         p = p + len(schema%axes(i)%name)
         call get_ints(msg, p, head)
         schema%axes(i)%n = head(1)
         schema%axes(i)%split = head(2)
         schema%axes(i)%pad_lo = head(3)
         schema%axes(i)%pad_hi = head(4)
      end do
      do i = 1, schema%n_vars
         schema%vars(i)%name = text_at(msg, p, len(schema%vars(i)%name))
         p = p + len(schema%vars(i)%name)
         call get_ints(msg, p, head)
         schema%vars(i)%xtype = head(1)
         schema%vars(i)%ndims = head(2)
         schema%vars(i)%deflate = head(3)
         schema%vars(i)%holder = head(4)
         call get_ints(msg, p, schema%vars(i)%axes)
      end do
      do i = 1, schema%n_atts
         schema%atts(i)%name = text_at(msg, p, len(schema%atts(i)%name))
         p = p + len(schema%atts(i)%name)
         schema%atts(i)%text = text_at(msg, p, len(schema%atts(i)%text))
         p = p + len(schema%atts(i)%text)
         call get_ints(msg, p, head(1:3))
         schema%atts(i)%ivar = head(1)
         schema%atts(i)%kind = head(2)
         schema%atts(i)%ival = head(3)
         call get_ints(msg, p, bits)
         schema%atts(i)%rval = transfer(bits, 0.0_real64)
      end do
      do i = 1, schema%n_items
         call get_ints(msg, p, schema%items(:, i))
      end do
   end subroutine io_schema_unpack

   pure subroutine put_ints(msg, p, v)
      integer(int32), intent(inout) :: msg(:)
      integer, intent(inout) :: p
      integer(int32), intent(in) :: v(:)

      msg(p + 1:p + size(v)) = v
      p = p + size(v)
   end subroutine put_ints

   pure subroutine put_text(msg, p, text)
      integer(int32), intent(inout) :: msg(:)
      integer, intent(inout) :: p
      character(len=*), intent(in) :: text
      integer :: i

      do i = 1, len(text)
         msg(p + i) = iachar(text(i:i))
      end do
      p = p + len(text)
   end subroutine put_text

   pure subroutine get_ints(msg, p, v)
      integer(int32), intent(in) :: msg(:)
      integer, intent(inout) :: p
      integer(int32), intent(out) :: v(:)

      v = msg(p + 1:p + size(v))
      p = p + size(v)
   end subroutine get_ints

   pure function text_at(msg, p, n) result(text)
      !! The `n` characters that follow entry `p`.
      integer(int32), intent(in) :: msg(:)
      integer, intent(in) :: p, n
      character(len=n) :: text
      integer :: i

      do i = 1, n
         text(i:i) = achar(msg(p + i))
      end do
   end function text_at

end module rdb_io_schema
