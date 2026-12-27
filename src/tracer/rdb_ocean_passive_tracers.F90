!! Passive tracers named in the input, for the ocean path.
module rdb_ocean_passive_tracers
   !! `[ocean.tracers] passive = "dye, cfc11: mol m-3: 0.5"` registers each named tracer, with its units
   !! (default `1`) and a uniform starting concentration (default 0). The registry then transports and
   !! mixes them like any tracer (`docs/howto/add_passive_tracer.md`); they have no source, no surface
   !! flux, and enter an open edge or a sponge with the concentration that edge holds for them (0).
   !!
   !! Each is also a diagnostic of its name. The fills of the diagnostic manager carry no argument, so
   !! there is one per slot (`rdb_ocean_diag_fills :: passive_diag_fill`), which sets `MAX_PASSIVE`.
   !!
   !! Default empty registers nothing, so every existing input is bit-identical.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_logger, only: global_logger
   use rdb_constants, only: wp
   use rdb_error_ring, only: error_ring_push
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   implicit none
   private
   public :: passive_tracer_t
   public :: MAX_PASSIVE
   public :: parse_passive_tracers
   public :: ocean_passive_tracers_register
   public :: ocean_passive_tracers_seed

   integer, parameter :: MAX_PASSIVE = 8
      !! Most tracers one input can name.
   integer, parameter :: MAX_NAME = 16
      !! Longest name, that of a diagnostic.

   type :: passive_tracer_t
      !! One named tracer.
      character(len=MAX_NAME) :: name = ""
      character(len=16) :: units = "1"
      real(wp) :: initial = 0.0_wp
         !! Uniform starting concentration, in `units`.
      integer :: idx = 0
         !! Its position in the tracer registry, 0 before registration.
   end type passive_tracer_t

contains

   pure subroutine parse_passive_tracers(spec, list, reason)
      !! Read `spec`, comma-separated `name[:units[:initial]]` entries. `reason` is empty when all are valid,
      !! else says what is wrong with the first bad one, and `list` is then of size 0.
      character(len=*), intent(in) :: spec
      type(passive_tracer_t), allocatable, intent(out) :: list(:)
      character(len=:), allocatable, intent(out) :: reason
      type(passive_tracer_t) :: found(MAX_PASSIVE)
      type(passive_tracer_t) :: one
      integer :: n, from, to, i

      reason = ""
      n = 0
      from = 1
      do while (len_trim(spec) > 0 .and. from <= len_trim(spec) + 1)
         to = index(spec(from:), ",")
         to = merge(len(spec), from + to - 2, to == 0)
         call parse_entry(spec(from:to), one, reason)
         if (len(reason) == 0) then
            do i = 1, n
               if (found(i)%name == one%name) reason = "'"//trim(one%name)//"' is named twice"
            end do
         end if
         if (len(reason) == 0 .and. n == MAX_PASSIVE) reason = "more than 8 tracers"
         if (len(reason) > 0) exit
         n = n + 1
         found(n) = one
         if (to >= len_trim(spec)) exit
         from = to + 2
      end do
      if (len(reason) > 0) n = 0
      allocate (list(n))
      do i = 1, n
         list(i) = found(i)
      end do
   end subroutine parse_passive_tracers

   pure subroutine parse_entry(entry, one, reason)
      !! One `name[:units[:initial]]` entry.
      character(len=*), intent(in) :: entry
      type(passive_tracer_t), intent(out) :: one
      character(len=:), allocatable, intent(out) :: reason
      character(len=*), parameter :: LETTERS = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
      character(len=:), allocatable :: name, units, value
      character(len=128) :: msg
      integer :: c1, c2, ios

      reason = ""
      units = ""
      value = ""
      c1 = index(entry, ":")
      if (c1 == 0) then
         name = trim(adjustl(entry))
      else
         name = trim(adjustl(entry(:c1 - 1)))
         c2 = index(entry(c1 + 1:), ":")
         if (c2 == 0) then
            units = trim(adjustl(entry(c1 + 1:)))
         else
            units = trim(adjustl(entry(c1 + 1:c1 + c2 - 1)))
            value = trim(adjustl(entry(c1 + c2 + 1:)))
         end if
      end if

      if (len(name) == 0) then
         reason = "an entry has no name"
      else if (len(name) > len(one%name)) then
         reason = "the name '"//name//"' is longer than 16 characters"
      else if (verify(name(1:1), LETTERS) /= 0 .or. verify(name, LETTERS//"0123456789_") /= 0) then
         reason = "the name '"//name//"' must start with a letter and hold only letters, digits and '_'"
      else if (reserved(name)) then
         reason = "the name '"//name//"' belongs to a tracer of the model"
      else if (len(units) > len(one%units)) then
         reason = "the units of '"//name//"' are longer than 16 characters"
      end if
      if (len(reason) > 0) return

      one%name = name
      if (len(units) > 0) one%units = units
      if (len(value) == 0) return
      if (verify(value, "+-.0123456789eEdD") /= 0) then
         ios = 1
      else
         read (value, *, iostat=ios, iomsg=msg) one%initial
      end if
      if (ios == 0) then
         if (.not. ieee_is_finite(one%initial)) ios = 1
      end if
      if (ios /= 0) reason = "'"//value//"' is not a starting concentration for '"//name//"'"
   end subroutine parse_entry

   pure function reserved(name) result(yes)
      !! Names the model registers itself on some configuration, WOMBAT-lite's (`WL_NAME`) included.
      !! `check_passive_names` refuses the names of diagnostics.
      character(len=*), intent(in) :: name
      logical :: yes

      yes = .false.
      if (len(name) >= 5) yes = name(1:5) == "load_"
      select case (name)
      case ("salinity", "temperature", "S", "T", "age", "ideal_age", "pseudo_salt", "frazil_conc", &
            "no3", "phy", "phyfe", "o2", "zoo", "zoofe", "det", "detfe", "caco3", "dic", "alk", "fe", "pchl")
         yes = .true.
      case default
         continue
      end select
   end function reserved

   subroutine ocean_passive_tracers_register(list, ms, grid)
      !! Register every tracer of `list` and record its position. Same contract and call site as
      !! `ocean_pseudo_salt_register`; `error stop`s on refusal.
      type(passive_tracer_t), intent(inout) :: list(:)
      type(multilayer_state_t), intent(inout) :: ms
      type(hgrid_t), intent(in) :: grid
      integer :: n

      do n = 1, size(list)
         call ms%register_passive_tracer(grid, trim(list(n)%name), trim(list(n)%units), &
                                         "passive tracer "//trim(list(n)%name), list(n)%idx)
         if (list(n)%idx <= 0) then
            call error_ring_push("[ocean.tracers] passive: '"//trim(list(n)%name)//"' could not be registered")
            call global_logger%error("[ocean.tracers] passive: '"//trim(list(n)%name)// &
                                     "' could not be registered")
            error stop "ocean_passive_tracers_register: registration refused"
         end if
         call global_logger%info("Passive tracer:   "//trim(list(n)%name)//" ["//trim(list(n)%units)//"]")
      end do
   end subroutine ocean_passive_tracers_register

   pure subroutine ocean_passive_tracers_seed(list, ms)
      !! Fill every tracer with its uniform starting concentration, ghosts and filler layers included, so a
      !! filler that grows starts from it. Before `enter_data`.
      type(passive_tracer_t), intent(in) :: list(:)
      type(multilayer_state_t), intent(inout) :: ms
      integer :: n

      do n = 1, size(list)
         if (list(n)%idx > 0) ms%tracers(list(n)%idx)%c = list(n)%initial
      end do
   end subroutine ocean_passive_tracers_seed

end module rdb_ocean_passive_tracers
