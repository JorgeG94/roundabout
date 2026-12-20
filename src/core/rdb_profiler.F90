!! Named profiling regions with wall-clock timers and optional NVTX ranges.
!! -DUSE_NVTX enables NVTX (else no-op); -DDISABLE_PROFILER disables everything.
!! -DUSE_CALIPER (`RDB_ENABLE_CALIPER`) also forwards every region to LLNL Caliper, which
!! aggregates across ranks and attributes CUDA activity to regions: the multi-node profile
!! nsys cannot give.  Inert unless `RDB_CALIPER_CONFIG` names a Caliper config at run time, e.g.
!!   RDB_CALIPER_CONFIG='runtime-report(profile.mpi,calc.inclusive,output=caliper_report.txt)'
!!   RDB_CALIPER_CONFIG='cuda-activity-report(output=caliper_gpu.txt)'
!! The report is flushed by `profiler_end`, which every rank calls (collective).
module rdb_profiler
   use, intrinsic :: iso_fortran_env, only: dp => real64
   use pic_logger, only: logger => global_logger
   use pic_timer, only: timer_type
#ifdef USE_NVTX
   use nvtx, only: nvtxStartRange, nvtxEndRange
#endif
#ifdef USE_CALIPER
   use caliper_mod, only: configmanager, configmanager_new, cali_begin_region, cali_end_region
#endif
   implicit none
   private

   integer, parameter :: MAX_REGIONS = 256
#ifdef USE_CALIPER
   type(configmanager), save :: cali_mgr
   logical, save :: cali_on = .false.
      !! A Caliper config was given (`RDB_CALIPER_CONFIG`) and accepted: regions are forwarded.
#endif
   integer, parameter :: MAX_NAME_LEN = 64
   integer, parameter :: MAX_NODES = 512
      !! Call-path nodes: one per (region, enclosing node) pair seen at `profiler_start`.
   integer, parameter :: MAX_DEPTH = 64
      !! Deepest nesting of open regions tracked for the call tree.
   integer, parameter :: REPORT_NAME_WIDTH = 44
      !! Width of the indented region column in `profiler_report`.
   integer, parameter :: REPORT_MAX_INDENT = 12
      !! Deepest indentation level drawn; deeper rows keep this indent so the name stays visible.
   integer, parameter :: REPORT_WIDTH = REPORT_NAME_WIDTH + 2 + 2*12 + 2*8
      !! Width of a report line: indent, region column, Time and Self (A12/F12), Calls and % (A8).

   type :: tracked_region
      character(len=MAX_NAME_LEN) :: name = ""
      real(dp) :: start_time = 0.0_dp
      real(dp) :: total_time = 0.0_dp
      integer :: call_count = 0
      logical :: active = .false.
      logical :: nvtx_only = .false.
         !! If true, only shows in NVTX timeline, not in text report
   end type tracked_region

   type :: call_node
      !! One call path: `region` timed while `parent` was the innermost open node (0 = none).
      integer :: region = 0
      integer :: parent = 0
      real(dp) :: total_time = 0.0_dp
         !! Inclusive wall time (s) of `region` on this path.
      integer :: call_count = 0
   end type call_node

   type :: profiler_state
      logical :: initialized = .false.
      logical :: enabled = .true.
      integer :: num_regions = 0
      type(tracked_region) :: regions(MAX_REGIONS)
      integer :: num_nodes = 0
      type(call_node) :: nodes(MAX_NODES)
      integer :: depth = 0
         !! Number of open regions on the stack below.
      integer :: stack_region(MAX_DEPTH) = 0
         !! Open regions, innermost last.
      integer :: stack_node(MAX_DEPTH) = 0
         !! The call node each open region accumulates into (-1 when it is not tracked: the node
         !! table was full, or an enclosing region was not tracked).
      logical :: overflow_warned = .false.
         !! A MAX_NODES or MAX_DEPTH overflow has been logged once.
   end type profiler_state

   type(profiler_state), save :: state

   type(timer_type), save :: epoch
      !! Free-running wall clock (pic_timer), started on first read.
   logical, save :: epoch_started = .false.

   public :: profiler_init, profiler_end
   public :: profiler_start, profiler_stop
   public :: profiler_enable, profiler_disable
   public :: profiler_report, profiler_reset
   public :: profiler_get_time, profiler_get_self_time

contains

   function get_wall_time() result(t)
      real(dp) :: t
      if (.not. epoch_started) then
         call epoch%start()
         epoch_started = .true.
      end if
      t = epoch%get_elapsed_time()
   end function get_wall_time

   subroutine nvtx_range_push(name)
      character(len=*), intent(in) :: name
#ifdef USE_NVTX
      call nvtxStartRange(name)
#endif
   end subroutine nvtx_range_push

   subroutine nvtx_range_pop()
#ifdef USE_NVTX
      call nvtxEndRange()
#endif
   end subroutine nvtx_range_pop

   subroutine profiler_init(enabled)
      !! Initialise the profiler
      logical, intent(in), optional :: enabled

      state%initialized = .true.
      state%enabled = .true.
      if (present(enabled)) state%enabled = enabled
      state%num_regions = 0
      state%num_nodes = 0
      state%depth = 0
      state%overflow_warned = .false.
#ifdef USE_CALIPER
      call caliper_start()
#endif
   end subroutine profiler_init

#ifdef USE_CALIPER
   subroutine caliper_start()
      !! Start the Caliper config named by `RDB_CALIPER_CONFIG` (none => Caliper stays inert).
      character(len=1024) :: cfg
      integer :: st, n
      call get_environment_variable("RDB_CALIPER_CONFIG", cfg, length=n, status=st)
      if (st /= 0 .or. n == 0) return
      cali_mgr = configmanager_new()
      call cali_mgr%add(cfg(1:n))
      if (cali_mgr%error()) then
         call logger%warning("Caliper: config '"//cfg(1:n)//"' refused: "//cali_mgr%error_msg())
         return
      end if
      call cali_mgr%start()
      cali_on = .true.
      call logger%info("Caliper: profiling with '"//cfg(1:n)//"'")
   end subroutine caliper_start
#endif

   subroutine profiler_end()
      !! Finalise the profiler (collective under Caliper: the MPI reports aggregate here)
#ifdef USE_CALIPER
      if (cali_on) then
         call cali_mgr%flush()
         cali_on = .false.
      end if
#endif
      state%initialized = .false.
      state%num_regions = 0
      state%num_nodes = 0
      state%depth = 0
   end subroutine profiler_end

   subroutine profiler_enable()
      !! Public for the unit-test suite only.
      state%enabled = .true.
   end subroutine profiler_enable

   subroutine profiler_disable()
      !! Public for the unit-test suite only. Regions open at this point are dropped (their partial
      !! time is not charged), so they cannot stay on the call stack and adopt later regions.
      integer :: i

      state%enabled = .false.
      do i = 1, state%num_regions
         state%regions(i)%active = .false.
      end do
      state%depth = 0
   end subroutine profiler_disable

   function find_or_create_region(name) result(idx)
      character(len=*), intent(in) :: name
      integer :: idx
      integer :: i

      do i = 1, state%num_regions
         if (trim(state%regions(i)%name) == trim(name)) then
            idx = i
            return
         end if
      end do

      if (state%num_regions < MAX_REGIONS) then
         state%num_regions = state%num_regions + 1
         idx = state%num_regions
         state%regions(idx)%name = trim(name)
         state%regions(idx)%total_time = 0.0_dp
         state%regions(idx)%call_count = 0
         state%regions(idx)%active = .false.
         ! `profiler_init` zeroes only `num_regions`, so a slot can be reused across an
         ! init/reset cycle: reset nvtx_only too, or the region inherits the old flag.
         state%regions(idx)%nvtx_only = .false.
      else
         idx = -1
      end if
   end function find_or_create_region

   function find_or_create_node(region, parent) result(node)
      !! The call node for `region` opened under `parent` (0 = top level); -1 when the table is full.
      integer, intent(in) :: region, parent
      integer :: node
      integer :: i

      do i = 1, state%num_nodes
         if (state%nodes(i)%region == region .and. state%nodes(i)%parent == parent) then
            node = i
            return
         end if
      end do

      if (state%num_nodes < MAX_NODES) then
         state%num_nodes = state%num_nodes + 1
         node = state%num_nodes
         state%nodes(node) = call_node(region=region, parent=parent)
      else
         node = -1
      end if
   end function find_or_create_node

   subroutine push_open_region(region)
      !! Open `region` on the call stack, under the innermost open node. A region opened inside an
      !! untracked one is untracked too, so its time never lands on an unrelated top-level row; it
      !! still counts in the flat per-region totals.
      integer, intent(in) :: region
      integer :: parent

      if (state%depth >= MAX_DEPTH) then
         call warn_overflow("more than MAX_DEPTH nested regions")
         return
      end if
      parent = 0
      if (state%depth > 0) parent = state%stack_node(state%depth)
      state%depth = state%depth + 1
      state%stack_region(state%depth) = region
      if (parent < 0) then
         state%stack_node(state%depth) = -1
      else
         state%stack_node(state%depth) = find_or_create_node(region, parent)
         if (state%stack_node(state%depth) < 0) call warn_overflow("more than MAX_NODES call paths")
      end if
   end subroutine push_open_region

   subroutine warn_overflow(what)
      !! Log once per run that the call tree is incomplete.
      character(len=*), intent(in) :: what

      if (state%overflow_warned) return
      state%overflow_warned = .true.
      call logger%warning("profiler: "//what//"; deeper or later call paths are left out of the "// &
                          "report tree (flat per-region totals are unaffected)")
   end subroutine warn_overflow

   subroutine pop_open_region(region, elapsed)
      !! Close `region` on the call stack and charge `elapsed` to its call node. Searches from the
      !! innermost entry, so a region stopped out of order still finds its own node.
      integer, intent(in) :: region
      real(dp), intent(in) :: elapsed
      integer :: pos, node

      do pos = state%depth, 1, -1
         if (state%stack_region(pos) == region) exit
      end do
      if (pos < 1) return

      node = state%stack_node(pos)
      if (node > 0) then
         state%nodes(node)%total_time = state%nodes(node)%total_time + elapsed
         state%nodes(node)%call_count = state%nodes(node)%call_count + 1
      end if
      state%stack_region(pos:state%depth - 1) = state%stack_region(pos + 1:state%depth)
      state%stack_node(pos:state%depth - 1) = state%stack_node(pos + 1:state%depth)
      state%depth = state%depth - 1
   end subroutine pop_open_region

   subroutine profiler_start(name, nvtx_only)
      !! Start a named profiling region
      !! If nvtx_only is true, the region only appears in NVTX timeline, not in text report
      character(len=*), intent(in) :: name
      logical, intent(in), optional :: nvtx_only
      integer :: idx

#ifdef DISABLE_PROFILER
      return
#endif

      if (.not. state%enabled) return

      idx = find_or_create_region(name)
      if (idx < 0) return

      if (state%regions(idx)%active) return

      if (present(nvtx_only) .and. state%regions(idx)%call_count == 0) then
         state%regions(idx)%nvtx_only = nvtx_only
      end if

      state%regions(idx)%active = .true.
      call push_open_region(idx)
      call nvtx_range_push(name)
#ifdef USE_CALIPER
      if (cali_on) call cali_begin_region(name)
#endif
      state%regions(idx)%start_time = get_wall_time()
   end subroutine profiler_start

   subroutine profiler_stop(name)
      !! Stop a named profiling region
      character(len=*), intent(in) :: name
      integer :: idx
      real(dp) :: elapsed

#ifdef DISABLE_PROFILER
      return
#endif

      if (.not. state%enabled) return

      do idx = 1, state%num_regions
         if (trim(state%regions(idx)%name) == trim(name)) exit
      end do

      if (idx > state%num_regions) return
      if (.not. state%regions(idx)%active) return

      elapsed = get_wall_time() - state%regions(idx)%start_time
      call nvtx_range_pop()
#ifdef USE_CALIPER
      if (cali_on) call cali_end_region(name)
#endif

      state%regions(idx)%total_time = state%regions(idx)%total_time + elapsed
      state%regions(idx)%call_count = state%regions(idx)%call_count + 1
      state%regions(idx)%active = .false.
      call pop_open_region(idx, elapsed)
   end subroutine profiler_stop

   function profiler_get_time(name) result(t)
      !! Accumulated time (s) for a named region on THIS rank (0 if never timed). Used by the
      !! unit-test suite and by the driver's end-of-run rank-balance report.
      character(len=*), intent(in) :: name
      real(dp) :: t
      integer :: idx

      t = 0.0_dp
      do idx = 1, state%num_regions
         if (trim(state%regions(idx)%name) == trim(name)) then
            t = state%regions(idx)%total_time
            return
         end if
      end do
   end function profiler_get_time

   pure function profiler_get_self_time(name) result(t)
      !! Exclusive time (s) for a named region on THIS rank: its time on every call path minus the
      !! time of the regions nested directly inside it (`nvtx_only` regions looked through): the
      !! Self column of a `profiler_report` without `root_region`. 0 if never timed.
      character(len=*), intent(in) :: name
      real(dp) :: t
      integer :: node

      t = 0.0_dp
      do node = 1, state%num_nodes
         if (trim(state%regions(state%nodes(node)%region)%name) == trim(name)) then
            t = t + node_self_time(node, -1)
         end if
      end do
   end function profiler_get_self_time

   pure function node_self_time(node, root_idx) result(t)
      !! Inclusive time of `node` minus that of the children the report prints under it, floored at
      !! zero. A hidden child (`nvtx_only`, or the report root) is looked through: its own time
      !! stays in this node's self time, its printed children are subtracted.
      integer, intent(in) :: node, root_idx
      real(dp) :: t
      integer :: i, n_kids
      integer :: kids(MAX_NODES)

      n_kids = 0
      call collect_shown_children(node, root_idx, .false., kids, n_kids)
      t = state%nodes(node)%total_time
      do i = 1, n_kids
         t = t - state%nodes(kids(i))%total_time
      end do
      t = max(t, 0.0_dp)
   end function node_self_time

   subroutine profiler_reset()
      !! Reset all timing data
      integer :: i

      do i = 1, state%num_regions
         state%regions(i)%total_time = 0.0_dp
         state%regions(i)%call_count = 0
         state%regions(i)%active = .false.
      end do
      do i = 1, state%num_nodes
         state%nodes(i)%total_time = 0.0_dp
         state%nodes(i)%call_count = 0
      end do
      state%depth = 0
   end subroutine profiler_reset

   subroutine profiler_report(title, root_region)
      !! Print the profiling report as a call tree: each region is indented under the region it
      !! was nested in, with inclusive time, self time (inclusive minus nested regions), calls and
      !! the inclusive share of the total. A region timed under several parents appears once per
      !! parent. `nvtx_only` regions are not printed and their children move up a level.
      !! With `root_region`, the total is the root's time and the tree starts at the root's children
      !! (the root row itself is not printed); regions timed outside the root follow in a separate
      !! "Outside" section, still as a share of the root's time. Without it, the total is the sum
      !! of the top-level rows.
      character(len=*), intent(in), optional :: title
      character(len=*), intent(in), optional :: root_region
      integer :: i, root_idx, n_top, n_out
      integer :: top(MAX_NODES), outside(MAX_NODES)
      real(dp) :: total_time
      character(len=REPORT_NAME_WIDTH) :: label
      character(len=256) :: line

      if (state%num_regions == 0) return

      root_idx = -1
      if (present(root_region)) then
         do i = 1, state%num_regions
            if (trim(state%regions(i)%name) == trim(root_region)) then
               root_idx = i
               exit
            end if
         end do
      end if

      n_top = 0
      n_out = 0
      if (root_idx > 0) then
         do i = 1, state%num_nodes
            if (state%nodes(i)%region == root_idx) then
               call collect_shown_children(i, root_idx, .true., top, n_top)
            end if
         end do
         call collect_shown_children(0, root_idx, .true., outside, n_out)
         total_time = state%regions(root_idx)%total_time
      else
         call collect_shown_children(0, root_idx, .true., top, n_top)
         total_time = 0.0_dp
         do i = 1, n_top
            total_time = total_time + state%nodes(top(i))%total_time
         end do
      end if
      call sort_nodes_by_time(top, n_top)
      call sort_nodes_by_time(outside, n_out)

      call logger%info("")
      call logger%info(repeat("=", REPORT_WIDTH))
      if (present(title)) then
         call logger%info("Profiler Report: "//trim(title))
      else
         call logger%info("Profiler Report")
      end if
      call logger%info(repeat("=", REPORT_WIDTH))
      label = "Region (nested regions indented)"
      write (line, "(A,A,A12,A12,A8,A8)") "  ", label, "Time (s)", "Self (s)", "Calls", "%"
      call logger%info(trim(line))
      call logger%info(repeat("-", REPORT_WIDTH))

      do i = 1, n_top
         call print_node(top(i), 0, root_idx, total_time)
      end do

      if (n_out > 0) then
         call logger%info(repeat("-", REPORT_WIDTH))
         call logger%info("  Outside "//trim(root_region)//" (% of "//trim(root_region)//"):")
         do i = 1, n_out
            call print_node(outside(i), 0, root_idx, total_time)
         end do
      end if

      call logger%info(repeat("-", REPORT_WIDTH))
      label = "Total:"
      if (root_idx > 0) label = "Total ("//trim(root_region)//"):"
      write (line, "(A,A,F12.6)") "  ", label, total_time
      call logger%info(trim(line))
      call logger%info(repeat("=", REPORT_WIDTH))

#ifdef USE_NVTX
      call logger%info("  (NVTX enabled - use Nsight Systems for GPU timeline)")
#else
      call logger%info("  (NVTX disabled - compile with -DRDB_ENABLE_NVTX to enable)")
#endif
   end subroutine profiler_report

   pure function node_is_shown(node, root_idx) result(shown)
      !! A node is printed unless it is the report root or an `nvtx_only` region.
      integer, intent(in) :: node, root_idx
      logical :: shown
      shown = state%nodes(node)%region /= root_idx .and. &
              .not. state%regions(state%nodes(node)%region)%nvtx_only
   end function node_is_shown

   pure recursive subroutine collect_shown_children(parent, root_idx, skip_root, list, n)
      !! Append to `list` the printed children of `parent`, looking through hidden nodes. With
      !! `skip_root`, a root node is skipped with its whole subtree (the report lists the root's
      !! children separately); without it, the root is looked through like an `nvtx_only` node.
      integer, intent(in) :: parent, root_idx
      logical, intent(in) :: skip_root
      integer, intent(inout) :: list(MAX_NODES)
      integer, intent(inout) :: n
      integer :: i

      do i = 1, state%num_nodes
         if (state%nodes(i)%parent /= parent) cycle
         if (skip_root .and. state%nodes(i)%region == root_idx) cycle
         if (node_is_shown(i, root_idx)) then
            n = n + 1
            list(n) = i
         else
            call collect_shown_children(i, root_idx, skip_root, list, n)
         end if
      end do
   end subroutine collect_shown_children

   pure subroutine sort_nodes_by_time(list, n)
      !! Sort `list(1:n)` by inclusive time, largest first (insertion sort).
      integer, intent(inout) :: list(MAX_NODES)
      integer, intent(in) :: n
      integer :: i, j, tmp

      do i = 2, n
         tmp = list(i)
         j = i - 1
         ! Separate bounds check: `.and.` does not short-circuit, so a combined
         ! condition would read list(0).
         do
            if (j < 1) exit
            if (state%nodes(list(j))%total_time >= state%nodes(tmp)%total_time) exit
            list(j + 1) = list(j)
            j = j - 1
         end do
         list(j + 1) = tmp
      end do
   end subroutine sort_nodes_by_time

   recursive subroutine print_node(node, depth, root_idx, total_time)
      !! Print `node` indented by `depth`, then its printed children, largest first.
      integer, intent(in) :: node, depth, root_idx
      real(dp), intent(in) :: total_time
      integer :: i, n_kids
      integer :: kids(MAX_NODES)
      real(dp) :: pct
      character(len=REPORT_NAME_WIDTH) :: label
      character(len=256) :: line

      pct = 0.0_dp
      if (total_time > 0.0_dp) pct = 100.0_dp*state%nodes(node)%total_time/total_time
      label = repeat(" ", 2*min(depth, REPORT_MAX_INDENT))//trim(state%regions(state%nodes(node)%region)%name)
      write (line, "(A,A,2F12.6,I8,F8.1)") "  ", label, state%nodes(node)%total_time, &
         node_self_time(node, root_idx), state%nodes(node)%call_count, pct
      call logger%info(trim(line))

      n_kids = 0
      call collect_shown_children(node, root_idx, .true., kids, n_kids)
      call sort_nodes_by_time(kids, n_kids)
      do i = 1, n_kids
         call print_node(kids(i), depth + 1, root_idx, total_time)
      end do
   end subroutine print_node

end module rdb_profiler
