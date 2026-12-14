!! Ocean-grid staggered halo-exchange — MPI backend.
!!
!! Implements the ocean halo API for multi-rank builds.
!!
!! ARCHITECTURE
!! ============
!! Two-pass X-then-Y ordering: every exchange runs the FULL X pass (E/W
!! messages or local wrap) FIRST, then the FULL Y pass.  The Y-pass pack
!! ranges span the FULL i extent INCLUDING the ghost columns the X pass
!! just filled.  This makes diagonal corner ghosts correct by transitivity
!! with no corner messages.
!!
!! INVARIANT:
!!   Corner ghosts are valid after a full two-pass exchange.
!!   Never call a single-axis partial exchange before a corner-reading kernel.
!!
!! FACE OWNERSHIP (D1)
!! ===================
!! For interior seams: the WEST/SOUTH rank OWNS the shared seam face.
!!
!!   Face-x: rank R owns the seam face at its local column i_own = ng + nxl + 1.
!!     R's east neighbour (rank E) holds a copy at ITS local i_copy = ng + 1.
!!     R overwrites E's copy during every exchange by sending nghost+1 values east.
!!     E does NOT send its i_copy = ng+1 back westward to R.
!!
!!   Face-y: symmetric, south rank owns seam face at j_own = ng + nyl + 1.
!!
!! For periodic wrap links: ownership is UNIFORMLY D1 — the western partner
!!   of every exchanging pair owns the shared seam face.  For the x-wrap pair
!!   (rx = px-1 → rx = 0) the east-most rank IS the western partner, so it
!!   owns the wrap-seam face: it sends nghost+1 values "eastward" (across the
!!   wrap) to rx=0, filling rx=0's west ghosts i=1..ng AND its west-seam copy
!!   i=ng+1; rx=0 sends nghost values back, filling the east-most rank's east
!!   ghost columns only.  NOTE this is the REVERSE of the single-rank wrap
!!   kernel's belt-and-braces copy direction (fld(i_e) := fld(i_w), i.e. the
!!   west-edge copy authoritative) — harmless, because the two copies of the
!!   wrap face are bit-equal whenever the seam invariant holds, and the
!!   single-rank (px==1) path delegates to the wrap kernels verbatim, so
!!   single-rank behaviour is unchanged.
!!
!! FACE-X CENTRE INDEX MAP (equal-split, nghost=ng, nx_local=nxl)
!! ===============================================================
!!   array dims: (nxl + 2*ng + 1) x ny_total  (= nx_total+1 = nxt+1)
!!   physical face cols: i = ng+1 .. ng+nxl+1
!!     i = ng+1:     west-seam copy (owned by WEST neighbour)
!!     i = ng+nxl+1: east seam face (owned by THIS rank)
!!
!!   Send EAST  [ng+1 values per j-row]:
!!     source i = nxl+1 .. ng+nxl+1  (last element is owned seam face)
!!     fills east-nbr's i = 1..ng (west ghosts) + i = ng+1 (seam copy)
!!     (same-global-face identity: my i == east-nbr's i_E + nxl)
!!
!!   Recv FROM EAST  [ng values per j-row]:
!!     east-nbr sends i = ng+2..2*ng+1 → fills OUR i = ng+nxl+2..ng+nxl+ng+1 (east ghosts)
!!
!!   Send WEST  [ng values per j-row]:
!!     source i = ng+2..2*ng+1  (first ng interior faces after west-seam)
!!     fills west-nbr's east ghosts i = ng+nxl+2..ng+nxl+ng+1
!!
!!   Recv FROM WEST  [ng+1 values per j-row]:
!!     west-nbr sends its i = nxl+1..ng+nxl+1 (ng pre-seam faces + owned seam)
!!     fills OUR i = 1..ng+1 (west ghosts + seam copy)
!!
!! FACE-Y CENTRE INDEX MAP: symmetric (transpose i↔j, x↔y).
!!
!! TAG SCHEME (non-overlapping with rdb_halo tags 1-4)
!! ===========================================
!!   TAG_OC_W_TO_E = 11  (rank's eastward send; peer receives as "from west")
!!   TAG_OC_E_TO_W = 12  (rank's westward send; peer receives as "from east")
!!   TAG_OC_S_TO_N = 13  (rank's northward send)
!!   TAG_OC_N_TO_S = 14  (rank's southward send)
!!   (15 is taken by the distributed north fold, `rdb_ocean_fold_exchange`
!!   `TAG_OC_FOLD`; pick a new tag above it.)
!!
!!   2-rank periodic disambiguation (px=2):
!!     rank 0 and rank 1 are each other's east AND west periodic wrap partners.
!!     Each rank posts ONE isend (tag 11 east OR tag 12 west) and ONE irecv
!!     (the complementary tag from the same partner).  With px=2 each rank
!!     sends both eastward (tag 11) AND westward (tag 12) to rank 1-rx.
!!     Four messages per rank, four matching irecvs — no ambiguity because
!!     each (source_rank, tag) pair is posted exactly once.
!!
!! BAROTROPIC FAST LOOP (`bt_halo = 0`)
!! ====================================
!! Each substep packs eta, ubt, and vbt into one two-pass exchange. A
!! mid-substep u-face exchange remains necessary between the u and v updates:
!! v reads the updated u, and a distributed fold may also be applied there.
!! The exit refresh of time means is another packed exchange. Packing retains
!! the same strips and two-pass ordering for each field.
!!
!! GPU builds use device-resident buffers with CUDA-aware MPI; other builds
!! stage through host buffers.
!!
!! The 3-D centre and face exchanges batch all nz layers into one message
!! per direction. Persistent buffers grow on the first call with nz>1;
!! 2-D exchanges reuse the same buffers.
#ifdef RDB_DOUBLE_PRECISION
#define HALO_ISEND_N comm_isend_real_dp_array_n
#define HALO_IRECV_N comm_irecv_real_dp_array_n
#else
#define HALO_ISEND_N comm_isend_real_sp_array_n
#define HALO_IRECV_N comm_irecv_real_sp_array_n
#endif
module rdb_ocean_halo
   !! Ocean staggered halo exchange — the ONLY backend.
   !!
   !! At px==1 / py==1 the X / Y pass never enters a collective: it either
   !! applies `ocean_periodic_wrap_*` locally or does nothing.  That is
   !! what lets this module compile and run against pic-mpi's serial
   !! backend, which `error stop`s on point-to-point calls by design.
   use rdb_constants, only: wp
   use rdb_profiler, only: profiler_start, profiler_stop
   use rdb_decomp, only: decomp_t, decomp_rank_from_coords
   use pic_mpi_lib, only: comm_t, request_t, MPI_Status, &
                          isend, irecv, waitall, &
                          HALO_ISEND_N, HALO_IRECV_N
   use rdb_comm_env, only: comm_env_compute_comm
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   use rdb_error_ring, only: fail
   use rdb_ocean_periodic, only: ocean_periodic_wrap_centre_2d, &
                                 ocean_periodic_wrap_centre_3d, &
                                 ocean_periodic_wrap_face_x_2d, &
                                 ocean_periodic_wrap_face_x_3d, &
                                 ocean_periodic_wrap_face_y_2d, &
                                 ocean_periodic_wrap_face_y_3d
   use rdb_ocean_halo_counters, only: oh_count_centre_2d, oh_count_centre_3d, &
                                      oh_count_face_x_2d, oh_count_face_x_3d, &
                                      oh_count_face_y_2d, oh_count_face_y_3d, &
                                      oh_count_bt_group, oh_count_bt_packed, oh_count_msgs, &
                                      oh_count_suppress_on, oh_count_suppress_off
   implicit none
   private

   public :: ocean_halo_init
   public :: ocean_halo_destroy
   public :: ocean_halo_reserve
   public :: ocean_halo_is_init
   public :: ocean_halo_is_decomposed
   public :: ocean_halo_nranks
   public :: ocean_halo_is_decomposed_x
   public :: ocean_halo_is_decomposed_y
   public :: ocean_halo_global_extent
   public :: ocean_halo_centre
   public :: ocean_halo_face_x
   public :: ocean_halo_face_y
   public :: ocean_halo_bt_group_2d
   public :: ocean_halo_face_pair_2d
   public :: ocean_halo_centre_group_begin, ocean_halo_centre_group_pack, &
             ocean_halo_centre_group_exchange, ocean_halo_centre_group_unpack, &
             ocean_halo_centre_group_end

   ! Rank-generic dispatch: ocean_halo_<stagger>(fld[, nz][, device_resident])
   ! selects the 2D or 3D specific by the rank of fld (2 vs 3).  The
   ! specifics stay private -- no caller outside this module names them.
   interface ocean_halo_centre
      module procedure ocean_halo_centre_2d, ocean_halo_centre_3d
   end interface ocean_halo_centre

   interface ocean_halo_face_x
      module procedure ocean_halo_face_x_2d, ocean_halo_face_x_3d
   end interface ocean_halo_face_x

   interface ocean_halo_face_y
      module procedure ocean_halo_face_y_2d, ocean_halo_face_y_3d
   end interface ocean_halo_face_y
   public :: ocean_halo_centre_2d_wide
   public :: ocean_halo_face_x_2d_wide
   public :: ocean_halo_face_y_2d_wide
   public :: ocean_halo_bt_group_2d_wide
   public :: ocean_halo_packed_wide
   public :: ocean_halo_pk_grow_count

   ! -----------------------------------------------------------------
   ! Tags (non-overlapping with coastal halo tags 1-4)
   ! -----------------------------------------------------------------
   logical :: grp_open = .false.
      !! A batched centre-exchange group is open (`ocean_halo_centre_group_*`).
   integer :: grp_nz = 1
      !! Layers per field of the open group.
   integer :: grp_nf = 0
      !! Fields in the open group.
   integer, parameter :: TAG_OC_W_TO_E = 11
      !! Eastward send (filled into west-recv on peer)
   integer, parameter :: TAG_OC_E_TO_W = 12
      !! Westward send (filled into east-recv on peer)
   integer, parameter :: TAG_OC_S_TO_N = 13
      !! Northward send
   integer, parameter :: TAG_OC_N_TO_S = 14
      !! Southward send

   integer, parameter :: PK_MAX_ARR = 8
      !! Most arrays one packed wide exchange carries (2 centre + 3 x-face + 3 y-face)
   integer, parameter :: MAX_REQS = 8
      !! Upper bound on requests per exchange (2 per active direction x 2 axes)

   ! -----------------------------------------------------------------
   ! Module-level topology
   ! -----------------------------------------------------------------
   integer :: oh_nghost = 0
      !! Ghost cell width
   integer :: oh_nx_local = 0
      !! Physical cells in x on this subdomain
   integer :: oh_ny_local = 0
      !! Physical cells in y on this subdomain
   integer :: oh_nx_total = 0
      !! nx_local + 2*nghost
   integer :: oh_ny_total = 0
      !! ny_local + 2*nghost
   logical :: oh_periodic_x = .false.
      !! x axis is reentrant periodic
   logical :: oh_periodic_y = .false.
      !! y axis is reentrant periodic
   type(decomp_t) :: oh_decomp
      !! Copy of domain decomposition
   logical :: oh_initialised = .false.
      !! True after ocean_halo_init

   ! -----------------------------------------------------------------
   ! Persistent device-resident send/recv buffers.
   !
   ! Buffer naming convention (from THIS rank's perspective):
   !   send_east : data THIS rank sends to its EAST neighbour
   !   recv_east : data THIS rank receives from its EAST neighbour
   !   send_west : data THIS rank sends to its WEST neighbour
   !   recv_west : data THIS rank receives from its WEST neighbour
   !   (and symmetric for N/S)
   !
   ! Buffer capacity:
   !   E/W east direction (send east, recv from east):
   !     For centre and face-y: nghost*ny_total per j-row
   !     For face-x (send east): (nghost+1)*ny_total — THIS RANK sends seam+nghost
   !     For face-x (recv from east): nghost*ny_total — EAST sends only nghost west
   !     So cap_ew_east = max((ng+1)*ny_total, ng*ny_total) = (ng+1)*ny_total
   !
   !   E/W west direction (send west, recv from west):
   !     For centre and face-y: nghost*ny_total
   !     For face-x (send west): nghost*ny_total
   !     For face-x (recv from west): (nghost+1)*ny_total — WEST sends seam+nghost
   !     So cap_ew_west = (ng+1)*ny_total (for recv_west face-x case)
   !
   !   N/S north direction: (ng+1)*nx_total for face-y send-north case
   !   N/S south direction: (ng+1)*nx_total for face-y recv-from-north case
   !
   !   Use same capacity for all four E/W and all four N/S buffers =
   !   max((ng+1)*ny_total, ng*(ny_total+1)) for E/W
   !   max((ng+1)*nx_total, ng*(nx_total+1)) for N/S
   !   In practice (ng+1)*ny_total >= ng*(ny_total+1) iff ny_total >= ng which
   !   holds for any sensible grid, so use (ng+1)*ny_total and (ng+1)*nx_total.
   !   Also need to handle face-y x-pass: uses ng*(ny_total+1) per direction.
   !   Check: (ng+1)*ny_total >= ng*(ny_total+1) = ng*ny_total + ng
   !          ng*ny_total + ny_total >= ng*ny_total + ng  iff  ny_total >= ng  (true).
   ! -----------------------------------------------------------------

   real(wp), allocatable :: oh_buf_send_east(:), oh_buf_recv_east(:)
      !! Data sent/received to/from the east neighbour (capacity = (ng+1)*ny_total)
   real(wp), allocatable :: oh_buf_send_west(:), oh_buf_recv_west(:)
      !! Data sent/received to/from the west neighbour (capacity = (ng+1)*ny_total)
   real(wp), allocatable :: oh_buf_send_north(:), oh_buf_recv_north(:)
      !! Data sent/received to/from the north neighbour (capacity = (ng+1)*nx_total)
   real(wp), allocatable :: oh_buf_send_south(:), oh_buf_recv_south(:)
      !! Data sent/received to/from the south neighbour (capacity = (ng+1)*nx_total)
   integer :: oh_cap_ew = 0
      !! Allocated capacity for E/W buffers
   integer :: oh_cap_ns = 0
      !! Allocated capacity for N/S buffers
   real(wp), allocatable :: oh_pk_send_east(:), oh_pk_recv_east(:)
   real(wp), allocatable :: oh_pk_send_west(:), oh_pk_recv_west(:)
   real(wp), allocatable :: oh_pk_send_north(:), oh_pk_recv_north(:)
   real(wp), allocatable :: oh_pk_send_south(:), oh_pk_recv_south(:)
      !! Packed wide-exchange buffers (all arrays of a call concatenated);
      !! device-resident, sized by `ocean_halo_reserve`.
   integer :: oh_pk_cap_ew = 0, oh_pk_cap_ns = 0
      !! Capacity of the packed E/W and N/S buffers
   integer :: oh_pk_grow = 0
      !! Mid-run growths of the packed buffers (must stay 0)

contains

   ! ==================================================================
   ! Lifecycle
   ! ==================================================================

   subroutine ocean_halo_init(decomp, nghost, periodic_x, periodic_y, ierr)
      !! Initialise topology and allocate persistent device-resident buffers.
      !! Idempotent: destroys prior state before re-init on grid change.
      type(decomp_t), intent(in) :: decomp
         !! Domain decomposition descriptor
      integer, intent(in) :: nghost
         !! Ghost cell width
      logical, intent(in) :: periodic_x
         !! Reentrant periodic in x
      logical, intent(in) :: periodic_y
         !! Reentrant periodic in y
      integer, intent(out), optional :: ierr
         !! Non-zero (`OCEAN_STATUS_ERR_SETUP`) on the decomposed-run
         !! nghost<3 seam-stencil guard when present; absent behaves as
         !! today (`error stop`). (F5 residual, P2.4)

      integer :: cap_ew, cap_ns

      if (present(ierr)) ierr = OCEAN_STATUS_OK

      ! O4 seam-stencil guard (FAIL-LOUD): the ocean dyn-core's
      ! continuity/tracer PPM reconstruction is 5-point; a seam face's
      ! ghost-side donor cell needs two neighbours beyond itself, so
      ! full-order reconstruction at a rank-seam face needs THREE ghost
      ! columns.  With nghost < 3 the PPM local-array-edge fallback fires AT
      ! the seam and degrades the face to first order, producing a
      ! seam-inconsistent tracer mass flux: it conserves a UNIFORM tracer
      ! (Σ flux·C cancels) but LEAKS a STRUCTURED one — measured heat
      ! closure grew to +5e-11 by day 2 on seamount_bench_full np2 at
      ! nghost=2 (invisible to the mass/salt gates; the O4 heat-leak
      ! postmortem).  This is an ABORT, not a warning: a silent
      ! decomposition-dependent conservation leak is a correctness bug.
      ! `decomp%px/py` are the TRUE runtime decomposition (input px/py
      ! are auto-factored by then), so this gate sees the real seam even
      ! when the input left px=py=1.  The default nghost is now 3, so
      ! this only trips an EXPLICIT decomposed override below 3.  The ocean
      ! halo-primitive tests (test_halo_ocean_mpi) already init at nghost=3.
      if ((decomp%px > 1 .or. decomp%py > 1) .and. nghost < 3) then
         call fail("ocean_halo_init: decomposed ocean run (px="// &
                   to_string(decomp%px)//", py="//to_string(decomp%py)// &
                   ") requires nghost >= 3, got nghost = "//to_string(nghost)// &
                   ". The continuity/tracer PPM 5-point stencil degrades to "// &
                   "FIRST ORDER at rank-seam faces, leaking a structured tracer "// &
                   "(heat) while conserving a uniform one (salt). "// &
                   "Set [grid] nghost = 3 (the default) or higher.", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      if (oh_initialised) call ocean_halo_destroy()

      oh_decomp = decomp
      oh_nghost = nghost
      oh_nx_local = decomp%nx_local
      oh_ny_local = decomp%ny_local
      oh_nx_total = decomp%nx_local + 2*nghost
      oh_ny_total = decomp%ny_local + 2*nghost
      oh_periodic_x = periodic_x
      oh_periodic_y = periodic_y
      oh_initialised = .true.

      ! Capacity: worst case is face-x send-east = (nghost+1)*ny_total for E/W.
      ! For face-y x-pass, ng*(ny_total+1) <= (ng+1)*ny_total when ny_total >= ng.
      cap_ew = (nghost + 1)*oh_ny_total
      cap_ns = (nghost + 1)*oh_nx_total

      allocate (oh_buf_send_east(cap_ew), oh_buf_recv_east(cap_ew))
      allocate (oh_buf_send_west(cap_ew), oh_buf_recv_west(cap_ew))
      allocate (oh_buf_send_north(cap_ns), oh_buf_recv_north(cap_ns))
      allocate (oh_buf_send_south(cap_ns), oh_buf_recv_south(cap_ns))
      !$acc enter data create(oh_buf_send_east, oh_buf_recv_east, &
      !$acc&                  oh_buf_send_west, oh_buf_recv_west, &
      !$acc&                  oh_buf_send_north, oh_buf_recv_north, &
      !$acc&                  oh_buf_send_south, oh_buf_recv_south)

      oh_cap_ew = cap_ew
      oh_cap_ns = cap_ns

   end subroutine ocean_halo_init

   subroutine ocean_halo_destroy()
      !! Release buffers and topology state.  Idempotent.
      if (.not. oh_initialised) return

      !$acc exit data delete(oh_buf_send_east, oh_buf_recv_east, &
      !$acc&                 oh_buf_send_west, oh_buf_recv_west, &
      !$acc&                 oh_buf_send_north, oh_buf_recv_north, &
      !$acc&                 oh_buf_send_south, oh_buf_recv_south)
      deallocate (oh_buf_send_east, oh_buf_recv_east)
      deallocate (oh_buf_send_west, oh_buf_recv_west)
      deallocate (oh_buf_send_north, oh_buf_recv_north)
      deallocate (oh_buf_send_south, oh_buf_recv_south)

      if (allocated(oh_pk_send_east)) then
         !$acc exit data delete(oh_pk_send_east, oh_pk_recv_east, oh_pk_send_west, oh_pk_recv_west, &
         !$acc&                 oh_pk_send_north, oh_pk_recv_north, oh_pk_send_south, oh_pk_recv_south)
         deallocate (oh_pk_send_east, oh_pk_recv_east, oh_pk_send_west, oh_pk_recv_west)
         deallocate (oh_pk_send_north, oh_pk_recv_north, oh_pk_send_south, oh_pk_recv_south)
      end if
      oh_pk_cap_ew = 0
      oh_pk_cap_ns = 0
      oh_pk_grow = 0
      oh_cap_ew = 0
      oh_cap_ns = 0
      oh_nghost = 0
      oh_nx_local = 0
      oh_ny_local = 0
      oh_nx_total = 0
      oh_ny_total = 0
      oh_periodic_x = .false.
      oh_periodic_y = .false.
      oh_decomp = decomp_t()
      oh_initialised = .false.

   end subroutine ocean_halo_destroy

   subroutine ocean_halo_reserve(nz, ng_wide, ierr)
      !! Pre-size the pack/recv buffers to the worst-case capacity for this
      !! run at init time, so that NO device reallocation fires mid-run.
      !!
      !! Worst-case capacity derivation:
      !!
      !!   E/W buffers:
      !!     (a) 2D face-x send-east:  (ng+1)*nyt            (standard init)
      !!     (b) batched 3D face-x:    (ng+1)*nyt*nz          (ensure_nz path)
      !!     (c) wide 2D face-x:       (ng_wide+1)*(ny_local+2*ng_wide) (ensure_wide path)
      !!     worst = max(a, b, c)
      !!
      !!   N/S buffers: symmetric (transpose x↔y).
      !!
      !! Call AFTER ocean_halo_init; calling before init is a programming error
      !! (error stop with a clear message).  Passing nz = 0 or ng_wide = 0
      !! means "not used" — those arms are skipped.  If the computed capacity
      !! is already covered by the current allocation, this is a no-op.
      integer, intent(in) :: nz
         !! Layer count for 3D batched exchanges (0 = not used)
      integer, intent(in) :: ng_wide
         !! Wide-ghost width for the barotropic march-in (0 = not used)
      integer, intent(out), optional :: ierr
         !! Non-zero (`OCEAN_STATUS_ERR_SETUP`) when called before
         !! `ocean_halo_init` when present; absent behaves as today
         !! (`error stop`). (F5 residual, P2.4)

      integer :: need_ew, need_ns
      integer :: w_ew, w_ns
      integer :: ng, nyt, nxt, nyl, nxl

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. oh_initialised) then
         call fail("ocean_halo_reserve: called before ocean_halo_init. "// &
                   "Call ocean_halo_reserve immediately after ocean_halo_init.", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      ng = oh_nghost
      nyt = oh_ny_total
      nxt = oh_nx_total
      nyl = oh_ny_local
      nxl = oh_nx_local

      ! (a) 2D base capacity (already set by init, replicated here for clarity)
      need_ew = (ng + 1)*nyt
      need_ns = (ng + 1)*nxt

      ! (b) 3D batched capacity
      if (nz > 0) then
         need_ew = max(need_ew, (ng + 1)*nyt*nz)
         need_ns = max(need_ns, (ng + 1)*nxt*nz)
      end if

      ! (c) Wide-ghost 2D capacity
      if (ng_wide > 0) then
         w_ew = (ng_wide + 1)*(nyl + 2*ng_wide)
         w_ns = (ng_wide + 1)*(nxl + 2*ng_wide)
         need_ew = max(need_ew, w_ew)
         need_ns = max(need_ns, w_ns)
      end if

      ! Packed buffers: always at the model's own width (the ordinary
      ! barotropic loop packs its eta / ubt / vbt exchange at `oh_nghost`), and
      ! at the wide width when the march-in is on.
      block
         integer :: pk_ew, pk_ns
         call pk_cap_for(max(ng, ng_wide), pk_ew, pk_ns)
         if (.not. allocated(oh_pk_send_east) .or. pk_ew > oh_pk_cap_ew .or. &
             pk_ns > oh_pk_cap_ns) then
            call pk_alloc(pk_ew, pk_ns)
         end if
      end block

      if (need_ew <= oh_cap_ew .and. need_ns <= oh_cap_ns) return

      ! Grow E/W if needed (exit-delete / dealloc / alloc / enter-create)
      if (need_ew > oh_cap_ew) then
         !$acc exit data delete(oh_buf_send_east, oh_buf_recv_east, &
         !$acc&                 oh_buf_send_west, oh_buf_recv_west)
         deallocate (oh_buf_send_east, oh_buf_recv_east)
         deallocate (oh_buf_send_west, oh_buf_recv_west)
         allocate (oh_buf_send_east(need_ew), oh_buf_recv_east(need_ew))
         allocate (oh_buf_send_west(need_ew), oh_buf_recv_west(need_ew))
         !$acc enter data create(oh_buf_send_east, oh_buf_recv_east, &
         !$acc&                  oh_buf_send_west, oh_buf_recv_west)
         oh_cap_ew = need_ew
      end if

      ! Grow N/S if needed
      if (need_ns > oh_cap_ns) then
         !$acc exit data delete(oh_buf_send_north, oh_buf_recv_north, &
         !$acc&                 oh_buf_send_south, oh_buf_recv_south)
         deallocate (oh_buf_send_north, oh_buf_recv_north)
         deallocate (oh_buf_send_south, oh_buf_recv_south)
         allocate (oh_buf_send_north(need_ns), oh_buf_recv_north(need_ns))
         allocate (oh_buf_send_south(need_ns), oh_buf_recv_south(need_ns))
         !$acc enter data create(oh_buf_send_north, oh_buf_recv_north, &
         !$acc&                  oh_buf_send_south, oh_buf_recv_south)
         oh_cap_ns = need_ns
      end if

   end subroutine ocean_halo_reserve

   subroutine ocean_halo_buffers_ensure_nz(nz)
      !! Grow the persistent send/recv buffers to hold at least nz layers.
      !! Called at the top of each 3D exchange routine before pack/unpack.
      !! The 2D routines use the same buffers and always need <= any 3D
      !! capacity, so they are unaffected.
      !!
      !! Grow policy: exit data delete → deallocate → reallocate at new
      !! capacity → enter data create.  The current 2D capacity (initialised
      !! in ocean_halo_init as (ng+1)*ny_total / (ng+1)*nx_total) covers nz=1;
      !! any call with nz>1 that needs more space triggers a one-time grow.
      integer, intent(in) :: nz
         !! Number of vertical layers required

      integer :: need_ew, need_ns

      ! Worst-case 3D capacity:
      !   E/W: face-x send-east uses (ng+1)*nyt per layer ⇒ (ng+1)*nyt*nz
      !   N/S: face-y send-north uses (ng+1)*nxt per layer ⇒ (ng+1)*nxt*nz
      need_ew = (oh_nghost + 1)*oh_ny_total*nz
      need_ns = (oh_nghost + 1)*oh_nx_total*nz

      if (need_ew <= oh_cap_ew .and. need_ns <= oh_cap_ns) return

      call logger%warning("ocean_halo_buffers_ensure_nz: growing halo buffers "// &
                          "mid-run (E/W: "//to_string(oh_cap_ew)//" -> "// &
                          to_string(need_ew)//", N/S: "//to_string(oh_cap_ns)//" -> "// &
                          to_string(need_ns)//"). "// &
                          "Call ocean_halo_reserve(nz, ng_wide) at init to avoid "// &
                          "a mid-run device reallocation (breaks UCX IPC handle reuse).")

      ! Grow E/W buffers if needed
      if (need_ew > oh_cap_ew) then
         !$acc exit data delete(oh_buf_send_east, oh_buf_recv_east, &
         !$acc&                 oh_buf_send_west, oh_buf_recv_west)
         deallocate (oh_buf_send_east, oh_buf_recv_east)
         deallocate (oh_buf_send_west, oh_buf_recv_west)
         allocate (oh_buf_send_east(need_ew), oh_buf_recv_east(need_ew))
         allocate (oh_buf_send_west(need_ew), oh_buf_recv_west(need_ew))
         !$acc enter data create(oh_buf_send_east, oh_buf_recv_east, &
         !$acc&                  oh_buf_send_west, oh_buf_recv_west)
         oh_cap_ew = need_ew
      end if

      ! Grow N/S buffers if needed
      if (need_ns > oh_cap_ns) then
         !$acc exit data delete(oh_buf_send_north, oh_buf_recv_north, &
         !$acc&                 oh_buf_send_south, oh_buf_recv_south)
         deallocate (oh_buf_send_north, oh_buf_recv_north)
         deallocate (oh_buf_send_south, oh_buf_recv_south)
         allocate (oh_buf_send_north(need_ns), oh_buf_recv_north(need_ns))
         allocate (oh_buf_send_south(need_ns), oh_buf_recv_south(need_ns))
         !$acc enter data create(oh_buf_send_north, oh_buf_recv_north, &
         !$acc&                  oh_buf_send_south, oh_buf_recv_south)
         oh_cap_ns = need_ns
      end if

   end subroutine ocean_halo_buffers_ensure_nz

   pure function ocean_halo_is_init() result(flag)
      !! True if ocean_halo_init has been called and not yet destroyed.
      logical :: flag
      flag = oh_initialised
   end function ocean_halo_is_init

   ! These predicates gate on DECOMPOSITION (px/py > 1), never on periodicity:
   ! a single-rank periodic domain wraps its ghosts locally, so there is no
   ! rank seam. Two traps they guard against: (1) a setup-time seam fill (e.g.
   ! the wet_mask land-mask exchange) must skip when px=py=1 — which also keeps
   ! non-MPI unit tests off the MPI runtime; (2) on a split axis the exchange
   ! does the periodic wrap over the rank link, so the solver's local
   ! ocean_periodic_wrap_* must be skipped there or it double-wraps with the
   ! wrong partner columns. (D4)

   pure function ocean_halo_is_decomposed() result(flag)
      !! True iff a genuine multi-rank seam exists (initialised, px>1 or py>1).
      logical :: flag
      flag = oh_initialised .and. (oh_decomp%px > 1 .or. oh_decomp%py > 1)
   end function ocean_halo_is_decomposed

   pure function ocean_halo_nranks() result(n)
      !! Number of ranks of the current decomposition (`px*py`); 1 when the halo layer is not initialised.
      integer :: n
      n = 1
      if (oh_initialised) n = max(1, oh_decomp%px*oh_decomp%py)
   end function ocean_halo_nranks

   pure subroutine ocean_halo_global_extent(i_start, j_start, nx_global, ny_global)
      !! Global physical extent and this rank's 1-based global offset
      !! (first owned cell).  Returns `(1, 1, 0, 0)` ("not available") unless
      !! the halo layer is currently initialised, so a stale decomposition
      !! from a destroyed engine is never reported.
      integer, intent(out) :: i_start, j_start, nx_global, ny_global
      if (.not. oh_initialised) then
         i_start = 1
         j_start = 1
         nx_global = 0
         ny_global = 0
         return
      end if
      i_start = oh_decomp%i_start
      j_start = oh_decomp%j_start
      nx_global = oh_decomp%nx_global
      ny_global = oh_decomp%ny_global
   end subroutine ocean_halo_global_extent

   pure function ocean_halo_is_decomposed_x() result(flag)
      !! True iff the X axis is split across ranks (px>1); skip the local x wrap.
      logical :: flag
      flag = oh_initialised .and. oh_decomp%px > 1
   end function ocean_halo_is_decomposed_x

   pure function ocean_halo_is_decomposed_y() result(flag)
      !! Y analogue of ocean_halo_is_decomposed_x (py>1).
      logical :: flag
      flag = oh_initialised .and. oh_decomp%py > 1
   end function ocean_halo_is_decomposed_y

   ! ==================================================================
   ! Centre-2D
   ! ==================================================================

   subroutine ocean_halo_centre_2d(fld, device_resident)
      !! Two-pass X-then-Y halo exchange for a cell-centred 2D field.
      real(wp), intent(inout) :: fld(oh_nx_total, oh_ny_total)
         !! Cell-centred 2D field (nx_total, ny_total)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory (no OpenACC directives).
         !! Default (.true.) is the normal device-resident path.

      call oh_count_centre_2d()
      call ocean_halo_centre_2d_impl(fld, oh_nghost, device_resident)
   end subroutine ocean_halo_centre_2d

   ! ==================================================================
   ! Centre-3D  (batched: one message per direction carrying all nz layers)
   ! ==================================================================

   subroutine ocean_halo_centre_3d(fld, nz, device_resident)
      !! Two-pass X-then-Y halo exchange for a cell-centred 3D field.
      !! Batched: packs ALL nz layers into one buffer per direction and
      !! posts ONE isend+irecv pair per needed direction (not per layer).
      !! Buffer index formula: ((L-1)*rows + (row-1))*width + k_within_strip
      !! where L=layer, rows=nyt, width=ng (centre X-pass).
      integer, intent(in) :: nz
         !! Number of vertical layers
      real(wp), intent(inout) :: fld(oh_nx_total, oh_ny_total, nz)
         !! Cell-centred 3D field (nx_total, ny_total, nz)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory (no OpenACC directives).
         !! Default (.true.) is the normal device-resident path.

      integer :: ng, nxl, nyl, nxt, nyt, j, k, L
      integer :: rk_e, rk_w, rk_n, rk_s
      integer :: nreq
      type(comm_t) :: comm
      type(request_t) :: reqs(MAX_REQS)
      type(MPI_Status) :: stats(MAX_REQS)
      logical :: need_e, need_w, need_n, need_s
      logical :: on_device
      integer :: strip_ew_3d, strip_ns_3d

      call oh_count_centre_3d()

      on_device = .true.
      if (present(device_resident)) on_device = device_resident

      ng = oh_nghost
      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = oh_nx_total
      nyt = oh_ny_total
      if (oh_decomp%px > 1 .or. oh_decomp%py > 1) comm = comm_env_compute_comm()

      call needs_flags(need_w, need_e, need_s, need_n)

      ! Ensure buffers are large enough for nz layers
      call ocean_halo_buffers_ensure_nz(nz)

      ! Batched strip sizes: ng elements per row per layer
      strip_ew_3d = ng*nyt*nz   ! centre X-pass: ng columns per j-row per layer
      strip_ns_3d = nxt*ng*nz   ! centre Y-pass: ng rows per i-col per layer

      ! ---- X pass ----
      if (oh_decomp%px == 1) then
         if (oh_periodic_x) then
            call ocean_periodic_wrap_centre_3d(fld, nxt, nyt, nz, nxl, nyl, ng, .true., .false.)
         end if
      else
         if (need_e) rk_e = ew_rank_east()
         if (need_w) rk_w = ew_rank_west()

         ! Pack: buffer index = ((L-1)*nyt + (j-1))*ng + k
         if (on_device) then
            if (need_e) then
               do concurrent(L=1:nz, j=1:nyt, k=1:ng)
                  oh_buf_send_east(((L - 1)*nyt + (j - 1))*ng + k) = fld(nxl + k, j, L)
               end do
            end if
            if (need_w) then
               do concurrent(L=1:nz, j=1:nyt, k=1:ng)
                  oh_buf_send_west(((L - 1)*nyt + (j - 1))*ng + k) = fld(ng + k, j, L)
               end do
            end if
         else
            if (need_e) then
               do L = 1, nz
                  do j = 1, nyt
                     do k = 1, ng
                        oh_buf_send_east(((L - 1)*nyt + (j - 1))*ng + k) = fld(nxl + k, j, L)
                     end do
                  end do
               end do
            end if
            if (need_w) then
               do L = 1, nz
                  do j = 1, nyt
                     do k = 1, ng
                        oh_buf_send_west(((L - 1)*nyt + (j - 1))*ng + k) = fld(ng + k, j, L)
                     end do
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_e) then
               !$acc host_data use_device(oh_buf_send_east, oh_buf_recv_east)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, strip_ew_3d, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, strip_ew_3d, rk_e, TAG_OC_E_TO_W, reqs(nreq))
               !$acc end host_data
            end if
            if (need_w) then
               !$acc host_data use_device(oh_buf_send_west, oh_buf_recv_west)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, strip_ew_3d, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, strip_ew_3d, rk_w, TAG_OC_W_TO_E, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_e) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, strip_ew_3d, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, strip_ew_3d, rk_e, TAG_OC_E_TO_W, reqs(nreq))
            end if
            if (need_w) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, strip_ew_3d, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, strip_ew_3d, rk_w, TAG_OC_W_TO_E, reqs(nreq))
            end if
         end if
         ! nreq = 2*(need_e + need_w); isends = nreq/2 (paired isend+irecv)
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         ! Unpack: X pass fills west ghosts (i=1..ng) and east ghosts (i=ng+nxl+1..nxt)
         if (on_device) then
            if (need_w) then
               do concurrent(L=1:nz, j=1:nyt, k=1:ng)
                  fld(k, j, L) = oh_buf_recv_west(((L - 1)*nyt + (j - 1))*ng + k)
               end do
            end if
            if (need_e) then
               do concurrent(L=1:nz, j=1:nyt, k=1:ng)
                  fld(ng + nxl + k, j, L) = oh_buf_recv_east(((L - 1)*nyt + (j - 1))*ng + k)
               end do
            end if
         else
            if (need_w) then
               do L = 1, nz
                  do j = 1, nyt
                     do k = 1, ng
                        fld(k, j, L) = oh_buf_recv_west(((L - 1)*nyt + (j - 1))*ng + k)
                     end do
                  end do
               end do
            end if
            if (need_e) then
               do L = 1, nz
                  do j = 1, nyt
                     do k = 1, ng
                        fld(ng + nxl + k, j, L) = oh_buf_recv_east(((L - 1)*nyt + (j - 1))*ng + k)
                     end do
                  end do
               end do
            end if
         end if
      end if

      ! ---- Y pass (spans full i=1..nxt including x-filled ghosts) ----
      if (oh_decomp%py == 1) then
         if (oh_periodic_y) then
            call ocean_periodic_wrap_centre_3d(fld, nxt, nyt, nz, nxl, nyl, ng, .false., .true.)
         end if
      else
         if (need_n) rk_n = ns_rank_north()
         if (need_s) rk_s = ns_rank_south()

         ! Pack: buffer index = ((L-1)*ng + (k-1))*nxt + j
         if (on_device) then
            if (need_n) then
               do concurrent(L=1:nz, k=1:ng, j=1:nxt)
                  oh_buf_send_north(((L - 1)*ng + (k - 1))*nxt + j) = fld(j, nyl + k, L)
               end do
            end if
            if (need_s) then
               do concurrent(L=1:nz, k=1:ng, j=1:nxt)
                  oh_buf_send_south(((L - 1)*ng + (k - 1))*nxt + j) = fld(j, ng + k, L)
               end do
            end if
         else
            if (need_n) then
               do L = 1, nz
                  do k = 1, ng
                     do j = 1, nxt
                        oh_buf_send_north(((L - 1)*ng + (k - 1))*nxt + j) = fld(j, nyl + k, L)
                     end do
                  end do
               end do
            end if
            if (need_s) then
               do L = 1, nz
                  do k = 1, ng
                     do j = 1, nxt
                        oh_buf_send_south(((L - 1)*ng + (k - 1))*nxt + j) = fld(j, ng + k, L)
                     end do
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_n) then
               !$acc host_data use_device(oh_buf_send_north, oh_buf_recv_north)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, strip_ns_3d, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, strip_ns_3d, rk_n, TAG_OC_N_TO_S, reqs(nreq))
               !$acc end host_data
            end if
            if (need_s) then
               !$acc host_data use_device(oh_buf_send_south, oh_buf_recv_south)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, strip_ns_3d, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, strip_ns_3d, rk_s, TAG_OC_S_TO_N, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_n) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, strip_ns_3d, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, strip_ns_3d, rk_n, TAG_OC_N_TO_S, reqs(nreq))
            end if
            if (need_s) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, strip_ns_3d, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, strip_ns_3d, rk_s, TAG_OC_S_TO_N, reqs(nreq))
            end if
         end if
         ! nreq = 2*(need_n + need_s); isends = nreq/2 (paired isend+irecv)
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         ! Unpack: Y pass fills south ghosts (j=1..ng) and north ghosts (j=ng+nyl+1..nyt)
         if (on_device) then
            if (need_s) then
               do concurrent(L=1:nz, k=1:ng, j=1:nxt)
                  fld(j, k, L) = oh_buf_recv_south(((L - 1)*ng + (k - 1))*nxt + j)
               end do
            end if
            if (need_n) then
               do concurrent(L=1:nz, k=1:ng, j=1:nxt)
                  fld(j, ng + nyl + k, L) = oh_buf_recv_north(((L - 1)*ng + (k - 1))*nxt + j)
               end do
            end if
         else
            if (need_s) then
               do L = 1, nz
                  do k = 1, ng
                     do j = 1, nxt
                        fld(j, k, L) = oh_buf_recv_south(((L - 1)*ng + (k - 1))*nxt + j)
                     end do
                  end do
               end do
            end if
            if (need_n) then
               do L = 1, nz
                  do k = 1, ng
                     do j = 1, nxt
                        fld(j, ng + nyl + k, L) = oh_buf_recv_north(((L - 1)*ng + (k - 1))*nxt + j)
                     end do
                  end do
               end do
            end if
         end if
      end if

   end subroutine ocean_halo_centre_3d

   ! ==================================================================
   ! Face-x-2D  (west rank owns the seam face)
   ! ==================================================================

   subroutine ocean_halo_face_x_2d(fld, device_resident)
      !! Two-pass X-then-Y halo exchange for a 2D x-face field.
      !!
      !! Index map (ng=nghost, nxl=nx_local):
      !!   Send EAST (ng+1 per j-row): source i = nxl+1..ng+nxl+1
      !!     (last i = ng+nxl+1 is owned seam face; first ng are pre-seam interior)
      !!     → fills east-nbr's i = 1..ng+1 (west ghosts + seam-copy overwrite)
      !!
      !!   Recv FROM EAST (ng per j-row):
      !!     east-nbr sends its i = ng+2..2*ng+1 → fills OUR east ghosts i = ng+nxl+2..ng+nxl+ng+1
      !!
      !!   Send WEST (ng per j-row): source i = ng+2..2*ng+1
      !!     → fills west-nbr's east ghosts
      !!
      !!   Recv FROM WEST (ng+1 per j-row):
      !!     west-nbr sends its owned seam + ng interior → fills OUR i = 1..ng+1
      real(wp), intent(inout) :: fld(oh_nx_total + 1, oh_ny_total)
         !! x-face field (nx_total+1, ny_total)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory (no OpenACC directives).
         !! Default (.true.) is the normal device-resident path.

      call oh_count_face_x_2d()
      call ocean_halo_face_x_2d_impl(fld, oh_nghost, device_resident)
   end subroutine ocean_halo_face_x_2d

   ! ==================================================================
   ! Face-x-3D  (batched: one message per direction carrying all nz layers)
   ! ==================================================================

   subroutine ocean_halo_face_x_3d(fld, nz, device_resident)
      !! Two-pass X-then-Y halo exchange for a 3D x-face field.
      !! Batched: packs ALL nz layers into one buffer per direction.
      !! Face-x ownership: west rank sends (ng+1)*nyt*nz eastward,
      !! east rank sends ng*nyt*nz westward (D1 asymmetry preserved).
      !! Y-pass strip is nxt1*ng*nz (full face-x i extent × ng rows × nz).
      integer, intent(in) :: nz
         !! Number of vertical layers
      real(wp), intent(inout) :: fld(oh_nx_total + 1, oh_ny_total, nz)
         !! x-face field (nx_total+1, ny_total, nz)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory (no OpenACC directives).
         !! Default (.true.) is the normal device-resident path.

      integer :: ng, nxl, nyl, nxt, nxt1, nyt, j, k, L
      integer :: rk_e, rk_w, rk_n, rk_s
      integer :: nreq
      type(comm_t) :: comm
      type(request_t) :: reqs(MAX_REQS)
      type(MPI_Status) :: stats(MAX_REQS)
      logical :: need_e, need_w, need_n, need_s
      logical :: on_device

      call oh_count_face_x_3d()

      on_device = .true.
      if (present(device_resident)) on_device = device_resident

      ng = oh_nghost
      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = oh_nx_total
      nxt1 = nxt + 1
      nyt = oh_ny_total
      if (oh_decomp%px > 1 .or. oh_decomp%py > 1) comm = comm_env_compute_comm()

      call needs_flags(need_w, need_e, need_s, need_n)

      ! Ensure buffers are large enough for nz layers
      call ocean_halo_buffers_ensure_nz(nz)

      ! ---- X pass ----
      if (oh_decomp%px == 1) then
         if (oh_periodic_x) then
            call ocean_periodic_wrap_face_x_3d(fld, nxt1, nyt, nz, nxl, nyl, ng, .true., .false.)
         end if
      else
         if (need_e) rk_e = ew_rank_east()
         if (need_w) rk_w = ew_rank_west()

         ! Send east: ng+1 per j-row per layer — my LAST ng+1 physical faces
         ! Pack: buffer index = ((L-1)*nyt + (j-1))*(ng+1) + k
         if (on_device) then
            if (need_e) then
               do concurrent(L=1:nz, j=1:nyt, k=1:ng + 1)
                  oh_buf_send_east(((L - 1)*nyt + (j - 1))*(ng + 1) + k) = fld(nxl + k, j, L)
               end do
            end if
            ! Send west: ng per j-row per layer (first ng interior faces after west-seam copy)
            if (need_w) then
               do concurrent(L=1:nz, j=1:nyt, k=1:ng)
                  oh_buf_send_west(((L - 1)*nyt + (j - 1))*ng + k) = fld(ng + 1 + k, j, L)
               end do
            end if
         else
            if (need_e) then
               do L = 1, nz
                  do j = 1, nyt
                     do k = 1, ng + 1
                        oh_buf_send_east(((L - 1)*nyt + (j - 1))*(ng + 1) + k) = fld(nxl + k, j, L)
                     end do
                  end do
               end do
            end if
            if (need_w) then
               do L = 1, nz
                  do j = 1, nyt
                     do k = 1, ng
                        oh_buf_send_west(((L - 1)*nyt + (j - 1))*ng + k) = fld(ng + 1 + k, j, L)
                     end do
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_e) then
               !$acc host_data use_device(oh_buf_send_east, oh_buf_recv_east)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, (ng + 1)*nyt*nz, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt*nz, rk_e, TAG_OC_E_TO_W, reqs(nreq))
               !$acc end host_data
            end if
            if (need_w) then
               !$acc host_data use_device(oh_buf_send_west, oh_buf_recv_west)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt*nz, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, (ng + 1)*nyt*nz, rk_w, TAG_OC_W_TO_E, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_e) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, (ng + 1)*nyt*nz, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt*nz, rk_e, TAG_OC_E_TO_W, reqs(nreq))
            end if
            if (need_w) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt*nz, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, (ng + 1)*nyt*nz, rk_w, TAG_OC_W_TO_E, reqs(nreq))
            end if
         end if
         ! nreq = 2*(need_e + need_w); isends = nreq/2 (paired isend+irecv)
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            ! Unpack recv-from-west: fills i=1..ng+1 (west ghosts + seam-copy)
            if (need_w) then
               do concurrent(L=1:nz, j=1:nyt, k=1:ng + 1)
                  fld(k, j, L) = oh_buf_recv_west(((L - 1)*nyt + (j - 1))*(ng + 1) + k)
               end do
            end if
            ! Unpack recv-from-east: fills east ghosts i=ng+nxl+2..ng+nxl+ng+1
            if (need_e) then
               do concurrent(L=1:nz, j=1:nyt, k=1:ng)
                  fld(ng + nxl + 1 + k, j, L) = oh_buf_recv_east(((L - 1)*nyt + (j - 1))*ng + k)
               end do
            end if
         else
            if (need_w) then
               do L = 1, nz
                  do j = 1, nyt
                     do k = 1, ng + 1
                        fld(k, j, L) = oh_buf_recv_west(((L - 1)*nyt + (j - 1))*(ng + 1) + k)
                     end do
                  end do
               end do
            end if
            if (need_e) then
               do L = 1, nz
                  do j = 1, nyt
                     do k = 1, ng
                        fld(ng + nxl + 1 + k, j, L) = oh_buf_recv_east(((L - 1)*nyt + (j - 1))*ng + k)
                     end do
                  end do
               end do
            end if
         end if
      end if

      ! ---- Y pass (spans full i=1..nxt1 including x-ghosts) ----
      if (oh_decomp%py == 1) then
         if (oh_periodic_y) then
            call ocean_periodic_wrap_face_x_3d(fld, nxt1, nyt, nz, nxl, nyl, ng, .false., .true.)
         end if
      else
         if (need_n) rk_n = ns_rank_north()
         if (need_s) rk_s = ns_rank_south()

         ! Pack Y-pass: buffer index = ((L-1)*ng + (k-1))*nxt1 + j
         if (on_device) then
            if (need_n) then
               do concurrent(L=1:nz, k=1:ng, j=1:nxt1)
                  oh_buf_send_north(((L - 1)*ng + (k - 1))*nxt1 + j) = fld(j, nyl + k, L)
               end do
            end if
            if (need_s) then
               do concurrent(L=1:nz, k=1:ng, j=1:nxt1)
                  oh_buf_send_south(((L - 1)*ng + (k - 1))*nxt1 + j) = fld(j, ng + k, L)
               end do
            end if
         else
            if (need_n) then
               do L = 1, nz
                  do k = 1, ng
                     do j = 1, nxt1
                        oh_buf_send_north(((L - 1)*ng + (k - 1))*nxt1 + j) = fld(j, nyl + k, L)
                     end do
                  end do
               end do
            end if
            if (need_s) then
               do L = 1, nz
                  do k = 1, ng
                     do j = 1, nxt1
                        oh_buf_send_south(((L - 1)*ng + (k - 1))*nxt1 + j) = fld(j, ng + k, L)
                     end do
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_n) then
               !$acc host_data use_device(oh_buf_send_north, oh_buf_recv_north)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, nxt1*ng*nz, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, nxt1*ng*nz, rk_n, TAG_OC_N_TO_S, reqs(nreq))
               !$acc end host_data
            end if
            if (need_s) then
               !$acc host_data use_device(oh_buf_send_south, oh_buf_recv_south)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, nxt1*ng*nz, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, nxt1*ng*nz, rk_s, TAG_OC_S_TO_N, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_n) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, nxt1*ng*nz, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, nxt1*ng*nz, rk_n, TAG_OC_N_TO_S, reqs(nreq))
            end if
            if (need_s) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, nxt1*ng*nz, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, nxt1*ng*nz, rk_s, TAG_OC_S_TO_N, reqs(nreq))
            end if
         end if
         ! nreq = 2*(need_n + need_s); isends = nreq/2 (paired isend+irecv)
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            if (need_s) then
               do concurrent(L=1:nz, k=1:ng, j=1:nxt1)
                  fld(j, k, L) = oh_buf_recv_south(((L - 1)*ng + (k - 1))*nxt1 + j)
               end do
            end if
            if (need_n) then
               do concurrent(L=1:nz, k=1:ng, j=1:nxt1)
                  fld(j, ng + nyl + k, L) = oh_buf_recv_north(((L - 1)*ng + (k - 1))*nxt1 + j)
               end do
            end if
         else
            if (need_s) then
               do L = 1, nz
                  do k = 1, ng
                     do j = 1, nxt1
                        fld(j, k, L) = oh_buf_recv_south(((L - 1)*ng + (k - 1))*nxt1 + j)
                     end do
                  end do
               end do
            end if
            if (need_n) then
               do L = 1, nz
                  do k = 1, ng
                     do j = 1, nxt1
                        fld(j, ng + nyl + k, L) = oh_buf_recv_north(((L - 1)*ng + (k - 1))*nxt1 + j)
                     end do
                  end do
               end do
            end if
         end if
      end if

   end subroutine ocean_halo_face_x_3d

   ! ==================================================================
   ! Face-y-2D  (south rank owns the seam face)
   ! ==================================================================

   subroutine ocean_halo_face_y_2d(fld, device_resident)
      !! Two-pass X-then-Y halo exchange for a 2D y-face field.
      !! Symmetric to face_x_2d with i↔j, x↔y.
      !!
      !! Index map (ng=nghost, nyl=ny_local):
      !!   Send NORTH (ng+1 per i-col): source j = nyl+1..ng+nyl+1
      !!     (last j = ng+nyl+1 is owned seam face; my j == north-nbr's j_N + nyl)
      !!     → fills north-nbr's j = 1..ng+1 (south ghosts + seam-copy)
      !!
      !!   Recv FROM NORTH (ng per i-col):
      !!     north-nbr sends j = ng+2..2*ng+1 → fills OUR north ghosts j = ng+nyl+2..ng+nyl+ng+1
      !!
      !!   Send SOUTH (ng per i-col): source j = ng+2..2*ng+1
      !!   Recv FROM SOUTH (ng+1 per i-col): fills OUR j = 1..ng+1
      real(wp), intent(inout) :: fld(oh_nx_total, oh_ny_total + 1)
         !! y-face field (nx_total, ny_total+1)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory (no OpenACC directives).
         !! Default (.true.) is the normal device-resident path.

      call oh_count_face_y_2d()
      call ocean_halo_face_y_2d_impl(fld, oh_nghost, device_resident)
   end subroutine ocean_halo_face_y_2d

   ! ==================================================================
   ! Face-y-3D  (batched: one message per direction carrying all nz layers)
   ! ==================================================================

   subroutine ocean_halo_face_y_3d(fld, nz, device_resident)
      !! Two-pass X-then-Y halo exchange for a 3D y-face field.
      !! Batched: packs ALL nz layers into one buffer per direction.
      !! Face-y ownership (D1): south rank sends (ng+1)*nxt*nz northward,
      !! north rank sends ng*nxt*nz southward.
      !! X-pass uses standard centre-style (ng per column per layer over nyt1 rows).
      integer, intent(in) :: nz
         !! Number of vertical layers
      real(wp), intent(inout) :: fld(oh_nx_total, oh_ny_total + 1, nz)
         !! y-face field (nx_total, ny_total+1, nz)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory (no OpenACC directives).
         !! Default (.true.) is the normal device-resident path.

      integer :: ng, nxl, nyl, nxt, nyt, nyt1, i, k, L
      integer :: rk_e, rk_w, rk_n, rk_s
      integer :: nreq
      type(comm_t) :: comm
      type(request_t) :: reqs(MAX_REQS)
      type(MPI_Status) :: stats(MAX_REQS)
      logical :: need_e, need_w, need_n, need_s
      logical :: on_device

      call oh_count_face_y_3d()

      on_device = .true.
      if (present(device_resident)) on_device = device_resident

      ng = oh_nghost
      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = oh_nx_total
      nyt = oh_ny_total
      nyt1 = nyt + 1
      if (oh_decomp%px > 1 .or. oh_decomp%py > 1) comm = comm_env_compute_comm()

      call needs_flags(need_w, need_e, need_s, need_n)

      ! Ensure buffers are large enough for nz layers
      call ocean_halo_buffers_ensure_nz(nz)

      ! ---- X pass: standard centre-style, full y-face extent 1..nyt1 ----
      if (oh_decomp%px == 1) then
         if (oh_periodic_x) then
            call ocean_periodic_wrap_face_y_3d(fld, nxt, nyt1, nz, nxl, nyl, ng, .true., .false.)
         end if
      else
         if (need_e) rk_e = ew_rank_east()
         if (need_w) rk_w = ew_rank_west()

         ! Pack X-pass: buffer index = ((L-1)*ng + (k-1))*nyt1 + i
         if (on_device) then
            if (need_e) then
               do concurrent(L=1:nz, k=1:ng, i=1:nyt1)
                  oh_buf_send_east(((L - 1)*ng + (k - 1))*nyt1 + i) = fld(nxl + k, i, L)
               end do
            end if
            if (need_w) then
               do concurrent(L=1:nz, k=1:ng, i=1:nyt1)
                  oh_buf_send_west(((L - 1)*ng + (k - 1))*nyt1 + i) = fld(ng + k, i, L)
               end do
            end if
         else
            if (need_e) then
               do L = 1, nz
                  do k = 1, ng
                     do i = 1, nyt1
                        oh_buf_send_east(((L - 1)*ng + (k - 1))*nyt1 + i) = fld(nxl + k, i, L)
                     end do
                  end do
               end do
            end if
            if (need_w) then
               do L = 1, nz
                  do k = 1, ng
                     do i = 1, nyt1
                        oh_buf_send_west(((L - 1)*ng + (k - 1))*nyt1 + i) = fld(ng + k, i, L)
                     end do
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_e) then
               !$acc host_data use_device(oh_buf_send_east, oh_buf_recv_east)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, ng*nyt1*nz, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt1*nz, rk_e, TAG_OC_E_TO_W, reqs(nreq))
               !$acc end host_data
            end if
            if (need_w) then
               !$acc host_data use_device(oh_buf_send_west, oh_buf_recv_west)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt1*nz, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, ng*nyt1*nz, rk_w, TAG_OC_W_TO_E, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_e) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, ng*nyt1*nz, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt1*nz, rk_e, TAG_OC_E_TO_W, reqs(nreq))
            end if
            if (need_w) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt1*nz, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, ng*nyt1*nz, rk_w, TAG_OC_W_TO_E, reqs(nreq))
            end if
         end if
         ! nreq = 2*(need_e + need_w); isends = nreq/2 (paired isend+irecv)
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            if (need_w) then
               do concurrent(L=1:nz, k=1:ng, i=1:nyt1)
                  fld(k, i, L) = oh_buf_recv_west(((L - 1)*ng + (k - 1))*nyt1 + i)
               end do
            end if
            if (need_e) then
               do concurrent(L=1:nz, k=1:ng, i=1:nyt1)
                  fld(ng + nxl + k, i, L) = oh_buf_recv_east(((L - 1)*ng + (k - 1))*nyt1 + i)
               end do
            end if
         else
            if (need_w) then
               do L = 1, nz
                  do k = 1, ng
                     do i = 1, nyt1
                        fld(k, i, L) = oh_buf_recv_west(((L - 1)*ng + (k - 1))*nyt1 + i)
                     end do
                  end do
               end do
            end if
            if (need_e) then
               do L = 1, nz
                  do k = 1, ng
                     do i = 1, nyt1
                        fld(ng + nxl + k, i, L) = oh_buf_recv_east(((L - 1)*ng + (k - 1))*nyt1 + i)
                     end do
                  end do
               end do
            end if
         end if
      end if

      ! ---- Y pass: ownership — south rank owns seam face ----
      if (oh_decomp%py == 1) then
         if (oh_periodic_y) then
            call ocean_periodic_wrap_face_y_3d(fld, nxt, nyt1, nz, nxl, nyl, ng, .false., .true.)
         end if
      else
         if (need_n) rk_n = ns_rank_north()
         if (need_s) rk_s = ns_rank_south()

         ! Pack Y-pass: buffer index = ((L-1)*nxt + (i-1))*(ng+1) + k (send-north, ng+1 per col)
         ! and ((L-1)*nxt + (i-1))*ng + k (send-south, ng per col)
         if (on_device) then
            ! Send north: ng+1 per i-col per layer
            if (need_n) then
               do concurrent(L=1:nz, i=1:nxt, k=1:ng + 1)
                  oh_buf_send_north(((L - 1)*nxt + (i - 1))*(ng + 1) + k) = fld(i, nyl + k, L)
               end do
            end if
            ! Send south: ng per i-col per layer
            if (need_s) then
               do concurrent(L=1:nz, i=1:nxt, k=1:ng)
                  oh_buf_send_south(((L - 1)*nxt + (i - 1))*ng + k) = fld(i, ng + 1 + k, L)
               end do
            end if
         else
            if (need_n) then
               do L = 1, nz
                  do i = 1, nxt
                     do k = 1, ng + 1
                        oh_buf_send_north(((L - 1)*nxt + (i - 1))*(ng + 1) + k) = fld(i, nyl + k, L)
                     end do
                  end do
               end do
            end if
            if (need_s) then
               do L = 1, nz
                  do i = 1, nxt
                     do k = 1, ng
                        oh_buf_send_south(((L - 1)*nxt + (i - 1))*ng + k) = fld(i, ng + 1 + k, L)
                     end do
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_n) then
               !$acc host_data use_device(oh_buf_send_north, oh_buf_recv_north)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, (ng + 1)*nxt*nz, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, ng*nxt*nz, rk_n, TAG_OC_N_TO_S, reqs(nreq))
               !$acc end host_data
            end if
            if (need_s) then
               !$acc host_data use_device(oh_buf_send_south, oh_buf_recv_south)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, ng*nxt*nz, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, (ng + 1)*nxt*nz, rk_s, TAG_OC_S_TO_N, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_n) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, (ng + 1)*nxt*nz, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, ng*nxt*nz, rk_n, TAG_OC_N_TO_S, reqs(nreq))
            end if
            if (need_s) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, ng*nxt*nz, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, (ng + 1)*nxt*nz, rk_s, TAG_OC_S_TO_N, reqs(nreq))
            end if
         end if
         ! nreq = 2*(need_n + need_s); isends = nreq/2 (paired isend+irecv)
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            ! Recv from south (ng+1 per i-col per layer) → fills south ghosts + seam-copy j=1..ng+1
            if (need_s) then
               do concurrent(L=1:nz, i=1:nxt, k=1:ng + 1)
                  fld(i, k, L) = oh_buf_recv_south(((L - 1)*nxt + (i - 1))*(ng + 1) + k)
               end do
            end if
            ! Recv from north (ng per i-col per layer) → fills north ghosts j=ng+nyl+2..ng+nyl+ng+1
            if (need_n) then
               do concurrent(L=1:nz, i=1:nxt, k=1:ng)
                  fld(i, ng + nyl + 1 + k, L) = oh_buf_recv_north(((L - 1)*nxt + (i - 1))*ng + k)
               end do
            end if
         else
            if (need_s) then
               do L = 1, nz
                  do i = 1, nxt
                     do k = 1, ng + 1
                        fld(i, k, L) = oh_buf_recv_south(((L - 1)*nxt + (i - 1))*(ng + 1) + k)
                     end do
                  end do
               end do
            end if
            if (need_n) then
               do L = 1, nz
                  do i = 1, nxt
                     do k = 1, ng
                        fld(i, ng + nyl + 1 + k, L) = oh_buf_recv_north(((L - 1)*nxt + (i - 1))*ng + k)
                     end do
                  end do
               end do
            end if
         end if
      end if

   end subroutine ocean_halo_face_y_3d

   ! ==================================================================
   ! Grouped barotropic exchange
   ! ==================================================================

   subroutine ocean_halo_bt_group_2d(eta, ubt, vbt, device_resident)
      !! Single-call two-pass exchange of three barotropic fields.
      !! Calls the three individual 2D exchanges in order, which each
      !! run their own full two-pass X-then-Y exchange.
      real(wp), intent(inout) :: eta(oh_nx_total, oh_ny_total)
         !! Barotropic sea-surface height (nx_total x ny_total)
      real(wp), intent(inout) :: ubt(oh_nx_total + 1, oh_ny_total)
         !! Barotropic u-transport (nx_total+1 x ny_total)
      real(wp), intent(inout) :: vbt(oh_nx_total, oh_ny_total + 1)
         !! Barotropic v-transport (nx_total x ny_total+1)
      logical, intent(in), optional :: device_resident
         !! Forwarded to the three individual exchanges.  See centre_2d.

      call oh_count_bt_group()
      call oh_count_suppress_on()
      call ocean_halo_centre_2d(eta, device_resident)
      call ocean_halo_face_x_2d(ubt, device_resident)
      call ocean_halo_face_y_2d(vbt, device_resident)
      call oh_count_suppress_off()
   end subroutine ocean_halo_bt_group_2d

   subroutine ocean_halo_face_pair_2d(u, v, device_resident)
      !! Two-pass X-then-Y halo exchange of an x-face / y-face pair `(u, v)` with ONE
      !! message per direction and ONE `waitall` per pass (2 instead of 4 per call: half
      !! the messages and waitalls of `ocean_halo_face_x` + `ocean_halo_face_y`).
      !! Bitwise equal to the two single exchanges, which is what the sea-ice C-grid
      !! dynamics' decomposition cases pin: the passes of the two fields are independent
      !! (the Y pass of a field reads that field's own X-pass ghost columns, never the
      !! other field's), so bundling the X passes together and the Y passes together
      !! reorders nothing a field reads.  The corner (two-pass) semantics are therefore
      !! unchanged.  Ownership is that of the single exchanges (D1: the west/south rank
      !! owns a seam face; u sends `ng + 1` columns east, v `ng`).  Each direction's
      !! buffer holds the u strip then the v strip (`blk_pack`, i fastest); the persistent
      !! halo buffers are used (capacity `2 (ng + 1) n`, ensured once), no allocation per call.
      real(wp), intent(inout) :: u(oh_nx_total + 1, oh_ny_total)
         !! x-face field (nx_total+1 x ny_total).
      real(wp), intent(inout) :: v(oh_nx_total, oh_ny_total + 1)
         !! y-face field (nx_total x ny_total+1).
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory.  Default (.true.) is device-resident.

      integer :: nxl, nyl, nxt, nxt1, nyt, nyt1, ng
      integer :: rk_e, rk_w, rk_n, rk_s
      integer :: nreq, nu, nv
      type(comm_t) :: comm
      type(request_t) :: reqs(MAX_REQS)
      type(MPI_Status) :: stats(MAX_REQS)
      logical :: need_e, need_w, need_n, need_s
      logical :: on_device

      on_device = .true.
      if (present(device_resident)) on_device = device_resident
      call oh_count_face_x_2d()
      call oh_count_face_y_2d()
      call ocean_halo_buffers_ensure_nz(2)

      ng = oh_nghost
      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = nxl + 2*ng
      nxt1 = nxt + 1
      nyt = nyl + 2*ng
      nyt1 = nyt + 1
      if (oh_decomp%px > 1 .or. oh_decomp%py > 1) comm = comm_env_compute_comm()
      call needs_flags(need_w, need_e, need_s, need_n)

      ! ---- X pass ----
      if (oh_decomp%px == 1) then
         if (oh_periodic_x) then
            call ocean_periodic_wrap_face_x_2d(u, nxt1, nyt, nxl, nyl, ng, .true., .false.)
            call ocean_periodic_wrap_face_y_2d(v, nxt, nyt1, nxl, nyl, ng, .true., .false.)
         end if
      else
         if (need_e) rk_e = ew_rank_east()
         if (need_w) rk_w = ew_rank_west()
         nu = (ng + 1)*nyt
         nv = ng*nyt1
         call profiler_start("facepair_xchg_pack")
         call blk_pack_uv2(on_device, nxt1, nyt, u, nxt, nyt1, v, oh_cap_ew, &
                           need_e, nxl + 1, 1, ng + 1, nyt, nxl + 1, 1, ng, nyt1, oh_buf_send_east, &
                           need_w, ng + 2, 1, ng, nyt, ng + 1, 1, ng, nyt1, oh_buf_send_west)
         !$acc wait(1)  ! packed (async(1)) before MPI reads the send buffers
         call profiler_stop("facepair_xchg_pack")
         call profiler_start("facepair_xchg_mpi")
         nreq = 0
         if (on_device) then
            if (need_e) then
               !$acc host_data use_device(oh_buf_send_east, oh_buf_recv_east)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, nu + nv, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt + nv, rk_e, TAG_OC_E_TO_W, reqs(nreq))
               !$acc end host_data
            end if
            if (need_w) then
               !$acc host_data use_device(oh_buf_send_west, oh_buf_recv_west)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt + nv, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, nu + nv, rk_w, TAG_OC_W_TO_E, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_e) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, nu + nv, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt + nv, rk_e, TAG_OC_E_TO_W, reqs(nreq))
            end if
            if (need_w) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt + nv, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, nu + nv, rk_w, TAG_OC_W_TO_E, reqs(nreq))
            end if
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if
         call profiler_stop("facepair_xchg_mpi")
         call profiler_start("facepair_xchg_unpack")
         call blk_unpack_uv2(on_device, nxt1, nyt, u, nxt, nyt1, v, oh_cap_ew, &
                             need_w, 1, 1, ng + 1, nyt, 1, 1, ng, nyt1, oh_buf_recv_west, &
                             need_e, ng + nxl + 2, 1, ng, nyt, ng + nxl + 1, 1, ng, nyt1, oh_buf_recv_east)
         call profiler_stop("facepair_xchg_unpack")
      end if

      ! ---- Y pass (spans the full i extent, x ghosts included) ----
      if (oh_decomp%py == 1) then
         if (oh_periodic_y) then
            call ocean_periodic_wrap_face_x_2d(u, nxt1, nyt, nxl, nyl, ng, .false., .true.)
            call ocean_periodic_wrap_face_y_2d(v, nxt, nyt1, nxl, nyl, ng, .false., .true.)
         end if
      else
         if (need_n) rk_n = ns_rank_north()
         if (need_s) rk_s = ns_rank_south()
         nu = ng*nxt1
         nv = (ng + 1)*nxt
         call profiler_start("facepair_xchg_pack")
         call blk_pack_uv2(on_device, nxt1, nyt, u, nxt, nyt1, v, oh_cap_ns, &
                           need_n, 1, nyl + 1, nxt1, ng, 1, nyl + 1, nxt, ng + 1, oh_buf_send_north, &
                           need_s, 1, ng + 1, nxt1, ng, 1, ng + 2, nxt, ng, oh_buf_send_south)
         !$acc wait(1)  ! packed (async(1)) before MPI reads the send buffers
         call profiler_stop("facepair_xchg_pack")
         call profiler_start("facepair_xchg_mpi")
         nreq = 0
         if (on_device) then
            if (need_n) then
               !$acc host_data use_device(oh_buf_send_north, oh_buf_recv_north)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, nu + nv, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, nu + ng*nxt, rk_n, TAG_OC_N_TO_S, reqs(nreq))
               !$acc end host_data
            end if
            if (need_s) then
               !$acc host_data use_device(oh_buf_send_south, oh_buf_recv_south)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, nu + ng*nxt, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, nu + nv, rk_s, TAG_OC_S_TO_N, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_n) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, nu + nv, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, nu + ng*nxt, rk_n, TAG_OC_N_TO_S, reqs(nreq))
            end if
            if (need_s) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, nu + ng*nxt, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, nu + nv, rk_s, TAG_OC_S_TO_N, reqs(nreq))
            end if
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if
         call profiler_stop("facepair_xchg_mpi")
         call profiler_start("facepair_xchg_unpack")
         call blk_unpack_uv2(on_device, nxt1, nyt, u, nxt, nyt1, v, oh_cap_ns, &
                             need_s, 1, 1, nxt1, ng, 1, 1, nxt, ng + 1, oh_buf_recv_south, &
                             need_n, 1, ng + nyl + 1, nxt1, ng, 1, ng + nyl + 2, nxt, ng, oh_buf_recv_north)
         call profiler_stop("facepair_xchg_unpack")
      end if
      !$acc wait(1)  ! the unpacks run on async(1): the halos are filled on return
   end subroutine ocean_halo_face_pair_2d

   ! ------------------------------------------------------------------
   ! Batched centre-staggered 3-D exchange of SEVERAL fields (h + every tracer): one message per
   ! neighbour per pass for the whole group instead of one exchange (two MPI rounds) per field.
   ! Usage (all fields of one group share nz):
   !    call ocean_halo_centre_group_begin(nz, nfield)
   !    do pass = 1, 2                                   ! 1 = X, 2 = Y (two-pass corner rule)
   !       do f = 1, nfield: call ocean_halo_centre_group_pack(fld_f, f, pass)
   !       call ocean_halo_centre_group_exchange(pass)
   !       do f = 1, nfield: call ocean_halo_centre_group_unpack(fld_f, f, pass)
   !    end do
   !    call ocean_halo_centre_group_end()
   ! Field f occupies [(f-1)*strip + 1, f*strip] of each buffer, with the SAME index map as
   ! `ocean_halo_centre_3d`, so every field's values are bitwise those of the single-field
   ! exchange (the fields are independent; all X passes then all Y passes reorders nothing a field
   ! reads). Device pack/unpack kernels are queued on async(1); the exchange waits for the packs
   ! before MPI reads the buffers, and `_end` waits for the unpacks. A pass on an axis that is not
   ! split runs the local periodic wrap per field instead (synchronously, after draining the
   ! queue). Host-resident groups are not supported (`device_resident` must be omitted/.true.).
   ! ------------------------------------------------------------------
   subroutine ocean_halo_centre_group_begin(nz, nfield)
      integer, intent(in) :: nz, nfield
      if (grp_open) error stop "ocean_halo_centre_group_begin: a group is already open"
      if (nz < 1 .or. nfield < 1) error stop "ocean_halo_centre_group_begin: empty group"
      call ocean_halo_buffers_ensure_nz(nz*nfield)
      grp_open = .true.
      grp_nz = nz
      grp_nf = nfield
   end subroutine ocean_halo_centre_group_begin

   subroutine ocean_halo_centre_group_pack(fld, slot, pass)
      real(wp), intent(inout) :: fld(oh_nx_total, oh_ny_total, grp_nz)
      integer, intent(in) :: slot, pass
      integer :: ng, nxl, nyl, nxt, nyt, nz, off
      logical :: need_e, need_w, need_n, need_s

      if (.not. grp_open .or. slot < 1 .or. slot > grp_nf) error stop "ocean_halo_centre_group_pack: bad slot"
      ! One logical centre_3d exchange per field, as the per-field path counts it: bump on the x pass
      ! only (the direction-split drain sends pass 1 and pass 2 in separate calls).
      if (pass == 1) call oh_count_centre_3d()
      ng = oh_nghost
      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = oh_nx_total
      nyt = oh_ny_total
      nz = grp_nz
      call needs_flags(need_w, need_e, need_s, need_n)
      if (pass == 1) then
         if (oh_decomp%px == 1) then
            if (oh_periodic_x) then
               !$acc wait(1)
               call ocean_periodic_wrap_centre_3d(fld, nxt, nyt, nz, nxl, nyl, ng, .true., .false.)
            end if
            return
         end if
         off = (slot - 1)*ng*nyt*nz
         call grp_pack_x(nxt, nyt, nz, ng, nxl, fld, need_e, need_w, oh_cap_ew, off, oh_buf_send_east, &
                         oh_buf_send_west)
      else
         if (oh_decomp%py == 1) then
            if (oh_periodic_y) then
               !$acc wait(1)
               call ocean_periodic_wrap_centre_3d(fld, nxt, nyt, nz, nxl, nyl, ng, .false., .true.)
            end if
            return
         end if
         off = (slot - 1)*nxt*ng*nz
         call grp_pack_y(nxt, nyt, nz, ng, nyl, fld, need_n, need_s, oh_cap_ns, off, oh_buf_send_north, &
                         oh_buf_send_south)
      end if
   end subroutine ocean_halo_centre_group_pack

   subroutine ocean_halo_centre_group_exchange(pass)
      integer, intent(in) :: pass
      integer :: ng, nyt, nxt, nz, ntot, nreq, rk_e, rk_w, rk_n, rk_s
      logical :: need_e, need_w, need_n, need_s
      type(comm_t) :: comm
      type(request_t) :: reqs(MAX_REQS)
      type(MPI_Status) :: stats(MAX_REQS)

      if (.not. grp_open) error stop "ocean_halo_centre_group_exchange: no open group"
      ng = oh_nghost
      nxt = oh_nx_total
      nyt = oh_ny_total
      nz = grp_nz
      call needs_flags(need_w, need_e, need_s, need_n)
      nreq = 0
      if (pass == 1) then
         if (oh_decomp%px == 1) return
         !$acc wait(1)  ! the async packs are done before MPI reads the send buffers
         comm = comm_env_compute_comm()
         ntot = ng*nyt*nz*grp_nf
         if (need_e) rk_e = ew_rank_east()
         if (need_w) rk_w = ew_rank_west()
         if (need_e) then
            !$acc host_data use_device(oh_buf_send_east, oh_buf_recv_east)
            nreq = nreq + 1
            call HALO_ISEND_N(comm, oh_buf_send_east, ntot, rk_e, TAG_OC_W_TO_E, reqs(nreq))
            nreq = nreq + 1
            call HALO_IRECV_N(comm, oh_buf_recv_east, ntot, rk_e, TAG_OC_E_TO_W, reqs(nreq))
            !$acc end host_data
         end if
         if (need_w) then
            !$acc host_data use_device(oh_buf_send_west, oh_buf_recv_west)
            nreq = nreq + 1
            call HALO_ISEND_N(comm, oh_buf_send_west, ntot, rk_w, TAG_OC_E_TO_W, reqs(nreq))
            nreq = nreq + 1
            call HALO_IRECV_N(comm, oh_buf_recv_west, ntot, rk_w, TAG_OC_W_TO_E, reqs(nreq))
            !$acc end host_data
         end if
      else
         if (oh_decomp%py == 1) return
         !$acc wait(1)
         comm = comm_env_compute_comm()
         ntot = nxt*ng*nz*grp_nf
         if (need_n) rk_n = ns_rank_north()
         if (need_s) rk_s = ns_rank_south()
         if (need_n) then
            !$acc host_data use_device(oh_buf_send_north, oh_buf_recv_north)
            nreq = nreq + 1
            call HALO_ISEND_N(comm, oh_buf_send_north, ntot, rk_n, TAG_OC_S_TO_N, reqs(nreq))
            nreq = nreq + 1
            call HALO_IRECV_N(comm, oh_buf_recv_north, ntot, rk_n, TAG_OC_N_TO_S, reqs(nreq))
            !$acc end host_data
         end if
         if (need_s) then
            !$acc host_data use_device(oh_buf_send_south, oh_buf_recv_south)
            nreq = nreq + 1
            call HALO_ISEND_N(comm, oh_buf_send_south, ntot, rk_s, TAG_OC_N_TO_S, reqs(nreq))
            nreq = nreq + 1
            call HALO_IRECV_N(comm, oh_buf_recv_south, ntot, rk_s, TAG_OC_S_TO_N, reqs(nreq))
            !$acc end host_data
         end if
      end if
      if (nreq > 0) then
         call oh_count_msgs(nreq/2)
         call waitall(reqs(1:nreq), stats(1:nreq))
      end if
   end subroutine ocean_halo_centre_group_exchange

   subroutine ocean_halo_centre_group_unpack(fld, slot, pass)
      real(wp), intent(inout) :: fld(oh_nx_total, oh_ny_total, grp_nz)
      integer, intent(in) :: slot, pass
      integer :: ng, nxl, nyl, nxt, nyt, nz, off
      logical :: need_e, need_w, need_n, need_s

      if (.not. grp_open .or. slot < 1 .or. slot > grp_nf) error stop "ocean_halo_centre_group_unpack: bad slot"
      ng = oh_nghost
      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = oh_nx_total
      nyt = oh_ny_total
      nz = grp_nz
      call needs_flags(need_w, need_e, need_s, need_n)
      if (pass == 1) then
         if (oh_decomp%px == 1) return
         off = (slot - 1)*ng*nyt*nz
         call grp_unpack_x(nxt, nyt, nz, ng, nxl, fld, need_e, need_w, oh_cap_ew, off, oh_buf_recv_east, &
                           oh_buf_recv_west)
      else
         if (oh_decomp%py == 1) return
         off = (slot - 1)*nxt*ng*nz
         call grp_unpack_y(nxt, nyt, nz, ng, nyl, fld, need_n, need_s, oh_cap_ns, off, oh_buf_recv_north, &
                           oh_buf_recv_south)
      end if
   end subroutine ocean_halo_centre_group_unpack

   subroutine ocean_halo_centre_group_end()
      if (.not. grp_open) error stop "ocean_halo_centre_group_end: no open group"
      !$acc wait(1)  ! the async unpacks are done: every field's halo is filled on return
      grp_open = .false.
   end subroutine ocean_halo_centre_group_end

   subroutine grp_pack_x(nxt, nyt, nz, ng, nxl, fld, need_e, need_w, ncap, off, be, bw)
      !! X-pass pack of one group field (same index map as `ocean_halo_centre_3d`), async(1).
      integer, intent(in) :: nxt, nyt, nz, ng, nxl, ncap, off
      real(wp), intent(in) :: fld(nxt, nyt, nz)
      logical, intent(in) :: need_e, need_w
      real(wp), intent(inout) :: be(ncap), bw(ncap)
      integer :: L, j, k
      !$acc kernels async(1)
      do concurrent(L=1:nz, j=1:nyt, k=1:ng)
         if (need_e) be(off + ((L - 1)*nyt + (j - 1))*ng + k) = fld(nxl + k, j, L)
         if (need_w) bw(off + ((L - 1)*nyt + (j - 1))*ng + k) = fld(ng + k, j, L)
      end do
      !$acc end kernels
   end subroutine grp_pack_x

   subroutine grp_unpack_x(nxt, nyt, nz, ng, nxl, fld, need_e, need_w, ncap, off, be, bw)
      !! X-pass unpack of one group field, async(1).
      integer, intent(in) :: nxt, nyt, nz, ng, nxl, ncap, off
      real(wp), intent(inout) :: fld(nxt, nyt, nz)
      logical, intent(in) :: need_e, need_w
      real(wp), intent(in) :: be(ncap), bw(ncap)
      integer :: L, j, k
      !$acc kernels async(1)
      do concurrent(L=1:nz, j=1:nyt, k=1:ng)
         if (need_w) fld(k, j, L) = bw(off + ((L - 1)*nyt + (j - 1))*ng + k)
         if (need_e) fld(ng + nxl + k, j, L) = be(off + ((L - 1)*nyt + (j - 1))*ng + k)
      end do
      !$acc end kernels
   end subroutine grp_unpack_x

   subroutine grp_pack_y(nxt, nyt, nz, ng, nyl, fld, need_n, need_s, ncap, off, bn, bs)
      !! Y-pass pack of one group field (full i extent, x ghosts included), async(1).
      integer, intent(in) :: nxt, nyt, nz, ng, nyl, ncap, off
      real(wp), intent(in) :: fld(nxt, nyt, nz)
      logical, intent(in) :: need_n, need_s
      real(wp), intent(inout) :: bn(ncap), bs(ncap)
      integer :: L, k, j
      !$acc kernels async(1)
      do concurrent(L=1:nz, k=1:ng, j=1:nxt)
         if (need_n) bn(off + ((L - 1)*ng + (k - 1))*nxt + j) = fld(j, nyl + k, L)
         if (need_s) bs(off + ((L - 1)*ng + (k - 1))*nxt + j) = fld(j, ng + k, L)
      end do
      !$acc end kernels
   end subroutine grp_pack_y

   subroutine grp_unpack_y(nxt, nyt, nz, ng, nyl, fld, need_n, need_s, ncap, off, bn, bs)
      !! Y-pass unpack of one group field, async(1).
      integer, intent(in) :: nxt, nyt, nz, ng, nyl, ncap, off
      real(wp), intent(inout) :: fld(nxt, nyt, nz)
      logical, intent(in) :: need_n, need_s
      real(wp), intent(in) :: bn(ncap), bs(ncap)
      integer :: L, k, j
      !$acc kernels async(1)
      do concurrent(L=1:nz, k=1:ng, j=1:nxt)
         if (need_s) fld(j, k, L) = bs(off + ((L - 1)*ng + (k - 1))*nxt + j)
         if (need_n) fld(j, ng + nyl + k, L) = bn(off + ((L - 1)*ng + (k - 1))*nxt + j)
      end do
      !$acc end kernels
   end subroutine grp_unpack_y

   subroutine blk_pack_uv2(on_dev, nxu, nyu, u, nxv, nyv, v, ncap, &
                           do1, ui1, uj1, una1, unb1, vi1, vj1, vna1, vnb1, buf1, &
                           do2, ui2, uj2, una2, unb2, vi2, vj2, vna2, vnb2, buf2)
      !! `blk_pack` of a u block then a v block into each of TWO buffers, in ONE kernel.
      !! Buffer `d` (when `dod`) receives `u(uid:uid+unad-1, ujd:ujd+unbd-1)` at `bufd(1:)`
      !! then `v(vid:..., vjd:...)` right after it (offset `unad*unbd`), i fastest: exactly the
      !! layout of the four `blk_pack` calls of one pass of `ocean_halo_face_pair_2d`, so the
      !! messages are byte-identical. One launch (and one stream sync) per pass instead of four:
      !! the face pair is exchanged every sea-ice EVP subcycle, where the copies themselves are
      !! a few microseconds and the per-launch overhead dominated.
      logical, intent(in) :: on_dev, do1, do2
      integer, intent(in) :: nxu, nyu, nxv, nyv, ncap
      integer, intent(in) :: ui1, uj1, una1, unb1, vi1, vj1, vna1, vnb1
      integer, intent(in) :: ui2, uj2, una2, unb2, vi2, vj2, vna2, vnb2
      real(wp), intent(in) :: u(nxu, nyu), v(nxv, nyv)
      real(wp), intent(inout) :: buf1(ncap), buf2(ncap)
      integer :: d, m, mm, a, b, nu1, nu2, n1, n2, nmax

      nu1 = una1*unb1
      n1 = 0
      if (do1) n1 = nu1 + vna1*vnb1
      nu2 = una2*unb2
      n2 = 0
      if (do2) n2 = nu2 + vna2*vnb2
      nmax = max(n1, n2)
      if (nmax == 0) return
      if (on_dev) then
         !$acc kernels async(1)
         do concurrent(d=1:2, m=1:nmax) local(mm, a, b)
            if (d == 1 .and. m <= n1) then
               if (m <= nu1) then
                  a = mod(m - 1, una1) + 1
                  b = (m - 1)/una1 + 1
                  buf1(m) = u(ui1 + a - 1, uj1 + b - 1)
               else
                  mm = m - nu1
                  a = mod(mm - 1, vna1) + 1
                  b = (mm - 1)/vna1 + 1
                  buf1(m) = v(vi1 + a - 1, vj1 + b - 1)
               end if
            else if (d == 2 .and. m <= n2) then
               if (m <= nu2) then
                  a = mod(m - 1, una2) + 1
                  b = (m - 1)/una2 + 1
                  buf2(m) = u(ui2 + a - 1, uj2 + b - 1)
               else
                  mm = m - nu2
                  a = mod(mm - 1, vna2) + 1
                  b = (mm - 1)/vna2 + 1
                  buf2(m) = v(vi2 + a - 1, vj2 + b - 1)
               end if
            end if
         end do
         !$acc end kernels
      else
         if (do1) then
            call blk_pack(.false., nxu, nyu, u, ui1, uj1, una1, unb1, buf1, ncap, 0)
            call blk_pack(.false., nxv, nyv, v, vi1, vj1, vna1, vnb1, buf1, ncap, nu1)
         end if
         if (do2) then
            call blk_pack(.false., nxu, nyu, u, ui2, uj2, una2, unb2, buf2, ncap, 0)
            call blk_pack(.false., nxv, nyv, v, vi2, vj2, vna2, vnb2, buf2, ncap, nu2)
         end if
      end if
   end subroutine blk_pack_uv2

   subroutine blk_unpack_uv2(on_dev, nxu, nyu, u, nxv, nyv, v, ncap, &
                             do1, ui1, uj1, una1, unb1, vi1, vj1, vna1, vnb1, buf1, &
                             do2, ui2, uj2, una2, unb2, vi2, vj2, vna2, vnb2, buf2)
      !! Inverse of `blk_pack_uv2`: ONE kernel unpacks both buffers' u and v blocks. The four
      !! target blocks of one pass are disjoint (west vs east ghosts, u vs v arrays), so the
      !! fused writes are race-free and the result equals the four `blk_unpack` calls.
      logical, intent(in) :: on_dev, do1, do2
      integer, intent(in) :: nxu, nyu, nxv, nyv, ncap
      integer, intent(in) :: ui1, uj1, una1, unb1, vi1, vj1, vna1, vnb1
      integer, intent(in) :: ui2, uj2, una2, unb2, vi2, vj2, vna2, vnb2
      real(wp), intent(inout) :: u(nxu, nyu), v(nxv, nyv)
      real(wp), intent(in) :: buf1(ncap), buf2(ncap)
      integer :: d, m, mm, a, b, nu1, nu2, n1, n2, nmax

      nu1 = una1*unb1
      n1 = 0
      if (do1) n1 = nu1 + vna1*vnb1
      nu2 = una2*unb2
      n2 = 0
      if (do2) n2 = nu2 + vna2*vnb2
      nmax = max(n1, n2)
      if (nmax == 0) return
      if (on_dev) then
         !$acc kernels async(1)
         do concurrent(d=1:2, m=1:nmax) local(mm, a, b)
            if (d == 1 .and. m <= n1) then
               if (m <= nu1) then
                  a = mod(m - 1, una1) + 1
                  b = (m - 1)/una1 + 1
                  u(ui1 + a - 1, uj1 + b - 1) = buf1(m)
               else
                  mm = m - nu1
                  a = mod(mm - 1, vna1) + 1
                  b = (mm - 1)/vna1 + 1
                  v(vi1 + a - 1, vj1 + b - 1) = buf1(m)
               end if
            else if (d == 2 .and. m <= n2) then
               if (m <= nu2) then
                  a = mod(m - 1, una2) + 1
                  b = (m - 1)/una2 + 1
                  u(ui2 + a - 1, uj2 + b - 1) = buf2(m)
               else
                  mm = m - nu2
                  a = mod(mm - 1, vna2) + 1
                  b = (mm - 1)/vna2 + 1
                  v(vi2 + a - 1, vj2 + b - 1) = buf2(m)
               end if
            end if
         end do
         !$acc end kernels
      else
         if (do1) then
            call blk_unpack(.false., nxu, nyu, u, ui1, uj1, una1, unb1, buf1, ncap, 0)
            call blk_unpack(.false., nxv, nyv, v, vi1, vj1, vna1, vnb1, buf1, ncap, nu1)
         end if
         if (do2) then
            call blk_unpack(.false., nxu, nyu, u, ui2, uj2, una2, unb2, buf2, ncap, 0)
            call blk_unpack(.false., nxv, nyv, v, vi2, vj2, vna2, vnb2, buf2, ncap, nu2)
         end if
      end if
   end subroutine blk_unpack_uv2

   subroutine blk_pack(on_dev, nx1, ny1, fld, i0, j0, na, nb, buf, ncap, off)
      !! Copy the block `fld(i0:i0+na-1, j0:j0+nb-1)` into `buf(off+1:)`, i fastest.
      logical, intent(in) :: on_dev
      integer, intent(in) :: nx1, ny1, i0, j0, na, nb, ncap, off
      real(wp), intent(in) :: fld(nx1, ny1)
      real(wp), intent(inout) :: buf(ncap)
      integer :: a, b

      if (on_dev) then
         do concurrent(b=1:nb, a=1:na)
            buf(off + (b - 1)*na + a) = fld(i0 + a - 1, j0 + b - 1)
         end do
      else
         do b = 1, nb
            do a = 1, na
               buf(off + (b - 1)*na + a) = fld(i0 + a - 1, j0 + b - 1)
            end do
         end do
      end if
   end subroutine blk_pack

   subroutine blk_unpack(on_dev, nx1, ny1, fld, i0, j0, na, nb, buf, ncap, off)
      !! Inverse of `blk_pack`.
      logical, intent(in) :: on_dev
      integer, intent(in) :: nx1, ny1, i0, j0, na, nb, ncap, off
      real(wp), intent(inout) :: fld(nx1, ny1)
      real(wp), intent(in) :: buf(ncap)
      integer :: a, b

      if (on_dev) then
         do concurrent(b=1:nb, a=1:na)
            fld(i0 + a - 1, j0 + b - 1) = buf(off + (b - 1)*na + a)
         end do
      else
         do b = 1, nb
            do a = 1, na
               fld(i0 + a - 1, j0 + b - 1) = buf(off + (b - 1)*na + a)
            end do
         end do
      end if
   end subroutine blk_unpack

   ! ==================================================================
   ! Wide-halo primitives
   ! ==================================================================
   !
   ! Each wide routine is a thin wrapper that validates ng_wide, ensures
   ! buffer capacity, bumps the SAME counter category as the matching
   ! normal primitive (no new counter categories), then delegates to the
   ! shared _impl body with ng_wide.  The normal primitives also delegate
   ! to the same _impl body with oh_nghost — ensuring the normal path
   ! executes EXACTLY the same code as before (bit-identity guarantee).
   !
   ! Buffer capacity for a wide exchange (ng = ng_wide):
   !   E/W: (ng+1)*nyt_wide   where nyt_wide = oh_ny_local + 2*ng_wide
   !   N/S: (ng+1)*nxt_wide   where nxt_wide = oh_nx_local + 2*ng_wide
   !
   ! FAIL-LOUD guards (each wide entry point):
   !   ng_wide < oh_nghost        => the ghost band would be narrower than
   !                                 the base halo, leaving stale cells
   !   px > 1 .and. ng_wide > nxl => send strip exceeds neighbour interior
   !   py > 1 .and. ng_wide > nyl => same in y
   ! ==================================================================

   subroutine ocean_halo_buffers_ensure_wide(ng_wide)
      !! Grow the persistent send/recv buffers to hold at least a wide
      !! 2D exchange at ghost width ng_wide.
      !! Uses the same exit-delete / dealloc / alloc / enter-create pattern
      !! as ocean_halo_buffers_ensure_nz.  Safe to call with ng_wide ==
      !! oh_nghost (no-op if already large enough).
      integer, intent(in) :: ng_wide
         !! Wide ghost cell width required

      integer :: nyt_wide, nxt_wide, need_ew, need_ns

      nyt_wide = oh_ny_local + 2*ng_wide
      nxt_wide = oh_nx_local + 2*ng_wide
      ! face-x send-east uses (ng_wide+1)*nyt_wide; face-y send-north uses
      ! (ng_wide+1)*nxt_wide.
      need_ew = (ng_wide + 1)*nyt_wide
      need_ns = (ng_wide + 1)*nxt_wide

      if (need_ew <= oh_cap_ew .and. need_ns <= oh_cap_ns) return

      call logger%warning("ocean_halo_buffers_ensure_wide: growing halo buffers "// &
                          "mid-run (E/W: "//to_string(oh_cap_ew)//" -> "// &
                          to_string(need_ew)//", N/S: "//to_string(oh_cap_ns)//" -> "// &
                          to_string(need_ns)//"). "// &
                          "Call ocean_halo_reserve(nz, ng_wide) at init to avoid "// &
                          "a mid-run device reallocation (breaks UCX IPC handle reuse).")

      if (need_ew > oh_cap_ew) then
         !$acc exit data delete(oh_buf_send_east, oh_buf_recv_east, &
         !$acc&                 oh_buf_send_west, oh_buf_recv_west)
         deallocate (oh_buf_send_east, oh_buf_recv_east)
         deallocate (oh_buf_send_west, oh_buf_recv_west)
         allocate (oh_buf_send_east(need_ew), oh_buf_recv_east(need_ew))
         allocate (oh_buf_send_west(need_ew), oh_buf_recv_west(need_ew))
         !$acc enter data create(oh_buf_send_east, oh_buf_recv_east, &
         !$acc&                  oh_buf_send_west, oh_buf_recv_west)
         oh_cap_ew = need_ew
      end if

      if (need_ns > oh_cap_ns) then
         !$acc exit data delete(oh_buf_send_north, oh_buf_recv_north, &
         !$acc&                 oh_buf_send_south, oh_buf_recv_south)
         deallocate (oh_buf_send_north, oh_buf_recv_north)
         deallocate (oh_buf_send_south, oh_buf_recv_south)
         allocate (oh_buf_send_north(need_ns), oh_buf_recv_north(need_ns))
         allocate (oh_buf_send_south(need_ns), oh_buf_recv_south(need_ns))
         !$acc enter data create(oh_buf_send_north, oh_buf_recv_north, &
         !$acc&                  oh_buf_send_south, oh_buf_recv_south)
         oh_cap_ns = need_ns
      end if

   end subroutine ocean_halo_buffers_ensure_wide

   ! ------------------------------------------------------------------
   ! Centre-2D wide public entry
   ! ------------------------------------------------------------------

   subroutine ocean_halo_centre_2d_wide(fld, ng_wide, device_resident)
      !! Width-parameterized centre-2D halo exchange.
      !! Identical algorithm to ocean_halo_centre_2d but operates on a
      !! wider ghost band ng_wide (>= oh_nghost).
      !! Fail-loud guards prevent ng_wide from exceeding the neighbour interior.
      integer, intent(in) :: ng_wide
         !! Wide ghost cell width (>= oh_nghost)
      real(wp), intent(inout) :: fld(oh_nx_local + 2*ng_wide, oh_ny_local + 2*ng_wide)
         !! Cell-centred 2D field (nx_local + 2*ng_wide, ny_local + 2*ng_wide)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory.  Default = .true.

      call oh_count_centre_2d()
      call wide_halo_guards(ng_wide, "ocean_halo_centre_2d_wide")
      call ocean_halo_buffers_ensure_wide(ng_wide)
      call ocean_halo_centre_2d_impl(fld, ng_wide, device_resident)
   end subroutine ocean_halo_centre_2d_wide

   ! ------------------------------------------------------------------
   ! Face-x-2D wide public entry
   ! ------------------------------------------------------------------

   subroutine ocean_halo_face_x_2d_wide(fld, ng_wide, device_resident)
      !! Width-parameterized face-x-2D halo exchange.
      integer, intent(in) :: ng_wide
         !! Wide ghost cell width (>= oh_nghost)
      real(wp), intent(inout) :: fld(oh_nx_local + 2*ng_wide + 1, oh_ny_local + 2*ng_wide)
         !! x-face 2D field (nx_local + 2*ng_wide + 1, ny_local + 2*ng_wide)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory.  Default = .true.

      call oh_count_face_x_2d()
      call wide_halo_guards(ng_wide, "ocean_halo_face_x_2d_wide")
      call ocean_halo_buffers_ensure_wide(ng_wide)
      call ocean_halo_face_x_2d_impl(fld, ng_wide, device_resident)
   end subroutine ocean_halo_face_x_2d_wide

   ! ------------------------------------------------------------------
   ! Face-y-2D wide public entry
   ! ------------------------------------------------------------------

   subroutine ocean_halo_face_y_2d_wide(fld, ng_wide, device_resident)
      !! Width-parameterized face-y-2D halo exchange.
      integer, intent(in) :: ng_wide
         !! Wide ghost cell width (>= oh_nghost)
      real(wp), intent(inout) :: fld(oh_nx_local + 2*ng_wide, oh_ny_local + 2*ng_wide + 1)
         !! y-face 2D field (nx_local + 2*ng_wide, ny_local + 2*ng_wide + 1)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory.  Default = .true.

      call oh_count_face_y_2d()
      call wide_halo_guards(ng_wide, "ocean_halo_face_y_2d_wide")
      call ocean_halo_buffers_ensure_wide(ng_wide)
      call ocean_halo_face_y_2d_impl(fld, ng_wide, device_resident)
   end subroutine ocean_halo_face_y_2d_wide

   ! ------------------------------------------------------------------
   ! Grouped barotropic wide exchange
   ! ------------------------------------------------------------------

   subroutine ocean_halo_bt_group_2d_wide(eta, ubt, vbt, ng_wide, device_resident)
      !! Width-parameterized grouped barotropic exchange (eta+ubt+vbt).
      !! Bumps oh_count_bt_group; suppresses the three inner primitive
      !! counters exactly as ocean_halo_bt_group_2d does.
      integer, intent(in) :: ng_wide
         !! Wide ghost cell width (>= oh_nghost)
      real(wp), intent(inout) :: eta(oh_nx_local + 2*ng_wide, oh_ny_local + 2*ng_wide)
         !! Barotropic SSH (nx_local+2*ng_wide, ny_local+2*ng_wide)
      real(wp), intent(inout) :: ubt(oh_nx_local + 2*ng_wide + 1, oh_ny_local + 2*ng_wide)
         !! Barotropic u-transport (nx_local+2*ng_wide+1, ny_local+2*ng_wide)
      real(wp), intent(inout) :: vbt(oh_nx_local + 2*ng_wide, oh_ny_local + 2*ng_wide + 1)
         !! Barotropic v-transport (nx_local+2*ng_wide, ny_local+2*ng_wide+1)
      logical, intent(in), optional :: device_resident
         !! Forwarded to the three individual exchanges.  See centre_2d.

      call oh_count_bt_group()
      call wide_halo_guards(ng_wide, "ocean_halo_bt_group_2d_wide")
      call ocean_halo_buffers_ensure_wide(ng_wide)
      call oh_count_suppress_on()
      call ocean_halo_centre_2d_impl(eta, ng_wide, device_resident)
      call ocean_halo_face_x_2d_impl(ubt, ng_wide, device_resident)
      call ocean_halo_face_y_2d_impl(vbt, ng_wide, device_resident)
      call oh_count_suppress_off()
   end subroutine ocean_halo_bt_group_2d_wide

   ! ==================================================================
   ! Packed wide exchange: ONE message per neighbour per direction pass
   ! ==================================================================
   !
   ! `ocean_halo_packed_wide` refreshes up to eight 2D arrays (up to two centre,
   ! up to three x-face, up to three y-face) at ghost width `ng` with one
   ! X round and one Y round, instead of one two-pass exchange per array.
   ! Per array the ghost cells receive exactly what the sequential
   ! two-pass exchange (`*_2d_impl`) produces: the same source strips, the
   ! same destinations, X pass completed (all arrays) before the Y pass
   ! reads the x-ghosts, so corners arrive by the identical two-pass
   ! route.  Only the buffer layout differs (arrays concatenated in the
   ! fixed order eta, x-faces, y-faces), which cannot change a value.
   !
   ! Per-array strip widths (columns in the X pass, rows in the Y pass):
   !   X pass  send east = ng + (x-face ? 1 : 0), send west = ng
   !   Y pass  send north = ng + (y-face ? 1 : 0), send south = ng
   !   a received band is the matching neighbour send band.
   ! Buffers are reserved by `ocean_halo_reserve(nz, ng_wide)`; a call that
   ! would need more logs a warning and counts in `ocean_halo_pk_grow_count`.

   subroutine ocean_halo_packed_wide(ng, eta, ubt, vbt, eb, xa, xb, ya, yb)
      !! Packed two-pass wide halo exchange of eta (+ optional eb: centre), ubt (+ optional
      !! xa, xb: x-face) and vbt (+ optional ya, yb: y-face).  All ranks must
      !! pass the same set.  Counts ONE `bt_packed` event.
      integer, intent(in) :: ng
         !! Ghost width of the arrays
      real(wp), intent(inout) :: eta(oh_nx_local + 2*ng, oh_ny_local + 2*ng)
      real(wp), intent(inout) :: ubt(oh_nx_local + 2*ng + 1, oh_ny_local + 2*ng)
      real(wp), intent(inout) :: vbt(oh_nx_local + 2*ng, oh_ny_local + 2*ng + 1)
      real(wp), intent(inout), optional :: eb(oh_nx_local + 2*ng, oh_ny_local + 2*ng)
      real(wp), intent(inout), optional :: xa(oh_nx_local + 2*ng + 1, oh_ny_local + 2*ng)
      real(wp), intent(inout), optional :: xb(oh_nx_local + 2*ng + 1, oh_ny_local + 2*ng)
      real(wp), intent(inout), optional :: ya(oh_nx_local + 2*ng, oh_ny_local + 2*ng + 1)
      real(wp), intent(inout), optional :: yb(oh_nx_local + 2*ng, oh_ny_local + 2*ng + 1)

      integer :: nxl, nyl, nxt, nyt, nreq
      integer :: rk_e, rk_w, rk_n, rk_s
      integer :: so_e, so_w, ro_w, ro_e, so_n, so_s, ro_s, ro_n
      integer :: n_c, n_x, n_y, tot_e, tot_w, tot_n, tot_s
      type(comm_t) :: comm
      type(request_t) :: reqs(MAX_REQS)
      type(MPI_Status) :: stats(MAX_REQS)
      logical :: need_e, need_w, need_n, need_s
      logical :: only3
         !! No optional array: the exchange is the (eta, ubt, vbt) triple, packed in one kernel.

      ! The call is counted first, as the grouped path counted `bt_group` before its
      ! (then no-op) exchanges: the counter tallies calls, not exchanges done.
      call oh_count_bt_packed()
      ! Not initialised (a direct-kernel unit test): a no-op, as the grouped path was.
      if (.not. oh_initialised) return
      call wide_halo_guards(ng, "ocean_halo_packed_wide")
      call pk_ensure(ng)

      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = nxl + 2*ng
      nyt = nyl + 2*ng
      if (oh_decomp%px > 1 .or. oh_decomp%py > 1) comm = comm_env_compute_comm()
      call needs_flags(need_w, need_e, need_s, need_n)
      only3 = .not. (present(eb) .or. present(xa) .or. present(xb) .or. present(ya) .or. present(yb))
      ! Message lengths from the array counts alone (a rank without an east
      ! neighbour still receives from its west one the size it would send).
      n_c = 1
      n_x = 1
      n_y = 1
      if (present(eb)) n_c = n_c + 1
      if (present(xa)) n_x = n_x + 1
      if (present(xb)) n_x = n_x + 1
      if (present(ya)) n_y = n_y + 1
      if (present(yb)) n_y = n_y + 1
      tot_e = ng*nyt*n_c + (ng + 1)*nyt*n_x + ng*(nyt + 1)*n_y
      tot_w = ng*nyt*(n_c + n_x) + ng*(nyt + 1)*n_y
      tot_n = ng*nxt*n_c + ng*(nxt + 1)*n_x + (ng + 1)*nxt*n_y
      tot_s = ng*nxt*n_c + ng*(nxt + 1)*n_x + ng*nxt*n_y

      ! ---- X pass ----
      if (oh_decomp%px == 1) then
         if (oh_periodic_x) then
            call pk_wrap(eta, 1, nxt, nyt, nxl, nyl, ng, .true., .false.)
            if (present(eb)) then
               call pk_wrap(eb, 1, nxt, nyt, nxl, nyl, ng, .true., .false.)
            end if
            call pk_wrap(ubt, 2, nxt + 1, nyt, nxl, nyl, ng, .true., .false.)
            if (present(xa)) then
               call pk_wrap(xa, 2, nxt + 1, nyt, nxl, nyl, ng, .true., .false.)
            end if
            if (present(xb)) then
               call pk_wrap(xb, 2, nxt + 1, nyt, nxl, nyl, ng, .true., .false.)
            end if
            call pk_wrap(vbt, 3, nxt, nyt + 1, nxl, nyl, ng, .true., .false.)
            if (present(ya)) then
               call pk_wrap(ya, 3, nxt, nyt + 1, nxl, nyl, ng, .true., .false.)
            end if
            if (present(yb)) then
               call pk_wrap(yb, 3, nxt, nyt + 1, nxl, nyl, ng, .true., .false.)
            end if
         end if
      else
         if (need_e) rk_e = ew_rank_east()
         if (need_w) rk_w = ew_rank_west()
         so_e = 0
         so_w = 0
         if (only3) then
            call pk_x_pack3(eta, ubt, vbt, ng, nxl, nxt, nyt, need_e, need_w)
         else
            call pk_x_pack(eta, nxt, nyt, 1, ng, nxl, need_e, need_w, so_e, so_w)
            if (present(eb)) then
               call pk_x_pack(eb, nxt, nyt, 1, ng, nxl, need_e, need_w, so_e, so_w)
            end if
            call pk_x_pack(ubt, nxt + 1, nyt, 2, ng, nxl, need_e, need_w, so_e, so_w)
            if (present(xa)) then
               call pk_x_pack(xa, nxt + 1, nyt, 2, ng, nxl, need_e, need_w, so_e, so_w)
            end if
            if (present(xb)) then
               call pk_x_pack(xb, nxt + 1, nyt, 2, ng, nxl, need_e, need_w, so_e, so_w)
            end if
            call pk_x_pack(vbt, nxt, nyt + 1, 3, ng, nxl, need_e, need_w, so_e, so_w)
            if (present(ya)) then
               call pk_x_pack(ya, nxt, nyt + 1, 3, ng, nxl, need_e, need_w, so_e, so_w)
            end if
            if (present(yb)) then
               call pk_x_pack(yb, nxt, nyt + 1, 3, ng, nxl, need_e, need_w, so_e, so_w)
            end if
         end if
         nreq = 0
         if (need_e) then
            !$acc host_data use_device(oh_pk_send_east, oh_pk_recv_east)
            nreq = nreq + 1
            call HALO_ISEND_N(comm, oh_pk_send_east, tot_e, rk_e, TAG_OC_W_TO_E, reqs(nreq))
            nreq = nreq + 1
            call HALO_IRECV_N(comm, oh_pk_recv_east, tot_w, rk_e, TAG_OC_E_TO_W, reqs(nreq))
            !$acc end host_data
         end if
         if (need_w) then
            !$acc host_data use_device(oh_pk_send_west, oh_pk_recv_west)
            nreq = nreq + 1
            call HALO_ISEND_N(comm, oh_pk_send_west, tot_w, rk_w, TAG_OC_E_TO_W, reqs(nreq))
            nreq = nreq + 1
            call HALO_IRECV_N(comm, oh_pk_recv_west, tot_e, rk_w, TAG_OC_W_TO_E, reqs(nreq))
            !$acc end host_data
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if
         ro_w = 0
         ro_e = 0
         if (only3) then
            call pk_x_unpack3(eta, ubt, vbt, ng, nxl, nxt, nyt, need_e, need_w)
         else
            call pk_x_unpack(eta, nxt, nyt, 1, ng, nxl, need_e, need_w, ro_w, ro_e)
            if (present(eb)) then
               call pk_x_unpack(eb, nxt, nyt, 1, ng, nxl, need_e, need_w, ro_w, ro_e)
            end if
            call pk_x_unpack(ubt, nxt + 1, nyt, 2, ng, nxl, need_e, need_w, ro_w, ro_e)
            if (present(xa)) then
               call pk_x_unpack(xa, nxt + 1, nyt, 2, ng, nxl, need_e, need_w, ro_w, ro_e)
            end if
            if (present(xb)) then
               call pk_x_unpack(xb, nxt + 1, nyt, 2, ng, nxl, need_e, need_w, ro_w, ro_e)
            end if
            call pk_x_unpack(vbt, nxt, nyt + 1, 3, ng, nxl, need_e, need_w, ro_w, ro_e)
            if (present(ya)) then
               call pk_x_unpack(ya, nxt, nyt + 1, 3, ng, nxl, need_e, need_w, ro_w, ro_e)
            end if
            if (present(yb)) then
               call pk_x_unpack(yb, nxt, nyt + 1, 3, ng, nxl, need_e, need_w, ro_w, ro_e)
            end if
         end if
      end if

      ! ---- Y pass (spans the full x extent including the x ghosts) ----
      if (oh_decomp%py == 1) then
         if (oh_periodic_y) then
            call pk_wrap(eta, 1, nxt, nyt, nxl, nyl, ng, .false., .true.)
            if (present(eb)) then
               call pk_wrap(eb, 1, nxt, nyt, nxl, nyl, ng, .false., .true.)
            end if
            call pk_wrap(ubt, 2, nxt + 1, nyt, nxl, nyl, ng, .false., .true.)
            if (present(xa)) then
               call pk_wrap(xa, 2, nxt + 1, nyt, nxl, nyl, ng, .false., .true.)
            end if
            if (present(xb)) then
               call pk_wrap(xb, 2, nxt + 1, nyt, nxl, nyl, ng, .false., .true.)
            end if
            call pk_wrap(vbt, 3, nxt, nyt + 1, nxl, nyl, ng, .false., .true.)
            if (present(ya)) then
               call pk_wrap(ya, 3, nxt, nyt + 1, nxl, nyl, ng, .false., .true.)
            end if
            if (present(yb)) then
               call pk_wrap(yb, 3, nxt, nyt + 1, nxl, nyl, ng, .false., .true.)
            end if
         end if
      else
         if (need_n) rk_n = ns_rank_north()
         if (need_s) rk_s = ns_rank_south()
         so_n = 0
         so_s = 0
         if (only3) then
            call pk_y_pack3(eta, ubt, vbt, ng, nyl, nxt, nyt, need_n, need_s)
         else
            call pk_y_pack(eta, nxt, nyt, 1, ng, nyl, need_n, need_s, so_n, so_s)
            if (present(eb)) then
               call pk_y_pack(eb, nxt, nyt, 1, ng, nyl, need_n, need_s, so_n, so_s)
            end if
            call pk_y_pack(ubt, nxt + 1, nyt, 2, ng, nyl, need_n, need_s, so_n, so_s)
            if (present(xa)) then
               call pk_y_pack(xa, nxt + 1, nyt, 2, ng, nyl, need_n, need_s, so_n, so_s)
            end if
            if (present(xb)) then
               call pk_y_pack(xb, nxt + 1, nyt, 2, ng, nyl, need_n, need_s, so_n, so_s)
            end if
            call pk_y_pack(vbt, nxt, nyt + 1, 3, ng, nyl, need_n, need_s, so_n, so_s)
            if (present(ya)) then
               call pk_y_pack(ya, nxt, nyt + 1, 3, ng, nyl, need_n, need_s, so_n, so_s)
            end if
            if (present(yb)) then
               call pk_y_pack(yb, nxt, nyt + 1, 3, ng, nyl, need_n, need_s, so_n, so_s)
            end if
         end if
         nreq = 0
         if (need_n) then
            !$acc host_data use_device(oh_pk_send_north, oh_pk_recv_north)
            nreq = nreq + 1
            call HALO_ISEND_N(comm, oh_pk_send_north, tot_n, rk_n, TAG_OC_S_TO_N, reqs(nreq))
            nreq = nreq + 1
            call HALO_IRECV_N(comm, oh_pk_recv_north, tot_s, rk_n, TAG_OC_N_TO_S, reqs(nreq))
            !$acc end host_data
         end if
         if (need_s) then
            !$acc host_data use_device(oh_pk_send_south, oh_pk_recv_south)
            nreq = nreq + 1
            call HALO_ISEND_N(comm, oh_pk_send_south, tot_s, rk_s, TAG_OC_N_TO_S, reqs(nreq))
            nreq = nreq + 1
            call HALO_IRECV_N(comm, oh_pk_recv_south, tot_n, rk_s, TAG_OC_S_TO_N, reqs(nreq))
            !$acc end host_data
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if
         ro_s = 0
         ro_n = 0
         if (only3) then
            call pk_y_unpack3(eta, ubt, vbt, ng, nyl, nxt, nyt, need_n, need_s)
         else
            call pk_y_unpack(eta, nxt, nyt, 1, ng, nyl, need_n, need_s, ro_s, ro_n)
            if (present(eb)) then
               call pk_y_unpack(eb, nxt, nyt, 1, ng, nyl, need_n, need_s, ro_s, ro_n)
            end if
            call pk_y_unpack(ubt, nxt + 1, nyt, 2, ng, nyl, need_n, need_s, ro_s, ro_n)
            if (present(xa)) then
               call pk_y_unpack(xa, nxt + 1, nyt, 2, ng, nyl, need_n, need_s, ro_s, ro_n)
            end if
            if (present(xb)) then
               call pk_y_unpack(xb, nxt + 1, nyt, 2, ng, nyl, need_n, need_s, ro_s, ro_n)
            end if
            call pk_y_unpack(vbt, nxt, nyt + 1, 3, ng, nyl, need_n, need_s, ro_s, ro_n)
            if (present(ya)) then
               call pk_y_unpack(ya, nxt, nyt + 1, 3, ng, nyl, need_n, need_s, ro_s, ro_n)
            end if
            if (present(yb)) then
               call pk_y_unpack(yb, nxt, nyt + 1, 3, ng, nyl, need_n, need_s, ro_s, ro_n)
            end if
         end if
      end if
   end subroutine ocean_halo_packed_wide

   function ocean_halo_pk_grow_count() result(n)
      !! Mid-run growths of the packed buffers since init (must stay 0).
      integer :: n
      n = oh_pk_grow
   end function ocean_halo_pk_grow_count

   subroutine pk_cap_for(ng, need_ew, need_ns)
      integer, intent(in) :: ng
      integer, intent(out) :: need_ew, need_ns
      need_ew = PK_MAX_ARR*(ng + 1)*(oh_ny_local + 2*ng + 1)
      need_ns = PK_MAX_ARR*(ng + 1)*(oh_nx_local + 2*ng + 1)
   end subroutine pk_cap_for

   subroutine pk_alloc(need_ew, need_ns)
      !! (Re)allocate the packed buffers to at least the given capacity.
      integer, intent(in) :: need_ew, need_ns
      if (allocated(oh_pk_send_east)) then
         !$acc exit data delete(oh_pk_send_east, oh_pk_recv_east, oh_pk_send_west, oh_pk_recv_west, &
         !$acc&                 oh_pk_send_north, oh_pk_recv_north, oh_pk_send_south, oh_pk_recv_south)
         deallocate (oh_pk_send_east, oh_pk_recv_east, oh_pk_send_west, oh_pk_recv_west)
         deallocate (oh_pk_send_north, oh_pk_recv_north, oh_pk_send_south, oh_pk_recv_south)
      end if
      oh_pk_cap_ew = max(need_ew, oh_pk_cap_ew)
      oh_pk_cap_ns = max(need_ns, oh_pk_cap_ns)
      allocate (oh_pk_send_east(oh_pk_cap_ew), oh_pk_recv_east(oh_pk_cap_ew))
      allocate (oh_pk_send_west(oh_pk_cap_ew), oh_pk_recv_west(oh_pk_cap_ew))
      allocate (oh_pk_send_north(oh_pk_cap_ns), oh_pk_recv_north(oh_pk_cap_ns))
      allocate (oh_pk_send_south(oh_pk_cap_ns), oh_pk_recv_south(oh_pk_cap_ns))
      !$acc enter data create(oh_pk_send_east, oh_pk_recv_east, oh_pk_send_west, oh_pk_recv_west, &
      !$acc&                  oh_pk_send_north, oh_pk_recv_north, oh_pk_send_south, oh_pk_recv_south)
   end subroutine pk_alloc

   subroutine pk_ensure(ng)
      !! Make sure the packed buffers hold a call at width ng (normally a no-op:
      !! `ocean_halo_reserve` sized them at init).
      integer, intent(in) :: ng
      integer :: need_ew, need_ns
      call pk_cap_for(ng, need_ew, need_ns)
      if (allocated(oh_pk_send_east) .and. need_ew <= oh_pk_cap_ew .and. need_ns <= oh_pk_cap_ns) return
      oh_pk_grow = oh_pk_grow + 1
      call logger%warning("ocean_halo_packed_wide: growing the packed halo buffers mid-run "// &
                          "(call ocean_halo_reserve(nz, ng_wide) at init to avoid it)")
      call pk_alloc(need_ew, need_ns)
   end subroutine pk_ensure

   subroutine pk_wrap(fld, kind, ni, nj, nxl, nyl, ng, wx, wy)
      !! Single-rank periodic wrap of one array of the packed set.
      integer, intent(in) :: kind, ni, nj, nxl, nyl, ng
      real(wp), intent(inout) :: fld(ni, nj)
      logical, intent(in) :: wx, wy
      select case (kind)
      case (1)
         call ocean_periodic_wrap_centre_2d(fld, ni, nj, nxl, nyl, ng, wx, wy)
      case (2)
         call ocean_periodic_wrap_face_x_2d(fld, ni, nj, nxl, nyl, ng, wx, wy)
      case default
         call ocean_periodic_wrap_face_y_2d(fld, ni, nj, nxl, nyl, ng, wx, wy)
      end select
   end subroutine pk_wrap

   subroutine pk_x_pack(fld, ni, nj, kind, ng, nxl, need_e, need_w, so_e, so_w)
      !! X pass: append the east / west send strips of one array.
      integer, intent(in) :: ni, nj, kind, ng, nxl
      real(wp), intent(in) :: fld(ni, nj)
      logical, intent(in) :: need_e, need_w
      integer, intent(inout) :: so_e, so_w
      integer :: j, k, ce, sx
      sx = merge(1, 0, kind == 2)
      ce = ng + sx
      if (need_e) then
         do concurrent(j=1:nj, k=1:ce)
            oh_pk_send_east(so_e + (j - 1)*ce + k) = fld(nxl + k, j)
         end do
         so_e = so_e + ce*nj
      end if
      if (need_w) then
         do concurrent(j=1:nj, k=1:ng)
            oh_pk_send_west(so_w + (j - 1)*ng + k) = fld(ng + sx + k, j)
         end do
         so_w = so_w + ng*nj
      end if
   end subroutine pk_x_pack

   subroutine pk_x_unpack(fld, ni, nj, kind, ng, nxl, need_e, need_w, ro_w, ro_e)
      !! X pass: fill the west / east ghost bands of one array.
      integer, intent(in) :: ni, nj, kind, ng, nxl
      real(wp), intent(inout) :: fld(ni, nj)
      logical, intent(in) :: need_e, need_w
      integer, intent(inout) :: ro_w, ro_e
      integer :: j, k, ce, sx
      sx = merge(1, 0, kind == 2)
      ce = ng + sx
      if (need_w) then
         do concurrent(j=1:nj, k=1:ce)
            fld(k, j) = oh_pk_recv_west(ro_w + (j - 1)*ce + k)
         end do
         ro_w = ro_w + ce*nj
      end if
      if (need_e) then
         do concurrent(j=1:nj, k=1:ng)
            fld(ng + nxl + sx + k, j) = oh_pk_recv_east(ro_e + (j - 1)*ng + k)
         end do
         ro_e = ro_e + ng*nj
      end if
   end subroutine pk_x_unpack

   subroutine pk_y_pack(fld, ni, nj, kind, ng, nyl, need_n, need_s, so_n, so_s)
      !! Y pass: append the north / south send strips of one array.
      integer, intent(in) :: ni, nj, kind, ng, nyl
      real(wp), intent(in) :: fld(ni, nj)
      logical, intent(in) :: need_n, need_s
      integer, intent(inout) :: so_n, so_s
      integer :: i, k, cn, sy
      sy = merge(1, 0, kind == 3)
      cn = ng + sy
      if (need_n) then
         do concurrent(k=1:cn, i=1:ni)
            oh_pk_send_north(so_n + (k - 1)*ni + i) = fld(i, nyl + k)
         end do
         so_n = so_n + cn*ni
      end if
      if (need_s) then
         do concurrent(k=1:ng, i=1:ni)
            oh_pk_send_south(so_s + (k - 1)*ni + i) = fld(i, ng + sy + k)
         end do
         so_s = so_s + ng*ni
      end if
   end subroutine pk_y_pack

   subroutine pk_y_unpack(fld, ni, nj, kind, ng, nyl, need_n, need_s, ro_s, ro_n)
      !! Y pass: fill the south / north ghost bands of one array.
      integer, intent(in) :: ni, nj, kind, ng, nyl
      real(wp), intent(inout) :: fld(ni, nj)
      logical, intent(in) :: need_n, need_s
      integer, intent(inout) :: ro_s, ro_n
      integer :: i, k, cn, sy
      sy = merge(1, 0, kind == 3)
      cn = ng + sy
      if (need_s) then
         do concurrent(k=1:cn, i=1:ni)
            fld(i, k) = oh_pk_recv_south(ro_s + (k - 1)*ni + i)
         end do
         ro_s = ro_s + cn*ni
      end if
      if (need_n) then
         do concurrent(k=1:ng, i=1:ni)
            fld(i, ng + nyl + sy + k) = oh_pk_recv_north(ro_n + (k - 1)*ni + i)
         end do
         ro_n = ro_n + ng*ni
      end if
   end subroutine pk_y_unpack

   ! The four `*3` kernels below do ONE pass over the (eta, ubt, vbt) triple that the fast loop
   ! exchanges every substep, instead of one launch per array and direction.  They write the same
   ! buffer layout as three consecutive pk_*_pack / pk_*_unpack calls (eta strip, then ubt, then
   ! vbt, each j-major / k-major exactly as above), so the messages are unchanged.

   subroutine pk_x_pack3(eta, ubt, vbt, ng, nxl, nxt, nyt, need_e, need_w)
      !! X pass: append the east / west send strips of (eta, ubt, vbt) in one kernel per side.
      integer, intent(in) :: ng, nxl, nxt, nyt
      real(wp), intent(in) :: eta(nxt, nyt)
      real(wp), intent(in) :: ubt(nxt + 1, nyt)
      real(wp), intent(in) :: vbt(nxt, nyt + 1)
      logical, intent(in) :: need_e, need_w
      integer :: j, k, e2, e3, w2, w3
      e2 = ng*nyt
      e3 = e2 + (ng + 1)*nyt
      w2 = ng*nyt
      w3 = w2 + ng*nyt
      if (need_e) then
         do concurrent(j=1:nyt + 1, k=1:ng + 1)
            if (j <= nyt .and. k <= ng) oh_pk_send_east((j - 1)*ng + k) = eta(nxl + k, j)
            if (j <= nyt) oh_pk_send_east(e2 + (j - 1)*(ng + 1) + k) = ubt(nxl + k, j)
            if (k <= ng) oh_pk_send_east(e3 + (j - 1)*ng + k) = vbt(nxl + k, j)
         end do
      end if
      if (need_w) then
         do concurrent(j=1:nyt + 1, k=1:ng)
            if (j <= nyt) oh_pk_send_west((j - 1)*ng + k) = eta(ng + k, j)
            if (j <= nyt) oh_pk_send_west(w2 + (j - 1)*ng + k) = ubt(ng + 1 + k, j)
            oh_pk_send_west(w3 + (j - 1)*ng + k) = vbt(ng + k, j)
         end do
      end if
   end subroutine pk_x_pack3

   subroutine pk_x_unpack3(eta, ubt, vbt, ng, nxl, nxt, nyt, need_e, need_w)
      !! X pass: fill the west / east ghost bands of (eta, ubt, vbt) in one kernel per side.
      integer, intent(in) :: ng, nxl, nxt, nyt
      real(wp), intent(inout) :: eta(nxt, nyt)
      real(wp), intent(inout) :: ubt(nxt + 1, nyt)
      real(wp), intent(inout) :: vbt(nxt, nyt + 1)
      logical, intent(in) :: need_e, need_w
      integer :: j, k, w2, w3, e2, e3
      w2 = ng*nyt
      w3 = w2 + (ng + 1)*nyt
      e2 = ng*nyt
      e3 = e2 + ng*nyt
      if (need_w) then
         do concurrent(j=1:nyt + 1, k=1:ng + 1)
            if (j <= nyt .and. k <= ng) eta(k, j) = oh_pk_recv_west((j - 1)*ng + k)
            if (j <= nyt) ubt(k, j) = oh_pk_recv_west(w2 + (j - 1)*(ng + 1) + k)
            if (k <= ng) vbt(k, j) = oh_pk_recv_west(w3 + (j - 1)*ng + k)
         end do
      end if
      if (need_e) then
         do concurrent(j=1:nyt + 1, k=1:ng)
            if (j <= nyt) eta(ng + nxl + k, j) = oh_pk_recv_east((j - 1)*ng + k)
            if (j <= nyt) ubt(ng + nxl + 1 + k, j) = oh_pk_recv_east(e2 + (j - 1)*ng + k)
            vbt(ng + nxl + k, j) = oh_pk_recv_east(e3 + (j - 1)*ng + k)
         end do
      end if
   end subroutine pk_x_unpack3

   subroutine pk_y_pack3(eta, ubt, vbt, ng, nyl, nxt, nyt, need_n, need_s)
      !! Y pass: append the north / south send strips of (eta, ubt, vbt) in one kernel per side.
      integer, intent(in) :: ng, nyl, nxt, nyt
      real(wp), intent(in) :: eta(nxt, nyt)
      real(wp), intent(in) :: ubt(nxt + 1, nyt)
      real(wp), intent(in) :: vbt(nxt, nyt + 1)
      logical, intent(in) :: need_n, need_s
      integer :: i, k, n2, n3, s2, s3
      n2 = ng*nxt
      n3 = n2 + ng*(nxt + 1)
      s2 = ng*nxt
      s3 = s2 + ng*(nxt + 1)
      if (need_n) then
         do concurrent(k=1:ng + 1, i=1:nxt + 1)
            if (k <= ng .and. i <= nxt) oh_pk_send_north((k - 1)*nxt + i) = eta(i, nyl + k)
            if (k <= ng) oh_pk_send_north(n2 + (k - 1)*(nxt + 1) + i) = ubt(i, nyl + k)
            if (i <= nxt) oh_pk_send_north(n3 + (k - 1)*nxt + i) = vbt(i, nyl + k)
         end do
      end if
      if (need_s) then
         do concurrent(k=1:ng, i=1:nxt + 1)
            if (i <= nxt) oh_pk_send_south((k - 1)*nxt + i) = eta(i, ng + k)
            oh_pk_send_south(s2 + (k - 1)*(nxt + 1) + i) = ubt(i, ng + k)
            if (i <= nxt) oh_pk_send_south(s3 + (k - 1)*nxt + i) = vbt(i, ng + 1 + k)
         end do
      end if
   end subroutine pk_y_pack3

   subroutine pk_y_unpack3(eta, ubt, vbt, ng, nyl, nxt, nyt, need_n, need_s)
      !! Y pass: fill the south / north ghost bands of (eta, ubt, vbt) in one kernel per side.
      integer, intent(in) :: ng, nyl, nxt, nyt
      real(wp), intent(inout) :: eta(nxt, nyt)
      real(wp), intent(inout) :: ubt(nxt + 1, nyt)
      real(wp), intent(inout) :: vbt(nxt, nyt + 1)
      logical, intent(in) :: need_n, need_s
      integer :: i, k, s2, s3, n2, n3
      s2 = ng*nxt
      s3 = s2 + ng*(nxt + 1)
      n2 = ng*nxt
      n3 = n2 + ng*(nxt + 1)
      if (need_s) then
         do concurrent(k=1:ng + 1, i=1:nxt + 1)
            if (k <= ng .and. i <= nxt) eta(i, k) = oh_pk_recv_south((k - 1)*nxt + i)
            if (k <= ng) ubt(i, k) = oh_pk_recv_south(s2 + (k - 1)*(nxt + 1) + i)
            if (i <= nxt) vbt(i, k) = oh_pk_recv_south(s3 + (k - 1)*nxt + i)
         end do
      end if
      if (need_n) then
         do concurrent(k=1:ng, i=1:nxt + 1)
            if (i <= nxt) eta(i, ng + nyl + k) = oh_pk_recv_north((k - 1)*nxt + i)
            ubt(i, ng + nyl + k) = oh_pk_recv_north(n2 + (k - 1)*(nxt + 1) + i)
            if (i <= nxt) vbt(i, ng + nyl + 1 + k) = oh_pk_recv_north(n3 + (k - 1)*nxt + i)
         end do
      end if
   end subroutine pk_y_unpack3

   ! ==================================================================
   ! Private helpers
   ! ==================================================================

   pure subroutine needs_flags(need_w, need_e, need_s, need_n)
      !! Compute which directions need actual MPI or local-wrap work.
      logical, intent(out) :: need_w, need_e, need_s, need_n

      need_e = (.not. oh_decomp%has_east) .or. (oh_periodic_x .and. oh_decomp%px > 1)
      need_w = (.not. oh_decomp%has_west) .or. (oh_periodic_x .and. oh_decomp%px > 1)
      need_n = (.not. oh_decomp%has_north) .or. (oh_periodic_y .and. oh_decomp%py > 1)
      need_s = (.not. oh_decomp%has_south) .or. (oh_periodic_y .and. oh_decomp%py > 1)
   end subroutine needs_flags

   pure function ew_rank_west() result(r)
      !! West neighbour rank with periodic wrap-around.
      integer :: r
      integer :: rx_w
      rx_w = oh_decomp%rx - 1
      if (rx_w < 0) rx_w = oh_decomp%px - 1
      r = decomp_rank_from_coords(oh_decomp%px, rx_w, oh_decomp%ry)
   end function ew_rank_west

   pure function ew_rank_east() result(r)
      !! East neighbour rank with periodic wrap-around.
      integer :: r
      integer :: rx_e
      rx_e = oh_decomp%rx + 1
      if (rx_e >= oh_decomp%px) rx_e = 0
      r = decomp_rank_from_coords(oh_decomp%px, rx_e, oh_decomp%ry)
   end function ew_rank_east

   pure function ns_rank_south() result(r)
      !! South neighbour rank with periodic wrap-around.
      integer :: r
      integer :: ry_s
      ry_s = oh_decomp%ry - 1
      if (ry_s < 0) ry_s = oh_decomp%py - 1
      r = decomp_rank_from_coords(oh_decomp%px, oh_decomp%rx, ry_s)
   end function ns_rank_south

   pure function ns_rank_north() result(r)
      !! North neighbour rank with periodic wrap-around.
      integer :: r
      integer :: ry_n
      ry_n = oh_decomp%ry + 1
      if (ry_n >= oh_decomp%py) ry_n = 0
      r = decomp_rank_from_coords(oh_decomp%px, oh_decomp%rx, ry_n)
   end function ns_rank_north

   subroutine wide_halo_guards(ng_wide, caller)
      !! Fail-loud validation for wide halo entry points.
      !! Called at the top of every *_wide public routine.
      integer, intent(in) :: ng_wide
         !! Requested wide ghost width
      character(len=*), intent(in) :: caller
         !! Caller name for error messages

      if (ng_wide < oh_nghost) then
         call logger%error(caller//": ng_wide="//to_string(ng_wide)// &
                           " < oh_nghost="//to_string(oh_nghost)// &
                           ". A wide exchange narrower than the base ghost band "// &
                           "would leave stale ghost cells. Use ng_wide >= oh_nghost.")
         error stop "wide halo: ng_wide < oh_nghost"
      end if
      if (oh_decomp%px > 1 .and. ng_wide > oh_nx_local) then
         call logger%error(caller//": ng_wide="//to_string(ng_wide)// &
                           " > nx_local="//to_string(oh_nx_local)// &
                           " with px="//to_string(oh_decomp%px)//". "// &
                           "Wide halo width exceeds local interior; decompose "// &
                           "less (a tile must be at least nghost wide) or lower bt_halo.")
         error stop "wide halo width exceeds local interior (x)"
      end if
      if (oh_decomp%py > 1 .and. ng_wide > oh_ny_local) then
         call logger%error(caller//": ng_wide="//to_string(ng_wide)// &
                           " > ny_local="//to_string(oh_ny_local)// &
                           " with py="//to_string(oh_decomp%py)//". "// &
                           "Wide halo width exceeds local interior; decompose "// &
                           "less (a tile must be at least nghost wide) or lower bt_halo.")
         error stop "wide halo width exceeds local interior (y)"
      end if
      ! Single-rank periodic guard: the wrap reads i + nx_phys, so ng_wide
      ! must not exceed nx_phys (= oh_nx_local).
      if (oh_decomp%px == 1 .and. oh_periodic_x .and. ng_wide > oh_nx_local) then
         call logger%error(caller//": ng_wide="//to_string(ng_wide)// &
                           " > nx_phys="//to_string(oh_nx_local)// &
                           " for single-rank periodic-x. "// &
                           "The local wrap reads i+nx_phys which would exceed "// &
                           "the array. Use a longer periodic axis or reduce ng_wide/nghost.")
         error stop "wide halo: ng_wide > nx_phys for single-rank periodic-x"
      end if
      if (oh_decomp%py == 1 .and. oh_periodic_y .and. ng_wide > oh_ny_local) then
         call logger%error(caller//": ng_wide="//to_string(ng_wide)// &
                           " > ny_phys="//to_string(oh_ny_local)// &
                           " for single-rank periodic-y. "// &
                           "The local wrap reads j+ny_phys which would exceed "// &
                           "the array. Use a longer periodic axis or reduce ng_wide/nghost.")
         error stop "wide halo: ng_wide > ny_phys for single-rank periodic-y"
      end if
   end subroutine wide_halo_guards

   ! ------------------------------------------------------------------
   ! Centre-2D impl (ng as explicit argument — shared by normal + wide)
   ! ------------------------------------------------------------------

   subroutine ocean_halo_centre_2d_impl(fld, ng, device_resident)
      !! Two-pass X-then-Y halo exchange for a cell-centred 2D field.
      !! Core body shared by ocean_halo_centre_2d (ng=oh_nghost) and
      !! ocean_halo_centre_2d_wide (ng=ng_wide).
      integer, intent(in) :: ng
         !! Ghost cell width for this exchange
      real(wp), intent(inout) :: fld(oh_nx_local + 2*ng, oh_ny_local + 2*ng)
         !! Cell-centred 2D field
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory.  Default = .true.

      integer :: nxl, nyl, nxt, nyt, j, k
      integer :: rk_e, rk_w, rk_n, rk_s
      integer :: strip_ew, strip_ns, nreq
      type(comm_t) :: comm
      type(request_t) :: reqs(MAX_REQS)
      type(MPI_Status) :: stats(MAX_REQS)
      logical :: need_e, need_w, need_n, need_s
      logical :: on_device

      on_device = .true.
      if (present(device_resident)) on_device = device_resident

      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = nxl + 2*ng
      nyt = nyl + 2*ng
      strip_ew = ng*nyt
      strip_ns = nxt*ng
      if (oh_decomp%px > 1 .or. oh_decomp%py > 1) comm = comm_env_compute_comm()

      call needs_flags(need_w, need_e, need_s, need_n)

      ! ---- X pass ----
      if (oh_decomp%px == 1) then
         if (oh_periodic_x) then
            call ocean_periodic_wrap_centre_2d(fld, nxt, nyt, nxl, nyl, ng, .true., .false.)
         end if
      else
         if (need_e) rk_e = ew_rank_east()
         if (need_w) rk_w = ew_rank_west()

         if (on_device) then
            if (need_e) then
               do concurrent(j=1:nyt, k=1:ng)
                  oh_buf_send_east((j - 1)*ng + k) = fld(nxl + k, j)
               end do
            end if
            if (need_w) then
               do concurrent(j=1:nyt, k=1:ng)
                  oh_buf_send_west((j - 1)*ng + k) = fld(ng + k, j)
               end do
            end if
         else
            if (need_e) then
               do j = 1, nyt
                  do k = 1, ng
                     oh_buf_send_east((j - 1)*ng + k) = fld(nxl + k, j)
                  end do
               end do
            end if
            if (need_w) then
               do j = 1, nyt
                  do k = 1, ng
                     oh_buf_send_west((j - 1)*ng + k) = fld(ng + k, j)
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_e) then
               !$acc host_data use_device(oh_buf_send_east, oh_buf_recv_east)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, strip_ew, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, strip_ew, rk_e, TAG_OC_E_TO_W, reqs(nreq))
               !$acc end host_data
            end if
            if (need_w) then
               !$acc host_data use_device(oh_buf_send_west, oh_buf_recv_west)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, strip_ew, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, strip_ew, rk_w, TAG_OC_W_TO_E, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_e) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, strip_ew, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, strip_ew, rk_e, TAG_OC_E_TO_W, reqs(nreq))
            end if
            if (need_w) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, strip_ew, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, strip_ew, rk_w, TAG_OC_W_TO_E, reqs(nreq))
            end if
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            if (need_w) then
               do concurrent(j=1:nyt, k=1:ng)
                  fld(k, j) = oh_buf_recv_west((j - 1)*ng + k)
               end do
            end if
            if (need_e) then
               do concurrent(j=1:nyt, k=1:ng)
                  fld(ng + nxl + k, j) = oh_buf_recv_east((j - 1)*ng + k)
               end do
            end if
         else
            if (need_w) then
               do j = 1, nyt
                  do k = 1, ng
                     fld(k, j) = oh_buf_recv_west((j - 1)*ng + k)
                  end do
               end do
            end if
            if (need_e) then
               do j = 1, nyt
                  do k = 1, ng
                     fld(ng + nxl + k, j) = oh_buf_recv_east((j - 1)*ng + k)
                  end do
               end do
            end if
         end if
      end if

      ! ---- Y pass (spans full i=1..nxt including x-filled ghosts) ----
      if (oh_decomp%py == 1) then
         if (oh_periodic_y) then
            call ocean_periodic_wrap_centre_2d(fld, nxt, nyt, nxl, nyl, ng, .false., .true.)
         end if
      else
         if (need_n) rk_n = ns_rank_north()
         if (need_s) rk_s = ns_rank_south()

         if (on_device) then
            if (need_n) then
               do concurrent(k=1:ng, j=1:nxt)
                  oh_buf_send_north((k - 1)*nxt + j) = fld(j, nyl + k)
               end do
            end if
            if (need_s) then
               do concurrent(k=1:ng, j=1:nxt)
                  oh_buf_send_south((k - 1)*nxt + j) = fld(j, ng + k)
               end do
            end if
         else
            if (need_n) then
               do k = 1, ng
                  do j = 1, nxt
                     oh_buf_send_north((k - 1)*nxt + j) = fld(j, nyl + k)
                  end do
               end do
            end if
            if (need_s) then
               do k = 1, ng
                  do j = 1, nxt
                     oh_buf_send_south((k - 1)*nxt + j) = fld(j, ng + k)
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_n) then
               !$acc host_data use_device(oh_buf_send_north, oh_buf_recv_north)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, strip_ns, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, strip_ns, rk_n, TAG_OC_N_TO_S, reqs(nreq))
               !$acc end host_data
            end if
            if (need_s) then
               !$acc host_data use_device(oh_buf_send_south, oh_buf_recv_south)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, strip_ns, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, strip_ns, rk_s, TAG_OC_S_TO_N, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_n) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, strip_ns, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, strip_ns, rk_n, TAG_OC_N_TO_S, reqs(nreq))
            end if
            if (need_s) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, strip_ns, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, strip_ns, rk_s, TAG_OC_S_TO_N, reqs(nreq))
            end if
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            if (need_s) then
               do concurrent(k=1:ng, j=1:nxt)
                  fld(j, k) = oh_buf_recv_south((k - 1)*nxt + j)
               end do
            end if
            if (need_n) then
               do concurrent(k=1:ng, j=1:nxt)
                  fld(j, ng + nyl + k) = oh_buf_recv_north((k - 1)*nxt + j)
               end do
            end if
         else
            if (need_s) then
               do k = 1, ng
                  do j = 1, nxt
                     fld(j, k) = oh_buf_recv_south((k - 1)*nxt + j)
                  end do
               end do
            end if
            if (need_n) then
               do k = 1, ng
                  do j = 1, nxt
                     fld(j, ng + nyl + k) = oh_buf_recv_north((k - 1)*nxt + j)
                  end do
               end do
            end if
         end if
      end if

   end subroutine ocean_halo_centre_2d_impl

   ! ------------------------------------------------------------------
   ! Face-x-2D impl (ng as explicit argument)
   ! ------------------------------------------------------------------

   subroutine ocean_halo_face_x_2d_impl(fld, ng, device_resident)
      !! Two-pass X-then-Y halo exchange for a 2D x-face field.
      !! Core body shared by ocean_halo_face_x_2d (ng=oh_nghost) and
      !! ocean_halo_face_x_2d_wide (ng=ng_wide).
      integer, intent(in) :: ng
         !! Ghost cell width for this exchange
      real(wp), intent(inout) :: fld(oh_nx_local + 2*ng + 1, oh_ny_local + 2*ng)
         !! x-face field (nx_local + 2*ng + 1, ny_local + 2*ng)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory.  Default = .true.

      integer :: nxl, nyl, nxt, nxt1, nyt, j, k
      integer :: rk_e, rk_w, rk_n, rk_s
      integer :: nreq
      type(comm_t) :: comm
      type(request_t) :: reqs(MAX_REQS)
      type(MPI_Status) :: stats(MAX_REQS)
      logical :: need_e, need_w, need_n, need_s
      logical :: on_device

      on_device = .true.
      if (present(device_resident)) on_device = device_resident

      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = nxl + 2*ng
      nxt1 = nxt + 1
      nyt = nyl + 2*ng
      if (oh_decomp%px > 1 .or. oh_decomp%py > 1) comm = comm_env_compute_comm()

      call needs_flags(need_w, need_e, need_s, need_n)

      ! ---- X pass ----
      if (oh_decomp%px == 1) then
         if (oh_periodic_x) then
            call ocean_periodic_wrap_face_x_2d(fld, nxt1, nyt, nxl, nyl, ng, .true., .false.)
         end if
      else
         if (need_e) rk_e = ew_rank_east()
         if (need_w) rk_w = ew_rank_west()

         if (on_device) then
            if (need_e) then
               do concurrent(j=1:nyt, k=1:ng + 1)
                  oh_buf_send_east((j - 1)*(ng + 1) + k) = fld(nxl + k, j)
               end do
            end if
            if (need_w) then
               do concurrent(j=1:nyt, k=1:ng)
                  oh_buf_send_west((j - 1)*ng + k) = fld(ng + 1 + k, j)
               end do
            end if
         else
            if (need_e) then
               do j = 1, nyt
                  do k = 1, ng + 1
                     oh_buf_send_east((j - 1)*(ng + 1) + k) = fld(nxl + k, j)
                  end do
               end do
            end if
            if (need_w) then
               do j = 1, nyt
                  do k = 1, ng
                     oh_buf_send_west((j - 1)*ng + k) = fld(ng + 1 + k, j)
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_e) then
               !$acc host_data use_device(oh_buf_send_east, oh_buf_recv_east)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, (ng + 1)*nyt, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt, rk_e, TAG_OC_E_TO_W, reqs(nreq))
               !$acc end host_data
            end if
            if (need_w) then
               !$acc host_data use_device(oh_buf_send_west, oh_buf_recv_west)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, (ng + 1)*nyt, rk_w, TAG_OC_W_TO_E, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_e) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, (ng + 1)*nyt, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt, rk_e, TAG_OC_E_TO_W, reqs(nreq))
            end if
            if (need_w) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, (ng + 1)*nyt, rk_w, TAG_OC_W_TO_E, reqs(nreq))
            end if
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            if (need_w) then
               do concurrent(j=1:nyt, k=1:ng + 1)
                  fld(k, j) = oh_buf_recv_west((j - 1)*(ng + 1) + k)
               end do
            end if
            if (need_e) then
               do concurrent(j=1:nyt, k=1:ng)
                  fld(ng + nxl + 1 + k, j) = oh_buf_recv_east((j - 1)*ng + k)
               end do
            end if
         else
            if (need_w) then
               do j = 1, nyt
                  do k = 1, ng + 1
                     fld(k, j) = oh_buf_recv_west((j - 1)*(ng + 1) + k)
                  end do
               end do
            end if
            if (need_e) then
               do j = 1, nyt
                  do k = 1, ng
                     fld(ng + nxl + 1 + k, j) = oh_buf_recv_east((j - 1)*ng + k)
                  end do
               end do
            end if
         end if
      end if

      ! ---- Y pass (spans full i=1..nxt1 including x-ghosts) ----
      if (oh_decomp%py == 1) then
         if (oh_periodic_y) then
            call ocean_periodic_wrap_face_x_2d(fld, nxt1, nyt, nxl, nyl, ng, .false., .true.)
         end if
      else
         if (need_n) rk_n = ns_rank_north()
         if (need_s) rk_s = ns_rank_south()

         if (on_device) then
            if (need_n) then
               do concurrent(k=1:ng, j=1:nxt1)
                  oh_buf_send_north((k - 1)*nxt1 + j) = fld(j, nyl + k)
               end do
            end if
            if (need_s) then
               do concurrent(k=1:ng, j=1:nxt1)
                  oh_buf_send_south((k - 1)*nxt1 + j) = fld(j, ng + k)
               end do
            end if
         else
            if (need_n) then
               do k = 1, ng
                  do j = 1, nxt1
                     oh_buf_send_north((k - 1)*nxt1 + j) = fld(j, nyl + k)
                  end do
               end do
            end if
            if (need_s) then
               do k = 1, ng
                  do j = 1, nxt1
                     oh_buf_send_south((k - 1)*nxt1 + j) = fld(j, ng + k)
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_n) then
               !$acc host_data use_device(oh_buf_send_north, oh_buf_recv_north)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, nxt1*ng, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, nxt1*ng, rk_n, TAG_OC_N_TO_S, reqs(nreq))
               !$acc end host_data
            end if
            if (need_s) then
               !$acc host_data use_device(oh_buf_send_south, oh_buf_recv_south)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, nxt1*ng, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, nxt1*ng, rk_s, TAG_OC_S_TO_N, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_n) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, nxt1*ng, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, nxt1*ng, rk_n, TAG_OC_N_TO_S, reqs(nreq))
            end if
            if (need_s) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, nxt1*ng, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, nxt1*ng, rk_s, TAG_OC_S_TO_N, reqs(nreq))
            end if
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            if (need_s) then
               do concurrent(k=1:ng, j=1:nxt1)
                  fld(j, k) = oh_buf_recv_south((k - 1)*nxt1 + j)
               end do
            end if
            if (need_n) then
               do concurrent(k=1:ng, j=1:nxt1)
                  fld(j, ng + nyl + k) = oh_buf_recv_north((k - 1)*nxt1 + j)
               end do
            end if
         else
            if (need_s) then
               do k = 1, ng
                  do j = 1, nxt1
                     fld(j, k) = oh_buf_recv_south((k - 1)*nxt1 + j)
                  end do
               end do
            end if
            if (need_n) then
               do k = 1, ng
                  do j = 1, nxt1
                     fld(j, ng + nyl + k) = oh_buf_recv_north((k - 1)*nxt1 + j)
                  end do
               end do
            end if
         end if
      end if

   end subroutine ocean_halo_face_x_2d_impl

   ! ------------------------------------------------------------------
   ! Face-y-2D impl (ng as explicit argument)
   ! ------------------------------------------------------------------

   subroutine ocean_halo_face_y_2d_impl(fld, ng, device_resident)
      !! Two-pass X-then-Y halo exchange for a 2D y-face field.
      !! Core body shared by ocean_halo_face_y_2d (ng=oh_nghost) and
      !! ocean_halo_face_y_2d_wide (ng=ng_wide).
      integer, intent(in) :: ng
         !! Ghost cell width for this exchange
      real(wp), intent(inout) :: fld(oh_nx_local + 2*ng, oh_ny_local + 2*ng + 1)
         !! y-face field (nx_local + 2*ng, ny_local + 2*ng + 1)
      logical, intent(in), optional :: device_resident
         !! If .false., operate on host memory.  Default = .true.

      integer :: nxl, nyl, nxt, nyt, nyt1, i, k
      integer :: rk_e, rk_w, rk_n, rk_s
      integer :: nreq
      type(comm_t) :: comm
      type(request_t) :: reqs(MAX_REQS)
      type(MPI_Status) :: stats(MAX_REQS)
      logical :: need_e, need_w, need_n, need_s
      logical :: on_device

      on_device = .true.
      if (present(device_resident)) on_device = device_resident

      nxl = oh_nx_local
      nyl = oh_ny_local
      nxt = nxl + 2*ng
      nyt = nyl + 2*ng
      nyt1 = nyt + 1
      if (oh_decomp%px > 1 .or. oh_decomp%py > 1) comm = comm_env_compute_comm()

      call needs_flags(need_w, need_e, need_s, need_n)

      ! ---- X pass: standard centre-style, full y-face extent 1..nyt1 ----
      if (oh_decomp%px == 1) then
         if (oh_periodic_x) then
            call ocean_periodic_wrap_face_y_2d(fld, nxt, nyt1, nxl, nyl, ng, .true., .false.)
         end if
      else
         if (need_e) rk_e = ew_rank_east()
         if (need_w) rk_w = ew_rank_west()

         if (on_device) then
            if (need_e) then
               do concurrent(k=1:ng, i=1:nyt1)
                  oh_buf_send_east((k - 1)*nyt1 + i) = fld(nxl + k, i)
               end do
            end if
            if (need_w) then
               do concurrent(k=1:ng, i=1:nyt1)
                  oh_buf_send_west((k - 1)*nyt1 + i) = fld(ng + k, i)
               end do
            end if
         else
            if (need_e) then
               do k = 1, ng
                  do i = 1, nyt1
                     oh_buf_send_east((k - 1)*nyt1 + i) = fld(nxl + k, i)
                  end do
               end do
            end if
            if (need_w) then
               do k = 1, ng
                  do i = 1, nyt1
                     oh_buf_send_west((k - 1)*nyt1 + i) = fld(ng + k, i)
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_e) then
               !$acc host_data use_device(oh_buf_send_east, oh_buf_recv_east)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, ng*nyt1, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt1, rk_e, TAG_OC_E_TO_W, reqs(nreq))
               !$acc end host_data
            end if
            if (need_w) then
               !$acc host_data use_device(oh_buf_send_west, oh_buf_recv_west)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt1, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, ng*nyt1, rk_w, TAG_OC_W_TO_E, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_e) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_east, ng*nyt1, rk_e, TAG_OC_W_TO_E, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_east, ng*nyt1, rk_e, TAG_OC_E_TO_W, reqs(nreq))
            end if
            if (need_w) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_west, ng*nyt1, rk_w, TAG_OC_E_TO_W, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_west, ng*nyt1, rk_w, TAG_OC_W_TO_E, reqs(nreq))
            end if
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            if (need_w) then
               do concurrent(k=1:ng, i=1:nyt1)
                  fld(k, i) = oh_buf_recv_west((k - 1)*nyt1 + i)
               end do
            end if
            if (need_e) then
               do concurrent(k=1:ng, i=1:nyt1)
                  fld(ng + nxl + k, i) = oh_buf_recv_east((k - 1)*nyt1 + i)
               end do
            end if
         else
            if (need_w) then
               do k = 1, ng
                  do i = 1, nyt1
                     fld(k, i) = oh_buf_recv_west((k - 1)*nyt1 + i)
                  end do
               end do
            end if
            if (need_e) then
               do k = 1, ng
                  do i = 1, nyt1
                     fld(ng + nxl + k, i) = oh_buf_recv_east((k - 1)*nyt1 + i)
                  end do
               end do
            end if
         end if
      end if

      ! ---- Y pass: ownership — south rank owns seam face ----
      if (oh_decomp%py == 1) then
         if (oh_periodic_y) then
            call ocean_periodic_wrap_face_y_2d(fld, nxt, nyt1, nxl, nyl, ng, .false., .true.)
         end if
      else
         if (need_n) rk_n = ns_rank_north()
         if (need_s) rk_s = ns_rank_south()

         if (on_device) then
            if (need_n) then
               do concurrent(i=1:nxt, k=1:ng + 1)
                  oh_buf_send_north((i - 1)*(ng + 1) + k) = fld(i, nyl + k)
               end do
            end if
            if (need_s) then
               do concurrent(i=1:nxt, k=1:ng)
                  oh_buf_send_south((i - 1)*ng + k) = fld(i, ng + 1 + k)
               end do
            end if
         else
            if (need_n) then
               do i = 1, nxt
                  do k = 1, ng + 1
                     oh_buf_send_north((i - 1)*(ng + 1) + k) = fld(i, nyl + k)
                  end do
               end do
            end if
            if (need_s) then
               do i = 1, nxt
                  do k = 1, ng
                     oh_buf_send_south((i - 1)*ng + k) = fld(i, ng + 1 + k)
                  end do
               end do
            end if
         end if

         nreq = 0
         if (on_device) then
            if (need_n) then
               !$acc host_data use_device(oh_buf_send_north, oh_buf_recv_north)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, (ng + 1)*nxt, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, ng*nxt, rk_n, TAG_OC_N_TO_S, reqs(nreq))
               !$acc end host_data
            end if
            if (need_s) then
               !$acc host_data use_device(oh_buf_send_south, oh_buf_recv_south)
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, ng*nxt, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, (ng + 1)*nxt, rk_s, TAG_OC_S_TO_N, reqs(nreq))
               !$acc end host_data
            end if
         else
            if (need_n) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_north, (ng + 1)*nxt, rk_n, TAG_OC_S_TO_N, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_north, ng*nxt, rk_n, TAG_OC_N_TO_S, reqs(nreq))
            end if
            if (need_s) then
               nreq = nreq + 1
               call HALO_ISEND_N(comm, oh_buf_send_south, ng*nxt, rk_s, TAG_OC_N_TO_S, reqs(nreq))
               nreq = nreq + 1
               call HALO_IRECV_N(comm, oh_buf_recv_south, (ng + 1)*nxt, rk_s, TAG_OC_S_TO_N, reqs(nreq))
            end if
         end if
         if (nreq > 0) then
            call oh_count_msgs(nreq/2)
            call waitall(reqs(1:nreq), stats(1:nreq))
         end if

         if (on_device) then
            if (need_s) then
               do concurrent(i=1:nxt, k=1:ng + 1)
                  fld(i, k) = oh_buf_recv_south((i - 1)*(ng + 1) + k)
               end do
            end if
            if (need_n) then
               do concurrent(i=1:nxt, k=1:ng)
                  fld(i, ng + nyl + 1 + k) = oh_buf_recv_north((i - 1)*ng + k)
               end do
            end if
         else
            if (need_s) then
               do i = 1, nxt
                  do k = 1, ng + 1
                     fld(i, k) = oh_buf_recv_south((i - 1)*(ng + 1) + k)
                  end do
               end do
            end if
            if (need_n) then
               do i = 1, nxt
                  do k = 1, ng
                     fld(i, ng + nyl + 1 + k) = oh_buf_recv_north((i - 1)*ng + k)
                  end do
               end do
            end if
         end if
      end if

   end subroutine ocean_halo_face_y_2d_impl

end module rdb_ocean_halo
