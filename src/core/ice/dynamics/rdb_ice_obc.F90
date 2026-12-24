!! Moving sea ice at the open edges of the ocean (roundabout-original).
module rdb_ice_obc
   !! `[ocean.ice_obc]`: what the CICE-port ice does at a physical edge where the ocean is open. The mode of
   !! an edge is `ice_mode` of its `ocean_bc_face_tag_t` (`ICE_EDGE_*`); it acts on the rank that owns the
   !! edge (`has_*`). An edge without a mode is land for the ice, and nothing here runs for it.
   !!
   !! **State.** The ghost cells beyond an open edge hold ice: a copy of the edge cell
   !! (`ICE_EDGE_ZERO_GRADIENT`) or a prescribed column (`ICE_EDGE_PRESCRIBED`, on the wet
   !! ghosts), one constant for the edge or, with mode `"file"`, one per cell along it
   !! (`ice_obc_line_t`). The transport reads them as its upwind values when the ice drifts in, and the
   !! rheology reads their strength.
   !!
   !! **Velocity.** The solver has no momentum balance at the edge face, whose outer half is ghost. The normal
   !! velocity there is that of the next face inside, after every subcycle, and the tangential velocity
   !! beyond the edge is that of the edge row: zero normal gradient, so no strain and no reflected stress
   !! at the edge. The next face inside being land, or stopped by landfast ice, closes the edge face too.
   !!
   !! **Inflow into open water.** Where the next face inside carries no ice the solver leaves it at rest, and
   !! prescribed ice could never enter. There the edge face takes the free drift of thin ice instead,
   !! `u = u_ocn + tau/sqrt(|tau| rho_w Cw)` (stress balance without Coriolis, tilt or turning angle; Leppäranta
   !! 2011, chapter 6), with the open-water wind stress `tau` (`tau_a_x/y`: no ice stress exists where
   !! there is no ice) and the ocean velocity of the next face inside.
   !!
   !! **Corners and decomposition.** The west and east bands are filled for every row and the south and north
   !! bands then for every column, after the exchange. The edge faces themselves are set before it, on the
   !! owned rows, so an exchange along the edge carries them. A decomposed run equals the serial one bit for bit.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int8, int64
   use rdb_config, only: config_t, ocean_ice_obc_edge_config_t
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ice_cgrid_metrics, only: ice_halo_faces
   use rdb_ice_cice_state, only: ice_cice_state_t
   use rdb_ice_evp_c_prep, only: EVP_BIT_E, EVP_BIT_N, EVP_BIT_FE, EVP_BIT_FN
   use rdb_ice_params, only: ice_constants_t, ice_salinity_profile, ice_q_from_T, ice_qsno_init_from_T
   use rdb_ice_seed, only: ice_seed_uniform_impl
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, ocean_bc_face_tag_t, ICE_EDGE_CLOSED, &
                                       ICE_EDGE_ZERO_GRADIENT, ICE_EDGE_PRESCRIBED
   implicit none
   private

   public :: ice_obc_t
   public :: ice_edge_mode_from_name, ice_obc_any
   public :: ice_obc_line_t, ice_obc_line_build
   public :: ice_obc_fill_state, ice_obc_fill_centre
   public :: ice_obc_halo_faces, ice_obc_edge_faces, ice_obc_inflow_faces, ice_obc_ghost_faces, ice_obc_edge_copy

   integer, parameter :: EDGE_W = 1, EDGE_E = 2, EDGE_S = 3, EDGE_N = 4
      !! Second index of the prescribed columns, and the index of the lines.

   real(wp), parameter :: LINE_A_MIN = 1.0e-6_wp
      !! Concentration below which a cell of a line is open water.
   real(wp), parameter :: LINE_TOL = 1.0e-5_wp
      !! Round-off of single-precision files.
   real(wp), parameter :: LINE_H_MAX = 999.0_wp
      !! Thickness [m] at which a value is no ice (a fill value); the top category holds all below it.
   real(wp), parameter :: LINE_T_MIN = -100.0_wp, LINE_T_MAX = 10.0_wp
      !! Range of surface temperatures [degC] that are not kelvins or fill values.

   type :: ice_obc_line_t
      !! The ice beyond one edge of mode `"file"`: a column per cell of the whole GLOBAL edge, so that a rank finds
      !! the rows past its seams without an exchange. Allocated on the ranks that own a part of the edge.
      logical :: file = .false.
         !! The mode of the edge is `"file"` (the same on every rank).
      logical :: loaded = .false.
         !! The columns hold the ice of some time; until then the ghosts are copies of the edge cell.
      integer :: n = 0
         !! Cells of the line; 0 on a rank away from the edge.
      integer :: id_a = 0, id_v = 0, id_s = 0, id_t = 0
         !! Its fields in the shared reader (`rdb_ice_obc_input`); 0: not in the file.
      real(wp) :: h_snow = 0.0_wp, t_ice = 0.0_wp
         !! Snow depth on the ice [m] and surface temperature [degC] where the file has none.
      real(wp), allocatable :: a(:), v(:), s(:), t(:)
         !! As read, `(n)`: concentration, ice and snow volume per cell area [m], surface temperature [degC].
      real(wp), allocatable :: aicen(:, :), vicen(:, :), vsnon(:, :), Tsfcn(:, :)
         !! `(n, ncat)`; the columns below as in `ice_obc_t`, the cell index first.
      real(wp), allocatable :: qicen(:, :), sicen(:, :), qsnon(:, :), aice0(:, :)
   contains
      procedure, non_overridable :: bytes => line_bytes
   end type ice_obc_line_t

   type :: ice_obc_t
      !! The prescribed columns of the four edges, the layout of `ice_cice_state_t` without its cells.
      !! Allocated when an edge of the domain is prescribed (on every rank).
      logical :: is_init = .false.
      logical :: mapped = .false.
      real(wp), allocatable :: aicen(:, :), vicen(:, :), vsnon(:, :), Tsfcn(:, :)
         !! `(ncat, 4)`.
      real(wp), allocatable :: qicen(:, :), sicen(:, :)
         !! `(ncat*nilyr, 4)`, the category index fastest.
      real(wp), allocatable :: qsnon(:, :)
         !! `(ncat*nslyr, 4)`.
      real(wp), allocatable :: aice0(:, :)
         !! `(1, 4)`: open water.
      logical :: any_file = .false.
         !! Some edge of the domain reads its ice from a file (the same on every rank).
      type(ice_obc_line_t) :: line(4)
      real(wp) :: tf = 0.0_wp
         !! Freezing point at the ice base [degC].
      real(wp), allocatable :: sprof(:)
         !! `(nilyr)`: salinity of the ice layers [ppt]; allocated with `any_file`.
   contains
      procedure, non_overridable :: init => obc_init
      procedure, non_overridable :: enter_data => obc_enter_data
      procedure, non_overridable :: exit_data => obc_exit_data
      procedure, non_overridable :: destroy => obc_destroy
      procedure, non_overridable :: bytes => obc_bytes
   end type ice_obc_t

contains

   pure function ice_edge_mode_from_name(name) result(mode)
      !! `ICE_EDGE_*` of a `[ocean.ice_obc]` spelling; closed for `"unset"` and anything unrecognised (the
      !! configure-time check reports it).
      character(len=*), intent(in) :: name
      integer :: mode

      select case (trim(adjustl(name)))
      case ("zero_gradient")
         mode = ICE_EDGE_ZERO_GRADIENT
      case ("prescribed", "file")
         mode = ICE_EDGE_PRESCRIBED
      case default
         mode = ICE_EDGE_CLOSED
      end select
   end function ice_edge_mode_from_name

   pure function edge_open(tag, has_edge) result(open)
      !! This rank owns the edge and the ice crosses it.
      type(ocean_bc_face_tag_t), intent(in) :: tag
      logical, intent(in) :: has_edge
      logical :: open

      open = has_edge .and. tag%ice_mode /= ICE_EDGE_CLOSED
   end function edge_open

   pure function ice_obc_any(bc) result(any_open)
      !! Some edge of the DOMAIN is open for the ice: the same answer on every rank.
      type(ocean_bc_state_t), intent(in) :: bc
      logical :: any_open

      any_open = bc%west%ice_mode /= ICE_EDGE_CLOSED .or. bc%east%ice_mode /= ICE_EDGE_CLOSED .or. &
                 bc%south%ice_mode /= ICE_EDGE_CLOSED .or. bc%north%ice_mode /= ICE_EDGE_CLOSED
   end function ice_obc_any

   ! ------------------------------------------------------------------
   ! slot
   ! ------------------------------------------------------------------

   subroutine obc_init(this, grid, cfg, cice, ierr)
      !! Build the prescribed columns (host, once): one slab in the category that holds it, as
      !! `ice_cice_ic_apply` seeds the initial ice. `ierr /= 0`: the seeder refused a column (`ICE_SEED_*`).
      !! A no-op unless an edge is prescribed.
      class(ice_obc_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      type(config_t), intent(in) :: cfg
      type(ice_cice_state_t), intent(in) :: cice
      integer, intent(out) :: ierr
      real(wp) :: S_ref
      real(wp) :: prof(cice%nilyr + 1)

      ierr = 0
      S_ref = cfg%ocean%ic%S_ref
      call this%destroy()
      if (all([ice_edge_mode_from_name(cfg%ocean%ice_obc%west%mode), &
               ice_edge_mode_from_name(cfg%ocean%ice_obc%east%mode), &
               ice_edge_mode_from_name(cfg%ocean%ice_obc%south%mode), &
               ice_edge_mode_from_name(cfg%ocean%ice_obc%north%mode)] /= ICE_EDGE_PRESCRIBED)) return
      allocate (this%aicen(cice%ncat, 4), this%vicen(cice%ncat, 4), this%vsnon(cice%ncat, 4), &
                this%Tsfcn(cice%ncat, 4), source=0.0_wp)
      allocate (this%qicen(cice%ncat*cice%nilyr, 4), this%sicen(cice%ncat*cice%nilyr, 4), source=0.0_wp)
      allocate (this%qsnon(cice%ncat*cice%nslyr, 4), source=0.0_wp)
      allocate (this%aice0(1, 4), source=1.0_wp)
      call obc_column(this, cice, cfg%ocean%ice_obc%west, S_ref, EDGE_W, ierr)
      if (ierr == 0) call obc_column(this, cice, cfg%ocean%ice_obc%east, S_ref, EDGE_E, ierr)
      if (ierr == 0) call obc_column(this, cice, cfg%ocean%ice_obc%south, S_ref, EDGE_S, ierr)
      if (ierr == 0) call obc_column(this, cice, cfg%ocean%ice_obc%north, S_ref, EDGE_N, ierr)
      if (ierr /= 0) then
         call this%destroy()
         return
      end if
      call line_init(this%line(EDGE_W), cfg%ocean%ice_obc%west, cice, grid%ny_global, grid%i_offset_global == 0)
      call line_init(this%line(EDGE_E), cfg%ocean%ice_obc%east, cice, grid%ny_global, &
                     grid%i_offset_global + grid%nx_phys == grid%nx_global)
      call line_init(this%line(EDGE_S), cfg%ocean%ice_obc%south, cice, grid%nx_global, grid%j_offset_global == 0)
      call line_init(this%line(EDGE_N), cfg%ocean%ice_obc%north, cice, grid%nx_global, &
                     grid%j_offset_global + grid%ny_phys == grid%ny_global)
      this%any_file = any(this%line%file)
      if (this%any_file) then
         this%tf = -cice%p%c%depressT*S_ref
         call ice_salinity_profile(cice%nilyr, cice%p%c%saltmax, cice%p%c%min_salin, prof)
         this%sprof = prof(1:cice%nilyr)
      end if
      this%is_init = .true.
   end subroutine obc_init

   subroutine line_init(line, e, cice, n, mine)
      !! The line of an edge of mode `"file"`, without ice; nothing for another mode or on a rank away from it.
      type(ice_obc_line_t), intent(inout) :: line
      type(ocean_ice_obc_edge_config_t), intent(in) :: e
      type(ice_cice_state_t), intent(in) :: cice
      integer, intent(in) :: n
      logical, intent(in) :: mine

      line%file = trim(adjustl(e%mode)) == "file"
      if (.not. (line%file .and. mine)) return
      line%n = n
      line%h_snow = e%h_snow
      line%t_ice = e%t_ice
      allocate (line%a(n), line%v(n), line%s(n), line%t(n), source=0.0_wp)
      allocate (line%aicen(n, cice%ncat), line%vicen(n, cice%ncat), line%vsnon(n, cice%ncat), &
                line%Tsfcn(n, cice%ncat), source=0.0_wp)
      allocate (line%qicen(n, cice%ncat*cice%nilyr), line%sicen(n, cice%ncat*cice%nilyr), source=0.0_wp)
      allocate (line%qsnon(n, cice%ncat*cice%nslyr), source=0.0_wp)
      allocate (line%aice0(n, 1), source=1.0_wp)
   end subroutine line_init

   subroutine obc_column(this, cice, e, S_ref, k, ierr)
      !! Column `k` from the knobs of its edge (left empty unless the edge is prescribed).
      class(ice_obc_t), intent(inout) :: this
      type(ice_cice_state_t), intent(in) :: cice
      type(ocean_ice_obc_edge_config_t), intent(in) :: e
      real(wp), intent(in) :: S_ref
         !! Reference salinity of the equation of state: the freezing point at the ice base.
      integer, intent(in) :: k
      integer, intent(out) :: ierr
      real(wp) :: a(1, 1, cice%ncat), vi(1, 1, cice%ncat), vs(1, 1, cice%ncat), ts(1, 1, cice%ncat)
      real(wp) :: qi(1, 1, cice%ncat, cice%nilyr), si(1, 1, cice%ncat, cice%nilyr), qs(1, 1, cice%ncat, cice%nslyr)
      real(wp) :: tf

      ierr = 0
      if (trim(adjustl(e%mode)) /= "prescribed") return
      tf = -cice%p%c%depressT*S_ref
      call ice_seed_uniform_impl(1, 1, cice%ncat, cice%nilyr, cice%nslyr, cice%p, cice%hin_max, e%conc, e%h_ice, &
                                 e%h_snow, min(e%t_ice, cice%p%c%Timelt), tf, a, vi, vs, ts, qi, si, qs, ierr)
      if (ierr /= 0) return
      this%aicen(:, k) = a(1, 1, :)
      this%vicen(:, k) = vi(1, 1, :)
      this%vsnon(:, k) = vs(1, 1, :)
      this%Tsfcn(:, k) = ts(1, 1, :)
      this%qicen(:, k) = reshape(qi, [size(qi)])
      this%sicen(:, k) = reshape(si, [size(si)])
      this%qsnon(:, k) = reshape(qs, [size(qs)])
      this%aice0(1, k) = 1.0_wp - e%conc
   end subroutine obc_column

   subroutine obc_enter_data(this)
      !! Map the component arrays (poly TBP delegating to a `type(...)` impl).
      class(ice_obc_t), intent(inout) :: this
      select type (this)
      type is (ice_obc_t)
         call obc_enter_data_impl(this)
      class default
         error stop "obc_enter_data: unmapped dynamic type"
      end select
   end subroutine obc_enter_data

   subroutine obc_enter_data_impl(this)
      !! Non-polymorphic body of `obc_enter_data`.
      type(ice_obc_t), intent(inout) :: this
      integer :: k
      if (.not. this%is_init .or. this%mapped) return
      ! [acc->omp] map the parent first: libomptarget refuses to extend
      ! a partially mapped struct (see map_parent_first in acc_to_omp.py).
#ifndef __INTEL_LLVM_COMPILER
      !$omp target enter data map(to: this)
#endif
      !$omp target enter data map(to: this%aicen, this%vicen, this%vsnon, this%Tsfcn)
      !$omp target enter data map(to: this%qicen, this%sicen, this%qsnon, this%aice0)
      if (this%any_file) then
         !$omp target enter data map(to: this%sprof)
         do k = 1, 4
            call line_enter_data(this%line(k))
         end do
      end if
      this%mapped = .true.
   end subroutine obc_enter_data_impl

   subroutine line_enter_data(line)
      !! Map one line.
      type(ice_obc_line_t), intent(inout) :: line
      if (line%n == 0) return
      ! [acc->omp] map the parent first: libomptarget refuses to extend
      ! a partially mapped struct (see map_parent_first in acc_to_omp.py).
#ifndef __INTEL_LLVM_COMPILER
      !$omp target enter data map(to: line)
#endif
      !$omp target enter data map(to: line%a, line%v, line%s, line%t)
      !$omp target enter data map(to: line%aicen, line%vicen, line%vsnon, line%Tsfcn)
      !$omp target enter data map(to: line%qicen, line%sicen, line%qsnon, line%aice0)
   end subroutine line_enter_data

   subroutine line_exit_data(line)
      !! Unmap one line.
      type(ice_obc_line_t), intent(inout) :: line
      if (line%n == 0) return
      !$omp target exit data map(delete: line%qicen, line%sicen, line%qsnon, line%aice0)
      !$omp target exit data map(delete: line%aicen, line%vicen, line%vsnon, line%Tsfcn)
      !$omp target exit data map(delete: line%a, line%v, line%s, line%t)
#ifndef __INTEL_LLVM_COMPILER
      !$omp target exit data map(release: line)
#endif
   end subroutine line_exit_data

   subroutine obc_exit_data(this)
      !! Unmap the component arrays (poly TBP delegating to a `type(...)` impl).
      class(ice_obc_t), intent(inout) :: this
      select type (this)
      type is (ice_obc_t)
         call obc_exit_data_impl(this)
      class default
         error stop "obc_exit_data: unmapped dynamic type"
      end select
   end subroutine obc_exit_data

   subroutine obc_exit_data_impl(this)
      !! Non-polymorphic body of `obc_exit_data`.
      type(ice_obc_t), intent(inout) :: this
      integer :: k
      if (.not. this%is_init .or. .not. this%mapped) return
      if (this%any_file) then
         do k = 1, 4
            call line_exit_data(this%line(k))
         end do
         !$omp target exit data map(delete: this%sprof)
      end if
      !$omp target exit data map(delete: this%qicen, this%sicen, this%qsnon, this%aice0)
      !$omp target exit data map(delete: this%aicen, this%vicen, this%vsnon, this%Tsfcn)
      this%mapped = .false.
#ifndef __INTEL_LLVM_COMPILER
      !$omp target exit data map(release: this)
#endif
   end subroutine obc_exit_data_impl

   subroutine obc_destroy(this)
      !! Reverse of `init` (unmaps first).
      class(ice_obc_t), intent(inout) :: this
      integer :: k

      if (this%mapped) call this%exit_data()
      if (allocated(this%aicen)) deallocate (this%aicen, this%vicen, this%vsnon, this%Tsfcn)
      if (allocated(this%qicen)) deallocate (this%qicen, this%sicen)
      if (allocated(this%qsnon)) deallocate (this%qsnon)
      if (allocated(this%aice0)) deallocate (this%aice0)
      if (allocated(this%sprof)) deallocate (this%sprof)
      do k = 1, 4
         call line_reset(this%line(k))
      end do
      this%any_file = .false.
      this%is_init = .false.
   end subroutine obc_destroy

   subroutine line_reset(line)
      !! Back to the default initialisation, with nothing allocated.
      type(ice_obc_line_t), intent(out) :: line

      line%loaded = .false.
   end subroutine line_reset

   pure function obc_bytes(this) result(nbytes)
      !! Counted allocatable footprint.
      class(ice_obc_t), intent(in) :: this
      integer(int64) :: nbytes
      integer :: k

      nbytes = 0_int64
      if (.not. this%is_init) return
      nbytes = 0_int64 &
               + arr_bytes(this%aicen) &
               + arr_bytes(this%vicen) &
               + arr_bytes(this%vsnon) &
               + arr_bytes(this%Tsfcn) &
               + arr_bytes(this%qicen) &
               + arr_bytes(this%sicen) &
               + arr_bytes(this%qsnon) &
               + arr_bytes(this%aice0) &
               + arr_bytes(this%sprof) &
               + 0_int64
      do k = 1, 4
         nbytes = nbytes + this%line(k)%bytes()
      end do
   end function obc_bytes

   pure function line_bytes(this) result(nbytes)
      !! Counted allocatable footprint of one line.
      class(ice_obc_line_t), intent(in) :: this
      integer(int64) :: nbytes

      nbytes = 0_int64
      if (this%n == 0) return
      nbytes = arr_bytes(this%a) + arr_bytes(this%v) + arr_bytes(this%s) + arr_bytes(this%t) &
               + arr_bytes(this%aicen) + arr_bytes(this%vicen) + arr_bytes(this%vsnon) + arr_bytes(this%Tsfcn) &
               + arr_bytes(this%qicen) + arr_bytes(this%sicen) + arr_bytes(this%qsnon) + arr_bytes(this%aice0)
   end function line_bytes

   ! ------------------------------------------------------------------
   ! drivers (host shims over the flat kernels)
   ! ------------------------------------------------------------------

   subroutine ice_obc_fill_state(obc, grid, bc, hm, c)
      !! Fill the ghosts of the category state and `aice0` beyond the open edges, after their seam exchange.
      type(ice_obc_t), intent(in) :: obc
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(ice_cice_state_t), intent(inout) :: c
      real(wp), intent(in) :: hm(c%nx, c%ny)
         !! Open mask of the T cells, `ice_cgrid_metrics_t%hm`.
      integer :: nc

      if (.not. ice_obc_any(bc)) return
      nc = c%ncat
      call fill_field(obc%aicen, obc%line(EDGE_W)%aicen, obc%line(EDGE_E)%aicen, obc%line(EDGE_S)%aicen, &
                      obc%line(EDGE_N)%aicen, nc, c%aicen)
      call fill_field(obc%vicen, obc%line(EDGE_W)%vicen, obc%line(EDGE_E)%vicen, obc%line(EDGE_S)%vicen, &
                      obc%line(EDGE_N)%vicen, nc, c%vicen)
      call fill_field(obc%vsnon, obc%line(EDGE_W)%vsnon, obc%line(EDGE_E)%vsnon, obc%line(EDGE_S)%vsnon, &
                      obc%line(EDGE_N)%vsnon, nc, c%vsnon)
      call fill_field(obc%Tsfcn, obc%line(EDGE_W)%Tsfcn, obc%line(EDGE_E)%Tsfcn, obc%line(EDGE_S)%Tsfcn, &
                      obc%line(EDGE_N)%Tsfcn, nc, c%Tsfcn)
      call fill_field(obc%qicen, obc%line(EDGE_W)%qicen, obc%line(EDGE_E)%qicen, obc%line(EDGE_S)%qicen, &
                      obc%line(EDGE_N)%qicen, nc*c%nilyr, c%qicen)
      call fill_field(obc%sicen, obc%line(EDGE_W)%sicen, obc%line(EDGE_E)%sicen, obc%line(EDGE_S)%sicen, &
                      obc%line(EDGE_N)%sicen, nc*c%nilyr, c%sicen)
      call fill_field(obc%qsnon, obc%line(EDGE_W)%qsnon, obc%line(EDGE_E)%qsnon, obc%line(EDGE_S)%qsnon, &
                      obc%line(EDGE_N)%qsnon, nc*c%nslyr, c%qsnon)
      call fill_field(obc%aice0, obc%line(EDGE_W)%aice0, obc%line(EDGE_E)%aice0, obc%line(EDGE_S)%aice0, &
                      obc%line(EDGE_N)%aice0, 1, c%aice0)

   contains

      subroutine fill_field(col, lw, le, ls, ln, nz, fld)
         !! One field: every open edge copies its edge cell, then a prescribed one lays its column, or its
         !! line of columns, over that. West and east before south and north, whose bands take the corners.
         real(wp), allocatable, intent(in) :: col(:, :), lw(:, :), le(:, :), ls(:, :), ln(:, :)
         integer, intent(in) :: nz
         real(wp), intent(inout) :: fld(c%nx, c%ny, nz)
         integer :: is, ie, js, je, i_off, j_off

         i_off = grid%i_offset_global - grid%nghost
         j_off = grid%j_offset_global - grid%nghost
         is = grid%nghost + 1
         ie = grid%nghost + grid%nx_phys
         js = grid%nghost + 1
         je = grid%nghost + grid%ny_phys
         if (edge_open(bc%west, bc%has_west)) then
            call band_copy_x(c%nx, c%ny, nz, 1, is - 1, is, fld)
            if (obc%line(EDGE_W)%loaded) then
               call band_line_x(c%nx, c%ny, nz, 1, is - 1, 1, c%ny, obc%line(EDGE_W)%n, j_off, bc%periodic_y, &
                                lw, hm, fld)
            else if (bc%west%ice_mode == ICE_EDGE_PRESCRIBED .and. .not. obc%line(EDGE_W)%file) then
               call band_column(c%nx, c%ny, nz, 1, is - 1, 1, c%ny, EDGE_W, col, hm, fld)
            end if
         end if
         if (edge_open(bc%east, bc%has_east)) then
            call band_copy_x(c%nx, c%ny, nz, ie + 1, c%nx, ie, fld)
            if (obc%line(EDGE_E)%loaded) then
               call band_line_x(c%nx, c%ny, nz, ie + 1, c%nx, 1, c%ny, obc%line(EDGE_E)%n, j_off, bc%periodic_y, &
                                le, hm, fld)
            else if (bc%east%ice_mode == ICE_EDGE_PRESCRIBED .and. .not. obc%line(EDGE_E)%file) then
               call band_column(c%nx, c%ny, nz, ie + 1, c%nx, 1, c%ny, EDGE_E, col, hm, fld)
            end if
         end if
         if (edge_open(bc%south, bc%has_south)) then
            call band_copy_y(c%nx, c%ny, nz, 1, js - 1, js, fld)
            if (obc%line(EDGE_S)%loaded) then
               call band_line_y(c%nx, c%ny, nz, 1, c%nx, 1, js - 1, obc%line(EDGE_S)%n, i_off, bc%periodic_x, &
                                ls, hm, fld)
            else if (bc%south%ice_mode == ICE_EDGE_PRESCRIBED .and. .not. obc%line(EDGE_S)%file) then
               call band_column(c%nx, c%ny, nz, 1, c%nx, 1, js - 1, EDGE_S, col, hm, fld)
            end if
         end if
         if (edge_open(bc%north, bc%has_north)) then
            call band_copy_y(c%nx, c%ny, nz, je + 1, c%ny, je, fld)
            if (obc%line(EDGE_N)%loaded) then
               call band_line_y(c%nx, c%ny, nz, 1, c%nx, je + 1, c%ny, obc%line(EDGE_N)%n, i_off, bc%periodic_x, &
                                ln, hm, fld)
            else if (bc%north%ice_mode == ICE_EDGE_PRESCRIBED .and. .not. obc%line(EDGE_N)%file) then
               call band_column(c%nx, c%ny, nz, 1, c%nx, je + 1, c%ny, EDGE_N, col, hm, fld)
            end if
         end if
      end subroutine fill_field

   end subroutine ice_obc_fill_state

   subroutine ice_obc_line_build(obc, grid, cice, hm, nbad)
      !! The columns of every `"file"` edge from the values read (`a, v, s, t` of its line). `nbad` counts the
      !! owned wet cells beyond those edges with a value that is no ice state (this rank only).
      type(ice_obc_t), intent(inout) :: obc
      type(hgrid_t), intent(in) :: grid
      type(ice_cice_state_t), intent(in) :: cice
      real(wp), intent(in) :: hm(cice%nx, cice%ny)
      integer(int64), intent(out) :: nbad
      integer(int64) :: nb
      integer :: k, is, ie, js, je

      nbad = 0_int64
      is = grid%nghost + 1
      ie = grid%nghost + grid%nx_phys
      js = grid%nghost + 1
      je = grid%nghost + grid%ny_phys
      do k = 1, 4
         if (obc%line(k)%n == 0) cycle
         select case (k)
         case (EDGE_W)
            call build_line(.true., obc%line(k), is - 1, is - 1, js, je)
         case (EDGE_E)
            call build_line(.true., obc%line(k), ie + 1, ie + 1, js, je)
         case (EDGE_S)
            call build_line(.false., obc%line(k), is, ie, js - 1, js - 1)
         case default
            call build_line(.false., obc%line(k), is, ie, je + 1, je + 1)
         end select
         nbad = nbad + nb
      end do

   contains

      subroutine build_line(along_y, line, i0, i1, j0, j1)
         !! One line; `(i0:i1, j0:j1)` are the owned ghost cells next to the edge.
         logical, intent(in) :: along_y
            !! A west or east edge.
         type(ice_obc_line_t), intent(inout) :: line
         integer, intent(in) :: i0, i1, j0, j1

         call count_bad(along_y, line%n, cice%nx, cice%ny, i0, i1, j0, j1, grid%i_offset_global - grid%nghost, &
                        grid%j_offset_global - grid%nghost, hm, line%a, line%v, line%s, &
                        line%t, nb)
         call line_columns(line%n, cice%ncat, cice%nilyr, cice%nslyr, cice%p%c, cice%p%thermo%l_brine, obc%tf, &
                           cice%hin_max, obc%sprof, line%a, line%v, line%s, line%t, line%aicen, line%vicen, &
                           line%vsnon, line%Tsfcn, line%qicen, line%sicen, line%qsnon, line%aice0)
         line%loaded = .true.
      end subroutine build_line

   end subroutine ice_obc_line_build

   subroutine ice_obc_fill_centre(grid, bc, fld)
      !! The ghosts of a cell-centred field beyond the open edges as copies of the edge cell, after its exchange.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: fld(grid%nx_total, grid%ny_total)
      integer :: nx, ny, is, ie, js, je

      nx = grid%nx_total
      ny = grid%ny_total
      is = grid%nghost + 1
      ie = grid%nghost + grid%nx_phys
      js = grid%nghost + 1
      je = grid%nghost + grid%ny_phys
      if (edge_open(bc%west, bc%has_west)) call band_copy_x(nx, ny, 1, 1, is - 1, is, fld)
      if (edge_open(bc%east, bc%has_east)) call band_copy_x(nx, ny, 1, ie + 1, nx, ie, fld)
      if (edge_open(bc%south, bc%has_south)) call band_copy_y(nx, ny, 1, 1, js - 1, js, fld)
      if (edge_open(bc%north, bc%has_north)) call band_copy_y(nx, ny, 1, je + 1, ny, je, fld)
   end subroutine ice_obc_fill_centre

   subroutine ice_obc_halo_faces(grid, bc, epm, npm, u, v, negate)
      !! `ice_halo_faces` with the open edges: the edge faces before it, the ghosts beyond them after it.
      !! Without an open edge it is `ice_halo_faces`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(in) :: epm(grid%nx_total, grid%ny_total), npm(grid%nx_total, grid%ny_total)
      real(wp), intent(inout) :: u(grid%nx_total + 1, grid%ny_total), v(grid%nx_total, grid%ny_total + 1)
      logical, intent(in), optional :: negate
         !! As `ice_halo_faces`.

      if (ice_obc_any(bc)) call ice_obc_edge_faces(grid, bc, epm, npm, u, v)
      call ice_halo_faces(grid, bc, u, v, negate=negate)
      if (ice_obc_any(bc)) call ice_obc_ghost_faces(grid, bc, u, v)
   end subroutine ice_obc_halo_faces

   subroutine ice_obc_edge_faces(grid, bc, epm, npm, u, v)
      !! The owned faces ON the open edges take the value of the next face inside.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(in) :: epm(grid%nx_total, grid%ny_total), npm(grid%nx_total, grid%ny_total)
      real(wp), intent(inout) :: u(grid%nx_total + 1, grid%ny_total), v(grid%nx_total, grid%ny_total + 1)
      integer :: nx, ny, is, ie, js, je

      nx = grid%nx_total
      ny = grid%ny_total
      is = grid%nghost + 1
      ie = grid%nghost + grid%nx_phys
      js = grid%nghost + 1
      je = grid%nghost + grid%ny_phys
      if (edge_open(bc%west, bc%has_west)) call edge_face_x(nx, ny, js, je, is, is + 1, epm, u)
      if (edge_open(bc%east, bc%has_east)) call edge_face_x(nx, ny, js, je, ie + 1, ie, epm, u)
      if (edge_open(bc%south, bc%has_south)) call edge_face_y(nx, ny, is, ie, js, js + 1, npm, v)
      if (edge_open(bc%north, bc%has_north)) call edge_face_y(nx, ny, is, ie, je + 1, je, npm, v)
   end subroutine ice_obc_edge_faces

   subroutine ice_obc_inflow_faces(grid, bc, drag, epm, npm, imask, tau_a_x, tau_a_y, uocnE, vocnN, u, v)
      !! The owned faces on a prescribed edge take the free drift of the module docstring where the next face
      !! inside has no ice, after `ice_obc_edge_faces`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(in) :: drag
         !! `rho_w Cw` [kg/m3].
      real(wp), intent(in) :: epm(grid%nx_total, grid%ny_total), npm(grid%nx_total, grid%ny_total)
      integer(int8), intent(in) :: imask(grid%nx_total, grid%ny_total)
      real(wp), intent(in) :: tau_a_x(grid%nx_total + 1, grid%ny_total), tau_a_y(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in) :: uocnE(grid%nx_total, grid%ny_total), vocnN(grid%nx_total, grid%ny_total)
      real(wp), intent(inout) :: u(grid%nx_total + 1, grid%ny_total), v(grid%nx_total, grid%ny_total + 1)
      integer :: nx, ny, is, ie, js, je

      nx = grid%nx_total
      ny = grid%ny_total
      is = grid%nghost + 1
      ie = grid%nghost + grid%nx_phys
      js = grid%nghost + 1
      je = grid%nghost + grid%ny_phys
      if (bc%has_west .and. bc%west%ice_inflow) then
         call inflow_x(nx, ny, js, je, is, is + 1, drag, epm, imask, tau_a_x, tau_a_y, uocnE, u)
      end if
      if (bc%has_east .and. bc%east%ice_inflow) then
         call inflow_x(nx, ny, js, je, ie + 1, ie, drag, epm, imask, tau_a_x, tau_a_y, uocnE, u)
      end if
      if (bc%has_south .and. bc%south%ice_inflow) then
         call inflow_y(nx, ny, is, ie, js, js + 1, drag, npm, imask, tau_a_x, tau_a_y, vocnN, v)
      end if
      if (bc%has_north .and. bc%north%ice_inflow) then
         call inflow_y(nx, ny, is, ie, je + 1, je, drag, npm, imask, tau_a_x, tau_a_y, vocnN, v)
      end if
   end subroutine ice_obc_inflow_faces

   subroutine ice_obc_ghost_faces(grid, bc, u, v)
      !! The faces beyond the open edges, after the exchange: the normal component from the edge face, the
      !! tangential one from the edge row.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: u(grid%nx_total + 1, grid%ny_total), v(grid%nx_total, grid%ny_total + 1)
      integer :: nx, ny, is, ie, js, je

      nx = grid%nx_total
      ny = grid%ny_total
      is = grid%nghost + 1
      ie = grid%nghost + grid%nx_phys
      js = grid%nghost + 1
      je = grid%nghost + grid%ny_phys
      if (edge_open(bc%west, bc%has_west)) then
         call band_copy_x(nx + 1, ny, 1, 1, is - 1, is, u)
         call band_copy_x(nx, ny + 1, 1, 1, is - 1, is, v)
      end if
      if (edge_open(bc%east, bc%has_east)) then
         call band_copy_x(nx + 1, ny, 1, ie + 2, nx + 1, ie + 1, u)
         call band_copy_x(nx, ny + 1, 1, ie + 1, nx, ie, v)
      end if
      if (edge_open(bc%south, bc%has_south)) then
         call band_copy_y(nx + 1, ny, 1, 1, js - 1, js, u)
         call band_copy_y(nx, ny + 1, 1, 1, js - 1, js, v)
      end if
      if (edge_open(bc%north, bc%has_north)) then
         call band_copy_y(nx + 1, ny, 1, je + 1, ny, je, u)
         call band_copy_y(nx, ny + 1, 1, je + 2, ny + 1, je + 1, v)
      end if
   end subroutine ice_obc_ghost_faces

   subroutine ice_obc_edge_copy(grid, bc, fE, fN)
      !! A pair held at the ice faces `E(i,j)`, `N(i,j)` (face concentration, ice-ocean stress): the open edges
      !! take the value of the next face inside, on the owned rows. The west and south edges are `E(is-1)` and
      !! `N(js-1)`, outside the window of the solver.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: fE(grid%nx_total, grid%ny_total), fN(grid%nx_total, grid%ny_total)
      integer :: nx, ny, is, ie, js, je

      nx = grid%nx_total
      ny = grid%ny_total
      is = grid%nghost + 1
      ie = grid%nghost + grid%nx_phys
      js = grid%nghost + 1
      je = grid%nghost + grid%ny_phys
      if (edge_open(bc%west, bc%has_west)) call column_copy(nx, ny, js, je, is - 1, is, fE)
      if (edge_open(bc%east, bc%has_east)) call column_copy(nx, ny, js, je, ie, ie - 1, fE)
      if (edge_open(bc%south, bc%has_south)) call row_copy(nx, ny, is, ie, js - 1, js, fN)
      if (edge_open(bc%north, bc%has_north)) call row_copy(nx, ny, is, ie, je, je - 1, fN)
   end subroutine ice_obc_edge_copy

   ! ------------------------------------------------------------------
   ! kernels (explicit-shape, flat; every array device-present)
   ! ------------------------------------------------------------------

   pure subroutine band_copy_x(nx, ny, nz, i0, i1, i_src, fld)
      !! `fld(i0:i1, :, :) = fld(i_src, :, :)`.
      integer, intent(in) :: nx, ny, nz, i0, i1, i_src
      real(wp), intent(inout) :: fld(nx, ny, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=i0:i1)
         fld(i, j, k) = fld(i_src, j, k)
      end do
   end subroutine band_copy_x

   pure subroutine band_copy_y(nx, ny, nz, j0, j1, j_src, fld)
      !! `fld(:, j0:j1, :) = fld(:, j_src, :)`.
      integer, intent(in) :: nx, ny, nz, j0, j1, j_src
      real(wp), intent(inout) :: fld(nx, ny, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=j0:j1, i=1:nx)
         fld(i, j, k) = fld(i, j_src, k)
      end do
   end subroutine band_copy_y

   pure subroutine band_column(nx, ny, nz, i0, i1, j0, j1, e, col, hm, fld)
      !! The prescribed column `col(:, e)` on the wet cells of a ghost band.
      integer, intent(in) :: nx, ny, nz, i0, i1, j0, j1, e
      real(wp), intent(in) :: col(nz, 4), hm(nx, ny)
      real(wp), intent(inout) :: fld(nx, ny, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=j0:j1, i=i0:i1)
         if (hm(i, j) > 0.5_wp) fld(i, j, k) = col(k, e)
      end do
   end subroutine band_column

   pure function line_index(l, n, wrap) result(m)
      !! Cell of a global line of `n` for the along-edge index `l`: wrapped on a periodic axis, else the nearest one.
      !$omp declare target
      integer, value :: l, n
      logical, value :: wrap
      integer :: m

      if (wrap) then
         m = modulo(l - 1, n) + 1
      else
         m = max(1, min(n, l))
      end if
   end function line_index

   pure subroutine band_line_x(nx, ny, nz, i0, i1, j0, j1, n, j_off, wrap, line, hm, fld)
      !! The columns of a west or east line on the wet cells of its ghost band; row `j` is cell `j + j_off`.
      integer, intent(in) :: nx, ny, nz, i0, i1, j0, j1, n, j_off
      logical, intent(in) :: wrap
      real(wp), intent(in) :: line(n, nz), hm(nx, ny)
      real(wp), intent(inout) :: fld(nx, ny, nz)
      integer :: i, j, k, l

      do concurrent(k=1:nz, j=j0:j1, i=i0:i1) local(l)
         l = line_index(j + j_off, n, wrap)
         if (hm(i, j) > 0.5_wp) fld(i, j, k) = line(l, k)
      end do
   end subroutine band_line_x

   pure subroutine band_line_y(nx, ny, nz, i0, i1, j0, j1, n, i_off, wrap, line, hm, fld)
      !! `band_line_x` for a south or north line; column `i` is cell `i + i_off`.
      integer, intent(in) :: nx, ny, nz, i0, i1, j0, j1, n, i_off
      logical, intent(in) :: wrap
      real(wp), intent(in) :: line(n, nz), hm(nx, ny)
      real(wp), intent(inout) :: fld(nx, ny, nz)
      integer :: i, j, k, l

      do concurrent(k=1:nz, j=j0:j1, i=i0:i1) local(l)
         l = line_index(i + i_off, n, wrap)
         if (hm(i, j) > 0.5_wp) fld(i, j, k) = line(l, k)
      end do
   end subroutine band_line_y

   pure function line_value_ok(a, v, s, t) result(ok)
      !! The four values of a cell are an ice state: a fill value, a percentage or kelvins are not.
      !! `line_has_ice` holds a written-out copy of this test: change both together.
      !$omp declare target
      real(wp), value :: a, v, s, t
      logical :: ok

      ok = ieee_is_finite(a) .and. ieee_is_finite(v) .and. ieee_is_finite(s) .and. ieee_is_finite(t)
      if (.not. ok) return
      ok = a >= -LINE_TOL .and. a <= 1.0_wp + LINE_TOL .and. v >= -LINE_TOL .and. s >= -LINE_TOL &
           .and. t > LINE_T_MIN .and. t < LINE_T_MAX
      if (ok .and. a >= LINE_A_MIN) ok = v < LINE_H_MAX*a
   end function line_value_ok

   pure subroutine count_bad(along_y, n, nx, ny, i0, i1, j0, j1, i_off, j_off, hm, a, v, s, t, nbad)
      !! Wet cells of `(i0:i1, j0:j1)`, a line of ghosts beyond an edge, whose values fail `line_value_ok`; the
      !! offsets turn a local index into the cell of the line.
      logical, intent(in) :: along_y
      integer, intent(in) :: n, nx, ny, i0, i1, j0, j1, i_off, j_off
      real(wp), intent(in) :: hm(nx, ny), a(n), v(n), s(n), t(n)
      integer(int64), intent(out) :: nbad
      integer :: i, j, l

      nbad = 0_int64
      do concurrent(j=j0:j1, i=i0:i1) local(l) reduce(+:nbad)
         l = merge(j + j_off, i + i_off, along_y)
         if (hm(i, j) > 0.5_wp) then
            if (.not. line_value_ok(a(l), v(l), s(l), t(l))) nbad = nbad + 1_int64
         end if
      end do
   end subroutine count_bad

   pure subroutine line_columns(n, ncat, nilyr, nslyr, c, l_brine, tf, hin_max, sprof, a, v, s, t, &
                                aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, aice0)
      !! One slab per cell in the category that holds its thickness `v/a`, with the profiles of
      !! `ice_seed_uniform_impl`: temperature linear from the surface to `tf`, salinity `sprof`. A cell below the
      !! concentration `LINE_A_MIN`, without volume, or with a value that is no ice state is open water.
      integer, intent(in) :: n, ncat, nilyr, nslyr
      type(ice_constants_t), intent(in) :: c
      logical, intent(in) :: l_brine
      real(wp), intent(in) :: tf
      real(wp), intent(in) :: hin_max(0:ncat), sprof(nilyr), a(n), v(n), s(n), t(n)
      real(wp), intent(inout) :: aicen(n, ncat), vicen(n, ncat), vsnon(n, ncat), Tsfcn(n, ncat)
      real(wp), intent(inout) :: qicen(n, ncat, nilyr), sicen(n, ncat, nilyr), qsnon(n, ncat, nslyr), aice0(n)
      integer :: i, m, k
      real(wp) :: ai, ts, tk, tmlt
      logical :: here

      do concurrent(i=1:n)
         aice0(i) = 1.0_wp
         if (line_has_ice(a(i), v(i), s(i), t(i))) aice0(i) = 1.0_wp - min(a(i), 1.0_wp)
      end do
      do concurrent(m=1:ncat, i=1:n) local(ai, ts, tk, tmlt, here, k)
         here = line_has_ice(a(i), v(i), s(i), t(i))
         ai = min(a(i), 1.0_wp)
         if (here) here = (m == ncat .or. v(i) < hin_max(m)*ai) .and. (m == 1 .or. v(i) >= hin_max(m - 1)*ai)
         if (here) then
            ts = min(t(i), c%Timelt)
            aicen(i, m) = ai
            vicen(i, m) = v(i)
            vsnon(i, m) = max(s(i), 0.0_wp)
         else
            ts = min(tf, c%Timelt)
            aicen(i, m) = 0.0_wp
            vicen(i, m) = 0.0_wp
            vsnon(i, m) = 0.0_wp
         end if
         Tsfcn(i, m) = ts
         do k = 1, nilyr
            tk = ts
            if (here) tk = ts + (tf - ts)*((real(k, wp) - 0.5_wp)/real(nilyr, wp))
            tmlt = 0.0_wp
            if (l_brine) tmlt = -c%depressT*sprof(k)
            sicen(i, m, k) = sprof(k)
            qicen(i, m, k) = ice_q_from_T(min(tk, tmlt), sprof(k), c, l_brine)
         end do
         do k = 1, nslyr
            qsnon(i, m, k) = ice_qsno_init_from_T(ts, c)
         end do
      end do
   end subroutine line_columns

   pure function line_has_ice(a, v, s, t) result(yes)
      !! There is ice in a cell of a line (see `line_columns`): `line_value_ok` and a concentration of at least
      !! `LINE_A_MIN` with volume. The test of `line_value_ok` is written out here, not called: nvfortran (26.11 in
      !! CI, 26.9 here) at -O2 and up on CPU drops the copy-in of the `value` dummies of an inlined helper that calls
      !! another function when the actual is a derived-type component (`line%a`), and every cell read as open water.
      !$omp declare target
      real(wp), value :: a, v, s, t
      logical :: yes

      yes = ieee_is_finite(a) .and. ieee_is_finite(v) .and. ieee_is_finite(s) .and. ieee_is_finite(t)
      if (yes) yes = a >= -LINE_TOL .and. a <= 1.0_wp + LINE_TOL .and. v >= -LINE_TOL .and. s >= -LINE_TOL &
                     .and. t > LINE_T_MIN .and. t < LINE_T_MAX
      if (yes .and. a >= LINE_A_MIN) yes = v < LINE_H_MAX*a
      if (yes) yes = a >= LINE_A_MIN .and. v > 0.0_wp
   end function line_has_ice

   pure subroutine edge_face_x(nx, ny, js, je, ifc, iin, epm, u)
      !! `u` at the edge face `ifc` from the next face inside, `iin`; 0 on a closed face (`E(i)` is face `i+1`).
      integer, intent(in) :: nx, ny, js, je, ifc, iin
      real(wp), intent(in) :: epm(nx, ny)
      real(wp), intent(inout) :: u(nx + 1, ny)
      integer :: j

      do concurrent(j=js:je)
         u(ifc, j) = u(iin, j)*epm(ifc - 1, j)
      end do
   end subroutine edge_face_x

   pure subroutine edge_face_y(nx, ny, is, ie, jfc, jin, npm, v)
      !! `edge_face_x` for `v` at the row `jfc`.
      integer, intent(in) :: nx, ny, is, ie, jfc, jin
      real(wp), intent(in) :: npm(nx, ny)
      real(wp), intent(inout) :: v(nx, ny + 1)
      integer :: i

      do concurrent(i=is:ie)
         v(i, jfc) = v(i, jin)*npm(i, jfc - 1)
      end do
   end subroutine edge_face_y

   pure function free_drift(u_ocn, tau, tau_t, drag) result(u)
      !! Free drift along one axis; `tau_t` is the wind stress across it.
      !$omp declare target
      real(wp), value :: u_ocn, tau, tau_t, drag
      real(wp) :: u, mag

      mag = sqrt(tau*tau + tau_t*tau_t)
      u = u_ocn
      if (mag > 0.0_wp .and. drag > 0.0_wp) u = u_ocn + tau/sqrt(mag*drag)
   end function free_drift

   pure subroutine inflow_x(nx, ny, js, je, ifc, iin, drag, epm, imask, tau_a_x, tau_a_y, uocnE, u)
      !! Free drift at the edge face `ifc` where the next face inside, `iin`, is open, without ice and not stopped.
      integer, intent(in) :: nx, ny, js, je, ifc, iin
      real(wp), intent(in) :: drag
      real(wp), intent(in) :: epm(nx, ny), tau_a_x(nx + 1, ny), tau_a_y(nx, ny + 1), uocnE(nx, ny)
      integer(int8), intent(in) :: imask(nx, ny)
      real(wp), intent(inout) :: u(nx + 1, ny)
      integer :: j
      real(wp) :: tau_t

      do concurrent(j=js:je) local(tau_t)
         if (epm(ifc - 1, j) > 0.5_wp .and. epm(iin - 1, j) > 0.5_wp .and. &
             iand(imask(iin - 1, j), ior(EVP_BIT_E, EVP_BIT_FE)) == 0_int8) then
            tau_t = 0.25_wp*((tau_a_y(iin - 1, j) + tau_a_y(iin, j)) + (tau_a_y(iin - 1, j + 1) + tau_a_y(iin, j + 1)))
            u(ifc, j) = free_drift(uocnE(iin - 1, j), tau_a_x(iin, j), tau_t, drag)
         end if
      end do
   end subroutine inflow_x

   pure subroutine inflow_y(nx, ny, is, ie, jfc, jin, drag, npm, imask, tau_a_x, tau_a_y, vocnN, v)
      !! `inflow_x` for `v` at the row `jfc`.
      integer, intent(in) :: nx, ny, is, ie, jfc, jin
      real(wp), intent(in) :: drag
      real(wp), intent(in) :: npm(nx, ny), tau_a_x(nx + 1, ny), tau_a_y(nx, ny + 1), vocnN(nx, ny)
      integer(int8), intent(in) :: imask(nx, ny)
      real(wp), intent(inout) :: v(nx, ny + 1)
      integer :: i
      real(wp) :: tau_t

      do concurrent(i=is:ie) local(tau_t)
         if (npm(i, jfc - 1) > 0.5_wp .and. npm(i, jin - 1) > 0.5_wp .and. &
             iand(imask(i, jin - 1), ior(EVP_BIT_N, EVP_BIT_FN)) == 0_int8) then
            tau_t = 0.25_wp*((tau_a_x(i, jin - 1) + tau_a_x(i + 1, jin - 1)) + (tau_a_x(i, jin) + tau_a_x(i + 1, jin)))
            v(i, jfc) = free_drift(vocnN(i, jin - 1), tau_a_y(i, jin), tau_t, drag)
         end if
      end do
   end subroutine inflow_y

   pure subroutine column_copy(nx, ny, js, je, i_dst, i_src, f)
      !! `f(i_dst, js:je) = f(i_src, js:je)`.
      integer, intent(in) :: nx, ny, js, je, i_dst, i_src
      real(wp), intent(inout) :: f(nx, ny)
      integer :: j

      do concurrent(j=js:je)
         f(i_dst, j) = f(i_src, j)
      end do
   end subroutine column_copy

   pure subroutine row_copy(nx, ny, is, ie, j_dst, j_src, f)
      !! `f(is:ie, j_dst) = f(is:ie, j_src)`.
      integer, intent(in) :: nx, ny, is, ie, j_dst, j_src
      real(wp), intent(inout) :: f(nx, ny)
      integer :: i

      do concurrent(i=is:ie)
         f(i, j_dst) = f(i, j_src)
      end do
   end subroutine row_copy

end module rdb_ice_obc
