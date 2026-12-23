!! Moving sea ice at the open edges of the ocean (roundabout-original).
module rdb_ice_obc
   !! `[ocean.ice_obc]`: what the CICE-port ice does at a physical edge where the ocean is open. The mode of
   !! an edge is `ice_mode` of its `ocean_bc_face_tag_t` (`ICE_EDGE_*`); it acts on the rank that owns the
   !! edge (`has_*`). An edge without a mode is land for the ice, and nothing here runs for it.
   !!
   !! **State.** The ghost cells beyond an open edge hold ice: a copy of the edge cell
   !! (`ICE_EDGE_ZERO_GRADIENT`) or one constant column (`ICE_EDGE_PRESCRIBED`, on the wet
   !! ghosts). The transport reads them as its upwind values when the ice drifts in, and the rheology reads
   !! their strength.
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
   use, intrinsic :: iso_fortran_env, only: int8, int64
   use rdb_constants, only: wp
   use rdb_config, only: config_t, ocean_ice_obc_edge_config_t
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, ocean_bc_face_tag_t, ICE_EDGE_CLOSED, &
                                       ICE_EDGE_ZERO_GRADIENT, ICE_EDGE_PRESCRIBED
   use rdb_ice_cgrid_metrics, only: ice_halo_faces
   use rdb_ice_cice_state, only: ice_cice_state_t
   use rdb_ice_seed, only: ice_seed_uniform_impl
   use rdb_ice_evp_c_prep, only: EVP_BIT_E, EVP_BIT_N, EVP_BIT_FE, EVP_BIT_FN
   implicit none
   private

   public :: ice_obc_t
   public :: ice_edge_mode_from_name, ice_obc_any
   public :: ice_obc_fill_state, ice_obc_fill_centre
   public :: ice_obc_halo_faces, ice_obc_edge_faces, ice_obc_inflow_faces, ice_obc_ghost_faces, ice_obc_edge_copy

   integer, parameter :: EDGE_W = 1, EDGE_E = 2, EDGE_S = 3, EDGE_N = 4
      !! Second index of the prescribed columns.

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
      case ("prescribed")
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

   subroutine obc_init(this, cfg, cice, ierr)
      !! Build the prescribed columns (host, once): one slab in the category that holds it, as
      !! `ice_cice_ic_apply` seeds the initial ice. `ierr /= 0`: the seeder refused a column (`ICE_SEED_*`).
      !! A no-op unless an edge is prescribed.
      class(ice_obc_t), intent(inout) :: this
      type(config_t), intent(in) :: cfg
      type(ice_cice_state_t), intent(in) :: cice
      integer, intent(out) :: ierr
      real(wp) :: S_ref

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
      this%is_init = .true.
   end subroutine obc_init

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
      if (ice_edge_mode_from_name(e%mode) /= ICE_EDGE_PRESCRIBED) return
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
      if (.not. this%is_init .or. this%mapped) return
      !$acc enter data copyin(this%aicen, this%vicen, this%vsnon, this%Tsfcn)
      !$acc enter data copyin(this%qicen, this%sicen, this%qsnon, this%aice0)
      this%mapped = .true.
   end subroutine obc_enter_data_impl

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
      if (.not. this%is_init .or. .not. this%mapped) return
      !$acc exit data delete(this%qicen, this%sicen, this%qsnon, this%aice0)
      !$acc exit data delete(this%aicen, this%vicen, this%vsnon, this%Tsfcn)
      this%mapped = .false.
   end subroutine obc_exit_data_impl

   subroutine obc_destroy(this)
      !! Reverse of `init` (unmaps first).
      class(ice_obc_t), intent(inout) :: this

      if (this%mapped) call this%exit_data()
      if (allocated(this%aicen)) deallocate (this%aicen, this%vicen, this%vsnon, this%Tsfcn)
      if (allocated(this%qicen)) deallocate (this%qicen, this%sicen)
      if (allocated(this%qsnon)) deallocate (this%qsnon)
      if (allocated(this%aice0)) deallocate (this%aice0)
      this%is_init = .false.
   end subroutine obc_destroy

   pure function obc_bytes(this) result(nbytes)
      !! Counted allocatable footprint.
      class(ice_obc_t), intent(in) :: this
      integer(int64) :: nbytes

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
               + 0_int64
   end function obc_bytes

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
      call fill_field(obc%aicen, nc, c%aicen)
      call fill_field(obc%vicen, nc, c%vicen)
      call fill_field(obc%vsnon, nc, c%vsnon)
      call fill_field(obc%Tsfcn, nc, c%Tsfcn)
      call fill_field(obc%qicen, nc*c%nilyr, c%qicen)
      call fill_field(obc%sicen, nc*c%nilyr, c%sicen)
      call fill_field(obc%qsnon, nc*c%nslyr, c%qsnon)
      call fill_field(obc%aice0, 1, c%aice0)

   contains

      subroutine fill_field(col, nz, fld)
         !! One field: every open edge copies its edge cell, then a prescribed one lays its column over that.
         !! West and east before south and north, whose bands take the corners.
         real(wp), allocatable, intent(in) :: col(:, :)
         integer, intent(in) :: nz
         real(wp), intent(inout) :: fld(c%nx, c%ny, nz)
         integer :: is, ie, js, je

         is = grid%nghost + 1
         ie = grid%nghost + grid%nx_phys
         js = grid%nghost + 1
         je = grid%nghost + grid%ny_phys
         if (edge_open(bc%west, bc%has_west)) then
            call band_copy_x(c%nx, c%ny, nz, 1, is - 1, is, fld)
            if (bc%west%ice_mode == ICE_EDGE_PRESCRIBED) then
               call band_column(c%nx, c%ny, nz, 1, is - 1, 1, c%ny, EDGE_W, col, hm, fld)
            end if
         end if
         if (edge_open(bc%east, bc%has_east)) then
            call band_copy_x(c%nx, c%ny, nz, ie + 1, c%nx, ie, fld)
            if (bc%east%ice_mode == ICE_EDGE_PRESCRIBED) then
               call band_column(c%nx, c%ny, nz, ie + 1, c%nx, 1, c%ny, EDGE_E, col, hm, fld)
            end if
         end if
         if (edge_open(bc%south, bc%has_south)) then
            call band_copy_y(c%nx, c%ny, nz, 1, js - 1, js, fld)
            if (bc%south%ice_mode == ICE_EDGE_PRESCRIBED) then
               call band_column(c%nx, c%ny, nz, 1, c%nx, 1, js - 1, EDGE_S, col, hm, fld)
            end if
         end if
         if (edge_open(bc%north, bc%has_north)) then
            call band_copy_y(c%nx, c%ny, nz, je + 1, c%ny, je, fld)
            if (bc%north%ice_mode == ICE_EDGE_PRESCRIBED) then
               call band_column(c%nx, c%ny, nz, 1, c%nx, je + 1, c%ny, EDGE_N, col, hm, fld)
            end if
         end if
      end subroutine fill_field

   end subroutine ice_obc_fill_state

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
      !$acc routine seq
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
