!! The larger model's ocean along the open edges (`[ocean.obc_data]`; roundabout-original).
module rdb_ocean_obc
   !! One-way nesting: temperature, salinity, normal velocity and sea level of a larger model along the `open` and
   !! `tidal` edges. `rdb_ocean_obc_input` reads them; this module holds the lines and turns them into the `data_*`
   !! arrays of `ocean_bc_state_t` once per step, on the layers the model has then.
   !!
   !! **Lines.** An edge file holds the whole GLOBAL edge on the depth levels of the source. Every rank that owns a
   !! part of the edge reads all of it, so ghost rows find their values without an exchange.
   !!
   !! **Vertical.** Each layer of the edge cell gets the mean, over its depth range, of the profile that is linear
   !! between the source levels and constant beyond the first and the last. Depths count from the resting sea level.
   !!
   !! **What the edge does with it.**
   !!   * Sea level and depth-mean velocity enter the Flather condition of the barotropic substep as the exterior
   !!     state (Flather 1976), added to the tidal constituents of a `tidal` edge.
   !!   * The velocity of the layers relaxes to `barotropic velocity + data anomaly` (`rdb_ocean_obc_baroclinic`).
   !!   * Temperature and salinity are the ghost values of the layers that flow in; what flows out keeps its own.
   !!
   !! Nothing here is restart state: the lines are rebuilt from the file at the top of every step.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   implicit none
   private

   public :: ocean_obc_t, ocean_obc_line_t
   public :: ocean_obc_line_alloc, ocean_obc_build, ocean_obc_profile_impl

   integer, parameter, public :: OBC_EDGE_WEST = 1, OBC_EDGE_EAST = 2, OBC_EDGE_SOUTH = 3, OBC_EDGE_NORTH = 4
      !! Index of an edge in `ocean_obc_t%line`.

   real(wp), parameter :: H_POINT = 1.0e-3_wp
      !! A thinner layer takes the mean over this depth range around its centre [m].
   ! Ranges outside which a value is a fill value or has other units.
   real(wp), parameter :: T_RANGE(2) = [-10.0_wp, 60.0_wp]   !! [degC]
   real(wp), parameter :: S_RANGE(2) = [0.0_wp, 60.0_wp]     !! [g/kg]
   real(wp), parameter :: U_RANGE(2) = [-10.0_wp, 10.0_wp]   !! [m/s]
   real(wp), parameter :: ETA_RANGE(2) = [-30.0_wp, 30.0_wp]  !! [m]

   type :: ocean_obc_line_t
      !! The values of one edge at the time of the step, on the levels of the source.
      integer :: n = 0
         !! Cells of the global edge; 0 on a rank away from it and without a file.
      integer :: nz = 1
         !! Levels of the source.
      integer :: id_t = 0, id_s = 0, id_u = 0, id_eta = 0
         !! Fields in the shared reader; 0: not in the file.
      real(wp), allocatable :: z(:)
         !! `(nz)`: depth of the levels [m], positive down, increasing.
      real(wp), allocatable :: t(:, :), s(:, :), u(:, :)
         !! `(n, nz)`: temperature [degC], salinity [g/kg], velocity across the edge [m/s] (along +x or +y).
      real(wp), allocatable :: eta(:, :)
         !! `(n, 1)`: sea level [m].
   contains
      procedure, non_overridable :: bytes => ocean_obc_line_bytes
   end type ocean_obc_line_t

   type :: ocean_obc_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.
      logical :: mapped = .false.
         !! The lines are on the device.
      logical :: any_file = .false.
         !! Some edge of the DOMAIN reads a file (the same on every rank).
      real(wp) :: ssh_offset = 0.0_wp
         !! Added to the sea level of the files [m].
      type(ocean_obc_line_t) :: line(4)
         !! `OBC_EDGE_*`.
   contains
      procedure, non_overridable :: init => ocean_obc_init
      procedure, non_overridable :: enter_data => ocean_obc_enter_data
      procedure, non_overridable :: exit_data => ocean_obc_exit_data
      procedure, non_overridable :: destroy => ocean_obc_destroy
      procedure, non_overridable :: bytes => ocean_obc_bytes
   end type ocean_obc_t

contains

   subroutine ocean_obc_init(this)
      class(ocean_obc_t), intent(inout) :: this
      this%is_init = .true.
   end subroutine ocean_obc_init

   subroutine ocean_obc_line_alloc(line, n, nz)
      !! Room for `n` cells on `nz` levels (host, before `enter_data`).
      type(ocean_obc_line_t), intent(inout) :: line
      integer, intent(in) :: n, nz

      line%n = n
      line%nz = nz
      allocate (line%z(nz), line%t(n, nz), line%s(n, nz), line%u(n, nz), line%eta(n, 1), source=0.0_wp)
   end subroutine ocean_obc_line_alloc

   subroutine ocean_obc_enter_data(this)
      !! Map the component arrays (poly TBP delegating to a `type(...)` impl).
      class(ocean_obc_t), intent(inout) :: this
      select type (this)
      type is (ocean_obc_t)
         call obc_enter_data_impl(this)
      class default
         error stop "ocean_obc_enter_data: unmapped dynamic type"
      end select
   end subroutine ocean_obc_enter_data

   subroutine obc_enter_data_impl(this)
      !! Non-polymorphic body of `ocean_obc_enter_data`.
      type(ocean_obc_t), intent(inout) :: this
      integer :: k
      if (.not. this%any_file .or. this%mapped) return
      do k = 1, 4
         call line_enter_data(this%line(k))
      end do
      this%mapped = .true.
   end subroutine obc_enter_data_impl

   subroutine line_enter_data(line)
      !! Map one line.
      type(ocean_obc_line_t), intent(inout) :: line
      if (line%n == 0) return
      !$omp target enter data map(to: line%z, line%t, line%s, line%u, line%eta)
   end subroutine line_enter_data

   subroutine line_exit_data(line)
      !! Unmap one line.
      type(ocean_obc_line_t), intent(inout) :: line
      if (line%n == 0) return
      !$omp target exit data map(delete: line%z, line%t, line%s, line%u, line%eta)
   end subroutine line_exit_data

   subroutine ocean_obc_exit_data(this)
      !! Unmap the component arrays (poly TBP delegating to a `type(...)` impl).
      class(ocean_obc_t), intent(inout) :: this
      select type (this)
      type is (ocean_obc_t)
         call obc_exit_data_impl(this)
      class default
         error stop "ocean_obc_exit_data: unmapped dynamic type"
      end select
   end subroutine ocean_obc_exit_data

   subroutine obc_exit_data_impl(this)
      !! Non-polymorphic body of `ocean_obc_exit_data`.
      type(ocean_obc_t), intent(inout) :: this
      integer :: k
      if (.not. this%mapped) return
      do k = 1, 4
         call line_exit_data(this%line(k))
      end do
      this%mapped = .false.
   end subroutine obc_exit_data_impl

   subroutine ocean_obc_destroy(this)
      !! Reverse of `init` (unmaps first).
      class(ocean_obc_t), intent(inout) :: this
      integer :: k

      if (this%mapped) call this%exit_data()
      do k = 1, 4
         call line_reset(this%line(k))
      end do
      this%any_file = .false.
      this%ssh_offset = 0.0_wp
      this%is_init = .false.
   end subroutine ocean_obc_destroy

   subroutine line_reset(line)
      !! Back to the default initialisation, with nothing allocated.
      type(ocean_obc_line_t), intent(out) :: line

      line%n = 0
   end subroutine line_reset

   pure function ocean_obc_line_bytes(this) result(nbytes)
      !! Counted allocatable footprint of one line.
      class(ocean_obc_line_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%z) + arr_bytes(this%t) + arr_bytes(this%s) + arr_bytes(this%u) + arr_bytes(this%eta)
   end function ocean_obc_line_bytes

   pure function ocean_obc_bytes(this) result(nbytes)
      !! Counted allocatable footprint (0 without a file).
      class(ocean_obc_t), intent(in) :: this
      integer(int64) :: nbytes
      integer :: k
      nbytes = 0_int64
      do k = 1, 4
         nbytes = nbytes + this%line(k)%bytes()
      end do
   end function ocean_obc_bytes

   ! ------------------------------------------------------------------
   ! lines -> `ocean_bc_state_t%data_*` (host shims over the flat kernels)
   ! ------------------------------------------------------------------

   subroutine ocean_obc_build(obc, grid, bc, nz, h, H_ref, wet, idx_T, idx_S, idx_pS, nbad)
      !! The boundary data of this step from the lines, on the layers `h`. `nbad` counts the values on owned wet cells
      !! that are outside the ranges above or not finite (this rank only).
      type(ocean_obc_t), intent(in) :: obc
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(inout) :: bc
      integer, intent(in) :: nz
      real(wp), intent(in) :: h(grid%nx_total, grid%ny_total, nz)
      real(wp), intent(in) :: H_ref(grid%nx_total, grid%ny_total)
         !! Depth of the bed below the resting sea level [m].
      real(wp), intent(in) :: wet(grid%nx_total, grid%ny_total)
      integer, intent(in) :: idx_T, idx_S, idx_pS
         !! Tracer slots (0: none); the pseudo-salt takes the salinity.
      integer(int64), intent(out) :: nbad
      integer :: is, ie, js, je

      nbad = 0_int64
      is = grid%nghost + 1
      ie = grid%nghost + grid%nx_phys
      js = grid%nghost + 1
      je = grid%nghost + grid%ny_phys
      if (obc%line(OBC_EDGE_WEST)%n > 0) then
         call build_edge(obc%line(OBC_EDGE_WEST), .true., is, grid%ny_total, js, je, grid%j_offset_global, &
                         bc%periodic_y, bc%data_tracer_west, bc%data_u_west, bc%data_ub_west, bc%data_eta_west)
      end if
      if (obc%line(OBC_EDGE_EAST)%n > 0) then
         call build_edge(obc%line(OBC_EDGE_EAST), .true., ie, grid%ny_total, js, je, grid%j_offset_global, &
                         bc%periodic_y, bc%data_tracer_east, bc%data_u_east, bc%data_ub_east, bc%data_eta_east)
      end if
      if (obc%line(OBC_EDGE_SOUTH)%n > 0) then
         call build_edge(obc%line(OBC_EDGE_SOUTH), .false., js, grid%nx_total, is, ie, grid%i_offset_global, &
                         bc%periodic_x, bc%data_tracer_south, bc%data_v_south, bc%data_vb_south, bc%data_eta_south)
      end if
      if (obc%line(OBC_EDGE_NORTH)%n > 0) then
         call build_edge(obc%line(OBC_EDGE_NORTH), .false., je, grid%nx_total, is, ie, grid%i_offset_global, &
                         bc%periodic_x, bc%data_tracer_north, bc%data_v_north, bc%data_vb_north, bc%data_eta_north)
      end if

   contains

      subroutine build_edge(line, along_y, m_int, nl, l0, l1, off, wrap, tr, u, ub, eta)
         !! One edge: `m_int` is its row or column of cells, `nl` the local extent along it with ghosts, `l0:l1` the
         !! owned part, `off` the global offset.
         type(ocean_obc_line_t), intent(in) :: line
         logical, intent(in) :: along_y, wrap
         integer, intent(in) :: m_int, nl, l0, l1, off
         real(wp), allocatable, intent(inout) :: tr(:, :, :), u(:, :), ub(:), eta(:)
         integer :: nx, ny, l_off

         nx = grid%nx_total
         ny = grid%ny_total
         l_off = off - grid%nghost
         if (line%id_t > 0) then
            call count_outside_impl(along_y, line%n, line%nz, nx, ny, m_int, l0, l1, l_off, T_RANGE(1), T_RANGE(2), &
                                    wet, line%t, nbad)
            call ocean_obc_profile_impl(along_y, line%n, line%nz, nl, l_off, wrap, m_int, nx, ny, nz, bc%n_tracers, &
                                        idx_T, line%z, h, H_ref, wet, line%t, tr)
         end if
         if (line%id_s > 0) then
            call count_outside_impl(along_y, line%n, line%nz, nx, ny, m_int, l0, l1, l_off, S_RANGE(1), S_RANGE(2), &
                                    wet, line%s, nbad)
            call ocean_obc_profile_impl(along_y, line%n, line%nz, nl, l_off, wrap, m_int, nx, ny, nz, bc%n_tracers, &
                                        idx_S, line%z, h, H_ref, wet, line%s, tr)
            if (idx_pS > 0) then
               call ocean_obc_profile_impl(along_y, line%n, line%nz, nl, l_off, wrap, m_int, nx, ny, nz, &
                                           bc%n_tracers, idx_pS, line%z, h, H_ref, wet, line%s, tr)
            end if
         end if
         if (line%id_u > 0) then
            call count_outside_impl(along_y, line%n, line%nz, nx, ny, m_int, l0, l1, l_off, U_RANGE(1), U_RANGE(2), &
                                    wet, line%u, nbad)
            call ocean_obc_profile_impl(along_y, line%n, line%nz, nl, l_off, wrap, m_int, nx, ny, nz, 1, 1, line%z, &
                                        h, H_ref, wet, line%u, u)
            call split_mean_impl(along_y, nl, m_int, nx, ny, nz, h, u, ub)
         end if
         if (line%id_eta > 0) then
            call count_outside_impl(along_y, line%n, 1, nx, ny, m_int, l0, l1, l_off, ETA_RANGE(1), ETA_RANGE(2), &
                                    wet, line%eta, nbad)
            call sea_level_impl(along_y, line%n, nl, l_off, wrap, m_int, nx, ny, obc%ssh_offset, wet, line%eta, eta)
         end if
      end subroutine build_edge

   end subroutine ocean_obc_build

   pure subroutine count_outside_impl(along_y, n, nzs, nx, ny, m_int, l0, l1, l_off, lo, hi, wet, f, nbad)
      !! Add to `nbad` the values of `f` on the wet owned cells of an edge that are not finite or outside `[lo, hi]`.
      logical, intent(in) :: along_y
      integer, intent(in) :: n, nzs, nx, ny, m_int, l0, l1, l_off
      real(wp), intent(in) :: lo, hi
      real(wp), intent(in) :: wet(nx, ny), f(n, nzs)
      integer(int64), intent(inout) :: nbad
      integer :: l, k, i, j

      do concurrent(k=1:nzs, l=l0:l1) local(i, j) reduce(+:nbad)
         i = merge(m_int, l, along_y)
         j = merge(l, m_int, along_y)
         if (wet(i, j) > 0.5_wp) then
            if (.not. (ieee_is_finite(f(l + l_off, k)) .and. f(l + l_off, k) >= lo .and. f(l + l_off, k) <= hi)) then
               nbad = nbad + 1_int64
            end if
         end if
      end do
   end subroutine count_outside_impl

   pure subroutine ocean_obc_profile_impl(along_y, n, nzs, nl, l_off, wrap, m_int, nx, ny, nz, nslot, slot, z, h, H_ref, &
                                          wet, f, g)
      !! Slot `slot` of `g`: the mean of the profile `f` over each layer of the edge cells (`k = 1` is the bed); 0 on
      !! land. The profile is linear between the levels `z` and constant beyond them. Local cell `l` is cell
      !! `l + l_off` of the line; cells beyond its ends wrap around a periodic axis or repeat the last one.
      logical, intent(in) :: along_y
         !! A west or east edge.
      integer, intent(in) :: n, nzs, nl, l_off, m_int, nx, ny, nz, nslot, slot
      logical, intent(in) :: wrap
      real(wp), intent(in) :: z(nzs), h(nx, ny, nz), H_ref(nx, ny), wet(nx, ny), f(n, nzs)
      real(wp), intent(inout) :: g(nl, nz, nslot)
      integer :: l, k, m, i, j, s
      real(wp) :: bot, top, d1, d2, a, b, w, acc

      do concurrent(l=1:nl) local(k, m, i, j, s, bot, top, d1, d2, a, b, w, acc)
         i = merge(m_int, l, along_y)
         j = merge(l, m_int, along_y)
         m = merge(modulo(l + l_off - 1, n) + 1, max(1, min(n, l + l_off)), wrap)
         bot = H_ref(i, j)
         do k = 1, nz
            top = bot - h(i, j, k)
            d1 = min(top, 0.5_wp*(top + bot - H_POINT))
            d2 = max(bot, 0.5_wp*(top + bot + H_POINT))
            acc = max(0.0_wp, min(d2, z(1)) - d1)*f(m, 1) + max(0.0_wp, d2 - max(d1, z(nzs)))*f(m, nzs)
            do s = 1, nzs - 1
               a = max(d1, z(s))
               b = min(d2, z(s + 1))
               if (b > a) then
                  w = (0.5_wp*(a + b) - z(s))/(z(s + 1) - z(s))
                  acc = acc + (b - a)*((1.0_wp - w)*f(m, s) + w*f(m, s + 1))
               end if
            end do
            g(l, k, slot) = merge(acc/(d2 - d1), 0.0_wp, wet(i, j) > 0.5_wp)
            bot = top
         end do
      end do
   end subroutine ocean_obc_profile_impl

   pure subroutine split_mean_impl(along_y, nl, m_int, nx, ny, nz, h, u, ub)
      !! Split the velocity of the layers into its depth mean `ub` and the anomaly, left in `u`.
      logical, intent(in) :: along_y
      integer, intent(in) :: nl, m_int, nx, ny, nz
      real(wp), intent(in) :: h(nx, ny, nz)
      real(wp), intent(inout) :: u(nl, nz), ub(nl)
      integer :: l, k, i, j
      real(wp) :: htot, uh

      do concurrent(l=1:nl) local(k, i, j, htot, uh)
         i = merge(m_int, l, along_y)
         j = merge(l, m_int, along_y)
         htot = 0.0_wp
         uh = 0.0_wp
         do k = 1, nz
            htot = htot + h(i, j, k)
            uh = uh + h(i, j, k)*u(l, k)
         end do
         ub(l) = 0.0_wp
         if (htot > 0.0_wp) ub(l) = uh/htot
         do k = 1, nz
            u(l, k) = u(l, k) - ub(l)
         end do
      end do
   end subroutine split_mean_impl

   pure subroutine sea_level_impl(along_y, n, nl, l_off, wrap, m_int, nx, ny, offset, wet, f, eta)
      !! The sea level of the line plus `offset` on the wet edge cells; 0 on land, where the radiation divides by a
      !! vanishing depth.
      logical, intent(in) :: along_y, wrap
      integer, intent(in) :: n, nl, l_off, m_int, nx, ny
      real(wp), intent(in) :: offset
      real(wp), intent(in) :: wet(nx, ny), f(n, 1)
      real(wp), intent(inout) :: eta(nl)
      integer :: l, m, i, j

      do concurrent(l=1:nl) local(m, i, j)
         i = merge(m_int, l, along_y)
         j = merge(l, m_int, along_y)
         m = merge(modulo(l + l_off - 1, n) + 1, max(1, min(n, l + l_off)), wrap)
         eta(l) = 0.0_wp
         if (wet(i, j) > 0.5_wp) eta(l) = f(m, 1) + offset
      end do
   end subroutine sea_level_impl

end module rdb_ocean_obc
