module rdb_ice_cgrid_metrics
   !! C-grid sea-ice metrics: the name map from the ocean's `ocean_metrics_t` to the ice C-grid names
   !! (Lemieux et al. 2024; Bouillon et al. 2013 for EVP), the `ratiodxN`/`ratiodyE` lateral-boundary
   !! ratios, the `epm`/`npm`/`uvm` masks, and the one-exchange-per-subcycle halo wrapper `ice_halo_faces`.
   !! Roundabout-original; no physics. Needs the ocean's grid metrics, halo and fold (main library only).
   !!
   !! **Index map (pinned by `test_cice_cgrid_metrics`).** `E(i,j)` = east face of T(i,j) = ocean `Cu(i+1,j)`;
   !! `N(i,j)` = north face = `Cv(i,j+1)`; `U(i,j)` = NE corner = `Bu(i+1,j+1)`. So `uvelE(i,j) = u_ice(i+1,j)`
   !! and `vvelN(i,j) = v_ice(i,j+1)`; the face arrays are not copied or shifted. `dxE, dyE` from `dxCu, dyCu`;
   !! `dxN, dyN` from `dxCv, dyCv`; `dxU, dyU` from `dxBu, dyBu`; `tarea` from `areaT`; `earea, narea` from
   !! `areaCu, areaCv`; `HTE, HTN` from `dyCu, dxCv`; `uarea` from `areaBu` (weight only); `epm, npm, uvm`
   !! from `wet_u, wet_v, wet_q` times the pinned T mask.
   !!
   !! **Ice-shelf cavity.** A shelf is ocean to the ocean model and LAND to the sea ice: under
   !! `metrics%use_cavity` the T mask is also 0 where `cover_frac > 0.5`, so `epm, npm, uvm` close every face and
   !! corner that touches the shelf. `hm` is the CICE port's one ice mask: the column, ridging, transport, initial state,
   !! frazil, melt potential and ocean import all take it, not the ocean's `wet_T`/`wet_mask`.
   !!
   !! `ratiodxN(i,j) = -dxN(i+1,j)/dxN(i,j)` and `ratiodyE(i,j) = -dyE(i,j+1)/dyE(i,j)` (and reciprocals; one
   !! guarded division each, so a uniform grid gives -1) carry the no-slip lateral condition of the strain
   !! rates. Defined for `i <= nx_total-1` (`j <= ny_total-1`); the last row or column and zero denominators
   !! give 0 (Adcroft convention). With `nghost >= 2` every ring-1 stencil entry is valid.
   !!
   !! **Halo and fold.** `ice_halo_faces` refreshes `(u_ice, v_ice)` in the order duplicate -> exchange -> wrap
   !! -> fold. The tripolar fold is a true vector (negate; `v` projected antisymmetric). The corner stress is
   !! wrapped by `evp_wrap_corner_impl` of `rdb_ice_evp`.
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, ICE_EDGE_CLOSED
   use rdb_ocean_fold_apply, only: ocean_fold_face_pair_begin, &
                                   ocean_fold_face_pair_finish
   use rdb_ocean_halo, only: ocean_halo_face_pair_2d, &
                             ocean_halo_is_decomposed_x, ocean_halo_is_decomposed_y
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_periodic, only: ocean_periodic_wrap_centre_2d, &
                                 ocean_periodic_wrap_face_x_2d, &
                                 ocean_periodic_wrap_face_y_2d, &
                                 ocean_periodic_wrap_x_face_pair_2d
   use rdb_profiler, only: profiler_start, profiler_stop
   implicit none
   private

   public :: ice_cgrid_metrics_t
   public :: ice_halo_faces
   public :: ice_open_mask_fill

   type :: ice_cgrid_metrics_t
      !! Ice C-grid metric set, all `(nx_total, ny_total)`, built once.
      logical :: is_init = .false.
      logical :: mapped = .false.
         !! True between `enter_data` and `exit_data`.
      real(wp), allocatable :: dxE(:, :), dyE(:, :)
         !! E-face lengths (m).
      real(wp), allocatable :: dxN(:, :), dyN(:, :)
         !! N-face lengths (m).
      real(wp), allocatable :: dxU(:, :), dyU(:, :)
         !! U-corner lengths (m).
      real(wp), allocatable :: dxT(:, :), dyT(:, :)
         !! T-cell widths through the middle (m).
      real(wp), allocatable :: tarea(:, :), tarear(:, :)
         !! T-cell area (m^2) and its Adcroft reciprocal.
      real(wp), allocatable :: hm(:, :)
         !! T open mask of the sea ice: wet and not under an ice shelf (real 0/1; the ghost band
         !! of a wall edge pinned to land).
      real(wp), allocatable :: uarea(:, :)
         !! U-corner area (m^2).
      real(wp), allocatable :: earea(:, :), narea(:, :)
         !! E / N face-cell areas (m^2).
      real(wp), allocatable :: earear(:, :), narear(:, :)
         !! 1/earea, 1/narea (Adcroft reciprocal).
      real(wp), allocatable :: HTE(:, :), HTN(:, :)
         !! Face widths (m): `HTE = dyCu` (E face length), `HTN = dxCv`.
      real(wp), allocatable :: ratiodxN(:, :), ratiodxNr(:, :)
         !! `-dxN(i+1,j)/dxN(i,j)` and its reciprocal.
      real(wp), allocatable :: ratiodyE(:, :), ratiodyEr(:, :)
         !! `-dyE(i,j+1)/dyE(i,j)` and its reciprocal.
      real(wp), allocatable :: epm(:, :), npm(:, :), uvm(:, :)
         !! E / N / U open masks (real 0/1).
   contains
      procedure :: init => ice_cgrid_metrics_init
      procedure :: destroy => ice_cgrid_metrics_destroy
      procedure :: bytes => ice_cgrid_metrics_bytes
      procedure :: enter_data => ice_cgrid_metrics_enter_data
      procedure :: exit_data => ice_cgrid_metrics_exit_data
   end type ice_cgrid_metrics_t

contains

   pure function safe_recip(x) result(r)
      !! Adcroft reciprocal: 0 for a zero denominator.
      real(wp), intent(in) :: x
      real(wp) :: r
      if (x /= 0.0_wp) then
         r = 1.0_wp/x
      else
         r = 0.0_wp
      end if
   end function safe_recip

   subroutine ice_open_mask_fill(metrics, mask)
      !! Where sea ice may exist: 1 on ocean cells, 0 on land and, beside an ice-shelf cavity, under the
      !! shelf (`cover_frac > 0.5`).  The one definition for both schemes: `hm` starts from it and SIS2's
      !! `ice%ice_mask` is it, so the two agree on every cell except the wall ghost bands `hm` then pins.
      !! Host, configure time.
      type(ocean_metrics_t), intent(in) :: metrics
      real(wp), intent(out) :: mask(:, :)
      integer :: i, j

      do j = 1, size(mask, 2)
         do i = 1, size(mask, 1)
            mask(i, j) = merge(1.0_wp, 0.0_wp, metrics%wet_T(i, j) > 0.5_wp)
         end do
      end do
      ! `cover_frac` is a (1,1) placeholder without a cavity.
      if (metrics%use_cavity) then
         do j = 1, size(mask, 2)
            do i = 1, size(mask, 1)
               if (metrics%cover_frac(i, j) > 0.5_wp) mask(i, j) = 0.0_wp
            end do
         end do
      end if
   end subroutine ice_open_mask_fill

   subroutine ice_cgrid_metrics_init(this, grid, metrics, bc, ierr)
      !! Build the ice names from the ocean metrics (host, configure time), after the metrics are final
      !! and BEFORE `enter_data`. Re-initialising is refused (`exit_data` and `destroy` first).
      !! `nghost < 2` is refused (the ring-1 strain stencil needs it): `ierr = 1` if present, else `error stop`.
      !! Masks: the T-mask ghost band is pinned to LAND on a physical non-periodic, non-fold edge (`bc%has_*`;
      !! an MPI seam follows `wet_T`) unless `[ocean.ice_obc]` opens that edge for the ice (`ice_mode`), where it
      !! follows `wet_T` (a land ghost closes the edge face): `epm = wet_u*Tm(i,j)*Tm(i+1,j)`, `npm` likewise,
      !! `uvm = wet_q*(4 Tm)`. Ghosts at a pinned edge are never written by the ice, so those faces read closed.
      !! `uarea` is the ocean's `areaBu` product; the upstream doubling of the fold-row corner area is NOT reproduced.
      class(ice_cgrid_metrics_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_bc_state_t), intent(in) :: bc
      integer, intent(out), optional :: ierr

      integer :: nx, ny, i, j, ng, ni, nj
      logical :: land_w, land_e, land_s, land_n, wrap_x, wrap_y
      real(wp), allocatable :: tm(:, :)

      if (present(ierr)) ierr = 0
      if (this%is_init) then
         error stop "ice_cgrid_metrics_t%init: already initialised; exit_data + destroy first"
      end if
      if (grid%nghost < 2) then
         if (present(ierr)) then
            ierr = 1
            return
         end if
         error stop "ice_cgrid_metrics_t%init: C-grid ice dynamics requires nghost >= 2"
      end if

      nx = grid%nx_total
      ny = grid%ny_total
      ng = grid%nghost
      ni = grid%nx_phys
      nj = grid%ny_phys
      allocate (this%dxE(nx, ny), this%dyE(nx, ny), this%dxN(nx, ny), this%dyN(nx, ny))
      allocate (this%dxU(nx, ny), this%dyU(nx, ny), this%uarea(nx, ny))
      allocate (this%dxT(nx, ny), this%dyT(nx, ny), this%tarea(nx, ny), this%tarear(nx, ny), this%hm(nx, ny))
      allocate (this%earea(nx, ny), this%narea(nx, ny))
      allocate (this%earear(nx, ny), this%narear(nx, ny))
      allocate (this%HTE(nx, ny), this%HTN(nx, ny))
      allocate (this%ratiodxN(nx, ny), this%ratiodxNr(nx, ny))
      allocate (this%ratiodyE(nx, ny), this%ratiodyEr(nx, ny))
      allocate (this%epm(nx, ny), this%npm(nx, ny), this%uvm(nx, ny))

      ! T mask with the physical-edge ghost band pinned to land.
      land_w = bc%has_west .and. .not. bc%periodic_x .and. bc%west%ice_mode == ICE_EDGE_CLOSED
      land_e = bc%has_east .and. .not. bc%periodic_x .and. bc%east%ice_mode == ICE_EDGE_CLOSED
      land_s = bc%has_south .and. .not. bc%periodic_y .and. bc%south%ice_mode == ICE_EDGE_CLOSED
      land_n = bc%has_north .and. .not. bc%periodic_y .and. .not. bc%north_fold .and. &
               bc%north%ice_mode == ICE_EDGE_CLOSED
      allocate (tm(nx, ny))
      call ice_open_mask_fill(metrics, tm)
      ! the physical-edge ghost bands, each in a loop of its own (never an in-loop edge guard)
      if (land_w) tm(1:ng, :) = 0.0_wp
      if (land_e) tm(ng + ni + 1:nx, :) = 0.0_wp
      if (land_s) tm(:, 1:ng) = 0.0_wp
      if (land_n) tm(:, ng + nj + 1:ny) = 0.0_wp
      wrap_x = bc%periodic_x .and. .not. ocean_halo_is_decomposed_x()
      wrap_y = bc%periodic_y .and. .not. ocean_halo_is_decomposed_y()
      call ocean_periodic_wrap_centre_2d(tm, nx, ny, ni, nj, ng, wrap_x, wrap_y)

      this%epm = 0.0_wp
      this%npm = 0.0_wp
      this%uvm = 0.0_wp
      do j = 1, ny
         do i = 1, nx
            this%dxE(i, j) = metrics%dxCu(i + 1, j)
            this%dyE(i, j) = metrics%dyCu(i + 1, j)
            this%dxN(i, j) = metrics%dxCv(i, j + 1)
            this%dyN(i, j) = metrics%dyCv(i, j + 1)
            this%dxU(i, j) = metrics%dxBu(i + 1, j + 1)
            this%dyU(i, j) = metrics%dyBu(i + 1, j + 1)
            this%uarea(i, j) = metrics%areaBu(i + 1, j + 1)
            this%dxT(i, j) = metrics%dxT(i, j)
            this%dyT(i, j) = metrics%dyT(i, j)
            this%tarea(i, j) = metrics%areaT(i, j)
            this%tarear(i, j) = safe_recip(this%tarea(i, j))
            this%hm(i, j) = tm(i, j)
            this%earea(i, j) = metrics%areaCu(i + 1, j)
            this%narea(i, j) = metrics%areaCv(i, j + 1)
            this%earear(i, j) = safe_recip(this%earea(i, j))
            this%narear(i, j) = safe_recip(this%narea(i, j))
            this%HTE(i, j) = metrics%dyCu(i + 1, j)
            this%HTN(i, j) = metrics%dxCv(i, j + 1)
         end do
      end do
      ! The last column / row has no east / north T neighbour in the array:
      ! those faces and corners stay closed (0).
      do j = 1, ny
         do i = 1, nx - 1
            this%epm(i, j) = metrics%wet_u(i + 1, j)*tm(i, j)*tm(i + 1, j)
         end do
      end do
      do j = 1, ny - 1
         do i = 1, nx
            this%npm(i, j) = metrics%wet_v(i, j + 1)*tm(i, j)*tm(i, j + 1)
         end do
      end do
      do j = 1, ny - 1
         do i = 1, nx - 1
            this%uvm(i, j) = metrics%wet_q(i + 1, j + 1)* &
                             tm(i, j)*tm(i + 1, j)*tm(i, j + 1)*tm(i + 1, j + 1)
         end do
      end do

      ! A face or corner of zero area (a bipole of a tripolar grid in open water) is closed for
      ! the ice: the solver divides by `deltamin*uarea` (avg_strength), by the corner-area sum of
      ! the shear mean and by the face areas, so a live mask on a zero area would give 0/0 or Inf.
      do j = 1, ny
         do i = 1, nx
            if (this%earea(i, j) <= 0.0_wp) this%epm(i, j) = 0.0_wp
            if (this%narea(i, j) <= 0.0_wp) this%npm(i, j) = 0.0_wp
            if (this%uarea(i, j) <= 0.0_wp) this%uvm(i, j) = 0.0_wp
         end do
      end do
      ! Configure-time assertion: no live mask sits on a zero (or negative) area.
      do j = 1, ny
         do i = 1, nx
            if ((this%epm(i, j) > 0.5_wp .and. this%earea(i, j) <= 0.0_wp) .or. &
                (this%npm(i, j) > 0.5_wp .and. this%narea(i, j) <= 0.0_wp) .or. &
                (this%uvm(i, j) > 0.5_wp .and. this%uarea(i, j) <= 0.0_wp)) then
               if (present(ierr)) then
                  ierr = 2
                  return
               end if
               error stop "ice_cgrid_metrics_t%init: a live face/corner mask on a zero area"
            end if
         end do
      end do

      ! Single guarded division: a uniform grid gives exactly -1.
      this%ratiodxN = 0.0_wp
      this%ratiodxNr = 0.0_wp
      this%ratiodyE = 0.0_wp
      this%ratiodyEr = 0.0_wp
      do j = 1, ny
         do i = 1, nx - 1
            if (this%dxN(i, j) /= 0.0_wp) then
               this%ratiodxN(i, j) = -this%dxN(i + 1, j)/this%dxN(i, j)
            end if
            if (this%ratiodxN(i, j) /= 0.0_wp) then
               this%ratiodxNr(i, j) = 1.0_wp/this%ratiodxN(i, j)
            end if
         end do
      end do
      do j = 1, ny - 1
         do i = 1, nx
            if (this%dyE(i, j) /= 0.0_wp) then
               this%ratiodyE(i, j) = -this%dyE(i, j + 1)/this%dyE(i, j)
            end if
            if (this%ratiodyE(i, j) /= 0.0_wp) then
               this%ratiodyEr(i, j) = 1.0_wp/this%ratiodyE(i, j)
            end if
         end do
      end do
      this%is_init = .true.
   end subroutine ice_cgrid_metrics_init

   subroutine ice_cgrid_metrics_destroy(this)
      class(ice_cgrid_metrics_t), intent(inout) :: this
      if (this%mapped) error stop "ice_cgrid_metrics_t%destroy: exit_data first"
      if (allocated(this%dxE)) deallocate (this%dxE, this%dyE, this%dxN, this%dyN)
      if (allocated(this%dxU)) deallocate (this%dxU, this%dyU, this%uarea)
      if (allocated(this%dxT)) deallocate (this%dxT, this%dyT, this%tarea, this%tarear, this%hm)
      if (allocated(this%earea)) deallocate (this%earea, this%narea, this%earear, this%narear)
      if (allocated(this%HTE)) deallocate (this%HTE, this%HTN)
      if (allocated(this%ratiodxN)) deallocate (this%ratiodxN, this%ratiodxNr, &
                                                this%ratiodyE, this%ratiodyEr)
      if (allocated(this%epm)) deallocate (this%epm, this%npm, this%uvm)
      this%is_init = .false.
   end subroutine ice_cgrid_metrics_destroy

   pure function arr_bytes(a) result(nb)
      real(wp), allocatable, intent(in) :: a(:, :)
      integer(int64) :: nb
      nb = 0_int64
      if (allocated(a)) nb = int(size(a), int64)*int(storage_size(a)/8, int64)
   end function arr_bytes

   pure function ice_cgrid_metrics_bytes(this) result(nbytes)
      !! Counted allocatable footprint (0 when unallocated).  Add a term when
      !! a new allocatable joins the type.
      class(ice_cgrid_metrics_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%dxE) &
               + arr_bytes(this%dyE) &
               + arr_bytes(this%dxN) &
               + arr_bytes(this%dyN) &
               + arr_bytes(this%dxU) &
               + arr_bytes(this%dyU) &
               + arr_bytes(this%uarea) &
               + arr_bytes(this%dxT) &
               + arr_bytes(this%dyT) &
               + arr_bytes(this%tarea) &
               + arr_bytes(this%tarear) &
               + arr_bytes(this%hm) &
               + arr_bytes(this%earea) &
               + arr_bytes(this%narea) &
               + arr_bytes(this%earear) &
               + arr_bytes(this%narear) &
               + arr_bytes(this%HTE) &
               + arr_bytes(this%HTN) &
               + arr_bytes(this%ratiodxN) &
               + arr_bytes(this%ratiodxNr) &
               + arr_bytes(this%ratiodyE) &
               + arr_bytes(this%ratiodyEr) &
               + arr_bytes(this%epm) &
               + arr_bytes(this%npm) &
               + arr_bytes(this%uvm)
   end function ice_cgrid_metrics_bytes

   subroutine ice_cgrid_metrics_enter_data(this)
      !! Map every component array to the device (`copyin`).
      !! Delegates to a non-polymorphic impl so the map parent is the object
      !! itself, not the `class` descriptor box (ifx keeps that stack box
      !! mapped, and a later object there fails with "explicit extension").
      class(ice_cgrid_metrics_t), intent(inout) :: this
      select type (this)
      type is (ice_cgrid_metrics_t)
         call ice_cgrid_metrics_enter_data_impl(this)
      class default
         error stop "ice_cgrid_metrics_enter_data: unmapped dynamic type"
      end select
   end subroutine ice_cgrid_metrics_enter_data

   subroutine ice_cgrid_metrics_enter_data_impl(this)
      !! Non-polymorphic body of `ice_cgrid_metrics_enter_data`.
      type(ice_cgrid_metrics_t), intent(inout) :: this
      !$acc enter data copyin(this%dxE, this%dyE, this%dxN, this%dyN, this%dxU, this%dyU)
      !$acc enter data copyin(this%uarea, this%earea, this%narea, this%earear, this%narear)
      !$acc enter data copyin(this%HTE, this%HTN)
      !$acc enter data copyin(this%dxT, this%dyT, this%tarea, this%tarear, this%hm)
      !$acc enter data copyin(this%ratiodxN, this%ratiodxNr, this%ratiodyE, this%ratiodyEr)
      !$acc enter data copyin(this%epm, this%npm, this%uvm)
      this%mapped = .true.
   end subroutine ice_cgrid_metrics_enter_data_impl

   subroutine ice_cgrid_metrics_exit_data(this)
      !! Delegates to a non-polymorphic impl so the map parent is the object
      !! itself, not the `class` descriptor box (ifx keeps that stack box
      !! mapped, and a later object there fails with "explicit extension").
      class(ice_cgrid_metrics_t), intent(inout) :: this
      select type (this)
      type is (ice_cgrid_metrics_t)
         call ice_cgrid_metrics_exit_data_impl(this)
      class default
         error stop "ice_cgrid_metrics_exit_data: unmapped dynamic type"
      end select
   end subroutine ice_cgrid_metrics_exit_data

   subroutine ice_cgrid_metrics_exit_data_impl(this)
      !! Non-polymorphic body of `ice_cgrid_metrics_exit_data`.
      type(ice_cgrid_metrics_t), intent(inout) :: this
      !$acc exit data delete(this%dxE, this%dyE, this%dxN, this%dyN, this%dxU, this%dyU)
      !$acc exit data delete(this%uarea, this%earea, this%narea, this%earear, this%narear)
      !$acc exit data delete(this%HTE, this%HTN)
      !$acc exit data delete(this%dxT, this%dyT, this%tarea, this%tarear, this%hm)
      !$acc exit data delete(this%ratiodxN, this%ratiodxNr, this%ratiodyE, this%ratiodyEr)
      !$acc exit data delete(this%epm, this%npm, this%uvm)
      this%mapped = .false.
   end subroutine ice_cgrid_metrics_exit_data_impl

   subroutine ice_halo_faces(grid, bc, u, v, device_resident, negate, no_wait)
      !! One seam refresh of the ice face pair `(u, v)` = `(u_ice, v_ice)`: duplicate -> exchange -> wrap
      !! -> fold, the ocean's sequence with one forced difference. The solver computes the east (north)
      !! faces `is+1 .. ie+1` (`js+1 .. je+1`); `u(is,:)` (`v(:,js)`) is the duplicate seam face. The
      !! ocean's wrap would overwrite the computed face, so on a locally wrapped axis the computed face is
      !! first copied onto its duplicate (`u(is,:) = u(ie+1,:)`, `v(:,js) = v(:,je+1)`). Decomposed axes use
      !! the ocean's face exchange as is (D9.4). Buffers are persistent; no per-call allocation.
      !! `negate=.false.` refreshes a SCALAR on the faces (the drag rate `lam`): the fold copies, not flips.
      !! Default `.true.` is the vector contract. The tile must hold `nghost + 1` face columns/rows.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: u(grid%nx_total + 1, grid%ny_total)
         !! x-face field.
      real(wp), intent(inout) :: v(grid%nx_total, grid%ny_total + 1)
         !! y-face field.
      logical, intent(in), optional :: device_resident
         !! `.false.` for host-side calls (default: device-resident).
      logical, intent(in), optional :: negate
         !! `.true.` (default) = vector pair; `.false.` = scalar pair (fold copies).
      logical, intent(in), optional :: no_wait
         !! `.true.` returns with the last ghost fills still queued on async(1), so the EVP
         !! subcycle queues its next kernels behind them; the caller must `!$acc wait(1)`.

      logical :: halo_x, halo_y, wrap_x, wrap_y
      integer :: nx, ny, i, j, is, ie, js, je

      nx = grid%nx_total
      ny = grid%ny_total
      is = grid%nghost + 1
      ie = grid%nghost + grid%nx_phys
      js = grid%nghost + 1
      je = grid%nghost + grid%ny_phys
      halo_x = ocean_halo_is_decomposed_x()
      halo_y = ocean_halo_is_decomposed_y()
      wrap_x = bc%periodic_x
      wrap_y = bc%periodic_y
      ! The duplicate copy is for a LOCALLY wrapped axis only: on a split axis the
      ! exchange below delivers the owner's face to the duplicate.
      if (wrap_x .and. .not. halo_x) then
         !$acc kernels async(1)
         do concurrent(j=1:ny)
            u(is, j) = u(ie + 1, j)
         end do
         !$acc end kernels
      end if
      if (wrap_y .and. .not. halo_y) then
         !$acc kernels async(1)
         do concurrent(i=1:nx)
            v(i, js) = v(i, je + 1)
         end do
         !$acc end kernels
      end if
      if (present(device_resident)) then
         if (.not. device_resident) then
            !$acc wait(1)  ! the host-side exchange below is not on the queue
         end if
      end if
      ! Distributed fold (px > 1): post the owner-routed fold round NOW and complete it after the
      ! exchange, so its latency overlaps the X/Y passes instead of following them.  Bitwise the
      ! sequential order: the fold sends read only the owned faces is+1..ie+1 / js..je+1, which the
      ! exchange never writes (the west-seam duplicate u(is) is not a fold source), and the unpack
      ! below still runs after the exchange.  No-op on a local fold (finish runs the kernels).
      call ocean_fold_face_pair_begin(grid, bc, u, v, device_resident)
      if (halo_x .or. halo_y) then
         ! Exchange (each does its own X pass then Y pass, the local periodic wrap on
         ! an axis that is not split included), then the fold.
         call profiler_start("ice_halo_exchange")
         call ocean_halo_face_pair_2d(u, v, device_resident, no_wait=.true.)
         call profiler_stop("ice_halo_exchange")
      else
         if (wrap_x) call ocean_periodic_wrap_x_face_pair_2d(u, v, nx, ny, grid%nx_phys, grid%nghost)
         if (wrap_y) then
            !$acc wait(1)  ! these two wraps are not on the queue
            call ocean_periodic_wrap_face_x_2d(u, nx + 1, ny, grid%nx_phys, grid%ny_phys, &
                                               grid%nghost, .false., .true.)
            call ocean_periodic_wrap_face_y_2d(v, nx, ny + 1, grid%nx_phys, grid%ny_phys, &
                                               grid%nghost, .false., .true.)
         end if
      end if
      call profiler_start("ice_halo_fold")
      call ocean_fold_face_pair_finish(grid, bc, u, v, device_resident, negate, no_wait=.true.)
      call profiler_stop("ice_halo_fold")
      if (present(no_wait)) then
         if (no_wait) return
      end if
      !$acc wait(1)
   end subroutine ice_halo_faces

end module rdb_ice_cgrid_metrics
