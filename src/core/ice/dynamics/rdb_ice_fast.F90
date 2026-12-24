!! Landfast ice of the CICE-port scheme: the stop mask and its kernels (roundabout-original).
module rdb_ice_fast
   !! `[ocean.ice_fast]`: ice held in place inside the C-grid EVP. A flagged T cell stops the ice on its four faces;
   !! its ice stays, grows and melts and the ocean stays open. Pack ice feels it through the internal stress, so ice
   !! with tensile strength can arch between flagged cells (Konig Beatty and Holland 2010).
   !!
   !! **Stop.** `ice_fast_hold`, once per step after `ice_evp_c_prep`, zeroes both velocity levels of every owned face
   !! next to a flagged cell and sets the spare bits `EVP_BIT_FE`/`EVP_BIT_FN`; the momentum kernel skips such a face.
   !! The ice-face bits stay set: the ocean feels the drag of ice at rest and the open-water share of the wind.
   !! **Transport.** `uvm_fast`, the wet-corner mask with the corners of flagged cells closed, replaces `uvm`: remap
   !! corner velocities average the faces around, so a stopped face alone would still exchange ice.
   !!
   !! **Flag.** Static icebergs: `berg_lambda*sqrt(area) > berg_block`, `berg_lambda` [1/m] their summed width per unit
   !! area. Observed map: landfast fraction, linear in time, `>= map_threshold` (Pirlet et al. 2025), rebuilt every
   !! step, icebergs off, no ice inserted. Both follow from file and time, so neither is restart state.
   !! **Holding force** (`berg_method = "force"`), no flag: every face resists with `T_hold = berg_k*P*berg_lambda`
   !! [N/m2], as the implicit drag `Cb*u`, `Cb = T_hold/(|u| + berg_u0)` (the form of Lemieux et al. 2015).
   !! `ice_fast_subcycle` rescales the updated velocity by `cca/(cca + Cb)`, which equals `Cb` in the denominator of
   !! the momentum kernel. The force over a region follows the iceberg widths, not the grid, except
   !! next to a coast: the half that a coastal cell gives to its closed face has no ice to hold and is lost.
   !!
   !! **Solid earth.** `ice_fast_ground`: force per unit area on the solid earth through the stopped cells, the sum of
   !! the other terms on a stopped face, or through the icebergs, `Cb*u` under the holding force. The reaction of the
   !! coast at land faces is not in it.
   !! **Ghosts.** `fast_T` is exchanged, wrapped and folded as a centre scalar: both sides of a seam or fold agree.
   !! **Lifecycle** (`mem:separate`). `init` allocates only what is on; `enter_data` maps it; the masks are built on
   !! the device after that (`ice_fast_build_static`).
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int8, int64
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_halo, only: halo_allreduce_sum_i8
   use rdb_ice_cgrid_metrics, only: ice_cgrid_metrics_t
   use rdb_ice_evp_c, only: evp_div_x, evp_div_y, evp_wavg4
   use rdb_ice_evp_c_prep, only: ice_evp_c_work_t, ice_evp_c_const_t, EVP_BIT_E, EVP_BIT_N, EVP_BIT_FE, &
                                 EVP_BIT_FN
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_halo, only: ocean_halo_centre, ocean_halo_is_decomposed
   use rdb_ocean_halo_state, only: ocean_halo_exchange_centre_field
   use rdb_ocean_periodic, only: ocean_periodic_wrap_centre_2d
   implicit none
   private

   public :: ice_fast_t, ice_fast_build_static, ice_fast_hold, ice_fast_map_apply, ice_fast_subcycle, ice_fast_ground
   public :: fast_flag_map_impl

   type :: ice_fast_t
      !! The landfast slot (`ice_cice_run_t%fast`).
      logical :: is_init = .false.
         !! True between `init` and `destroy`; `.false.` unless `[ocean.ice_fast] enable`.
      logical :: mapped = .false.
         !! The arrays are on the device.
      logical :: skip_halo = .false.
         !! Test seam (`ice_mr_test_skip`, `rdb_ice_cice_hooks`): leave the ghosts of `fast_T` stale.
      logical :: hold = .false.
         !! Flagged cells stop the ice (the mask is in force).
      logical :: bergs = .false.
         !! The icebergs act (no `map_file`), as a mask or as a force.
      logical :: force = .false.
         !! The icebergs act through the holding force.
      logical :: map = .false.
         !! The mask comes from an observed map.
      integer :: nx = 0, ny = 0, nghost = 0, nx_phys = 0, ny_phys = 0
         !! Ghosted extents, ghost width and owned extents of the T grid.
      real(wp) :: berg_block = 0.25_wp
         !! Blocked fraction of the cell width above which a cell is flagged.
      real(wp) :: berg_k = 1.0_wp
         !! Holding force per iceberg width in units of the ice strength.
      real(wp) :: berg_u0 = 5.0e-5_wp
         !! Regularisation speed of the holding force [m/s].
      real(wp) :: map_threshold = 0.5_wp
         !! Landfast fraction at which the ice stops.
      integer :: map_id = -1
         !! Field id of the map in the data reader.
      integer(int64) :: n_flagged = 0_int64
         !! Cells of the whole domain the iceberg list acts on: stopped (`"mask"`) or holding icebergs (`"force"`).
      real(wp), allocatable :: berg_lambda(:, :)
         !! Summed grounded iceberg width per cell area [1/m]; owned cells from the file, ghosts exchanged under `force`, else 0 and
         !! never read.
      real(wp), allocatable :: fast_T(:, :)
         !! 1 where the cell is flagged, 0 elsewhere; valid on the whole ghosted extent.
      real(wp), allocatable :: uvm_fast(:, :)
         !! Wet-corner mask with the corners of flagged cells closed.
      real(wp), allocatable :: map_frac(:, :)
         !! Landfast fraction of the file at the current step, owned cells (`map` only).
      real(wp), allocatable :: tholdE(:, :), tholdN(:, :)
         !! Holding force at the faces [N/m2], rebuilt every step (`force` only).
      real(wp), allocatable :: groundE(:, :), groundN(:, :)
         !! Force of the ice on the solid earth per unit area, x at E and y at N [N/m2], last step; the west
         !! and south ghosts are valid.
   contains
      procedure, non_overridable :: init => fast_init
      procedure, non_overridable :: enter_data => fast_enter_data
      procedure, non_overridable :: exit_data => fast_exit_data
      procedure, non_overridable :: destroy => fast_destroy
      procedure, non_overridable :: bytes => fast_bytes
   end type ice_fast_t

contains

   subroutine fast_init(this, grid, cfg)
      !! Latch the knobs and allocate (host, once). A no-op unless `[ocean.ice_fast] enable`.
      class(ice_fast_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      type(config_t), intent(in) :: cfg
      integer :: nx, ny

      call this%destroy()
      if (.not. cfg%ocean%ice_fast%enable) return
      nx = grid%nx_total
      ny = grid%ny_total
      this%nx = nx
      this%ny = ny
      this%nghost = grid%nghost
      this%nx_phys = grid%nx_phys
      this%ny_phys = grid%ny_phys
      this%berg_block = cfg%ocean%ice_fast%berg_block
      this%berg_k = cfg%ocean%ice_fast%berg_k
      this%berg_u0 = cfg%ocean%ice_fast%berg_u0
      this%map_threshold = cfg%ocean%ice_fast%map_threshold
      this%map = len_trim(cfg%ocean%ice_fast%map_file) > 0
      this%bergs = .not. this%map
      this%force = this%bergs .and. trim(adjustl(cfg%ocean%ice_fast%berg_method)) == "force"
      this%hold = .not. this%force
      if (this%bergs) allocate (this%berg_lambda(nx, ny), source=0.0_wp)
      if (this%map) allocate (this%map_frac(nx, ny), source=0.0_wp)
      if (this%force) allocate (this%tholdE(nx, ny), this%tholdN(nx, ny), source=0.0_wp)
      allocate (this%fast_T(nx, ny), source=0.0_wp)
      allocate (this%uvm_fast(nx, ny), source=0.0_wp)
      allocate (this%groundE(nx, ny), this%groundN(nx, ny), source=0.0_wp)
      this%is_init = .true.
   end subroutine fast_init

   subroutine fast_enter_data(this)
      !! Map the component arrays (poly TBP delegating to a `type(...)` impl).
      class(ice_fast_t), intent(inout) :: this
      select type (this)
      type is (ice_fast_t)
         call fast_enter_data_impl(this)
      class default
         error stop "fast_enter_data: unmapped dynamic type"
      end select
   end subroutine fast_enter_data

   subroutine fast_enter_data_impl(this)
      !! Non-polymorphic body of `fast_enter_data`.
      type(ice_fast_t), intent(inout) :: this
      if (.not. this%is_init .or. this%mapped) return
      ! [acc->omp] map the parent first: libomptarget refuses to extend
      ! a partially mapped struct (see map_parent_first in acc_to_omp.py).
#ifndef __INTEL_LLVM_COMPILER
      !$omp target enter data map(to: this)
#endif
      !$omp target enter data map(to: this%fast_T, this%uvm_fast, this%groundE, this%groundN)
      if (this%bergs) then
         !$omp target enter data map(to: this%berg_lambda)
      end if
      if (this%map) then
         !$omp target enter data map(to: this%map_frac)
      end if
      if (this%force) then
         !$omp target enter data map(to: this%tholdE, this%tholdN)
      end if
      this%mapped = .true.
   end subroutine fast_enter_data_impl

   subroutine fast_exit_data(this)
      !! Unmap the component arrays (poly TBP delegating to a `type(...)` impl).
      class(ice_fast_t), intent(inout) :: this
      select type (this)
      type is (ice_fast_t)
         call fast_exit_data_impl(this)
      class default
         error stop "fast_exit_data: unmapped dynamic type"
      end select
   end subroutine fast_exit_data

   subroutine fast_exit_data_impl(this)
      !! Non-polymorphic body of `fast_exit_data`.
      type(ice_fast_t), intent(inout) :: this
      if (.not. this%is_init .or. .not. this%mapped) return
      if (this%force) then
         !$omp target exit data map(delete: this%tholdE, this%tholdN)
      end if
      if (this%map) then
         !$omp target exit data map(delete: this%map_frac)
      end if
      if (this%bergs) then
         !$omp target exit data map(delete: this%berg_lambda)
      end if
      !$omp target exit data map(delete: this%fast_T, this%uvm_fast, this%groundE, this%groundN)
      this%mapped = .false.
#ifndef __INTEL_LLVM_COMPILER
      !$omp target exit data map(release: this)
#endif
   end subroutine fast_exit_data_impl

   subroutine fast_destroy(this)
      !! Reverse of `init` (unmaps first).
      class(ice_fast_t), intent(inout) :: this

      if (this%mapped) call this%exit_data()
      if (allocated(this%berg_lambda)) deallocate (this%berg_lambda)
      if (allocated(this%fast_T)) deallocate (this%fast_T)
      if (allocated(this%uvm_fast)) deallocate (this%uvm_fast)
      if (allocated(this%map_frac)) deallocate (this%map_frac)
      if (allocated(this%tholdE)) deallocate (this%tholdE, this%tholdN)
      if (allocated(this%groundE)) deallocate (this%groundE, this%groundN)
      this%is_init = .false.
      this%skip_halo = .false.
      this%hold = .false.
      this%bergs = .false.
      this%force = .false.
      this%map = .false.
      this%map_id = -1
      this%n_flagged = 0_int64
      this%nx = 0
      this%ny = 0
   end subroutine fast_destroy

   pure function fast_bytes(this) result(nbytes)
      !! Counted allocatable footprint.
      class(ice_fast_t), intent(in) :: this
      integer(int64) :: nbytes

      nbytes = 0_int64
      if (.not. this%is_init) return
      nbytes = 0_int64 &
               + arr_bytes(this%berg_lambda) &
               + arr_bytes(this%fast_T) &
               + arr_bytes(this%uvm_fast) &
               + arr_bytes(this%map_frac) &
               + arr_bytes(this%tholdE) &
               + arr_bytes(this%tholdN) &
               + arr_bytes(this%groundE) &
               + arr_bytes(this%groundN) &
               + 0_int64
   end function fast_bytes

   ! ------------------------------------------------------------------
   ! drivers (host shims over the flat kernels)
   ! ------------------------------------------------------------------

   subroutine ice_fast_build_static(fast, grid, bc, cm)
      !! Flag the cells the icebergs block and close their corners (`berg_method = "mask"`), or give the iceberg
      !! field its ghosts (`"force"`). Once, after `enter_data` (device kernels; collective: the ghost exchange
      !! and the global count). Under a map nothing is flagged until its first step.
      type(ice_fast_t), intent(inout) :: fast
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(ice_cgrid_metrics_t), intent(in) :: cm
      integer :: is, ie, js, je
      integer(int64) :: nloc

      if (.not. fast%is_init) return
      is = fast%nghost + 1
      ie = fast%nghost + fast%nx_phys
      js = fast%nghost + 1
      je = fast%nghost + fast%ny_phys
      if (fast%force) call ocean_halo_exchange_centre_field(fast%berg_lambda, grid, bc)
      if (fast%bergs .and. fast%hold) then
         call fast_flag_bergs_impl(fast%nx, fast%ny, is, ie, js, je, fast%berg_block, fast%berg_lambda, &
                                   cm%tarea, cm%hm, fast%fast_T)
      end if
      call ice_fast_refresh(fast, grid, bc, cm)
      if (fast%map) return
      if (fast%force) then
         call fast_count_impl(fast%nx, fast%ny, is, ie, js, je, cm%hm, fast%berg_lambda, nloc)
      else
         call fast_count_impl(fast%nx, fast%ny, is, ie, js, je, cm%hm, fast%fast_T, nloc)
      end if
      call halo_allreduce_sum_i8(nloc, fast%n_flagged)
   end subroutine ice_fast_build_static

   subroutine ice_fast_refresh(fast, grid, bc, cm)
      !! After a change of `fast_T` on the owned cells: its ghosts (exchange, wrap, fold as a scalar), then the
      !! corner mask of the transport.
      type(ice_fast_t), intent(inout) :: fast
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(ice_cgrid_metrics_t), intent(in) :: cm

      if (.not. fast%skip_halo) call ocean_halo_exchange_centre_field(fast%fast_T, grid, bc)
      call fast_corner_impl(fast%nx, fast%ny, cm%uvm, fast%fast_T, fast%uvm_fast)
   end subroutine ice_fast_refresh

   subroutine ice_fast_map_apply(fast, grid, bc, cm)
      !! Once per step, after `map_frac` was filled on the owned cells for this time: flag the cells and refresh
      !! the ghosts and the corner mask. A value on a wet cell that is no fraction stops the run: it is a fill
      !! value, and treating it as open water or as landfast ice would both be guesses. The count is summed over
      !! the ranks first (collective), so all of them stop together. A bad value is found when its record is reached.
      type(ice_fast_t), intent(inout) :: fast
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(ice_cgrid_metrics_t), intent(in) :: cm
      integer(int64) :: nloc, nbad

      if (.not. fast%map) return
      call fast_flag_map_impl(fast%nx, fast%ny, fast%nghost + 1, fast%nghost + fast%nx_phys, &
                              fast%nghost + 1, fast%nghost + fast%ny_phys, fast%map_threshold, fast%map_frac, &
                              cm%hm, fast%fast_T, nloc)
      call halo_allreduce_sum_i8(nloc, nbad)
      if (nbad > 0_int64) then
         call logger%error("ice_fast: "//to_string(nbad)//" wet cells of [ocean.ice_fast] map_file hold a value "// &
                           "outside [0, 1] (write 0 where there is no landfast ice, never a fill value)")
         error stop "ice_fast_map_apply: bad value in the landfast map"
      end if
      call ice_fast_refresh(fast, grid, bc, cm)
   end subroutine ice_fast_map_apply

   subroutine ice_fast_hold(fast, w, u, v, hm, tarea)
      !! Stop the owned faces of flagged cells for this step, or form the holding force of the faces from the
      !! strength of this step (see the module docstring). Call after `ice_evp_c_prep` and before the face halo
      !! of `(u, v)`.
      type(ice_fast_t), intent(inout) :: fast
      type(ice_evp_c_work_t), intent(inout) :: w
      real(wp), intent(inout) :: u(fast%nx + 1, fast%ny), v(fast%nx, fast%ny + 1)
      real(wp), intent(in) :: hm(fast%nx, fast%ny), tarea(fast%nx, fast%ny)

      if (fast%force) then
         call fast_thold_impl(fast%nx, fast%ny, fast%nghost + 1, fast%nghost + fast%nx_phys, &
                              fast%nghost + 1, fast%nghost + fast%ny_phys, fast%berg_k, fast%berg_lambda, &
                              w%strength, hm, tarea, fast%tholdE, fast%tholdN)
      end if
      if (.not. fast%hold) return
      call fast_hold_impl(fast%nx, fast%ny, fast%nghost + 1, fast%nghost + fast%nx_phys, &
                          fast%nghost + 1, fast%nghost + fast%ny_phys, fast%fast_T, u, v, w%uinit, w%vinit, &
                          w%imask)
   end subroutine ice_fast_hold

   subroutine ice_fast_subcycle(fast, w, k, uo, vo, un, vn, earea, narea, uocnE, vocnE, uocnN, vocnN)
      !! The holding force of one subcycle, right after `ice_evp_c_substep` and before the face halo; `(uo, vo)`
      !! is the velocity the substep read, `(un, vn)` the one it wrote. A no-op unless `berg_method = "force"`.
      type(ice_fast_t), intent(in) :: fast
      type(ice_evp_c_work_t), intent(in) :: w
      type(ice_evp_c_const_t), intent(in) :: k
      real(wp), intent(in) :: uo(fast%nx + 1, fast%ny), vo(fast%nx, fast%ny + 1)
      real(wp), intent(inout) :: un(fast%nx + 1, fast%ny), vn(fast%nx, fast%ny + 1)
      real(wp), intent(in) :: earea(fast%nx, fast%ny), narea(fast%nx, fast%ny)
      real(wp), intent(in) :: uocnE(fast%nx, fast%ny), vocnE(fast%nx, fast%ny)
      real(wp), intent(in) :: uocnN(fast%nx, fast%ny), vocnN(fast%nx, fast%ny)

      if (.not. fast%force) return
      call fast_force_impl(fast%nx, fast%ny, fast%nghost + 1, fast%nghost + fast%nx_phys, &
                           fast%nghost + 1, fast%nghost + fast%ny_phys, k%brlx + k%revp, k%rhow*k%cw, k%cosw, &
                           fast%berg_u0, w%imask, fast%tholdE, fast%tholdN, w%aiE, w%aiN, w%emassdti, &
                           w%nmassdti, earea, narea, uocnE, vocnE, uocnN, vocnN, uo, vo, un, vn)
   end subroutine ice_fast_subcycle

   subroutine ice_fast_ground(fast, w, k, grid, bc, cm, u, v)
      !! The force of the ice on the solid earth over the owned faces, after `ice_evp_c_finish`, and its west and
      !! south ghosts, for an average onto T cells, which looks west and south. The exchange is fold-blind, as
      !! that of `wE`/`wN` in `ice_dyn_c_step`: such a reader needs no north ghost.
      type(ice_fast_t), intent(inout) :: fast
      type(ice_evp_c_work_t), intent(in) :: w
      type(ice_evp_c_const_t), intent(in) :: k
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(ice_cgrid_metrics_t), intent(in) :: cm
      real(wp), intent(in) :: u(fast%nx + 1, fast%ny), v(fast%nx, fast%ny + 1)

      if (.not. fast%is_init) return
      if (fast%force) then
         call fast_ground_force_impl(fast%nx, fast%ny, fast%nghost + 1, fast%nghost + fast%nx_phys, &
                                     fast%nghost + 1, fast%nghost + fast%ny_phys, fast%berg_u0, w%imask, &
                                     fast%tholdE, fast%tholdN, w%vvelE, w%uvelN, u, v, fast%groundE, fast%groundN)
      else
         call fast_ground_impl(fast%nx, fast%ny, fast%nghost + 1, fast%nghost + fast%nx_phys, &
                               fast%nghost + 1, fast%nghost + fast%ny_phys, k%free_drift, k%rheo_amin, &
                               cm%dxE, cm%dyE, cm%dxN, cm%dyN, cm%dxU, cm%dyU, cm%dxT, cm%dyT, cm%earear, cm%narear, &
                               w%stresspT, w%stressmT, w%stress12U, w%imask, w%aiE, w%aiN, w%forcexE, w%forceyN, &
                               w%strocnxE, w%strocnyN, w%fmE, w%fmN, w%vvelE, w%uvelN, fast%groundE, fast%groundN)
      end if
      if (ocean_halo_is_decomposed()) then
         call ocean_halo_centre(fast%groundE)
         call ocean_halo_centre(fast%groundN)
      else
         call ocean_periodic_wrap_centre_2d(fast%groundE, fast%nx, fast%ny, grid%nx_phys, grid%ny_phys, &
                                            fast%nghost, bc%periodic_x, bc%periodic_y)
         call ocean_periodic_wrap_centre_2d(fast%groundN, fast%nx, fast%ny, grid%nx_phys, grid%ny_phys, &
                                            fast%nghost, bc%periodic_x, bc%periodic_y)
      end if
   end subroutine ice_fast_ground

   ! ------------------------------------------------------------------
   ! kernels (explicit-shape, flat; every array device-present)
   ! ------------------------------------------------------------------

   pure subroutine fast_flag_bergs_impl(nx, ny, is, ie, js, je, block, lambda, tarea, hm, fast_T)
      !! `fast_T = 1` on the owned wet cells whose blocked width fraction `lambda*sqrt(tarea)` exceeds `block`.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: block
      real(wp), intent(in) :: lambda(nx, ny), tarea(nx, ny), hm(nx, ny)
      real(wp), intent(inout) :: fast_T(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         if (hm(i, j) > 0.5_wp .and. lambda(i, j)*sqrt(tarea(i, j)) > block) then
            fast_T(i, j) = 1.0_wp
         else
            fast_T(i, j) = 0.0_wp
         end if
      end do
   end subroutine fast_flag_bergs_impl

   subroutine fast_flag_map_impl(nx, ny, is, ie, js, je, threshold, frac, hm, fast_T, nbad)
      !! `fast_T = 1` on the owned wet cells whose landfast fraction reaches `threshold` to round-off (the blend of two
      !! equal records can fall just short of them); `nbad` counts the wet cells whose value is not finite or lies
      !! outside [0, 1] by more than round-off.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: threshold
      real(wp), intent(in) :: frac(nx, ny), hm(nx, ny)
      real(wp), intent(inout) :: fast_T(nx, ny)
      integer(int64), intent(out) :: nbad
      real(wp), parameter :: TOL = 1.0e-5_wp
      integer :: i, j

      nbad = 0_int64
      do concurrent(j=js:je, i=is:ie) reduce(+:nbad)
         fast_T(i, j) = 0.0_wp
         if (hm(i, j) > 0.5_wp) then
            if (.not. ieee_is_finite(frac(i, j))) then
               nbad = nbad + 1_int64
            else if (frac(i, j) < -TOL .or. frac(i, j) > 1.0_wp + TOL) then
               nbad = nbad + 1_int64
            else if (frac(i, j) >= threshold - TOL) then
               fast_T(i, j) = 1.0_wp
            end if
         end if
      end do
   end subroutine fast_flag_map_impl

   pure subroutine fast_corner_impl(nx, ny, uvm, fast_T, uvm_fast)
      !! `uvm_fast(i,j) = uvm(i,j)`, or 0 where one of the four T cells around corner `U(i,j)` (`i:i+1, j:j+1`)
      !! is flagged. The last row and column read their own cells only; no transport corner reaches them.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: uvm(nx, ny), fast_T(nx, ny)
      real(wp), intent(inout) :: uvm_fast(nx, ny)
      integer :: i, j, ip, jp

      do concurrent(j=1:ny, i=1:nx) local(ip, jp)
         ip = min(i + 1, nx)
         jp = min(j + 1, ny)
         if (max(fast_T(i, j), fast_T(ip, j), fast_T(i, jp), fast_T(ip, jp)) > 0.5_wp) then
            uvm_fast(i, j) = 0.0_wp
         else
            uvm_fast(i, j) = uvm(i, j)
         end if
      end do
   end subroutine fast_corner_impl

   pure subroutine fast_hold_impl(nx, ny, is, ie, js, je, fast_T, u, v, uinit, vinit, imask)
      !! Zero `u, uinit` at `E(i,j)` and `v, vinit` at `N(i,j)` where either T cell of the face is flagged, and
      !! set the stop bits. A face without ice is already 0, so the verdict does not test for ice.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: fast_T(nx, ny)
      real(wp), intent(inout) :: u(nx + 1, ny), v(nx, ny + 1), uinit(nx, ny), vinit(nx, ny)
      integer(int8), intent(inout) :: imask(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         if (max(fast_T(i, j), fast_T(i + 1, j)) > 0.5_wp) then
            u(i + 1, j) = 0.0_wp
            uinit(i, j) = 0.0_wp
            imask(i, j) = ior(imask(i, j), EVP_BIT_FE)
         end if
         if (max(fast_T(i, j), fast_T(i, j + 1)) > 0.5_wp) then
            v(i, j + 1) = 0.0_wp
            vinit(i, j) = 0.0_wp
            imask(i, j) = ior(imask(i, j), EVP_BIT_FN)
         end if
      end do
   end subroutine fast_hold_impl

   subroutine fast_count_impl(nx, ny, is, ie, js, je, hm, f, n)
      !! Number of owned wet cells of this rank where `f > 0`.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: hm(nx, ny), f(nx, ny)
      integer(int64), intent(out) :: n
      integer :: i, j

      n = 0_int64
      do concurrent(j=js:je, i=is:ie) reduce(+:n)
         if (hm(i, j) > 0.5_wp .and. f(i, j) > 0.0_wp) n = n + 1_int64
      end do
   end subroutine fast_count_impl

   pure subroutine fast_thold_impl(nx, ny, is, ie, js, je, berg_k, lambda, strength, hm, tarea, tholdE, tholdN)
      !! Holding force of the owned faces, `berg_k*P*lambda` averaged over the two T cells with the solver's
      !! masked area weights.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: berg_k
      real(wp), intent(in) :: lambda(nx, ny), strength(nx, ny), hm(nx, ny), tarea(nx, ny)
      real(wp), intent(inout) :: tholdE(nx, ny), tholdN(nx, ny)
      integer :: i, j
      real(wp) :: w0, w1, t0, t1

      do concurrent(j=js:je, i=is:ie) local(w0, w1, t0, t1)
         w0 = hm(i, j)*tarea(i, j)
         t0 = berg_k*strength(i, j)*lambda(i, j)
         w1 = hm(i + 1, j)*tarea(i + 1, j)
         t1 = berg_k*strength(i + 1, j)*lambda(i + 1, j)
         tholdE(i, j) = 0.0_wp
         if (w0 + w1 /= 0.0_wp) tholdE(i, j) = (w0*t0 + w1*t1)/(w0 + w1)
         w1 = hm(i, j + 1)*tarea(i, j + 1)
         t1 = berg_k*strength(i, j + 1)*lambda(i, j + 1)
         tholdN(i, j) = 0.0_wp
         if (w0 + w1 /= 0.0_wp) tholdN(i, j) = (w0*t0 + w1*t1)/(w0 + w1)
      end do
   end subroutine fast_thold_impl

   pure subroutine fast_force_impl(nx, ny, is, ie, js, je, bsum, rcw, cosw, u0, imask, tholdE, tholdN, aiE, aiN, &
                                   emassdti, nmassdti, earea, narea, uocnE, vocnE, uocnN, vocnN, uo, vo, un, vn)
      !! `u <- u*cca/(cca + Cb)` at the owned ice faces: `cca = bsum*m/dt + a*rho_w*Cw*cos(w)*|u_ocn - u|` as in
      !! the momentum kernel, `Cb = T_hold/(|u| + u0)`, both at the velocity `(uo, vo)` that kernel read.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: bsum, rcw, cosw, u0
      integer(int8), intent(in) :: imask(nx, ny)
      real(wp), intent(in) :: tholdE(nx, ny), tholdN(nx, ny), aiE(nx, ny), aiN(nx, ny)
      real(wp), intent(in) :: emassdti(nx, ny), nmassdti(nx, ny), earea(nx, ny), narea(nx, ny)
      real(wp), intent(in) :: uocnE(nx, ny), vocnE(nx, ny), uocnN(nx, ny), vocnN(nx, ny)
      real(wp), intent(in) :: uo(nx + 1, ny), vo(nx, ny + 1)
      real(wp), intent(inout) :: un(nx + 1, ny), vn(nx, ny + 1)
      integer :: i, j
      real(wp) :: uold, vold, cca, cb

      do concurrent(j=js:je, i=is:ie) local(uold, vold, cca, cb)
         if (iand(imask(i, j), EVP_BIT_E) /= 0_int8 .and. tholdE(i, j) > 0.0_wp) then
            uold = uo(i + 1, j)
            vold = evp_wavg4(vo(i, j), vo(i + 1, j), vo(i, j + 1), vo(i + 1, j + 1), &
                             narea(i, j - 1), narea(i + 1, j - 1), narea(i, j), narea(i + 1, j))
            cca = bsum*emassdti(i, j) + aiE(i, j)*rcw*cosw*sqrt((uocnE(i, j) - uold)**2 + (vocnE(i, j) - vold)**2)
            cb = tholdE(i, j)/(sqrt(uold**2 + vold**2) + u0)
            un(i + 1, j) = un(i + 1, j)*cca/(cca + cb)
         end if
         if (iand(imask(i, j), EVP_BIT_N) /= 0_int8 .and. tholdN(i, j) > 0.0_wp) then
            uold = evp_wavg4(uo(i, j), uo(i + 1, j), uo(i, j + 1), uo(i + 1, j + 1), &
                             earea(i - 1, j), earea(i, j), earea(i - 1, j + 1), earea(i, j + 1))
            vold = vo(i, j + 1)
            cca = bsum*nmassdti(i, j) + aiN(i, j)*rcw*cosw*sqrt((uocnN(i, j) - uold)**2 + (vocnN(i, j) - vold)**2)
            cb = tholdN(i, j)/(sqrt(uold**2 + vold**2) + u0)
            vn(i, j + 1) = vn(i, j + 1)*cca/(cca + cb)
         end if
      end do
   end subroutine fast_force_impl

   pure subroutine fast_ground_force_impl(nx, ny, is, ie, js, je, u0, imask, tholdE, tholdN, vvelE, uvelN, u, v, &
                                          groundE, groundN)
      !! `Cb*u` of the final velocity at the owned faces, 0 where there is no ice.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: u0
      integer(int8), intent(in) :: imask(nx, ny)
      real(wp), intent(in) :: tholdE(nx, ny), tholdN(nx, ny), vvelE(nx, ny), uvelN(nx, ny)
      real(wp), intent(in) :: u(nx + 1, ny), v(nx, ny + 1)
      real(wp), intent(inout) :: groundE(nx, ny), groundN(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         groundE(i, j) = 0.0_wp
         groundN(i, j) = 0.0_wp
         if (iand(imask(i, j), EVP_BIT_E) /= 0_int8) then
            groundE(i, j) = tholdE(i, j)*u(i + 1, j)/(sqrt(u(i + 1, j)**2 + vvelE(i, j)**2) + u0)
         end if
         if (iand(imask(i, j), EVP_BIT_N) /= 0_int8) then
            groundN(i, j) = tholdN(i, j)*v(i, j + 1)/(sqrt(uvelN(i, j)**2 + v(i, j + 1)**2) + u0)
         end if
      end do
   end subroutine fast_ground_force_impl

   pure subroutine fast_ground_impl(nx, ny, is, ie, js, je, free_drift, rheo_amin, dxE, dyE, dxN, dyN, dxU, dyU, dxT, &
                                    dyT, earear, narear, stresspT, stressmT, stress12U, imask, aiE, aiN, forcexE, &
                                    forceyN, strocnxE, strocnyN, fmE, fmN, vvelE, uvelN, groundE, groundN)
      !! The whole force on the ice at the owned STOPPED faces that carry ice, which the solid earth takes: stress
      !! divergence (the expression of the momentum kernel), wind and tilt, ocean drag, and the Coriolis force of
      !! the tangential velocity. 0 at every other face.
      integer, intent(in) :: nx, ny, is, ie, js, je
      logical, intent(in) :: free_drift
      real(wp), intent(in) :: rheo_amin
      real(wp), intent(in) :: dxE(nx, ny), dyE(nx, ny), dxN(nx, ny), dyN(nx, ny), dxU(nx, ny), dyU(nx, ny)
      real(wp), intent(in) :: dxT(nx, ny), dyT(nx, ny), earear(nx, ny), narear(nx, ny)
      real(wp), intent(in) :: stresspT(nx, ny), stressmT(nx, ny), stress12U(nx + 1, ny + 1)
      integer(int8), intent(in) :: imask(nx, ny)
      real(wp), intent(in) :: aiE(nx, ny), aiN(nx, ny), forcexE(nx, ny), forceyN(nx, ny)
      real(wp), intent(in) :: strocnxE(nx, ny), strocnyN(nx, ny), fmE(nx, ny), fmN(nx, ny)
      real(wp), intent(in) :: vvelE(nx, ny), uvelN(nx, ny)
      real(wp), intent(inout) :: groundE(nx, ny), groundN(nx, ny)
      integer :: i, j
      real(wp) :: rheo

      do concurrent(j=js:je, i=is:ie) local(rheo)
         groundE(i, j) = 0.0_wp
         groundN(i, j) = 0.0_wp
         if (iand(imask(i, j), EVP_BIT_E) /= 0_int8 .and. iand(imask(i, j), EVP_BIT_FE) /= 0_int8) then
            rheo = 1.0_wp
            if (free_drift .and. .not. (aiE(i, j) > rheo_amin)) rheo = 0.0_wp
            groundE(i, j) = evp_div_x(dxE(i, j), dyE(i, j), dyT(i + 1, j), dyT(i, j), dxU(i, j), dxU(i, j - 1), &
                                      stresspT(i + 1, j), stresspT(i, j), stressmT(i + 1, j), stressmT(i, j), &
                                      stress12U(i + 1, j + 1), stress12U(i + 1, j), earear(i, j), rheo) &
                            + forcexE(i, j) + strocnxE(i, j) + fmE(i, j)*vvelE(i, j)
         end if
         if (iand(imask(i, j), EVP_BIT_N) /= 0_int8 .and. iand(imask(i, j), EVP_BIT_FN) /= 0_int8) then
            rheo = 1.0_wp
            if (free_drift .and. .not. (aiN(i, j) > rheo_amin)) rheo = 0.0_wp
            groundN(i, j) = evp_div_y(dxN(i, j), dyN(i, j), dxT(i, j + 1), dxT(i, j), dyU(i, j), dyU(i - 1, j), &
                                      stresspT(i, j + 1), stresspT(i, j), stressmT(i, j + 1), stressmT(i, j), &
                                      stress12U(i + 1, j + 1), stress12U(i, j + 1), narear(i, j), rheo) &
                            + forceyN(i, j) + strocnyN(i, j) - fmN(i, j)*uvelN(i, j)
         end if
      end do
   end subroutine fast_ground_impl

end module rdb_ice_fast
