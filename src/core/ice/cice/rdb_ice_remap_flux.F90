!! Sea-ice incremental remapping, step 3: the flux integrals over the
!! departure triangles, the conservative field update and the advection
!! driver that strings geometry, reconstruction, fluxes and update together
!! (Dukowicz and Baumgardner 2000, J. Comput. Phys. 160, 318; Lipscomb and
!! Hunke 2004, Mon. Wea. Rev. 132, 1341).
module rdb_ice_remap_flux
   ! SPDX-License-Identifier: BSD-3-Clause
   !
   ! Ported from CICE/Icepack (CICE Consortium, https://github.com/CICE-Consortium).
   ! Upstream: CICE 2d271f5, module ice_transport_remap (transport_integrals, triangle_coordinates, update_fields).
   ! Translated to roundabout's do-concurrent/GPU form and modified by the
   ! roundabout developers; see NOTICE for the full notice.
   !
   ! Copyright 1998-2026, Triad National Security, LLC. All rights reserved.
   ! Redistribution and use in source and binary forms, with or without
   ! modification, are permitted under the BSD-3-Clause conditions reproduced in
   ! NOTICE. THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS
   ! AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES ARE
   ! DISCLAIMED (full disclaimer in NOTICE).
   !
   ! Original authors (from the upstream header): William H. Lipscomb (LANL),
   ! Elizabeth C. Hunke (LANL).
   ! Physics: Lipscomb and Hunke (2004, Mon. Wea. Rev. 132 1341); Dukowicz and
   ! Baumgardner (2000, J. Comput. Phys. 160 318); the triangle quadrature is
   ! the four-point cubic formula of Stroud (1971, Approximate Calculation of
   ! Multiple Integrals, section 8.8, formula 3.1).
   !
   !! This module integrates the limited linear reconstruction over each departure triangle, forms one flux per edge,
   !! category and field, and updates area and tracers from flux divergence. For an edge,
   !! `F_e(i,j) = sum_s area_e(i,j,s)*<R_(i+di,j+dj), triangle_s>`; north edges are analogous, and
   !! `delta(field*area) = -(F_e(i,j)-F_e(i-1,j)+F_n(i,j)-F_n(i,j-1))`. Triangle areas are signed; each edge
   !! flux is stored once and shared by its two cells.
   !!
   !! Triangle means use Stroud's four-point cubic rule (1971, section 8.8, formula 3.1): centroid weight `-9/16`,
   !! points `C + (2/5)*(P_k-C)` with weight `25/48`. Exact through degree three (mass, `m*T`, `m*P*T`).
   !! Tracers are integrated in hierarchy order from their parent in the same source cell.
   !!
   !! Update: `m_new = m - div(F)/A`. Values in `[-puny,0)` clip to zero; below `-puny` they are counted (`nneg`)
   !! and the driver refuses the step. For `m_new > 0`: type 1 gives `T_new = (m*T-div(F_T)/A)/m_new`; type 2 gives
   !! `T_new = (m*P*T-div(F_T)/A)/(m_new*P_new)` when `abs(P_new) > 0`, else zero. Non-finite results are counted.
   !! Exactly zero flux copies the old value (bitwise no-op). Area tracers in `(0,puny]` are kept for cleanup.
   !! Conservation is to round-off; monotonicity comes from the limited reconstruction (`transport_check`).
   !!
   !! Geometry is built once; reconstruction, edge fluxes, update and clip ledger run by category batches (`0` is
   !! open water). `nb = ncat+1` is the one-batch default; smaller batches keep results bitwise. Owned inputs need
   !! two packed ghost rings (geometry three); the minimum window is `is >= 4`, `ie <= nx-3` (likewise `j`,
   !! `REMAP_CFG_RANGE`).
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int8, int32, int64
   use rdb_constants, only: wp
   use rdb_field_pool, only: fld_pool
   use rdb_ice_errors, only: ICE_ERR_NONFINITE, ICE_ERR_TRANSPORT_CFL, ICE_ERR_TRANSPORT_CONSERV
   use rdb_ice_remap_geom, only: remap_geom_workspace_t, remap_geometry, remap_src_di, remap_src_dj, REMAP_NSLOT
   use rdb_ice_remap_recon, only: recon_table_ok
   use rdb_ice_remap_recon_batch, only: remap_recon_batch_t, remap_recon_batch, remap_input_check, RECON_CFG_OK, &
                                        RECON_CFG_TABLE, RECON_CFG_RANGE, RECON_CFG_MASK
   use rdb_ice_transport_pack, only: transport_workspace_t
   use rdb_ice_transport_seam, only: transport_seam_t, seam_sum_int, seam_sum_one, seam_pair_fold_flux
   implicit none
   private

   public :: remap_flux_workspace_t
   public :: remap_advect, remap_flux_integrals, remap_update
   public :: remap_flux_east_impl, remap_flux_north_impl, remap_update_impl, remap_face_flux
   public :: remap_geometry_errors_impl
   public :: remap_flux_bytes_per_index, remap_default_nbatch
   public :: REMAP_CFG_OK, REMAP_CFG_WORKSPACE, REMAP_CFG_TABLE, REMAP_CFG_RANGE, REMAP_CFG_MASK
   public :: REMAP_QUAD_W0, REMAP_QUAD_W1, REMAP_QUAD_FRAC
   public :: remap_ledger_t, remap_ledger_impl, remap_ledger_cells_impl, remap_edge_cells_impl, remap_clip_reset
   public :: REMAP_TGROUP, REMAP_NCLIP

   integer, parameter :: NGV = 3
      !! Counts reduced together over the ranks at one decision point.
   integer, parameter :: REMAP_TGROUP = 9
      !! Tracers accumulated together in registers by the face flux kernel.

   integer, parameter :: REMAP_CFG_OK = 0
      !! Configuration accepted.
   integer, parameter :: REMAP_CFG_WORKSPACE = 1
      !! A workspace is not initialised, or the extents / category counts / batch differ.
   integer, parameter :: REMAP_CFG_TABLE = 2
      !! The tracer table has a tracer the reconstruction does not carry (not type 1, or type 2 under a type-1 parent with dependents).
   integer, parameter :: REMAP_CFG_RANGE = 3
      !! The window leaves no room for the three ghost cells.
   integer, parameter :: REMAP_CFG_MASK = 4
      !! The land mask holds a value other than 0 and 1.
   integer, parameter :: REMAP_NCLIP = 10
      !! Planes of `remap_flux_workspace_t%clip`: six of the guards, four of the open edges.

   real(wp), parameter :: REMAP_QUAD_W0 = -9.0_wp/16.0_wp
      !! Weight of the centroid in the four-point cubic rule (Stroud 1971).
   real(wp), parameter :: REMAP_QUAD_W1 = 25.0_wp/48.0_wp
      !! Weight of each of the three outer points.
   real(wp), parameter :: REMAP_QUAD_FRAC = 0.4_wp
      !! The outer points lie this fraction of the way from the centroid to the vertices.

   type :: remap_ledger_t
      !! What the update's guards create or drop, for the caller's conservation ledger (sums over the owned
      !! cells and the categories of one call; the tracer contents are in the PACKED frame, times the cell
      !! area, so `drop_esno` includes the `rhos Lfresh` shift of the snow enthalpy).
      integer :: n_clip = 0
         !! Cells whose new area fell in `[-puny, 0)` and was set to 0.
      real(wp) :: clip_area = 0.0_wp
         !! Area CREATED by those clips [m^2] (`sum(-m_new) A`, `>= 0`).
      real(wp) :: drop_vice = 0.0_wp
         !! Ice volume content `m hi` left in cells whose new area is 0 (or whose parent is 0) [m^3].
      real(wp) :: drop_vsno = 0.0_wp
         !! Snow volume likewise [m^3].
      real(wp) :: drop_eice = 0.0_wp
         !! Ice enthalpy content `sum_k m hi q_k/nilyr` dropped likewise [J] (the frame of the ledger's state energy).
      real(wp) :: drop_esno = 0.0_wp
         !! Snow enthalpy content (packed frame) dropped likewise [J].
   end type remap_ledger_t

   type :: remap_flux_workspace_t
      !! Persistent flux buffers of one category batch (layout: module
      !! docstring) and the geometry error word.  OWNERSHIP: the transport
      !! driver slot owns one; `init` allocates (zeroed), `enter_data` maps
      !! the component arrays ONCE (never the aggregate), `exit_data` unmaps,
      !! `destroy` frees.
      logical :: is_init = .false.
      logical :: mapped = .false.
      integer :: nx = 0
      integer :: ny = 0
      integer :: ncat = 0
      integer :: ntrace = 0
      integer :: nbatch = 0
         !! Category indices per batch (`1..ncat+1`).
      logical :: pooled = .false.
         !! The real flux buffers (not `gerr` / `clip`, which stay owned) are views of the shared field pool (`rdb_field_pool`), bound by the owner for one call
         !! (`pool_bind` / `pool_unbind`) and NOT allocated or mapped here; default `.false.`: owned and zeroed.
      real(wp), pointer, contiguous :: mflx_e(:, :, :) => null(), mflx_n(:, :, :) => null()
         !! `(nx, ny, nbatch)`: area flux through the east / north edge of the cell.
      real(wp), pointer, contiguous :: mtflx_e(:, :, :, :) => null(), mtflx_n(:, :, :, :) => null()
         !! `(nx, ny, ntrace, nbatch)`: tracer-product flux.
      integer(int32), allocatable :: gerr(:, :)
         !! `(nx, ny)` error word the geometry ORs into; zero between calls.
      real(wp), allocatable :: clip(:, :, :)
         !! `(nx, ny, REMAP_NCLIP)` per-cell clip record of the LAST `remap_advect` (allocated only when `init` got
         !! `ledger = .true.`): plane 1 is 1 where a cell's new area was clipped, 2 the area created, 3/4 the
         !! ice/snow volume and 5/6 the ice/snow enthalpy content dropped (the fields of `remap_ledger_t`, per cell,
         !! summed over the category batches); 7/8 the ice/snow volume and 9/10 the ice/snow enthalpy content that
         !! LEFT the domain through an open edge, held in the edge cells.  The conservation ledger
         !! reduces the planes with the EFP sums, which is what makes the clip record global and bitwise decomposition-independent.
   contains
      procedure :: init => flux_ws_init
      procedure :: enter_data => flux_ws_enter_data
      procedure :: exit_data => flux_ws_exit_data
      procedure :: destroy => flux_ws_destroy
      procedure :: bytes => flux_ws_bytes
      procedure :: pool_elems => flux_ws_pool_elems
      procedure :: pool_bind => flux_ws_pool_bind
      procedure :: pool_unbind => flux_ws_pool_unbind
   end type remap_flux_workspace_t

contains

   ! ------------------------------------------------------------------
   ! workspace
   ! ------------------------------------------------------------------

   pure function remap_flux_bytes_per_index(nx, ny, ntrace) result(b)
      !! Bytes of the flux buffers AND the reconstruction buffers per category index of a batch.
      integer, intent(in) :: nx, ny, ntrace
      integer(int64) :: b
      b = int(4 + 5*ntrace, int64)*int(nx, int64)*int(ny, int64)*8_int64
   end function remap_flux_bytes_per_index

   pure function remap_default_nbatch(nx, ny, ncat, ntrace, bytes_max) result(nb)
      !! Largest batch (in category indices, `1..ncat+1`) whose flux and reconstruction buffers
      !! stay within `bytes_max`; at least 1.
      integer, intent(in) :: nx, ny, ncat, ntrace
      integer(int64), intent(in) :: bytes_max
      integer :: nb
      integer(int64) :: per

      per = remap_flux_bytes_per_index(nx, ny, ntrace)
      nb = int(min(int(ncat + 1, int64), max(1_int64, bytes_max/max(per, 1_int64))))
   end function remap_default_nbatch

   subroutine flux_ws_init(this, nx, ny, ncat, ntrace, nbatch, ierr, ledger, pooled)
      !! Allocate (zeroed).  `ierr /= 0`: invalid extents or batch, nothing allocated.  `ledger`: also the
      !! per-cell clip record `clip` (default off: nothing extra is allocated, mapped or computed).
      class(remap_flux_workspace_t), intent(inout) :: this
      integer, intent(in) :: nx, ny, ncat, ntrace, nbatch
      integer, intent(out) :: ierr
      logical, intent(in), optional :: ledger
      logical, intent(in), optional :: pooled
         !! The real flux buffers are field-pool views bound per call (default `.false.`: allocated and zeroed).
      logical :: pool

      ierr = 0
      if (nx < 3 .or. ny < 3 .or. ncat < 1 .or. ntrace < 1 .or. nbatch < 1 .or. nbatch > ncat + 1) then
         ierr = REMAP_CFG_WORKSPACE
         return
      end if
      call this%destroy()
      this%nx = nx
      this%ny = ny
      this%ncat = ncat
      this%ntrace = ntrace
      this%nbatch = nbatch
      ! Decide on a local and branch on it: ifx 2025.0 (-O1+) can drop a block that branches on
      ! a component just assigned from an optional argument (see the hvisc keep_coefs fix).
      pool = .false.
      if (present(pooled)) pool = pooled
      this%pooled = pool
      if (.not. pool) then
         allocate (this%mflx_e(nx, ny, nbatch), this%mflx_n(nx, ny, nbatch))
         allocate (this%mtflx_e(nx, ny, ntrace, nbatch), this%mtflx_n(nx, ny, ntrace, nbatch))
         this%mflx_e = 0.0_wp
         this%mflx_n = 0.0_wp
         this%mtflx_e = 0.0_wp
         this%mtflx_n = 0.0_wp
      end if
      allocate (this%gerr(nx, ny))
      this%gerr = 0_int32
      if (present(ledger)) then
         if (ledger) then
            allocate (this%clip(nx, ny, REMAP_NCLIP), source=0.0_wp)
         end if
      end if
      this%is_init = .true.
   end subroutine flux_ws_init

   subroutine flux_ws_enter_data(this)
      !! Map the component arrays once (`copyin`: the host zeros).
      !! Delegates to a non-polymorphic impl so the map parent is the object
      !! itself, not the `class` descriptor box (ifx keeps that stack box
      !! mapped, and a later object there fails with "explicit extension").
      class(remap_flux_workspace_t), intent(inout) :: this
      select type (this)
      type is (remap_flux_workspace_t)
         call flux_ws_enter_data_impl(this)
      class default
         error stop "flux_ws_enter_data: unmapped dynamic type"
      end select
   end subroutine flux_ws_enter_data

   subroutine flux_ws_enter_data_impl(this)
      !! Non-polymorphic body of `flux_ws_enter_data`.
      type(remap_flux_workspace_t), intent(inout) :: this
      if (.not. this%is_init .or. this%mapped) return
      ! [acc->omp] map the parent first: libomptarget refuses to extend
      ! a partially mapped struct (see map_parent_first in acc_to_omp.py).
#ifndef __INTEL_LLVM_COMPILER
      !$omp target enter data map(to: this)
#endif
      if (.not. this%pooled) then
         !$omp target enter data map(to: this%mflx_e, this%mflx_n)
         !$omp target enter data map(to: this%mtflx_e, this%mtflx_n)
      end if
      !$omp target enter data map(to: this%gerr)
      if (allocated(this%clip)) then
         !$omp target enter data map(to: this%clip)
      end if
      this%mapped = .true.
   end subroutine flux_ws_enter_data_impl

   subroutine flux_ws_exit_data(this)
      !! Delegates to a non-polymorphic impl so the map parent is the object
      !! itself, not the `class` descriptor box (ifx keeps that stack box
      !! mapped, and a later object there fails with "explicit extension").
      class(remap_flux_workspace_t), intent(inout) :: this
      select type (this)
      type is (remap_flux_workspace_t)
         call flux_ws_exit_data_impl(this)
      class default
         error stop "flux_ws_exit_data: unmapped dynamic type"
      end select
   end subroutine flux_ws_exit_data

   subroutine flux_ws_exit_data_impl(this)
      !! Non-polymorphic body of `flux_ws_exit_data`.
      type(remap_flux_workspace_t), intent(inout) :: this
      if (.not. this%mapped) return
      if (.not. this%pooled) then
         !$omp target exit data map(delete: this%mflx_e, this%mflx_n)
         !$omp target exit data map(delete: this%mtflx_e, this%mtflx_n)
      end if
      !$omp target exit data map(delete: this%gerr)
      if (allocated(this%clip)) then
         !$omp target exit data map(delete: this%clip)
      end if
      this%mapped = .false.
#ifndef __INTEL_LLVM_COMPILER
      !$omp target exit data map(release: this)
#endif
   end subroutine flux_ws_exit_data_impl

   subroutine flux_ws_destroy(this)
      class(remap_flux_workspace_t), intent(inout) :: this
      call this%exit_data()
      if (this%pooled) then
         nullify (this%mflx_e, this%mflx_n, this%mtflx_e, this%mtflx_n)
      else
         if (associated(this%mflx_e)) deallocate (this%mflx_e)
         if (associated(this%mflx_n)) deallocate (this%mflx_n)
         if (associated(this%mtflx_e)) deallocate (this%mtflx_e)
         if (associated(this%mtflx_n)) deallocate (this%mtflx_n)
      end if
      this%pooled = .false.
      if (allocated(this%gerr)) deallocate (this%gerr)
      if (allocated(this%clip)) deallocate (this%clip)
      this%is_init = .false.
      this%nx = 0
      this%ny = 0
      this%ncat = 0
      this%ntrace = 0
      this%nbatch = 0
   end subroutine flux_ws_destroy

   pure function flux_ws_bytes(this) result(b)
      !! Bytes of the buffers (host copy; the device mirror is the same size).
      class(remap_flux_workspace_t), intent(in) :: this
      integer(int64) :: b
      b = 0_int64
      if (.not. this%pooled) then
         if (associated(this%mflx_e)) b = b + int(size(this%mflx_e), int64)*8_int64
         if (associated(this%mflx_n)) b = b + int(size(this%mflx_n), int64)*8_int64
         if (associated(this%mtflx_e)) b = b + int(size(this%mtflx_e), int64)*8_int64
         if (associated(this%mtflx_n)) b = b + int(size(this%mtflx_n), int64)*8_int64
      end if
      if (allocated(this%gerr)) b = b + int(size(this%gerr), int64)*4_int64
      if (allocated(this%clip)) b = b + int(size(this%clip), int64)*8_int64
   end function flux_ws_bytes

   pure function flux_ws_pool_elems(this) result(n)
      !! Real elements of the buffers a pooled workspace takes from the field pool per call.
      class(remap_flux_workspace_t), intent(in) :: this
      integer(int64) :: n
      integer(int64) :: nb8, nt8, plane8
      nb8 = int(this%nbatch, int64)
      nt8 = int(this%ntrace, int64)
      plane8 = int(this%nx, int64)*int(this%ny, int64)
      ! 2 per-batch planes + 2 per-batch, per-tracer planes
      n = 2_int64*nb8*plane8 + 2_int64*nb8*nt8*plane8
   end function flux_ws_pool_elems

   subroutine flux_ws_pool_bind(this, o)
      !! Point the buffers at `fld_pool(o:)` for one call (pooled workspace; the owner holds the pool) and advance
      !! `o` past them.  Nothing is zeroed: every kernel writes what it reads within the call.
      class(remap_flux_workspace_t), intent(inout) :: this
      integer(int64), intent(inout) :: o
      integer(int64) :: n
      integer(int64) :: nx8, ny8
      nx8 = int(this%nx, int64)
      ny8 = int(this%ny, int64)
      n = int(this%nbatch, int64)*nx8*ny8
      this%mflx_e(1:this%nx, 1:this%ny, 1:this%nbatch) => fld_pool(o:o + n - 1)
      o = o + n
      n = int(this%nbatch, int64)*nx8*ny8
      this%mflx_n(1:this%nx, 1:this%ny, 1:this%nbatch) => fld_pool(o:o + n - 1)
      o = o + n
      n = int(this%nbatch, int64)*int(this%ntrace, int64)*nx8*ny8
      this%mtflx_e(1:this%nx, 1:this%ny, 1:this%ntrace, 1:this%nbatch) => fld_pool(o:o + n - 1)
      o = o + n
      n = int(this%nbatch, int64)*int(this%ntrace, int64)*nx8*ny8
      this%mtflx_n(1:this%nx, 1:this%ny, 1:this%ntrace, 1:this%nbatch) => fld_pool(o:o + n - 1)
      o = o + n
   end subroutine flux_ws_pool_bind

   pure subroutine flux_ws_pool_unbind(this)
      !! Drop the pool views (pooled workspace, before the owner releases the pool).
      class(remap_flux_workspace_t), intent(inout) :: this
      nullify (this%mflx_e, this%mflx_n, this%mtflx_e, this%mtflx_n)
   end subroutine flux_ws_pool_unbind

   ! ------------------------------------------------------------------
   ! face kernel
   ! ------------------------------------------------------------------

   pure subroutine remap_slot_moments(x1, x2, x3, y1, y2, y3, mcv, mxv, myv, m1s, mxs, mys, mxx, mxy, myy)
      !! The six mass moments `<m>, <m x>, <m y>, <m x^2>, <m x y>, <m y^2>` of the triangle `(x, y)` for the
      !! mass profile `mcv + mxv x + myv y` by the four-point rule (weights `-9/16`, `25/48` x 3 at the centroid
      !! and 2/5 of the way to the vertices), as MEANS over the triangle.
      !$omp declare target
      real(wp), intent(in) :: x1, x2, x3, y1, y2, y3, mcv, mxv, myv
      real(wp), intent(out) :: m1s, mxs, mys, mxx, mxy, myy
      real(wp) :: cx, cy, qx1, qx2, qx3, qy1, qy2, qy3, m0, m1, m2, m3, w0, w1, w2, w3

      cx = (x1 + x2 + x3)/3.0_wp
      cy = (y1 + y2 + y3)/3.0_wp
      qx1 = REMAP_QUAD_FRAC*x1 + (1.0_wp - REMAP_QUAD_FRAC)*cx
      qx2 = REMAP_QUAD_FRAC*x2 + (1.0_wp - REMAP_QUAD_FRAC)*cx
      qx3 = REMAP_QUAD_FRAC*x3 + (1.0_wp - REMAP_QUAD_FRAC)*cx
      qy1 = REMAP_QUAD_FRAC*y1 + (1.0_wp - REMAP_QUAD_FRAC)*cy
      qy2 = REMAP_QUAD_FRAC*y2 + (1.0_wp - REMAP_QUAD_FRAC)*cy
      qy3 = REMAP_QUAD_FRAC*y3 + (1.0_wp - REMAP_QUAD_FRAC)*cy
      m0 = REMAP_QUAD_W0*(mcv + cx*mxv + cy*myv)
      m1 = REMAP_QUAD_W1*(mcv + qx1*mxv + qy1*myv)
      m2 = REMAP_QUAD_W1*(mcv + qx2*mxv + qy2*myv)
      m3 = REMAP_QUAD_W1*(mcv + qx3*mxv + qy3*myv)
      m1s = ((m0 + m1) + m2) + m3
      w0 = m0*cx
      w1 = m1*qx1
      w2 = m2*qx2
      w3 = m3*qx3
      mxs = ((w0 + w1) + w2) + w3
      mxx = ((w0*cx + w1*qx1) + w2*qx2) + w3*qx3
      mxy = ((w0*cy + w1*qy1) + w2*qy2) + w3*qy3
      w0 = m0*cy
      w1 = m1*qy1
      w2 = m2*qy2
      w3 = m3*qy3
      mys = ((w0 + w1) + w2) + w3
      myy = ((w0*cy + w1*qy1) + w2*qy2) + w3*qy3
   end subroutine remap_slot_moments

   pure subroutine remap_face_flux(i, j, n, b, nx, ny, ncat, ntrace, nb, puny, tracer_type, depend, src, xp, yp, area, &
                                   aim, mx, my, tc, tx, ty, mflx, mtflx)
      !! Flux of category `n` (batch slot `b`) through the edge `(i, j)` of ONE
      !! direction: the integrals over its triangle slots (slot outer loop, every
      !! tracer inside it), accumulated in slot order into `mflx(i,j,b)` and (for `n >= 1`) `mtflx(i,j,nt,b)`.  Writes
      !! nothing else.  Indices are passed BY VALUE (nvfortran `do concurrent`
      !! index by-reference bug).
      !$omp declare target
      integer, value :: i, j, b
      integer, intent(in) :: n
      integer, intent(in) :: nx, ny, ncat, ntrace, nb
      real(wp), intent(in) :: puny
      integer, intent(in) :: tracer_type(ntrace), depend(ntrace)
      integer(int8), intent(in) :: src(nx, ny, REMAP_NSLOT)
      real(wp), intent(in) :: xp(nx, ny, 3, REMAP_NSLOT), yp(nx, ny, 3, REMAP_NSLOT), area(nx, ny, REMAP_NSLOT)
      real(wp), intent(in) :: aim(nx, ny, 0:ncat), mx(nx, ny, nb), my(nx, ny, nb)
      real(wp), intent(in) :: tc(nx, ny, ntrace, nb), tx(nx, ny, ntrace, nb), ty(nx, ny, ntrace, nb)
      real(wp), intent(inout) :: mflx(nx, ny, nb), mtflx(nx, ny, ntrace, nb)
      integer :: s, nt, p, i2, j2, ig, ngrp, nt0, g
      real(wp) :: ar, m1s, mxs, mys, mxx, mxy, myy, mcv, mxv, myv
      real(wp) :: tcv, txv, tyv, tcp, txp, typ, mtp, mtxp, mtyp, mt, fm
      real(wp) :: acc(REMAP_TGROUP)

      ! TRACER GROUPS of `REMAP_TGROUP`: inside a group the slots are the outer loop (the six mass moments of a
      ! slot live only inside its pass, the group's fluxes accumulate in `REMAP_TGROUP` scalars-in-registers
      ! from 0 in slot order 1..6, the same sum order as a tracer-outer loop), and the group is stored once.
      ! The mass flux is formed in the first group.  (A slot-outer loop over ALL tracers would
      ! read-modify-write `mtflx` per slot and tracer, and a tracer-outer loop needs the moments of all
      ! slots at once, 255 registers.)
      fm = 0.0_wp
      ngrp = 1
      if (n >= 1) ngrp = (ntrace + REMAP_TGROUP - 1)/REMAP_TGROUP
      !$acc loop seq
      do ig = 1, ngrp
         nt0 = (ig - 1)*REMAP_TGROUP
         acc = 0.0_wp
         !$acc loop seq
         do s = 1, REMAP_NSLOT
            if (src(i, j, s) == 0_int8) cycle
            i2 = i + remap_src_di(src(i, j, s))
            j2 = j + remap_src_dj(src(i, j, s))
            ar = area(i, j, s)
            mcv = aim(i2, j2, n)
            mxv = mx(i2, j2, b)
            myv = my(i2, j2, b)
            ! the centre value is the area where it exceeds `puny` and 0 otherwise (`mc`), and the gradients are
            ! read through it: a cell with `mc = 0` has none.  The reconstruction buffers hold the batch's
            ! categories only: batch slot `b`
            if (.not. (mcv > puny)) then
               mcv = 0.0_wp
               mxv = 0.0_wp
               myv = 0.0_wp
            end if
            call remap_slot_moments(xp(i, j, 1, s), xp(i, j, 2, s), xp(i, j, 3, s), yp(i, j, 1, s), yp(i, j, 2, s), &
                                    yp(i, j, 3, s), mcv, mxv, myv, m1s, mxs, mys, mxx, mxy, myy)
            if (ig == 1) fm = fm + ar*m1s
            if (n >= 1) then
               !$acc loop seq
               do g = 1, REMAP_TGROUP
                  nt = nt0 + g
                  if (nt > ntrace) exit
                  tcv = tc(i2, j2, nt, b)
                  txv = tx(i2, j2, nt, b)
                  tyv = ty(i2, j2, nt, b)
                  if (tracer_type(nt) == 1) then
                     mt = m1s*tcv + mxs*txv + mys*tyv
                  else
                     p = depend(nt)
                     tcp = tc(i2, j2, p, b)
                     txp = tx(i2, j2, p, b)
                     typ = ty(i2, j2, p, b)
                     mtp = m1s*tcp + mxs*txp + mys*typ
                     mtxp = mxs*tcp + mxx*txp + mxy*typ
                     mtyp = mys*tcp + mxy*txp + myy*typ
                     mt = mtp*tcv + mtxp*txv + mtyp*tyv
                  end if
                  acc(g) = acc(g) + ar*mt
               end do
            end if
         end do
         if (n >= 1) then
            !$acc loop seq
            do g = 1, REMAP_TGROUP
               nt = nt0 + g
               if (nt > ntrace) exit
               mtflx(i, j, nt, b) = acc(g)
            end do
         end if
      end do
      mflx(i, j, b) = fm
   end subroutine remap_face_flux

   subroutine remap_flux_east_impl(nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi, puny, tracer_type, depend, src, xp, yp, &
                                   area, aim, mx, my, tc, tx, ty, mflx, mtflx)
      !! East-edge fluxes of the categories `nlo..nhi` over `E(is-1:ie, js:je)`:
      !! ONE `do concurrent` over `(b, j, i)`, the triangle and tracer loops inside.
      integer, intent(in) :: nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi
      real(wp), intent(in) :: puny
      integer, intent(in) :: tracer_type(ntrace), depend(ntrace)
      integer(int8), intent(in) :: src(nx, ny, REMAP_NSLOT)
      real(wp), intent(in) :: xp(nx, ny, 3, REMAP_NSLOT), yp(nx, ny, 3, REMAP_NSLOT), area(nx, ny, REMAP_NSLOT)
      real(wp), intent(in) :: aim(nx, ny, 0:ncat), mx(nx, ny, nb), my(nx, ny, nb)
      real(wp), intent(in) :: tc(nx, ny, ntrace, nb), tx(nx, ny, ntrace, nb), ty(nx, ny, ntrace, nb)
      real(wp), intent(inout) :: mflx(nx, ny, nb), mtflx(nx, ny, ntrace, nb)
      integer :: i, j, b

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(b=1:nhi - nlo + 1, j=js:je, i=is - 1:ie)
         call remap_face_flux(i, j, nlo + b - 1, b, nx, ny, ncat, ntrace, nb, puny, tracer_type, depend, src, xp, yp, area, &
                              aim, mx, my, tc, tx, ty, mflx, mtflx)
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine remap_flux_east_impl

   subroutine remap_flux_north_impl(nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi, puny, tracer_type, depend, src, xp, yp, &
                                    area, aim, mx, my, tc, tx, ty, mflx, mtflx)
      !! North-edge fluxes over `N(is:ie, js-1:je)` (see `remap_flux_east_impl`).
      integer, intent(in) :: nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi
      real(wp), intent(in) :: puny
      integer, intent(in) :: tracer_type(ntrace), depend(ntrace)
      integer(int8), intent(in) :: src(nx, ny, REMAP_NSLOT)
      real(wp), intent(in) :: xp(nx, ny, 3, REMAP_NSLOT), yp(nx, ny, 3, REMAP_NSLOT), area(nx, ny, REMAP_NSLOT)
      real(wp), intent(in) :: aim(nx, ny, 0:ncat), mx(nx, ny, nb), my(nx, ny, nb)
      real(wp), intent(in) :: tc(nx, ny, ntrace, nb), tx(nx, ny, ntrace, nb), ty(nx, ny, ntrace, nb)
      real(wp), intent(inout) :: mflx(nx, ny, nb), mtflx(nx, ny, ntrace, nb)
      integer :: i, j, b

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(b=1:nhi - nlo + 1, j=js - 1:je, i=is:ie)
         call remap_face_flux(i, j, nlo + b - 1, b, nx, ny, ncat, ntrace, nb, puny, tracer_type, depend, src, xp, yp, area, &
                              aim, mx, my, tc, tx, ty, mflx, mtflx)
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine remap_flux_north_impl

   ! ------------------------------------------------------------------
   ! update kernel
   ! ------------------------------------------------------------------

   subroutine remap_update_impl(nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi, puny, tracer_type, depend, tarea, &
                                aim, trm, mflx_e, mflx_n, mtflx_e, mtflx_n, aimo, trmo, nbad, nneg)
      !! New area and tracers of the categories `nlo..nhi` on the owned cells
      !! (one `do concurrent` over `(b, j, i)`; the tracer loop is sequential
      !! inside, in hierarchy order: a dependent reads its parent's NEW value
      !! from the output it has just written).  See the module docstring.
      integer, intent(in) :: nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi
      real(wp), intent(in) :: puny
      integer, intent(in) :: tracer_type(ntrace), depend(ntrace)
      real(wp), intent(in) :: tarea(nx, ny)
      real(wp), intent(in) :: aim(nx, ny, 0:ncat), trm(nx, ny, ntrace, ncat)
      real(wp), intent(in) :: mflx_e(nx, ny, nb), mflx_n(nx, ny, nb), mtflx_e(nx, ny, ntrace, nb), mtflx_n(nx, ny, ntrace, nb)
      real(wp), intent(inout) :: aimo(nx, ny, 0:ncat), trmo(nx, ny, ntrace, ncat)
      integer, intent(out) :: nbad, nneg
      integer :: i, j, b, n, nt, p
      real(wp) :: mm0, dm, tar, rt, mnew, tm0, wt, tnew, tp0, tpn

      nbad = 0
      nneg = 0
      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(b=1:nhi - nlo + 1, j=js:je, i=is:ie) local(n, nt, p, mm0, dm, tar, rt, mnew, tm0, wt, tnew, tp0, tpn) &
         reduce(+:nbad, nneg)
         n = nlo + b - 1
         mm0 = aim(i, j, n)
         dm = ((mflx_e(i, j, b) - mflx_e(i - 1, j, b)) + mflx_n(i, j, b)) - mflx_n(i, j - 1, b)
         tar = tarea(i, j)
         rt = 0.0_wp
         if (tar > 0.0_wp) rt = 1.0_wp/tar
         mnew = mm0 - dm*rt
         if (.not. ieee_is_finite(mnew)) nbad = nbad + 1
         if (mnew < -puny) then
            nneg = nneg + 1
         else if (mnew < 0.0_wp) then
            mnew = 0.0_wp
         end if
         aimo(i, j, n) = mnew
         if (n >= 1) then
            !$acc loop seq
            do nt = 1, ntrace
               tm0 = trm(i, j, nt, n)
               wt = ((mtflx_e(i, j, nt, b) - mtflx_e(i - 1, j, nt, b)) + mtflx_n(i, j, nt, b)) - mtflx_n(i, j - 1, nt, b)
               tnew = 0.0_wp
               if (mnew > 0.0_wp) then
                  if (tracer_type(nt) == 1) then
                     if (wt == 0.0_wp .and. dm == 0.0_wp) then
                        tnew = tm0
                     else
                        tnew = (mm0*tm0 - wt*rt)/mnew
                     end if
                  else
                     p = depend(nt)
                     tp0 = trm(i, j, p, n)
                     tpn = trmo(i, j, p, n)
                     if (wt == 0.0_wp .and. dm == 0.0_wp .and. tpn == tp0) then
                        tnew = tm0
                     else if (abs(tpn) > 0.0_wp) then
                        tnew = ((mm0*tp0)*tm0 - wt*rt)/(mnew*tpn)
                     end if
                  end if
               end if
               trmo(i, j, nt, n) = tnew
               if (.not. ieee_is_finite(tnew)) nbad = nbad + 1
            end do
         end if
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine remap_update_impl

   pure subroutine remap_ledger_cell(i, j, n, b, nx, ny, ncat, ntrace, nb, nq1, nq2, nqs, puny, tracer_type, depend, &
                                     tarea, aim, trm, mflx_e, mflx_n, mtflx_e, mtflx_n, &
                                     nclip, clip_area, d_vi, d_vs, d_ei, d_es)
      !! What the guards of `remap_update_impl` create or drop in category `n` (batch slot `b`) of cell `(i, j)`:
      !! `nclip` (1 if the new area fell in `[-puny, 0)` and was set to 0), the area created, and the content
      !! (volumes, ice enthalpy `nq1..nq2`, snow enthalpy `nqs`) left where the new area or a type-2 parent is 0,
      !! times cell area. Ice enthalpy is `sum_k q_k V/nilyr` (the ledger's energy frame); snow is the one tracer
      !! `nqs` (`nslyr = 1`; more would need `1/nslyr`, and transport refuses them), shifted by `rhos Lfresh`.
      !! One statement of the arithmetic, shared by `remap_ledger_impl` and `remap_ledger_cells_impl`.
      !$omp declare target
      integer, value :: i, j, b
      integer, intent(in) :: n
      integer, intent(in) :: nx, ny, ncat, ntrace, nb, nq1, nq2, nqs
      real(wp), intent(in) :: puny
      integer, intent(in) :: tracer_type(ntrace), depend(ntrace)
      real(wp), intent(in) :: tarea(nx, ny)
      real(wp), intent(in) :: aim(nx, ny, 0:ncat), trm(nx, ny, ntrace, ncat)
      real(wp), intent(in) :: mflx_e(nx, ny, nb), mflx_n(nx, ny, nb), mtflx_e(nx, ny, ntrace, nb), mtflx_n(nx, ny, ntrace, nb)
      integer, intent(out) :: nclip
      real(wp), intent(out) :: clip_area, d_vi, d_vs, d_ei, d_es
      integer :: nt, p
      real(wp) :: mm0, dm, tar, rt, mnew, wt, wtp, res, tpn, tp0

      nclip = 0
      clip_area = 0.0_wp
      d_vi = 0.0_wp
      d_vs = 0.0_wp
      d_ei = 0.0_wp
      d_es = 0.0_wp
      mm0 = aim(i, j, n)
      dm = ((mflx_e(i, j, b) - mflx_e(i - 1, j, b)) + mflx_n(i, j, b)) - mflx_n(i, j - 1, b)
      tar = tarea(i, j)
      rt = 0.0_wp
      if (tar > 0.0_wp) rt = 1.0_wp/tar
      mnew = mm0 - dm*rt
      if (mnew < 0.0_wp .and. mnew >= -puny) then
         nclip = 1
         clip_area = -mnew*tar
      end if
      if (n < 1) return
      do nt = 1, ntrace
         if (.not. (nt == 1 .or. nt == 2 .or. (nt >= nq1 .and. nt <= nq2) .or. nt == nqs)) cycle
         wt = ((mtflx_e(i, j, nt, b) - mtflx_e(i - 1, j, nt, b)) + mtflx_n(i, j, nt, b)) - mtflx_n(i, j - 1, nt, b)
         res = 0.0_wp
         if (.not. (mnew > 0.0_wp)) then
            if (tracer_type(nt) == 1) then
               res = mm0*trm(i, j, nt, n) - wt*rt
            else
               p = depend(nt)
               res = (mm0*trm(i, j, p, n))*trm(i, j, nt, n) - wt*rt
            end if
         else if (tracer_type(nt) /= 1) then
            p = depend(nt)
            tp0 = trm(i, j, p, n)
            wtp = ((mtflx_e(i, j, p, b) - mtflx_e(i - 1, j, p, b)) + mtflx_n(i, j, p, b)) - mtflx_n(i, j - 1, p, b)
            tpn = (mm0*tp0 - wtp*rt)/mnew
            if (tpn == 0.0_wp .and. tp0 /= 0.0_wp) then
               res = (mm0*tp0)*trm(i, j, nt, n) - wt*rt
            end if
         end if
         if (nt == 1) then
            d_vi = d_vi + res*tar
         else if (nt == 2) then
            d_vs = d_vs + res*tar
         else if (nt == nqs) then
            d_es = d_es + res*tar
         else
            d_ei = d_ei + (res*tar)/real(nq2 - nq1 + 1, wp)
         end if
      end do
   end subroutine remap_ledger_cell

   subroutine remap_ledger_impl(nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi, puny, tracer_type, depend, &
                                nq1, nq2, nqs, tarea, aim, trm, mflx_e, mflx_n, mtflx_e, mtflx_n, &
                                nclip, clip_area, d_vi, d_vs, d_ei, d_es)
      !! What the guards of `remap_update_impl` create or drop on the owned cells of the categories
      !! `nlo..nhi` (`remap_ledger_cell`), summed: one `do concurrent` with six `reduce(+)` accumulators.  A
      !! plain-FP sum over THIS rank's cells (round-off accurate, neither order- nor decomposition-reproducible):
      !! the per-step record of `remap_ledger_t`; the conservation ledger uses the per-cell record
      !! (`remap_ledger_cells_impl`) with the EFP sums instead.
      integer, intent(in) :: nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi, nq1, nq2, nqs
      real(wp), intent(in) :: puny
      integer, intent(in) :: tracer_type(ntrace), depend(ntrace)
      real(wp), intent(in) :: tarea(nx, ny)
      real(wp), intent(in) :: aim(nx, ny, 0:ncat), trm(nx, ny, ntrace, ncat)
      real(wp), intent(in) :: mflx_e(nx, ny, nb), mflx_n(nx, ny, nb), mtflx_e(nx, ny, ntrace, nb), mtflx_n(nx, ny, ntrace, nb)
      integer, intent(out) :: nclip
      real(wp), intent(out) :: clip_area, d_vi, d_vs, d_ei, d_es
      integer :: i, j, b, n, c1
      real(wp) :: c2, c3, c4, c5, c6

      nclip = 0
      clip_area = 0.0_wp
      d_vi = 0.0_wp
      d_vs = 0.0_wp
      d_ei = 0.0_wp
      d_es = 0.0_wp
      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(b=1:nhi - nlo + 1, j=js:je, i=is:ie) local(n, c1, c2, c3, c4, c5, c6) &
         reduce(+:nclip, clip_area, d_vi, d_vs, d_ei, d_es)
         n = nlo + b - 1
         call remap_ledger_cell(i, j, n, b, nx, ny, ncat, ntrace, nb, nq1, nq2, nqs, puny, tracer_type, depend, &
                                tarea, aim, trm, mflx_e, mflx_n, mtflx_e, mtflx_n, c1, c2, c3, c4, c5, c6)
         nclip = nclip + c1
         clip_area = clip_area + c2
         d_vi = d_vi + c3
         d_vs = d_vs + c4
         d_ei = d_ei + c5
         d_es = d_es + c6
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine remap_ledger_impl

   subroutine remap_clip_reset(fw)
      !! Zero the per-cell clip record at the start of a transport step (no-op without the ledger), so a step that
      !! returns before the remap leaves a ZERO record, never the previous step's.
      type(remap_flux_workspace_t), intent(inout) :: fw

      if (allocated(fw%clip)) call clip_zero(fw%nx, fw%ny, fw%clip)
   end subroutine remap_clip_reset

   subroutine clip_zero(nx, ny, clip)
      !! Zero the per-cell clip record (one launch).
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: clip(nx, ny, REMAP_NCLIP)
      integer :: i, j, q

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(q=1:REMAP_NCLIP, j=1:ny, i=1:nx)
         clip(i, j, q) = 0.0_wp
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine clip_zero

   subroutine remap_ledger_cells_impl(nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi, puny, tracer_type, depend, &
                                      nq1, nq2, nqs, tarea, aim, trm, mflx_e, mflx_n, mtflx_e, mtflx_n, clip)
      !! The per-cell record behind the conservation ledger: ADDS, for every owned cell, what the guards created or
      !! dropped in the categories `nlo..nhi` (`remap_ledger_cell`) to `clip(i, j, 1:6)` (clipped count, area
      !! created, ice and snow volume, ice and snow enthalpy dropped).  One `do concurrent` over the cells, the
      !! batch's categories in a sequential inner loop (a cell is written by one thread: no race, no atomics), so a
      !! cell's value does not depend on the decomposition.  The caller zeroes `clip` before the first batch.
      integer, intent(in) :: nx, ny, ncat, ntrace, nb, is, ie, js, je, nlo, nhi, nq1, nq2, nqs
      real(wp), intent(in) :: puny
      integer, intent(in) :: tracer_type(ntrace), depend(ntrace)
      real(wp), intent(in) :: tarea(nx, ny)
      real(wp), intent(in) :: aim(nx, ny, 0:ncat), trm(nx, ny, ntrace, ncat)
      real(wp), intent(in) :: mflx_e(nx, ny, nb), mflx_n(nx, ny, nb), mtflx_e(nx, ny, ntrace, nb), mtflx_n(nx, ny, ntrace, nb)
      real(wp), intent(inout) :: clip(nx, ny, REMAP_NCLIP)
      integer :: i, j, b, n, c1
      real(wp) :: c2, c3, c4, c5, c6, s1, s2, s3, s4, s5, s6

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(j=js:je, i=is:ie) local(b, n, c1, c2, c3, c4, c5, c6, s1, s2, s3, s4, s5, s6)
         s1 = 0.0_wp
         s2 = 0.0_wp
         s3 = 0.0_wp
         s4 = 0.0_wp
         s5 = 0.0_wp
         s6 = 0.0_wp
         !$acc loop seq
         do b = 1, nhi - nlo + 1
            n = nlo + b - 1
            call remap_ledger_cell(i, j, n, b, nx, ny, ncat, ntrace, nb, nq1, nq2, nqs, puny, tracer_type, depend, &
                                   tarea, aim, trm, mflx_e, mflx_n, mtflx_e, mtflx_n, c1, c2, c3, c4, c5, c6)
            s1 = s1 + real(c1, wp)
            s2 = s2 + c2
            s3 = s3 + c3
            s4 = s4 + c4
            s5 = s5 + c5
            s6 = s6 + c6
         end do
         clip(i, j, 1) = clip(i, j, 1) + s1
         clip(i, j, 2) = clip(i, j, 2) + s2
         clip(i, j, 3) = clip(i, j, 3) + s3
         clip(i, j, 4) = clip(i, j, 4) + s4
         clip(i, j, 5) = clip(i, j, 5) + s5
         clip(i, j, 6) = clip(i, j, 6) + s6
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine remap_ledger_cells_impl

   subroutine remap_edge_cells_impl(nx, ny, ntrace, nbatch, b0, b1, i0, i1, j0, j1, di, dj, sgn, nq1, nq2, nqs, mflx, clip)
      !! The content crossing one open edge in the flux slots `b0:b1` of a batch, ADDED to planes 7..10 of its edge cells
      !! `i0:i1, j0:j1` (one column or one row). `mflx` is the tracer flux array of that direction, read at the
      !! face `(i - di, j - dj)`; `sgn = +1` where a positive flux leaves the domain (east, north), else `-1`.
      !! Contents as `remap_ledger_cell`.
      integer, intent(in) :: nx, ny, ntrace, nbatch, b0, b1, i0, i1, j0, j1, di, dj, nq1, nq2, nqs
      real(wp), intent(in) :: sgn
      real(wp), intent(in) :: mflx(nx, ny, ntrace, nbatch)
      real(wp), intent(inout) :: clip(nx, ny, REMAP_NCLIP)
      integer :: i, j, b, nt
      real(wp) :: vi, vs, ei, es

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(j=j0:j1, i=i0:i1) local(b, nt, vi, vs, ei, es)
         vi = 0.0_wp
         vs = 0.0_wp
         ei = 0.0_wp
         es = 0.0_wp
         !$acc loop seq
         do b = b0, b1
            vi = vi + mflx(i - di, j - dj, 1, b)
            vs = vs + mflx(i - di, j - dj, 2, b)
            !$acc loop seq
            do nt = nq1, nq2
               ei = ei + mflx(i - di, j - dj, nt, b)/real(nq2 - nq1 + 1, wp)
            end do
            es = es + mflx(i - di, j - dj, nqs, b)
         end do
         clip(i, j, 7) = clip(i, j, 7) + sgn*vi
         clip(i, j, 8) = clip(i, j, 8) + sgn*vs
         clip(i, j, 9) = clip(i, j, 9) + sgn*ei
         clip(i, j, 10) = clip(i, j, 10) + sgn*es
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine remap_edge_cells_impl

   subroutine remap_edge_cells(sm, ws, fw, is, ie, js, je, nlo, nhi)
      !! `remap_edge_cells_impl` on each open edge this rank owns, for the categories `nlo..nhi` (host shim).
      !! Slot 1 of a batch that starts at category 0 is the open water, which has no tracer flux.
      type(transport_seam_t), intent(in) :: sm
      type(transport_workspace_t), intent(in) :: ws
      type(remap_flux_workspace_t), intent(inout) :: fw
      integer, intent(in) :: is, ie, js, je, nlo, nhi
      integer :: nqs, b0, b1

      b0 = merge(2, 1, nlo == 0)
      b1 = nhi - nlo + 1
      nqs = ws%tab%nt_qsno + 2
      if (sm%open_w) call remap_edge_cells_impl(ws%nx, ws%ny, ws%ntrace, fw%nbatch, b0, b1, is, is, js, je, 1, 0, -1.0_wp, &
                                                4, nqs - 1, nqs, fw%mtflx_e, fw%clip)
      if (sm%open_e) call remap_edge_cells_impl(ws%nx, ws%ny, ws%ntrace, fw%nbatch, b0, b1, ie, ie, js, je, 0, 0, 1.0_wp, &
                                                4, nqs - 1, nqs, fw%mtflx_e, fw%clip)
      if (sm%open_s) call remap_edge_cells_impl(ws%nx, ws%ny, ws%ntrace, fw%nbatch, b0, b1, is, ie, js, js, 0, 1, -1.0_wp, &
                                                4, nqs - 1, nqs, fw%mtflx_n, fw%clip)
      if (sm%open_n) call remap_edge_cells_impl(ws%nx, ws%ny, ws%ntrace, fw%nbatch, b0, b1, is, ie, je, je, 0, 0, 1.0_wp, &
                                                4, nqs - 1, nqs, fw%mtflx_n, fw%clip)
   end subroutine remap_edge_cells

   ! ------------------------------------------------------------------
   ! geometry error word
   ! ------------------------------------------------------------------

   subroutine remap_geometry_errors_impl(nx, ny, is, ie, js, je, gerr, ice_err, ncfl, nnonfinite, nconserv)
      !! Fold the geometry's error word `gerr` into the cell error word
      !! `ice_err` over `is:ie, js:je`, count the cells carrying each fatal
      !! bit (`ICE_ERR_TRANSPORT_CFL`, `ICE_ERR_NONFINITE`,
      !! `ICE_ERR_TRANSPORT_CONSERV`) and reset `gerr` to zero (the invariant
      !! the geometry relies on).  ONE `do concurrent`, three `reduce(+)`
      !! accumulators.
      integer, intent(in) :: nx, ny, is, ie, js, je
      integer(int32), intent(inout) :: gerr(nx, ny), ice_err(nx, ny)
      integer, intent(out) :: ncfl, nnonfinite, nconserv
      integer :: i, j
      integer(int32) :: e

      ncfl = 0
      nnonfinite = 0
      nconserv = 0
      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(j=js:je, i=is:ie) local(e) reduce(+:ncfl, nnonfinite, nconserv)
         e = gerr(i, j)
         if (e /= 0_int32) then
            if (iand(e, ICE_ERR_TRANSPORT_CFL) /= 0_int32) ncfl = ncfl + 1
            if (iand(e, ICE_ERR_NONFINITE) /= 0_int32) nnonfinite = nnonfinite + 1
            if (iand(e, ICE_ERR_TRANSPORT_CONSERV) /= 0_int32) nconserv = nconserv + 1
            ice_err(i, j) = ior(ice_err(i, j), e)
            gerr(i, j) = 0_int32
         end if
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine remap_geometry_errors_impl

   ! ------------------------------------------------------------------
   ! host shims
   ! ------------------------------------------------------------------

   subroutine remap_flux_integrals(ws, gw, rb, fw, is, ie, js, je, nlo, nhi, puny)
      !! Fluxes of the categories `nlo..nhi` (`nhi - nlo + 1 <= fw%nbatch`) into
      !! `fw` (two launches).  `ws` supplies the tracer table; geometry and
      !! reconstruction must be current.  Everything device-present.
      type(transport_workspace_t), intent(in) :: ws
      type(remap_geom_workspace_t), intent(in) :: gw
      type(remap_recon_batch_t), intent(in) :: rb
      type(remap_flux_workspace_t), intent(inout) :: fw
      integer, intent(in) :: is, ie, js, je, nlo, nhi
      real(wp), intent(in) :: puny

      call remap_flux_east_impl(ws%nx, ws%ny, ws%ncat, ws%ntrace, fw%nbatch, is, ie, js, je, nlo, nhi, puny, &
                                ws%tab%tracer_type(1:ws%ntrace), ws%tab%depend(1:ws%ntrace), gw%src_e, gw%xp_e, gw%yp_e, &
                                gw%area_e, ws%aim, rb%mx, rb%my, rb%tc, rb%tx, rb%ty, fw%mflx_e, fw%mtflx_e)
      call remap_flux_north_impl(ws%nx, ws%ny, ws%ncat, ws%ntrace, fw%nbatch, is, ie, js, je, nlo, nhi, puny, &
                                 ws%tab%tracer_type(1:ws%ntrace), ws%tab%depend(1:ws%ntrace), gw%src_n, gw%xp_n, gw%yp_n, &
                                 gw%area_n, ws%aim, rb%mx, rb%my, rb%tc, rb%tx, rb%ty, fw%mflx_n, fw%mtflx_n)
   end subroutine remap_flux_integrals

   subroutine remap_update(ws, wso, fw, is, ie, js, je, nlo, nhi, puny, tarea, nbad, nneg)
      !! New fields of the categories `nlo..nhi` from the fluxes in `fw` into
      !! `wso` over the owned cells (one launch).
      type(transport_workspace_t), intent(in) :: ws
      type(transport_workspace_t), intent(inout) :: wso
      type(remap_flux_workspace_t), intent(in) :: fw
      integer, intent(in) :: is, ie, js, je, nlo, nhi
      real(wp), intent(in) :: puny
      real(wp), intent(in) :: tarea(ws%nx, ws%ny)
      integer, intent(out) :: nbad, nneg

      call remap_update_impl(ws%nx, ws%ny, ws%ncat, ws%ntrace, fw%nbatch, is, ie, js, je, nlo, nhi, puny, &
                             ws%tab%tracer_type(1:ws%ntrace), ws%tab%depend(1:ws%ntrace), tarea, ws%aim, ws%trm, &
                             fw%mflx_e, fw%mflx_n, fw%mtflx_e, fw%mtflx_n, wso%aim, wso%trm, nbad, nneg)
   end subroutine remap_update

   subroutine remap_advect(ws, wso, gw, rb, fw, is, ie, js, je, dt, puny, u, v, dxU, dyU, HTE, HTN, tarea, earea, narea, &
                           epm, npm, uvm, hm, ice_err, nbad, nneg, ngeo, nrecon, nlaunch, ledger, cfg, seam)
      !! Advect the packed fields of `ws` into `wso` over owned cells `is:ie, js:je`: geometry (six launches and
      !! the error fold), the input check, then per category batch the fluxes, update and ledger. `cfg /= REMAP_CFG_OK`:
      !! nothing runs. `ngeo(1:3)` counts geometry cells raising `ICE_ERR_TRANSPORT_CFL`, `ICE_ERR_NONFINITE`,
      !! `ICE_ERR_TRANSPORT_CONSERV` on `is-1:ie, js-1:je` (also ORed into `ice_err`); any nonzero stops the run
      !! after the geometry. `nrecon` counts non-finite reconstruction reads: `wso` is untouched and the first owned
      !! cell is marked `ICE_ERR_NONFINITE`. `ledger` is `remap_ledger_t`; `nbad`, `nneg` as the upwind kernel.
      !! All arrays are device-present on offload builds.
      type(transport_workspace_t), intent(in) :: ws
      type(transport_workspace_t), intent(inout) :: wso
      type(remap_geom_workspace_t), intent(inout) :: gw
      type(remap_recon_batch_t), intent(inout) :: rb
      type(remap_flux_workspace_t), intent(inout) :: fw
      integer, intent(in) :: is, ie, js, je
      real(wp), intent(in) :: dt, puny
      real(wp), intent(in) :: u(ws%nx + 1, ws%ny), v(ws%nx, ws%ny + 1)
      real(wp), intent(in) :: dxU(ws%nx, ws%ny), dyU(ws%nx, ws%ny), HTE(ws%nx, ws%ny), HTN(ws%nx, ws%ny)
      real(wp), intent(in) :: tarea(ws%nx, ws%ny), earea(ws%nx, ws%ny), narea(ws%nx, ws%ny)
      real(wp), intent(in) :: epm(ws%nx, ws%ny), npm(ws%nx, ws%ny), uvm(ws%nx, ws%ny), hm(ws%nx, ws%ny)
      integer(int32), intent(inout) :: ice_err(ws%nx, ws%ny)
      integer, intent(out) :: nbad, nneg, nrecon, nlaunch, cfg
      integer, intent(out) :: ngeo(3)
      type(remap_ledger_t), intent(out) :: ledger
      type(transport_seam_t), intent(in), optional :: seam
         !! The decomposition (module `rdb_ice_transport_seam`; default one rank, no fold).  With it
         !! `ngeo`, `nrecon`, `nbad`, `nneg` and `cfg` are GLOBAL (the same on every rank, so a stop
         !! is a stop everywhere) and the fold-row fluxes of every batch are paired before the
         !! update; `ledger` stays the sum over this rank's owned cells.
      type(transport_seam_t) :: sm
      integer :: gv(NGV)
      integer :: lnc
      real(wp) :: lca, lvi, lvs, lei, les
      integer :: nlo, nhi, nbb, nnn, rcfg, i0, i1, j0, j1, nbe

      if (present(seam)) sm = seam
      nbad = 0
      nneg = 0
      ngeo = 0
      ledger = remap_ledger_t()
      nrecon = 0
      nlaunch = 0
      cfg = REMAP_CFG_OK
      ! configuration refusals: rank-local facts (tile shape, workspaces) that gate every later collective, so the verdict
      ! is taken over the ranks: one refusing tile refuses the step everywhere (a rank that only agrees gets WORKSPACE)
      if (.not. (ws%is_init .and. wso%is_init .and. gw%is_init .and. rb%is_init .and. fw%is_init)) then
         cfg = REMAP_CFG_WORKSPACE
      else if (ws%nx /= wso%nx .or. ws%ny /= wso%ny .or. ws%ncat /= wso%ncat .or. ws%ntrace /= wso%ntrace &
               .or. gw%nx /= ws%nx .or. gw%ny /= ws%ny .or. rb%nx /= ws%nx .or. rb%ny /= ws%ny &
               .or. rb%ncat /= ws%ncat .or. rb%ntrace /= ws%ntrace .or. rb%nbatch /= fw%nbatch .or. fw%nx /= ws%nx &
               .or. fw%ny /= ws%ny .or. fw%ncat /= ws%ncat .or. fw%ntrace /= ws%ntrace) then
         cfg = REMAP_CFG_WORKSPACE
      else if (.not. recon_table_ok(ws)) then
         cfg = REMAP_CFG_TABLE
      else if (is < 4 .or. js < 4 .or. ie > ws%nx - 3 .or. je > ws%ny - 3 .or. ie < is .or. je < js) then
         cfg = REMAP_CFG_RANGE
      end if
      gv(1) = merge(1, 0, cfg /= REMAP_CFG_OK)
      call seam_sum_one(sm, gv(1))
      if (gv(1) > 0) then
         if (cfg == REMAP_CFG_OK) cfg = REMAP_CFG_WORKSPACE
         return
      end if
      ! the batch is the same on every rank (the minimum of the local capacities, bound by the seam): the loop below and
      ! the fold pairing in it are collective per batch.  The batch and reconstruction buffers hold at least that many.
      nbe = fw%nbatch
      if (sm%nbatch > 0) nbe = min(nbe, sm%nbatch)

      ! geometry once; the error word is folded into the cell word and reset
      call remap_geometry(gw, is, ie, js, je, dt, 1, puny, u, v, dxU, dyU, HTE, HTN, earea, narea, epm, npm, uvm, fw%gerr)
      nlaunch = nlaunch + 6
      ! the windows the geometry writes: corners U(is-1:ie, js-1:je), east edges E(is-1:ie, js:je), north N(is:ie, js-1:je)
      i0 = is - 1
      i1 = ie
      j0 = js - 1
      j1 = je
      call remap_geometry_errors_impl(ws%nx, ws%ny, i0, i1, j0, j1, fw%gerr, ice_err, ngeo(1), ngeo(2), ngeo(3))
      nlaunch = nlaunch + 1
      call seam_sum_int(sm, 3, ngeo)
      if (any(ngeo > 0)) return

      ! the read ring of the reconstruction: finite values, a 0/1 land mask, the table and the range
      call remap_input_check(ws, is, ie, js, je, hm, nrecon, rcfg)
      nlaunch = nlaunch + 1
      ! decided on the global counts: a land mask or a table refused by one tile refuses the step everywhere
      gv(1) = nrecon
      gv(2) = merge(1, 0, rcfg == RECON_CFG_MASK)
      gv(3) = merge(1, 0, rcfg /= RECON_CFG_OK .and. rcfg /= RECON_CFG_MASK)
      call seam_sum_int(sm, 3, gv(1:3))
      nrecon = gv(1)
      if (gv(3) > 0) then
         select case (rcfg)
         case (RECON_CFG_TABLE)
            cfg = REMAP_CFG_TABLE
         case (RECON_CFG_RANGE)
            cfg = REMAP_CFG_RANGE
         case default
            cfg = REMAP_CFG_WORKSPACE
         end select
         return
      end if
      if (gv(2) > 0) then
         cfg = REMAP_CFG_MASK
         return
      end if
      if (nrecon > 0) return

      ! fluxes and update, a category batch at a time
      nlo = 0
      do while (nlo <= ws%ncat)
         nhi = min(ws%ncat, nlo + nbe - 1)
         ! the batch's reconstruction on the owned cells plus one ring (one launch)
         call remap_recon_batch(ws, rb, is - 1, ie + 1, js - 1, je + 1, nlo, nhi, puny, hm, rcfg)
         ! uniform by construction: nlo, nhi and nbe are the same on every rank and each rank's buffers hold nbe
         if (rcfg /= RECON_CFG_OK) then
            cfg = REMAP_CFG_WORKSPACE
            return
         end if
         call remap_flux_integrals(ws, gw, rb, fw, is, ie, js, je, nlo, nhi, puny)
         ! the fold seam: both sides of a duplicated fold-row face take ONE flux (no-op off the fold)
         call seam_pair_fold_flux(sm, ws%nx, ws%ny, is, ie, je, nhi - nlo + 1, ws%ntrace, fw%mflx_n, fw%mtflx_n)
         call remap_update(ws, wso, fw, is, ie, js, je, nlo, nhi, puny, tarea, nbb, nnn)
         nbad = nbad + nbb
         nneg = nneg + nnn
         call remap_ledger_impl(ws%nx, ws%ny, ws%ncat, ws%ntrace, fw%nbatch, is, ie, js, je, nlo, nhi, puny, &
                                ws%tab%tracer_type(1:ws%ntrace), ws%tab%depend(1:ws%ntrace), 4, ws%tab%nt_qsno + 1, &
                                ws%tab%nt_qsno + 2, tarea, ws%aim, ws%trm, fw%mflx_e, fw%mflx_n, fw%mtflx_e, fw%mtflx_n, &
                                lnc, lca, lvi, lvs, lei, les)
         ledger%n_clip = ledger%n_clip + lnc
         ledger%clip_area = ledger%clip_area + lca
         ledger%drop_vice = ledger%drop_vice + lvi
         ledger%drop_vsno = ledger%drop_vsno + lvs
         ledger%drop_eice = ledger%drop_eice + lei
         ledger%drop_esno = ledger%drop_esno + les
         if (allocated(fw%clip)) then
            call remap_ledger_cells_impl(ws%nx, ws%ny, ws%ncat, ws%ntrace, fw%nbatch, is, ie, js, je, nlo, nhi, puny, &
                                         ws%tab%tracer_type(1:ws%ntrace), ws%tab%depend(1:ws%ntrace), 4, &
                                         ws%tab%nt_qsno + 1, ws%tab%nt_qsno + 2, tarea, ws%aim, ws%trm, fw%mflx_e, &
                                         fw%mflx_n, fw%mtflx_e, fw%mtflx_n, fw%clip)
            call remap_edge_cells(sm, ws, fw, is, ie, js, je, nlo, nhi)
            nlaunch = nlaunch + 1
         end if
         nlaunch = nlaunch + 5
         nlo = nhi + 1
      end do
      gv(1) = nbad
      gv(2) = nneg
      call seam_sum_int(sm, 2, gv(1:2))
      nbad = gv(1)
      nneg = gv(2)
   end subroutine remap_advect

end module rdb_ice_remap_flux
