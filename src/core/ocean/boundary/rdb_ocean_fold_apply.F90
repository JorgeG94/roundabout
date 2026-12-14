!! State-level tripolar north-fold seam application for the ocean dyn-core.
module rdb_ocean_fold_apply
   !! Orchestration over the pure seam operators in `rdb_ocean_fold`: dereferences the state slots
   !! (outer-shim per-tracer loop) and calls the explicit-shape fold kernels.
   !!
   !! Ordering contract: periodic-x is wrapped FIRST, fold SECOND; every fold routine is called AFTER
   !! the matching periodic wrap so it reads the already cyclically-wrapped corner columns.
   !!
   !! Stagger map:
   !!   * h_layer, η, tracer c  → centre fold (copy, no sign flip)
   !!   * a true-vector pair held at centres (the ice's T-cell wind stress) → `ocean_fold_wrap_centre_vector_pair`
   !!     (centre fold, both components negated)
   !!   * u_face_x_layer, bt_ubt  → u-face fold (negate — true vector)
   !!   * v_face_y_layer, bt_vbt  → v-face fold (negate + on-row
   !!     antisymmetric projection of the fold line, storage row
   !!     nghost+ny_phys+1 — see the `rdb_ocean_fold` header)
   !!
   !! Every routine no-ops when `bc%north_fold` is .false. ⇒ non-tripolar
   !! runs stay bit-identical.  `bc%north_fold` is RANK-LOCAL: true only on
   !! the rank that owns the physical north edge (`has_north`), so on a
   !! north-south split the other ranks leave their north ghosts to the MPI
   !! exchange that precedes every call here (exchange → periodic wrap →
   !! fold).  See the `rdb_ocean_fold` header for the decomposition limits.
   !!
   !! ## px dispatch
   !!
   !! `px = 1` (`ocean_fold_is_distributed()` false): the local kernels,
   !! textually unchanged.  `px > 1`: every routine becomes ONE collective
   !! group of the owner-routed exchange (`rdb_ocean_fold_exchange`) over
   !! the north rank row — all its ranks have `north_fold` set and reach the
   !! same call — with the same fields, signs and fold-line projection.  The
   !! optional `device_resident` only matters on that path (host-side setup
   !! calls pass `.false.`, as for the halo primitives).
   use rdb_constants, only: wp
   use rdb_profiler, only: profiler_start, profiler_stop
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_fold, only: fold_north_centre, fold_north_u_face, &
                             fold_north_v_face, fold_north_corner
   use rdb_ocean_fold_exchange, only: ocean_fold_is_distributed, ocean_fold_begin, &
                                      ocean_fold_pack, ocean_fold_exchange, &
                                      ocean_fold_exchange_post, ocean_fold_exchange_wait, &
                                      ocean_fold_unpack, ocean_fold_end, &
                                      FOLD_STAG_T, FOLD_STAG_U, FOLD_STAG_V, &
                                      FOLD_STAG_CORNER
   implicit none
   private

   public :: ocean_fold_wrap_state
   public :: ocean_fold_wrap_centre_3d_state
   public :: ocean_fold_wrap_eta_2d
   public :: ocean_fold_wrap_time_means
   public :: ocean_fold_wrap_stress
   public :: ocean_fold_wrap_face_pair
   public :: ocean_fold_face_pair_begin, ocean_fold_face_pair_finish
   public :: ocean_fold_wrap_visc_rem
   public :: ocean_fold_wrap_centre_flat
   public :: ocean_fold_wrap_centre_vector_pair
   public :: ocean_fold_wrap_evp_stress

contains

   pure integer function n_tracers(ms) result(n)
      !! Registered tracers carrying an allocated `c`.
      type(multilayer_state_t), intent(in) :: ms
      integer :: it
      n = 0
      if (.not. allocated(ms%tracers)) return
      do it = 1, size(ms%tracers)
         if (allocated(ms%tracers(it)%c)) n = n + 1
      end do
   end function n_tracers

   subroutine ocean_fold_wrap_state(grid, bc, ms, device_resident)
      !! Fold the north seam of h_layer, u/v layer faces, and every
      !! registered tracer.  Call AFTER `ocean_periodic_wrap_state`.
      !! No-op when `bc%north_fold` is .false.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(multilayer_state_t), intent(inout) :: ms
      logical, intent(in), optional :: device_resident
         !! px > 1 only: `.false.` for host-side (pre-`enter_data`) calls.

      integer :: it
      integer :: nx, ny, nz, nx_phys, ny_phys, nghost

      if (.not. bc%north_fold) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nx_phys = grid%nx_phys
      ny_phys = grid%ny_phys
      nghost = grid%nghost

      if (ocean_fold_is_distributed()) then
         ! One group: h (T), u (u, −), v (v, −, + fold row), every c (T).
         call ocean_fold_begin((nghost + 1)*nz*(3 + n_tracers(ms)))
         call ocean_fold_pack(ms%h_layer, nx, ny, nz, FOLD_STAG_T, device_resident)
         call ocean_fold_pack(ms%u_face_x_layer, nx + 1, ny, nz, FOLD_STAG_U, device_resident)
         call ocean_fold_pack(ms%v_face_y_layer, nx, ny + 1, nz, FOLD_STAG_V, device_resident)
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               if (.not. allocated(ms%tracers(it)%c)) cycle
               call ocean_fold_pack(ms%tracers(it)%c, nx, ny, nz, FOLD_STAG_T, device_resident)
            end do
         end if
         call ocean_fold_exchange(device_resident)
         call ocean_fold_unpack(ms%h_layer, nx, ny, nz, FOLD_STAG_T, .false., device_resident)
         call ocean_fold_unpack(ms%u_face_x_layer, nx + 1, ny, nz, FOLD_STAG_U, .true., &
                                device_resident)
         call ocean_fold_unpack(ms%v_face_y_layer, nx, ny + 1, nz, FOLD_STAG_V, .true., &
                                device_resident)
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               if (.not. allocated(ms%tracers(it)%c)) cycle
               call ocean_fold_unpack(ms%tracers(it)%c, nx, ny, nz, FOLD_STAG_T, .false., &
                                      device_resident)
            end do
         end if
         call ocean_fold_end()
         return
      end if

      ! Centre (T): h_layer.
      call fold_north_centre(ms%h_layer, nx, ny, nz, &
                             nx_phys, ny_phys, nghost)
      ! u-face (Cu): negate.
      call fold_north_u_face(ms%u_face_x_layer, nx + 1, ny, nz, &
                             nx_phys, ny_phys, nghost)
      ! v-face (Cv): negate + on-row antisymmetric projection.
      call fold_north_v_face(ms%v_face_y_layer, nx, ny + 1, nz, &
                             nx_phys, ny_phys, nghost)

      ! Per-tracer loop OUTSIDE the DC kernels (outer-shim for array-of-DTs).
      if (allocated(ms%tracers)) then
         do it = 1, size(ms%tracers)
            if (.not. allocated(ms%tracers(it)%c)) cycle
            call fold_north_centre(ms%tracers(it)%c, nx, ny, nz, &
                                   nx_phys, ny_phys, nghost)
         end do
      end if
   end subroutine ocean_fold_wrap_state

   subroutine ocean_fold_wrap_centre_3d_state(grid, bc, ms, device_resident)
      !! Fold ONLY h_layer + tracers (centre fields) — the continuity
      !! mid-split site, which re-wraps the centre fields between the
      !! zonal and meridional Lie-split halves.  No-op when not folding.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(multilayer_state_t), intent(inout) :: ms
      logical, intent(in), optional :: device_resident
         !! px > 1 only: `.false.` for host-side calls.

      integer :: it
      integer :: nx, ny, nz, nx_phys, ny_phys, nghost

      if (.not. bc%north_fold) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nx_phys = grid%nx_phys
      ny_phys = grid%ny_phys
      nghost = grid%nghost

      if (ocean_fold_is_distributed()) then
         ! One group: h + every c (all T, copy).
         call ocean_fold_begin(nghost*nz*(1 + n_tracers(ms)))
         call ocean_fold_pack(ms%h_layer, nx, ny, nz, FOLD_STAG_T, device_resident)
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               if (.not. allocated(ms%tracers(it)%c)) cycle
               call ocean_fold_pack(ms%tracers(it)%c, nx, ny, nz, FOLD_STAG_T, device_resident)
            end do
         end if
         call ocean_fold_exchange(device_resident)
         call ocean_fold_unpack(ms%h_layer, nx, ny, nz, FOLD_STAG_T, .false., device_resident)
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               if (.not. allocated(ms%tracers(it)%c)) cycle
               call ocean_fold_unpack(ms%tracers(it)%c, nx, ny, nz, FOLD_STAG_T, .false., &
                                      device_resident)
            end do
         end if
         call ocean_fold_end()
         return
      end if

      call fold_north_centre(ms%h_layer, nx, ny, nz, &
                             nx_phys, ny_phys, nghost)
      if (allocated(ms%tracers)) then
         do it = 1, size(ms%tracers)
            if (.not. allocated(ms%tracers(it)%c)) cycle
            call fold_north_centre(ms%tracers(it)%c, nx, ny, nz, &
                                   nx_phys, ny_phys, nghost)
         end do
      end if
   end subroutine ocean_fold_wrap_centre_3d_state

   subroutine ocean_fold_wrap_eta_2d(grid, bc, eta, device_resident)
      !! Fold a 2D cell-centred η field (driver-level SSH wrap site).
      !! No-op when not folding.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: eta(:, :)
      logical, intent(in), optional :: device_resident
         !! px > 1 only: `.false.` for host-side calls.

      if (.not. bc%north_fold) return

      if (ocean_fold_is_distributed()) then
         call ocean_fold_begin(grid%nghost)
         call ocean_fold_pack(eta, grid%nx_total, grid%ny_total, FOLD_STAG_T, device_resident)
         call ocean_fold_exchange(device_resident)
         call ocean_fold_unpack(eta, grid%nx_total, grid%ny_total, FOLD_STAG_T, .false., &
                                device_resident)
         call ocean_fold_end()
         return
      end if

      call fold_north_centre(eta, grid%nx_total, grid%ny_total, &
                             grid%nx_phys, grid%ny_phys, grid%nghost)
   end subroutine ocean_fold_wrap_eta_2d

   subroutine ocean_fold_wrap_time_means(grid, bc, ms)
      !! Fold the `pred_corr` step time-means u_av (u, −), v_av (v, −, +
      !! fold-row projection) and h_av (T) — the stage-entry site that
      !! mirrors the prognostic fold for the Coriolis / viscosity inputs.
      !! Call after their periodic wrap.  No-op when not folding or when
      !! the means are not allocated (ssp_rk2).  Device-only: unlike the
      !! other dispatchers it takes no `device_resident` flag, because its
      !! production caller (`run_stage_split`) always runs on the mapped state.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(multilayer_state_t), intent(inout) :: ms

      integer :: nxu, nyu, nxv, nyv, nxh, nyh, nz

      if (.not. bc%north_fold) return
      if (.not. allocated(ms%u_av_layer)) return

      nxu = size(ms%u_av_layer, 1)
      nyu = size(ms%u_av_layer, 2)
      nxv = size(ms%v_av_layer, 1)
      nyv = size(ms%v_av_layer, 2)
      nxh = size(ms%h_av_layer, 1)
      nyh = size(ms%h_av_layer, 2)
      nz = size(ms%u_av_layer, 3)

      if (ocean_fold_is_distributed()) then
         call ocean_fold_begin(3*(grid%nghost + 1)*nz)
         call ocean_fold_pack(ms%u_av_layer, nxu, nyu, nz, FOLD_STAG_U)
         call ocean_fold_pack(ms%v_av_layer, nxv, nyv, nz, FOLD_STAG_V)
         call ocean_fold_pack(ms%h_av_layer, nxh, nyh, nz, FOLD_STAG_T)
         call ocean_fold_exchange()
         call ocean_fold_unpack(ms%u_av_layer, nxu, nyu, nz, FOLD_STAG_U, .true.)
         call ocean_fold_unpack(ms%v_av_layer, nxv, nyv, nz, FOLD_STAG_V, .true.)
         call ocean_fold_unpack(ms%h_av_layer, nxh, nyh, nz, FOLD_STAG_T, .false.)
         call ocean_fold_end()
         return
      end if

      call fold_north_u_face(ms%u_av_layer, nxu, nyu, nz, &
                             grid%nx_phys, grid%ny_phys, grid%nghost)
      call fold_north_v_face(ms%v_av_layer, nxv, nyv, nz, &
                             grid%nx_phys, grid%ny_phys, grid%nghost)
      call fold_north_centre(ms%h_av_layer, nxh, nyh, nz, &
                             grid%nx_phys, grid%ny_phys, grid%nghost)
   end subroutine ocean_fold_wrap_time_means

   subroutine ocean_fold_wrap_stress(grid, bc, tau_x, tau_y, device_resident)
      !! Fold the surface-stress pair: `tau_x` (u, −) and `tau_y` (v, − + fold-row projection), true vector
      !! components.  Call after the pair's exchange + periodic wrap.  No-op when not folding.  A
      !! one-line forwarder onto the general `ocean_fold_wrap_face_pair`; any Cu/Cv true-vector pair can
      !! call the general name directly.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: tau_x(grid%nx_total + 1, grid%ny_total)
         !! x-face stress (nx_total+1, ny_total).
      real(wp), intent(inout) :: tau_y(grid%nx_total, grid%ny_total + 1)
         !! y-face stress (nx_total, ny_total+1).
      logical, intent(in), optional :: device_resident
         !! px > 1 only: `.false.` for host-side calls.

      call ocean_fold_wrap_face_pair(grid, bc, tau_x, tau_y, device_resident)
   end subroutine ocean_fold_wrap_stress

   subroutine ocean_fold_wrap_face_pair(grid, bc, u, v, device_resident, negate)
      !! Fold a Cu/Cv true-vector pair across the north seam: `u` (x-face, −) and `v` (y-face, − + fold-row
      !! projection).  Call after the pair's exchange + periodic wrap.  No-op when not folding.  The EVP
      !! ice velocity (`ui`, `vi`) is the same Cu/Cv stagger as wind stress, so it rides the same px
      !! dispatch (including the px>1 distributed path).
      !!
      !! `negate=.false.` folds a SCALAR pair carried on the faces (a rate or a fraction, not a flux
      !! component) instead: the 180-degree fold still swaps which side of the seam a ghost value comes
      !! from, but the value keeps its sign and the duplicated fold-line DOF of `v` is forced equal, not
      !! opposite.  Default `.true.` (true vector) is bit-identical.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: u(grid%nx_total + 1, grid%ny_total)
         !! x-face field (nx_total+1, ny_total).
      real(wp), intent(inout) :: v(grid%nx_total, grid%ny_total + 1)
         !! y-face field (nx_total, ny_total+1).
      logical, intent(in), optional :: device_resident
         !! px > 1 only: `.false.` for host-side calls.
      logical, intent(in), optional :: negate
         !! `.true.` (default) = true-vector pair; `.false.` = scalar pair.

      integer :: nxt, nyt
      logical :: neg

      if (.not. bc%north_fold) return
      nxt = grid%nx_total
      nyt = grid%ny_total
      neg = .true.
      if (present(negate)) neg = negate

      if (ocean_fold_is_distributed()) then
         call profiler_start("facepair_fold_pack")
         call ocean_fold_begin(2*(grid%nghost + 1))
         call ocean_fold_pack(u, nxt + 1, nyt, FOLD_STAG_U, device_resident)
         call ocean_fold_pack(v, nxt, nyt + 1, FOLD_STAG_V, device_resident)
         call profiler_stop("facepair_fold_pack")
         call profiler_start("facepair_fold_mpi")
         call ocean_fold_exchange(device_resident)
         call profiler_stop("facepair_fold_mpi")
         call profiler_start("facepair_fold_unpack")
         call ocean_fold_unpack(u, nxt + 1, nyt, FOLD_STAG_U, neg, device_resident)
         call ocean_fold_unpack(v, nxt, nyt + 1, FOLD_STAG_V, neg, device_resident)
         call ocean_fold_end()
         call profiler_stop("facepair_fold_unpack")
         return
      end if

      call fold_north_u_face(u, nxt + 1, nyt, grid%nx_phys, grid%ny_phys, grid%nghost, negate=neg)
      call fold_north_v_face(v, nxt, nyt + 1, grid%nx_phys, grid%ny_phys, grid%nghost, negate=neg)
   end subroutine ocean_fold_wrap_face_pair

   subroutine ocean_fold_face_pair_begin(grid, bc, u, v, device_resident)
      !! Split form of `ocean_fold_wrap_face_pair`, first half: on the distributed fold (px > 1)
      !! open the group, pack `u` and `v` and POST the owner-routed messages without waiting, so the
      !! caller can run the pair's neighbour exchange while the fold messages are in flight.  The fold
      !! sends read only OWNED faces (the module header of `rdb_ocean_fold_exchange`), which the
      !! neighbour exchange never writes, and `ocean_fold_face_pair_finish` unpacks AFTER that exchange,
      !! so the result is bitwise the sequential exchange -> `ocean_fold_wrap_face_pair`.  No-op when
      !! not folding or when the fold is local (px = 1: `finish` runs the local kernels).
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: u(grid%nx_total + 1, grid%ny_total)
         !! x-face field (nx_total+1, ny_total).
      real(wp), intent(inout) :: v(grid%nx_total, grid%ny_total + 1)
         !! y-face field (nx_total, ny_total+1).
      logical, intent(in), optional :: device_resident
         !! `.false.` for host-side calls.
      integer :: nxt, nyt

      if (.not. bc%north_fold) return
      if (.not. ocean_fold_is_distributed()) return
      nxt = grid%nx_total
      nyt = grid%ny_total
      call profiler_start("facepair_fold_pack")
      call ocean_fold_begin(2*(grid%nghost + 1))
      call ocean_fold_pack(u, nxt + 1, nyt, FOLD_STAG_U, device_resident)
      call ocean_fold_pack(v, nxt, nyt + 1, FOLD_STAG_V, device_resident)
      call ocean_fold_exchange_post(device_resident)
      call profiler_stop("facepair_fold_pack")
   end subroutine ocean_fold_face_pair_begin

   subroutine ocean_fold_face_pair_finish(grid, bc, u, v, device_resident, negate)
      !! Second half (see `ocean_fold_face_pair_begin`): wait for the posted fold messages and unpack
      !! them, or run the local fold kernels when the fold is not distributed.  Call after the pair's
      !! neighbour exchange + periodic wrap, exactly where `ocean_fold_wrap_face_pair` was called.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: u(grid%nx_total + 1, grid%ny_total)
         !! x-face field (nx_total+1, ny_total).
      real(wp), intent(inout) :: v(grid%nx_total, grid%ny_total + 1)
         !! y-face field (nx_total, ny_total+1).
      logical, intent(in), optional :: device_resident
         !! `.false.` for host-side calls.
      logical, intent(in), optional :: negate
         !! `.true.` (default) = true-vector pair; `.false.` = scalar pair.
      integer :: nxt, nyt
      logical :: neg

      if (.not. bc%north_fold) return
      nxt = grid%nx_total
      nyt = grid%ny_total
      neg = .true.
      if (present(negate)) neg = negate
      if (ocean_fold_is_distributed()) then
         call profiler_start("facepair_fold_mpi")
         call ocean_fold_exchange_wait()
         call profiler_stop("facepair_fold_mpi")
         call profiler_start("facepair_fold_unpack")
         call ocean_fold_unpack(u, nxt + 1, nyt, FOLD_STAG_U, neg, device_resident)
         call ocean_fold_unpack(v, nxt, nyt + 1, FOLD_STAG_V, neg, device_resident)
         call ocean_fold_end()
         call profiler_stop("facepair_fold_unpack")
         return
      end if
      call fold_north_u_face(u, nxt + 1, nyt, grid%nx_phys, grid%ny_phys, grid%nghost, negate=neg)
      call fold_north_v_face(v, nxt, nyt + 1, grid%nx_phys, grid%ny_phys, grid%nghost, negate=neg)
   end subroutine ocean_fold_face_pair_finish

   subroutine ocean_fold_wrap_visc_rem(grid, bc, visc_rem_u, visc_rem_v, device_resident)
      !! Fold the viscous-remnant pair: `visc_rem_u` (u-face) and `visc_rem_v` (v-face), the
      !! `bt_work%visc_rem_u/v` seam.  UNLIKE `ocean_fold_wrap_stress` (its vector twin, tau_x/tau_y),
      !! `visc_rem` is a POSITIVE SCALAR (the fraction of a barotropic acceleration a layer still feels
      !! after one implicit-friction step, MOM6 `vertvisc_remnant`), so both face kernels are called with
      !! `negate=.false.`: the 180-degree fold still swaps which side of the seam the ghost value comes
      !! from, but the value does not change sign, and the v-face fold-line duplicate DOF is forced EQUAL
      !! (not opposite) across the seam.  Call after the pair's halo exchange + periodic wrap (MOM6's
      !! `pass_visc_rem`).  No-op when not folding.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: visc_rem_u(:, :, :)
         !! u-face per-layer remnant, shape (nx_total+1, ny_total, nz).
      real(wp), intent(inout) :: visc_rem_v(:, :, :)
         !! v-face per-layer remnant, shape (nx_total, ny_total+1, nz).
      logical, intent(in), optional :: device_resident
         !! px > 1 only: `.false.` for host-side calls.

      integer :: nxu, nyu, nxv, nyv, nz

      if (.not. bc%north_fold) return

      nxu = size(visc_rem_u, 1)
      nyu = size(visc_rem_u, 2)
      nxv = size(visc_rem_v, 1)
      nyv = size(visc_rem_v, 2)
      nz = size(visc_rem_u, 3)

      if (ocean_fold_is_distributed()) then
         call ocean_fold_begin(2*(grid%nghost + 1)*nz)
         call ocean_fold_pack(visc_rem_u, nxu, nyu, nz, FOLD_STAG_U, device_resident)
         call ocean_fold_pack(visc_rem_v, nxv, nyv, nz, FOLD_STAG_V, device_resident)
         call ocean_fold_exchange(device_resident)
         call ocean_fold_unpack(visc_rem_u, nxu, nyu, nz, FOLD_STAG_U, .false., device_resident)
         call ocean_fold_unpack(visc_rem_v, nxv, nyv, nz, FOLD_STAG_V, .false., device_resident)
         call ocean_fold_end()
         return
      end if

      call fold_north_u_face(visc_rem_u, nxu, nyu, nz, &
                             grid%nx_phys, grid%ny_phys, grid%nghost, negate=.false.)
      call fold_north_v_face(visc_rem_v, nxv, nyv, nz, &
                             grid%nx_phys, grid%ny_phys, grid%nghost, negate=.false.)
   end subroutine ocean_fold_wrap_visc_rem

   subroutine ocean_fold_wrap_centre_flat(grid, bc, fld, nxt, nyt, nz, device_resident)
      !! Fold the north seam of an arbitrary flat cell-centred (T-stagger) SCALAR field: copy, no sign
      !! flip, exactly `fold_north_centre`'s contract.  For a caller holding a sequence-associated flat
      !! view of a higher-rank array (the sea-ice category state's `ice_halo_centre_flat` pattern:
      !! `part_size`/`m_ice`/`m_snow`/`enth_ice`/`sal_ice`/`enth_snow`/`mca_ice`/`mca_snow`, and the
      !! per-cell flux diagnostics `salt_flux_diag`/`heat_flux_diag`/`sw_thru_diag`).  Each is a
      !! per-category mass, enthalpy, salinity or fractional area, a scalar, so `negate` is not offered.
      !! Call AFTER the field's halo exchange (which also performs the single-rank periodic wrap).  No-op
      !! when `bc%north_fold` is `.false.`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      integer, intent(in) :: nxt, nyt, nz
      real(wp), intent(inout) :: fld(nxt, nyt, nz)
      logical, intent(in), optional :: device_resident
         !! px > 1 only: `.false.` for host-side (pre-`enter_data`) calls.

      if (.not. bc%north_fold) return

      if (ocean_fold_is_distributed()) then
         call ocean_fold_begin(grid%nghost*nz)
         call ocean_fold_pack(fld, nxt, nyt, nz, FOLD_STAG_T, device_resident)
         call ocean_fold_exchange(device_resident)
         call ocean_fold_unpack(fld, nxt, nyt, nz, FOLD_STAG_T, .false., device_resident)
         call ocean_fold_end()
         return
      end if

      call fold_north_centre(fld, nxt, nyt, nz, grid%nx_phys, grid%ny_phys, grid%nghost)
   end subroutine ocean_fold_wrap_centre_flat

   subroutine ocean_fold_wrap_centre_vector_pair(grid, bc, fa, fb, device_resident)
      !! Fold the north seam of a TRUE-VECTOR pair held at cell centres (T stagger): the two components
      !! change sign across the fold, a 180 degree rotation of the cap (Murray 1996).  The ice's T-cell
      !! wind stress `(strair_x_T, strair_y_T)` is such a pair: its north ghost row is read when it is
      !! mapped onto the faces.  The centre twin of `ocean_fold_wrap_face_pair` (no fold-line row exists
      !! at a centre stagger).  Call AFTER the pair's halo exchange / periodic wrap.  `px = 1`: the local
      !! kernel with `negate`; `px > 1`: one owner-routed exchange group.  No-op when `bc%north_fold` is
      !! `.false.`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: fa(grid%nx_total, grid%ny_total)
      real(wp), intent(inout) :: fb(grid%nx_total, grid%ny_total)
      logical, intent(in), optional :: device_resident
         !! px > 1 only: `.false.` for host-side calls.

      integer :: nxt, nyt

      if (.not. bc%north_fold) return
      nxt = grid%nx_total
      nyt = grid%ny_total

      if (ocean_fold_is_distributed()) then
         call ocean_fold_begin(2*grid%nghost)
         call ocean_fold_pack(fa, nxt, nyt, FOLD_STAG_T, device_resident)
         call ocean_fold_pack(fb, nxt, nyt, FOLD_STAG_T, device_resident)
         call ocean_fold_exchange(device_resident)
         call ocean_fold_unpack(fa, nxt, nyt, FOLD_STAG_T, .true., device_resident)
         call ocean_fold_unpack(fb, nxt, nyt, FOLD_STAG_T, .true., device_resident)
         call ocean_fold_end()
         return
      end if

      call fold_north_centre(fa, nxt, nyt, grid%nx_phys, grid%ny_phys, grid%nghost, negate=.true.)
      call fold_north_centre(fb, nxt, nyt, grid%nx_phys, grid%ny_phys, grid%nghost, negate=.true.)
   end subroutine ocean_fold_wrap_centre_vector_pair

   subroutine ocean_fold_wrap_evp_stress(grid, bc, str_d, str_t, str_s, device_resident)
      !! Fold the EVP internal-stress invariants across the north seam as
      !! ONE exchange group: `str_d = sigma_11 + sigma_22` and
      !! `str_t = sigma_11 - sigma_22` (T stagger) and `str_s = sigma_12`
      !! (SW corner).  The fold is a 180 degree rotation of the cap (Murray
      !! 1996), under which the trace, the deviatoric normal stress and the
      !! shear stress of a rank-2 tensor are all invariant (both axes flip,
      !! so sigma_12 keeps its sign; Hunke and Dukowicz 1997 for the
      !! stress variables) -- every field is a COPY, `negate = .false.`.
      !! `px = 1`: the three local kernels verbatim (bit-identical).
      !! No-op when `bc%north_fold` is `.false.`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      real(wp), intent(inout) :: str_d(grid%nx_total, grid%ny_total)
         !! T-stagger stress trace.
      real(wp), intent(inout) :: str_t(grid%nx_total, grid%ny_total)
         !! T-stagger deviatoric normal stress.
      real(wp), intent(inout) :: str_s(grid%nx_total + 1, grid%ny_total + 1)
         !! Corner-stagger shear stress.
      logical, intent(in), optional :: device_resident
         !! px > 1 only: `.false.` for host-side calls.

      integer :: nxt, nyt

      if (.not. bc%north_fold) return
      nxt = grid%nx_total
      nyt = grid%ny_total

      if (ocean_fold_is_distributed()) then
         call ocean_fold_begin(3*grid%nghost + 1)
         call ocean_fold_pack(str_d, nxt, nyt, FOLD_STAG_T, device_resident)
         call ocean_fold_pack(str_t, nxt, nyt, FOLD_STAG_T, device_resident)
         call ocean_fold_pack(str_s, nxt + 1, nyt + 1, FOLD_STAG_CORNER, device_resident)
         call ocean_fold_exchange(device_resident)
         call ocean_fold_unpack(str_d, nxt, nyt, FOLD_STAG_T, .false., device_resident)
         call ocean_fold_unpack(str_t, nxt, nyt, FOLD_STAG_T, .false., device_resident)
         call ocean_fold_unpack(str_s, nxt + 1, nyt + 1, FOLD_STAG_CORNER, .false., &
                                device_resident)
         call ocean_fold_end()
         return
      end if

      call fold_north_centre(str_d, nxt, nyt, grid%nx_phys, grid%ny_phys, grid%nghost)
      call fold_north_centre(str_t, nxt, nyt, grid%nx_phys, grid%ny_phys, grid%nghost)
      call fold_north_corner(str_s, nxt + 1, nyt + 1, grid%nx_phys, grid%ny_phys, &
                             grid%nghost, negate=.false.)
   end subroutine ocean_fold_wrap_evp_stress

end module rdb_ocean_fold_apply
