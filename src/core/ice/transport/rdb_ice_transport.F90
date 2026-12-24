!! Category ice/snow transport + compress_ice (SIS2 port, PR 4b).
module rdb_ice_transport
   !! Port of SIS2's velocity-driven, non-merged `ice_cat_transport` (`SIS_transport.F90`),
   !! `finish_ice_transport` and `compress_ice` (spec `SPEC_ice-pr4b-transport.md`). The verified
   !! SIS2 source is authoritative if this port disagrees.
   !!
   !! `ice_continuity` makes one PPM transport from category-summed mass and splits it by category
   !! mass share. Snow has its own PPM transport, zeroed wherever ice transport is zero. Each substep
   !! is x then y. Tracers use PCM upwind riding before the mass update. `ice_transport_step` converts
   !! to cell averages, runs `adv_substeps`, converts back, compresses thinnest-first with tracer
   !! merges, then calls `ice_adjust_categories`. Compression drops ponds (Roundabout has none).
   !! Zero velocity and `ncat==1` are exact no-ops.
   !!
   !! Race-free riding: face gathers read donor values into face buffers, and cell updates use them,
   !! so no iteration reads a neighbour's intensive value while another writes it.
   !!
   !! Divergences from SIS2: PPM (H3-style edges, CW84, `limit_pos`) replaces `UPWIND_2D`; no
   !! massless-category `mH` fill; PCM riding, not PPM:H3; the split is always x-first; tracers merge
   !! inside the compression cascade. Positivity and orphan-snow errors are reduced on device and
   !! abort in the driver.
   !!
   !! Decomposed runs need at least three ghost cells; CAS masses and riding tracers are exchanged each
   !! substep. Physical non-periodic walls are zeroed only where `bc%has_*`. Early-exit and error
   !! decisions are rank-uniform before acting.
   use, intrinsic :: iso_fortran_env, only: real64
   use rdb_constants, only: wp
   use rdb_continuity, only: ppm_mirror_h, volcfl_face, ppm_limited_slope, &
                             ppm_cell_limiter, ppm_limit_pos
   use rdb_grid, only: hgrid_t
   use rdb_halo, only: halo_allreduce_max, halo_allreduce_min
   use rdb_ice_column, only: ICE_RHO_ICE
   use rdb_ice_itd, only: ice_adjust_categories
   use rdb_ice_state, only: ocean_sea_ice_t, ice_select_mask
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_halo, only: ocean_halo_is_init, ocean_halo_is_decomposed
   use rdb_ocean_halo_state, only: ocean_halo_exchange_ice_transport
   use rdb_ocean_metrics, only: ocean_metrics_t
   implicit none
   private

   public :: ice_transport_step
   public :: ice_transport_compress_cell
   ! ice_cat_flux_x/y_impl are public only so test_ocean_ice_transport
   ! (seam_face_is_interior_ppm) can call the flux kernels directly; they
   ! are not an API for model code.
   public :: ice_cat_flux_x_impl
   public :: ice_cat_flux_y_impl
   public :: H_NEGLECT_ICE_TRANSPORT
   public :: MASS_NEGLECT_ICE_TRANSPORT

   real(wp), parameter :: H_NEGLECT_ICE_TRANSPORT = 1.0e-30_wp
      !! SIS2 `IG%H_subroundoff` role (`SIS_tracer_advect.F90`
      !! `advect_scalar_x` conditioning guard): a per-CELL mass floor
      !! (kg/m² of cell area) below which the tracer-riding division is
      !! reconditioned rather than divided directly.  Deliberately
      !! distinct from `rdb_constants`' `H_VANISHED`/`H_DIV_EPS` — this
      !! guard's algebra (proportional `h_add` redistribution across the
      !! old mass + both face transports) is SIS2-specific and belongs
      !! with the kernel that uses it.
   real(wp), parameter :: MASS_NEGLECT_ICE_TRANSPORT = &
                          real(max(1.0e-60_real64, 1.0e3_real64*tiny(1.0_wp)), wp)
      !! SIS2 `compress_ice`'s `mass_neglect` (`SIS_transport.F90:959`) —
      !! the cell-average-mass gate below which a category is treated as
      !! contributing nothing to a transfer (guards the thickness-merge
      !! division, not a physical floor).

contains

   subroutine ice_transport_step(grid, metrics, ms, ice, dt, adv_substeps, roll_factor, ok, bc)
      !! Entry point (host orchestration; kernels inside).  Outer-shim +
      !! flat-impl: every phase below dispatches to a `pure` `_impl`
      !! kernel; this routine only sequences them and owns the
      !! host-visible `ok` fail-loud signal.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(in), target :: ms
         !! READ-ONLY: `wet_mask` (physical-cell gate) + the surface-layer
         !! face velocities the v1 sampler reads.
      type(ocean_sea_ice_t), intent(inout), target :: ice
      real(wp), intent(in) :: dt
         !! The thermo-step dt (cadence = the ice slow step).
      integer, intent(in) :: adv_substeps
         !! SIS2 `NSTEPS_ADV` (`[ocean.ice] adv_substeps`), >= 1.
      real(wp), intent(in) :: roll_factor
         !! SIS2 `SEA_ICE_ROLL_FACTOR` (`[ocean.ice] roll_factor`).
         !! 0 disables rolling.
      logical, intent(out) :: ok
         !! `.false.` => the caller (driver) must abort fail-loud
         !! (conservation/positivity violation, or a compress-time
         !! consistency failure SIS2 would FATAL on).  Rank-uniform.
      type(ocean_bc_state_t), intent(in), optional :: bc
         !! Edge policy (`periodic_x/_y`, `has_*`).  Present (the engine
         !! always passes it): X4 per substep and walls only on a physical,
         !! non-periodic edge.  Absent (the single-tile unit-test seam):
         !! no exchange and every tile edge is a wall, as before.

      integer :: nx, ny, nz, nghost, n
      real(wp) :: dt_adv, vmax, vglob
      logical :: wall_w, wall_e, wall_s, wall_n, x4
      real(wp), pointer, contiguous :: open_t(:, :)
         !! Where sea ice may exist (`ice_select_mask`).

      ok = .true.
      if (.not. ice%is_init) return
      if (ice%ncat == 1) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nghost = grid%nghost
      wall_w = .true.
      wall_e = .true.
      wall_s = .true.
      wall_n = .true.
      x4 = .false.
      if (present(bc)) then
         wall_w = bc%has_west .and. .not. bc%periodic_x
         wall_e = bc%has_east .and. .not. bc%periodic_x
         wall_s = bc%has_south .and. .not. bc%periodic_y
         ! A tripolar north edge is topologically connected (folded), not
         ! a solid boundary -- `bc%north_fold` is the fold-seam twin of
         ! `periodic_y` here, and must be excluded from the wall test the
         ! same way.  Missing this made `vhtot_work` at the exact
         ! fold-line face (`nghost+ny_phys+1`) get force-zeroed every
         ! substep regardless of the (now fold-exchanged) ghost data, so
         ! category transport could never cross the seam at all: any
         ! poleward convergence simply piled up against this phantom wall
         ! with no outlet, which is the dominant mechanism behind the
         ! fold-row ice growing without bound (CLAUDE.md fold-seam fix).
         wall_n = bc%has_north .and. .not. bc%periodic_y .and. .not. bc%north_fold
         x4 = ocean_halo_is_init()
      end if

      ! ---- Phase 0: sample the ocean surface-layer velocity onto the
      ! ice C-grid faces (v1 interim filler).  PR 5: skipped when EVP
      ! dynamics is on — ice_evp_step (driver, runs BEFORE this call)
      ! already wrote u_ice/v_ice directly; the sampler would clobber
      ! them with the ocean surface velocity. ----
      if (.not. ice%dynamics) then
         call ice_sample_velocity_impl(ms%u_face_x_layer(:, :, nz), ms%v_face_y_layer(:, :, nz), &
                                       metrics%wet_u, metrics%wet_v, ice%u_ice, ice%v_ice, nx, ny)
      end if
      ! Beside an ice-shelf cavity the sampler's ocean velocity crosses the shelf front.  Ice advected
      ! into a shelf cell would be dropped by the CAS -> IST gate, so every such face is closed here,
      ! whichever dynamics wrote it (both EVP schemes already leave it at zero).
      call ice_select_mask(ice, ms%wet_mask, open_t)
      if (allocated(ice%ice_mask)) call ice_close_faces_impl(open_t, ice%u_ice, ice%v_ice, nx, ny)

      ! ---- Zero-velocity exact no-op (D6): the CAS<->IST round trip
      ! re-derives part_size by division and would otherwise perturb
      ! last bits even under zero flow. ----
      call ice_max_speed_impl(ice%u_ice, ice%v_ice, nghost, grid%nx_phys, grid%ny_phys, &
                              nx, ny, vmax)
      ! Rank-uniform: a rank that skips the round trip while another
      ! enters the substep exchanges deadlocks.  A max is exact.
      if (ocean_halo_is_decomposed()) then
         call halo_allreduce_max(vmax, vglob)
         vmax = vglob
      end if
      if (vmax == 0.0_wp) return

      ! ---- Phase 1: IST -> CAS ----
      call ice_ist_to_cas_impl(open_t, ice%part_size, ice%m_ice, ice%m_snow, &
                               ice%mca_ice, ice%mca_snow, nghost, ice%ncat, nx, ny)

      ! ---- Phase 2: adv_substeps advective iterations, x-pass then y-pass ----
      dt_adv = dt/real(max(adv_substeps, 1), wp)
      do n = 1, adv_substeps
         ! X4: seam ghosts of the CAS masses + riding tracers (and, on one
         ! periodic rank, the wrap) before this substep's stencils read them.
         if (x4) call ocean_halo_exchange_ice_transport(ice, grid, bc)
         call ice_pass_x(grid, metrics, ice, dt_adv, wall_w, wall_e, ok)
         call ok_all_ranks(ok)
         if (.not. ok) return
         call ice_pass_y(grid, metrics, ice, dt_adv, wall_s, wall_n, ok)
         call ok_all_ranks(ok)
         if (.not. ok) return
      end do

      ! ---- Phase 3: CAS -> IST ----
      call ice_cas_to_ist_impl(open_t, metrics%areaT, ice%mca_ice, ice%mca_snow, &
                               ice%part_size, ice%m_ice, ice%m_snow, ice%mh_lim, roll_factor, &
                               nghost, ice%ncat, nx, ny)

      ! ---- Phase 4: compress_ice ----
      call ice_compress_impl(open_t, ice%part_size, ice%m_ice, ice%m_snow, &
                             ice%enth_ice, ice%enth_snow, ice%sal_ice, ice%mh_lim, &
                             nghost, ice%ncat, ice%nk_ice, nx, ny, ok)
      call ok_all_ranks(ok)
      if (.not. ok) return

      ! ---- Phase 5: recategorize (PR 4a, unchanged) ----
      call ice_adjust_categories(grid, ms, ice)
   end subroutine ice_transport_step

   subroutine ok_all_ranks(ok)
      !! Make a validity flag rank-uniform (global AND, as an exact min of
      !! 0/1) BEFORE anyone acts on it: a rank-local early return would
      !! strand the other ranks in the next substep's exchange.  No
      !! collective unless the run is decomposed (a serial run inside a
      !! multi-rank job — the bit-identity reference — stays local).
      logical, intent(inout) :: ok
      real(wp) :: loc, glob

      if (.not. ocean_halo_is_decomposed()) return
      loc = merge(1.0_wp, 0.0_wp, ok)
      call halo_allreduce_min(loc, glob)
      ok = glob > 0.5_wp
   end subroutine ok_all_ranks

   ! ======================================================================
   ! Phase 0: velocity sampling + zero-velocity gate
   ! ======================================================================

   pure subroutine ice_sample_velocity_impl(u_surf, v_surf, wet_u, wet_v, u_ice, v_ice, nx, ny)
      !! `u_ice(i,j) = u_surf(i,j)*wet_u(i,j)`, ditto v.  v1 interim
      !! filler (SPEC §5 Phase 0) — PR 5 EVP replaces this call with a
      !! dynamics solve writing the SAME `u_ice`/`v_ice` faces.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: u_surf(nx + 1, ny)
      real(wp), intent(in) :: v_surf(nx, ny + 1)
      real(wp), intent(in) :: wet_u(nx + 1, ny)
      real(wp), intent(in) :: wet_v(nx, ny + 1)
      real(wp), intent(out) :: u_ice(nx + 1, ny)
      real(wp), intent(out) :: v_ice(nx, ny + 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx + 1)
         u_ice(i, j) = u_surf(i, j)*wet_u(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         v_ice(i, j) = v_surf(i, j)*wet_v(i, j)
      end do
   end subroutine ice_sample_velocity_impl

   pure subroutine ice_close_faces_impl(open_t, u_ice, v_ice, nx, ny)
      !! Zero the ice velocity on every face that touches a cell sea ice may not enter (`open_t = 0`).
      !! The array-rim faces have one neighbour in range and take its mask.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: open_t(nx, ny)
      real(wp), intent(inout) :: u_ice(nx + 1, ny)
      real(wp), intent(inout) :: v_ice(nx, ny + 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx + 1)
         if (min(open_t(max(i - 1, 1), j), open_t(min(i, nx), j)) < 0.5_wp) u_ice(i, j) = 0.0_wp
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         if (min(open_t(i, max(j - 1, 1)), open_t(i, min(j, ny))) < 0.5_wp) v_ice(i, j) = 0.0_wp
      end do
   end subroutine ice_close_faces_impl

   pure subroutine ice_max_speed_impl(u_ice, v_ice, nghost, nx_phys, ny_phys, nx, ny, vmax)
      !! Max |u_ice|/|v_ice| over PHYSICAL faces only (the array-edge
      !! ghost faces carry no meaning here).  `!$acc parallel loop
      !! reduction` (inert comment on non-OpenACC compilers) — GPU-safe
      !! max reduction for the zero-velocity exact no-op gate.
      integer, intent(in) :: nghost, nx_phys, ny_phys, nx, ny
      real(wp), intent(in) :: u_ice(nx + 1, ny)
      real(wp), intent(in) :: v_ice(nx, ny + 1)
      real(wp), intent(out) :: vmax
      integer :: i, j, i_lo, i_hi, j_lo, j_hi

      i_lo = nghost + 1
      i_hi = nghost + nx_phys
      j_lo = nghost + 1
      j_hi = nghost + ny_phys

      vmax = 0.0_wp
      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi + 1) reduce(max:vmax)
         vmax = max(vmax, abs(u_ice(i, j)))
      end do
      do concurrent(j=j_lo:j_hi + 1, i=i_lo:i_hi) reduce(max:vmax)
         vmax = max(vmax, abs(v_ice(i, j)))
      end do
   end subroutine ice_max_speed_impl

   ! ======================================================================
   ! Phase 1: IST -> CAS
   ! ======================================================================

   pure subroutine ice_ist_to_cas_impl(wet_mask, part_size, m_ice, m_snow, mca_ice, mca_snow, &
                                       nghost, ncat, nx, ny)
      !! SIS2 `ice_state_to_cell_ave_state` (`:465`): `mca(c) =
      !! part_size(c)*m(c)` per category, physical cells only.  Ghost
      !! cells are zeroed (never read as donors in the flux kernels below
      !! — wet mirroring + wall zeroing exclude them).
      integer, intent(in) :: nghost, ncat, nx, ny
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(in) :: m_ice(nx, ny, ncat)
      real(wp), intent(in) :: m_snow(nx, ny, ncat)
      real(wp), intent(out) :: mca_ice(nx, ny, ncat)
      real(wp), intent(out) :: mca_snow(nx, ny, ncat)
      integer :: i, j, c, i_lo, i_hi, j_lo, j_hi

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=1:ny, i=1:nx, c=1:ncat)
         mca_ice(i, j, c) = 0.0_wp
         mca_snow(i, j, c) = 0.0_wp
      end do
      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi, c=1:ncat)
         if (wet_mask(i, j) > 0.5_wp) then
            mca_ice(i, j, c) = part_size(i, j, c)*m_ice(i, j, c)
            mca_snow(i, j, c) = part_size(i, j, c)*m_snow(i, j, c)
         end if
      end do
   end subroutine ice_ist_to_cas_impl

   ! ======================================================================
   ! Phase 2: one directional pass (x then y)
   ! ======================================================================

   subroutine ice_pass_x(grid, metrics, ice, dt_adv, wall_w, wall_e, ok)
      !! One zonal pass: total-mass PPM + proportionate ice-flux split,
      !! the snow twin + co-located mask, PCM tracer riding (gather then
      !! cell update), the mass update (AFTER every ride reads the
      !! pre-update mass), and the post-pass validity reduction.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in), target :: metrics
      type(ocean_sea_ice_t), intent(inout), target :: ice
      real(wp), intent(in) :: dt_adv
      logical, intent(in) :: wall_w, wall_e
         !! Zero the west / east tile-edge face (a physical, non-periodic
         !! edge); a seam face is an ordinary face.
      logical, intent(out) :: ok
      integer :: nx, ny, nghost, l
      real(wp), pointer, contiguous :: open_t(:, :)
         !! Where sea ice may exist (`ice_select_mask`).

      nx = grid%nx_total
      ny = grid%ny_total
      nghost = grid%nghost

      call ice_select_mask(ice, metrics%wet_T, open_t)
      call ice_cat_flux_x_impl(open_t, metrics%dy_cu, metrics%idxT, ice%u_ice, &
                               ice%mca_ice, ice%htot_work, ice%hl_x_work, ice%hr_x_work, &
                               ice%uhtot_work, ice%uh_ice, dt_adv, nghost, grid%nx_phys, &
                               ice%ncat, nx, ny, wall_w, wall_e)
      call ice_cat_flux_x_impl(open_t, metrics%dy_cu, metrics%idxT, ice%u_ice, &
                               ice%mca_snow, ice%htot_work, ice%hl_x_work, ice%hr_x_work, &
                               ice%uhtot_work, ice%uh_snow, dt_adv, nghost, grid%nx_phys, &
                               ice%ncat, nx, ny, wall_w, wall_e)
      call ice_mask_snow_by_ice_impl(ice%uh_ice, ice%uh_snow, nx + 1, ny, ice%ncat)

      ! ---- Tracer riding (Phase 2c), BEFORE the mass update ----
      call ice_gather_flux_x_impl(ice%uh_ice, ice%m_ice, ice%tr_flux_x_work, ice%ncat, nx, ny)
      call ice_ride_update_x_impl(metrics%iareaT, ice%uh_ice, ice%tr_flux_x_work, ice%mca_ice, &
                                  ice%m_ice, dt_adv, ice%ncat, nx, ny)
      do l = 1, ice%nk_ice
         call ice_gather_flux_x_layer_impl(ice%uh_ice, ice%enth_ice, l, ice%tr_flux_x_work, &
                                           ice%ncat, ice%nk_ice, nx, ny)
         call ice_ride_update_x_layer_impl(metrics%iareaT, ice%uh_ice, ice%tr_flux_x_work, &
                                           ice%mca_ice, ice%enth_ice, l, dt_adv, ice%ncat, &
                                           ice%nk_ice, nx, ny)
         call ice_gather_flux_x_layer_impl(ice%uh_ice, ice%sal_ice, l, ice%tr_flux_x_work, &
                                           ice%ncat, ice%nk_ice, nx, ny)
         call ice_ride_update_x_layer_impl(metrics%iareaT, ice%uh_ice, ice%tr_flux_x_work, &
                                           ice%mca_ice, ice%sal_ice, l, dt_adv, ice%ncat, &
                                           ice%nk_ice, nx, ny)
      end do
      call ice_gather_flux_x_layer_impl(ice%uh_snow, ice%enth_snow, 1, ice%tr_flux_x_work, &
                                        ice%ncat, 1, nx, ny)
      call ice_ride_update_x_layer_impl(metrics%iareaT, ice%uh_snow, ice%tr_flux_x_work, &
                                        ice%mca_snow, ice%enth_snow, 1, dt_adv, ice%ncat, &
                                        1, nx, ny)

      ! ---- Mass update (Phase 2d) ----
      call ice_mass_update_x_impl(metrics%iareaT, ice%uh_ice, ice%mca_ice, dt_adv, &
                                  nghost, grid%nx_phys, ice%ncat, nx, ny)
      call ice_mass_update_x_impl(metrics%iareaT, ice%uh_snow, ice%mca_snow, dt_adv, &
                                  nghost, grid%nx_phys, ice%ncat, nx, ny)

      call ice_validity_reduce_impl(ice%mca_ice, ice%mca_snow, nghost, grid%nx_phys, &
                                    grid%ny_phys, ice%ncat, nx, ny, ok)
   end subroutine ice_pass_x

   subroutine ice_pass_y(grid, metrics, ice, dt_adv, wall_s, wall_n, ok)
      !! Meridional twin of `ice_pass_x`.  Reads the POST-x-pass masses
      !! (SIS2 `SIS_continuity.F90:170-216`).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in), target :: metrics
      type(ocean_sea_ice_t), intent(inout), target :: ice
      real(wp), intent(in) :: dt_adv
      logical, intent(in) :: wall_s, wall_n
         !! Zero the south / north tile-edge face (physical, non-periodic).
      logical, intent(out) :: ok
      integer :: nx, ny, nghost, l
      real(wp), pointer, contiguous :: open_t(:, :)
         !! Where sea ice may exist (`ice_select_mask`).

      nx = grid%nx_total
      ny = grid%ny_total
      nghost = grid%nghost

      call ice_select_mask(ice, metrics%wet_T, open_t)
      call ice_cat_flux_y_impl(open_t, metrics%dx_cv, metrics%idyT, ice%v_ice, &
                               ice%mca_ice, ice%htot_work, ice%hl_y_work, ice%hr_y_work, &
                               ice%vhtot_work, ice%vh_ice, dt_adv, nghost, grid%ny_phys, &
                               ice%ncat, nx, ny, wall_s, wall_n)
      call ice_cat_flux_y_impl(open_t, metrics%dx_cv, metrics%idyT, ice%v_ice, &
                               ice%mca_snow, ice%htot_work, ice%hl_y_work, ice%hr_y_work, &
                               ice%vhtot_work, ice%vh_snow, dt_adv, nghost, grid%ny_phys, &
                               ice%ncat, nx, ny, wall_s, wall_n)
      call ice_mask_snow_by_ice_impl(ice%vh_ice, ice%vh_snow, nx, ny + 1, ice%ncat)

      call ice_gather_flux_y_impl(ice%vh_ice, ice%m_ice, ice%tr_flux_y_work, ice%ncat, nx, ny)
      call ice_ride_update_y_impl(metrics%iareaT, ice%vh_ice, ice%tr_flux_y_work, ice%mca_ice, &
                                  ice%m_ice, dt_adv, ice%ncat, nx, ny)
      do l = 1, ice%nk_ice
         call ice_gather_flux_y_layer_impl(ice%vh_ice, ice%enth_ice, l, ice%tr_flux_y_work, &
                                           ice%ncat, ice%nk_ice, nx, ny)
         call ice_ride_update_y_layer_impl(metrics%iareaT, ice%vh_ice, ice%tr_flux_y_work, &
                                           ice%mca_ice, ice%enth_ice, l, dt_adv, ice%ncat, &
                                           ice%nk_ice, nx, ny)
         call ice_gather_flux_y_layer_impl(ice%vh_ice, ice%sal_ice, l, ice%tr_flux_y_work, &
                                           ice%ncat, ice%nk_ice, nx, ny)
         call ice_ride_update_y_layer_impl(metrics%iareaT, ice%vh_ice, ice%tr_flux_y_work, &
                                           ice%mca_ice, ice%sal_ice, l, dt_adv, ice%ncat, &
                                           ice%nk_ice, nx, ny)
      end do
      call ice_gather_flux_y_layer_impl(ice%vh_snow, ice%enth_snow, 1, ice%tr_flux_y_work, &
                                        ice%ncat, 1, nx, ny)
      call ice_ride_update_y_layer_impl(metrics%iareaT, ice%vh_snow, ice%tr_flux_y_work, &
                                        ice%mca_snow, ice%enth_snow, 1, dt_adv, ice%ncat, &
                                        1, nx, ny)

      call ice_mass_update_y_impl(metrics%iareaT, ice%vh_ice, ice%mca_ice, dt_adv, &
                                  nghost, grid%ny_phys, ice%ncat, nx, ny)
      call ice_mass_update_y_impl(metrics%iareaT, ice%vh_snow, ice%mca_snow, dt_adv, &
                                  nghost, grid%ny_phys, ice%ncat, nx, ny)

      call ice_validity_reduce_impl(ice%mca_ice, ice%mca_snow, nghost, grid%nx_phys, &
                                    grid%ny_phys, ice%ncat, nx, ny, ok)
   end subroutine ice_pass_y

   ! ----------------------------------------------------------------------
   ! (a) Total-mass PPM face transport + proportionate category split
   ! ----------------------------------------------------------------------

   pure subroutine ice_cat_flux_x_impl(wet_T, dy_cu, idxT, u_ice, mca, htot_work, hl_x_work, &
                                       hr_x_work, uhtot_work, uh_out, dt_adv, nghost, nx_phys, &
                                       ncat, nx, ny, wall_w, wall_e)
      !! SIS2 `zonal_mass_flux` (`SIS_continuity.F90`): PPM reconstruction of the category-SUMMED `htot`,
      !! ONE total face transport `uhtot` from the swept-volume parabola (`volcfl_face`), then the
      !! proportionate split `uh(c) = uhtot*mca(donor,c)*I_htot(donor)` (`I_htot = 0` if `htot(donor) <= 0`).
      !! Stencil and edge storage follow `continuity_zonal_flux` (`rdb_continuity.F90`): `hl_x_work(i)` is
      !! the east-face value from cell `i-1`, `hr_x_work(i)` from cell `i`. H3-style limited edges, CW84 and
      !! `ppm_limit_pos` (always on). CFL is `|u|*dt*IdxT(donor)`, as in SIS2's default `vol_CFL = .false.`.
      integer, intent(in) :: nghost, nx_phys, ncat, nx, ny
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: dy_cu(nx + 1, ny)
      real(wp), intent(in) :: idxT(nx, ny)
      real(wp), intent(in) :: u_ice(nx + 1, ny)
      real(wp), intent(in) :: mca(nx, ny, ncat)
      real(wp), intent(inout) :: htot_work(nx, ny)
      real(wp), intent(inout) :: hl_x_work(nx + 1, ny)
      real(wp), intent(inout) :: hr_x_work(nx + 1, ny)
      real(wp), intent(inout) :: uhtot_work(nx + 1, ny)
      real(wp), intent(out) :: uh_out(nx + 1, ny, ncat)
      real(wp), intent(in) :: dt_adv
      logical, intent(in) :: wall_w, wall_e
         !! Zero face `nghost+1` / `nghost+nx_phys+1`: only on a physical,
         !! non-periodic tile edge.  At an MPI or periodic seam the face is
         !! an ordinary face whose donor ghosts X4 filled (F1).

      integer :: i, j, c
      real(wp) :: dh_m1, dh_0, dh_p1, h_left, h_right
      real(wp) :: hm2, hm1, h0, hp1, hp2
      real(wp) :: u, cfl, dh_d, curv3_d, h_face, i_htot

      ! ---- Category-summed mass ----
      do concurrent(j=1:ny, i=1:nx)
         htot_work(i, j) = sum(mca(i, j, :))
      end do

      ! ---- PPM reconstruction (interior 5-point stencil) ----
      ! Cell i's LEFT edge -> hr_x_work(i) (right-cell state at face i);
      ! cell i's RIGHT edge -> hl_x_work(i+1) (left-cell state at face
      ! i+1).  Exactly `continuity_compute_fluxes`'s write pattern.
      do concurrent(j=1:ny, i=3:nx - 2) &
         local(dh_m1, dh_0, dh_p1, h_left, h_right, hm2, hm1, h0, hp1, hp2)
         h0 = htot_work(i, j)
         hm1 = ppm_mirror_h(htot_work(i - 1, j), h0, wet_T(i - 1, j))
         hp1 = ppm_mirror_h(htot_work(i + 1, j), h0, wet_T(i + 1, j))
         hm2 = ppm_mirror_h(htot_work(i - 2, j), hm1, wet_T(i - 2, j))
         hp2 = ppm_mirror_h(htot_work(i + 2, j), hp1, wet_T(i + 2, j))
         call ppm_limited_slope(hm2, hm1, h0, dh_m1)
         call ppm_limited_slope(hm1, h0, hp1, dh_0)
         call ppm_limited_slope(h0, hp1, hp2, dh_p1)
         dh_0 = dh_0*wet_T(i - 1, j)*wet_T(i, j)*wet_T(i + 1, j)
         h_left = 0.5_wp*(hm1 + h0) - (dh_0 - dh_m1)/6.0_wp
         h_right = 0.5_wp*(h0 + hp1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(h0, h_left, h_right)
         call ppm_limit_pos(h0, h_left, h_right, 0.0_wp)
         hr_x_work(i, j) = h_left
         hl_x_work(i + 1, j) = h_right
      end do
      ! First-order fallback for the edges the 5-point loop above cannot
      ! reach (cells 1, 2, nx-1, nx; face-shaped writes, in bounds:
      ! `nx+1` is the last valid face).  NOT `hr_x_work(3)`: cell 3 is
      ! the loop's first cell, so its left edge is already a full PPM
      ! value — and with `nghost = 3` it is the donor-side edge the
      ! `u > 0` flux at the west tile-edge face `nghost+1` reads, so
      ! overwriting it made an MPI seam face first-order where the serial
      ! run's interior face is PPM (F2; the y twin is the same).
      do concurrent(j=1:ny)
         hl_x_work(1, j) = htot_work(1, j)
         hr_x_work(1, j) = htot_work(1, j)
         hl_x_work(2, j) = htot_work(1, j)
         hr_x_work(2, j) = htot_work(2, j)
         hl_x_work(3, j) = htot_work(2, j)
         hr_x_work(nx - 1, j) = htot_work(nx - 1, j)
         hl_x_work(nx, j) = htot_work(nx - 1, j)
         hr_x_work(nx, j) = htot_work(nx, j)
         hl_x_work(nx + 1, j) = htot_work(nx, j)
         hr_x_work(nx + 1, j) = htot_work(nx, j)
      end do

      ! ---- Total-mass face transport (swept-volume PPM integral) ----
      ! Donor-edge orientation as in `continuity_zonal_flux` (`rdb_continuity.F90`):
      !   u>0 (donor i-1): edge = hl_x_work(i), dh = hr_x_work(i-1) - hl_x_work(i),
      !     curv3 = hr_x_work(i-1) + hl_x_work(i) - 2*htot(i-1).
      !   u<0 (donor i):   edge = hr_x_work(i), dh = hl_x_work(i+1) - hr_x_work(i),
      !     curv3 = hr_x_work(i) + hl_x_work(i+1) - 2*htot(i).
      ! No `max(...,0)` clamp: a `ppm_limit_pos` parabola has a non-negative swept mean for CFL <= 1.
      do concurrent(j=1:ny, i=2:nx) local(u, cfl, dh_d, curv3_d, h_face)
         u = u_ice(i, j)
         if (u > 0.0_wp) then
            cfl = u*dt_adv*idxT(i - 1, j)
            h_face = hl_x_work(i, j)
            dh_d = hr_x_work(i - 1, j) - h_face
            curv3_d = hr_x_work(i - 1, j) + h_face - 2.0_wp*htot_work(i - 1, j)
            uhtot_work(i, j) = dy_cu(i, j)*u*volcfl_face(h_face, dh_d, curv3_d, cfl)
         else if (u < 0.0_wp) then
            cfl = (-u)*dt_adv*idxT(i, j)
            h_face = hr_x_work(i, j)
            dh_d = hl_x_work(i + 1, j) - h_face
            curv3_d = h_face + hl_x_work(i + 1, j) - 2.0_wp*htot_work(i, j)
            uhtot_work(i, j) = dy_cu(i, j)*u*volcfl_face(h_face, dh_d, curv3_d, cfl)
         else
            uhtot_work(i, j) = 0.0_wp
         end if
      end do
      do concurrent(j=1:ny)
         uhtot_work(1, j) = 0.0_wp
         uhtot_work(nx + 1, j) = 0.0_wp
      end do
      ! Physical wall faces (not just array edges) — mirrors
      ! `continuity_zonal_flux`'s wall-zeroing rationale: a moving ocean
      ! surface layer can leave a nonzero sampled velocity at the
      ! interior physical wall even on a closed-boundary configuration.
      ! Only a PHYSICAL, non-periodic tile edge is a wall (F1).
      if (wall_w) then
         do concurrent(j=1:ny)
            uhtot_work(nghost + 1, j) = 0.0_wp
         end do
      end if
      if (wall_e) then
         do concurrent(j=1:ny)
            uhtot_work(nghost + nx_phys + 1, j) = 0.0_wp
         end do
      end if

      ! ---- Proportionate category split (Adcroft reciprocal) ----
      do concurrent(j=1:ny, i=1:nx + 1, c=1:ncat) local(i_htot)
         if (uhtot_work(i, j) == 0.0_wp) then
            uh_out(i, j, c) = 0.0_wp
         else if (u_ice(i, j) >= 0.0_wp) then
            if (htot_work(i - 1, j) > 0.0_wp) then
               i_htot = 1.0_wp/htot_work(i - 1, j)
            else
               i_htot = 0.0_wp
            end if
            uh_out(i, j, c) = uhtot_work(i, j)*mca(i - 1, j, c)*i_htot
         else
            if (htot_work(i, j) > 0.0_wp) then
               i_htot = 1.0_wp/htot_work(i, j)
            else
               i_htot = 0.0_wp
            end if
            uh_out(i, j, c) = uhtot_work(i, j)*mca(i, j, c)*i_htot
         end if
      end do
   end subroutine ice_cat_flux_x_impl

   pure subroutine ice_cat_flux_y_impl(wet_T, dx_cv, idyT, v_ice, mca, htot_work, hl_y_work, &
                                       hr_y_work, vhtot_work, vh_out, dt_adv, nghost, ny_phys, &
                                       ncat, nx, ny, wall_s, wall_n)
      !! Meridional twin of `ice_cat_flux_x_impl`.  Same face-indexed edge
      !! STORAGE + swept orientation as `continuity_meridional_flux`
      !! (`rdb_continuity.F90:1159-1202`): `hl_y_work(i,j)` == north-face
      !! `h_face_left_y` (from the SOUTH cell `j-1`), `hr_y_work(i,j)` ==
      !! `h_face_right_y` (from the NORTH cell `j`).  CFL uses
      !! `IdyT(donor)` (SIS2 `vol_CFL=.false.` default).
      integer, intent(in) :: nghost, ny_phys, ncat, nx, ny
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: dx_cv(nx, ny + 1)
      real(wp), intent(in) :: idyT(nx, ny)
      real(wp), intent(in) :: v_ice(nx, ny + 1)
      real(wp), intent(in) :: mca(nx, ny, ncat)
      real(wp), intent(inout) :: htot_work(nx, ny)
      real(wp), intent(inout) :: hl_y_work(nx, ny + 1)
      real(wp), intent(inout) :: hr_y_work(nx, ny + 1)
      real(wp), intent(inout) :: vhtot_work(nx, ny + 1)
      real(wp), intent(out) :: vh_out(nx, ny + 1, ncat)
      real(wp), intent(in) :: dt_adv
      logical, intent(in) :: wall_s, wall_n
         !! Zero face `nghost+1` / `nghost+ny_phys+1`: only on a physical,
         !! non-periodic tile edge (F1, see the x twin).

      integer :: i, j, c
      real(wp) :: dh_m1, dh_0, dh_p1, h_left, h_right
      real(wp) :: hm2, hm1, h0, hp1, hp2
      real(wp) :: v, cfl, dh_d, curv3_d, h_face, i_htot

      do concurrent(j=1:ny, i=1:nx)
         htot_work(i, j) = sum(mca(i, j, :))
      end do

      do concurrent(j=3:ny - 2, i=1:nx) &
         local(dh_m1, dh_0, dh_p1, h_left, h_right, hm2, hm1, h0, hp1, hp2)
         h0 = htot_work(i, j)
         hm1 = ppm_mirror_h(htot_work(i, j - 1), h0, wet_T(i, j - 1))
         hp1 = ppm_mirror_h(htot_work(i, j + 1), h0, wet_T(i, j + 1))
         hm2 = ppm_mirror_h(htot_work(i, j - 2), hm1, wet_T(i, j - 2))
         hp2 = ppm_mirror_h(htot_work(i, j + 2), hp1, wet_T(i, j + 2))
         call ppm_limited_slope(hm2, hm1, h0, dh_m1)
         call ppm_limited_slope(hm1, h0, hp1, dh_0)
         call ppm_limited_slope(h0, hp1, hp2, dh_p1)
         dh_0 = dh_0*wet_T(i, j - 1)*wet_T(i, j)*wet_T(i, j + 1)
         h_left = 0.5_wp*(hm1 + h0) - (dh_0 - dh_m1)/6.0_wp
         h_right = 0.5_wp*(h0 + hp1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(h0, h_left, h_right)
         call ppm_limit_pos(h0, h_left, h_right, 0.0_wp)
         hr_y_work(i, j) = h_left
         hl_y_work(i, j + 1) = h_right
      end do
      ! Edge fallback — NOT `hr_y_work(:, 3)` (F2, see the x twin).
      do concurrent(i=1:nx)
         hl_y_work(i, 1) = htot_work(i, 1)
         hr_y_work(i, 1) = htot_work(i, 1)
         hl_y_work(i, 2) = htot_work(i, 1)
         hr_y_work(i, 2) = htot_work(i, 2)
         hl_y_work(i, 3) = htot_work(i, 2)
         hr_y_work(i, ny - 1) = htot_work(i, ny - 1)
         hl_y_work(i, ny) = htot_work(i, ny - 1)
         hr_y_work(i, ny) = htot_work(i, ny)
         hl_y_work(i, ny + 1) = htot_work(i, ny)
         hr_y_work(i, ny + 1) = htot_work(i, ny)
      end do

      ! Donor-edge orientation from `continuity_meridional_flux`:
      !   v>0 (donor j-1): edge = hl_y_work(i,j); dh = hr_y_work(i,j-1)
      !     - hl_y_work(i,j); curv3 = hr_y_work(i,j-1) + hl_y_work(i,j)
      !     - 2*htot(i,j-1).
      !   v<0 (donor j):   edge = hr_y_work(i,j); dh = hl_y_work(i,j+1)
      !     - hr_y_work(i,j); curv3 = hr_y_work(i,j) + hl_y_work(i,j+1)
      !     - 2*htot(i,j).
      ! No `max(...,0)` clamp (see the x-pass twin).
      do concurrent(j=2:ny, i=1:nx) local(v, cfl, dh_d, curv3_d, h_face)
         v = v_ice(i, j)
         if (v > 0.0_wp) then
            cfl = v*dt_adv*idyT(i, j - 1)
            h_face = hl_y_work(i, j)
            dh_d = hr_y_work(i, j - 1) - h_face
            curv3_d = hr_y_work(i, j - 1) + h_face - 2.0_wp*htot_work(i, j - 1)
            vhtot_work(i, j) = dx_cv(i, j)*v*volcfl_face(h_face, dh_d, curv3_d, cfl)
         else if (v < 0.0_wp) then
            cfl = (-v)*dt_adv*idyT(i, j)
            h_face = hr_y_work(i, j)
            dh_d = hl_y_work(i, j + 1) - h_face
            curv3_d = h_face + hl_y_work(i, j + 1) - 2.0_wp*htot_work(i, j)
            vhtot_work(i, j) = dx_cv(i, j)*v*volcfl_face(h_face, dh_d, curv3_d, cfl)
         else
            vhtot_work(i, j) = 0.0_wp
         end if
      end do
      do concurrent(i=1:nx)
         vhtot_work(i, 1) = 0.0_wp
         vhtot_work(i, ny + 1) = 0.0_wp
      end do
      if (wall_s) then
         do concurrent(i=1:nx)
            vhtot_work(i, nghost + 1) = 0.0_wp
         end do
      end if
      if (wall_n) then
         do concurrent(i=1:nx)
            vhtot_work(i, nghost + ny_phys + 1) = 0.0_wp
         end do
      end if

      do concurrent(j=1:ny + 1, i=1:nx, c=1:ncat) local(i_htot)
         if (vhtot_work(i, j) == 0.0_wp) then
            vh_out(i, j, c) = 0.0_wp
         else if (v_ice(i, j) >= 0.0_wp) then
            if (htot_work(i, j - 1) > 0.0_wp) then
               i_htot = 1.0_wp/htot_work(i, j - 1)
            else
               i_htot = 0.0_wp
            end if
            vh_out(i, j, c) = vhtot_work(i, j)*mca(i, j - 1, c)*i_htot
         else
            if (htot_work(i, j) > 0.0_wp) then
               i_htot = 1.0_wp/htot_work(i, j)
            else
               i_htot = 0.0_wp
            end if
            vh_out(i, j, c) = vhtot_work(i, j)*mca(i, j, c)*i_htot
         end if
      end do
   end subroutine ice_cat_flux_y_impl

   ! ----------------------------------------------------------------------
   ! (b) Snow masked by the co-located ice flux
   ! ----------------------------------------------------------------------

   pure subroutine ice_mask_snow_by_ice_impl(uh_ice, uh_snow, nfi, nfj, ncat)
      !! SIS2 `masking_uh=uh_ice` (`SIS_continuity.F90:1210-1215`):
      !! `uh_snow(I,c) = 0` wherever `uh_ice(I,c) == 0`.  Face-shaped
      !! array, works identically for the x-face `(nx+1,ny,ncat)` and
      !! y-face `(nx,ny+1,ncat)` layouts (caller passes the right
      !! extents).  `frac_neglect` (SIS2's second masking clause) is dead
      !! at SIS2's own default `frac_neglect=0` — not ported (D-noted in
      !! the module docstring).
      integer, intent(in) :: nfi, nfj, ncat
      real(wp), intent(in) :: uh_ice(nfi, nfj, ncat)
      real(wp), intent(inout) :: uh_snow(nfi, nfj, ncat)
      integer :: i, j, c

      do concurrent(j=1:nfj, i=1:nfi, c=1:ncat)
         if (uh_ice(i, j, c) == 0.0_wp) uh_snow(i, j, c) = 0.0_wp
      end do
   end subroutine ice_mask_snow_by_ice_impl

   ! ----------------------------------------------------------------------
   ! (c) PCM tracer riding: gather (face) then cell update
   ! ----------------------------------------------------------------------

   pure subroutine ice_gather_flux_x_impl(uh, val, tr_flux_x_work, ncat, nx, ny)
      !! Gather pass (race-free): `tr_flux_x_work(I,c) = val(donor of I,c)`, donor by the sign of the flux.
      !! `uh` is exactly 0 at the array-edge faces `I=1` and `I=nx+1`, so those faces fall back to the
      !! in-bounds neighbour rather than reading `val(0,j,c)`; the value is inert there. Reads `val`
      !! only, never writes it.
      integer, intent(in) :: ncat, nx, ny
      real(wp), intent(in) :: uh(nx + 1, ny, ncat)
      real(wp), intent(in) :: val(nx, ny, ncat)
      real(wp), intent(out) :: tr_flux_x_work(nx + 1, ny, ncat)
      integer :: i, j, c

      do concurrent(j=1:ny, i=1:nx + 1, c=1:ncat)
         if (i == 1) then
            tr_flux_x_work(i, j, c) = val(1, j, c)
         else if (i == nx + 1) then
            tr_flux_x_work(i, j, c) = val(nx, j, c)
         else if (uh(i, j, c) >= 0.0_wp) then
            tr_flux_x_work(i, j, c) = val(i - 1, j, c)
         else
            tr_flux_x_work(i, j, c) = val(i, j, c)
         end if
      end do
   end subroutine ice_gather_flux_x_impl

   pure subroutine ice_gather_flux_x_layer_impl(uh, val4, layer, tr_flux_x_work, ncat, nk, nx, ny)
      !! Layer-indexed twin of `ice_gather_flux_x_impl` for
      !! `enth_ice`/`sal_ice`/`enth_snow` (shape `(nx,ny,ncat,nk)`).
      integer, intent(in) :: layer, ncat, nk, nx, ny
      real(wp), intent(in) :: uh(nx + 1, ny, ncat)
      real(wp), intent(in) :: val4(nx, ny, ncat, nk)
      real(wp), intent(out) :: tr_flux_x_work(nx + 1, ny, ncat)
      integer :: i, j, c

      do concurrent(j=1:ny, i=1:nx + 1, c=1:ncat)
         if (i == 1) then
            tr_flux_x_work(i, j, c) = val4(1, j, c, layer)
         else if (i == nx + 1) then
            tr_flux_x_work(i, j, c) = val4(nx, j, c, layer)
         else if (uh(i, j, c) >= 0.0_wp) then
            tr_flux_x_work(i, j, c) = val4(i - 1, j, c, layer)
         else
            tr_flux_x_work(i, j, c) = val4(i, j, c, layer)
         end if
      end do
   end subroutine ice_gather_flux_x_layer_impl

   pure subroutine ice_ride_update_x_impl(iareaT, uh, tr_flux_x_work, mca, val, dt_adv, &
                                          ncat, nx, ny)
      !! Cell-update pass (race-free): SIS2's `advect_scalar_x` flux-form update with the `H_NEGLECT`
      !! guard (`SIS_tracer_advect.F90`), from the gathered donor values and the cell's own `mca`/`val`.
      !! `hnew` matches the mass-update kernel, so implied masses agree bitwise. Zero flux on both faces is
      !! a bitwise no-op. `hnew <= 0` holds; `0 < hnew < H_NEGLECT` adds `h_add = H_NEGLECT - hnew` with
      !! SIS2's `haddE`/`haddW` terms; `hnew >= H_NEGLECT` is the plain flux form.
      integer, intent(in) :: ncat, nx, ny
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: uh(nx + 1, ny, ncat)
      real(wp), intent(in) :: tr_flux_x_work(nx + 1, ny, ncat)
      real(wp), intent(in) :: mca(nx, ny, ncat)
      real(wp), intent(inout) :: val(nx, ny, ncat)
      real(wp), intent(in) :: dt_adv
      integer :: i, j, c
      real(wp) :: fw, fe, val_w, val_e, mca_old, hlst, dti, hnew, h_add, denom, i_htot
      real(wp) :: hlst_adj, haddw, hadde, fw_term, fe_term

      do concurrent(j=1:ny, i=1:nx, c=1:ncat) &
         local(fw, fe, val_w, val_e, mca_old, hlst, dti, hnew, h_add, denom, i_htot, &
               hlst_adj, haddw, hadde, fw_term, fe_term)
         fw = uh(i, j, c)
         fe = uh(i + 1, j, c)
         if (fw /= 0.0_wp .or. fe /= 0.0_wp) then
            val_w = tr_flux_x_work(i, j, c)
            val_e = tr_flux_x_work(i + 1, j, c)
            mca_old = mca(i, j, c)
            hlst = max(mca_old, 0.0_wp)
            dti = dt_adv*iareaT(i, j)
            hnew = mca_old - dti*(fe - fw)
            if (hnew <= 0.0_wp) then
               ! mass gone; hold val (inert — PR 4a massless convention)
               continue
            else if (hnew < H_NEGLECT_ICE_TRANSPORT) then
               h_add = H_NEGLECT_ICE_TRANSPORT - hnew
               denom = hlst + dti*(abs(fe) + abs(fw))
               if (denom > 0.0_wp) then
                  i_htot = 1.0_wp/denom
               else
                  i_htot = 0.0_wp
               end if
               hlst_adj = hlst + h_add*hlst*i_htot
               haddw = h_add*dti*abs(fw)*i_htot
               hadde = h_add*dti*abs(fe)*i_htot
               fe_term = fe*dti - hadde
               fw_term = fw*dti + haddw
               val(i, j, c) = (val(i, j, c)*hlst_adj - (fe_term*val_e - fw_term*val_w)) &
                              /H_NEGLECT_ICE_TRANSPORT
            else
               val(i, j, c) = (val(i, j, c)*mca_old - dti*(fe*val_e - fw*val_w))/hnew
            end if
         end if
      end do
   end subroutine ice_ride_update_x_impl

   pure subroutine ice_ride_update_x_layer_impl(iareaT, uh, tr_flux_x_work, mca, val4, layer, &
                                                dt_adv, ncat, nk, nx, ny)
      !! Layer-indexed twin of `ice_ride_update_x_impl` for
      !! `enth_ice`/`sal_ice`/`enth_snow` (shape `(nx,ny,ncat,nk)`).  Same
      !! algebra, applied to `val4(:,:,:,layer)`.
      integer, intent(in) :: ncat, nk, nx, ny
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: uh(nx + 1, ny, ncat)
      real(wp), intent(in) :: tr_flux_x_work(nx + 1, ny, ncat)
      real(wp), intent(in) :: mca(nx, ny, ncat)
      real(wp), intent(inout) :: val4(nx, ny, ncat, nk)
      integer, intent(in) :: layer
      real(wp), intent(in) :: dt_adv
      integer :: i, j, c
      real(wp) :: fw, fe, val_w, val_e, mca_old, hlst, dti, hnew, h_add, denom, i_htot
      real(wp) :: hlst_adj, haddw, hadde, fw_term, fe_term

      do concurrent(j=1:ny, i=1:nx, c=1:ncat) &
         local(fw, fe, val_w, val_e, mca_old, hlst, dti, hnew, h_add, denom, i_htot, &
               hlst_adj, haddw, hadde, fw_term, fe_term)
         fw = uh(i, j, c)
         fe = uh(i + 1, j, c)
         if (fw /= 0.0_wp .or. fe /= 0.0_wp) then
            val_w = tr_flux_x_work(i, j, c)
            val_e = tr_flux_x_work(i + 1, j, c)
            mca_old = mca(i, j, c)
            hlst = max(mca_old, 0.0_wp)
            dti = dt_adv*iareaT(i, j)
            hnew = mca_old - dti*(fe - fw)
            if (hnew <= 0.0_wp) then
               continue
            else if (hnew < H_NEGLECT_ICE_TRANSPORT) then
               h_add = H_NEGLECT_ICE_TRANSPORT - hnew
               denom = hlst + dti*(abs(fe) + abs(fw))
               if (denom > 0.0_wp) then
                  i_htot = 1.0_wp/denom
               else
                  i_htot = 0.0_wp
               end if
               hlst_adj = hlst + h_add*hlst*i_htot
               haddw = h_add*dti*abs(fw)*i_htot
               hadde = h_add*dti*abs(fe)*i_htot
               fe_term = fe*dti - hadde
               fw_term = fw*dti + haddw
               val4(i, j, c, layer) = (val4(i, j, c, layer)*hlst_adj - (fe_term*val_e - fw_term*val_w)) &
                                      /H_NEGLECT_ICE_TRANSPORT
            else
               val4(i, j, c, layer) = (val4(i, j, c, layer)*mca_old - dti*(fe*val_e - fw*val_w))/hnew
            end if
         end if
      end do
   end subroutine ice_ride_update_x_layer_impl

   pure subroutine ice_gather_flux_y_impl(vh, val, tr_flux_y_work, ncat, nx, ny)
      !! Meridional twin of `ice_gather_flux_x_impl`.
      integer, intent(in) :: ncat, nx, ny
      real(wp), intent(in) :: vh(nx, ny + 1, ncat)
      real(wp), intent(in) :: val(nx, ny, ncat)
      real(wp), intent(out) :: tr_flux_y_work(nx, ny + 1, ncat)
      integer :: i, j, c

      do concurrent(j=1:ny + 1, i=1:nx, c=1:ncat)
         if (j == 1) then
            tr_flux_y_work(i, j, c) = val(i, 1, c)
         else if (j == ny + 1) then
            tr_flux_y_work(i, j, c) = val(i, ny, c)
         else if (vh(i, j, c) >= 0.0_wp) then
            tr_flux_y_work(i, j, c) = val(i, j - 1, c)
         else
            tr_flux_y_work(i, j, c) = val(i, j, c)
         end if
      end do
   end subroutine ice_gather_flux_y_impl

   pure subroutine ice_gather_flux_y_layer_impl(vh, val4, layer, tr_flux_y_work, ncat, nk, nx, ny)
      !! Meridional twin of `ice_gather_flux_x_layer_impl`.
      integer, intent(in) :: layer, ncat, nk, nx, ny
      real(wp), intent(in) :: vh(nx, ny + 1, ncat)
      real(wp), intent(in) :: val4(nx, ny, ncat, nk)
      real(wp), intent(out) :: tr_flux_y_work(nx, ny + 1, ncat)
      integer :: i, j, c

      do concurrent(j=1:ny + 1, i=1:nx, c=1:ncat)
         if (j == 1) then
            tr_flux_y_work(i, j, c) = val4(i, 1, c, layer)
         else if (j == ny + 1) then
            tr_flux_y_work(i, j, c) = val4(i, ny, c, layer)
         else if (vh(i, j, c) >= 0.0_wp) then
            tr_flux_y_work(i, j, c) = val4(i, j - 1, c, layer)
         else
            tr_flux_y_work(i, j, c) = val4(i, j, c, layer)
         end if
      end do
   end subroutine ice_gather_flux_y_layer_impl

   pure subroutine ice_ride_update_y_impl(iareaT, vh, tr_flux_y_work, mca, val, dt_adv, &
                                          ncat, nx, ny)
      !! Meridional twin of `ice_ride_update_x_impl`.
      integer, intent(in) :: ncat, nx, ny
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: vh(nx, ny + 1, ncat)
      real(wp), intent(in) :: tr_flux_y_work(nx, ny + 1, ncat)
      real(wp), intent(in) :: mca(nx, ny, ncat)
      real(wp), intent(inout) :: val(nx, ny, ncat)
      real(wp), intent(in) :: dt_adv
      integer :: i, j, c
      real(wp) :: fs, fn, val_s, val_n, mca_old, hlst, dti, hnew, h_add, denom, i_htot
      real(wp) :: hlst_adj, hadds, haddn, fs_term, fn_term

      do concurrent(j=1:ny, i=1:nx, c=1:ncat) &
         local(fs, fn, val_s, val_n, mca_old, hlst, dti, hnew, h_add, denom, i_htot, &
               hlst_adj, hadds, haddn, fs_term, fn_term)
         fs = vh(i, j, c)
         fn = vh(i, j + 1, c)
         if (fs /= 0.0_wp .or. fn /= 0.0_wp) then
            val_s = tr_flux_y_work(i, j, c)
            val_n = tr_flux_y_work(i, j + 1, c)
            mca_old = mca(i, j, c)
            hlst = max(mca_old, 0.0_wp)
            dti = dt_adv*iareaT(i, j)
            hnew = mca_old - dti*(fn - fs)
            if (hnew <= 0.0_wp) then
               continue
            else if (hnew < H_NEGLECT_ICE_TRANSPORT) then
               h_add = H_NEGLECT_ICE_TRANSPORT - hnew
               denom = hlst + dti*(abs(fn) + abs(fs))
               if (denom > 0.0_wp) then
                  i_htot = 1.0_wp/denom
               else
                  i_htot = 0.0_wp
               end if
               hlst_adj = hlst + h_add*hlst*i_htot
               hadds = h_add*dti*abs(fs)*i_htot
               haddn = h_add*dti*abs(fn)*i_htot
               fn_term = fn*dti - haddn
               fs_term = fs*dti + hadds
               val(i, j, c) = (val(i, j, c)*hlst_adj - (fn_term*val_n - fs_term*val_s)) &
                              /H_NEGLECT_ICE_TRANSPORT
            else
               val(i, j, c) = (val(i, j, c)*mca_old - dti*(fn*val_n - fs*val_s))/hnew
            end if
         end if
      end do
   end subroutine ice_ride_update_y_impl

   pure subroutine ice_ride_update_y_layer_impl(iareaT, vh, tr_flux_y_work, mca, val4, layer, &
                                                dt_adv, ncat, nk, nx, ny)
      !! Layer-indexed twin of `ice_ride_update_y_impl` for
      !! `enth_ice`/`sal_ice`/`enth_snow` (shape `(nx,ny,ncat,nk)`).
      integer, intent(in) :: ncat, nk, nx, ny
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: vh(nx, ny + 1, ncat)
      real(wp), intent(in) :: tr_flux_y_work(nx, ny + 1, ncat)
      real(wp), intent(in) :: mca(nx, ny, ncat)
      real(wp), intent(inout) :: val4(nx, ny, ncat, nk)
      integer, intent(in) :: layer
      real(wp), intent(in) :: dt_adv
      integer :: i, j, c
      real(wp) :: fs, fn, val_s, val_n, mca_old, hlst, dti, hnew, h_add, denom, i_htot
      real(wp) :: hlst_adj, hadds, haddn, fs_term, fn_term

      do concurrent(j=1:ny, i=1:nx, c=1:ncat) &
         local(fs, fn, val_s, val_n, mca_old, hlst, dti, hnew, h_add, denom, i_htot, &
               hlst_adj, hadds, haddn, fs_term, fn_term)
         fs = vh(i, j, c)
         fn = vh(i, j + 1, c)
         if (fs /= 0.0_wp .or. fn /= 0.0_wp) then
            val_s = tr_flux_y_work(i, j, c)
            val_n = tr_flux_y_work(i, j + 1, c)
            mca_old = mca(i, j, c)
            hlst = max(mca_old, 0.0_wp)
            dti = dt_adv*iareaT(i, j)
            hnew = mca_old - dti*(fn - fs)
            if (hnew <= 0.0_wp) then
               continue
            else if (hnew < H_NEGLECT_ICE_TRANSPORT) then
               h_add = H_NEGLECT_ICE_TRANSPORT - hnew
               denom = hlst + dti*(abs(fn) + abs(fs))
               if (denom > 0.0_wp) then
                  i_htot = 1.0_wp/denom
               else
                  i_htot = 0.0_wp
               end if
               hlst_adj = hlst + h_add*hlst*i_htot
               hadds = h_add*dti*abs(fs)*i_htot
               haddn = h_add*dti*abs(fn)*i_htot
               fn_term = fn*dti - haddn
               fs_term = fs*dti + hadds
               val4(i, j, c, layer) = (val4(i, j, c, layer)*hlst_adj - (fn_term*val_n - fs_term*val_s)) &
                                      /H_NEGLECT_ICE_TRANSPORT
            else
               val4(i, j, c, layer) = (val4(i, j, c, layer)*mca_old - dti*(fn*val_n - fs*val_s))/hnew
            end if
         end if
      end do
   end subroutine ice_ride_update_y_layer_impl

   ! ----------------------------------------------------------------------
   ! (d) Mass update
   ! ----------------------------------------------------------------------

   pure subroutine ice_mass_update_x_impl(iareaT, uh, mca, dt_adv, nghost, nx_phys, ncat, nx, ny)
      !! SIS2 `:183-191`: `mca(c) -= dt_adv*iareaT*(uh(I)-uh(I-1))`,
      !! physical cells only.  No race (reads faces, writes cells).
      integer, intent(in) :: nghost, nx_phys, ncat, nx, ny
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: uh(nx + 1, ny, ncat)
      real(wp), intent(inout) :: mca(nx, ny, ncat)
      real(wp), intent(in) :: dt_adv
      integer :: i, j, c, i_lo, i_hi

      i_lo = nghost + 1
      i_hi = nghost + nx_phys

      do concurrent(j=1:ny, i=i_lo:i_hi, c=1:ncat)
         mca(i, j, c) = mca(i, j, c) - dt_adv*iareaT(i, j)*(uh(i + 1, j, c) - uh(i, j, c))
      end do
   end subroutine ice_mass_update_x_impl

   pure subroutine ice_mass_update_y_impl(iareaT, vh, mca, dt_adv, nghost, ny_phys, ncat, nx, ny)
      !! Meridional twin of `ice_mass_update_x_impl`.
      integer, intent(in) :: nghost, ny_phys, ncat, nx, ny
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: vh(nx, ny + 1, ncat)
      real(wp), intent(inout) :: mca(nx, ny, ncat)
      real(wp), intent(in) :: dt_adv
      integer :: i, j, c, j_lo, j_hi

      j_lo = nghost + 1
      j_hi = nghost + ny_phys

      do concurrent(j=j_lo:j_hi, i=1:nx, c=1:ncat)
         mca(i, j, c) = mca(i, j, c) - dt_adv*iareaT(i, j)*(vh(i, j + 1, c) - vh(i, j, c))
      end do
   end subroutine ice_mass_update_y_impl

   ! ----------------------------------------------------------------------
   ! Post-pass validity reduction (D7): fail-loud negativity/orphan-snow
   ! detection, GPU-safe (device reduction instead of an in-loop FATAL).
   ! ----------------------------------------------------------------------

   pure subroutine ice_validity_reduce_impl(mca_ice, mca_snow, nghost, nx_phys, ny_phys, &
                                            ncat, nx, ny, ok)
      !! `ok = .false.` when `min(mca_ice) < 0`, `min(mca_snow) < 0`, or
      !! an "orphan snow" cell exists (`mca_snow > 0` where `mca_ice <= 0`
      !! by more than `H_NEGLECT_ICE_TRANSPORT`) — SIS2 FATALs on any of
      !! these; ported as a post-pass reduction (GPU-safe fail-loud, D7)
      !! rather than an in-loop abort.  Physical cells only.
      integer, intent(in) :: nghost, nx_phys, ny_phys, ncat, nx, ny
      real(wp), intent(in) :: mca_ice(nx, ny, ncat)
      real(wp), intent(in) :: mca_snow(nx, ny, ncat)
      logical, intent(out) :: ok
      integer :: i, j, c, i_lo, i_hi, j_lo, j_hi
      real(wp) :: min_ice, min_snow, max_orphan

      i_lo = nghost + 1
      i_hi = nghost + nx_phys
      j_lo = nghost + 1
      j_hi = nghost + ny_phys

      min_ice = 0.0_wp
      min_snow = 0.0_wp
      max_orphan = 0.0_wp
      do concurrent(c=1:ncat, j=j_lo:j_hi, i=i_lo:i_hi) reduce(min:min_ice, min_snow)
         min_ice = min(min_ice, mca_ice(i, j, c))
         min_snow = min(min_snow, mca_snow(i, j, c))
      end do
      do concurrent(c=1:ncat, j=j_lo:j_hi, i=i_lo:i_hi) reduce(max:max_orphan)
         if (mca_ice(i, j, c) <= 0.0_wp) then
            max_orphan = max(max_orphan, mca_snow(i, j, c))
         end if
      end do

      ok = (min_ice >= 0.0_wp) .and. (min_snow >= 0.0_wp) &
           .and. (max_orphan <= H_NEGLECT_ICE_TRANSPORT)
   end subroutine ice_validity_reduce_impl

   ! ======================================================================
   ! Phase 3: CAS -> IST
   ! ======================================================================

   pure subroutine ice_cas_to_ist_impl(wet_mask, areaT, mca_ice, mca_snow, part_size, m_ice, &
                                       m_snow, mh_lim, roll_factor, nghost, ncat, nx, ny)
      !! SIS2 `cell_ave_state_to_ice_state`. Per cell and category: pre-floor, optional thin-ice rolling
      !! (`roll_factor > 0`), general floor, then re-derive `part_size(c) = mca_ice(c)/m_ice(c)` and the
      !! per-ice-area `m_snow`. `part_size(0) = 1 - sum_c part_size(c)` may be negative here;
      !! `ice_compress_impl` restores `>= 0`. Rolling is a VOLUME-vs-VOLUME test (checked against
      !! `SIS_transport.F90`), `roll_factor*h_eff**3 > (mca_ice/ICE_RHO_ICE)*areaT`, with `h_eff = m_ice/ICE_RHO_ICE`.
      !! `areaT` does not cancel and is kept explicitly.
      integer, intent(in) :: nghost, ncat, nx, ny
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: mca_ice(nx, ny, ncat)
      real(wp), intent(in) :: mca_snow(nx, ny, ncat)
      real(wp), intent(inout) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(inout) :: m_ice(nx, ny, ncat)
      real(wp), intent(inout) :: m_snow(nx, ny, ncat)
      real(wp), intent(in) :: mh_lim(ncat + 1)
      real(wp), intent(in) :: roll_factor
      integer :: i, j, c, i_lo, i_hi, j_lo, j_hi
      real(wp) :: h_eff, ice_vol, part_sum

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi, c=1:ncat) local(h_eff, ice_vol)
         if (wet_mask(i, j) > 0.5_wp) then
            if (c == 1 .and. mca_ice(i, j, 1) > 0.0_wp .and. m_ice(i, j, 1) < mh_lim(1)) then
               m_ice(i, j, 1) = mh_lim(1)
            end if
            if (mca_ice(i, j, c) > 0.0_wp) then
               if (roll_factor > 0.0_wp) then
                  h_eff = m_ice(i, j, c)/ICE_RHO_ICE
                  ice_vol = (mca_ice(i, j, c)/ICE_RHO_ICE)*areaT(i, j)
                  if (roll_factor*h_eff**3 > ice_vol) then
                     m_ice(i, j, c) = max(mh_lim(1), &
                                          ICE_RHO_ICE*sqrt(ice_vol/(roll_factor*h_eff)))
                  end if
               end if
               if (m_ice(i, j, c) < mh_lim(1)) m_ice(i, j, c) = mh_lim(1)
               part_size(i, j, c) = mca_ice(i, j, c)/m_ice(i, j, c)
               m_snow(i, j, c) = m_ice(i, j, c)*(mca_snow(i, j, c)/mca_ice(i, j, c))
            else
               part_size(i, j, c) = 0.0_wp
               m_ice(i, j, c) = 0.0_wp
               m_snow(i, j, c) = 0.0_wp
               ! enth/sal held (inert — massless convention)
            end if
         end if
      end do
      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(part_sum, c)
         if (wet_mask(i, j) > 0.5_wp) then
            part_sum = 0.0_wp
            do c = 1, ncat
               part_sum = part_sum + part_size(i, j, c)
            end do
            part_size(i, j, 0) = 1.0_wp - part_sum
         end if
      end do
   end subroutine ice_cas_to_ist_impl

   ! ======================================================================
   ! Phase 4: compress_ice
   ! ======================================================================

   pure subroutine ice_compress_impl(wet_mask, part_size, m_ice, m_snow, enth_ice, enth_snow, &
                                     sal_ice, mh_lim, nghost, ncat, nk, nx, ny, ok)
      !! Outer per-cell dispatch: one `do concurrent(j,i)` over physical cells with a `wet_mask` inner gate,
      !! serial in category. The per-cell algorithm is INLINED (`ice_compress_cell_inline`) rather than
      !! called with a slice, since `part_size(i,j,:)` is non-contiguous and a device routine cannot take it
      !! safely. `ok` is a `reduce(min:)`: a top-category overflow that SIS2 treats as FATAL clears it here.
      integer, intent(in) :: nghost, ncat, nk, nx, ny
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(inout) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(inout) :: m_ice(nx, ny, ncat)
      real(wp), intent(inout) :: m_snow(nx, ny, ncat)
      real(wp), intent(inout) :: enth_ice(nx, ny, ncat, nk)
      real(wp), intent(inout) :: enth_snow(nx, ny, ncat, 1)
      real(wp), intent(inout) :: sal_ice(nx, ny, ncat, nk)
      real(wp), intent(in) :: mh_lim(ncat + 1)
      logical, intent(out) :: ok
      integer :: i, j, i_lo, i_hi, j_lo, j_hi
      real(wp) :: ok_acc
      logical :: cell_ok

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      ok_acc = 1.0_wp
      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(cell_ok) reduce(min:ok_acc)
         if (wet_mask(i, j) > 0.5_wp) then
            call ice_compress_cell_inline(part_size, m_ice, m_snow, enth_ice, &
                                          enth_snow, sal_ice, mh_lim, i, j, ncat, &
                                          nk, nx, ny, cell_ok)
            if (.not. cell_ok) ok_acc = min(ok_acc, 0.0_wp)
         end if
      end do
      ok = (ok_acc > 0.5_wp)
   end subroutine ice_compress_impl

   pure subroutine ice_compress_cell_inline(part_size, m_ice, m_snow, enth_ice, enth_snow, &
                                            sal_ice, mh_lim, i, j, ncat, nk, nx, ny, ok)
      !$omp declare target
      !! Device twin of `ice_transport_compress_cell`: full device-present arrays plus scalar `(i,j)`,
      !! with no array sections. KEEP IN SYNC: any change to the compaction logic must be mirrored in the
      !! host twin, since the unit test drives only the host twin. It recomputes `mca_this = part*m_ice`
      !! each iteration, so after a transfer it differs from the host twin at round-off; both conserve
      !! `sum_c part*m`.
      integer, intent(in) :: i, j, ncat, nk, nx, ny
      real(wp), intent(inout) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(inout) :: m_ice(nx, ny, ncat)
      real(wp), intent(inout) :: m_snow(nx, ny, ncat)
      real(wp), intent(inout) :: enth_ice(nx, ny, ncat, nk)
      real(wp), intent(inout) :: enth_snow(nx, ny, ncat, 1)
      real(wp), intent(inout) :: sal_ice(nx, ny, ncat, nk)
      real(wp), intent(in) :: mh_lim(ncat + 1)
      logical, intent(out) :: ok

      integer :: c, l
      real(wp) :: excess, ratio, f, part_sum
      real(wp) :: mca_this, msnow_this, mca_next, msnow_next
      real(wp) :: mca_old, trans, mnew, msnew

      ok = .true.
      if (part_size(i, j, 0) >= 0.0_wp) return

      excess = -part_size(i, j, 0)
      part_size(i, j, 0) = 0.0_wp

      ! No pre-materialized per-category mca/msnow arrays (ncat is not a
      ! compile-time bound — CLAUDE.md fixed-size-locals rule for
      ! `!$acc routine seq`).  Each iteration recomputes `mca_this`
      ! (category c) and `mca_next` (category c+1) FRESH from
      ! `part_size*m_ice`, BEFORE this iteration's own mutations — since
      ! the cascade only ever reads/writes categories c and c+1 at step
      ! c, and category c+1 has not yet been touched by any earlier
      ! iteration, this reproduces the array-based algorithm exactly
      ! (verified against the Python prototype, both branches, to full
      ! precision).
      do c = 1, ncat - 1
         mca_this = part_size(i, j, c)*m_ice(i, j, c)
         if (excess > 0.0_wp .and. mca_this > 0.0_wp) then
            msnow_this = part_size(i, j, c)*m_snow(i, j, c)
            ratio = m_ice(i, j, c)/mh_lim(c + 1)
            if (part_size(i, j, c)*(1.0_wp - ratio) >= excess) then
               f = part_size(i, j, c)/(part_size(i, j, c) - excess)
               m_ice(i, j, c) = m_ice(i, j, c)*f
               m_snow(i, j, c) = m_snow(i, j, c)*f
               part_size(i, j, c) = part_size(i, j, c) - excess
               excess = 0.0_wp
            else
               excess = excess - part_size(i, j, c)*(1.0_wp - ratio)
               if (mca_this > MASS_NEGLECT_ICE_TRANSPORT) then
                  mca_next = part_size(i, j, c + 1)*m_ice(i, j, c + 1)
                  msnow_next = part_size(i, j, c + 1)*m_snow(i, j, c + 1)
                  part_size(i, j, c + 1) = part_size(i, j, c + 1) + part_size(i, j, c)*ratio
                  mca_old = mca_next
                  trans = mca_this
                  mnew = mca_next + mca_this
                  if (part_size(i, j, c + 1) > MASS_NEGLECT_ICE_TRANSPORT) then
                     m_ice(i, j, c + 1) = mnew/part_size(i, j, c + 1)
                  else if (trans > mca_old) then
                     part_size(i, j, c + 1) = mnew/mh_lim(c + 1)
                     m_ice(i, j, c + 1) = mh_lim(c + 1)
                  else
                     part_size(i, j, c + 1) = mnew/m_ice(i, j, c + 1)
                  end if
                  msnew = msnow_next + msnow_this
                  if (part_size(i, j, c + 1) > 0.0_wp) then
                     m_snow(i, j, c + 1) = msnew/part_size(i, j, c + 1)
                  else
                     m_snow(i, j, c + 1) = 0.0_wp
                  end if
                  if (trans > 0.0_wp .and. mnew > 0.0_wp) then
                     do l = 1, nk
                        enth_ice(i, j, c + 1, l) = (trans*enth_ice(i, j, c, l) &
                                                    + mca_old*enth_ice(i, j, c + 1, l))/mnew
                        sal_ice(i, j, c + 1, l) = (trans*sal_ice(i, j, c, l) &
                                                   + mca_old*sal_ice(i, j, c + 1, l))/mnew
                     end do
                  end if
                  if (msnow_this > 0.0_wp .and. msnew > 0.0_wp) then
                     enth_snow(i, j, c + 1, 1) = ((msnew - msnow_this)*enth_snow(i, j, c + 1, 1) &
                                                  + msnow_this*enth_snow(i, j, c, 1))/msnew
                  end if
               end if
               m_ice(i, j, c) = 0.0_wp
               m_snow(i, j, c) = 0.0_wp
               part_size(i, j, c) = 0.0_wp
            end if
         end if
      end do

      if (excess > 0.0_wp) then
         c = ncat
         ! Fail-loud (D7) when the top category cannot absorb the leftover
         ! excess: (a) SIS2's own consistency check (`part(ncat) <= 1 .and.
         ! excess > 2*ncat*eps`), PLUS (b) `part(ncat) <= excess` — the
         ! in-place compaction `f = part/(part-excess)` has a NEGATIVE (or,
         ! at the exact `part(ncat) == excess` tie, ZERO) denominator there
         ! and would flip `m_ice(ncat)` large-negative or divide by zero
         ! (SIS2 has the same hole; guarding it is strictly safer and the
         ! Phase-2 mca-only reduction cannot catch a compress-produced
         ! negative).
         if ((part_size(i, j, c) <= 1.0_wp .and. excess > 2.0_wp*real(ncat, wp)*epsilon(1.0_wp)) &
             .or. part_size(i, j, c) <= excess) then
            ok = .false.
            return
         end if
         f = part_size(i, j, c)/(part_size(i, j, c) - excess)
         m_ice(i, j, c) = m_ice(i, j, c)*f
         m_snow(i, j, c) = m_snow(i, j, c)*f
         part_size(i, j, c) = part_size(i, j, c) - excess
      end if

      part_sum = 0.0_wp
      do c = 1, ncat
         part_sum = part_sum + part_size(i, j, c)
      end do
      part_size(i, j, 0) = max(1.0_wp - part_sum, 0.0_wp)
   end subroutine ice_compress_cell_inline

   pure subroutine ice_transport_compress_cell(part_size, m_ice, m_snow, enth_ice, enth_snow, &
                                               sal_ice, mh_lim, ncat, nk, ok)
      !! Host twin of `ice_compress_cell_inline` and the unit-testable seam (small standalone per-cell
      !! arrays, no `!$acc routine seq`). KEEP IN SYNC with the device twin. SIS2 `compress_ice`, no-ridge
      !! default, ponds dropped. Thinnest-first over `c = 1..ncat-1` with `excess = -part_size(0)`: a category
      !! that can absorb the excess compacts in place; otherwise its mass moves to `c+1` with mass-weighted
      !! tracer merges. The top category compacts in place; `ok = .false.` on inconsistency. Tracer merges run
      !! inside the cascade (divergence D8 from SIS2's post-loop `advect_tracers_thicker`).
      !! Cell epilogue: `part_size(0) = max(1 - sum_c part_size(c), 0)`.
      integer, intent(in) :: ncat, nk
      real(wp), intent(inout) :: part_size(0:ncat)
      real(wp), intent(inout) :: m_ice(ncat)
      real(wp), intent(inout) :: m_snow(ncat)
      real(wp), intent(inout) :: enth_ice(ncat, nk)
      real(wp), intent(inout) :: enth_snow(ncat, 1)
      real(wp), intent(inout) :: sal_ice(ncat, nk)
      real(wp), intent(in) :: mh_lim(ncat + 1)
      logical, intent(out) :: ok

      integer :: c, l
      real(wp) :: excess, ratio, f, part_sum
      real(wp) :: mca_c(ncat), msnow_c(ncat)
      real(wp) :: mca_old, trans, mnew, msnew

      ok = .true.
      if (part_size(0) >= 0.0_wp) return

      excess = -part_size(0)
      part_size(0) = 0.0_wp
      do c = 1, ncat
         mca_c(c) = part_size(c)*m_ice(c)
         msnow_c(c) = part_size(c)*m_snow(c)
      end do

      do c = 1, ncat - 1
         if (excess > 0.0_wp .and. mca_c(c) > 0.0_wp) then
            ratio = m_ice(c)/mh_lim(c + 1)
            if (part_size(c)*(1.0_wp - ratio) >= excess) then
               f = part_size(c)/(part_size(c) - excess)
               m_ice(c) = m_ice(c)*f
               m_snow(c) = m_snow(c)*f
               part_size(c) = part_size(c) - excess
               excess = 0.0_wp
            else
               excess = excess - part_size(c)*(1.0_wp - ratio)
               if (mca_c(c) > MASS_NEGLECT_ICE_TRANSPORT) then
                  part_size(c + 1) = part_size(c + 1) + part_size(c)*ratio
                  mca_old = mca_c(c + 1)
                  trans = mca_c(c)
                  mca_c(c + 1) = mca_c(c + 1) + mca_c(c)
                  if (part_size(c + 1) > MASS_NEGLECT_ICE_TRANSPORT) then
                     m_ice(c + 1) = mca_c(c + 1)/part_size(c + 1)
                  else if (trans > mca_old) then
                     part_size(c + 1) = mca_c(c + 1)/mh_lim(c + 1)
                     m_ice(c + 1) = mh_lim(c + 1)
                  else
                     part_size(c + 1) = mca_c(c + 1)/m_ice(c + 1)
                  end if
                  msnow_c(c + 1) = msnow_c(c + 1) + msnow_c(c)
                  if (part_size(c + 1) > 0.0_wp) then
                     m_snow(c + 1) = msnow_c(c + 1)/part_size(c + 1)
                  else
                     m_snow(c + 1) = 0.0_wp
                  end if
                  mnew = trans + mca_old
                  if (trans > 0.0_wp .and. mnew > 0.0_wp) then
                     do l = 1, nk
                        enth_ice(c + 1, l) = (trans*enth_ice(c, l) + mca_old*enth_ice(c + 1, l))/mnew
                        sal_ice(c + 1, l) = (trans*sal_ice(c, l) + mca_old*sal_ice(c + 1, l))/mnew
                     end do
                  end if
                  msnew = msnow_c(c + 1)
                  if (msnow_c(c) > 0.0_wp .and. msnew > 0.0_wp) then
                     enth_snow(c + 1, 1) = ((msnew - msnow_c(c))*enth_snow(c + 1, 1) &
                                            + msnow_c(c)*enth_snow(c, 1))/msnew
                  end if
               end if
               mca_c(c) = 0.0_wp
               msnow_c(c) = 0.0_wp
               m_ice(c) = 0.0_wp
               m_snow(c) = 0.0_wp
               part_size(c) = 0.0_wp
            end if
         end if
      end do

      if (excess > 0.0_wp) then
         c = ncat
         ! Same top-category fail-loud as `ice_compress_cell_inline`,
         ! incl. the `part(ncat) <= excess` negative-or-zero-denominator guard
         ! (the `==` tie is the exact zero-denominator divide).
         if ((part_size(c) <= 1.0_wp .and. excess > 2.0_wp*real(ncat, wp)*epsilon(1.0_wp)) &
             .or. part_size(c) <= excess) then
            ok = .false.
            return
         end if
         f = part_size(c)/(part_size(c) - excess)
         m_ice(c) = m_ice(c)*f
         m_snow(c) = m_snow(c)*f
         part_size(c) = part_size(c) - excess
      end if

      part_sum = 0.0_wp
      do c = 1, ncat
         part_sum = part_sum + part_size(c)
      end do
      part_size(0) = max(1.0_wp - part_sum, 0.0_wp)
   end subroutine ice_transport_compress_cell

end module rdb_ice_transport
