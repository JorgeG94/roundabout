!! Sponge relaxation kernel.
module rdb_ocean_sponge
   !! Every exp/cos here is the module-local `rdb_sm_*` body, so a cell's value does not depend on
   !! its vector position or tile.
   !!
   !! Two sponge implementations share this module.
   !!
   !! LEGACY BAND PATH (`ocean_sponge_apply` / `ocean_sponge_apply_tracers`, `[ocean.bc]`):
   !! dissipates outgoing waves in a band of cells next to an `OBC_SPONGE` edge. Per-edge
   !! `sponge_width` (cells) and `sponge_strength` (1/s) give `du/dt += -tau*u` with `tau` a cosine
   !! ramp from 0 at the interior to `sponge_strength` at the outer edge, toward zero momentum and a
   !! scalar per-edge tracer target. This is what `[ocean.sponge] enable=false` (default) runs. The
   !! tracer relaxation's S/T increments are mirrored into `ms%salt_budget_sponge` /
   !! `heat_budget_sponge` (side channel only) so the console budget closes with
   !! `sponge_relax_tracers = .true.`.
   !!
   !! MAP-DRIVEN PATH (`ocean_sponge_t` + `ocean_sponge_apply_maps`, `[ocean.sponge] enable=true`):
   !! a per-cell inverse-damping-time map (`idamp_h`/`idamp_u`/`idamp_v`, 1/s; `Idamp = 0` IS the
   !! sponge mask) relaxes momentum toward 3-D `u_ref`/`v_ref` and every registered tracer toward a
   !! 3-D `ref_tracer(i,j,k,it)` concentration. `damp_source="band"` (the only implemented source)
   !! fills the maps from a ramp off every `OBC_SPONGE` edge at the same cell/u-face/v-face offsets
   !! as the legacy kernel, so `ramp="cosine"` is physically the legacy band (see
   !! `sponge_source_is_implemented`, `rdb_ocean_setup::configure_ocean_sponge`). `ramp="linear"`
   !! gives ISOMIP+ Eq. (20)'s linear rise (`sponge_band_alpha`).
   !!
   !! Two reference states:
   !!   * `target_source="ic"` (default) snapshots the seeded initial condition via
   !!     `ocean_sponge_snapshot_reference` (a parent climatology can be supplied via
   !!     `[ocean.zinit]`).
   !!   * `target_source="linear_z"` is an analytic affine geopotential T(z)/S(z) profile,
   !!     re-evaluated on the live layer geometry once per outer step by
   !!     `ocean_sponge_refresh_target`; it is independent of the IC (ISOMIP+ Ocean1/Ocean2).
   !!     Non-S/T tracers and `u_ref`/`v_ref` still come from the IC snapshot.
   !!
   !! Divergences from MOM6's ALE sponge:
   !!   1. Exponential relaxation `decay = rdb_sm_exp(-Idamp*dt); phi <- decay*phi +
   !!      (1-decay)*phi_ref` (exact for constant phi_ref, unconditionally stable, monotone)
   !!      instead of MOM6's backward Euler `I1pdamp = 1/(1+Idamp*dt)`.
   !!   2. Dense `(nx,ny)`/`(nx,ny,nz)` maps, not MOM6's compressed-column `Iresttime_col` /
   !!      `Ref_val%p(k,c)`: a gather/scatter indirection is worse than `idamp=0` (one multiply,
   !!      race-free `do concurrent`) on GPU.
   !!   3. Under `target_source="ic"` the reference is snapshotted ONCE on model layers at seed
   !!      time, not held on a source z-grid and remapped every apply (MOM6 `Ref_dz` +
   !!      `remapping_core_h`). Valid because the ALE remap pins layer depths to the coordinate
   !!      every thermo step. It needs the SEED to be on the coordinate already, since the
   !!      snapshot runs before the first regrid: `z_fixed` + `[ocean.zinit]` seeds on its target
   !!      (`ocean_state_seed_from_cfg`); other seeds snapshot on the seed layers (`z_fixed` with a
   !!      per-layer-index `[tracer]` IC is one; `zstar_full`, `rho` and `hycom` are unchecked).
   !!      `linear_z` rebuilds the profile on the live geometry every outer step instead.
   !!   4. Applied at `dt` (every RK2 stage), not MOM6's diabatic/thermo cadence.
   !!
   !! Restart contract (mirrors `rdb_ocean_surface_flux`): the `idamp_*` maps and `ref_*` fields are
   !! NOT in the restart registry. The maps are a pure function of config + geometry; the
   !! reference is re-derived from the re-seeded IC on every resume via
   !! `ocean_sponge_snapshot_reference`, called BEFORE the restart read (see `rdb_driver.F90`), so
   !! `target_source="ic"` means the IC, not the resumed state
   !! (`test_ocean_sponge::sponge_reference_is_the_ic_not_the_restart`).
   use rdb_constants, only: wp, H_DIV_EPS, H_VANISHED
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, OBC_SPONGE
   use rdb_mem_report, only: arr_bytes
   implicit none
   private

   public :: ocean_sponge_apply
   public :: ocean_sponge_apply_tracers
   public :: ocean_sponge_t
   public :: ocean_sponge_apply_maps
   public :: ocean_sponge_snapshot_reference
   public :: ocean_sponge_refresh_target
   public :: sponge_band_alpha
   public :: SPONGE_RAMP_COSINE, SPONGE_RAMP_LINEAR

   integer, parameter :: SPONGE_RAMP_COSINE = 0
      !! `[ocean.sponge] ramp = "cosine"` (default): the legacy band
      !! kernel's `0.5*(1 + rdb_sm_cos(pi*d/band))`.
   integer, parameter :: SPONGE_RAMP_LINEAR = 1
      !! `[ocean.sponge] ramp = "linear"`: `(band - d - 0.5)/band`.

   type :: ocean_sponge_t
      !! Map-driven sponge state: per-cell `Idamp` [1/s] + a 3-D reference
      !! state. See the module docstring for the physics + the MOM6
      !! divergences. Value-semantics slot (no `CS` pointer, no
      !! `associated(CS)` guards): a plain handle owned by `ocean_state_t`.
      logical :: is_init = .false.
          !! True once `init` has run (called only when `enable`, so a disabled sponge never
          !! allocates `ref_tracer`).
      logical :: enable = .false.
          !! Master switch. Default `.false.` runs the legacy band kernels.
      logical :: relax_uv = .true.
          !! Relax `u_face_x_layer`/`v_face_y_layer` toward `u_ref`/`v_ref`. Default `.true.`
          !! matches the legacy path; MOM6's `SPONGE_UV` defaults `.false.` (divergence).
      logical :: relax_tracers = .true.
         !! Relax every registered tracer's concentration toward
         !! `ref_tracer`.
      logical :: relax_h = .false.
          !! Interior-interface thickness damping. Not implemented: `enable=.true.,
          !! relax_h=.true.` aborts fail-loud at `validate_config`.
      character(len=16) :: damp_source = "band"
          !! How `idamp_h`/`idamp_u`/`idamp_v` are filled. `"band"` (the only implemented value):
          !! cosine ramp from every `OBC_SPONGE` edge, summed at overlaps. `"file"` aborts at
          !! `validate_config`.
      character(len=16) :: target_source = "ic"
          !! Reference-state source. `"ic"`: `ocean_sponge_snapshot_reference` copies the seeded
          !! initial condition. `"linear_z"`: the analytic affine geopotential profile below,
          !! re-evaluated on the live layer geometry once per outer step by
          !! `ocean_sponge_refresh_target`. `"file"` aborts at `validate_config`.
      real(wp) :: lin_t_ref = 0.0_wp
         !! `target_source="linear_z"`: T (degC) at the `z = 0` datum.
      real(wp) :: lin_dt_dz = 0.0_wp
         !! `target_source="linear_z"`: dT/dz (degC/m), **z positive UP**.
      real(wp) :: lin_s_ref = 35.0_wp
         !! `target_source="linear_z"`: S (PSU) at the `z = 0` datum.
      real(wp) :: lin_ds_dz = 0.0_wp
         !! `target_source="linear_z"`: dS/dz (PSU/m), z positive UP.
      integer :: idx_t = 0
          !! Tracer-registry index of temperature, latched at configure so the per-step refresh
          !! needs no registry walk. `0` = not registered, refresh skipped.
      integer :: idx_s = 0
         !! Tracer-registry index of salinity; see `idx_t`.
      integer :: n_tracers = 0
         !! Registered tracer count — sizes `ref_tracer`'s 4th dimension.
      real(wp), allocatable :: idamp_h(:, :)
          !! Inverse damping time for tracers, 1/s, shape `(nx_total, ny_total)`. Zero outside the
          !! sponge and in every ghost cell: `Idamp = 0` IS the sponge mask.
      real(wp), allocatable :: idamp_u(:, :)
         !! Inverse damping time for `u_face_x_layer`, 1/s, shape
         !! `(nx_total+1, ny_total)` (matches the u-face stagger).
      real(wp), allocatable :: idamp_v(:, :)
         !! Inverse damping time for `v_face_y_layer`, 1/s, shape
         !! `(nx_total, ny_total+1)` (matches the v-face stagger).
      real(wp), allocatable :: ref_tracer(:, :, :, :)
         !! Reference tracer CONCENTRATION (not content) — PSU, degC, ... per
         !! the registered tracer's own units — shape `(nx_total, ny_total,
         !! nz, n_tracers)`, indexed by the multilayer tracer-registry
         !! index (matches `ms%idx_salinity` / `ms%idx_temperature`).
      real(wp), allocatable :: u_ref(:, :, :)
         !! Reference x-velocity, shape `(nx_total+1, ny_total, nz)` —
         !! matches `ms%u_face_x_layer`.
      real(wp), allocatable :: v_ref(:, :, :)
         !! Reference y-velocity, shape `(nx_total, ny_total+1, nz)` —
         !! matches `ms%v_face_y_layer`.
      real(wp), allocatable :: z_top(:, :)
          !! Geopotential DEPTH of the column top (m, positive down), shape `(nx_total, ny_total)`:
          !! 0 in the open ocean, `metrics%z_draft(i,j)` under an ice shelf. Latched once at
          !! configure (the draft is static); same role as `z_top` in
          !! `rdb_ocean_z_init::build_z_ctr`.
   contains
      procedure, non_overridable :: init => ocean_sponge_init
      procedure, non_overridable :: destroy => ocean_sponge_destroy
      procedure, non_overridable :: enter_data => ocean_sponge_enter_data
      procedure, non_overridable :: exit_data => ocean_sponge_exit_data
      procedure, non_overridable :: bytes => ocean_sponge_bytes
   end type ocean_sponge_t

   ! Position-independent exp/cos (`rdb_sm_*`): the band ramp and the decay
   ! factors must not depend on a cell's place in a vector loop or tile.
#include "rdb_safe_math_consts.inc"

   ! Persistent kernel workspaces: the exp/cos weights depend only on geometry + (strength, dt),
   ! so they are evaluated once per distinct key / once per call. Allocated lazily,
   ! device-mapped at allocation, freed by `sponge_workspace_cleanup` (from `destroy`/`exit_data`).
   real(wp), allocatable, save :: band_decay(:, :)
      !! Legacy band path: `exp(-strength*alpha(d)*dt)` for band position
      !! `d = 0..band_cap-1`, one column per edge (1 W, 2 E, 3 S, 4 N).
   integer, save :: band_cap = 0
      !! Rows allocated in `band_decay`.
   integer, save :: band_key_n(4) = -1
      !! Band width the column was last filled for (key; `-1` = never).
   real(wp), save :: band_key_s(4) = 0.0_wp
      !! Strength the column was last filled for.
   real(wp), save :: band_key_dt(4) = -1.0_wp
      !! Time step the column was last filled for.
   real(wp), allocatable, save :: map_decay(:, :)
      !! Map-driven path: per-cell `exp(-Idamp*dt)` for the map being applied
      !! (u, v, then h reuse the one buffer), shape `(map_nx, map_ny)`.
   integer, save :: map_nx = 0, map_ny = 0
      !! Extents of `map_decay`.

contains

   subroutine sponge_workspace_cleanup()
      !! Release the persistent sponge workspaces (device first).  Idempotent.
      if (allocated(band_decay)) then
         !$acc exit data delete(band_decay)
         deallocate (band_decay)
      end if
      if (allocated(map_decay)) then
         !$acc exit data delete(map_decay)
         deallocate (map_decay)
      end if
      band_cap = 0
      map_nx = 0
      map_ny = 0
      band_key_n = -1
      band_key_s = 0.0_wp
      band_key_dt = -1.0_wp
   end subroutine sponge_workspace_cleanup

   subroutine band_decay_ensure(e, band, strength, dt)
       !! Make `band_decay(0:band-1, e)` hold `rdb_sm_exp(-(strength*alpha)*dt)` with
       !! `alpha = 0.5*(1 + rdb_sm_cos(pi*d/band))`, once per distinct `(band, strength, dt)`.
       !! Host fill + one `update device` only when the key changes.
      integer, intent(in) :: e, band
      real(wp), intent(in) :: strength, dt
      real(wp), parameter :: PI = acos(-1.0_wp)
      real(wp) :: alpha, tau
      integer :: d

      if (band > band_cap) then
         if (allocated(band_decay)) then
            !$acc exit data delete(band_decay)
            deallocate (band_decay)
         end if
         allocate (band_decay(0:band - 1, 4), source=0.0_wp)
         !$acc enter data create(band_decay)
         band_cap = band
         band_key_n = -1
      end if
      if (band_key_n(e) == band .and. band_key_s(e) == strength .and. band_key_dt(e) == dt) return
      do d = 0, band - 1
         alpha = 0.5_wp*(1.0_wp + rdb_sm_cos(PI*real(d, wp)/real(band, wp)))
         tau = strength*alpha
         band_decay(d, e) = rdb_sm_exp(-tau*dt)
      end do
      !$acc update device(band_decay)
      band_key_n(e) = band
      band_key_s(e) = strength
      band_key_dt(e) = dt
   end subroutine band_decay_ensure

   subroutine map_decay_fill(idamp, nxi, nyi, dt)
      !! Fill the shared `map_decay` buffer with `exp(-idamp*dt)` for one map
      !! (`idamp > 0` cells; elsewhere 1), growing the buffer if needed.
      integer, intent(in) :: nxi, nyi
      real(wp), intent(in) :: idamp(nxi, nyi)
      real(wp), intent(in) :: dt

      if (nxi > map_nx .or. nyi > map_ny) then
         if (allocated(map_decay)) then
            !$acc exit data delete(map_decay)
            deallocate (map_decay)
         end if
         map_nx = max(map_nx, nxi)
         map_ny = max(map_ny, nyi)
         allocate (map_decay(map_nx, map_ny), source=1.0_wp)
         !$acc enter data create(map_decay)
      end if
      call map_decay_fill_impl(idamp, map_decay, nxi, nyi, map_nx, map_ny, dt)
   end subroutine map_decay_fill

   pure subroutine map_decay_fill_impl(idamp, decay, nxi, nyi, nxw, nyw, dt)
      !! `decay = rdb_sm_exp(-idamp*dt)` where `idamp > 0` (else 1), once per
      !! cell -- the per-layer kernels below read it for every `k`.
      integer, intent(in) :: nxi, nyi, nxw, nyw
      real(wp), intent(in) :: idamp(nxi, nyi)
      real(wp), intent(inout) :: decay(nxw, nyw)
      real(wp), intent(in) :: dt
      integer :: i, j
      do concurrent(j=1:nyi, i=1:nxi)
         if (idamp(i, j) > 0.0_wp) then
            decay(i, j) = rdb_sm_exp(-idamp(i, j)*dt)
         else
            decay(i, j) = 1.0_wp
         end if
      end do
   end subroutine map_decay_fill_impl

   subroutine ocean_sponge_init(this, grid, nz_ml, n_tracers)
       !! Allocate the maps + reference-state arrays. Call ONLY when `this%enable`; the caller sets
       !! `enable` first. `ref_tracer` is sized `max(n_tracers, 1)`.
      class(ocean_sponge_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: nz_ml
      integer, intent(in) :: n_tracers

      integer :: nx, ny

      nx = grid%nx_total
      ny = grid%ny_total
      this%n_tracers = n_tracers
      allocate (this%idamp_h(nx, ny), source=0.0_wp)
      allocate (this%idamp_u(nx + 1, ny), source=0.0_wp)
      allocate (this%idamp_v(nx, ny + 1), source=0.0_wp)
      allocate (this%ref_tracer(nx, ny, nz_ml, max(n_tracers, 1)), source=0.0_wp)
      allocate (this%u_ref(nx + 1, ny, nz_ml), source=0.0_wp)
      allocate (this%v_ref(nx, ny + 1, nz_ml), source=0.0_wp)
      allocate (this%z_top(nx, ny), source=0.0_wp)
      this%is_init = .true.
   end subroutine ocean_sponge_init

   subroutine ocean_sponge_destroy(this)
      class(ocean_sponge_t), intent(inout) :: this
      call sponge_workspace_cleanup()
      this%is_init = .false.
      if (allocated(this%idamp_h)) deallocate (this%idamp_h)
      if (allocated(this%idamp_u)) deallocate (this%idamp_u)
      if (allocated(this%idamp_v)) deallocate (this%idamp_v)
      if (allocated(this%ref_tracer)) deallocate (this%ref_tracer)
      if (allocated(this%u_ref)) deallocate (this%u_ref)
      if (allocated(this%v_ref)) deallocate (this%v_ref)
      if (allocated(this%z_top)) deallocate (this%z_top)
   end subroutine ocean_sponge_destroy

   subroutine ocean_sponge_enter_data(this)
       !! Type-bound wrapper delegating to the non-polymorphic impl, so the device-attach map base
       !! is the heap object, not a polymorphic stack box (as `rdb_ocean_surface_flux.F90`).
      class(ocean_sponge_t), intent(inout) :: this
      select type (this)
      type is (ocean_sponge_t)
         call ocean_sponge_enter_data_impl(this)
      end select
   end subroutine ocean_sponge_enter_data

   subroutine ocean_sponge_enter_data_impl(this)
      type(ocean_sponge_t), intent(inout) :: this
      if (.not. this%is_init) return
      !$acc enter data copyin(this%idamp_h, this%idamp_u, this%idamp_v, &
      !$acc&                  this%ref_tracer, this%u_ref, this%v_ref, this%z_top)
      !$acc update device(this%idamp_h, this%idamp_u, this%idamp_v, &
      !$acc&               this%ref_tracer, this%u_ref, this%v_ref, this%z_top)
   end subroutine ocean_sponge_enter_data_impl

   subroutine ocean_sponge_exit_data(this)
      class(ocean_sponge_t), intent(inout) :: this
      select type (this)
      type is (ocean_sponge_t)
         call ocean_sponge_exit_data_impl(this)
      end select
   end subroutine ocean_sponge_exit_data

   subroutine ocean_sponge_exit_data_impl(this)
      type(ocean_sponge_t), intent(inout) :: this
      call sponge_workspace_cleanup()
      if (.not. this%is_init) return
      !$acc exit data delete(this%idamp_h, this%idamp_u, this%idamp_v, &
      !$acc&                 this%ref_tracer, this%u_ref, this%v_ref, this%z_top)
   end subroutine ocean_sponge_exit_data_impl

   pure function ocean_sponge_bytes(this) result(nbytes)
      !! Counted allocatable footprint (0 when `enable=.false.` — every
      !! array is unallocated then). `tools/check_bytes_accounting.py`
      !! reconciles this against the measured device mapping.
      class(ocean_sponge_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%idamp_h) + arr_bytes(this%idamp_u) &
               + arr_bytes(this%idamp_v) + arr_bytes(this%ref_tracer) &
               + arr_bytes(this%u_ref) + arr_bytes(this%v_ref) &
               + arr_bytes(this%z_top)
   end function ocean_sponge_bytes

   subroutine ocean_sponge_snapshot_reference(sp, grid, ms)
       !! Snapshot the seeded initial condition into `sp%ref_tracer` / `sp%u_ref` / `sp%v_ref`
       !! (`target_source = "ic"`). HOST-side plain `do` loops: runs before
       !! `ocean_state_enter_data`.
       !!
       !! CALL-SITE CONTRACT: must run AFTER `ocean_state_seed_from_cfg` and BEFORE
       !! `ocean_state_restart_read` in `rdb_driver.F90`; a later snapshot would capture a resumed
       !! run's mid-run state instead of the IC, silently.
       !!
       !! Tracer concentration is the stored `c`, read directly. Where a layer has vanished
       !! (`h_layer <= H_VANISHED`, e.g. `VCOORD_ZSTAR_FULL` bed side) the column falls back to the
       !! nearest massive layer's concentration (bed-up then surface-down fill), as the `k_dep`
       !! scan in `apply_geothermal_src_impl`. No-op when `.not. sp%enable` or `target_source /=
       !! "ic"`.
      type(ocean_sponge_t), intent(inout) :: sp
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(in) :: ms

      integer :: i, j, it, nx, ny, nz

      if (.not. sp%enable) return
      ! Also runs for `"linear_z"`: the analytic refresh owns only T and S, so every other tracer
      ! and `u_ref`/`v_ref` still need the IC snapshot. The refresh then overwrites the T/S planes.
      if (trim(sp%target_source) /= "ic" .and. &
          trim(sp%target_source) /= "linear_z") return
      if (.not. sp%is_init) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      if (allocated(ms%tracers)) then
         do it = 1, min(size(ms%tracers), sp%n_tracers)
            if (.not. allocated(ms%tracers(it)%c)) cycle
            do j = 1, ny
               do i = 1, nx
                  call snapshot_column_concentration( &
                     sp%ref_tracer(i, j, :, it), &
                     ms%tracers(it)%c(i, j, :), ms%h_layer(i, j, :), nz)
               end do
            end do
         end do
      end if

      ! Nested: Fortran does not short-circuit `.and.`, so `size()` of an
      ! unallocated array could be evaluated in a single condition.
      if (allocated(ms%u_face_x_layer)) then
         if (size(ms%u_face_x_layer, 1) == nx + 1 .and. size(ms%u_face_x_layer, 2) == ny) then
            sp%u_ref = ms%u_face_x_layer
         end if
      end if
      if (allocated(ms%v_face_y_layer)) then
         if (size(ms%v_face_y_layer, 1) == nx .and. size(ms%v_face_y_layer, 2) == ny + 1) then
            sp%v_ref = ms%v_face_y_layer
         end if
      end if
   end subroutine ocean_sponge_snapshot_reference

   pure subroutine snapshot_column_concentration(conc, c_col, h_col, nz)
       !! Fill one column's reference concentration from `c`, falling back to the nearest massive
       !! layer (`h > H_VANISHED`) for vanished layers: bed-up pass, then surface-down backfill.
       !! Plain host loop (configure-time setup, not a per-step kernel).
      integer, intent(in) :: nz
      real(wp), intent(out) :: conc(nz)
      real(wp), intent(in)  :: c_col(nz), h_col(nz)
      integer :: k
      real(wp) :: last_valid
      logical :: have_valid

      have_valid = .false.
      last_valid = 0.0_wp
      do k = 1, nz
         if (h_col(k) > H_VANISHED) then
            conc(k) = c_col(k)
            last_valid = conc(k)
            have_valid = .true.
         else if (have_valid) then
            conc(k) = last_valid
         else
            conc(k) = 0.0_wp   ! filled by the backward pass below, if ever massive
         end if
      end do
      if (.not. have_valid) return
      last_valid = conc(nz)
      do k = nz, 1, -1
         if (h_col(k) > H_VANISHED) then
            last_valid = conc(k)
         else
            conc(k) = last_valid
         end if
      end do
   end subroutine snapshot_column_concentration

   pure subroutine ocean_sponge_refresh_target(grid, sp, ms)
       !! Re-evaluate the analytic `target_source="linear_z"` reference on the live layer geometry:
       !! for every sponge cell (`idamp_h > 0`) and layer,
       !!
       !!     ref_tracer(i,j,k,idx_t) = lin_t_ref - lin_dt_dz*z_ctr(i,j,k)
       !!     ref_tracer(i,j,k,idx_s) = lin_s_ref - lin_ds_dz*z_ctr(i,j,k)
       !!
       !! with `z_ctr = z_top + sum_{k'>k} h(k') + h(k)/2` the layer-centre geopotential depth from
       !! the `z = 0` datum and `z_top = sp%z_top(i,j)`. `z` in the profile is positive UP, hence
       !! the minus signs (the `[ocean.zinit] source="linear"` convention).
       !!
       !! Re-evaluated, not frozen: under sigma / ALE the layer centres move, so a target sampled
       !! once would drift off the requested geopotential profile; for ISOMIP+ the far-field
       !! restoring is the whole forcing. This is the one place divergence 3 of the module
       !! docstring does not apply.
       !!
       !! CADENCE: once per OUTER step from `ocean_engine_step`, beside `ocean_porous_refresh`,
       !! before the dyn step. No-op unless `enable .and. is_init .and. target_source ==
       !! "linear_z"`.
       !!
       !! The `z_ctr` arithmetic is duplicated from `rdb_ocean_z_init` (`build_z_ctr` +
       !! `linear_in_z`) rather than imported: that module is compiled only under
       !! `RDB_ENABLE_NETCDF=ON`, and `build_z_ctr` writes a whole column, which in a device kernel
       !! is per-thread scratch. `test_ocean_zinit::sponge_linear_z_target_matches_the_zinit_seed`
       !! pins the two together.
      type(hgrid_t), intent(in) :: grid
      type(ocean_sponge_t), intent(inout) :: sp
      type(multilayer_state_t), intent(in) :: ms

      integer :: nx, ny, nz

      if (.not. sp%is_init .or. .not. sp%enable) return
      if (trim(sp%target_source) /= "linear_z") return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      if (sp%idx_t > 0) then
         call refresh_linear_z_impl(sp%ref_tracer, ms%h_layer, sp%z_top, sp%idamp_h, &
                                    sp%idx_t, sp%n_tracers, sp%lin_t_ref, sp%lin_dt_dz, &
                                    nx, ny, nz)
      end if
      if (sp%idx_s > 0) then
         call refresh_linear_z_impl(sp%ref_tracer, ms%h_layer, sp%z_top, sp%idamp_h, &
                                    sp%idx_s, sp%n_tracers, sp%lin_s_ref, sp%lin_ds_dz, &
                                    nx, ny, nz)
      end if
   end subroutine ocean_sponge_refresh_target

   pure subroutine refresh_linear_z_impl(ref_tracer, h_layer, z_top, idamp_h, &
                                         it, n_tr, v_ref, dv_dz, nx, ny, nz)
       !! One tracer plane of the `linear_z` target. Explicit-shape dummies; `ref_tracer` is passed
       !! WHOLE and indexed by the scalar `it` inside the kernel, never sliced by the caller
       !! (`dc-assumed-shape` descriptor-walk trap), as `relax_map_tracer_impl`.
       !!
       !! The `do concurrent` is over cells only; `k` is an ordinary inner DO (the depth recurrence
       !! runs sequentially from the surface), so `k` and the accumulators are construct-LOCAL.
      integer, intent(in) :: it, n_tr, nx, ny, nz
      real(wp), intent(inout) :: ref_tracer(nx, ny, nz, n_tr)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: z_top(nx, ny)
      real(wp), intent(in) :: idamp_h(nx, ny)
      real(wp), intent(in) :: v_ref, dv_dz
      integer :: i, j, k
      real(wp) :: above, z_ctr

      do concurrent(j=1:ny, i=1:nx) local(k, above, z_ctr)
         if (idamp_h(i, j) > 0.0_wp) then
            ! `above` holds the depth of the TOP of layer k; bottom-up
            ! storage means the sweep runs k = nz (surface) down to 1.
            above = z_top(i, j)
            do k = nz, 1, -1
               z_ctr = above + 0.5_wp*h_layer(i, j, k)
               above = above + h_layer(i, j, k)
               ref_tracer(i, j, k, it) = v_ref - dv_dz*z_ctr
            end do
         end if
      end do
   end subroutine refresh_linear_z_impl

   pure function sponge_band_alpha(d, band, ramp) result(alpha)
       !! Shape factor of the `damp_source="band"` ramp at cell offset `d` (0 = against the
       !! sponge-tagged wall) for a band of `band` cells. The per-cell rate is
       !! `sponge_strength * alpha`.
       !!
       !!   * `SPONGE_RAMP_COSINE` (default): `0.5*(1 + rdb_sm_cos(pi*d/band))`, the legacy band
       !!     kernel's own ramp, bit-for-bit (including its `acos(-1)` spelling of pi).
       !!   * `SPONGE_RAMP_LINEAR`: `(band - d - 0.5)/band`, the cell-centre evaluation of ISOMIP+
       !!     Eq. (20), `gamma(x) = gamma0*max(0, (x - x_r0)/(x_r1 - x_r0))` (Asay-Davis et al.
       !!     2016), when the band spans `[x_r0, x_r1]`: cell `d` centres at
       !!     `x = x_r1 - (d + 0.5)*dx`. It reaches neither 0 nor 1 exactly (a cell average).
      integer, intent(in) :: d, band, ramp
      real(wp) :: alpha
      real(wp), parameter :: PI_LOCAL = acos(-1.0_wp)
      select case (ramp)
      case (SPONGE_RAMP_LINEAR)
         alpha = (real(band - d, wp) - 0.5_wp)/real(band, wp)
      case default   ! SPONGE_RAMP_COSINE
         alpha = 0.5_wp*(1.0_wp + rdb_sm_cos(PI_LOCAL*real(d, wp)/real(band, wp)))
      end select
   end function sponge_band_alpha

   subroutine ocean_sponge_apply_maps(grid, sp, ms, dt)
       !! Map-driven sponge dispatch (`[ocean.sponge] enable=true`). Relaxes momentum toward
       !! `u_ref`/`v_ref` (when `relax_uv`) and every registered tracer toward `ref_tracer` (when
       !! `relax_tracers`), mirroring the S/T relaxation into `ms%salt_budget_sponge` /
       !! `heat_budget_sponge` for the console budget (`rdb_ocean_console_stats::ocean_heat_src_sum`
       !! / `ocean_salt_src_sum`). No-op when `.not. sp%is_init .or. .not. sp%enable`. Run from the
       !! same slot as the legacy path (`rdb_ocean_dyn::run_stage_split`); exactly one of the two
       !! runs.
      type(hgrid_t), intent(in) :: grid
      type(ocean_sponge_t), intent(in) :: sp
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt

      integer :: nx, ny, nz, it

      if (.not. sp%is_init .or. .not. sp%enable) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      if (sp%relax_uv) then
         call map_decay_fill(sp%idamp_u, nx + 1, ny, dt)
         call relax_map_u_impl(ms%u_face_x_layer, sp%u_ref, sp%idamp_u, map_decay, &
                               map_nx, map_ny, nx + 1, ny, nz)
         call map_decay_fill(sp%idamp_v, nx, ny + 1, dt)
         call relax_map_v_impl(ms%v_face_y_layer, sp%v_ref, sp%idamp_v, map_decay, &
                               map_nx, map_ny, nx, ny + 1, nz)
      end if

      if (sp%relax_tracers .and. allocated(ms%tracers)) then
         call map_decay_fill(sp%idamp_h, nx, ny, dt)
         ! Outer shim: the per-tracer `it` loop stays outside the `do concurrent` kernels;
         ! `ms%tracers(it)%c` is dereferenced on the host only.
         do it = 1, min(size(ms%tracers), sp%n_tracers)
            if (.not. allocated(ms%tracers(it)%c)) cycle
            if (it == ms%idx_salinity) then
               call relax_map_tracer_budget_impl(ms%tracers(it)%c, ms%h_layer, &
                                                 sp%ref_tracer, it, sp%n_tracers, &
                                                 sp%idamp_h, map_decay, map_nx, map_ny, &
                                                 ms%salt_budget_sponge, nx, ny, nz)
            else if (it == ms%idx_temperature) then
               call relax_map_tracer_budget_impl(ms%tracers(it)%c, ms%h_layer, &
                                                 sp%ref_tracer, it, sp%n_tracers, &
                                                 sp%idamp_h, map_decay, map_nx, map_ny, &
                                                 ms%heat_budget_sponge, nx, ny, nz)
            else
               call relax_map_tracer_impl(ms%tracers(it)%c, ms%h_layer, &
                                          sp%ref_tracer, it, sp%n_tracers, &
                                          sp%idamp_h, map_decay, map_nx, map_ny, nx, ny, nz)
            end if
         end do
      end if
   end subroutine ocean_sponge_apply_maps

   pure subroutine relax_map_u_impl(u, u_ref, idamp_u, decay_w, nxw, nyw, nxu, ny, nz)
       !! Relax `u_face_x_layer` toward `u_ref` at rate `idamp_u`. Explicit-shape dummies.
       !! `idamp_u(i,j) <= 0` is a bit-exact no-op (`Idamp = 0` IS the sponge mask); the early
       !! `if` skips the arithmetic.
      integer, intent(in)    :: nxw, nyw, nxu, ny, nz
      real(wp), intent(inout) :: u(nxu, ny, nz)
      real(wp), intent(in)    :: u_ref(nxu, ny, nz)
      real(wp), intent(in)    :: idamp_u(nxu, ny)
      real(wp), intent(in)    :: decay_w(nxw, nyw)
      integer :: i, j, k
      real(wp) :: decay
      do concurrent(k=1:nz, j=1:ny, i=1:nxu) local(decay)
         if (idamp_u(i, j) > 0.0_wp) then
            decay = decay_w(i, j)
            u(i, j, k) = relax_toward(u(i, j, k), u_ref(i, j, k), decay)
         end if
      end do
   end subroutine relax_map_u_impl

   pure subroutine relax_map_v_impl(v, v_ref, idamp_v, decay_w, nxw, nyw, nx, nyv, nz)
      !! Relax `v_face_y_layer` toward `v_ref` at rate `idamp_v`. Mirror of
      !! `relax_map_u_impl` for the y-direction.
      integer, intent(in)    :: nxw, nyw, nx, nyv, nz
      real(wp), intent(inout) :: v(nx, nyv, nz)
      real(wp), intent(in)    :: v_ref(nx, nyv, nz)
      real(wp), intent(in)    :: idamp_v(nx, nyv)
      real(wp), intent(in)    :: decay_w(nxw, nyw)
      integer :: i, j, k
      real(wp) :: decay
      do concurrent(k=1:nz, j=1:nyv, i=1:nx) local(decay)
         if (idamp_v(i, j) > 0.0_wp) then
            decay = decay_w(i, j)
            v(i, j, k) = relax_toward(v(i, j, k), v_ref(i, j, k), decay)
         end if
      end do
   end subroutine relax_map_v_impl

   pure subroutine relax_map_tracer_impl(c, h_layer, ref_tracer, it, n_tr, &
                                         idamp_h, decay_w, nxw, nyw, nx, ny, nz)
       !! Relax one tracer's `c` toward `ref_tracer(:,:,:,it)` at rate `idamp_h`, no budget mirror
       !! (every tracer except S/T; see `relax_map_tracer_budget_impl`). `ref_tracer` is passed
       !! WHOLE and indexed by `it` inside the kernel, never sliced by the caller
       !! (`dc-assumed-shape` descriptor-walk trap).
      integer, intent(in)    :: it, n_tr, nxw, nyw, nx, ny, nz
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: ref_tracer(nx, ny, nz, n_tr)
      real(wp), intent(in)    :: idamp_h(nx, ny)
      real(wp), intent(in)    :: decay_w(nxw, nyw)
      integer :: i, j, k
      real(wp) :: decay, tgt
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(decay, tgt)
         if (idamp_h(i, j) > 0.0_wp) then
            decay = decay_w(i, j)
            tgt = ref_tracer(i, j, k, it)
            c(i, j, k) = relax_toward(c(i, j, k), tgt, decay)
         end if
      end do
   end subroutine relax_map_tracer_impl

   pure subroutine relax_map_tracer_budget_impl(c, h_layer, ref_tracer, it, n_tr, &
                                                idamp_h, decay_w, nxw, nyw, budget, nx, ny, nz)
       !! `relax_map_tracer_impl` plus a mirror of the per-cell increment into `budget` (salt or
       !! heat); shape as `apply_geothermal_src_impl`. `delta` is the algebraic increment
       !! `(1-decay)*(tgt-c_old)` (times `h` for content), used for BOTH the state update and the
       !! budget mirror so the two stay consistent.
      integer, intent(in)    :: it, n_tr, nxw, nyw, nx, ny, nz
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: ref_tracer(nx, ny, nz, n_tr)
      real(wp), intent(in)    :: idamp_h(nx, ny)
      real(wp), intent(in)    :: decay_w(nxw, nyw)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: decay, tgt, delta, p_new, p_old
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(decay, tgt, delta, p_new, p_old)
         if (idamp_h(i, j) > 0.0_wp) then
            decay = decay_w(i, j)
            tgt = ref_tracer(i, j, k, it)
            delta = (1.0_wp - decay)*(tgt - c(i, j, k))
            p_old = h_layer(i, j, k)*c(i, j, k)
            c(i, j, k) = c(i, j, k) + delta
            p_new = h_layer(i, j, k)*c(i, j, k)
            budget(i, j, k) = budget(i, j, k) + (p_new - p_old)
         end if
      end do
   end subroutine relax_map_tracer_budget_impl

   pure real(wp) function relax_toward(cur, tgt, decay) result(res)
       !! Shared core algebra of both sponge paths: `cur*decay + tgt*(1-decay)`, the exact solution
       !! of `dphi/dt = -Idamp*(phi - phi_ref)` over one step at constant `phi_ref`, for the
       !! `decay = rdb_sm_exp(-rate*dt)` the caller derived (`band_decay_ensure` for the legacy
       !! band; a per-cell `Idamp` for the map kernels).
      !$acc routine seq
      real(wp), intent(in) :: cur, tgt, decay
      res = cur*decay + tgt*(1.0_wp - decay)
   end function relax_toward

   subroutine ocean_sponge_apply(grid, bc, ms, dt)
      !! Apply momentum relaxation in any sponge-tagged edge band.
      !! No-op when no edge is OBC_SPONGE.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt

      integer :: nz
      integer :: i0, i1, j0, j1
      integer :: wall_face, band
      integer :: nx_u, ny_u, nx_v, ny_v
      real(wp) :: strength

      nz = ms%nz_ml
      i0 = grid%nghost + 1
      i1 = grid%nghost + grid%nx_phys
      j0 = grid%nghost + 1
      j1 = grid%nghost + grid%ny_phys
      ! Face-array extents (the in-band bounds guards live in the kernels).
      nx_u = size(ms%u_face_x_layer, 1)
      ny_u = size(ms%u_face_x_layer, 2)
      nx_v = size(ms%v_face_y_layer, 1)
      ny_v = size(ms%v_face_y_layer, 2)

      ! GPU note: `do concurrent` on the device-resident layer velocities. Within one edge block
      ! every (d, ., k) tuple writes a distinct element, so it is race-free; overlapping corner
      ! faces between edge blocks get both decays applied sequentially. The per-band-position
      ! decay is `band_decay(d, edge)` from `band_decay_ensure`: tau peaks at d=0 (outer) and
      ! tapers to 0 at the interior edge.

      ! ---- West edge ----
      ! has_* gate: a subdomain seam never carries a sponge band.
      if (bc%west%bc_type == OBC_SPONGE .and. bc%west%sponge_width > 0 .and. bc%has_west) then
         band = bc%west%sponge_width
         strength = bc%west%sponge_strength
         wall_face = grid%nghost + 1
         call band_decay_ensure(1, band, strength, dt)
         ! u-face just east of the west wall sits at (wall_face + d + 1)
         call band_damp_x_impl(ms%u_face_x_layer, nx_u, ny_u, nz, j0, j1, wall_face + 1, +1, &
                               band, band_decay, band_cap, 1)
         call band_damp_x_impl(ms%v_face_y_layer, nx_v, ny_v, nz, j0, j1 + 1, wall_face, +1, &
                               band, band_decay, band_cap, 1)
      end if

      ! ---- East edge ----
      if (bc%east%bc_type == OBC_SPONGE .and. bc%east%sponge_width > 0 .and. bc%has_east) then
         band = bc%east%sponge_width
         strength = bc%east%sponge_strength
         wall_face = grid%nghost + grid%nx_phys + 1
         call band_decay_ensure(2, band, strength, dt)
         call band_damp_x_impl(ms%u_face_x_layer, nx_u, ny_u, nz, j0, j1, wall_face - 1, -1, &
                               band, band_decay, band_cap, 2)
         call band_damp_x_impl(ms%v_face_y_layer, nx_v, ny_v, nz, j0, j1 + 1, wall_face - 1, -1, &
                               band, band_decay, band_cap, 2)
      end if

      ! ---- South edge ----
      if (bc%south%bc_type == OBC_SPONGE .and. bc%south%sponge_width > 0 .and. bc%has_south) then
         band = bc%south%sponge_width
         strength = bc%south%sponge_strength
         wall_face = grid%nghost + 1
         call band_decay_ensure(3, band, strength, dt)
         call band_damp_y_impl(ms%u_face_x_layer, nx_u, ny_u, nz, i0, i1 + 1, wall_face, +1, &
                               band, band_decay, band_cap, 3)
         call band_damp_y_impl(ms%v_face_y_layer, nx_v, ny_v, nz, i0, i1, wall_face + 1, +1, &
                               band, band_decay, band_cap, 3)
      end if

      ! ---- North edge ----
      if (bc%north%bc_type == OBC_SPONGE .and. bc%north%sponge_width > 0 .and. bc%has_north) then
         band = bc%north%sponge_width
         strength = bc%north%sponge_strength
         wall_face = grid%nghost + grid%ny_phys + 1
         call band_decay_ensure(4, band, strength, dt)
         call band_damp_y_impl(ms%u_face_x_layer, nx_u, ny_u, nz, i0, i1 + 1, wall_face - 1, -1, &
                               band, band_decay, band_cap, 4)
         call band_damp_y_impl(ms%v_face_y_layer, nx_v, ny_v, nz, i0, i1, wall_face - 1, -1, &
                               band, band_decay, band_cap, 4)
      end if
   end subroutine ocean_sponge_apply

   pure subroutine band_damp_x_impl(f, nfx, nfy, nz, jlo, jhi, i_base, i_sgn, band, &
                                    bd, ncap, e)
      !! Multiply `f(i, j, :)` by `bd(d, e)` for `i = i_base + i_sgn*d`,
      !! `d = 0..band-1`, `j = jlo..jhi` (x-normal sponge band on a face
      !! array); `i` outside `1..nfx` is skipped.
      integer, intent(in) :: nfx, nfy, nz, jlo, jhi, i_base, i_sgn, band, ncap, e
      real(wp), intent(inout) :: f(nfx, nfy, nz)
      real(wp), intent(in) :: bd(0:ncap - 1, 4)
      integer :: i, j, k, d
      do concurrent(k=1:nz, j=jlo:jhi, d=0:band - 1) local(i)
         i = i_base + i_sgn*d
         if (i >= 1 .and. i <= nfx) then
            f(i, j, k) = bd(d, e)*f(i, j, k)
         end if
      end do
   end subroutine band_damp_x_impl

   pure subroutine band_damp_y_impl(f, nfx, nfy, nz, ilo, ihi, j_base, j_sgn, band, &
                                    bd, ncap, e)
      !! Mirror of `band_damp_x_impl` for a y-normal band: `j = j_base + j_sgn*d`.
      integer, intent(in) :: nfx, nfy, nz, ilo, ihi, j_base, j_sgn, band, ncap, e
      real(wp), intent(inout) :: f(nfx, nfy, nz)
      real(wp), intent(in) :: bd(0:ncap - 1, 4)
      integer :: i, j, k, d
      do concurrent(k=1:nz, i=ilo:ihi, d=0:band - 1) local(j)
         j = j_base + j_sgn*d
         if (j >= 1 .and. j <= nfy) then
            f(i, j, k) = bd(d, e)*f(i, j, k)
         end if
      end do
   end subroutine band_damp_y_impl

   subroutine ocean_sponge_apply_tracers(grid, bc, ms, dt)
       !! Relax tracer concentrations (c) toward per-edge targets in any sponge band with
       !! `sponge_relax_tracers = .true.`, with the same cosine ramp and `sponge_strength` as the
       !! momentum kernel. No-op otherwise. Per-tracer loop outside the inner loops (outer shim).
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt

      integer :: it
      integer :: i0, i1, j0, j1
      integer :: wall_face, band, nz, nxt, nyt
      real(wp) :: strength, C_bc

      nz = ms%nz_ml
      nxt = grid%nx_total
      nyt = grid%ny_total
      i0 = grid%nghost + 1
      i1 = grid%nghost + grid%nx_phys
      j0 = grid%nghost + 1
      j1 = grid%nghost + grid%ny_phys

      if (.not. allocated(ms%tracers)) return

      ! Per-tracer `it` loop stays outside the `do concurrent` kernels (outer shim): the c slice
      ! and h_layer reach the device as top-level explicit-shape arrays in the `_impl` routines.

      ! ---- West edge ----
      ! has_* gate: a subdomain seam never carries a sponge band.
      if (bc%west%bc_type == OBC_SPONGE .and. &
          bc%west%sponge_relax_tracers .and. &
          bc%west%sponge_width > 0 .and. &
          allocated(bc%west%clamped_tracer) .and. &
          bc%has_west) then
         band = bc%west%sponge_width
         strength = bc%west%sponge_strength
         wall_face = grid%nghost + 1
         call band_decay_ensure(1, band, strength, dt)
         do it = 1, size(ms%tracers)
            if (.not. allocated(ms%tracers(it)%c)) cycle
            if (it > size(bc%west%clamped_tracer)) cycle
            C_bc = bc%west%clamped_tracer(it)
            call sponge_relax_band_x_tracer(ms, it, nxt, nyt, nz, &
                                            j0, j1, wall_face, band, +1, strength, C_bc, dt)
         end do
      end if

      ! ---- East edge ----
      if (bc%east%bc_type == OBC_SPONGE .and. &
          bc%east%sponge_relax_tracers .and. &
          bc%east%sponge_width > 0 .and. &
          allocated(bc%east%clamped_tracer) .and. &
          bc%has_east) then
         band = bc%east%sponge_width
         strength = bc%east%sponge_strength
         wall_face = grid%nghost + grid%nx_phys + 1
         call band_decay_ensure(2, band, strength, dt)
         do it = 1, size(ms%tracers)
            if (.not. allocated(ms%tracers(it)%c)) cycle
            if (it > size(bc%east%clamped_tracer)) cycle
            C_bc = bc%east%clamped_tracer(it)
            call sponge_relax_band_x_tracer(ms, it, nxt, nyt, nz, &
                                            j0, j1, wall_face, band, -1, strength, C_bc, dt)
         end do
      end if

      ! ---- South edge ----
      if (bc%south%bc_type == OBC_SPONGE .and. &
          bc%south%sponge_relax_tracers .and. &
          bc%south%sponge_width > 0 .and. &
          allocated(bc%south%clamped_tracer) .and. &
          bc%has_south) then
         band = bc%south%sponge_width
         strength = bc%south%sponge_strength
         wall_face = grid%nghost + 1
         call band_decay_ensure(3, band, strength, dt)
         do it = 1, size(ms%tracers)
            if (.not. allocated(ms%tracers(it)%c)) cycle
            if (it > size(bc%south%clamped_tracer)) cycle
            C_bc = bc%south%clamped_tracer(it)
            call sponge_relax_band_y_tracer(ms, it, nxt, nyt, nz, &
                                            i0, i1, wall_face, band, +1, strength, C_bc, dt)
         end do
      end if

      ! ---- North edge ----
      if (bc%north%bc_type == OBC_SPONGE .and. &
          bc%north%sponge_relax_tracers .and. &
          bc%north%sponge_width > 0 .and. &
          allocated(bc%north%clamped_tracer) .and. &
          bc%has_north) then
         band = bc%north%sponge_width
         strength = bc%north%sponge_strength
         wall_face = grid%nghost + grid%ny_phys + 1
         call band_decay_ensure(4, band, strength, dt)
         do it = 1, size(ms%tracers)
            if (.not. allocated(ms%tracers(it)%c)) cycle
            if (it > size(bc%north%clamped_tracer)) cycle
            C_bc = bc%north%clamped_tracer(it)
            call sponge_relax_band_y_tracer(ms, it, nxt, nyt, nz, &
                                            i0, i1, wall_face, band, -1, strength, C_bc, dt)
         end do
      end if
   end subroutine ocean_sponge_apply_tracers

   subroutine sponge_relax_band_x_tracer(ms, it, nx_total, ny_total, nz, &
                                         j0, j1, wall_face, band, side, strength, C_bc, dt)
       !! Host dispatch for one tracer's `relax_band_x_impl` call: routes the S/T budget mirror so
       !! the legacy band sponge's tracer sink is instrumented like the map-driven path, without an
       !! `if` in each of the four edge blocks of `ocean_sponge_apply_tracers`.
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: it, nx_total, ny_total, nz, j0, j1, wall_face, band, side
      real(wp), intent(in) :: strength, C_bc, dt
      integer :: e

      ! Edge column of `band_decay`: west 1 / east 2.  `dt` is carried by the
      ! table (filled by `band_decay_ensure` for this `dt`).
      e = merge(1, 2, side > 0)
      if (it == ms%idx_salinity) then
         call relax_band_x_impl(ms%tracers(it)%c, ms%h_layer, nx_total, ny_total, nz, &
                                j0, j1, wall_face, band, side, strength, C_bc, band_decay, band_cap, e, &
                                budget=ms%salt_budget_sponge)
      else if (it == ms%idx_temperature) then
         call relax_band_x_impl(ms%tracers(it)%c, ms%h_layer, nx_total, ny_total, nz, &
                                j0, j1, wall_face, band, side, strength, C_bc, band_decay, band_cap, e, &
                                budget=ms%heat_budget_sponge)
      else
         call relax_band_x_impl(ms%tracers(it)%c, ms%h_layer, nx_total, ny_total, nz, &
                                j0, j1, wall_face, band, side, strength, C_bc, band_decay, band_cap, e)
      end if
   end subroutine sponge_relax_band_x_tracer

   subroutine sponge_relax_band_y_tracer(ms, it, nx_total, ny_total, nz, &
                                         i0, i1, wall_face, band, side, strength, C_bc, dt)
      !! Mirror of `sponge_relax_band_x_tracer` for the y-direction.
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: it, nx_total, ny_total, nz, i0, i1, wall_face, band, side
      real(wp), intent(in) :: strength, C_bc, dt
      integer :: e

      ! Edge column of `band_decay`: south 3 / north 4.
      e = merge(3, 4, side > 0)
      if (it == ms%idx_salinity) then
         call relax_band_y_impl(ms%tracers(it)%c, ms%h_layer, nx_total, ny_total, nz, &
                                i0, i1, wall_face, band, side, strength, C_bc, band_decay, band_cap, e, &
                                budget=ms%salt_budget_sponge)
      else if (it == ms%idx_temperature) then
         call relax_band_y_impl(ms%tracers(it)%c, ms%h_layer, nx_total, ny_total, nz, &
                                i0, i1, wall_face, band, side, strength, C_bc, band_decay, band_cap, e, &
                                budget=ms%heat_budget_sponge)
      else
         call relax_band_y_impl(ms%tracers(it)%c, ms%h_layer, nx_total, ny_total, nz, &
                                i0, i1, wall_face, band, side, strength, C_bc, band_decay, band_cap, e)
      end if
   end subroutine sponge_relax_band_y_tracer

   pure subroutine relax_band_x_impl(c, h_layer, nx_total, ny_total, nz, &
                                     j0, j1, wall_face, band, side, strength, C_bc, bd, ncap, e, budget)
       !! Cosine-ramp tracer relaxation in a west/east sponge band. Explicit-shape dummies; the
       !! per-tracer slice is passed by the caller. `side = +1` for the west edge (cells wall_face
       !! .. wall_face+band-1), `side = -1` for the east edge (cells wall_face-1 .. wall_face-band).
       !!
       !! Optional `budget`: mirrors the per-cell content increment `h*dc` into it (salt or heat),
       !! as `relax_map_tracer_budget_impl`; the caller passes it only for the S/T indices.
       !! `has_budget` is hoisted to a host logical and read INSIDE the single `do concurrent`:
       !! splitting on `present()` into two loops is the `nvhpc_split_optional_dc_codegen` trap
       !! (~25x slower).
      integer, intent(in) :: nx_total, ny_total, nz, j0, j1, wall_face, band, side, ncap, e
      real(wp), intent(inout) :: c(nx_total, ny_total, nz)
      real(wp), intent(in)    :: h_layer(nx_total, ny_total, nz)
      real(wp), intent(in)    :: strength, C_bc
      real(wp), intent(in)    :: bd(0:ncap - 1, 4)
      real(wp), intent(inout), optional :: budget(nx_total, ny_total, nz)

      integer :: k, j, d, ii
      real(wp) :: new_val, p_new, p_old
      logical :: has_budget

      has_budget = present(budget)
      do concurrent(k=1:nz, j=j0:j1, d=0:band - 1) local(ii, new_val, p_new, p_old)
         if (side > 0) then
            ii = wall_face + d
         else
            ii = wall_face - d - 1
         end if
         new_val = relax_toward(c(ii, j, k), C_bc, bd(d, e))
         if (has_budget) then
            p_new = h_layer(ii, j, k)*new_val
            p_old = h_layer(ii, j, k)*c(ii, j, k)
            budget(ii, j, k) = budget(ii, j, k) + (p_new - p_old)
         end if
         c(ii, j, k) = new_val
      end do
   end subroutine relax_band_x_impl

   pure subroutine relax_band_y_impl(c, h_layer, nx_total, ny_total, nz, &
                                     i0, i1, wall_face, band, side, strength, C_bc, bd, ncap, e, budget)
      !! Cosine-ramp tracer relaxation in a south/north sponge band.
      !! Mirror of `relax_band_x_impl` for the y-direction; see its docstring for `budget`.
      integer, intent(in) :: nx_total, ny_total, nz, i0, i1, wall_face, band, side, ncap, e
      real(wp), intent(inout) :: c(nx_total, ny_total, nz)
      real(wp), intent(in)    :: h_layer(nx_total, ny_total, nz)
      real(wp), intent(in)    :: strength, C_bc
      real(wp), intent(in)    :: bd(0:ncap - 1, 4)
      real(wp), intent(inout), optional :: budget(nx_total, ny_total, nz)

      integer :: k, i, d, jj
      real(wp) :: new_val, p_new, p_old
      logical :: has_budget

      has_budget = present(budget)
      do concurrent(k=1:nz, i=i0:i1, d=0:band - 1) local(jj, new_val, p_new, p_old)
         if (side > 0) then
            jj = wall_face + d
         else
            jj = wall_face - d - 1
         end if
         new_val = relax_toward(c(i, jj, k), C_bc, bd(d, e))
         if (has_budget) then
            p_new = h_layer(i, jj, k)*new_val
            p_old = h_layer(i, jj, k)*c(i, jj, k)
            budget(i, jj, k) = budget(i, jj, k) + (p_new - p_old)
         end if
         c(i, jj, k) = new_val
      end do
   end subroutine relax_band_y_impl

#include "rdb_tracer_conc.inc"

#include "rdb_safe_math_core.inc"

#include "rdb_safe_math_trig.inc"

end module rdb_ocean_sponge
