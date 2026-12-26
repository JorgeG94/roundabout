!! 3D hydrostatic multilayer state on an Arakawa C-grid.
module rdb_multilayer_state
   !! Per-layer prognostic state for the ocean dynamical core. Layout mirrors the 2D
   !! `barotropic_state_t`, lifted to (i, j, k):
   !!
   !!   * Scalars (h_layer, tracers) at cell centres, shape (nx_total, ny_total, nz_ml).
   !!   * x-velocity / x-momentum on west faces, shape (nx_total+1, ny_total, nz_ml).
   !!   * y-velocity / y-momentum on south faces, shape (nx_total, ny_total+1, nz_ml).
   !!   * Per-face per-layer mass fluxes: the continuity-PPM output the tracer kernels consume.
   !!
   !! Lives at `ocean_state%multilayer`. The caller must set `this%nz_ml` before `init`
   !! (threaded through from `cfg%nz_layers`).
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_logger, only: global_logger
   use rdb_constants, only: wp, H_VANISHED
   use rdb_efp, only: EFP_DIGITS
   use rdb_error_ring, only: error_ring_push
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_tracer, only: tracer_t, TRACER_BUDGET_NONE, TRACER_BUDGET_HEAT, TRACER_BUDGET_SALT
   implicit none
   private

   public :: multilayer_state_t

   type :: multilayer_state_t
      !! Per-layer multilayer C-grid state.

      logical :: is_init = .false.
         !! True between `init` and `destroy`. Prefer this to `allocated(...)`: it tracks GPU
         !! device attachment too.

      ! Conservation-budget accumulators (host scalars; not device-mapped).
      real(wp) :: mass_out = 0.0_wp
         !! Cumulative mass (kg) that has left the domain through its open boundaries since t=0
         !! (positive = outflow), accumulated per RK2 stage from the continuity divergence
         !! (`flux_h_layer`) so the console mass `Error` closes to round-off even with open BCs.
      logical :: mass_out_efp_on = .false.
         !! Also accumulated as an order-invariant extended-fixed-point sum (`mass_out_efp`),
         !! set from `[ocean.diag] reproducing_sums`: the FP running sum's last digits depend on
         !! the decomposition (a telescoping sum of large cancelling terms), the EFP one does
         !! not, so the console `out` column is the same on every rank count.
      integer(int64) :: mass_out_efp(EFP_DIGITS) = 0_int64
         !! This rank's `mass_out` as EFP bins (`rdb_efp` layout).
      integer(int64) :: mass_out_efp_poison = 0_int64
         !! Non-finite counter for `mass_out_efp`, mirroring `efp_t%poison` (a raw bin array
         !! here, not an `efp_t`; see `efp_t`'s docstring in `rdb_efp`).
         !! `ocean_accumulate_mass_out` adds a slab's poison count the way it adds the slab's
         !! bins; `ocean_console_stats_report` folds it into `loc%efp(IX_MOUT)%poison` so a
         !! NaN/Inf flux_h_layer poisons the console's `Mass out` column instead of laundering
         !! into a finite number.
      logical :: mass_out_tracked = .false.
         !! Set once the dyn step has accumulated `mass_out`, so the console
         !! only activates the mass budget on a path that feeds it.
      real(wp) :: mass_src = 0.0_wp
         !! Cumulative mass (kg) ADDED to the domain since t=0 by a tracked volume SOURCE (positive
         !! = added), the mass twin of `salt_budget_surface`. Accumulated with the same stage weight
         !! as `mass_out`, so the residual `(M - M0) + mass_out - mass_src` stays at round-off.
         !!
         !! Fed by the ice-shelf fresh-water path (`[ocean.cavity_melt] freshwater="mass"`) and its
         !! `volume_compensation` sink (negative). Scaled by `RHO_WATER` to match the console's
         !! total. Host scalar, not device-mapped, not restart-registered (resets with the console's
         !! `mass0`).

      integer(int64) :: mass_src_efp(EFP_DIGITS) = 0_int64
         !! This rank's tracked mass SOURCE of the surface fresh-water mass step
         !! (`[ocean.forcing] freshwater="mass"`, `ocean_surface_fw_mass_step`) as EFP bins (kg,
         !! `rdb_efp` layout), accumulated per call over this tile's OWNED cells with the call's
         !! stage weight, like `mass_out_efp`: no per-step collective, order-invariant, so the
         !! console's `(M - M0) + mass_out - mass_src` is the same on every rank count. Added to
         !! the plain `mass_src` (cavity) by the console. What is booked is the APPLIED thickness
         !! change. Not restart state (the residual is measured over the resumed window).
      integer(int64) :: mass_src_efp_poison = 0_int64
         !! Non-finite counter of `mass_src_efp` (see `mass_out_efp_poison`).

      integer :: nz_ml = 0
         !! Number of multilayer levels (k=1 bed, k=nz_ml surface).

      ! ---- Cell-centred per-layer thickness ----
      real(wp), allocatable :: h_layer(:, :, :)
         !! Layer thickness at cell centres (m), shape (nx, ny, nz_ml).
      real(wp), allocatable :: h_layer0(:, :, :)
         !! RK2 save of h_layer at start of outer step.

      ! ---- Face-located layer velocities + momenta ----
      ! Same face-indexing convention as the barotropic C-grid state.
      real(wp), allocatable :: u_face_x_layer(:, :, :)
         !! x-velocity at the WEST face of cell (i,j,k), shape (nx+1, ny, nz_ml): face i sits
         !! between cells i-1 and i, so a cell's divergence reads faces (i, i+1) (the convention
         !! of continuity `flux(i+1)-flux(i)`, `metrics%wet_u`, the kappa-shear centre average).
      real(wp), allocatable :: hu_face_x_layer(:, :, :)
         !! h*u at the same west-face stagger (m^2/s).
      real(wp), allocatable :: v_face_y_layer(:, :, :)
         !! y-velocity at the SOUTH face of cell (i,j,k), shape
         !! (nx, ny+1, nz_ml): face j sits between cells j-1 and j
         !! (same stagger rule as `u_face_x_layer`).
      real(wp), allocatable :: hv_face_y_layer(:, :, :)
         !! h*v at the same south-face stagger.

      ! ---- MOM6 split-RK2 time-mean fields (docs/MOM6_SPLIT_RK2_SPEC.md §1) ----
      ! MOM6 carries an INSTANTANEOUS prognostic velocity AND a step time-mean (`CS%u_av`,
      ! `CS%h_av`). Every slow tendency (CorAdCalc, horizontal viscosity) is evaluated on the
      ! TIME-MEAN, never on the prognostic: that is where the predictor-corrector gets its
      ! second-order character without an SSP stage average. `u_av` is produced by continuity's
      ! `u_cor` (the transport-matched velocity satisfying Sum_k u*h = uhbt) and MUST NOT be
      ! written back into the prognostic.
      real(wp), allocatable :: u_av_layer(:, :, :)
         !! Step time-mean x face velocity, shape (nx+1, ny, nz_ml). MOM6 `u_av`.
      real(wp), allocatable :: v_av_layer(:, :, :)
         !! Step time-mean y face velocity, shape (nx, ny+1, nz_ml). MOM6 `v_av`.
      real(wp), allocatable :: h_av_layer(:, :, :)
         !! Step time-mean layer thickness, shape (nx, ny, nz_ml). MOM6 `h_av`.

      ! ---- RK2 face-velocity saves ----
      real(wp), allocatable :: u_face_x_layer0(:, :, :)
      real(wp), allocatable :: v_face_y_layer0(:, :, :)

      ! ---- Per-face per-layer mass fluxes (continuity-PPM output) ----
      real(wp), allocatable :: mass_flux_x_layer(:, :, :)
      real(wp), allocatable :: mass_flux_y_layer(:, :, :)

      ! ---- Cell-centred per-layer flux divergence ----
      ! continuity-PPM writes here; the apply step reads it for the forward-Euler h_layer
      ! update. Shape (nx, ny, nz_ml).
      real(wp), allocatable :: flux_h_layer(:, :, :)

      ! ---- Cell-centred density ----
      ! EOS writes here from T, S; the PGF kernel reads it. Shape (nx, ny, nz_ml).
      real(wp), allocatable :: rho_layer(:, :, :)

      ! ---- Top-of-column pressure for the IN-SITU EOS builders ----
      ! (nx, ny) Pa, `>= 0`: the free-surface pressure an in-situ column is measured DOWN from.
      ! Nonzero only under `[ocean.psurf] in_eos` (from `p_surf`, ghosts included); always
      ! allocated, one code path. Three pressures, not interchangeable: the gradient of the load
      ! (`ocean_p_surf_t%eta_seam`, m, barotropic only), this magnitude (Pa), and the scalar
      ! `eos%p_ref` (potential-density reference, never a column start). Not the PGF top BC
      ! unless `[ocean.pgf] p_top_in_bc`. Only an in-situ builder may join: seed `p = p_top(i,j)`,
      ! accumulate downward, gate on `in_eos` (never `p_top /= 0`), and move every consumer
      ! of a shared stack together. Unported builders are refused by `validate_config`.
      real(wp), allocatable :: p_top(:, :)

      ! ---- Vertical (cross-layer) velocity at layer interfaces ----
      ! Diagnostic in z*; reads as residual w under ALE. Shape (nx, ny, nz_ml+1) with k=1 the bed
      ! (0) and k=nz_ml+1 the surface.
      real(wp), allocatable :: w_interface(:, :, :)

      ! ---- First LIVE layer, counting down from the top ----
      ! `k_top(i,j)`: the largest `k` with `h_layer(i,j,k) > H_VANISHED`, falling back to `nz_ml`
      ! for a land or fully collapsed column. Under `z_fixed` beneath an ice shelf the layers inside
      ! the ice are inert fillers, so `k = nz_ml` is not the ice-adjacent layer. Every top-side
      ! consumer reads this, not `nz`; the fallback makes it free on other families.
      ! Static: filled ONCE at configure (`configure_ocean_k_top`) from the `z_fixed` target at
      ! `eta = 0`, the same kernel as the closed-face mask; `tests/test_ocean_ktop.F90` pins it.
      integer, allocatable :: k_top(:, :)
         !! Shallowest live layer at cell centres, shape (nx, ny).
      integer, allocatable :: k_top_u(:, :)
         !! u-face twin, shape (nx+1, ny). `min` of the two bounding columns, NOT `max`: a
         !! velocity face carries water in layer `k` only where BOTH abutting columns are live
         !! there (as `metrics%open_u`), so the shallowest layer the FACE has is the DEEPER of
         !! the two column tops, i.e. the smaller index. `max` would put the ice-ocean drag and
         !! the implicit stress fold on a row that is a filler on one side.
      integer, allocatable :: k_top_v(:, :)
         !! v-face twin, shape (nx, ny+1).  Same `min` rule.

      ! ---- First LIVE layer, counting UP from the bed ----
      ! `k_bot(i,j)`: the smallest `k` with `h_layer(i,j,k) > H_VANISHED`, falling back to `1`. The
      ! bed-side mirror of `k_top`: under `z_fixed`, fillers sit inside the bed on every column
      ! shallower than `z_fixed_h_ref`, so `k = 1` is not the bed-adjacent layer. Every bed-side
      ! consumer (bottom drag, vdiff bed row, geothermal, tidal bed anchor, MEKE bed speed) reads
      ! this, not `1`. Static as `k_top` (`configure_ocean_k_bot`, `eta = 0`); not restart state.
      ! `tests/test_ocean_zfixed_k_bot.F90` pins it.
      integer, allocatable :: k_bot(:, :)
         !! Deepest live layer at cell centres, shape (nx, ny).
      integer, allocatable :: k_bot_u(:, :)
         !! u-face twin, shape (nx+1, ny). `max` of the two bounding columns, the mirror of
         !! `k_top_u`'s `min`: a face carries water in layer `k` only where BOTH columns are live
         !! there (`metrics%open_u`), so the deepest layer the FACE has is the SHALLOWER of the
         !! two column bottoms, i.e. the larger index. `min` would put the bottom drag and the
         !! implicit-drag fold on a row that is a filler on one side (a closed face).
      integer, allocatable :: k_bot_v(:, :)
         !! v-face twin, shape (nx, ny+1).  Same `max` rule.

      ! ---- Land / ocean mask (surface-forcing mask) ----
      ! 2D wet-cell indicator at cell centres: 1.0 = ocean, 0.0 = land. Populated at IC time
      ! from the bathymetry threshold; consumed by the surface-forcing kernels
      ! (`ocean_surface_stress`, `ocean_bottom_drag`, `ocean_surface_flux`) so forcing does not
      ! drive fictitious land-column currents. Default 1.0. Not plumbed through the prognostic
      ! kernels (continuity, PGF, advection, viscosity, vdiff).
      real(wp), allocatable :: fw_dh(:, :)
         !! Applied thickness change of the last surface fresh-water mass step (m, positive grows
         !! the column), per column, ghosts included: the mass step's own scratch (the
         !! tracked-source reduction reads it) and diagnostic. Lives here, not on the
         !! surface-flux slot, because the dynamics hand that slot down read-only. Not restart
         !! state; written only under `[ocean.forcing] freshwater="mass"`.
      real(wp), allocatable :: fw_passdown(:, :)
         !! Number of layers BELOW the first live one that supplied part of the last
         !! evaporative withdrawal (0 where none did); diagnostic, same lifetime as `fw_dh`.
      real(wp), allocatable :: fw_dhT(:, :)
         !! `sum_k dh_k * T_k` (m K) of the last surface fresh-water mass step, per column: the
         !! heat content the mass entered or left with, at the layer temperatures the step used.
         !! Diagnostic (the coupled heat closure's `cp rho0 T dM` term); same lifetime as
         !! `fw_dh`.
      integer(int64) :: fw_n_thin_step = 0_int64
         !! Columns (owned, global) whose whole live stack could not supply the requested
         !! withdrawal in the last mass step (any is fatal).
      integer(int64) :: fw_n_passdown_step = 0_int64
         !! Columns (owned, global) that drew from a layer below the first live one in the
         !! last mass step.
      integer(int64) :: fw_n_passdown_total = 0_int64
         !! Running total of `fw_n_passdown_step` (diagnostic and test non-vacuity only).
      real(wp), allocatable :: wet_mask(:, :)

      ! ---- Tracer registry ----
      ! Cell-centred `tracer_t`, shape `(nx, ny, nz)` (stagger only affects velocities).
      ! Salinity + temperature first; passive tracers append. Special-shape kernels (EOS,
      ! surface flux) locate S/T via the named indices.
      type(tracer_t), allocatable :: tracers(:)
         !! Registered prognostic tracers.
      integer :: idx_salinity = 0
         !! Index into tracers(:) for salinity. 0 = not registered.
      integer :: idx_temperature = 0
         !! Index into tracers(:) for temperature. 0 = not registered.
      integer :: idx_age = 0
         !! Index into tracers(:) for the ideal-age tracer. 0 = not registered. When > 0, the
         !! dyn step ages at 1 s/s and zeros the surface layer (k = nz_ml) every step. No EOS
         !! coupling.
      integer :: idx_pseudo_salt = 0
         !! Index into tracers(:) for the pseudo-salt verification tracer.
         !! 0 = not registered.
      integer :: idx_buoyant_ice = 0
         !! Index into tracers(:) of suspended ice [kg/kg] that lightens the water
         !! (`rdb_ocean_density_salinity`). 0 = density follows T and S alone.
      real(wp) :: buoyant_ice_g0 = 0.0_wp, buoyant_ice_g1 = 0.0_wp
         !! Salinity that a unit fraction of that ice takes off in density, `g0 + g1 S` (`ice_haline_fit`).
      logical :: registry_locked = .false.
         !! Set by `enter_data`, cleared by `exit_data`. While locked,
         !! `register_passive_tracer` REFUSES: the device map snapshots `tracers(:)`
         !! element-by-element, so a slot appended after the map has no device `c` and the first
         !! kernel touching it faults on the `mem:separate` build.

      ! ---- Budget contributor slots ----
      ! Per-kernel mass / heat / salt accumulators: each physics kernel writes its per-step
      ! `dt * delta` here; the budget module's `drain_contributors` spatially integrates + zeroes
      ! them at each eval cadence.
      real(wp), allocatable :: mass_budget_continuity(:, :, :)
         !! Mass change per cell per step attributed to continuity-PPM divergence (m*dt units; the
         !! budget integral over volume recovers m^3). Shape (nx, ny, nz_ml). Zero in a closed
         !! basin (perfect telescope).
      real(wp), allocatable :: heat_budget_surface(:, :, :)
         !! Content `h*c` (K m) change per cell per step attributed to the surface heat-flux
         !! kernel. Populated only at the column's first LIVE layer (`rdb_vl_first_live`, scanned
         !! down from `k_top(i,j)`), which is `nz_ml` on every column whose top layer is live;
         !! zero elsewhere. Positive = source into the ocean.
      real(wp), allocatable :: salt_budget_surface(:, :, :)
         !! Content `h*c` (PSU m) change per cell per step attributed to the surface salt-flux
         !! kernel. Same shape + indexing convention as `heat_budget_surface`.
      real(wp), allocatable :: sw_absorb(:, :, :)
         !! Penetrating shortwave each layer absorbed over the last thermodynamic step (W/m2), for the
         !! `rsdoabsorb` diagnostic. Allocated only when it is requested.
      real(wp), allocatable :: heat_budget_restore(:, :)
         !! Column content (K m) the SST restoring added, a part of `heat_budget_surface`. Allocated
         !! only when its diagnostic is requested (`rdb_ocean_surface_flux_diag`).
      real(wp), allocatable :: salt_budget_restore(:, :)
         !! Column content (PSU m) the SSS restoring added, the same way.
      real(wp), allocatable :: heat_budget_geothermal(:, :, :)
         !! Content `h*c` (K m) change per cell per step attributed to the geothermal
         !! bottom-heat-flux kernel. Populated only at the lowest massive layer (k=1 in the
         !! common case); zero elsewhere. Positive = source into the ocean from below.
      real(wp), allocatable :: heat_budget_sponge(:, :, :)
         !! Content `h*c` (K m) change per cell per layer per step attributed to the map-driven
         !! sponge's tracer relaxation (`rdb_ocean_sponge::relax_tracer_budget_impl`). Zero unless
         !! `[ocean.sponge] enable=true, relax_tracers=true`. Positive = source into the ocean
         !! (relaxing toward a warmer reference). Not drained by the sponge.
      real(wp), allocatable :: salt_budget_sponge(:, :, :)
         !! Content `h*c` (PSU m) change per cell per layer per step attributed to the sponge's
         !! tracer relaxation. Same shape + indexing as `heat_budget_sponge`.
      real(wp), allocatable :: heat_budget_vert_adv(:, :, :)
         !! Content `h*c` (K m) change per cell per layer per step attributed to the
         !! first-order-upwind vertical-advection kernel for temperature. Closed-BC kernel: the
         !! column sum telescopes to zero, so the spatial integral is zero to FP.
      real(wp), allocatable :: salt_budget_vert_adv(:, :, :)
         !! Content `h*c` (PSU m) change per cell per layer per step for salinity. Same closed-BC
         !! telescope property.
      real(wp), allocatable :: heat_budget_vdiff(:, :, :)
         !! Content `h*c` (K m) change per cell per layer per step attributed to the
         !! backward-Euler vertical-diffusion tridiag solve for temperature. Closed BCs (no flux
         !! through bed or surface): the column sum telescopes to zero.
      real(wp), allocatable :: salt_budget_vdiff(:, :, :)
         !! Salinity analogue of `heat_budget_vdiff`.
      real(wp), allocatable :: heat_budget_hdiff(:, :, :)
         !! Content `h*c` (K m) change per cell per layer per step attributed to the Laplacian
         !! horizontal-diffusion kernel for temperature. Closed walls (wall faces forced to
         !! zero): the spatial integral telescopes to zero.
      real(wp), allocatable :: salt_budget_hdiff(:, :, :)
         !! Salinity analogue of `heat_budget_hdiff`.
      real(wp), allocatable :: heat_budget_horiz_adv(:, :, :)
         !! Content `h*c` (degC m) change per cell per layer, accumulated across BOTH RK2 stages
         !! from t=0 (`+=` each stage, never zeroed mid-step; no 0.5 weight here, the console
         !! applies it), attributed to the continuity-PPM HORIZONTAL tracer advection (zonal +
         !! meridional divergence of the tracer mass flux). The interior sum telescopes to the net
         !! advective flux across the open boundaries; zero in a closed basin. Only the fused
         !! (`dt_tracer_advect_ratio=1`) path fills it (see the console reporter for the >1
         !! fallback).
      real(wp), allocatable :: salt_budget_horiz_adv(:, :, :)
         !! Salinity analogue (PSU·m) of `heat_budget_horiz_adv`.
      real(wp), allocatable :: mass_budget_remap(:, :, :)
         !! Per-cell `h_layer_new - h_layer_old` from the ALE remap step. Column-conservative:
         !! sum_k = 0 per (i, j); a non-zero residual flags a remap conservation leak.
      real(wp), allocatable :: heat_budget_remap(:, :, :)
         !! Per-cell `h_new*c_new - h_old*c_old` from the ALE remap step for temperature. Same
         !! column-telescope property.
      real(wp), allocatable :: salt_budget_remap(:, :, :)
         !! Salinity analogue.

   contains
      procedure, non_overridable :: init => multilayer_state_init
      procedure, non_overridable :: destroy => multilayer_state_destroy
      procedure, non_overridable :: enter_data => multilayer_state_enter_data
      procedure, non_overridable :: exit_data => multilayer_state_exit_data
      procedure, non_overridable :: bytes => multilayer_state_bytes
      procedure, non_overridable :: register_passive_tracer => &
         multilayer_register_passive_tracer
   end type multilayer_state_t

contains

   subroutine multilayer_state_init(this, grid, with_ideal_age)
      !! Allocate per-layer C-grid arrays at the grid size and the configured layer count
      !! (caller must set `this%nz_ml` first). Registers salinity + temperature with default
      !! identity strings. When `with_ideal_age` is present and true, also registers an
      !! ideal-age tracer at index 3 (see `rdb_ocean_ideal_age`).
      class(multilayer_state_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      logical, intent(in), optional :: with_ideal_age

      integer :: nx, ny, nz_ml, ntracers
      logical :: age_on

      age_on = .false.
      if (present(with_ideal_age)) age_on = with_ideal_age

      nx = grid%nx_total
      ny = grid%ny_total
      nz_ml = this%nz_ml

      ! Cell-centred per-layer arrays
      allocate (this%h_layer(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%h_layer0(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%h_av_layer(nx, ny, nz_ml), source=0.0_wp)

      ! East-face per-layer arrays
      allocate (this%u_face_x_layer(nx + 1, ny, nz_ml), source=0.0_wp)
      allocate (this%hu_face_x_layer(nx + 1, ny, nz_ml), source=0.0_wp)
      allocate (this%mass_flux_x_layer(nx + 1, ny, nz_ml), source=0.0_wp)
      allocate (this%u_face_x_layer0(nx + 1, ny, nz_ml), source=0.0_wp)
      allocate (this%u_av_layer(nx + 1, ny, nz_ml), source=0.0_wp)

      ! North-face per-layer arrays
      allocate (this%v_face_y_layer(nx, ny + 1, nz_ml), source=0.0_wp)
      allocate (this%hv_face_y_layer(nx, ny + 1, nz_ml), source=0.0_wp)
      allocate (this%mass_flux_y_layer(nx, ny + 1, nz_ml), source=0.0_wp)
      allocate (this%v_face_y_layer0(nx, ny + 1, nz_ml), source=0.0_wp)
      allocate (this%v_av_layer(nx, ny + 1, nz_ml), source=0.0_wp)

      ! Cell-centred per-layer flux divergence (pure workspace)
      allocate (this%flux_h_layer(nx, ny, nz_ml), source=0.0_wp)

      ! Budget contributor slots, drained at every budget eval cadence.
      allocate (this%mass_budget_continuity(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%heat_budget_surface(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%salt_budget_surface(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%heat_budget_geothermal(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%heat_budget_sponge(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%salt_budget_sponge(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%heat_budget_vert_adv(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%salt_budget_vert_adv(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%heat_budget_vdiff(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%salt_budget_vdiff(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%heat_budget_hdiff(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%salt_budget_hdiff(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%heat_budget_horiz_adv(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%salt_budget_horiz_adv(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%mass_budget_remap(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%heat_budget_remap(nx, ny, nz_ml), source=0.0_wp)
      allocate (this%salt_budget_remap(nx, ny, nz_ml), source=0.0_wp)

      ! Cell-centred density (filled by the EOS each step)
      allocate (this%rho_layer(nx, ny, nz_ml), source=0.0_wp)

      ! Top-of-column in-situ EOS pressure. Unconditionally allocated + zeroed (nx*ny*8 B
      ! against the nx*ny*nz prognostics): the OFF path is an unconditional `+ 0.0` inside the
      ! kernel rather than a branch or an optional dummy.
      allocate (this%p_top(nx, ny), source=0.0_wp)

      ! Cross-layer vertical velocity at interfaces (k=1 bed .. k=nz+1 surface)
      allocate (this%w_interface(nx, ny, nz_ml + 1), source=0.0_wp)

      ! Wet-cell mask: default to all-ocean (1.0). Realistic-bathy runs overwrite it in
      ! `ocean_state_seed_from_cfg` after the bathy load.
      allocate (this%wet_mask(nx, ny), source=1.0_wp)
      allocate (this%fw_dh(nx, ny), source=0.0_wp)
      allocate (this%fw_passdown(nx, ny), source=0.0_wp)
      allocate (this%fw_dhT(nx, ny), source=0.0_wp)

      ! First-live-layer indices. Seeded at the fallback `nz_ml` everywhere, which IS the
      ! answer on every coordinate family that does not vanish a layer against the top;
      ! `configure_ocean_k_top` overwrites them only under `z_fixed` with a rigid top.
      allocate (this%k_top(nx, ny), source=nz_ml)
      allocate (this%k_top_u(nx + 1, ny), source=nz_ml)
      allocate (this%k_top_v(nx, ny + 1), source=nz_ml)
      ! Bed-side mirror, seeded at its fallback `1`; `configure_ocean_k_bot` overwrites it only
      ! under `z_fixed`.
      allocate (this%k_bot(nx, ny), source=1)
      allocate (this%k_bot_u(nx + 1, ny), source=1)
      allocate (this%k_bot_v(nx, ny + 1), source=1)

      ! Tracer registry: salinity at index 1, temperature at index 2, ideal-age at index 3
      ! (optional).
      ntracers = 2
      if (age_on) ntracers = 3
      allocate (this%tracers(ntracers))
      this%idx_salinity = 1
      this%idx_temperature = 2
      call this%tracers(this%idx_salinity)%init(grid, nz_ml)
      call this%tracers(this%idx_temperature)%init(grid, nz_ml)
      this%tracers(this%idx_salinity)%name = "salinity"
      this%tracers(this%idx_salinity)%long_name = "Sea water salinity"
      this%tracers(this%idx_salinity)%units = "PSU"
      this%tracers(this%idx_salinity)%standard_name = "sea_water_salinity"
      this%tracers(this%idx_salinity)%budget_id = TRACER_BUDGET_SALT
      this%tracers(this%idx_temperature)%name = "temperature"
      this%tracers(this%idx_temperature)%long_name = "Sea water potential temperature"
      this%tracers(this%idx_temperature)%units = "degC"
      this%tracers(this%idx_temperature)%standard_name = "sea_water_potential_temperature"
      this%tracers(this%idx_temperature)%budget_id = TRACER_BUDGET_HEAT
      if (age_on) then
         this%idx_age = 3
         call this%tracers(this%idx_age)%init(grid, nz_ml)
         this%tracers(this%idx_age)%name = "age"
         this%tracers(this%idx_age)%long_name = "Ideal age of sea water"
         this%tracers(this%idx_age)%units = "s"
         this%tracers(this%idx_age)%standard_name = "age_of_sea_water"
      end if

      this%is_init = .true.
   end subroutine multilayer_state_init

   subroutine multilayer_state_destroy(this)
      class(multilayer_state_t), intent(inout) :: this
      integer :: i
      this%is_init = .false.
      if (allocated(this%tracers)) then
         do i = 1, size(this%tracers)
            call this%tracers(i)%destroy()
         end do
         deallocate (this%tracers)
      end if
      this%idx_salinity = 0
      this%idx_temperature = 0
      this%idx_age = 0
      this%idx_pseudo_salt = 0
      this%idx_buoyant_ice = 0
      this%buoyant_ice_g0 = 0.0_wp
      this%buoyant_ice_g1 = 0.0_wp
      this%registry_locked = .false.
      if (allocated(this%h_layer)) deallocate (this%h_layer)
      if (allocated(this%h_layer0)) deallocate (this%h_layer0)
      if (allocated(this%u_face_x_layer)) deallocate (this%u_face_x_layer)
      if (allocated(this%hu_face_x_layer)) deallocate (this%hu_face_x_layer)
      if (allocated(this%v_face_y_layer)) deallocate (this%v_face_y_layer)
      if (allocated(this%hv_face_y_layer)) deallocate (this%hv_face_y_layer)
      if (allocated(this%u_face_x_layer0)) deallocate (this%u_face_x_layer0)
      if (allocated(this%u_av_layer)) deallocate (this%u_av_layer)
      if (allocated(this%v_av_layer)) deallocate (this%v_av_layer)
      if (allocated(this%h_av_layer)) deallocate (this%h_av_layer)
      if (allocated(this%v_face_y_layer0)) deallocate (this%v_face_y_layer0)
      if (allocated(this%mass_flux_x_layer)) deallocate (this%mass_flux_x_layer)
      if (allocated(this%mass_flux_y_layer)) deallocate (this%mass_flux_y_layer)
      if (allocated(this%flux_h_layer)) deallocate (this%flux_h_layer)
      if (allocated(this%rho_layer)) deallocate (this%rho_layer)
      if (allocated(this%p_top)) deallocate (this%p_top)
      if (allocated(this%w_interface)) deallocate (this%w_interface)
      if (allocated(this%mass_budget_continuity)) deallocate (this%mass_budget_continuity)
      if (allocated(this%heat_budget_surface)) deallocate (this%heat_budget_surface)
      if (allocated(this%salt_budget_surface)) deallocate (this%salt_budget_surface)
      if (allocated(this%sw_absorb)) deallocate (this%sw_absorb)
      if (allocated(this%heat_budget_restore)) deallocate (this%heat_budget_restore)
      if (allocated(this%salt_budget_restore)) deallocate (this%salt_budget_restore)
      if (allocated(this%heat_budget_geothermal)) deallocate (this%heat_budget_geothermal)
      if (allocated(this%heat_budget_sponge)) deallocate (this%heat_budget_sponge)
      if (allocated(this%salt_budget_sponge)) deallocate (this%salt_budget_sponge)
      if (allocated(this%heat_budget_vert_adv)) deallocate (this%heat_budget_vert_adv)
      if (allocated(this%salt_budget_vert_adv)) deallocate (this%salt_budget_vert_adv)
      if (allocated(this%heat_budget_vdiff)) deallocate (this%heat_budget_vdiff)
      if (allocated(this%salt_budget_vdiff)) deallocate (this%salt_budget_vdiff)
      if (allocated(this%heat_budget_hdiff)) deallocate (this%heat_budget_hdiff)
      if (allocated(this%salt_budget_hdiff)) deallocate (this%salt_budget_hdiff)
      if (allocated(this%heat_budget_horiz_adv)) deallocate (this%heat_budget_horiz_adv)
      if (allocated(this%salt_budget_horiz_adv)) deallocate (this%salt_budget_horiz_adv)
      if (allocated(this%mass_budget_remap)) deallocate (this%mass_budget_remap)
      if (allocated(this%heat_budget_remap)) deallocate (this%heat_budget_remap)
      if (allocated(this%salt_budget_remap)) deallocate (this%salt_budget_remap)
      if (allocated(this%wet_mask)) deallocate (this%wet_mask)
      if (allocated(this%fw_dh)) deallocate (this%fw_dh)
      if (allocated(this%fw_passdown)) deallocate (this%fw_passdown)
      if (allocated(this%fw_dhT)) deallocate (this%fw_dhT)
      if (allocated(this%k_top)) deallocate (this%k_top)
      if (allocated(this%k_top_u)) deallocate (this%k_top_u)
      if (allocated(this%k_top_v)) deallocate (this%k_top_v)
      if (allocated(this%k_bot)) deallocate (this%k_bot)
      if (allocated(this%k_bot_u)) deallocate (this%k_bot_u)
      if (allocated(this%k_bot_v)) deallocate (this%k_bot_v)
   end subroutine multilayer_state_destroy

   pure function multilayer_state_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the ocean C-grid layer slot: the layer prognostics +
      !! face transports + RK2 saves + density/vertical diagnostics, the per-tracer registry
      !! (each tracer sums its own arrays; ideal-age rides the registry when on), and the
      !! device-resident conservation-budget accumulators.
      class(multilayer_state_t), intent(in) :: this
      integer(int64) :: nbytes
      integer :: it

      nbytes = arr_bytes(this%h_layer) + arr_bytes(this%h_layer0) &
               + arr_bytes(this%u_face_x_layer) + arr_bytes(this%hu_face_x_layer) &
               + arr_bytes(this%v_face_y_layer) + arr_bytes(this%hv_face_y_layer) &
               + arr_bytes(this%u_face_x_layer0) + arr_bytes(this%v_face_y_layer0) &
               + arr_bytes(this%u_av_layer) + arr_bytes(this%v_av_layer) &
               + arr_bytes(this%h_av_layer) &
               + arr_bytes(this%mass_flux_x_layer) + arr_bytes(this%mass_flux_y_layer) &
               + arr_bytes(this%flux_h_layer) + arr_bytes(this%rho_layer) &
               + arr_bytes(this%p_top) &
               + arr_bytes(this%w_interface) + arr_bytes(this%wet_mask) &
               + arr_bytes(this%fw_dh) + arr_bytes(this%fw_passdown) + arr_bytes(this%fw_dhT) &
               + arr_bytes(this%k_top) + arr_bytes(this%k_top_u) &
               + arr_bytes(this%k_top_v) &
               + arr_bytes(this%k_bot) + arr_bytes(this%k_bot_u) &
               + arr_bytes(this%k_bot_v) &
               + arr_bytes(this%mass_budget_continuity) &
               + arr_bytes(this%heat_budget_surface) + arr_bytes(this%salt_budget_surface) &
               + arr_bytes(this%sw_absorb) + arr_bytes(this%heat_budget_restore) + arr_bytes(this%salt_budget_restore) &
               + arr_bytes(this%heat_budget_geothermal) &
               + arr_bytes(this%heat_budget_sponge) + arr_bytes(this%salt_budget_sponge) &
               + arr_bytes(this%heat_budget_vert_adv) + arr_bytes(this%salt_budget_vert_adv) &
               + arr_bytes(this%heat_budget_vdiff) + arr_bytes(this%salt_budget_vdiff) &
               + arr_bytes(this%heat_budget_hdiff) + arr_bytes(this%salt_budget_hdiff) &
               + arr_bytes(this%heat_budget_horiz_adv) + arr_bytes(this%salt_budget_horiz_adv) &
               + arr_bytes(this%mass_budget_remap) &
               + arr_bytes(this%heat_budget_remap) + arr_bytes(this%salt_budget_remap)

      if (allocated(this%tracers)) then
         do it = 1, size(this%tracers)
            nbytes = nbytes + this%tracers(it)%bytes()
         end do
      end if
   end function multilayer_state_bytes

   subroutine multilayer_register_passive_tracer(this, grid, name, units, &
                                                 long_name, idx)
      !! Append a passive tracer (`eos_coeff = 0`, `budget_id = NONE`) to the registry, growing
      !! `tracers(:)` past the default S/T[/age] set. Returns its slot in `idx`, or `idx = 0` on
      !! refusal (registry not init'd, or locked by `enter_data`). MUST be called after `init`
      !! and BEFORE `enter_data`, and, on the ocean path, before `ocean_bc_state_init` sizes
      !! `bc%n_tracers`. The caller populates `c` once layer thicknesses exist, and may set
      !! `tracers(idx)%standard_name` / the pipeline opt-outs directly (public components).
      !! S/T/age keep their indices.
      class(multilayer_state_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      character(len=*), intent(in) :: name
      character(len=*), intent(in) :: units
      character(len=*), intent(in) :: long_name
      integer, intent(out) :: idx

      type(tracer_t), allocatable :: tmp(:)
      integer :: n_old, it

      idx = 0

      if (.not. this%is_init) then
         call error_ring_push("multilayer_state: register_passive_tracer("// &
                              trim(name)//") refused — registry not initialised "// &
                              "(call after init())")
         call global_logger%error("multilayer_state: register_passive_tracer("// &
                                  trim(name)//") refused — registry not initialised "// &
                                  "(call after init())")
         return
      end if

      if (this%registry_locked) then
         call error_ring_push("multilayer_state: register_passive_tracer("// &
                              trim(name)//") refused — registry locked by "// &
                              "enter_data (a slot appended now would never be "// &
                              "device-mapped on the mem:separate GPU build)")
         call global_logger%error("multilayer_state: register_passive_tracer("// &
                                  trim(name)//") refused — registry locked by "// &
                                  "enter_data (a slot appended now would never be "// &
                                  "device-mapped on the mem:separate GPU build)")
         return
      end if

      n_old = size(this%tracers)
      call move_alloc(this%tracers, tmp)
      allocate (this%tracers(n_old + 1))
      ! Deep-copy the existing tracers (intrinsic assignment reallocates the allocatable
      ! c / c0 components and copies their data).
      do it = 1, n_old
         this%tracers(it) = tmp(it)
      end do

      it = n_old + 1
      call this%tracers(it)%init(grid, this%nz_ml)
      this%tracers(it)%name = trim(name)
      this%tracers(it)%long_name = trim(long_name)
      this%tracers(it)%units = trim(units)
      this%tracers(it)%standard_name = ""
      this%tracers(it)%eos_coeff = 0.0_wp
      this%tracers(it)%eos_ref = 0.0_wp
      this%tracers(it)%budget_id = TRACER_BUDGET_NONE

      idx = it
   end subroutine multilayer_register_passive_tracer

   subroutine multilayer_state_enter_data(this)
      !! Attach the C-grid multilayer allocatables to the device. The tracer registry uses the
      !! two-step pattern: array descriptor first, then each element's c / c0 (NVHPC stdpar
      !! cannot dereference `tracers(it)%c` from a do-concurrent body otherwise).
      class(multilayer_state_t), intent(inout) :: this
      select type (this)
      type is (multilayer_state_t)
         call multilayer_state_enter_data_impl(this)
      end select
   end subroutine multilayer_state_enter_data

   subroutine multilayer_state_enter_data_impl(this)
      type(multilayer_state_t), intent(inout) :: this
      integer :: it

      !$acc enter data copyin(this%h_layer, this%h_layer0, &
      !$acc&                  this%u_face_x_layer, this%hu_face_x_layer, &
      !$acc&                  this%v_face_y_layer, this%hv_face_y_layer, &
      !$acc&                  this%u_face_x_layer0, this%v_face_y_layer0, &
      !$acc&                  this%u_av_layer, this%v_av_layer, this%h_av_layer, &
      !$acc&                  this%w_interface)
      !$acc enter data create(this%mass_flux_x_layer, this%mass_flux_y_layer, &
      !$acc&                  this%flux_h_layer)
      !$acc enter data copyin(this%p_top)
      !$acc enter data copyin(this%rho_layer, this%mass_budget_continuity, &
      !$acc&                  this%heat_budget_surface, this%salt_budget_surface, &
      !$acc&                  this%heat_budget_geothermal, &
      !$acc&                  this%heat_budget_sponge, this%salt_budget_sponge, &
      !$acc&                  this%heat_budget_vert_adv, this%salt_budget_vert_adv, &
      !$acc&                  this%heat_budget_vdiff, this%salt_budget_vdiff, &
      !$acc&                  this%heat_budget_hdiff, this%salt_budget_hdiff, &
      !$acc&                  this%heat_budget_horiz_adv, this%salt_budget_horiz_adv, &
      !$acc&                  this%mass_budget_remap, this%heat_budget_remap, &
      !$acc&                  this%salt_budget_remap, this%wet_mask)
      !$acc enter data copyin(this%fw_dh, this%fw_passdown, this%fw_dhT)
      if (allocated(this%sw_absorb)) then
         !$acc enter data copyin(this%sw_absorb)
      end if
      if (allocated(this%heat_budget_restore)) then
         !$acc enter data copyin(this%heat_budget_restore)
      end if
      if (allocated(this%salt_budget_restore)) then
         !$acc enter data copyin(this%salt_budget_restore)
      end if
      ! `copyin`, not `create`: the first-live-layer indices are filled on the HOST at
      ! configure (before this map) and never recomputed on device, so the seeded value has to
      ! travel with the map.
      !$acc enter data copyin(this%k_top, this%k_top_u, this%k_top_v)
      !$acc enter data copyin(this%k_bot, this%k_bot_u, this%k_bot_v)

      if (allocated(this%tracers)) then
         !$acc enter data copyin(this%tracers)
         do it = 1, size(this%tracers)
            !$acc enter data copyin(this%tracers(it)%c, &
            !$acc&                  this%tracers(it)%c0)
         end do
      end if

      this%registry_locked = .true.
   end subroutine multilayer_state_enter_data_impl

   subroutine multilayer_state_exit_data(this)
      !! Reverse of `enter_data`. Copy out the prognostic fields and the tracer c arrays (so
      !! post-run host inspection works), drop scratch + RK saves. The tracer registry tears
      !! down per-element first, then the array descriptor (mirror of `enter_data` order).
      class(multilayer_state_t), intent(inout) :: this
      select type (this)
      type is (multilayer_state_t)
         call multilayer_state_exit_data_impl(this)
      end select
   end subroutine multilayer_state_exit_data

   subroutine multilayer_state_exit_data_impl(this)
      type(multilayer_state_t), intent(inout) :: this
      integer :: it

      if (allocated(this%tracers)) then
         do it = 1, size(this%tracers)
            !$acc exit data copyout(this%tracers(it)%c)
            !$acc exit data delete(this%tracers(it)%c0)
         end do
         !$acc exit data delete(this%tracers)
      end if

      this%registry_locked = .false.

      !$acc exit data copyout(this%h_layer, &
      !$acc&                  this%u_face_x_layer, this%v_face_y_layer, &
      !$acc&                  this%hu_face_x_layer, this%hv_face_y_layer, &
      !$acc&                  this%w_interface)
      !$acc exit data copyout(this%rho_layer)
      !$acc exit data delete(this%p_top)
      !$acc exit data delete(this%h_layer0, &
      !$acc&                 this%u_av_layer, this%v_av_layer, this%h_av_layer, &
      !$acc&                 this%u_face_x_layer0, this%v_face_y_layer0, &
      !$acc&                 this%mass_flux_x_layer, this%mass_flux_y_layer, &
      !$acc&                 this%flux_h_layer, this%mass_budget_continuity, &
      !$acc&                 this%heat_budget_surface, this%salt_budget_surface, &
      !$acc&                 this%heat_budget_geothermal, &
      !$acc&                 this%heat_budget_sponge, this%salt_budget_sponge, &
      !$acc&                 this%heat_budget_vert_adv, this%salt_budget_vert_adv, &
      !$acc&                 this%heat_budget_vdiff, this%salt_budget_vdiff, &
      !$acc&                 this%heat_budget_hdiff, this%salt_budget_hdiff, &
      !$acc&                 this%heat_budget_horiz_adv, this%salt_budget_horiz_adv, &
      !$acc&                 this%mass_budget_remap, this%heat_budget_remap, &
      !$acc&                 this%salt_budget_remap, this%wet_mask)
      !$acc exit data delete(this%fw_dh, this%fw_passdown, this%fw_dhT)
      if (allocated(this%sw_absorb)) then
         !$acc exit data delete(this%sw_absorb)
      end if
      if (allocated(this%heat_budget_restore)) then
         !$acc exit data delete(this%heat_budget_restore)
      end if
      if (allocated(this%salt_budget_restore)) then
         !$acc exit data delete(this%salt_budget_restore)
      end if
      !$acc exit data delete(this%k_top, this%k_top_u, this%k_top_v)
      !$acc exit data delete(this%k_bot, this%k_bot_u, this%k_bot_v)
   end subroutine multilayer_state_exit_data_impl

#include "rdb_vanished_layer.inc"

end module rdb_multilayer_state
