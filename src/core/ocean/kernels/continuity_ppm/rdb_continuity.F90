!! Continuity-PPM kernel state + barotropic step.
module rdb_continuity
   !! Stores reusable workspace and exposes the C-grid continuity-PPM
   !! thickness-flux and tracer-step routines. The fluxes computed from
   !! face velocities and layer thicknesses are reused for tracer
   !! advection, preserving the discrete conservation relation. Boundary
   !! handling follows the configured ocean edge tags.
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_barotropic_state, only: barotropic_state_t
   use rdb_constants, only: H_VANISHED, wp, H_DIV_EPS
   use rdb_field_pool, only: fld_pool, field_pool_reserve, field_pool_acquire, field_pool_release
   use rdb_grid, only: hgrid_t
   use rdb_halo, only: halo_allreduce_max
   use rdb_lazy_fill, only: alloc_fill, device_fill
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, OBC_WALL, OBC_CLAMPED, OBC_PERIODIC, &
                                       OBC_TRIPOLAR_FOLD, ocean_bc_outer_face_tag
   use rdb_ocean_fold_apply, only: ocean_fold_wrap_centre_3d_state
   use rdb_ocean_fold_exchange, only: ocean_fold_north_v_face, ocean_fold_north_centre, &
                                      ocean_fold_north_u_face
   use rdb_ocean_gm, only: ocean_gm_t
   use rdb_ocean_halo, only: ocean_halo_centre, ocean_halo_face_x, ocean_halo_face_y, &
                             ocean_halo_is_decomposed_x, ocean_halo_is_decomposed_y
   use rdb_ocean_halo_tracers, only: ocean_halo_exchange_centre_tracers, ocean_halo_exchange_centre_batch
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_mle, only: ocean_mle_t, mle_fold_x, mle_fold_y
   use rdb_ocean_periodic, only: ocean_periodic_wrap_centre_3d, &
                                 ocean_periodic_wrap_face_x_3d, &
                                 ocean_periodic_wrap_face_y_3d
   use rdb_profiler, only: profiler_start, profiler_stop
   ! WENO tracer-face reconstruction ladder — reused verbatim from the
   ! coastal multilayer path (Q6).  Only the pure `!$acc routine seq`
   ! swept-average face helpers + the rung-degradation predicate are
   ! imported; the coastal driver kernel is not.  Called cross-module
   ! from `do concurrent` (the helpers carry `!$acc routine seq`).
   use rdb_recon_weno, only: plm_face_swept, weno5_face_swept, &
                             weno7_face_swept, weno9_face_swept, &
                             recon_rung_for_face, &
                             TRACER_RECON_PPM
   use rdb_scratch_3d, only: scratch_3d_buffer_t, &
                             scratch_3d_buffer_enter_data_impl, &
                             scratch_3d_buffer_exit_data_impl
   use rdb_tracer, only: TRACER_BUDGET_NONE, TRACER_BUDGET_HEAT, TRACER_BUDGET_SALT
   implicit none
   private

   ! Phase 2 (6b) windowed-drain floors.  DRAIN_MIN_H guards the drain's
   ! thickness divisions at vanishing thickness; DRAIN_MIN_VOL guards
   ! the per-pass Courant denominator areaT·hprev.  Same role as MOM6's
   ! Angstrom_H / a small volume floor.
   real(wp), parameter :: DRAIN_MIN_H = 1.0e-10_wp
   real(wp), parameter :: DRAIN_MIN_VOL = 1.0e-10_wp
   ! Fixed-budget pass count for the upfront availability limiter
   ! (drain_avail_limit).  Each pass is one FCT inflow-scaling sweep; the
   ! count bounds how far the per-cell positivity constraint diffuses
   ! across the C-grid stencil.  8 passes hold vol > 0 on the kitchensink.
   integer, parameter :: AVAIL_LIMIT_PASS = 8
   ! Windowed-advect budget weight.  The per-cell tracer budget accumulators
   ! (`ms%heat_budget_horiz_adv` / `salt_budget_horiz_adv`) hold the RAW SUM
   ! over both RK2 stages (`rk2_average` halves the state change;
   ! `ocean_budget_out` re-applies `RK2_STAGE_WEIGHT = 0.5`).  Writes made
   ! OUTSIDE a stage (window hold release, drain sub-cycle) must be
   ! pre-multiplied by 2; in-stage writes use weight 1.  Mutating this breaks
   ! `windowed_drain_with_surface_flux` (test_ocean_conservation_salt_heat).
   real(wp), parameter :: DRAIN_BUDGET_POST_AVERAGE_WEIGHT = 2.0_wp
   real(wp), parameter :: DRAIN_BUDGET_IN_STAGE_WEIGHT = 1.0_wp

   public :: continuity_t
   public :: continuity_batch_setup

   ! Production API — imported by rdb_ocean_dyn / rdb_ocean_state.
   ! Barotropic continuity flux compute/apply (fast barotropic loop).
   public :: continuity_compute_fluxes_barotropic
   public :: continuity_apply_fluxes_barotropic
   ! Production entry point: interleaved continuity+tracer directional (Lie)
   ! split, CWC-consistent.  Driven by rdb_ocean_dyn (split RK2).
   public :: continuity_tracer_step_split
   ! Gent-McWilliams thickness diffusion as its OWN sequential operator on
   ! the current thickness (MOM6 `thickness_diffuse`), after the dynamics.
   public :: continuity_gm_apply

   ! Sea-ice PR 4b: the five SIS2-equivalent PPM stencil helpers
   ! (mirror-at-land, swept-volume face flux, van-Leer slope, CW84 cell
   ! limiter, positivity limiter) promoted from test-only/private to
   ! production public — `rdb_ice_transport` reuses them verbatim
   ! (do NOT duplicate their bodies; SPEC_ice-pr4b-transport.md §2) to
   ! reconstruct the category-SUMMED ice/snow mass PPM parabola exactly
   ! as `continuity_zonal_flux`/`continuity_meridional_flux` do for the
   ! ocean layers.  All five are `!$acc routine seq`, safe to call from a
   ! `do concurrent` in any module.
   public :: ppm_mirror_h
   public :: volcfl_face
   public :: ppm_limited_slope
   public :: ppm_cell_limiter
   public :: ppm_limit_pos
   public :: ppm_h3_face_flux

   ! Phase 2 (6b) windowed horizontal tracer advection: accumulate the
   ! per-stage mass fluxes (TR_MODE_ACCUMULATE) over the DT_TRACER_ADVECT
   ! window, then drain them once at the window boundary.
   public :: continuity_tracer_drain
   integer, parameter, public :: TR_MODE_ADVECT = 0
      !! Every-step fused mode: advance h AND advect tracers each call
      !! (the historical default; ratio = 1 bypass).
   integer, parameter, public :: TR_MODE_ACCUMULATE = 1
   integer, parameter, public :: TR_MODE_NONE = 2
      !! h-only continuity: skip tracer advection AND window accumulation
      !! entirely.  Used by the pred_corr predictor (SPEC §2 P9 — MOM6's
      !! predictor continuity advances hp but never touches tracers; the
      !! predictor state is discarded except for u_av / h_av).
      !! Windowed mode (ratio > 1): advance h, accumulate
      !! 0.5·mass_flux·dt into uhtr/vhtr, SKIP the per-step tracer advect
      !! (c held frozen until the boundary drain).
   integer, parameter, public :: TR_MODE_PROVISIONAL = 3
      !! Thickness and the two density tracers advance; no other tracer, no
      !! heat / salt budget.  For a stage whose result is discarded (`rk3`).
   real(wp), parameter :: H_ROUND_KEEP = 1.0e-6_wp
      !! Thickness (m) the outflux limiter leaves behind when the update starts
      !! from another thickness than the fluxes (`from_start`).  Well above the
      !! rounding of a full layer, so a drained one stays positive and its
      !! concentration `(c h - outflow)/h` keeps its digits.

#ifdef RDB_ENABLE_TESTING
   ! ----------------------------------------------------------------------
   ! Exposed to the unit-test suite ONLY (built with -DRDB_ENABLE_TESTING;
   ! private in production builds).  None of these are imported by production
   ! code — they are reached intra-module on the hot path, or exist purely as
   ! test oracles — so guarding the publicity keeps the production API minimal
   ! while leaving the implementations untouched.
   ! ----------------------------------------------------------------------
   ! Directionally-split (MOM6-style) building blocks, called INTERNALLY by
   ! continuity_tracer_step_split; exposed for isolated unit testing.
   ! (ppm_mirror_h is now unconditionally public above — sea-ice PR 4b.)
   public :: continuity_zonal_flux
   public :: continuity_meridional_flux
   public :: continuity_apply_zonal
   public :: continuity_apply_meridional
   ! Positive-definite per-donor outflux limiters — exposed so the u_cor/v_cor
   ! re-matching test can snapshot pre/post flux + velocity across the limiter.
   public :: pd_limit_zonal_impl
   public :: pd_limit_meridional_impl
   public :: tracer_advect_zonal
   public :: tracer_advect_meridional
   ! Per-direction tracer-advect IMPLs — exposed so the conservation test can
   ! drive the budget-fill WITH vs WITHOUT the optional budget_adv arg on
   ! identical inputs (proving the fill loop never perturbs c — the
   ! present(budget_adv)-ABSENT path, which the wrapper-level S/T tests can't
   ! contrast because they always pass budget_adv for S and T).
   public :: tracer_advect_zonal_one_impl
   public :: tracer_advect_meridional_one_impl
   ! (ppm_limit_pos is now unconditionally public above — sea-ice PR 4b —
   ! load-bearing PPM positivity limiter used internally on the hot path.)
   ! No production caller — the unsplit (non-directionally-split) compute/
   ! apply/advect reference path, the oracle the split production path is
   ! validated against; continuity_step_split is the continuity-only wrapper
   ! (production runs the tracer-interleaved continuity_tracer_step_split).
   public :: continuity_compute_fluxes
   public :: continuity_apply_fluxes
   public :: tracer_advect
   public :: continuity_save_h_pair
   public :: continuity_step_split
   ! Phase 2 (6b) windowed-drain internals — exposed for the swept-flux
   ! oracle + reconstruction unit tests.
   public :: drain_swept_flux_x
   public :: drain_swept_flux_y
   public :: drain_parabola_x
   public :: drain_parabola_y
   public :: drain_reconstruct_hprev
   ! Q6 WENO drain internals — exposed for the reconstruction unit tests.
   public :: drain_fill_conc
   public :: drain_swept_flux_x_weno
   public :: drain_swept_flux_y_weno
   public :: drain_swept_flux_x_h3
   public :: drain_swept_flux_y_h3
#endif

   type :: continuity_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.  Prefer this to
         !! `allocated(...)` — tracks GPU device attachment too.
      real(wp) :: angstrom_h = 0.0_wp
         !! Phase-1 Lagrangian minimum-thickness floor (m). Set from
         !! cfg%ocean%isopycnal%angstrom_h at setup, but only PASSED to the
         !! h-update kernels when the active vcoord is VCOORD_LAGRANGIAN
         !! (gated at the dyn call site). 0 ⇒ off ⇒ bit-identical.
         !! The floor injects VOLUME (<= angstrom_h*areaT per floored cell-step),
         !! but the every-step tracer update divides by the stored floored
         !! thickness, so tracer CONTENT is kept and c is diluted. Exception: an
         !! overdrawn cell (h_new <= H_DIV_EPS) keeps c, so the floor creates at
         !! most angstrom_h*c there. The windowed drain does not carry the added
         !! thickness (refused with dt_tracer_advect_ratio > 1).
      logical :: y_first = .false.
         !! Split steps sweep y before x (`[ocean.bt] first_direction = "y"`).
      logical :: conservative_floor = .false.
         !! When `.true.` (set from cfg%ocean%isopycnal%conservative_floor at
         !! setup; requires angstrom_h > 0 + VCOORD_LAGRANGIAN) the injecting
         !! `max(h, angstrom_h)` floor is skipped in the h-update and replaced
         !! by the conservative per-column borrow in `rdb_ocean_min_thickness`,
         !! invoked from the dyn continuity site. Uses `mt_h_new` as scratch.
         !! Default `.false.` ⇒ legacy injecting floor ⇒ bit-identical.
      real(wp) :: h_min = 1.0e-6_wp
         !! Lower clip on cell-centred thickness during the update.
         !! Also used as the floor for `ppm_limit_pos` when
         !! `use_ppm_limit_pos = .true.` — same semantic role as
         !! MOM6's `GV%Angstrom_H` for the vanishing-layer limiter.
      real(wp) :: cfl_max = 0.5_wp
         !! Soft cap on per-face CFL before falling back to upwind.
      logical :: renorm_legacy_single_step = .false.
         !! Pre-Newton single-linear-step `uhbt` renormalisation: donors picked
         !! at the UNCORRECTED velocity, no CFL bracket, no iteration.  Set for
         !! wet/dry under `ssp_rk2` only: it does not write `u_cor`, which
         !! `pred_corr` reads.  The Newton form's donor re-pick and CFL
         !! bracket stabilise Lagrangian grounding (LAGRANGIAN_PGF_BUG.md §0) but
         !! drive a drying column's `h_layer` negative under wet/dry
         !! (`test_ocean_wetdry_driver`); wet/dry keeps positivity via
         !! `ppm_limit_pos` + the BT limiter, so it keeps this form.
      logical :: renorm_consistent_flux = .true.
         !! `[ocean.continuity] renorm_consistent_flux`.  When `.true.`, the
         !! `uhbt`/`vhbt` renormalisation evaluates a layer whose upwind donor
         !! flips under the correction as `(u0 + du)·h_face(new donor)`, and
         !! brackets the Newton solve with bisection (MOM6 `zonal_flux_adjust`).
         !! The historical `flux0 + du·h_face(new donor)` is discontinuous at the
         !! flip, by `u0·(h_new − h_old)·w`; Newton then has no root where
         !! `uhbt` falls in that gap and returns a transport of the wrong sign,
         !! an η dipole that pumps the undamped barotropic mode.  Default
         !! `.true.`; `.false.` restores the historical model.
      logical :: use_ppm_limit_pos = .false.
         !! MOM6 `PPM_limit_pos` analogue.  When `.true.`, the PPM
         !! face-thickness reconstruction in continuity adds a
         !! positivity-preserving limiter that shrinks h_left /
         !! h_right toward h_centre whenever the parabolic fit would
         !! produce an interior minimum below `h_min`.  At the
         !! `h_centre ≤ h_min` limit the reconstruction collapses
         !! to a constant (= upwind for that cell), bounding the
         !! mass flux by the actual layer thickness.  Default off
         !! keeps the pre-knob behaviour bit-identical.  Driver writes
         !! from `cfg%ocean%continuity%ppm_limit_pos`.
      logical :: vol_cfl = .false.
         !! MOM6 `vol_CFL` analogue.  When `.false.` (default) the
         !! continuity flux uses the PPM downwind EDGE value (the
         !! CFL→0 limit), bit-identical to the pre-knob behaviour.
         !! When `.true.` the donor-side face thickness is the
         !! swept-volume integral of the reconstructed parabola
         !! (`volcfl_face`), adding the missing O(CFL) term.  Fixes
         !! the dt-sensitive near-bed residual at steep shelf breaks.
         !! Driver writes from `cfg%ocean%continuity%vol_cfl`.
      logical :: positive_definite = .false.
         !! Positive-definite split continuity master switch.  When `.true.`
         !! the split layer continuity (`continuity_tracer_step_split` via
         !! `continuity_zonal_flux`/`continuity_meridional_flux`) keeps every
         !! layer `>= h_lim`: P1 floors the PPM reconstruction edges at
         !! `2·h_lim` (MOM6's positive-definite reconstruction); P2 (later)
         !! scales down per-donor outfluxes so no mass is created.  Set from
         !! `cfg%ocean%continuity%positive_definite` at setup.  Host-side
         !! control scalar — read into a local before each DC loop (never
         !! dereferenced inside a device loop).  Default `.false.` ⇒ untaken
         !! branches only ⇒ bit-identical.
      real(wp) :: h_lim = 0.0_wp
         !! Positive-definite thickness floor (m).  Derived at setup:
         !! `cfg%ocean%isopycnal%angstrom_h` on VCOORD_LAGRANGIAN, else 0.
         !! Only consumed under `positive_definite = .true.`; at `h_lim = 0`
         !! (every non-Lagrangian coord) the P1 `max(edge, 2·h_lim)` floor is
         !! inert (edges are already `>= 0`), but the P2 outflux limiter still
         !! engages to keep every layer `>= 0` (avail = max(h, 0)).
      logical :: window_hold_open = .false.
         !! True while a windowed budget hold is open (tracer `c` held while
         !! `h_layer` advanced; `tracer_window_hold` booked `Σ c·δh`).  Set in
         !! `continuity_tracer_step_split` (TR_MODE_ACCUMULATE), cleared by
         !! `continuity_tracer_drain` after `tracer_window_release`.
         !!
         !! `.false.` means no hold was booked (white-box tests seeding the
         !! drain directly); `.true.` means a release is owed.  Host-only.
      logical :: windowed_advection = .false.
         !! Gates the ALLOCATION of the windowed-advection state (3D `uhtr`/`vhtr`
         !! accumulators + drain workspace), consumed only when
         !! `dt_tracer_advect_ratio > 1`.  Latched from cfg BEFORE `init(grid)`
         !! by `ocean_state_init_from_config`; callers using the drain must
         !! enable it before `init`.  Default `.false.`.
      integer :: n_limited_step = 0
         !! P2 diagnostic counter: number of interior faces whose mass flux
         !! the positive-definite limiter scaled (θ_donor < 1) this outer-step
         !! call, summed over the zonal + meridional passes.  Host-side scalar
         !! (the `do concurrent reduce(+:...)` returns to the host); zeroed
         !! at the top of every `continuity_tracer_step_split` call.  P3 drains
         !! it to the console stats line.  0 ⇒ no limiting fired (the healthy
         !! case; MOM6-style graceful degradation must be loud).
      integer(int64) :: n_limited_total = 0_int64
         !! Running total of `n_limited_step` over every
         !! `continuity_tracer_step_split` call.  The driver drains its per-report
         !! delta to the console.  Grows only under `positive_definite` or `rk3`,
         !! so a nonzero total signals the limiter is active.  A `uniform_z`
         !! isopycnal (VCOORD_LAGRANGIAN) stack shows a large, growing count
         !! legitimately (most layers sit at the floor); a healthy zstar/sigma
         !! run sits at 0.  int64 because the floored case can exceed 2·10⁹.
      integer :: drain_iter_max = 0
         !! Largest sub-cycle pass count any windowed-drain call has used
         !! (test diagnostic only -- nothing in the solver reads it; the
         !! post-reduction value when decomposed).
      integer :: drain_carry_windows = 0
         !! Number of windowed-drain calls that stopped at the pass cap with
         !! transport still undrained and carried it into the next window
         !! (`uhtr/vhtr` seeded from the leftover).  Per-rank diagnostic,
         !! not reduced across ranks; nothing in the solver reads it.
      integer(int64) :: drain_carry_faces = 0_int64
         !! Running total, over all carrying drains, of the faces whose
         !! carried transport was non-zero (ghost-band images included).
         !! Per-rank diagnostic, not reduced across ranks.
      logical :: tracer_h3 = .false.
         !! Horizontal tracer-advection edge scheme of the every-step split
         !! path (`tracer_advect_{zonal,meridional}_one_impl`, GM bolus
         !! included).  `.false.` = today's van Leer-slope PPM edge value
         !! picked by upwind (bit-identical default); `.true.` = `ppm_h3`,
         !! Huynh (1997) 3rd-order edges + Colella & Woodward (1984) limiter
         !! + swept-volume (CFL-corrected) flux.  Set at configure from
         !! `[ocean.vmix] tracer_advection_scheme`.  Host control scalar,
         !! passed as a dummy; never dereferenced in a device loop.
      integer :: tracer_recon = TRACER_RECON_PPM
         !! Face-reconstruction scheme for the WINDOWED tracer-advection
         !! drain (Q6; `dt_tracer_advect_ratio > 1` path only).  0 = CW-PPM
         !! (default, bit-identical), 1/2/3 = WENO5/7/9-Z swept-average
         !! (rung-adaptive, degrades near land/walls).  Set at configure
         !! from `[ocean.vmix] tracer_recon`.  Host-side control knob:
         !! the drain reads it to pick a face kernel — never dereferenced
         !! inside a device loop, so it rides the struct copyin.
         !! The every-step (ratio = 1) advect path is unaffected (stays
         !! CW-PPM) — WENO is a drain-only scheme in this wave.

      ! ---- Face-reconstruction workspace ----
      ! `h_face_left_x(i,j,k)` is the value AT east face i extrapolated from the
      ! left cell (i-1), i.e. h_R of cell i-1; `h_face_right_x(i,j,k)` is
      ! extrapolated from the right cell (i), i.e. h_L of cell i.
      ! Upwind: left if u >= 0, right if u < 0.
      type(scratch_3d_buffer_t) :: h_face_left_x
         !! Left-state thickness at east faces.
      type(scratch_3d_buffer_t) :: h_face_right_x
         !! Right-state thickness at east faces.
      type(scratch_3d_buffer_t) :: h_face_left_y
         !! Left-state thickness at north faces.
      type(scratch_3d_buffer_t) :: h_face_right_y
         !! Right-state thickness at north faces.
      type(scratch_3d_buffer_t) :: mt_h_new
         !! Cell-centred `(nx,ny,nz)` scratch for the conservative
         !! minimum-thickness borrow (`conservative_floor`).  Holds the
         !! floor-only target thickness field between the h-update and the
         !! h_layer overwrite.  Unused (but allocated + mapped) when the knob
         !! is off — the DC kernels never touch it in that case.
      type(scratch_3d_buffer_t) :: mt_grounded
         !! `(nx,ny,1)` grounded-column mask (1.0 = any layer below floor)
         !! for the borrow's early-exit restructure: built in one coalesced
         !! pass, consumed by every borrow kernel in place of per-face
         !! column re-scans.  Same lifetime/mapping as `mt_h_new`.
      type(scratch_3d_buffer_t) :: h_pair_prev
         !! `(nx,ny,nz)` snapshot of the layer thickness taken IMMEDIATELY
         !! before each directional thickness update (`h⁻` of the `h⁻ → h⁺`
         !! pair).  The tracer-advection kernels then take the pair
         !! `(h_pair_prev, ms%h_layer)` from the caller, so the thickness the
         !! tracer sees is, by construction, the one continuity used.
         !! Allocated + device-mapped unconditionally (like `pd_theta`).
      type(scratch_3d_buffer_t) :: pd_theta
         !! `(nx,ny,nz)` cell-centred per-donor availability factor θ(i,j,k)
         !! for the P2 positive-definite outflux limiter.  Built once per
         !! direction pass (over the FULL range incl. ghosts, so any cell that
         !! can donate to a swept face has a current θ), then each interior
         !! face is scaled by its upwind donor's θ.  Allocated + device-mapped
         !! UNCONDITIONALLY (like `mt_h_new`/`mt_grounded`) — the enter_data
         !! contract has no config visibility, and at `nx·ny·nz` reals the
         !! footprint matches `mt_h_new` already carried; unused (but present)
         !! when `positive_definite = .false.`.

      ! ---- Face-transport accumulators ----
      ! Persistent device-resident accumulators for windowed tracer
      ! advection. The window-boundary reconstruction closes continuity
      ! by construction. Unused at ratio = 1.
      ! Shapes mirror mass_flux_x/y_layer: east-face (nx+1,ny,nz),
      ! north-face (nx,ny+1,nz).
      real(wp), allocatable :: uhtr(:, :, :)
         !! Accumulated zonal face transport (m^3, area-weighted ·dt).
      real(wp), allocatable :: vhtr(:, :, :)
         !! Accumulated meridional face transport (m^3, area-weighted ·dt).
      real(wp) :: t_dyn_rel_adv = 0.0_wp
         !! Elapsed dynamics time (s) accumulated since the last tracer
         !! advect / accumulator reset.  Adds `dt` once per outer step.

      ! ---- Windowed-drain workspace ----
      ! Scratch of the fixed-budget drain, shapes matching the C-grid faces and cell centres.
      ! `hprev_work` and `h_win_start` are owned (allocated only with windowed advection);
      ! every POINTER below is call scratch: `continuity_tracer_drain` points it into the
      ! shared field pool (`rdb_field_pool`) for one call (`drain_fp_bind`) and nullifies it
      ! before returning, so it is null everywhere else.
      real(wp), allocatable :: hprev_work(:, :, :)
      real(wp), allocatable :: h_win_start(:, :, :)
         !! Layer thickness captured when an accumulation window OPENS.
         !! Paired with `window_hold_open`: the per-stage hold books
         !! `Σ c·δh` against the evolving `h_layer`, and the release cancels
         !! it against THIS array, the exact window-start thickness.
         !! (Releasing against the reconstructed `hprev` instead would be equivalent only where
         !! `hprev == h_win_start` exactly, and would silently convert any
         !! reconstruction residual — e.g. from a thin-layer `h_min` clip —
         !! into a tracer-mass drift.)
         !! Evolving (drained) layer thickness during the sub-cycle (m).
      real(wp), pointer, contiguous :: uhr_x(:, :, :) => null()
         !! Remaining unspent zonal transport this window (m^3).
      real(wp), pointer, contiguous :: uhr_y(:, :, :) => null()
         !! Remaining unspent meridional transport this window (m^3).
      real(wp), pointer, contiguous :: uhh_x(:, :, :) => null()
         !! Per-pass limited zonal transport portion (m^3).
      real(wp), pointer, contiguous :: uhh_y(:, :, :) => null()
         !! Per-pass limited meridional transport portion (m^3).
      real(wp), pointer, contiguous :: tr_flux_x(:, :, :) => null()
      integer :: ntb = 0
         !! Tracers packed for the batched ppm_h3 drain (0 = per-tracer path).
      integer :: nbc = 8
         !! Packed slots per flux/update launch (`[ocean.vmix] drain_tracer_batch`); `fbx`/`fby`
         !! hold this many, so the per-pass flux memory does not grow with the tracer count.
      integer, allocatable :: tb_it(:), tb_bud(:)
         !! Packed slot -> tracer index, and its budget (0 none, 1 heat, 2 salt).
      real(wp), pointer, contiguous :: trb(:, :, :, :) => null(), fbx(:, :, :, :) => null(), &
                                       fby(:, :, :, :) => null()
         !! Packed tracers and their per-pass face fluxes, (.., ntb).  `continuity_batch_setup`.
         !! Per-pass zonal tracer flux F (m^3 · concentration).
      real(wp), pointer, contiguous :: tr_flux_y(:, :, :) => null()
         !! Per-pass meridional tracer flux F (m^3 · concentration).
      real(wp), pointer, contiguous :: tr_work(:, :, :) => null()
         !! Current concentration (rebuilt per pass from `c` on `hprev_work`).
      real(wp), pointer, contiguous :: pal(:, :, :) => null()
         !! CW parabola left-edge value per cell (rebuilt per pass).
      real(wp), pointer, contiguous :: par(:, :, :) => null()
         !! CW parabola right-edge value per cell (rebuilt per pass).
      real(wp), pointer, contiguous :: pa6(:, :, :) => null()
         !! CW parabola curvature a6 = 6·Tr − 3·(aL+aR) (rebuilt per pass).
   contains
      procedure, non_overridable :: init => continuity_init
      procedure, non_overridable :: destroy => continuity_destroy
      procedure, non_overridable :: enter_data => continuity_enter_data
      procedure, non_overridable :: exit_data => continuity_exit_data
      procedure, non_overridable :: bytes => continuity_bytes
   end type continuity_t

   integer, parameter :: RENORM_MAXIT = 8
      !! Newton iterations for the `Sum_k uh_k == uhbt` reconciliation.  The
      !! flux is a NONLINEAR function of the correction `du` because the donor
      !! cell is picked by `sign(u)`: adding `du` can flip a layer's velocity
      !! sign, changing its `h_face`, so a single linear step does not actually
      !! land on `uhbt`.  MOM6 solves the same equation with Newton + bisection
      !! (`zonal_flux_adjust`, up to 20 its).
      !! When no donor flips -- the overwhelmingly common case -- iteration 2
      !! sees zero residual and exits, so the result is BIT-IDENTICAL to the
      !! previous single-step form.
   real(wp), parameter :: RENORM_VR_MIN = 1.0e-12_wp
      !! Floor below which a layer's viscous remnant γ_k is treated as zero
      !! when bracketing `du` — such a layer receives no barotropic increment,
      !! so it constrains nothing and must not divide the CFL bound.
   real(wp), parameter :: RENORM_CFL = 0.25_wp
      !! CFL cap on the reconciliation correction (MOM6 CONTINUITY_CFL_LIMIT,
      !! default 0.5).  MOM6 brackets its Newton solve by this and will ACCEPT
      !! a residual `uhbt` mismatch rather than hand any layer a super-CFL
      !! velocity.  Without the
      !! bracket the solve can satisfy the transport constraint by assigning a
      !! huge `du` to a near-massless layer -- which is exactly the grounded
      !! sliver case here.
   real(wp), parameter :: RENORM_TOL = 1.0e-12_wp
      !! Relative convergence tolerance on `|uhbt - Sum_k uh_k|`.
   integer, parameter :: RENORM_MAXIT_CONSISTENT = 20
      !! Iteration cap when `renorm_consistent_flux` is on (MOM6
      !! `zonal_flux_adjust` also allows 20).  Newton lands on a
      !! single-kink root in <= 3 iterations; the head-room is for the
      !! bisection fallback on a many-layer face with several donor flips.

contains

   subroutine continuity_init(this, grid, nz_ml)
      !! Allocate the 4 face-reconstruction scratch buffers sized at
      !! (nx_face, ny_face, nz).  Default nz=1 covers the barotropic
      !! kernel; passing `nz_ml` sizes them for the multilayer
      !! kernel without forcing a separate init routine.  Ocean
      !! init passes `state%multilayer%nz_ml` when the multilayer
      !! state is in play.
      class(continuity_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      ! East-face shapes: (nx+1, ny, nz)
      call this%h_face_left_x%init(nx + 1, ny, nz, "continuity_h_face_left_x")
      call this%h_face_right_x%init(nx + 1, ny, nz, "continuity_h_face_right_x")
      ! North-face shapes: (nx, ny+1, nz)
      call this%h_face_left_y%init(nx, ny + 1, nz, "continuity_h_face_left_y")
      call this%h_face_right_y%init(nx, ny + 1, nz, "continuity_h_face_right_y")
      ! Cell-centred conservative min-thickness target scratch: (nx, ny, nz)
      call this%mt_h_new%init(nx, ny, nz, "continuity_mt_h_new")
      call this%mt_grounded%init(nx, ny, 1, "continuity_mt_grounded")
      ! P2 positive-definite outflux-limiter θ scratch (unconditional).
      call this%pd_theta%init(nx, ny, nz, "continuity_pd_theta")
      call this%h_pair_prev%init(nx, ny, nz, "continuity_h_pair_prev")

      this%t_dyn_rel_adv = 0.0_wp
      ! Windowed advection uses 13 additional 3D arrays (about 3.7 GiB
      ! at 600x600x100), so allocate them only when enabled. Direct
      ! continuity_init callers must set windowed_advection before init.
      ! Setup initializes the arrays on the host before mapping them.
      if (this%windowed_advection) then
         allocate (this%uhtr(nx + 1, ny, nz))
         allocate (this%vhtr(nx, ny + 1, nz))
         this%uhtr = 0.0_wp
         this%vhtr = 0.0_wp
         allocate (this%hprev_work(nx, ny, nz), source=0.0_wp)
         allocate (this%h_win_start(nx, ny, nz))
         call alloc_fill(this%h_win_start, 0.0_wp)
         ! The drain's call scratch lives in the shared field pool (per-tracer layout;
         ! `continuity_batch_setup` reserves the batched one).
         call field_pool_reserve(drain_fp_real(nx, ny, nz, 0, 0), 0_int64)
      end if

      this%is_init = .true.
   end subroutine continuity_init

   subroutine continuity_destroy(this)
      class(continuity_t), intent(inout) :: this
      this%is_init = .false.
      call this%h_face_left_x%destroy()
      call this%h_face_right_x%destroy()
      call this%h_face_left_y%destroy()
      call this%h_face_right_y%destroy()
      call this%mt_h_new%destroy()
      call this%mt_grounded%destroy()
      call this%pd_theta%destroy()
      call this%h_pair_prev%destroy()
      if (allocated(this%uhtr)) deallocate (this%uhtr)
      if (allocated(this%vhtr)) deallocate (this%vhtr)
      if (allocated(this%hprev_work)) deallocate (this%hprev_work)
      if (allocated(this%h_win_start)) deallocate (this%h_win_start)
      if (allocated(this%tb_it)) deallocate (this%tb_it, this%tb_bud)
      this%ntb = 0
      call drain_fp_unbind(this)
   end subroutine continuity_destroy

   subroutine continuity_enter_data(this)
      !! The root state mapping supplies the descriptor; map the component
      !! buffers below rather than duplicating the derived-type mapping.
      class(continuity_t), intent(inout) :: this
      select type (this)
      type is (continuity_t)
         call continuity_enter_data_impl(this)
      end select
   end subroutine continuity_enter_data

   subroutine continuity_enter_data_impl(this)
      type(continuity_t), intent(inout) :: this
      call scratch_3d_buffer_enter_data_impl(this%h_face_left_x)
      call scratch_3d_buffer_enter_data_impl(this%h_face_right_x)
      call scratch_3d_buffer_enter_data_impl(this%h_face_left_y)
      call scratch_3d_buffer_enter_data_impl(this%h_face_right_y)
      call scratch_3d_buffer_enter_data_impl(this%mt_h_new)
      call scratch_3d_buffer_enter_data_impl(this%mt_grounded)
      call scratch_3d_buffer_enter_data_impl(this%pd_theta)
      call scratch_3d_buffer_enter_data_impl(this%h_pair_prev)
      ! Attach the optional windowed-advection accumulators when allocated.
      if (allocated(this%uhtr)) then
         !$acc enter data copyin(this%uhtr, this%vhtr)
      end if
      ! Attach the optional windowed-drain workspace when allocated.
      if (allocated(this%hprev_work)) then
         !$acc enter data create(this%h_win_start)
         call device_fill(this%h_win_start, 0.0_wp)
         !$acc enter data copyin(this%hprev_work)
      end if
      if (allocated(this%tb_bud)) then
         !$acc enter data copyin(this%tb_bud)
      end if
   end subroutine continuity_enter_data_impl

   subroutine continuity_exit_data(this)
      class(continuity_t), intent(inout) :: this
      select type (this)
      type is (continuity_t)
         call continuity_exit_data_impl(this)
      end select
   end subroutine continuity_exit_data

   subroutine continuity_exit_data_impl(this)
      type(continuity_t), intent(inout) :: this
      if (allocated(this%hprev_work)) then
         !$acc exit data delete(this%hprev_work)
         !$acc exit data delete(this%h_win_start)
      end if
      if (allocated(this%uhtr)) then
         !$acc exit data delete(this%vhtr, this%uhtr)
      end if
      call scratch_3d_buffer_exit_data_impl(this%mt_h_new)
      call scratch_3d_buffer_exit_data_impl(this%mt_grounded)
      call scratch_3d_buffer_exit_data_impl(this%pd_theta)
      call scratch_3d_buffer_exit_data_impl(this%h_pair_prev)
      call scratch_3d_buffer_exit_data_impl(this%h_face_left_x)
      call scratch_3d_buffer_exit_data_impl(this%h_face_right_x)
      call scratch_3d_buffer_exit_data_impl(this%h_face_left_y)
      call scratch_3d_buffer_exit_data_impl(this%h_face_right_y)
      if (allocated(this%tb_bud)) then
         !$acc exit data delete(this%tb_bud)
      end if
   end subroutine continuity_exit_data_impl

   pure subroutine continuity_compute_fluxes_barotropic(grid, metrics, this, bs)
      !! PPM face reconstruction + per-face mass flux + cell-centred flux
      !! divergence for the barotropic C-grid state.
      !!
      !! Curvilinear: face transport is `uh = u·h_face·dy_cu` [m³/s] (east),
      !! `vh = v·h_face·dx_cv` (north); divergence is `Δuh·iareaT`.  `mass_flux_x/y`
      !! carry this transport, read by every consumer (tracer advect, `uhbt` renormalise).
      !! Passes: limited PPM face values; upwind flux with domain-wall faces zeroed;
      !! divergence `flux_h`.  Cells within 2 of the boundary use first order.  Loop
      !! j-then-i for NVHPC GPU coalescing.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(barotropic_state_t), intent(inout) :: bs

      integer :: nx, ny, nzf
      logical :: do_pos
      real(wp) :: h_min_pos

      nx = grid%nx_total
      ny = grid%ny_total
      do_pos = this%use_ppm_limit_pos
      h_min_pos = this%h_min

      ! The PPM edge buffers are sized `nz_ml` (or 1); only layer 1 is used here.
      nzf = size(this%h_face_left_x%data, 3)
      call cfb_fluxes_impl(nx, ny, nzf, do_pos, h_min_pos, bs%h, metrics%wet_T, bs%u_face_x, bs%v_face_y, &
                           metrics%dy_cu, metrics%dx_cv, metrics%iareaT, this%h_face_left_x%data, &
                           this%h_face_right_x%data, this%h_face_left_y%data, this%h_face_right_y%data, &
                           bs%mass_flux_x, bs%mass_flux_y, bs%flux_h)
   end subroutine continuity_compute_fluxes_barotropic

   pure subroutine cfb_fluxes_impl(nx, ny, nzf, do_pos, h_min_pos, h, wet_T, u_face_x, v_face_y, dy_cu, &
                                   dx_cv, iareaT, h_face_left_x, h_face_right_x, h_face_left_y, &
                                   h_face_right_y, mass_flux_x, mass_flux_y, flux_h)
      !! Flat explicit-shape impl of `continuity_compute_fluxes_barotropic`: indexing
      !! `bs%`/`this%`/`metrics%` in the loops made ifx re-map the parents every
      !! launch.  `nzf` is the edge buffers' layer count; layer 1 is written.
      integer, intent(in) :: nx, ny, nzf
      logical, intent(in) :: do_pos
      real(wp), intent(in) :: h_min_pos
      real(wp), intent(in) :: h(nx, ny), wet_T(nx, ny), iareaT(nx, ny)
      real(wp), intent(in) :: u_face_x(nx + 1, ny), v_face_y(nx, ny + 1)
      real(wp), intent(in) :: dy_cu(nx + 1, ny), dx_cv(nx, ny + 1)
      real(wp), intent(inout) :: h_face_left_x(nx + 1, ny, nzf), h_face_right_x(nx + 1, ny, nzf)
      real(wp), intent(inout) :: h_face_left_y(nx, ny + 1, nzf), h_face_right_y(nx, ny + 1, nzf)
      real(wp), intent(inout) :: mass_flux_x(nx + 1, ny), mass_flux_y(nx, ny + 1)
      real(wp), intent(inout) :: flux_h(nx, ny)
      integer :: i, j
      real(wp) :: dh_m1, dh_0, dh_p1, h_left, h_right, u, v, h_face
      real(wp) :: hm2, hm1, h0, hp1, hp2

      ! ============================================================
      ! X-DIRECTION reconstruction (5-point stencil per cell)
      ! ============================================================
      ! Interior cells i = 3..nx-2 — full 5-point PPM
      do concurrent(j=1:ny, i=3:nx - 2) &
         local(dh_m1, dh_0, dh_p1, h_left, h_right, &
               hm2, hm1, h0, hp1, hp2)
         ! Mirror-h: replace a LAND neighbour's held floor-h with the
         ! local cell's so the parabola sees a reflected coast (C2).
         h0 = h(i, j)
         hm1 = ppm_mirror_h(h(i - 1, j), h0, wet_T(i - 1, j))
         hp1 = ppm_mirror_h(h(i + 1, j), h0, wet_T(i + 1, j))
         hm2 = ppm_mirror_h(h(i - 2, j), hm1, wet_T(i - 2, j))
         hp2 = ppm_mirror_h(h(i + 2, j), hp1, wet_T(i + 2, j))
         call ppm_limited_slope(hm2, hm1, h0, dh_m1)
         call ppm_limited_slope(hm1, h0, hp1, dh_0)
         call ppm_limited_slope(h0, hp1, hp2, dh_p1)
         ! Slope-flatten: zero the centre slope if the 3-cell stencil
         ! touches land (as MOM6 does); bit-identical for all-wet (×1).
         dh_0 = dh_0*wet_T(i - 1, j)*wet_T(i, j)*wet_T(i + 1, j)
         h_left = 0.5_wp*(hm1 + h0) - (dh_0 - dh_m1)/6.0_wp
         h_right = 0.5_wp*(h0 + hp1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(h0, h_left, h_right)
         if (do_pos) call ppm_limit_pos(h0, h_left, h_right, h_min_pos)
         h_face_right_x(i, j, 1) = h_left
         h_face_left_x(i + 1, j, 1) = h_right
      end do
      ! Boundary cells (i = 1, 2, nx-1, nx): 1st-order — h_face_*
      ! at the four border faces (1, 2, nx, nx+1) just take the
      ! abutting cell's centre value.  Face 1 and face nx+1 are
      ! walls (mass_flux forced to 0); face 2 and face nx use a
      ! one-sided downwind reconstruction equivalent to 1st-order.
      do concurrent(j=1:ny)
         h_face_left_x(1, j, 1) = h(1, j)
         h_face_right_x(1, j, 1) = h(1, j)
         h_face_left_x(2, j, 1) = h(1, j)
         h_face_right_x(2, j, 1) = h(2, j)
         ! Face 3: cell 2's right edge (h_face_left at face 3) falls
         ! back to 1st order — its 5-point PPM stencil needs cell 0.
         ! Same for cell 2's left-edge contribution at face 3
         ! (h_face_right at face 3).
         h_face_left_x(3, j, 1) = h(2, j)
         h_face_right_x(3, j, 1) = h(2, j)
         ! Face nx-1: mirror of face 3.
         h_face_right_x(nx - 1, j, 1) = h(nx - 1, j)
         h_face_left_x(nx, j, 1) = h(nx - 1, j)
         h_face_right_x(nx, j, 1) = h(nx, j)
         h_face_left_x(nx + 1, j, 1) = h(nx, j)
         h_face_right_x(nx + 1, j, 1) = h(nx, j)
      end do

      ! X-direction face transport (upwind pick from h_face_left/right_x).
      ! uh = u·h_face·dy_cu(i,j) [m³/s] — face-width-weighted (design §2).
      do concurrent(j=1:ny, i=2:nx) local(u, h_face)
         u = u_face_x(i, j)
         if (u >= 0.0_wp) then
            h_face = h_face_left_x(i, j, 1)
         else
            h_face = h_face_right_x(i, j, 1)
         end if
         mass_flux_x(i, j) = u*h_face*dy_cu(i, j)
      end do
      do concurrent(j=1:ny)
         mass_flux_x(1, j) = 0.0_wp
         mass_flux_x(nx + 1, j) = 0.0_wp
      end do

      ! ============================================================
      ! Y-DIRECTION reconstruction (mirror of X)
      ! ============================================================
      do concurrent(j=3:ny - 2, i=1:nx) &
         local(dh_m1, dh_0, dh_p1, h_left, h_right, &
               hm2, hm1, h0, hp1, hp2)
         h0 = h(i, j)
         hm1 = ppm_mirror_h(h(i, j - 1), h0, wet_T(i, j - 1))
         hp1 = ppm_mirror_h(h(i, j + 1), h0, wet_T(i, j + 1))
         hm2 = ppm_mirror_h(h(i, j - 2), hm1, wet_T(i, j - 2))
         hp2 = ppm_mirror_h(h(i, j + 2), hp1, wet_T(i, j + 2))
         call ppm_limited_slope(hm2, hm1, h0, dh_m1)
         call ppm_limited_slope(hm1, h0, hp1, dh_0)
         call ppm_limited_slope(h0, hp1, hp2, dh_p1)
         dh_0 = dh_0*wet_T(i, j - 1)*wet_T(i, j)*wet_T(i, j + 1)
         h_left = 0.5_wp*(hm1 + h0) - (dh_0 - dh_m1)/6.0_wp
         h_right = 0.5_wp*(h0 + hp1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(h0, h_left, h_right)
         if (do_pos) call ppm_limit_pos(h0, h_left, h_right, h_min_pos)
         h_face_right_y(i, j, 1) = h_left
         h_face_left_y(i, j + 1, 1) = h_right
      end do
      do concurrent(i=1:nx)
         h_face_left_y(i, 1, 1) = h(i, 1)
         h_face_right_y(i, 1, 1) = h(i, 1)
         h_face_left_y(i, 2, 1) = h(i, 1)
         h_face_right_y(i, 2, 1) = h(i, 2)
         h_face_left_y(i, 3, 1) = h(i, 2)
         h_face_right_y(i, 3, 1) = h(i, 2)
         h_face_right_y(i, ny - 1, 1) = h(i, ny - 1)
         h_face_left_y(i, ny, 1) = h(i, ny - 1)
         h_face_right_y(i, ny, 1) = h(i, ny)
         h_face_left_y(i, ny + 1, 1) = h(i, ny)
         h_face_right_y(i, ny + 1, 1) = h(i, ny)
      end do

      do concurrent(j=2:ny, i=1:nx) local(v, h_face)
         v = v_face_y(i, j)
         if (v >= 0.0_wp) then
            h_face = h_face_left_y(i, j, 1)
         else
            h_face = h_face_right_y(i, j, 1)
         end if
         mass_flux_y(i, j) = v*h_face*dx_cv(i, j)
      end do
      do concurrent(i=1:nx)
         mass_flux_y(i, 1) = 0.0_wp
         mass_flux_y(i, ny + 1) = 0.0_wp
      end do

      ! ============================================================
      ! Cell-centred flux divergence (transport divergence · iareaT)
      ! ============================================================
      do concurrent(j=1:ny, i=1:nx)
         flux_h(i, j) = &
            ((mass_flux_x(i + 1, j) - mass_flux_x(i, j)) + &
             (mass_flux_y(i, j + 1) - mass_flux_y(i, j)))*iareaT(i, j)
      end do
   end subroutine cfb_fluxes_impl

   pure subroutine continuity_apply_fluxes_barotropic(bs, dt)
      !! Forward-Euler step: h <- h - dt * flux_h.  The full
      !! split-explicit RK2 scheme (Phase 4) wraps two of these calls
      !! around an RK2 averaging pass; for Phase 2 this single-stage
      !! step is enough to exercise the kernel under the lake-at-rest,
      !! Gaussian-hump, and mass-conservation tests.
      type(barotropic_state_t), intent(inout) :: bs
      real(wp), intent(in) :: dt
      integer :: nx, ny

      nx = size(bs%h, 1)
      ny = size(bs%h, 2)

      call cab_apply_impl(nx, ny, dt, bs%h, bs%flux_h)
   end subroutine continuity_apply_fluxes_barotropic

   pure subroutine cab_apply_impl(nx, ny, dt, h, flux_h)
      !! Flat explicit-shape impl of `continuity_apply_fluxes_barotropic`:
      !! indexing `bs%` in the loop made ifx re-map the parent every launch.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: flux_h(nx, ny)
      real(wp), intent(inout) :: h(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         h(i, j) = h(i, j) - dt*flux_h(i, j)
      end do
   end subroutine cab_apply_impl

   pure subroutine continuity_compute_fluxes(grid, metrics, this, ms)
      !! **Test-only** (no production caller): unsplit reference path, the
      !! oracle the split production path is checked against.  Multilayer
      !! counterpart of `continuity_compute_fluxes_barotropic` (same PPM
      !! reconstruction, upwind pick and divergence), per layer; k-slices are
      !! independent, so kernels run over (k, j, i).
      !!
      !! Needs the `h_face_*_x/y` workspaces sized with `nz_ml` = `ms%nz_ml`
      !! (passed as the optional `nz_ml` to `continuity_init`).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms

      integer :: nx, ny, nz
      logical :: do_pos
      real(wp) :: h_min_pos

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      do_pos = this%use_ppm_limit_pos
      h_min_pos = this%h_min

      call ccf_x_impl(nx, ny, nz, grid%nghost, grid%nx_phys, do_pos, h_min_pos, ms%h_layer, metrics%wet_T, &
                      ms%u_face_x_layer, metrics%dy_cu, this%h_face_left_x%data, this%h_face_right_x%data, &
                      ms%mass_flux_x_layer)

      ! ---- Porous barriers (Adcroft 2013) ----
      ! Narrow layer transport by the face's OPEN-AREA fraction.  Host-side gate:
      ! knob off means no kernel launch, so the path is byte-identical.  Runs
      ! AFTER wall zeroing and BEFORE the barotropic renormalisation, which must
      ! see the narrowed transports.
      if (metrics%use_porous) then
         call cont_narrow_x_impl(nx, ny, nz, metrics%por_face_area_u, ms%mass_flux_x_layer)
      end if

      ! ---- z-level closed faces: see the composition rule on
      ! `ocean_metrics_t%open_v`.  A SEPARATE pass, not composed into
      ! `por_face_area_u`: the two gates are independent and the porous
      ! fraction is refreshed per outer step while this mask is static.
      if (metrics%use_closed_faces) then
         call cont_narrow_x_impl(nx, ny, nz, metrics%open_u, ms%mass_flux_x_layer)
      end if

      call ccf_y_impl(nx, ny, nz, grid%nghost, grid%ny_phys, do_pos, h_min_pos, ms%h_layer, metrics%wet_T, &
                      ms%v_face_y_layer, metrics%dx_cv, this%h_face_left_y%data, this%h_face_right_y%data, &
                      ms%mass_flux_y_layer)

      ! ---- Porous barriers: see the zonal twin ----
      if (metrics%use_porous) then
         call cont_narrow_y_impl(nx, ny, nz, metrics%por_face_area_v, ms%mass_flux_y_layer)
      end if

      ! ---- z-level closed faces: see the zonal twin ----
      if (metrics%use_closed_faces) then
         call cont_narrow_y_impl(nx, ny, nz, metrics%open_v, ms%mass_flux_y_layer)
      end if

      call ccf_div_impl(nx, ny, nz, ms%mass_flux_x_layer, ms%mass_flux_y_layer, metrics%iareaT, &
                        ms%flux_h_layer)
   end subroutine continuity_compute_fluxes

   pure subroutine ccf_x_impl(nx, ny, nz, nghost, nx_phys, do_pos, h_min_pos, h_layer, wet_T, u_face_x_layer, dy_cu, &
                              h_face_left_x, h_face_right_x, mass_flux_x_layer)
      !! Flat explicit-shape impl of `continuity_compute_fluxes`: the zonal PPM edges,
      !! upwind flux and wall zeroing.  Indexing `this%`/`ms%`/`metrics%` in the loops
      !! made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz, nghost, nx_phys
      logical, intent(in) :: do_pos
      real(wp), intent(in) :: h_min_pos
      real(wp), intent(in) :: h_layer(nx, ny, nz), wet_T(nx, ny)
      real(wp), intent(in) :: u_face_x_layer(nx + 1, ny, nz), dy_cu(nx + 1, ny)
      real(wp), intent(inout) :: h_face_left_x(nx + 1, ny, nz), h_face_right_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: mass_flux_x_layer(nx + 1, ny, nz)
      integer :: i, j, k
      real(wp) :: dh_m1, dh_0, dh_p1, h_left, h_right, u, h_face
      real(wp) :: hm2, hm1, h0, hp1, hp2

      ! ============================================================
      ! X-DIRECTION reconstruction (5-point stencil per cell)
      ! ============================================================
      do concurrent(k=1:nz, j=1:ny, i=3:nx - 2) &
         local(dh_m1, dh_0, dh_p1, h_left, h_right, hm2, hm1, h0, hp1, hp2)
         ! Mirror-h at land neighbours (C2); bit-identical for all-wet.
         h0 = h_layer(i, j, k)
         hm1 = ppm_mirror_h(h_layer(i - 1, j, k), h0, wet_T(i - 1, j))
         hp1 = ppm_mirror_h(h_layer(i + 1, j, k), h0, wet_T(i + 1, j))
         hm2 = ppm_mirror_h(h_layer(i - 2, j, k), hm1, wet_T(i - 2, j))
         hp2 = ppm_mirror_h(h_layer(i + 2, j, k), hp1, wet_T(i + 2, j))
         call ppm_limited_slope(hm2, hm1, h0, dh_m1)
         call ppm_limited_slope(hm1, h0, hp1, dh_0)
         call ppm_limited_slope(h0, hp1, hp2, dh_p1)
         dh_0 = dh_0*wet_T(i - 1, j)*wet_T(i, j)*wet_T(i + 1, j)
         h_left = 0.5_wp*(hm1 + h0) - (dh_0 - dh_m1)/6.0_wp
         h_right = 0.5_wp*(h0 + hp1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(h0, h_left, h_right)
         if (do_pos) call ppm_limit_pos(h0, h_left, h_right, h_min_pos)
         h_face_right_x(i, j, k) = h_left
         h_face_left_x(i + 1, j, k) = h_right
      end do
      ! Boundary cells: 1st-order fallback
      do concurrent(k=1:nz, j=1:ny)
         h_face_left_x(1, j, k) = h_layer(1, j, k)
         h_face_right_x(1, j, k) = h_layer(1, j, k)
         h_face_left_x(2, j, k) = h_layer(1, j, k)
         h_face_right_x(2, j, k) = h_layer(2, j, k)
         ! Face 3: cell 2's right edge falls back to 1st order (its
         ! 5-point stencil needs cell 0); cell 3's left edge is set
         ! by the interior loop above.
         h_face_left_x(3, j, k) = h_layer(2, j, k)
         h_face_right_x(3, j, k) = h_layer(2, j, k)
         ! Face nx-1: mirror of face 3.  Cell nx-1's left edge falls
         ! back to 1st order; cell nx-2's right edge came from the
         ! interior loop.
         h_face_right_x(nx - 1, j, k) = h_layer(nx - 1, j, k)
         h_face_left_x(nx, j, k) = h_layer(nx - 1, j, k)
         h_face_right_x(nx, j, k) = h_layer(nx, j, k)
         h_face_left_x(nx + 1, j, k) = h_layer(nx, j, k)
         h_face_right_x(nx + 1, j, k) = h_layer(nx, j, k)
      end do

      ! X-direction face transport (upwind pick) — width-weighted dy_cu
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(u, h_face)
         u = u_face_x_layer(i, j, k)
         if (u >= 0.0_wp) then
            h_face = h_face_left_x(i, j, k)
         else
            h_face = h_face_right_x(i, j, k)
         end if
         mass_flux_x_layer(i, j, k) = u*h_face*dy_cu(i, j)
      end do
      do concurrent(k=1:nz, j=1:ny)
         mass_flux_x_layer(1, j, k) = 0.0_wp
         mass_flux_x_layer(nx + 1, j, k) = 0.0_wp
      end do
      ! Physical wall zeroing — see `continuity_zonal_flux` for the
      ! full rationale.  Must mirror the split form's wall closure or
      ! `test_split_zonal_only_matches_unsplit` breaks.
      do concurrent(k=1:nz, j=1:ny)
         mass_flux_x_layer(nghost + 1, j, k) = 0.0_wp
         mass_flux_x_layer(nghost + nx_phys + 1, j, k) = 0.0_wp
      end do
   end subroutine ccf_x_impl

   pure subroutine ccf_y_impl(nx, ny, nz, nghost, ny_phys, do_pos, h_min_pos, h_layer, wet_T, v_face_y_layer, dx_cv, &
                              h_face_left_y, h_face_right_y, mass_flux_y_layer)
      !! Flat explicit-shape impl of `continuity_compute_fluxes`: the meridional PPM edges,
      !! upwind flux and wall zeroing.  Indexing `this%`/`ms%`/`metrics%` in the loops
      !! made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz, nghost, ny_phys
      logical, intent(in) :: do_pos
      real(wp), intent(in) :: h_min_pos
      real(wp), intent(in) :: h_layer(nx, ny, nz), wet_T(nx, ny)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz), dx_cv(nx, ny + 1)
      real(wp), intent(inout) :: h_face_left_y(nx, ny + 1, nz), h_face_right_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: mass_flux_y_layer(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: dh_m1, dh_0, dh_p1, h_left, h_right, v, h_face
      real(wp) :: hm2, hm1, h0, hp1, hp2

      ! ============================================================
      ! Y-DIRECTION reconstruction
      ! ============================================================
      do concurrent(k=1:nz, j=3:ny - 2, i=1:nx) &
         local(dh_m1, dh_0, dh_p1, h_left, h_right, hm2, hm1, h0, hp1, hp2)
         h0 = h_layer(i, j, k)
         hm1 = ppm_mirror_h(h_layer(i, j - 1, k), h0, wet_T(i, j - 1))
         hp1 = ppm_mirror_h(h_layer(i, j + 1, k), h0, wet_T(i, j + 1))
         hm2 = ppm_mirror_h(h_layer(i, j - 2, k), hm1, wet_T(i, j - 2))
         hp2 = ppm_mirror_h(h_layer(i, j + 2, k), hp1, wet_T(i, j + 2))
         call ppm_limited_slope(hm2, hm1, h0, dh_m1)
         call ppm_limited_slope(hm1, h0, hp1, dh_0)
         call ppm_limited_slope(h0, hp1, hp2, dh_p1)
         dh_0 = dh_0*wet_T(i, j - 1)*wet_T(i, j)*wet_T(i, j + 1)
         h_left = 0.5_wp*(hm1 + h0) - (dh_0 - dh_m1)/6.0_wp
         h_right = 0.5_wp*(h0 + hp1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(h0, h_left, h_right)
         if (do_pos) call ppm_limit_pos(h0, h_left, h_right, h_min_pos)
         h_face_right_y(i, j, k) = h_left
         h_face_left_y(i, j + 1, k) = h_right
      end do
      do concurrent(k=1:nz, i=1:nx)
         h_face_left_y(i, 1, k) = h_layer(i, 1, k)
         h_face_right_y(i, 1, k) = h_layer(i, 1, k)
         h_face_left_y(i, 2, k) = h_layer(i, 1, k)
         h_face_right_y(i, 2, k) = h_layer(i, 2, k)
         h_face_left_y(i, 3, k) = h_layer(i, 2, k)
         h_face_right_y(i, 3, k) = h_layer(i, 2, k)
         h_face_right_y(i, ny - 1, k) = h_layer(i, ny - 1, k)
         h_face_left_y(i, ny, k) = h_layer(i, ny - 1, k)
         h_face_right_y(i, ny, k) = h_layer(i, ny, k)
         h_face_left_y(i, ny + 1, k) = h_layer(i, ny, k)
         h_face_right_y(i, ny + 1, k) = h_layer(i, ny, k)
      end do

      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(v, h_face)
         v = v_face_y_layer(i, j, k)
         if (v >= 0.0_wp) then
            h_face = h_face_left_y(i, j, k)
         else
            h_face = h_face_right_y(i, j, k)
         end if
         mass_flux_y_layer(i, j, k) = v*h_face*dx_cv(i, j)
      end do
      do concurrent(k=1:nz, i=1:nx)
         mass_flux_y_layer(i, 1, k) = 0.0_wp
         mass_flux_y_layer(i, ny + 1, k) = 0.0_wp
      end do
      ! Physical wall zeroing — mirrors split form's
      ! `continuity_meridional_flux`.
      do concurrent(k=1:nz, i=1:nx)
         mass_flux_y_layer(i, nghost + 1, k) = 0.0_wp
         mass_flux_y_layer(i, nghost + ny_phys + 1, k) = 0.0_wp
      end do
   end subroutine ccf_y_impl

   pure subroutine ccf_div_impl(nx, ny, nz, mass_flux_x_layer, mass_flux_y_layer, iareaT, flux_h_layer)
      !! Flat explicit-shape impl of `continuity_compute_fluxes`: the per-layer flux
      !! divergence.  Indexing `ms%`/`metrics%` made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: mass_flux_x_layer(nx + 1, ny, nz), mass_flux_y_layer(nx, ny + 1, nz)
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(inout) :: flux_h_layer(nx, ny, nz)
      integer :: i, j, k

      ! ============================================================
      ! Per-layer flux divergence (transport divergence · iareaT)
      ! ============================================================
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         flux_h_layer(i, j, k) = &
            ((mass_flux_x_layer(i + 1, j, k) - &
              mass_flux_x_layer(i, j, k)) + &
             (mass_flux_y_layer(i, j + 1, k) - &
              mass_flux_y_layer(i, j, k)))*iareaT(i, j)
      end do
   end subroutine ccf_div_impl

   pure subroutine continuity_apply_fluxes(ms, dt, h_min)
      !! **Test-only** (no production caller): unsplit apply, paired with
      !! `continuity_compute_fluxes` as the split path's reference oracle.
      !! Per-layer forward-Euler thickness update.
      !!
      !! Optional `h_min` (m): when > 0 and the active vcoord is
      !! VCOORD_LAGRANGIAN, applies max(h_new, h_min) on the h-update so
      !! grounding layers cannot go below the floor.  0.0 (default absent) ⇒
      !! original update verbatim (bit-identical).  The `mass_budget_continuity`
      !! accumulator records the RAW divergence tendency regardless — the floor
      !! injection shows up in the mass Error diagnostic (R2).
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      real(wp), intent(in), optional :: h_min
         !! Minimum-thickness floor (m). 0 or absent ⇒ off ⇒ bit-identical.
      integer :: nx, ny, nz
      real(wp) :: h_min_use

      h_min_use = 0.0_wp
      if (present(h_min)) h_min_use = h_min

      nx = size(ms%h_layer, 1)
      ny = size(ms%h_layer, 2)
      nz = size(ms%h_layer, 3)

      call caf_apply_impl(nx, ny, nz, dt, h_min_use, ms%flux_h_layer, ms%h_layer, ms%mass_budget_continuity)
   end subroutine continuity_apply_fluxes

   pure subroutine caf_apply_impl(nx, ny, nz, dt, h_min_use, flux_h_layer, h_layer, mass_budget_continuity)
      !! Flat explicit-shape impl of `continuity_apply_fluxes` (unsplit h-update):
      !! indexing `ms%` in the loops made ifx re-map the parent every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt, h_min_use
      real(wp), intent(in) :: flux_h_layer(nx, ny, nz)
      real(wp), intent(inout) :: h_layer(nx, ny, nz), mass_budget_continuity(nx, ny, nz)
      integer :: i, j, k

      if (h_min_use > 0.0_wp) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            h_layer(i, j, k) = max(h_layer(i, j, k) - dt*flux_h_layer(i, j, k), h_min_use)
            mass_budget_continuity(i, j, k) = &
               mass_budget_continuity(i, j, k) - dt*flux_h_layer(i, j, k)
         end do
      else
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            h_layer(i, j, k) = h_layer(i, j, k) - dt*flux_h_layer(i, j, k)
            mass_budget_continuity(i, j, k) = &
               mass_budget_continuity(i, j, k) - dt*flux_h_layer(i, j, k)
         end do
      end if
   end subroutine caf_apply_impl

   pure subroutine continuity_zonal_flux(grid, metrics, this, ms, dt, uhbt, bc, &
                                         visc_rem, u_cor)
      !! Zonal (x-only) PPM reconstruction + per-face mass flux on the multilayer
      !! C-grid: the X half of `continuity_compute_fluxes` for the
      !! directionally-split (Lie) step.  Writes `ms%mass_flux_x_layer` only.
      !! Walls at i=1 and i=nx+1 are zeroed (closed-wall BC).
      !!
      !! Optional `uhbt(i, j)` is the time-mean barotropic transport at the east
      !! face.  When present, layer fluxes are renormalised by a uniform velocity
      !! correction `du = (uhbt - Σ_k mass_flux) / Σ_k h_face` so the vertical
      !! sum matches `uhbt` (MOM6 pattern), keeping `h_layer` consistent with the
      !! barotropic η end-state.  Absent means unconstrained PPM transport.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
         !! Time increment (s).  Used only for the swept-volume CFL when
         !! `this%vol_cfl = .true.`; ignored (bit-identical) otherwise.
      real(wp), intent(in), optional :: uhbt(:, :)
         !! Time-mean east-face transport from barotropic substep (m³/s),
         !! shape `(nx+1, ny)`.  Width-weighted (carries `dy_cu`) so it
         !! constrains the same transport `mass_flux_x_layer` now holds.
      type(ocean_bc_state_t), intent(in), optional :: bc
         !! Per-edge OBC tags.  Default (absent) -> OBC_WALL on both
         !! ends.  Non-WALL tags skip the wall-zero step at that edge.
      ! assumed-shape-ok: pure passthrough to the renormaliser, which carries
      ! the same waiver; never indexed here.
      real(wp), intent(in), optional :: visc_rem(:, :, :)
         !! Per-layer viscous remnant γ_k, forwarded to
         !! `renormalise_zonal_flux_to_uhbt`.  Absent ⇒ γ ≡ 1, bit-identical.
      ! assumed-shape-ok: pure passthrough to the renormaliser.
      real(wp), intent(inout), optional :: u_cor(:, :, :)
         !! Forwarded MOM6 `u_cor` destination — a SEPARATE time-mean field,
         !! never the prognostic.  Absent ⇒ flux-only, bit-identical.

      integer :: nx, ny, nz
      integer :: bc_w_tag, bc_e_tag
      logical :: do_pos, do_volcfl, do_pd
      logical :: has_w_flux, has_e_flux, renorm_skip_walls
      real(wp) :: h_min_pos, two_h_lim

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      do_pos = this%use_ppm_limit_pos
      do_volcfl = this%vol_cfl
      h_min_pos = this%h_min
      ! P1 positive-definite reconstruction floor (MOM6's positive-definite
      ! PPM).  Scalars copied to locals so the DC loop never walks the
      ! continuity_t descriptor.  Off ⇒ untaken branch ⇒ bit-identical.
      do_pd = this%positive_definite
      two_h_lim = 2.0_wp*this%h_lim

      ! Wall-face tags for the physical-wall zeroing in `czf_flux_impl`.
      ! OBC dispatch: non-WALL edges keep the computed flux; the caller must
      ! supply matching `uhbt` there.
      bc_w_tag = OBC_WALL
      bc_e_tag = OBC_WALL
      ! Physical-edge flags: default .true. => single-rank bit-identical
      ! behaviour; .false. at an MPI seam skips the hard zero (O0, D0).
      has_w_flux = .true.
      has_e_flux = .true.
      if (present(bc)) then
         bc_w_tag = ocean_bc_outer_face_tag(bc%west%bc_type)
         bc_e_tag = ocean_bc_outer_face_tag(bc%east%bc_type)
         has_w_flux = bc%has_west
         has_e_flux = bc%has_east
      end if
      call czf_flux_impl(nx, ny, nz, grid%nghost, grid%nx_phys, dt, do_pos, do_volcfl, do_pd, &
                         h_min_pos, two_h_lim, bc_w_tag, bc_e_tag, has_w_flux, has_e_flux, &
                         ms%h_layer, metrics%wet_T, ms%u_face_x_layer, metrics%dy_cu, metrics%iareaT, &
                         this%h_face_left_x%data, this%h_face_right_x%data, ms%mass_flux_x_layer)

      ! ---- Porous barriers (Adcroft 2013) ----
      ! Narrow the layer transport by the face's OPEN-AREA fraction.  Host-side
      ! gate: knob off means no kernel launch, so the path is byte-identical.
      ! Runs AFTER wall zeroing and BEFORE the barotropic renormalisation, which
      ! must see the narrowed transports.  A flat impl in this module, not
      ! `porous_narrow_3d`, like every other kernel here.
      if (metrics%use_porous) then
         call cont_narrow_x_impl(nx, ny, nz, metrics%por_face_area_u, ms%mass_flux_x_layer)
      end if

      ! ---- z-level closed faces: see the composition rule on
      ! `ocean_metrics_t%open_v`.  Also before the renormalisation — the
      ! renormaliser must distribute `uhbt` over the OPEN layers ONLY, so
      ! it takes the SAME mask as a weight (`use_open`/`open` below).
      if (metrics%use_closed_faces) then
         call cont_narrow_x_impl(nx, ny, nz, metrics%open_u, ms%mass_flux_x_layer)
      end if

      ! ---- MOM6-style transport constraint ----
      ! Renormalise the per-layer mass flux so its vertical sum matches the
      ! barotropic-substep's time-mean transport.  Single Newton pass, assuming
      ! the upwind donor does not flip under the correction (true for small
      ! `du`): `du = (uhbt - Σ_k u_k·h_face_k) / Σ_k h_face_k`, applied per
      ! layer.  The sign of u_face picks the donor (left vs right h_face).
      !
      ! Wall faces keep mass_flux at zero and are skipped via uhbt(I,j)=0 there.
      if (present(uhbt)) then
         ! Non-WALL zonal edges (periodic or open) carry genuine transport at the
         ! wall face, so they are renormalised like interior faces.  A closed WALL
         ! (uhbt = 0, mass_flux = 0) is skipped by `skip_walls` (default .true.);
         ! all-WALL keeps the no-OBC path unchanged.  One call site per `por`
         ! actual: `skip_w` and the `has_*` flags are always passed, since the
         ! callee ignores `has_*` when `skip_walls` is false.
         ! Knob-off runs pass `h_face_left_x` as the inert stand-in, never the
         ! `(1,1,1)` placeholder.
         renorm_skip_walls = (bc_w_tag == OBC_WALL .and. bc_e_tag == OBC_WALL)
         ! FOUR branches, one per (porous, closed-faces) combination: each
         ! 3-D weight has to reach the callee as a full-size, device-present
         ! explicit-shape actual, and the knob-off ones hand over a read-only
         ! PPM edge buffer as the inert stand-in (see the `por` / `open_f`
         ! docstrings).  The DEFAULT path is the last branch and is textually
         ! the call this routine has always made, so it stays bit-identical.
         if (metrics%use_porous) then
            if (metrics%use_closed_faces) then
               call renormalise_zonal_flux_to_uhbt(grid, metrics, this, ms, uhbt, dt, &
                                                   skip_walls=renorm_skip_walls, &
                                                   has_west=has_w_flux, has_east=has_e_flux, &
                                                   visc_rem=visc_rem, u_cor=u_cor, &
                                                   use_por=.true., por=metrics%por_face_area_u, &
                                                   use_open=.true., open_f=metrics%open_u)
            else
               call renormalise_zonal_flux_to_uhbt(grid, metrics, this, ms, uhbt, dt, &
                                                   skip_walls=renorm_skip_walls, &
                                                   has_west=has_w_flux, has_east=has_e_flux, &
                                                   visc_rem=visc_rem, u_cor=u_cor, &
                                                   use_por=.true., por=metrics%por_face_area_u, &
                                                   use_open=.false., open_f=this%h_face_right_x%data)
            end if
         else if (metrics%use_closed_faces) then
            call renormalise_zonal_flux_to_uhbt(grid, metrics, this, ms, uhbt, dt, &
                                                skip_walls=renorm_skip_walls, &
                                                has_west=has_w_flux, has_east=has_e_flux, &
                                                visc_rem=visc_rem, u_cor=u_cor, &
                                                use_por=.false., por=this%h_face_left_x%data, &
                                                use_open=.true., open_f=metrics%open_u)
         else
            call renormalise_zonal_flux_to_uhbt(grid, metrics, this, ms, uhbt, dt, &
                                                skip_walls=renorm_skip_walls, &
                                                has_west=has_w_flux, has_east=has_e_flux, &
                                                visc_rem=visc_rem, u_cor=u_cor, &
                                                use_por=.false., por=this%h_face_left_x%data, &
                                                use_open=.false., open_f=this%h_face_right_x%data)
         end if
      end if
   end subroutine continuity_zonal_flux

   pure subroutine czf_flux_impl(nx, ny, nz, nghost, nx_phys, dt, do_pos, do_volcfl, do_pd, &
                                 h_min_pos, two_h_lim, bc_w_tag, bc_e_tag, has_w_flux, has_e_flux, &
                                 h_layer, wet_T, u_face_x_layer, dy_cu, iareaT, &
                                 h_face_left_x, h_face_right_x, mass_flux_x_layer)
      !! Flat explicit-shape impl of `continuity_zonal_flux`: PPM edges, upwind
      !! east-face flux, array-edge and physical-wall zeroing.  Indexing `this%`/
      !! `ms%`/`metrics%` in the loops made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz, nghost, nx_phys
      real(wp), intent(in) :: dt, h_min_pos, two_h_lim
      logical, intent(in) :: do_pos, do_volcfl, do_pd, has_w_flux, has_e_flux
      integer, intent(in) :: bc_w_tag, bc_e_tag
      real(wp), intent(in) :: h_layer(nx, ny, nz), wet_T(nx, ny), iareaT(nx, ny)
      real(wp), intent(in) :: u_face_x_layer(nx + 1, ny, nz), dy_cu(nx + 1, ny)
      real(wp), intent(inout) :: h_face_left_x(nx + 1, ny, nz), h_face_right_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: mass_flux_x_layer(nx + 1, ny, nz)
      integer :: i, j, k
      real(wp) :: dh_m1, dh_0, dh_p1, h_left, h_right, u, h_face
      real(wp) :: hm2, hm1, h0, hp1, hp2
      real(wp) :: cfl_d, curv3_d, dh_d

      do concurrent(k=1:nz, j=1:ny, i=3:nx - 2) &
         local(dh_m1, dh_0, dh_p1, h_left, h_right, hm2, hm1, h0, hp1, hp2)
         h0 = h_layer(i, j, k)
         hm1 = ppm_mirror_h(h_layer(i - 1, j, k), h0, wet_T(i - 1, j))
         hp1 = ppm_mirror_h(h_layer(i + 1, j, k), h0, wet_T(i + 1, j))
         hm2 = ppm_mirror_h(h_layer(i - 2, j, k), hm1, wet_T(i - 2, j))
         hp2 = ppm_mirror_h(h_layer(i + 2, j, k), hp1, wet_T(i + 2, j))
         call ppm_limited_slope(hm2, hm1, h0, dh_m1)
         call ppm_limited_slope(hm1, h0, hp1, dh_0)
         call ppm_limited_slope(h0, hp1, hp2, dh_p1)
         dh_0 = dh_0*wet_T(i - 1, j)*wet_T(i, j)*wet_T(i + 1, j)
         h_left = 0.5_wp*(hm1 + h0) - (dh_0 - dh_m1)/6.0_wp
         h_right = 0.5_wp*(h0 + hp1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(h0, h_left, h_right)
         if (do_pos) call ppm_limit_pos(h0, h_left, h_right, h_min_pos)
         if (do_pd) then
            h_left = max(h_left, two_h_lim)
            h_right = max(h_right, two_h_lim)
         end if
         h_face_right_x(i, j, k) = h_left
         h_face_left_x(i + 1, j, k) = h_right
      end do
      do concurrent(k=1:nz, j=1:ny)
         h_face_left_x(1, j, k) = h_layer(1, j, k)
         h_face_right_x(1, j, k) = h_layer(1, j, k)
         h_face_left_x(2, j, k) = h_layer(1, j, k)
         h_face_right_x(2, j, k) = h_layer(2, j, k)
         ! Face 3: cell 2's right edge falls back to 1st order (its
         ! 5-point stencil needs cell 0); cell 3's left edge is set
         ! by the interior loop above.
         h_face_left_x(3, j, k) = h_layer(2, j, k)
         h_face_right_x(3, j, k) = h_layer(2, j, k)
         ! Face nx-1: mirror of face 3.  Cell nx-1's left edge falls
         ! back to 1st order; cell nx-2's right edge came from the
         ! interior loop.
         h_face_right_x(nx - 1, j, k) = h_layer(nx - 1, j, k)
         h_face_left_x(nx, j, k) = h_layer(nx - 1, j, k)
         h_face_right_x(nx, j, k) = h_layer(nx, j, k)
         h_face_left_x(nx + 1, j, k) = h_layer(nx, j, k)
         h_face_right_x(nx + 1, j, k) = h_layer(nx, j, k)
      end do

      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(u, h_face, cfl_d, curv3_d, dh_d)
         u = u_face_x_layer(i, j, k)
         if (u >= 0.0_wp) then
            ! Donor = cell i-1; downwind (east) edge = h_face_left_x(i).
            h_face = h_face_left_x(i, j, k)
            if (do_volcfl) then
               ! Swept-oriented donor edge diff dh = h_L - h_R (west-east).
               dh_d = h_face_right_x(i - 1, j, k) - h_face
               curv3_d = h_face_right_x(i - 1, j, k) + h_face &
                         - 2.0_wp*h_layer(i - 1, j, k)
               cfl_d = u*dt*dy_cu(i, j)*iareaT(i - 1, j)
               h_face = volcfl_face(h_face, dh_d, curv3_d, cfl_d)
            end if
         else
            ! Donor = cell i; downwind (west) edge = h_face_right_x(i).
            h_face = h_face_right_x(i, j, k)
            if (do_volcfl) then
               ! Swept-oriented donor edge diff dh = h_R - h_L (east-west).
               dh_d = h_face_left_x(i + 1, j, k) - h_face
               curv3_d = h_face + h_face_left_x(i + 1, j, k) &
                         - 2.0_wp*h_layer(i, j, k)
               cfl_d = (-u)*dt*dy_cu(i, j)*iareaT(i, j)
               h_face = volcfl_face(h_face, dh_d, curv3_d, cfl_d)
            end if
         end if
         mass_flux_x_layer(i, j, k) = u*h_face*dy_cu(i, j)
      end do
      do concurrent(k=1:nz, j=1:ny)
         mass_flux_x_layer(1, j, k) = 0.0_wp
         mass_flux_x_layer(nx + 1, j, k) = 0.0_wp
      end do
      ! Zero the PHYSICAL wall faces (not just the array edges): the slow-path
      ! apply kernels do not hold u_face_x = 0 at the interior boundary, so a
      ! small `u^{stage}_wall` would let the PPM scheme leak tracer mass into
      ! ghost cells.  Mirrors MOM6's `mask2dCu`.  Under MPI the gate reads
      ! bc%has_west / has_east, so a subdomain seam is never hard-zeroed.
      do concurrent(k=1:nz, j=1:ny)
         if (bc_w_tag == OBC_WALL .and. has_w_flux) mass_flux_x_layer(nghost + 1, j, k) = 0.0_wp
         if (bc_e_tag == OBC_WALL .and. has_e_flux) mass_flux_x_layer(nghost + nx_phys + 1, j, k) = 0.0_wp
      end do
   end subroutine czf_flux_impl

   pure subroutine cont_narrow_x_impl(nx, ny, nz, fac, mass_flux_x_layer)
      !! East-face porous / closed-face narrowing for `continuity_zonal_flux` and
      !! `continuity_compute_fluxes`: `fac` is `por_face_area_u` or `open_u`, passed
      !! only when its knob is on (off, it is the `(1,1,1)` placeholder).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: fac(nx + 1, ny, nz)
      real(wp), intent(inout) :: mass_flux_x_layer(nx + 1, ny, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1)
         mass_flux_x_layer(i, j, k) = mass_flux_x_layer(i, j, k)* &
                                      fac(i, j, k)
      end do
   end subroutine cont_narrow_x_impl

   pure subroutine renormalise_zonal_flux_to_uhbt(grid, metrics, this, ms, uhbt, dt, skip_walls, &
                                                  has_west, has_east, visc_rem, u_cor, &
                                                  use_por, por, use_open, open_f)
      !! Apply a uniform per-face velocity correction so
      !! `Σ_k mass_flux_x_layer(i, j, k) = uhbt(i, j)` at every face.
      !! Helper for `continuity_zonal_flux`.
      !! `skip_walls` (default true) bypasses the physical-wall faces
      !! where mass_flux was zeroed; pass `.false.` for periodic axes
      !! so the wall faces (which carry real transport) are renormalised.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(in) :: this
         !! Read-only here (only the PPM edge buffers are consulted).
         !! `intent(in)` is load-bearing, not tidiness: the knob-off call
         !! sites pass one of THESE buffers as the inert `por` stand-in,
         !! and `intent(in)` turns "the callee never defines it" from a
         !! comment into a compiler-enforced invariant, so the argument
         !! association can never become aliasing.
      type(multilayer_state_t), intent(inout) :: ms
      ! assumed-shape-ok: uhbt is a face-sized array (nx+1, ny); explicit-shape
      ! would require a separate nu=nx+1 argument that the caller doesn't pass.
      real(wp), intent(in) :: uhbt(:, :)
      real(wp), intent(in) :: dt
         !! Outer-step dt (s), for the CFL bracket on `du`.
      logical, intent(in), optional :: skip_walls
         !! When .true. (default), cycle the physical-wall faces.
         !! When .false. (periodic axis), include them in the renorm.
      logical, intent(in), optional :: has_west, has_east
         !! Physical-edge flags (default .true., bit-identical single-rank).
         !! `.false.` at an MPI seam: the local wall-position face is a REAL
         !! interior face carrying transport, so it MUST be renormalised (seam
         !! fix; an un-renormalised face leaves per-layer fluxes inconsistent
         !! with `uhbt`).
      ! assumed-shape-ok: mirrors the `uhbt` waiver above — `visc_rem` is a
      ! (nx+1, ny, nz) face array, and the routine is cadence-bounded (once per stage).
      real(wp), intent(in), optional :: visc_rem(:, :, :)
         !! Per-layer viscous remnant γ_k weighting the barotropic increment
         !! (MOM6 `u_cor = u + du·visc_rem`; Jacobian
         !! `duhdu = dy·h_marg·visc_rem`).  ABSENT ⇒ γ ≡ 1 ⇒ the historical
         !! uniform-`du` form, bit-identical.
      ! assumed-shape-ok: face array, same waiver as `uhbt`.
      real(wp), intent(inout), optional :: u_cor(:, :, :)
         !! MOM6's `u_cor` return: the
         !! transport-consistent velocity `u0 + du*gamma_k`, i.e. the velocity
         !! that yields `uhbt` as the depth-integrated transport.
         !! **This is a SEPARATE time-mean field — it must NEVER be the
         !! prognostic velocity.** MOM6 writes it to `u_av`
         !! and evaluates the slow
         !! tendencies on it; writing it back into the prognostic kills the
         !! run by step 5.  See docs/MOM6_SPLIT_RK2_SPEC.md §5 trap 1.
         !! Absent => flux-only, bit-identical.

      logical, intent(in) :: use_por
         !! Porous barriers active.  `.false.` => `por` is never indexed and
         !! the arithmetic below stays byte-identical to the un-narrowed form.
      real(wp), intent(in) :: por(grid%nx_total + 1, grid%ny_total, ms%nz_ml)
         !! Layer-averaged open-area fraction at this stagger (nondim), read ONLY
         !! when `use_por`.
         !!
         !! `use_por = .false.` callers must still pass a genuinely device-present
         !! face-sized array, NOT the knob-off `(1,1,1)` placeholder: nvfortran
         !! builds the `do concurrent` data clause from the loop bounds, so the
         !! placeholder aborts under `mem:separate`.  Call sites pass one of this
         !! routine's read-only PPM edge buffers as the inert stand-in.

      logical, intent(in) :: use_open
         !! z-level closed faces active (`[vcoord] zfixed_closed_faces`).
         !! `.false.` => `open_f` is never indexed and the arithmetic below
         !! stays byte-identical to the un-masked form.
      real(wp), intent(in) :: open_f(grid%nx_total + 1, grid%ny_total, ms%nz_ml)
         !! Per-layer 0/1 face-open mask at this stagger, read ONLY when `use_open`.
         !! It enters the same weight `wk = dy_cu * por * open` as the porous
         !! fraction, so the barotropic transport is distributed over the OPEN
         !! layers only: a closed layer gets `wk = 0` and no `du`, and
         !! `sum_k mass_flux = uhbt` stays the exact Newton fixed point.
         !!
         !! `use_open = .false.` callers pass a device-present array, not the
         !! `(1,1,1)` placeholder; the call sites hand over `h_face_right_x`.

      integer :: nx, ny, nz
      integer :: maxit
      logical :: consistent
      logical :: skip_w, has_w, has_e, use_vr, upd_u

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      skip_w = .true.
      if (present(skip_walls)) skip_w = skip_walls
      has_w = .true.
      if (present(has_west)) has_w = has_west
      has_e = .true.
      if (present(has_east)) has_e = has_east
      upd_u = present(u_cor)
      ! gamma-weighting and the u_cor write-back are ONE behaviour: together they
      ! make this renormalisation the barotropic correction (MOM6 does both in a
      ! single `continuity(..., uhbt, visc_rem, u_cor)` call).  In the historical
      ! mode `apply_bt_correction` owns the gamma-weighted Delta-u and this routine
      ! must stay the unweighted flux-only renormaliser — so both are off.
      use_vr = present(visc_rem) .and. upd_u
      consistent = this%renorm_consistent_flux
      maxit = RENORM_MAXIT
      if (consistent) maxit = RENORM_MAXIT_CONSISTENT

      ! Branch on presence instead of forwarding an absent assumed-shape array into the
      ! impl's explicit-shape optional dummy (see `pd_limit_zonal_impl`'s call site).
      if (use_vr) then
         call rzf_newton_impl(nx, ny, nz, grid%nghost, grid%nx_phys, dt, skip_w, has_w, has_e, use_vr, upd_u, &
                              consistent, maxit, this%renorm_legacy_single_step, use_por, use_open, uhbt, &
                              metrics%dy_cu, metrics%idxCu, ms%u_face_x_layer, this%h_face_left_x%data, &
                              this%h_face_right_x%data, por, open_f, ms%mass_flux_x_layer, &
                              visc_rem=visc_rem, u_cor=u_cor)
      else if (upd_u) then
         call rzf_newton_impl(nx, ny, nz, grid%nghost, grid%nx_phys, dt, skip_w, has_w, has_e, use_vr, upd_u, &
                              consistent, maxit, this%renorm_legacy_single_step, use_por, use_open, uhbt, &
                              metrics%dy_cu, metrics%idxCu, ms%u_face_x_layer, this%h_face_left_x%data, &
                              this%h_face_right_x%data, por, open_f, ms%mass_flux_x_layer, &
                              u_cor=u_cor)
      else
         call rzf_newton_impl(nx, ny, nz, grid%nghost, grid%nx_phys, dt, skip_w, has_w, has_e, use_vr, upd_u, &
                              consistent, maxit, this%renorm_legacy_single_step, use_por, use_open, uhbt, &
                              metrics%dy_cu, metrics%idxCu, ms%u_face_x_layer, this%h_face_left_x%data, &
                              this%h_face_right_x%data, por, open_f, ms%mass_flux_x_layer)
      end if
   end subroutine renormalise_zonal_flux_to_uhbt

   pure subroutine rzf_newton_impl(nx, ny, nz, nghost, nx_phys, dt, skip_w, has_w, has_e, use_vr, upd_u, &
                                   consistent, maxit, renorm_legacy_single_step, use_por, use_open, uhbt, &
                                   dy_cu, idxCu, u_face_x_layer, h_face_left_x, h_face_right_x, por, open_f, &
                                   mass_flux_x_layer, visc_rem, u_cor)
      !! Flat explicit-shape impl of `renormalise_zonal_flux_to_uhbt`: the per-face
      !! Newton (or legacy single-step) zonal renormalisation.  Indexing `this%`/
      !! `ms%`/`metrics%` in the loop made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz, nghost, nx_phys, maxit
      real(wp), intent(in) :: dt
      logical, intent(in) :: skip_w, has_w, has_e, use_vr, upd_u, consistent
      logical, intent(in) :: renorm_legacy_single_step, use_por, use_open
      real(wp), intent(in) :: uhbt(nx + 1, ny), dy_cu(nx + 1, ny), idxCu(nx + 1, ny)
      real(wp), intent(in) :: u_face_x_layer(nx + 1, ny, nz)
      real(wp), intent(in) :: h_face_left_x(nx + 1, ny, nz), h_face_right_x(nx + 1, ny, nz)
      real(wp), intent(in) :: por(nx + 1, ny, nz), open_f(nx + 1, ny, nz)
      real(wp), intent(inout) :: mass_flux_x_layer(nx + 1, ny, nz)
      real(wp), intent(in), optional :: visc_rem(nx + 1, ny, nz)
         !! Indexed only when `use_vr` (the shim passes it then).
      real(wp), intent(inout), optional :: u_cor(nx + 1, ny, nz)
         !! Indexed only when `upd_u` (the shim passes it then).
      integer :: i, j, k, iter
      real(wp) :: h_face, sum_flux, sum_h, du, target, w, wk
      real(wp) :: flux0_k, u0_k
      real(wp) :: u_lim, du_hi, du_lo, vr_k, du_k
      real(wp) :: b_lo, b_hi, du_new

      ! Skip the array-edge faces (i=1, i=nx+1) and, unless skip_walls
      ! is false (periodic) or the edge is an MPI seam (has_* false),
      ! the two physical walls.
      do concurrent(j=1:ny, i=2:nx) &
         local(k, iter, h_face, sum_flux, sum_h, du, target, w, wk, flux0_k, u0_k, &
               u_lim, du_hi, du_lo, vr_k, du_k, b_lo, b_hi, du_new)
         ! Bypass physical walls when requested (mass_flux already 0 there
         ! for wall BCs; for periodic, real transport is present).
         if (skip_w .and. &
             ((i == nghost + 1 .and. has_w) .or. &
              (i == nghost + nx_phys + 1 .and. has_e))) cycle
         w = dy_cu(i, j)
         target = uhbt(i, j)
         ! Legacy single-step form (wet/dry composition — see the
         ! `renorm_legacy_single_step` docstring): one linear correction
         ! with donors picked at the uncorrected velocity, bit-identical
         ! to the pre-Newton renormalisation.
         if (renorm_legacy_single_step) then
            sum_flux = 0.0_wp
            sum_h = 0.0_wp
            do k = 1, nz
               u0_k = u_face_x_layer(i, j, k)
               flux0_k = mass_flux_x_layer(i, j, k)
               wk = w
               if (use_por) wk = w*por(i, j, k)
               if (use_open) wk = wk*open_f(i, j, k)
               if (u0_k >= 0.0_wp) then
                  h_face = h_face_left_x(i, j, k)
               else
                  h_face = h_face_right_x(i, j, k)
               end if
               sum_flux = sum_flux + flux0_k
               sum_h = sum_h + h_face*wk
            end do
            if (sum_h > 0.0_wp) then
               du = (target - sum_flux)/sum_h
               do k = 1, nz
                  u0_k = u_face_x_layer(i, j, k)
                  flux0_k = mass_flux_x_layer(i, j, k)
                  wk = w
                  if (use_por) wk = w*por(i, j, k)
                  if (use_open) wk = wk*open_f(i, j, k)
                  if (u0_k >= 0.0_wp) then
                     h_face = h_face_left_x(i, j, k)
                  else
                     h_face = h_face_right_x(i, j, k)
                  end if
                  mass_flux_x_layer(i, j, k) = flux0_k + du*h_face*wk
               end do
            end if
            cycle
         end if
         ! CFL bracket: the corrected velocity of EVERY layer must stay within
         ! RENORM_CFL.  A residual `uhbt` mismatch is preferable to giving a
         ! near-massless layer a super-CFL velocity.
         !
         ! `max(..., H_DIV_EPS)` is a 1/0 guard only.  `idxCu` is zero on land
         ! faces (`metrics_apply_land_mask`) and this loop visits them, so an
         ! unguarded `0.25/0` traps under `-ffpe-trap=zero` or gives `u_lim = +Inf`.
         ! On a wet face `dt*idxCu` is far above `H_DIV_EPS`, so the result is
         ! bit-identical.  `max` not `+`: an additive guard perturbs the last bit
         ! when `dt/dxCu` nears `1e-16/1e-20`.
         u_lim = RENORM_CFL/max(dt*idxCu(i, j), H_DIV_EPS)
         du_hi = huge(1.0_wp)
         du_lo = -huge(1.0_wp)
         do k = 1, nz
            u0_k = u_face_x_layer(i, j, k)
            if (use_vr) then
               ! Layer increment is `du·γ_k`, so the CFL bound on `du` is
               ! divided by γ_k.  A layer the implicit friction has fully
               ! damped (γ→0) receives no increment and imposes no bound.
               vr_k = visc_rem(i, j, k)
               if (vr_k > RENORM_VR_MIN) then
                  du_hi = min(du_hi, (u_lim - u0_k)/vr_k)
                  du_lo = max(du_lo, (-u_lim - u0_k)/vr_k)
               end if
            else
               du_hi = min(du_hi, u_lim - u0_k)
               du_lo = max(du_lo, -u_lim - u0_k)
            end if
         end do
         du_hi = max(du_hi, 0.0_wp)
         du_lo = min(du_lo, 0.0_wp)
         ! Newton on `du` with the DONOR RE-PICKED each iteration.  With
         ! `visc_rem` present the per-layer increment is `du·γ_k` and the
         ! Jacobian carries the same weight — MOM6 `duhdu = dy·h_marg·visc_rem`.
         ! `du_k` is assigned (not multiplied
         ! by 1) on the γ-absent path so the expression tree — and therefore
         ! FP contraction — is unchanged: bit-identical by construction.
         du = 0.0_wp
         sum_h = 0.0_wp
         b_lo = -huge(1.0_wp)
         b_hi = huge(1.0_wp)
         do iter = 1, maxit
            sum_flux = 0.0_wp
            sum_h = 0.0_wp
            do k = 1, nz
               u0_k = u_face_x_layer(i, j, k)
               flux0_k = mass_flux_x_layer(i, j, k)
               wk = w
               if (use_por) wk = w*por(i, j, k)
               if (use_open) wk = wk*open_f(i, j, k)
               du_k = du
               if (use_vr) du_k = du*visc_rem(i, j, k)
               if (u0_k + du_k >= 0.0_wp) then
                  h_face = h_face_left_x(i, j, k)
               else
                  h_face = h_face_right_x(i, j, k)
               end if
               ! `consistent`: a layer whose donor FLIPPED under the
               ! correction carries the flux of its corrected velocity
               ! through its NEW donor, `(u0+du_k)·h_face·wk` — continuous
               ! (→ 0 from both sides) where the historical
               ! `flux0 + du_k·h_face` jumps by `u0·(h_new − h_old)·wk`.
               ! Unflipped layers keep the historical expression.
               if (consistent .and. ((u0_k + du_k >= 0.0_wp) .neqv. (u0_k >= 0.0_wp))) then
                  sum_flux = sum_flux + (u0_k + du_k)*h_face*wk
               else
                  sum_flux = sum_flux + (flux0_k + du_k*h_face*wk)
               end if
               if (use_vr) then
                  sum_h = sum_h + visc_rem(i, j, k)*h_face*wk
               else
                  sum_h = sum_h + h_face*wk
               end if
            end do
            if (sum_h <= 0.0_wp) exit
            if (abs(target - sum_flux) <= RENORM_TOL*max(1.0_wp, abs(target))) exit
            if (consistent) then
               ! Monotone, continuous F(du): keep a bracket around the root
               ! and bisect whenever the Newton step leaves it (MOM6
               ! `zonal_flux_adjust`: Newton + bisection).
               if (sum_flux < target) then
                  b_lo = max(b_lo, du)
               else
                  b_hi = min(b_hi, du)
               end if
               du_new = du + (target - sum_flux)/sum_h
               if (du_new <= b_lo .or. du_new >= b_hi) then
                  if (b_lo > -huge(1.0_wp) .and. b_hi < huge(1.0_wp)) du_new = 0.5_wp*(b_lo + b_hi)
               end if
               du = min(max(du_new, du_lo), du_hi)
            else
               du = min(max(du + (target - sum_flux)/sum_h, du_lo), du_hi)
            end if
         end do
         if (sum_h > 0.0_wp) then
            do k = 1, nz
               u0_k = u_face_x_layer(i, j, k)
               flux0_k = mass_flux_x_layer(i, j, k)
               wk = w
               if (use_por) wk = w*por(i, j, k)
               if (use_open) wk = wk*open_f(i, j, k)
               du_k = du
               if (use_vr) du_k = du*visc_rem(i, j, k)
               if (u0_k + du_k >= 0.0_wp) then
                  h_face = h_face_left_x(i, j, k)
               else
                  h_face = h_face_right_x(i, j, k)
               end if
               if (consistent .and. ((u0_k + du_k >= 0.0_wp) .neqv. (u0_k >= 0.0_wp))) then
                  mass_flux_x_layer(i, j, k) = (u0_k + du_k)*h_face*wk
               else
                  mass_flux_x_layer(i, j, k) = flux0_k + du_k*h_face*wk
               end if
               ! MOM6 `u_cor(I,j,k) = u(I,j,k) + du(I)*visc_rem(I,k)`.
               ! Writing this makes the renormalisation the SOLE barotropic
               ! correction; without it the velocity and the flux carry
               ! differently-weighted corrections that can disagree.
               if (upd_u) u_cor(i, j, k) = u0_k + du_k
            end do
         end if
      end do
   end subroutine rzf_newton_impl

   pure subroutine continuity_meridional_flux(grid, metrics, this, ms, dt, vhbt, bc, &
                                              visc_rem, v_cor)
      !! Meridional (y-only) PPM reconstruction + per-face mass
      !! flux.  Mirror of `continuity_zonal_flux`, with the same
      !! optional `vhbt` transport-constraint renormalisation.
      !! Writes `ms%mass_flux_y_layer`.  Walls at j=1 and j=ny+1
      !! zeroed.  In the Lie split this runs *after* the zonal
      !! apply, so it reconstructs against the already-updated
      !! `ms%h_layer`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
         !! Time increment (s).  Used only for the swept-volume CFL when
         !! `this%vol_cfl = .true.`; ignored (bit-identical) otherwise.
      real(wp), intent(in), optional :: vhbt(:, :)
         !! Time-mean north-face transport from barotropic substep (m³/s),
         !! shape `(nx, ny+1)`.  Width-weighted (carries `dx_cv`).
      type(ocean_bc_state_t), intent(in), optional :: bc
      ! assumed-shape-ok: pure passthrough to the renormaliser.
      real(wp), intent(in), optional :: visc_rem(:, :, :)
         !! Per-layer viscous remnant gamma_k. Absent => 1, bit-identical.
      ! assumed-shape-ok: pure passthrough to the renormaliser.
      real(wp), intent(inout), optional :: v_cor(:, :, :)
         !! Forwarded MOM6 `v_cor` destination — separate time-mean field.

      integer :: nx, ny, nz
      integer :: bc_s_tag, bc_n_tag
      logical :: do_pos, do_volcfl, do_pd
      logical :: has_s_flux, has_n_flux, renorm_skip_walls
      real(wp) :: h_min_pos, two_h_lim

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      do_pos = this%use_ppm_limit_pos
      do_volcfl = this%vol_cfl
      h_min_pos = this%h_min
      ! P1 positive-definite reconstruction floor (MOM6's positive-definite
      ! PPM).  Scalars copied to locals so the DC loop never walks the
      ! continuity_t descriptor.  Off ⇒ untaken branch ⇒ bit-identical.
      do_pd = this%positive_definite
      two_h_lim = 2.0_wp*this%h_lim

      ! Wall-face tags for the physical-wall zeroing in `cmf_flux_impl`.
      ! OBC dispatch matches the zonal helper — see header.
      bc_s_tag = OBC_WALL
      bc_n_tag = OBC_WALL
      ! Physical-edge flags: default .true. => single-rank bit-identical
      ! behaviour; .false. at an MPI seam skips the hard zero (O0, D0).
      has_s_flux = .true.
      has_n_flux = .true.
      if (present(bc)) then
         bc_s_tag = ocean_bc_outer_face_tag(bc%south%bc_type)
         bc_n_tag = ocean_bc_outer_face_tag(bc%north%bc_type)
         has_s_flux = bc%has_south
         has_n_flux = bc%has_north
      end if
      call cmf_flux_impl(nx, ny, nz, grid%nghost, grid%ny_phys, dt, do_pos, do_volcfl, do_pd, &
                         h_min_pos, two_h_lim, bc_s_tag, bc_n_tag, has_s_flux, has_n_flux, &
                         ms%h_layer, metrics%wet_T, ms%v_face_y_layer, metrics%dx_cv, metrics%iareaT, &
                         this%h_face_left_y%data, this%h_face_right_y%data, ms%mass_flux_y_layer)

      ! ---- Porous barriers: see the zonal twin ----
      if (metrics%use_porous) then
         call cont_narrow_y_impl(nx, ny, nz, metrics%por_face_area_v, ms%mass_flux_y_layer)
      end if

      ! ---- z-level closed faces: see the zonal twin ----
      if (metrics%use_closed_faces) then
         call cont_narrow_y_impl(nx, ny, nz, metrics%open_v, ms%mass_flux_y_layer)
      end if

      ! MOM6-style transport constraint — see continuity_zonal_flux
      ! for the rationale.
      if (present(vhbt)) then
         ! Any non-WALL meridional edge (periodic OR open-class) carries
         ! genuine transport at the physical-wall face and must be
         ! renormalised — see continuity_zonal_flux for the full rationale.
         ! Genuine closed WALL is skipped (default); all-WALL stays
         ! bit-identical to pre-OBC behaviour.
         ! One call site per `por` actual — see the zonal twin for why
         ! folding the two BC branches together is exact and why it
         ! matters for the default-path cost.
         renorm_skip_walls = (bc_s_tag == OBC_WALL .and. bc_n_tag == OBC_WALL)
         ! Four branches — see the zonal twin for why.
         if (metrics%use_porous) then
            if (metrics%use_closed_faces) then
               call renormalise_meridional_flux_to_vhbt(grid, metrics, this, ms, vhbt, dt, &
                                                        skip_walls=renorm_skip_walls, &
                                                        has_south=has_s_flux, has_north=has_n_flux, &
                                                        visc_rem=visc_rem, v_cor=v_cor, &
                                                        use_por=.true., por=metrics%por_face_area_v, &
                                                        use_open=.true., open_f=metrics%open_v)
            else
               call renormalise_meridional_flux_to_vhbt(grid, metrics, this, ms, vhbt, dt, &
                                                        skip_walls=renorm_skip_walls, &
                                                        has_south=has_s_flux, has_north=has_n_flux, &
                                                        visc_rem=visc_rem, v_cor=v_cor, &
                                                        use_por=.true., por=metrics%por_face_area_v, &
                                                        use_open=.false., open_f=this%h_face_right_y%data)
            end if
         else if (metrics%use_closed_faces) then
            call renormalise_meridional_flux_to_vhbt(grid, metrics, this, ms, vhbt, dt, &
                                                     skip_walls=renorm_skip_walls, &
                                                     has_south=has_s_flux, has_north=has_n_flux, &
                                                     visc_rem=visc_rem, v_cor=v_cor, &
                                                     use_por=.false., por=this%h_face_left_y%data, &
                                                     use_open=.true., open_f=metrics%open_v)
         else
            call renormalise_meridional_flux_to_vhbt(grid, metrics, this, ms, vhbt, dt, &
                                                     skip_walls=renorm_skip_walls, &
                                                     has_south=has_s_flux, has_north=has_n_flux, &
                                                     visc_rem=visc_rem, v_cor=v_cor, &
                                                     use_por=.false., por=this%h_face_left_y%data, &
                                                     use_open=.false., open_f=this%h_face_right_y%data)
         end if
      end if
   end subroutine continuity_meridional_flux

   pure subroutine cmf_flux_impl(nx, ny, nz, nghost, ny_phys, dt, do_pos, do_volcfl, do_pd, &
                                 h_min_pos, two_h_lim, bc_s_tag, bc_n_tag, has_s_flux, has_n_flux, &
                                 h_layer, wet_T, v_face_y_layer, dx_cv, iareaT, &
                                 h_face_left_y, h_face_right_y, mass_flux_y_layer)
      !! Flat explicit-shape impl of `continuity_meridional_flux`: PPM edges, upwind
      !! north-face flux, array-edge and physical-wall zeroing.  Indexing `this%`/
      !! `ms%`/`metrics%` in the loops made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz, nghost, ny_phys
      real(wp), intent(in) :: dt, h_min_pos, two_h_lim
      logical, intent(in) :: do_pos, do_volcfl, do_pd, has_s_flux, has_n_flux
      integer, intent(in) :: bc_s_tag, bc_n_tag
      real(wp), intent(in) :: h_layer(nx, ny, nz), wet_T(nx, ny), iareaT(nx, ny)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz), dx_cv(nx, ny + 1)
      real(wp), intent(inout) :: h_face_left_y(nx, ny + 1, nz), h_face_right_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: mass_flux_y_layer(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: dh_m1, dh_0, dh_p1, h_left, h_right, v, h_face
      real(wp) :: hm2, hm1, h0, hp1, hp2
      real(wp) :: cfl_d, curv3_d, dh_d

      do concurrent(k=1:nz, j=3:ny - 2, i=1:nx) &
         local(dh_m1, dh_0, dh_p1, h_left, h_right, hm2, hm1, h0, hp1, hp2)
         h0 = h_layer(i, j, k)
         hm1 = ppm_mirror_h(h_layer(i, j - 1, k), h0, wet_T(i, j - 1))
         hp1 = ppm_mirror_h(h_layer(i, j + 1, k), h0, wet_T(i, j + 1))
         hm2 = ppm_mirror_h(h_layer(i, j - 2, k), hm1, wet_T(i, j - 2))
         hp2 = ppm_mirror_h(h_layer(i, j + 2, k), hp1, wet_T(i, j + 2))
         call ppm_limited_slope(hm2, hm1, h0, dh_m1)
         call ppm_limited_slope(hm1, h0, hp1, dh_0)
         call ppm_limited_slope(h0, hp1, hp2, dh_p1)
         dh_0 = dh_0*wet_T(i, j - 1)*wet_T(i, j)*wet_T(i, j + 1)
         h_left = 0.5_wp*(hm1 + h0) - (dh_0 - dh_m1)/6.0_wp
         h_right = 0.5_wp*(h0 + hp1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(h0, h_left, h_right)
         if (do_pos) call ppm_limit_pos(h0, h_left, h_right, h_min_pos)
         if (do_pd) then
            h_left = max(h_left, two_h_lim)
            h_right = max(h_right, two_h_lim)
         end if
         h_face_right_y(i, j, k) = h_left
         h_face_left_y(i, j + 1, k) = h_right
      end do
      do concurrent(k=1:nz, i=1:nx)
         h_face_left_y(i, 1, k) = h_layer(i, 1, k)
         h_face_right_y(i, 1, k) = h_layer(i, 1, k)
         h_face_left_y(i, 2, k) = h_layer(i, 1, k)
         h_face_right_y(i, 2, k) = h_layer(i, 2, k)
         h_face_left_y(i, 3, k) = h_layer(i, 2, k)
         h_face_right_y(i, 3, k) = h_layer(i, 2, k)
         h_face_right_y(i, ny - 1, k) = h_layer(i, ny - 1, k)
         h_face_left_y(i, ny, k) = h_layer(i, ny - 1, k)
         h_face_right_y(i, ny, k) = h_layer(i, ny, k)
         h_face_left_y(i, ny + 1, k) = h_layer(i, ny, k)
         h_face_right_y(i, ny + 1, k) = h_layer(i, ny, k)
      end do

      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(v, h_face, cfl_d, curv3_d, dh_d)
         v = v_face_y_layer(i, j, k)
         if (v >= 0.0_wp) then
            ! Donor = cell j-1; downwind (north) edge = h_face_left_y(j).
            h_face = h_face_left_y(i, j, k)
            if (do_volcfl) then
               ! Swept-oriented donor edge diff dh = h_S - h_N (south-north).
               dh_d = h_face_right_y(i, j - 1, k) - h_face
               curv3_d = h_face_right_y(i, j - 1, k) + h_face &
                         - 2.0_wp*h_layer(i, j - 1, k)
               cfl_d = v*dt*dx_cv(i, j)*iareaT(i, j - 1)
               h_face = volcfl_face(h_face, dh_d, curv3_d, cfl_d)
            end if
         else
            ! Donor = cell j; downwind (south) edge = h_face_right_y(j).
            h_face = h_face_right_y(i, j, k)
            if (do_volcfl) then
               ! Swept-oriented donor edge diff dh = h_N - h_S (north-south).
               dh_d = h_face_left_y(i, j + 1, k) - h_face
               curv3_d = h_face + h_face_left_y(i, j + 1, k) &
                         - 2.0_wp*h_layer(i, j, k)
               cfl_d = (-v)*dt*dx_cv(i, j)*iareaT(i, j)
               h_face = volcfl_face(h_face, dh_d, curv3_d, cfl_d)
            end if
         end if
         mass_flux_y_layer(i, j, k) = v*h_face*dx_cv(i, j)
      end do
      do concurrent(k=1:nz, i=1:nx)
         mass_flux_y_layer(i, 1, k) = 0.0_wp
         mass_flux_y_layer(i, ny + 1, k) = 0.0_wp
      end do
      ! Physical wall zeroing — see `continuity_zonal_flux` for the
      ! detailed rationale.  Without this, v_face_y at the physical
      ! south/north walls picks up Coriolis / wind contributions and
      ! the PPM transport leaks tracer through to ghost cells.
      ! Under MPI decomposition bc%has_south / bc%has_north gates the
      ! zeroing so a subdomain seam face is left for the halo exchange.
      do concurrent(k=1:nz, i=1:nx)
         if (bc_s_tag == OBC_WALL .and. has_s_flux) mass_flux_y_layer(i, nghost + 1, k) = 0.0_wp
         if (bc_n_tag == OBC_WALL .and. has_n_flux) mass_flux_y_layer(i, nghost + ny_phys + 1, k) = 0.0_wp
      end do
   end subroutine cmf_flux_impl

   pure subroutine cont_narrow_y_impl(nx, ny, nz, fac, mass_flux_y_layer)
      !! North-face twin of `cont_narrow_x_impl`, for `continuity_meridional_flux` and
      !! `continuity_compute_fluxes`: `fac` is `por_face_area_v` or `open_v`, passed
      !! only when its knob is on.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: fac(nx, ny + 1, nz)
      real(wp), intent(inout) :: mass_flux_y_layer(nx, ny + 1, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx)
         mass_flux_y_layer(i, j, k) = mass_flux_y_layer(i, j, k)* &
                                      fac(i, j, k)
      end do
   end subroutine cont_narrow_y_impl

   pure subroutine renormalise_meridional_flux_to_vhbt(grid, metrics, this, ms, vhbt, dt, skip_walls, &
                                                       has_south, has_north, visc_rem, v_cor, &
                                                       use_por, por, use_open, open_f)
      !! Apply a uniform per-face velocity correction so
      !! `Σ_k mass_flux_y_layer(i, j, k) = vhbt(i, j)` at every face.
      !! Mirror of `renormalise_zonal_flux_to_uhbt`.  See that routine
      !! for the `skip_walls` and `has_*` (MPI seam, O4 fix) semantics.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(in) :: this
         !! Read-only here (only the PPM edge buffers are consulted).
         !! `intent(in)` is load-bearing, not tidiness: the knob-off call
         !! sites pass one of THESE buffers as the inert `por` stand-in,
         !! and `intent(in)` turns "the callee never defines it" from a
         !! comment into a compiler-enforced invariant, so the argument
         !! association can never become aliasing.
      type(multilayer_state_t), intent(inout) :: ms
      ! assumed-shape-ok: vhbt is a face-sized array (nx, ny+1); explicit-shape
      ! would require a separate nv=ny+1 argument that the caller doesn't pass.
      real(wp), intent(in) :: vhbt(:, :)
      real(wp), intent(in) :: dt
         !! Outer-step dt (s), for the CFL bracket on `dv`.
      logical, intent(in), optional :: skip_walls
      logical, intent(in), optional :: has_south, has_north
         !! Physical-edge flags (default .true. = single-rank behaviour,
         !! bit-identical); .false. at a y-decomposition seam forces the
         !! local wall-position face to be renormalised as interior.
      ! assumed-shape-ok: mirrors the `vhbt` waiver above.
      real(wp), intent(in), optional :: visc_rem(:, :, :)
         !! Per-layer viscous remnant γ_k. Absent ⇒ γ ≡ 1, bit-identical.
         !! See `renormalise_zonal_flux_to_uhbt` for the full rationale.
      ! assumed-shape-ok: face array, same waiver as `vhbt`.
      real(wp), intent(inout), optional :: v_cor(:, :, :)
         !! MOM6 `v_cor`.  Separate time-mean field, NEVER the prognostic —
         !! see the zonal twin and docs/MOM6_SPLIT_RK2_SPEC.md §5 trap 1.

      logical, intent(in) :: use_por
         !! Porous barriers active.  `.false.` => `por` is never indexed and
         !! the arithmetic below stays byte-identical to the un-narrowed form.
      real(wp), intent(in) :: por(grid%nx_total, grid%ny_total + 1, ms%nz_ml)
         !! Layer-averaged open-area fraction at this stagger (nondim), read ONLY
         !! when `use_por`.
         !!
         !! `use_por = .false.` callers must still pass a genuinely device-present
         !! face-sized array, NOT the knob-off `(1,1,1)` placeholder: nvfortran
         !! builds the `do concurrent` data clause from the loop bounds, so the
         !! placeholder aborts under `mem:separate`.  Call sites pass one of this
         !! routine's read-only PPM edge buffers as the inert stand-in.

      logical, intent(in) :: use_open
         !! z-level closed faces active.  `.false.` => `open_f` is never
         !! indexed; byte-identical to the un-masked form.  See the zonal
         !! twin for the full rationale.
      real(wp), intent(in) :: open_f(grid%nx_total, grid%ny_total + 1, ms%nz_ml)
         !! Per-layer 0/1 face-open mask at this stagger, read ONLY when
         !! `use_open`; enters the SAME weight `wk = dx_cv * por * open`.
         !! Knob-off callers pass `h_face_right_y` as the inert stand-in
         !! (never the `(1,1,1)` placeholder).

      integer :: nx, ny, nz
      integer :: maxit
      logical :: consistent
      logical :: skip_w, has_s, has_n, use_vr, upd_v

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      skip_w = .true.
      if (present(skip_walls)) skip_w = skip_walls
      has_s = .true.
      if (present(has_south)) has_s = has_south
      has_n = .true.
      if (present(has_north)) has_n = has_north
      upd_v = present(v_cor)
      ! See the zonal twin: gamma-weighting and v_cor act together.
      use_vr = present(visc_rem) .and. upd_v
      consistent = this%renorm_consistent_flux
      maxit = RENORM_MAXIT
      if (consistent) maxit = RENORM_MAXIT_CONSISTENT

      ! Branch on presence instead of forwarding an absent assumed-shape array into the
      ! impl's explicit-shape optional dummy (see `pd_limit_zonal_impl`'s call site).
      if (use_vr) then
         call rmf_newton_impl(nx, ny, nz, grid%nghost, grid%ny_phys, dt, skip_w, has_s, has_n, use_vr, upd_v, &
                              consistent, maxit, this%renorm_legacy_single_step, use_por, use_open, vhbt, &
                              metrics%dx_cv, metrics%idyCv, ms%v_face_y_layer, this%h_face_left_y%data, &
                              this%h_face_right_y%data, por, open_f, ms%mass_flux_y_layer, &
                              visc_rem=visc_rem, v_cor=v_cor)
      else if (upd_v) then
         call rmf_newton_impl(nx, ny, nz, grid%nghost, grid%ny_phys, dt, skip_w, has_s, has_n, use_vr, upd_v, &
                              consistent, maxit, this%renorm_legacy_single_step, use_por, use_open, vhbt, &
                              metrics%dx_cv, metrics%idyCv, ms%v_face_y_layer, this%h_face_left_y%data, &
                              this%h_face_right_y%data, por, open_f, ms%mass_flux_y_layer, &
                              v_cor=v_cor)
      else
         call rmf_newton_impl(nx, ny, nz, grid%nghost, grid%ny_phys, dt, skip_w, has_s, has_n, use_vr, upd_v, &
                              consistent, maxit, this%renorm_legacy_single_step, use_por, use_open, vhbt, &
                              metrics%dx_cv, metrics%idyCv, ms%v_face_y_layer, this%h_face_left_y%data, &
                              this%h_face_right_y%data, por, open_f, ms%mass_flux_y_layer)
      end if
   end subroutine renormalise_meridional_flux_to_vhbt

   pure subroutine rmf_newton_impl(nx, ny, nz, nghost, ny_phys, dt, skip_w, has_s, has_n, use_vr, upd_v, &
                                   consistent, maxit, renorm_legacy_single_step, use_por, use_open, vhbt, &
                                   dx_cv, idyCv, v_face_y_layer, h_face_left_y, h_face_right_y, por, open_f, &
                                   mass_flux_y_layer, visc_rem, v_cor)
      !! Flat explicit-shape impl of `renormalise_meridional_flux_to_vhbt`: the per-face
      !! Newton (or legacy single-step) meridional renormalisation.  Indexing `this%`/
      !! `ms%`/`metrics%` in the loop made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz, nghost, ny_phys, maxit
      real(wp), intent(in) :: dt
      logical, intent(in) :: skip_w, has_s, has_n, use_vr, upd_v, consistent
      logical, intent(in) :: renorm_legacy_single_step, use_por, use_open
      real(wp), intent(in) :: vhbt(nx, ny + 1), dx_cv(nx, ny + 1), idyCv(nx, ny + 1)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz)
      real(wp), intent(in) :: h_face_left_y(nx, ny + 1, nz), h_face_right_y(nx, ny + 1, nz)
      real(wp), intent(in) :: por(nx, ny + 1, nz), open_f(nx, ny + 1, nz)
      real(wp), intent(inout) :: mass_flux_y_layer(nx, ny + 1, nz)
      real(wp), intent(in), optional :: visc_rem(nx, ny + 1, nz)
         !! Indexed only when `use_vr` (the shim passes it then).
      real(wp), intent(inout), optional :: v_cor(nx, ny + 1, nz)
         !! Indexed only when `upd_v` (the shim passes it then).
      integer :: i, j, k, iter
      real(wp) :: h_face, sum_flux, sum_h, dv, target, w, wk
      real(wp) :: flux0_k, v0_k
      real(wp) :: v_lim, dv_hi, dv_lo, vr_k, dv_k
      real(wp) :: b_lo, b_hi, dv_new

      do concurrent(j=2:ny, i=1:nx) &
         local(k, iter, h_face, sum_flux, sum_h, dv, target, w, wk, flux0_k, v0_k, v_lim, dv_hi, dv_lo, &
               vr_k, dv_k, b_lo, b_hi, dv_new)
         if (skip_w .and. &
             ((j == nghost + 1 .and. has_s) .or. &
              (j == nghost + ny_phys + 1 .and. has_n))) cycle
         w = dx_cv(i, j)
         target = vhbt(i, j)
         ! Legacy single-step form (wet/dry composition — mirror of the
         ! zonal branch; see `renorm_legacy_single_step`).
         if (renorm_legacy_single_step) then
            sum_flux = 0.0_wp
            sum_h = 0.0_wp
            do k = 1, nz
               v0_k = v_face_y_layer(i, j, k)
               flux0_k = mass_flux_y_layer(i, j, k)
               wk = w
               if (use_por) wk = w*por(i, j, k)
               if (use_open) wk = wk*open_f(i, j, k)
               if (v0_k >= 0.0_wp) then
                  h_face = h_face_left_y(i, j, k)
               else
                  h_face = h_face_right_y(i, j, k)
               end if
               sum_flux = sum_flux + flux0_k
               sum_h = sum_h + h_face*wk
            end do
            if (sum_h > 0.0_wp) then
               dv = (target - sum_flux)/sum_h
               do k = 1, nz
                  v0_k = v_face_y_layer(i, j, k)
                  flux0_k = mass_flux_y_layer(i, j, k)
                  wk = w
                  if (use_por) wk = w*por(i, j, k)
                  if (use_open) wk = wk*open_f(i, j, k)
                  if (v0_k >= 0.0_wp) then
                     h_face = h_face_left_y(i, j, k)
                  else
                     h_face = h_face_right_y(i, j, k)
                  end if
                  mass_flux_y_layer(i, j, k) = flux0_k + dv*h_face*wk
               end do
            end if
            cycle
         end if
         ! CFL bracket, mirror of the zonal routine — including its
         ! land-face 1/0 guard: `idyCv` is zeroed at `wet_v == 0` by
         ! `metrics_apply_land_mask`, exactly as `idxCu` is at `wet_u == 0`.
         v_lim = RENORM_CFL/max(dt*idyCv(i, j), H_DIV_EPS)
         dv_hi = huge(1.0_wp)
         dv_lo = -huge(1.0_wp)
         do k = 1, nz
            v0_k = v_face_y_layer(i, j, k)
            if (use_vr) then
               vr_k = visc_rem(i, j, k)
               if (vr_k > RENORM_VR_MIN) then
                  dv_hi = min(dv_hi, (v_lim - v0_k)/vr_k)
                  dv_lo = max(dv_lo, (-v_lim - v0_k)/vr_k)
               end if
            else
               dv_hi = min(dv_hi, v_lim - v0_k)
               dv_lo = max(dv_lo, -v_lim - v0_k)
            end if
         end do
         dv_hi = max(dv_hi, 0.0_wp)
         dv_lo = min(dv_lo, 0.0_wp)
         ! Newton on `dv` with the DONOR RE-PICKED each iteration (see the
         ! RENORM_MAXIT docstring; mirror of the zonal routine).
         dv = 0.0_wp
         sum_h = 0.0_wp
         b_lo = -huge(1.0_wp)
         b_hi = huge(1.0_wp)
         do iter = 1, maxit
            sum_flux = 0.0_wp
            sum_h = 0.0_wp
            do k = 1, nz
               v0_k = v_face_y_layer(i, j, k)
               flux0_k = mass_flux_y_layer(i, j, k)
               wk = w
               if (use_por) wk = w*por(i, j, k)
               if (use_open) wk = wk*open_f(i, j, k)
               dv_k = dv
               if (use_vr) dv_k = dv*visc_rem(i, j, k)
               if (v0_k + dv_k >= 0.0_wp) then
                  h_face = h_face_left_y(i, j, k)
               else
                  h_face = h_face_right_y(i, j, k)
               end if
               ! `consistent`: a layer whose donor FLIPPED under the
               ! correction carries the flux of its corrected velocity
               ! through its NEW donor, `(v0+dv_k)·h_face·wk` — continuous
               ! (→ 0 from both sides) where the historical
               ! `flux0 + dv_k·h_face` jumps by `v0·(h_new − h_old)·wk`.
               ! Unflipped layers keep the historical expression.
               if (consistent .and. ((v0_k + dv_k >= 0.0_wp) .neqv. (v0_k >= 0.0_wp))) then
                  sum_flux = sum_flux + (v0_k + dv_k)*h_face*wk
               else
                  sum_flux = sum_flux + (flux0_k + dv_k*h_face*wk)
               end if
               if (use_vr) then
                  sum_h = sum_h + visc_rem(i, j, k)*h_face*wk
               else
                  sum_h = sum_h + h_face*wk
               end if
            end do
            if (sum_h <= 0.0_wp) exit
            if (abs(target - sum_flux) <= RENORM_TOL*max(1.0_wp, abs(target))) exit
            if (consistent) then
               ! Monotone, continuous F(dv): keep a bracket around the root
               ! and bisect whenever the Newton step leaves it (MOM6
               ! `zonal_flux_adjust`: Newton + bisection).
               if (sum_flux < target) then
                  b_lo = max(b_lo, dv)
               else
                  b_hi = min(b_hi, dv)
               end if
               dv_new = dv + (target - sum_flux)/sum_h
               if (dv_new <= b_lo .or. dv_new >= b_hi) then
                  if (b_lo > -huge(1.0_wp) .and. b_hi < huge(1.0_wp)) dv_new = 0.5_wp*(b_lo + b_hi)
               end if
               dv = min(max(dv_new, dv_lo), dv_hi)
            else
               dv = min(max(dv + (target - sum_flux)/sum_h, dv_lo), dv_hi)
            end if
         end do
         if (sum_h > 0.0_wp) then
            do k = 1, nz
               v0_k = v_face_y_layer(i, j, k)
               flux0_k = mass_flux_y_layer(i, j, k)
               wk = w
               if (use_por) wk = w*por(i, j, k)
               if (use_open) wk = wk*open_f(i, j, k)
               dv_k = dv
               if (use_vr) dv_k = dv*visc_rem(i, j, k)
               if (v0_k + dv_k >= 0.0_wp) then
                  h_face = h_face_left_y(i, j, k)
               else
                  h_face = h_face_right_y(i, j, k)
               end if
               if (consistent .and. ((v0_k + dv_k >= 0.0_wp) .neqv. (v0_k >= 0.0_wp))) then
                  mass_flux_y_layer(i, j, k) = (v0_k + dv_k)*h_face*wk
               else
                  mass_flux_y_layer(i, j, k) = flux0_k + dv_k*h_face*wk
               end if
               ! MOM6 `v_cor = v + dv·visc_rem` — see the zonal twin.
               if (upd_v) v_cor(i, j, k) = v0_k + dv_k
            end do
         end if
      end do
   end subroutine rmf_newton_impl

   pure subroutine continuity_apply_zonal(grid, metrics, ms, dt, h_min, second)
      !! Apply the zonal (x-flux) thickness update:
      !!   h(i,j,k) ← h(i,j,k) - dt · (Φx(i+1,j,k) - Φx(i,j,k)) · iareaT
      !! Overwrites `flux_h_layer` with the x-divergence so the companion
      !! meridional apply can accumulate the total.  Φx is the width-weighted
      !! transport (m³/s); `iareaT` closes it to a per-area rate.
      !!
      !! Optional `h_min` (m): when > 0, applies max(h_new, h_min) to the h-update
      !! (Lagrangian floor).  `mass_budget_continuity` records the RAW divergence
      !! regardless, so the floor shows up in the mass Error diagnostic.  0 or
      !! absent means bit-identical.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      real(wp), intent(in), optional :: h_min
         !! Minimum-thickness floor (m). 0 or absent ⇒ off ⇒ bit-identical.
      logical, intent(in), optional :: second
         !! The other direction went first: add to `flux_h_layer` instead of
         !! overwriting it.  Absent means `.false.`.

      integer :: nx, ny, nz
      real(wp) :: h_min_use
      logical :: add

      add = .false.
      if (present(second)) add = second

      h_min_use = 0.0_wp
      if (present(h_min)) h_min_use = h_min

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      call caz_apply_impl(nx, ny, nz, dt, h_min_use, add, metrics%iareaT, ms%mass_flux_x_layer, ms%flux_h_layer, &
                          ms%h_layer, ms%mass_budget_continuity)
   end subroutine continuity_apply_zonal

   pure subroutine caz_apply_impl(nx, ny, nz, dt, h_min_use, add, iareaT, mass_flux_x_layer, flux_h_layer, &
                                  h_layer, mass_budget_continuity)
      !! Flat explicit-shape impl of `continuity_apply_zonal` (the x-divergence
      !! h-update): indexing `ms%`/`metrics%` in the loops made ifx re-map the
      !! parents every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt, h_min_use
      logical, intent(in) :: add
         !! Add the divergence to `flux_h_layer` (second half) or start it afresh
      real(wp), intent(in) :: iareaT(nx, ny), mass_flux_x_layer(nx + 1, ny, nz)
      real(wp), intent(inout) :: flux_h_layer(nx, ny, nz), h_layer(nx, ny, nz)
      real(wp), intent(inout) :: mass_budget_continuity(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: div_x

      if (h_min_use > 0.0_wp) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            div_x = (mass_flux_x_layer(i + 1, j, k) - &
                     mass_flux_x_layer(i, j, k))*iareaT(i, j)
            if (add) then
               flux_h_layer(i, j, k) = flux_h_layer(i, j, k) + div_x
            else
               flux_h_layer(i, j, k) = div_x
            end if
            h_layer(i, j, k) = max(h_layer(i, j, k) - dt*div_x, h_min_use)
            mass_budget_continuity(i, j, k) = &
               mass_budget_continuity(i, j, k) - dt*div_x
         end do
      else
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            div_x = (mass_flux_x_layer(i + 1, j, k) - &
                     mass_flux_x_layer(i, j, k))*iareaT(i, j)
            if (add) then
               flux_h_layer(i, j, k) = flux_h_layer(i, j, k) + div_x
            else
               flux_h_layer(i, j, k) = div_x
            end if
            h_layer(i, j, k) = h_layer(i, j, k) - dt*div_x
            mass_budget_continuity(i, j, k) = &
               mass_budget_continuity(i, j, k) - dt*div_x
         end do
      end if
   end subroutine caz_apply_impl

   pure subroutine continuity_apply_meridional(grid, metrics, ms, dt, h_min, second)
      !! Apply the meridional (y-flux) thickness update on top of the
      !! zonally-updated state:
      !!   h(i,j,k) ← h(i,j,k) - dt · (Φy(i,j+1,k) - Φy(i,j,k)) · iareaT
      !! Adds the y-divergence to `flux_h_layer`, so the field ends the split
      !! step holding the *total* horizontal divergence consumed by the
      !! vertical-advection kernel (`w_interface(k+1) = w(k) - flux_h_layer(k)`).
      !! Φy carries `dx_cv`.
      !!
      !! Optional `h_min` (m): as in `continuity_apply_zonal`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      real(wp), intent(in), optional :: h_min
         !! Minimum-thickness floor (m). 0 or absent ⇒ off ⇒ bit-identical.
      logical, intent(in), optional :: second
         !! The other direction went first: add to `flux_h_layer` instead of
         !! overwriting it.  Absent means `.true.`.

      integer :: nx, ny, nz
      real(wp) :: h_min_use
      logical :: add

      add = .true.
      if (present(second)) add = second

      h_min_use = 0.0_wp
      if (present(h_min)) h_min_use = h_min

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      call cam_apply_impl(nx, ny, nz, dt, h_min_use, add, metrics%iareaT, ms%mass_flux_y_layer, ms%flux_h_layer, &
                          ms%h_layer, ms%mass_budget_continuity)
   end subroutine continuity_apply_meridional

   pure subroutine cam_apply_impl(nx, ny, nz, dt, h_min_use, add, iareaT, mass_flux_y_layer, flux_h_layer, &
                                  h_layer, mass_budget_continuity)
      !! Flat explicit-shape impl of `continuity_apply_meridional` (the y-divergence
      !! h-update): indexing `ms%`/`metrics%` in the loops made ifx re-map the
      !! parents every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt, h_min_use
      logical, intent(in) :: add
         !! Add the divergence to `flux_h_layer` (second half) or start it afresh
      real(wp), intent(in) :: iareaT(nx, ny), mass_flux_y_layer(nx, ny + 1, nz)
      real(wp), intent(inout) :: flux_h_layer(nx, ny, nz), h_layer(nx, ny, nz)
      real(wp), intent(inout) :: mass_budget_continuity(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: div_y

      if (h_min_use > 0.0_wp) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            div_y = (mass_flux_y_layer(i, j + 1, k) - &
                     mass_flux_y_layer(i, j, k))*iareaT(i, j)
            if (add) then
               flux_h_layer(i, j, k) = flux_h_layer(i, j, k) + div_y
            else
               flux_h_layer(i, j, k) = div_y
            end if
            h_layer(i, j, k) = max(h_layer(i, j, k) - dt*div_y, h_min_use)
            mass_budget_continuity(i, j, k) = &
               mass_budget_continuity(i, j, k) - dt*div_y
         end do
      else
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            div_y = (mass_flux_y_layer(i, j + 1, k) - &
                     mass_flux_y_layer(i, j, k))*iareaT(i, j)
            if (add) then
               flux_h_layer(i, j, k) = flux_h_layer(i, j, k) + div_y
            else
               flux_h_layer(i, j, k) = div_y
            end if
            h_layer(i, j, k) = h_layer(i, j, k) - dt*div_y
            mass_budget_continuity(i, j, k) = &
               mass_budget_continuity(i, j, k) - dt*div_y
         end do
      end if
   end subroutine cam_apply_impl

   subroutine continuity_step_split(grid, metrics, this, ms, dt)
      !! **Test-only** (no production caller): continuity-only split wrapper;
      !! production runs the tracer-interleaved `continuity_tracer_step_split`.
      !! Directionally-split (Lie) PPM continuity over `dt`: zonal flux from the
      !! current h, apply x-divergence, meridional flux from the *updated* h,
      !! apply y-divergence.  Per-direction CFL ≤ 1 replaces the 2D CFL.
      !! Bit-identical to the unsplit `continuity_compute_fluxes` +
      !! `continuity_apply_fluxes` only for uniform `h_layer` and divergence-free
      !! flow; otherwise it differs at O(dt²·||∇h||).
      !!
      !! `flux_h_layer` ends holding the total divergence of both substeps.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt

      call continuity_zonal_flux(grid, metrics, this, ms, dt)
      call continuity_apply_zonal(grid, metrics, ms, dt)
      call continuity_meridional_flux(grid, metrics, this, ms, dt)
      call continuity_apply_meridional(grid, metrics, ms, dt)
   end subroutine continuity_step_split

   pure subroutine tracer_advect_zonal(grid, metrics, this, ms, dt, h_before, bc, h_floor, &
                                       provisional, drains)
      !! Zonal half of the direction-split tracer advection: as `tracer_advect`,
      !! but updating `c` with only the x-direction mass flux.  Companion to
      !! `tracer_advect_meridional`; both are interleaved with the continuity
      !! substeps by `continuity_tracer_step_split` to preserve CWC.
      !!
      !! OBC inflow: when `bc%<edge>%bc_type == OBC_CLAMPED`, the ghost-cell `c`
      !! is set from `clamped_tracer(it)` so the upwind pick reads the prescribed
      !! value on inflow.  No-op for OBC_WALL.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: h_before(grid%nx_total, grid%ny_total, ms%nz_ml)
         !! Layer thickness before this direction's continuity update (`h⁻`).
      type(ocean_bc_state_t), intent(in), optional :: bc
      real(wp), intent(in), optional :: h_floor
         !! Angstrom floor (m) the paired continuity applied (`max(h, h_floor)`).
         !! > 0 makes the update divide by the floored `h⁺` (content kept, c
         !! diluted); absent or 0 ⇒ bit-identical.
      logical, intent(in), optional :: provisional
         !! `.true.`: T and S only, and no budget (`TR_MODE_PROVISIONAL`).
      logical, intent(in), optional :: drains
         !! Forwarded to the per-tracer kernel (`rk3`).

      integer :: it, i_w_ghost, i_e_ghost, i, j, k
      integer :: budget_id
      logical :: density_only
      real(wp) :: hf
      real(wp) :: clamped_tr

      if (.not. allocated(ms%tracers)) return

      hf = 0.0_wp
      if (present(h_floor)) hf = h_floor
      density_only = .false.
      if (present(provisional)) density_only = provisional

      ! Set ALL ghost columns (i = 1..nghost) on the west side to the
      ! clamped value so the impl's hard-coded boundary-halo writes
      ! (Tr_face_*_x(1..3, ...) all read c(1) or c(2)) all see the
      ! prescribed value, regardless of which is upwind.
      i_w_ghost = grid%nghost
      i_e_ghost = grid%nghost + grid%nx_phys + 1

      do it = 1, size(ms%tracers)
         if (.not. ms%tracers(it)%do_horizontal_advection) cycle
         if (density_only .and. it /= ms%idx_temperature .and. it /= ms%idx_salinity) cycle
         if (present(bc)) then
            ! Nested, not one `.and.` chain: Fortran does not short-circuit, so
            ! `size()` of an unallocated `clamped_tracer` may be evaluated.
            if (bc%west%bc_type == OBC_CLAMPED .and. bc%has_west) then
               if (allocated(bc%west%clamped_tracer)) then
                  if (it <= size(bc%west%clamped_tracer)) then
                     clamped_tr = bc%west%clamped_tracer(it)
                     call clamp_tracer_block_impl(size(ms%tracers(it)%c, 1), size(ms%tracers(it)%c, 2), &
                                                  size(ms%tracers(it)%c, 3), ms%tracers(it)%c, &
                                                  1, grid%nghost, 1, grid%ny_total, ms%nz_ml, clamped_tr)
                  end if
               end if
            end if
            if (bc%east%bc_type == OBC_CLAMPED .and. bc%has_east) then
               if (allocated(bc%east%clamped_tracer)) then
                  if (it <= size(bc%east%clamped_tracer)) then
                     clamped_tr = bc%east%clamped_tracer(it)
                     call clamp_tracer_block_impl(size(ms%tracers(it)%c, 1), size(ms%tracers(it)%c, 2), &
                                                  size(ms%tracers(it)%c, 3), ms%tracers(it)%c, &
                                              grid%nghost + grid%nx_phys + 1, grid%nx_total, 1, grid%ny_total, ms%nz_ml, clamped_tr)
                  end if
               end if
            end if
         end if
         ! Budget dispatch: pass the matching budget accumulator for whichever
         ! tracer opted into a budget slot (heat/salt); age/passive tracers
         ! (budget_id = NONE) get no budget arg (absent ⇒ inert).
         budget_id = ms%tracers(it)%budget_id
         if (density_only) budget_id = TRACER_BUDGET_NONE
         select case (budget_id)
         case (TRACER_BUDGET_HEAT)
            call tracer_advect_zonal_one_impl( &
               grid%nx_total, grid%ny_total, ms%nz_ml, &
               dt, metrics%iareaT, metrics%wet_T, &
               h_before, &
               ms%tracers(it)%c, &
               ms%mass_flux_x_layer, &
               this%h_face_left_x%data, &
               this%h_face_right_x%data, &
               budget_adv=ms%heat_budget_horiz_adv, h3=this%tracer_h3, h_floor=hf, drains=drains)
         case (TRACER_BUDGET_SALT)
            call tracer_advect_zonal_one_impl( &
               grid%nx_total, grid%ny_total, ms%nz_ml, &
               dt, metrics%iareaT, metrics%wet_T, &
               h_before, &
               ms%tracers(it)%c, &
               ms%mass_flux_x_layer, &
               this%h_face_left_x%data, &
               this%h_face_right_x%data, &
               budget_adv=ms%salt_budget_horiz_adv, h3=this%tracer_h3, h_floor=hf, drains=drains)
         case default
            call tracer_advect_zonal_one_impl( &
               grid%nx_total, grid%ny_total, ms%nz_ml, &
               dt, metrics%iareaT, metrics%wet_T, &
               h_before, &
               ms%tracers(it)%c, &
               ms%mass_flux_x_layer, &
               this%h_face_left_x%data, &
               this%h_face_right_x%data, h3=this%tracer_h3, h_floor=hf, drains=drains)
         end select
      end do
   end subroutine tracer_advect_zonal

   pure subroutine tracer_advect_meridional(grid, metrics, this, ms, dt, h_before, bc, h_floor, &
                                            provisional, drains)
      !! Meridional half of the direction-split tracer advection.
      !! Reads the post-zonal `h_layer` (since
      !! `continuity_apply_zonal` has already updated h
      !! in the split flow) and the just-computed
      !! `mass_flux_y_layer` from
      !! `continuity_meridional_flux`.
      !!
      !! Same OBC_CLAMPED ghost-cell override as the zonal helper —
      !! see `tracer_advect_zonal` for the rationale.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: h_before(grid%nx_total, grid%ny_total, ms%nz_ml)
         !! Layer thickness before this direction's continuity update (`h⁻`).
      type(ocean_bc_state_t), intent(in), optional :: bc
      real(wp), intent(in), optional :: h_floor
         !! Angstrom floor (m) the paired continuity applied (`max(h, h_floor)`).
         !! > 0 makes the update divide by the floored `h⁺` (content kept, c
         !! diluted); absent or 0 ⇒ bit-identical.
      logical, intent(in), optional :: provisional
         !! `.true.`: T and S only, and no budget (`TR_MODE_PROVISIONAL`).
      logical, intent(in), optional :: drains
         !! Forwarded to the per-tracer kernel (`rk3`).

      integer :: it, j_s_ghost, j_n_ghost, i, j, k
      integer :: budget_id
      logical :: density_only
      real(wp) :: hf
      real(wp) :: clamped_tr

      if (.not. allocated(ms%tracers)) return

      hf = 0.0_wp
      if (present(h_floor)) hf = h_floor
      density_only = .false.
      if (present(provisional)) density_only = provisional

      j_s_ghost = grid%nghost
      j_n_ghost = grid%nghost + grid%ny_phys + 1

      do it = 1, size(ms%tracers)
         if (.not. ms%tracers(it)%do_horizontal_advection) cycle
         if (density_only .and. it /= ms%idx_temperature .and. it /= ms%idx_salinity) cycle
         if (present(bc)) then
            if (bc%south%bc_type == OBC_CLAMPED .and. bc%has_south) then
               if (allocated(bc%south%clamped_tracer)) then
                  if (it <= size(bc%south%clamped_tracer)) then
                     clamped_tr = bc%south%clamped_tracer(it)
                     call clamp_tracer_block_impl(size(ms%tracers(it)%c, 1), size(ms%tracers(it)%c, 2), &
                                                  size(ms%tracers(it)%c, 3), ms%tracers(it)%c, &
                                                  1, grid%nx_total, 1, grid%nghost, ms%nz_ml, clamped_tr)
                  end if
               end if
            end if
            if (bc%north%bc_type == OBC_CLAMPED .and. bc%has_north) then
               if (allocated(bc%north%clamped_tracer)) then
                  if (it <= size(bc%north%clamped_tracer)) then
                     clamped_tr = bc%north%clamped_tracer(it)
                     call clamp_tracer_block_impl(size(ms%tracers(it)%c, 1), size(ms%tracers(it)%c, 2), &
                                                  size(ms%tracers(it)%c, 3), ms%tracers(it)%c, &
                                              1, grid%nx_total, grid%nghost + grid%ny_phys + 1, grid%ny_total, ms%nz_ml, clamped_tr)
                  end if
               end if
            end if
         end if
         ! Budget dispatch: pass the matching budget accumulator for whichever
         ! tracer opted into a budget slot (heat/salt); age/passive tracers
         ! (budget_id = NONE) get no budget arg (absent ⇒ inert).
         budget_id = ms%tracers(it)%budget_id
         if (density_only) budget_id = TRACER_BUDGET_NONE
         select case (budget_id)
         case (TRACER_BUDGET_HEAT)
            call tracer_advect_meridional_one_impl( &
               grid%nx_total, grid%ny_total, ms%nz_ml, &
               dt, metrics%iareaT, metrics%wet_T, &
               h_before, &
               ms%tracers(it)%c, &
               ms%mass_flux_y_layer, &
               this%h_face_left_y%data, &
               this%h_face_right_y%data, &
               budget_adv=ms%heat_budget_horiz_adv, h3=this%tracer_h3, h_floor=hf, drains=drains)
         case (TRACER_BUDGET_SALT)
            call tracer_advect_meridional_one_impl( &
               grid%nx_total, grid%ny_total, ms%nz_ml, &
               dt, metrics%iareaT, metrics%wet_T, &
               h_before, &
               ms%tracers(it)%c, &
               ms%mass_flux_y_layer, &
               this%h_face_left_y%data, &
               this%h_face_right_y%data, &
               budget_adv=ms%salt_budget_horiz_adv, h3=this%tracer_h3, h_floor=hf, drains=drains)
         case default
            call tracer_advect_meridional_one_impl( &
               grid%nx_total, grid%ny_total, ms%nz_ml, &
               dt, metrics%iareaT, metrics%wet_T, &
               h_before, &
               ms%tracers(it)%c, &
               ms%mass_flux_y_layer, &
               this%h_face_left_y%data, &
               this%h_face_right_y%data, h3=this%tracer_h3, h_floor=hf, drains=drains)
         end select
      end do
   end subroutine tracer_advect_meridional

   subroutine continuity_tracer_step_split(grid, metrics, this, ms, dt, uhbt, vhbt, bc, mle, mle_fold_active, &
                                           tracer_mode, h_min, visc_rem_u, visc_rem_v, u_cor, v_cor, &
                                           tr_accum_weight, from_start)
      !! Production entry point for the directionally-split continuity + tracer
      !! step: zonal flux from h^n, `tracer_advect_zonal`, apply zonal (h^*),
      !! meridional flux from h^*, `tracer_advect_meridional`, apply meridional
      !! (h^{n+1}); the other way round with `this%y_first`.  Each tracer update divides by the thickness the same fluxes
      !! produce, so a uniform `c` stays uniform (CWC, per direction).
      !! `flux_h_layer` ends holding the total divergence (x + y) for `w_interface`.
      !!
      !! Optional `uhbt, vhbt`: time-mean barotropic transports.  When supplied, layer
      !! fluxes are renormalised so `Σ_k Φx_k = uhbt`, `Σ_k Φy_k = vhbt` (MOM6
      !! split-explicit pattern), and tracer advection uses the same fluxes.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      real(wp), intent(in), optional :: uhbt(:, :)
      real(wp), intent(in), optional :: vhbt(:, :)
      type(ocean_bc_state_t), intent(in), optional :: bc
         !! Per-edge tags gate wall-zeroing in the flux kernels.
         !! Wall edges are closed; non-wall edges retain their computed
         !! mass flux for downstream transport. Absent means closed walls.
      type(ocean_mle_t), intent(in), optional :: mle
         !! Fox-Kemper mixed-layer-eddy transports (B5).  When present
         !! and enabled, `mle%uhml`/`vhml` are folded into the per-layer
         !! mass fluxes AFTER each direction's flux fill and BEFORE the
         !! matching tracer advect + divergence — so the augmented flux
         !! transports both h and tracers (conservative; velocity
         !! untouched).  Absent / disabled ⇒ bit-identical no-op.
      logical, intent(in), optional :: mle_fold_active
         !! Gates the Fox-Kemper fold to the THERMO cadence.  Absent or
         !! `.true.` ⇒ the fold applies (bit-identical default — the case
         !! at `dt_therm_ratio = 1`, where every step is a thermo step).
         !! `.false.` skips the fold so the stale FK transports (computed
         !! once per thermo interval) are NOT re-applied on the
         !! intervening non-thermo outer steps when `dt_therm_ratio > 1`.
      ! assumed-shape-ok: pure passthroughs to the renormaliser.
      real(wp), intent(in), optional :: visc_rem_u(:, :, :), visc_rem_v(:, :, :)
         !! Per-layer viscous remnant gamma_k on east / north faces.  Forwarded
         !! to the flux renormalisers, where it weights the barotropic
         !! increment (MOM6 `u_cor = u + du*visc_rem`).  Absent => gamma == 1,
         !! bit-identical.
      ! assumed-shape-ok: pure passthroughs.
      real(wp), intent(inout), optional :: u_cor(:, :, :), v_cor(:, :, :)
         !! MOM6 `u_cor`/`v_cor` destinations — the step TIME-MEAN velocity
         !! (`u_av`/`v_av`), never the prognostic.  Absent => flux-only.
      integer, intent(in), optional :: tracer_mode
         !! `TR_MODE_ADVECT` (default, absent) advances thickness and
         !! tracers each call. `TR_MODE_ACCUMULATE` advances thickness,
         !! accumulates `tr_accum_weight·mass_flux·dt` into `this%uhtr/vhtr`,
         !! and defers tracer advection until the window-boundary drain.
         !! `TR_MODE_PROVISIONAL` advances thickness, T and S, without budgets.
      real(wp), intent(in), optional :: tr_accum_weight
         !! Weight of this call's transport in the window accumulator.
         !! Absent ⇒ 0.5, the `ssp_rk2` per-stage value (bit-identical).
         !! `pred_corr` passes 1.0: its predictor accumulates nothing
         !! (`TR_MODE_NONE`), so the single corrector call carries the whole
         !! step transport.
      real(wp), intent(in), optional :: h_min
         !! Phase-1 Lagrangian minimum-thickness floor (m). When > 0, passed
         !! to `continuity_apply_zonal`/`_meridional` to clamp h_new >= h_min.
         !! Absent or 0 ⇒ off ⇒ bit-identical.
      logical, intent(in), optional :: from_start
         !! `.true.` (`rk3`): BOTH flux directions come from the stage state
         !! `h_layer, u, v`, and the update starts from the start-of-step
         !! thickness `ms%h_layer0`, which must have valid ghosts.  The outflux
         !! limiter then always runs, because a layer thinner in `h_layer0` than
         !! in the stage state could otherwise be overdrawn.  Absent or
         !! `.false.`: one thickness serves both (Lie split).

      logical :: per_x, per_y, do_mle_fold, fold_wall, do_adv, two_states
      integer :: nx, ny, nz
      integer :: mode
      real(wp) :: h_min_use, acc_w, h_keep

      acc_w = 0.5_wp
      if (present(tr_accum_weight)) acc_w = tr_accum_weight
      two_states = .false.
      if (present(from_start)) two_states = from_start
      h_keep = this%h_lim
      if (two_states) h_keep = max(this%h_lim, H_ROUND_KEEP)
      mode = TR_MODE_ADVECT
      if (present(tracer_mode)) mode = tracer_mode
      do_adv = mode /= TR_MODE_ACCUMULATE .and. mode /= TR_MODE_NONE

      h_min_use = 0.0_wp
      if (present(h_min)) h_min_use = h_min

      ! P2 positive-definite limiter: reset the per-call limited-face counter
      ! (accumulated across the zonal + meridional passes below).  Host scalar.
      this%n_limited_step = 0

      per_x = .false.
      per_y = .false.
      if (present(bc)) then
         per_x = bc%periodic_x .and. .not. ocean_halo_is_decomposed_x()
         per_y = bc%periodic_y .and. .not. ocean_halo_is_decomposed_y()
      end if
      ! Fox-Kemper fold defaults ON (bit-identical for callers that do not
      ! pass the gate); the dyn step passes `is_thermo_step()` to suppress
      ! the fold on non-thermo steps when dt_therm_ratio > 1.
      do_mle_fold = .true.
      if (present(mle_fold_active)) do_mle_fold = mle_fold_active
      ! Whether the MLE bolus fold actually contributes this call.  When it
      ! does, the augmented flux must be re-closed at no-normal-flow WALL
      ! faces (the fold adds bolus transport at every face, including the
      ! physical wall the resolved flux already zeroed — otherwise the bolus
      ! bleeds tracer mass into the ghost halo across the wall).  GM is no
      ! longer folded: it is its own operator (`continuity_gm_apply`).
      fold_wall = .false.
      if (present(mle)) fold_wall = fold_wall .or. mle%enable
      fold_wall = fold_wall .and. do_mle_fold
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      ! Lie split: fluxes, thickness and tracers of one direction, a ghost refresh, then the
      ! other direction from the updated thickness.  Which goes first is `this%y_first`.
      if (this%y_first) then
         call split_meridional_flux(grid, metrics, this, ms, dt, vhbt=vhbt, bc=bc, mle=mle, &
                                    do_mle_fold=do_mle_fold, fold_wall=fold_wall, &
                                    visc_rem_v=visc_rem_v, v_cor=v_cor)
      else
         call split_zonal_flux(grid, metrics, this, ms, dt, uhbt=uhbt, bc=bc, mle=mle, &
                               do_mle_fold=do_mle_fold, fold_wall=fold_wall, &
                               visc_rem_u=visc_rem_u, u_cor=u_cor)
      end if
      ! `rk3`: the second direction's fluxes also belong to the stage state, so take
      ! them before `h_layer` becomes the start-of-step thickness.
      if (two_states) then
         call second_flux()
         call drain_copy_3d(nx, ny, nz, ms%h_layer0, ms%h_layer)
      end if

      ! Windowed-advect hold (step 1 of 2).  In TR_MODE_ACCUMULATE the
      ! horizontal tracer advect is deferred to the end-of-window drain, so
      ! `c` does not move — but `h_layer` does, every stage.  Snapshot the
      ! pre-continuity thickness so the paired budget hold at the bottom of
      ! this routine can record the content change `Σ c·δh`.  `hprev_work`
      ! is idle here:
      ! the drain is the only other consumer and it runs at outer-step end.
      if (mode == TR_MODE_ACCUMULATE) then
         ! First accumulate stage of a window: latch the window-start
         ! thickness the drain will use to undo the hold exactly.
         call tracer_window_latch(this, ms, nx, ny, nz,.not. this%window_hold_open)
      end if

      if (this%y_first) then
         call split_meridional_advance(grid, metrics, this, ms, dt, mode, acc_w, h_keep, h_min_use, &
                                       two_states, .false., bc=bc, v_cor=v_cor)
      else
         call split_zonal_advance(grid, metrics, this, ms, dt, mode, acc_w, h_keep, h_min_use, &
                                  two_states, .false., bc=bc, u_cor=u_cor)
      end if
      call split_mid_refresh(grid, ms, do_adv, per_x, per_y, bc=bc)
      if (.not. two_states) call second_flux()
      if (this%y_first) then
         call split_zonal_advance(grid, metrics, this, ms, dt, mode, acc_w, h_keep, h_min_use, &
                                  two_states, .true., bc=bc, u_cor=u_cor)
      else
         call split_meridional_advance(grid, metrics, this, ms, dt, mode, acc_w, h_keep, h_min_use, &
                                       two_states, .true., bc=bc, v_cor=v_cor)
      end if
      ! Windowed-advect hold (step 2 of 2).  Both applies have advanced
      ! `h_layer` while `c` was held, so the concentration every downstream
      ! consumer reads (`ocean_eos_compute` → ρ → PGF, vdiff, hdiff,
      ! vertical advect, diagnostics) is EXACTLY the window-start value.  The
      ! content change `Σ c·δh` is recorded in the horizontal-advection
      ! budget (weight `w`) so the console closes at every report.
      ! `continuity_tracer_drain` releases the hold before it spends the
      ! accumulated transports.
      if (mode == TR_MODE_ACCUMULATE) then
         call tracer_window_hold(this, ms, nx, ny, nz, DRAIN_BUDGET_IN_STAGE_WEIGHT)
         this%window_hold_open = .true.
      end if

      ! P3: fold this call's limited-face count into the running total (one
      ! add per split call, mirroring dyn%ntrunc_total).  n_limited_step is 0
      ! when the limiter is off, so this is a no-op there.
      this%n_limited_total = this%n_limited_total + this%n_limited_step

   contains

      subroutine second_flux()
         !! Mass flux of the direction that goes second.
         if (this%y_first) then
            call split_zonal_flux(grid, metrics, this, ms, dt, uhbt=uhbt, bc=bc, mle=mle, &
                                  do_mle_fold=do_mle_fold, fold_wall=fold_wall, &
                                  visc_rem_u=visc_rem_u, u_cor=u_cor)
         else
            call split_meridional_flux(grid, metrics, this, ms, dt, vhbt=vhbt, bc=bc, mle=mle, &
                                       do_mle_fold=do_mle_fold, fold_wall=fold_wall, &
                                       visc_rem_v=visc_rem_v, v_cor=v_cor)
         end if
      end subroutine second_flux
   end subroutine continuity_tracer_step_split

   subroutine split_zonal_flux(grid, metrics, this, ms, dt, uhbt, bc, mle, do_mle_fold, fold_wall, &
                               visc_rem_u, u_cor)
      !! Zonal half of the flux fill of `continuity_tracer_step_split`, the twin of
      !! `split_meridional_flux`.  Host-side sequence only, no kernel of its own.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      ! assumed-shape-ok: pure passthroughs to `continuity_zonal_flux`.
      real(wp), intent(in), optional :: uhbt(:, :)
      type(ocean_bc_state_t), intent(in), optional :: bc
      type(ocean_mle_t), intent(in), optional :: mle
      logical, intent(in) :: do_mle_fold, fold_wall
      ! assumed-shape-ok: pure passthroughs.
      real(wp), intent(in), optional :: visc_rem_u(:, :, :)
      real(wp), intent(inout), optional :: u_cor(:, :, :)

      integer :: bc_w_tag, bc_e_tag

      if (present(uhbt) .and. present(bc)) then
         call continuity_zonal_flux(grid, metrics, this, ms, dt, uhbt=uhbt, bc=bc, &
                                    visc_rem=visc_rem_u, u_cor=u_cor)
      else if (present(uhbt)) then
         call continuity_zonal_flux(grid, metrics, this, ms, dt, uhbt=uhbt, &
                                    visc_rem=visc_rem_u, u_cor=u_cor)
      else if (present(bc)) then
         call continuity_zonal_flux(grid, metrics, this, ms, dt, bc=bc)
      else
         call continuity_zonal_flux(grid, metrics, this, ms, dt)
      end if
      ! FK MLE fold (B5): add uhml into the zonal mass flux so it advects
      ! both h and tracers and enters the divergence.  No-op if absent.
      ! NOTE: uhml/vhml are recomputed every dynamics step, so this fold is fresh.
      if (present(mle) .and. do_mle_fold) then
         call mle_fold_x(mle, ms%mass_flux_x_layer, grid%nx_total + 1, grid%ny_total, ms%nz_ml)
      end if
      ! No-normal-flow wall closure for the bolus fold (mirrors the
      ! resolved-flux wall zeroing in `continuity_zonal_flux`): the MLE
      ! fold above adds `uhml` at the physical WALL faces, which the
      ! resolved flux had zeroed.  Without re-zeroing, the bolus transports
      ! tracer mass across the wall into the ghost halo and the
      ! physical-domain tracer content `sum(h*c)` drifts.  BC-aware: periodic / open edges
      ! keep the folded transport.
      if (fold_wall) then
         ! Re-close the physical walls after the MLE fold.  An MPI seam
         ! (`has_*` false) is not a wall: zeroing it cut every decomposed
         ! Fox-Kemper run's transport at the rank seams (the tile edge
         ! is an interior face the neighbour computes identically).
         bc_w_tag = OBC_WALL
         bc_e_tag = OBC_WALL
         if (present(bc)) then
            bc_w_tag = ocean_bc_outer_face_tag(bc%west%bc_type)
            bc_e_tag = ocean_bc_outer_face_tag(bc%east%bc_type)
            if (.not. bc%has_west) bc_w_tag = OBC_PERIODIC
            if (.not. bc%has_east) bc_e_tag = OBC_PERIODIC
         end if
         call ctss_wall_x_impl(grid%nx_total, grid%ny_total, ms%nz_ml, grid%nghost, grid%nx_phys, &
                               bc_w_tag, bc_e_tag, ms%mass_flux_x_layer)
      end if
   end subroutine split_zonal_flux

   subroutine split_zonal_advance(grid, metrics, this, ms, dt, mode, acc_w, h_keep, h_min_use, &
                                  two_states, second, bc, u_cor)
      !! Zonal half of `continuity_tracer_step_split`: limit the outflux, then move the thickness
      !! and the tracers (or accumulate the transport) with the mass flux already in `ms`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      integer, intent(in) :: mode
         !! `TR_MODE_*`
      real(wp), intent(in) :: acc_w
         !! Weight of this call in the window accumulator
      real(wp), intent(in) :: h_keep
         !! Thickness the outflux limiter leaves behind (m)
      real(wp), intent(in) :: h_min_use
         !! Thickness floor of the update (m), 0 = off
      logical, intent(in) :: two_states
         !! The fluxes come from another thickness than the one they move (`rk3`)
      logical, intent(in) :: second
         !! The other direction has gone already: add to `flux_h_layer`
      type(ocean_bc_state_t), intent(in), optional :: bc
      ! assumed-shape-ok: pure passthrough to the limiter.
      real(wp), intent(inout), optional :: u_cor(:, :, :)

      integer :: nx, ny, nz
      logical :: do_adv, prov

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      do_adv = mode /= TR_MODE_ACCUMULATE .and. mode /= TR_MODE_NONE
      prov = mode == TR_MODE_PROVISIONAL

      ! P2 positive-definite outflux limiter (zonal): scale the OUTGOING
      ! east-face mass fluxes so no donor drains below h_lim.  Applied to the
      ! FOLDED total (after the MLE bolus fold + wall closure) so the
      ! h-apply, tracer advect, uhtr accumulation, and the corrector's
      ! `use_state_fluxes` reads all consume the SAME limited flux (D3).
      ! Off ⇒ skipped ⇒ bit-identical.  `two_states` always needs it: the
      ! fluxes come from another thickness than the one they are taken from.
      if (this%positive_definite .or. two_states) then
         ! v1.1: forward u_cor so the limiter re-scales the captured
         ! transport-matched velocity (the u_av family) by the same θ as
         ! the flux — optional-forwarding propagates absence.  Keeps u_av
         ! consistent with the LIMITED fluxes the pred_corr corrector's
         ! use_state_fluxes CorAdCalc transports with (the flux↔velocity
         ! match is load-bearing).
         ! Branch on presence instead of forwarding an absent assumed-shape
         ! `u_cor` into the explicit-shape optional dummy: that forwarding
         ! builds a copy-in temporary from the absent actual, which
         ! nvfortran -Mchkptr reports as a null pointer.
         if (present(u_cor)) then
            call pd_limit_zonal_impl(nx, ny, nz, dt, h_keep, metrics%iareaT, &
                                     ms%h_layer, ms%mass_flux_x_layer, &
                                     this%pd_theta%data, this%n_limited_step, &
                                     u_cor=u_cor)
         else
            call pd_limit_zonal_impl(nx, ny, nz, dt, h_keep, metrics%iareaT, &
                                     ms%h_layer, ms%mass_flux_x_layer, &
                                     this%pd_theta%data, this%n_limited_step)
         end if
      end if
      if (mode == TR_MODE_ACCUMULATE) then
         ! Windowed mode: accumulate this stage's zonal mass flux (with
         ! the RK2 0.5 weight baked in) and SKIP the tracer advect so
         ! c stays frozen.  hprev = h^{n+1} + div(uhtr) then closes
         ! the reconstruction against the RK2-averaged h.
         call accumulate_flux_x(nx + 1, ny, nz, dt, acc_w, ms%mass_flux_x_layer, this%uhtr)
      end if
      ! One shared `h⁻ → h⁺` pair per direction: snapshot h⁻, let continuity
      ! write h⁺, THEN advect the tracers with that pair.  The tracer kernels
      ! read only h⁻ (they recompute h⁺ from the same fluxes), so the order change is bit-identical.
      if (do_adv) call drain_copy_3d(nx, ny, nz, ms%h_layer, this%h_pair_prev%data)
      if (h_min_use > 0.0_wp) then
         call continuity_apply_zonal(grid, metrics, ms, dt, h_min=h_min_use, second=second)
      else
         call continuity_apply_zonal(grid, metrics, ms, dt, second=second)
      end if
      if (do_adv) then
         if (present(bc)) then
            call tracer_advect_zonal(grid, metrics, this, ms, dt, this%h_pair_prev%data, bc=bc, &
                                     h_floor=h_min_use, provisional=prov, drains=two_states)
         else
            call tracer_advect_zonal(grid, metrics, this, ms, dt, this%h_pair_prev%data, &
                                     h_floor=h_min_use, provisional=prov, drains=two_states)
         end if
      end if
   end subroutine split_zonal_advance

   subroutine split_meridional_advance(grid, metrics, this, ms, dt, mode, acc_w, h_keep, h_min_use, &
                                       two_states, second, bc, v_cor)
      !! Meridional half of `continuity_tracer_step_split`: limit the outflux, then move the thickness
      !! and the tracers (or accumulate the transport) with the mass flux already in `ms`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      integer, intent(in) :: mode
         !! `TR_MODE_*`
      real(wp), intent(in) :: acc_w
         !! Weight of this call in the window accumulator
      real(wp), intent(in) :: h_keep
         !! Thickness the outflux limiter leaves behind (m)
      real(wp), intent(in) :: h_min_use
         !! Thickness floor of the update (m), 0 = off
      logical, intent(in) :: two_states
         !! The fluxes come from another thickness than the one they move (`rk3`)
      logical, intent(in) :: second
         !! The other direction has gone already: add to `flux_h_layer`
      type(ocean_bc_state_t), intent(in), optional :: bc
      ! assumed-shape-ok: pure passthrough to the limiter.
      real(wp), intent(inout), optional :: v_cor(:, :, :)

      integer :: nx, ny, nz
      logical :: do_adv, prov

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      do_adv = mode /= TR_MODE_ACCUMULATE .and. mode /= TR_MODE_NONE
      prov = mode == TR_MODE_PROVISIONAL

      ! P2 positive-definite outflux limiter (meridional): mirror of the zonal
      ! pass, on the post-zonal-apply h* availability.  Same D3 single-source
      ! scaling of the folded total.  Off ⇒ skipped ⇒ bit-identical.
      if (this%positive_definite .or. two_states) then
         ! v1.1: forward v_cor — see the zonal twin.
         ! Same presence branch as the zonal pass (see there).
         if (present(v_cor)) then
            call pd_limit_meridional_impl(nx, ny, nz, dt, h_keep, metrics%iareaT, &
                                          ms%h_layer, ms%mass_flux_y_layer, &
                                          this%pd_theta%data, this%n_limited_step, &
                                          v_cor=v_cor)
         else
            call pd_limit_meridional_impl(nx, ny, nz, dt, h_keep, metrics%iareaT, &
                                          ms%h_layer, ms%mass_flux_y_layer, &
                                          this%pd_theta%data, this%n_limited_step)
         end if
      end if
      ! Tripolar fold-line flux projection (see `rdb_ocean_fold`).  The fold-line
      ! row (north face of the last T-row) stores ONE physical face twice, and
      ! its two slots agree only up to rounding.  Project the FINAL flux
      ! antisymmetric (refilling the rows above) before it touches h / c / the
      ! accumulated transport, so the cross-fold exchange telescopes.  No-op when
      ! not folding.  px > 1: no halo precedes this point, so the owner-routed
      ! exchange makes it exact.
      if (present(bc)) then
         if (bc%north_fold) call ocean_fold_north_v_face(ms%mass_flux_y_layer, nx, ny + 1, nz, &
                                                         grid%nx_phys, grid%ny_phys, grid%nghost)
      end if
      if (mode == TR_MODE_ACCUMULATE) then
         call accumulate_flux_y(nx, ny + 1, nz, dt, acc_w, ms%mass_flux_y_layer, this%vhtr)
      end if
      ! Meridional half of the shared pair: h⁻ is the post-zonal, post-halo h*.
      if (do_adv) call drain_copy_3d(nx, ny, nz, ms%h_layer, this%h_pair_prev%data)
      if (h_min_use > 0.0_wp) then
         call continuity_apply_meridional(grid, metrics, ms, dt, h_min=h_min_use, second=second)
      else
         call continuity_apply_meridional(grid, metrics, ms, dt, second=second)
      end if
      if (do_adv) then
         if (present(bc)) then
            call tracer_advect_meridional(grid, metrics, this, ms, dt, this%h_pair_prev%data, bc=bc, &
                                          h_floor=h_min_use, provisional=prov, drains=two_states)
         else
            call tracer_advect_meridional(grid, metrics, this, ms, dt, this%h_pair_prev%data, &
                                          h_floor=h_min_use, provisional=prov, drains=two_states)
         end if
      end if
   end subroutine split_meridional_advance

   subroutine split_mid_refresh(grid, ms, do_adv, per_x, per_y, bc)
      !! Ghosts of the thickness (and of the tracers, if they moved) between the two halves of
      !! `continuity_tracer_step_split`.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      logical, intent(in) :: do_adv
         !! The first half moved the tracers too
      logical, intent(in) :: per_x, per_y
         !! Axes that wrap locally
      type(ocean_bc_state_t), intent(in), optional :: bc

      integer :: it, nx, ny, nz, nx_phys, ny_phys, nghost

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nx_phys = grid%nx_phys
      ny_phys = grid%ny_phys
      nghost = grid%nghost

      ! Mid-Lie-split MPI seam exchange: the meridional reconstruction reads h
      ! ghost columns that the neighbour rank's zonal apply has updated, so they
      ! must be re-exchanged here (otherwise an x-rank seam leaks global mass).
      ! Single-rank non-periodic is a no-op, single-rank periodic wraps locally.
      ! Must run BEFORE the periodic wrap below, so both see the same post-zonal
      ! state.
      !
      ! Its time is also inside the caller's `ocean_continuity` region: the comms
      ! share is a known, accepted double-attribution.
      call profiler_start("ocean_comms_ml")
      ! h + every tracer in one batched exchange (bitwise the per-field loop).  A windowed
      ! (ACCUMULATE / NONE) stage moved h only: c and its ghost copies are untouched, so only h
      ! is refreshed.
      if (do_adv) then
         call ocean_halo_exchange_centre_tracers(ms, nz, include_h=.true.)
      else
         call ocean_halo_centre(ms%h_layer, nz)
      end if
      call profiler_stop("ocean_comms_ml")

      ! Mid-Lie-split ghost wrap (design §1.5): re-wrap h_layer (and
      ! tracers) after the zonal apply so the meridional reconstruction
      ! reads current ghost values.  Both per_x and per_y checked: even
      ! for periodic-x only, per_y ghosts can inherit stale values
      ! accumulated under the zonal update.  Two cheap DC kernels, no
      ! correctness traps.
      if (per_x .or. per_y) then
         ! Batched async wrap (queue 1): h_layer + every tracer issued without
         ! per-call sync, then synced ONCE below — pipelines the tiny ghost-slab
         ! launches (otherwise launch-latency-bound).  Wait before the fold,
         ! which reads these wrapped ghosts.
         call ocean_periodic_wrap_centre_3d(ms%h_layer, nx, ny, nz, &
                                            nx_phys, ny_phys, nghost, per_x, per_y, no_wait=.true.)
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               if (.not. allocated(ms%tracers(it)%c)) cycle
               call ocean_periodic_wrap_centre_3d(ms%tracers(it)%c, nx, ny, nz, &
                                                  nx_phys, ny_phys, nghost, per_x, per_y, no_wait=.true.)
            end do
         end if
         !$acc wait(1)
      end if
      ! Mid-Lie-split north fold (Appendix A): re-fold the centre fields
      ! (h_layer + tracers) AFTER the periodic wrap so the meridional
      ! reconstruction reads fold-consistent north ghosts.  No-op when not
      ! folding.
      if (present(bc)) call ocean_fold_wrap_centre_3d_state(grid, bc, ms)
   end subroutine split_mid_refresh

   subroutine split_meridional_flux(grid, metrics, this, ms, dt, vhbt, bc, mle, do_mle_fold, fold_wall, &
                                    visc_rem_v, v_cor)
      !! Meridional half of the flux fill of `continuity_tracer_step_split`:
      !! resolved flux from the current `h_layer, v`, Fox-Kemper fold, wall
      !! closure.  Host-side sequence only, no kernel of its own.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      ! assumed-shape-ok: pure passthroughs to `continuity_meridional_flux`.
      real(wp), intent(in), optional :: vhbt(:, :)
      type(ocean_bc_state_t), intent(in), optional :: bc
      type(ocean_mle_t), intent(in), optional :: mle
      logical, intent(in) :: do_mle_fold, fold_wall
      ! assumed-shape-ok: pure passthroughs.
      real(wp), intent(in), optional :: visc_rem_v(:, :, :)
      real(wp), intent(inout), optional :: v_cor(:, :, :)

      integer :: bc_s_tag, bc_n_tag

      if (present(vhbt) .and. present(bc)) then
         call continuity_meridional_flux(grid, metrics, this, ms, dt, vhbt=vhbt, bc=bc, &
                                         visc_rem=visc_rem_v, v_cor=v_cor)
      else if (present(vhbt)) then
         call continuity_meridional_flux(grid, metrics, this, ms, dt, vhbt=vhbt, &
                                         visc_rem=visc_rem_v, v_cor=v_cor)
      else if (present(bc)) then
         call continuity_meridional_flux(grid, metrics, this, ms, dt, bc=bc)
      else
         call continuity_meridional_flux(grid, metrics, this, ms, dt)
      end if
      ! FK MLE fold (B5): add vhml into the meridional mass flux.
      ! Same thermo-cadence / dynamics-fold limitation as the zonal fold above.
      if (present(mle) .and. do_mle_fold) then
         call mle_fold_y(mle, ms%mass_flux_y_layer, grid%nx_total, grid%ny_total + 1, ms%nz_ml)
      end if
      ! No-normal-flow wall closure for the meridional bolus fold (see the
      ! zonal block above for the rationale).
      if (fold_wall) then
         ! MPI seams are not walls (see the zonal twin above).
         bc_s_tag = OBC_WALL
         bc_n_tag = OBC_WALL
         if (present(bc)) then
            bc_s_tag = ocean_bc_outer_face_tag(bc%south%bc_type)
            bc_n_tag = ocean_bc_outer_face_tag(bc%north%bc_type)
            if (.not. bc%has_south) bc_s_tag = OBC_PERIODIC
            if (.not. bc%has_north) bc_n_tag = OBC_PERIODIC
         end if
         call ctss_wall_y_impl(grid%nx_total, grid%ny_total, ms%nz_ml, grid%nghost, grid%ny_phys, &
                               bc_s_tag, bc_n_tag, ms%mass_flux_y_layer)
      end if
   end subroutine split_meridional_flux

   pure subroutine ctss_wall_x_impl(nx, ny, nz, nghost, nx_phys, bc_w_tag, bc_e_tag, mass_flux_x_layer)
      !! Flat explicit-shape impl of `continuity_tracer_step_split`: re-close the east-face
      !! physical walls after the MLE fold.  Indexing `ms%` made ifx re-map it every launch.
      integer, intent(in) :: nx, ny, nz, nghost, nx_phys, bc_w_tag, bc_e_tag
      real(wp), intent(inout) :: mass_flux_x_layer(nx + 1, ny, nz)
      integer :: jj, kk

      do concurrent(kk=1:nz, jj=1:ny)
         if (bc_w_tag == OBC_WALL) mass_flux_x_layer(nghost + 1, jj, kk) = 0.0_wp
         if (bc_e_tag == OBC_WALL) mass_flux_x_layer(nghost + nx_phys + 1, jj, kk) = 0.0_wp
      end do
   end subroutine ctss_wall_x_impl

   pure subroutine ctss_wall_y_impl(nx, ny, nz, nghost, ny_phys, bc_s_tag, bc_n_tag, mass_flux_y_layer)
      !! Flat explicit-shape impl of `continuity_tracer_step_split`: re-close the north-face
      !! physical walls after the MLE fold.  Indexing `ms%` made ifx re-map it every launch.
      integer, intent(in) :: nx, ny, nz, nghost, ny_phys, bc_s_tag, bc_n_tag
      real(wp), intent(inout) :: mass_flux_y_layer(nx, ny + 1, nz)
      integer :: ii, kk

      do concurrent(kk=1:nz, ii=1:nx)
         if (bc_s_tag == OBC_WALL) mass_flux_y_layer(ii, nghost + 1, kk) = 0.0_wp
         if (bc_n_tag == OBC_WALL) mass_flux_y_layer(ii, nghost + ny_phys + 1, kk) = 0.0_wp
      end do
   end subroutine ctss_wall_y_impl

   subroutine continuity_gm_apply(grid, metrics, this, ms, gm, dt, budget_w, tracer_mode, bc, &
                                  set_flux_h)
      !! Gent-McWilliams thickness diffusion as its own sequential operator: moves
      !! `h_layer` and every tracer by the bolus transport `gm%uhD`/`gm%vhD` from
      !! `gm_compute_transports`.  Every-step tracers are advected by the PPM
      !! kernels, interleaved with the thickness applies (CWC); windowed tracers
      !! get `uhD·dt` added to the window accumulator `uhtr`/`vhtr`.  `uhD` is
      !! capped so no layer drops below `min(h, H_VANISHED)`, and it is zeroed on
      !! every physical edge that is not periodic or a fold (walls, sponges, OBC).
      !! `budget_w` is `1/ocean_budget_stage_weight`; `set_flux_h` keeps the
      !! divergence in `flux_h_layer` for `eulerian_z`.  No-op when GM is disabled.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_gm_t), intent(inout) :: gm
         !! `uhD`/`vhD` (inout: the edge closure and the fold-line
         !! projection are applied to them in place).
      real(wp), intent(in) :: dt
         !! The step the transports were capped for (s).
      real(wp), intent(in) :: budget_w
         !! Budget bookkeeping weight (see above).
      integer, intent(in) :: tracer_mode
         !! `TR_MODE_ADVECT` or `TR_MODE_ACCUMULATE`.
      type(ocean_bc_state_t), intent(in), optional :: bc
         !! Edge tags (absent ⇒ every edge a wall).
      logical, intent(in), optional :: set_flux_h
         !! Leave the bolus divergence in `ms%flux_h_layer` (eulerian_z).

      integer :: nx, ny, nz, nx_phys, ny_phys, nghost, it
      integer :: tag_w, tag_e, tag_s, tag_n
      logical :: keep_w, keep_e, keep_s, keep_n, per_x, per_y, want_flux_h

      if (.not. gm%is_init) return
      if (.not. gm%enable) return
      if (.not. allocated(gm%uhD)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nx_phys = grid%nx_phys
      ny_phys = grid%ny_phys
      nghost = grid%nghost
      want_flux_h = .false.
      if (present(set_flux_h)) want_flux_h = set_flux_h

      ! ---- Edge closure (MOM6 OBCmaskCu/Cv): keep only periodic / fold
      ! edges and MPI seams.
      tag_w = OBC_WALL
      tag_e = OBC_WALL
      tag_s = OBC_WALL
      tag_n = OBC_WALL
      per_x = .false.
      per_y = .false.
      if (present(bc)) then
         tag_w = ocean_bc_outer_face_tag(bc%west%bc_type)
         tag_e = ocean_bc_outer_face_tag(bc%east%bc_type)
         tag_s = ocean_bc_outer_face_tag(bc%south%bc_type)
         tag_n = ocean_bc_outer_face_tag(bc%north%bc_type)
         if (.not. bc%has_west) tag_w = OBC_PERIODIC
         if (.not. bc%has_east) tag_e = OBC_PERIODIC
         if (.not. bc%has_south) tag_s = OBC_PERIODIC
         if (.not. bc%has_north) tag_n = OBC_PERIODIC
         per_x = bc%periodic_x .and. .not. ocean_halo_is_decomposed_x()
         per_y = bc%periodic_y .and. .not. ocean_halo_is_decomposed_y()
      end if
      keep_w = tag_w == OBC_PERIODIC .or. tag_w == OBC_TRIPOLAR_FOLD
      keep_e = tag_e == OBC_PERIODIC .or. tag_e == OBC_TRIPOLAR_FOLD
      keep_s = tag_s == OBC_PERIODIC .or. tag_s == OBC_TRIPOLAR_FOLD
      keep_n = tag_n == OBC_PERIODIC .or. tag_n == OBC_TRIPOLAR_FOLD
      call cgm_edge_impl(nx, ny, nz, nghost, nx_phys, ny_phys, keep_w, keep_e, keep_s, keep_n, &
                         gm%uhD, gm%vhD)
      ! Tripolar fold-line projection (see `continuity_tracer_step_split`):
      ! the duplicated fold-line face must carry ONE antisymmetric flux so
      ! what leaves (i,nj) north is exactly what enters (ni+1-i,nj).
      if (present(bc)) then
         if (bc%north_fold) call ocean_fold_north_v_face(gm%vhD, nx, ny + 1, nz, &
                                                         nx_phys, ny_phys, nghost)
      end if

      ! ---- First half: h^n -> h* and the tracers with it (x, or y with `y_first`).
      if (tracer_mode == TR_MODE_ACCUMULATE) call tracer_window_latch(this, ms, nx, ny, nz, .false.)
      if (this%y_first) then
         call y_half()
      else
         call x_half()
      end if

      ! ---- Mid-split seam refresh (the second half reads h / tracer
      ! ghosts the neighbour's first half just moved) — the same three steps as
      ! `continuity_tracer_step_split`.
      call profiler_start("ocean_comms_ml")
      ! h + every tracer in one batched exchange (bitwise the per-field loop).  A windowed
      ! (ACCUMULATE) GM pass moved h only: c and its ghost copies are untouched, so only h
      ! is refreshed.
      if (tracer_mode /= TR_MODE_ACCUMULATE) then
         call ocean_halo_exchange_centre_tracers(ms, nz, include_h=.true.)
      else
         call ocean_halo_centre(ms%h_layer, nz)
      end if
      call profiler_stop("ocean_comms_ml")
      if (per_x .or. per_y) then
         call ocean_periodic_wrap_centre_3d(ms%h_layer, nx, ny, nz, &
                                            nx_phys, ny_phys, nghost, per_x, per_y, no_wait=.true.)
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               if (.not. allocated(ms%tracers(it)%c)) cycle
               call ocean_periodic_wrap_centre_3d(ms%tracers(it)%c, nx, ny, nz, &
                                                  nx_phys, ny_phys, nghost, per_x, per_y, no_wait=.true.)
            end do
         end if
         !$acc wait(1)
      end if
      if (present(bc)) call ocean_fold_wrap_centre_3d_state(grid, bc, ms)

      ! ---- Second half: h* -> h^{n+1}.
      if (this%y_first) then
         call x_half()
      else
         call y_half()
      end if
      if (want_flux_h) then
         call cgm_fh_x_impl(nx, ny, nz, gm%uhD, metrics%iareaT, ms%flux_h_layer)
         call cgm_fh_y_impl(nx, ny, nz, gm%vhD, metrics%iareaT, ms%flux_h_layer)
      end if

      ! ---- Windowed mode: re-weight the held concentration onto the new h
      ! (the same hold `continuity_tracer_step_split` keeps per stage), with
      ! the post-average budget weight.
      if (tracer_mode == TR_MODE_ACCUMULATE) then
         call tracer_window_hold(this, ms, nx, ny, nz, budget_w)
      end if

   contains

      subroutine x_half()
         !! The x transport: tracers at the thickness it starts from, then that thickness moved.
         if (tracer_mode == TR_MODE_ACCUMULATE) then
            call cgm_acc_x_impl(nx, ny, nz, dt, gm%uhD, this%uhtr)
         else
            ! Shared `h⁻ → h⁺` pair: snapshot h⁻, update h, advect with the pair.
            call drain_copy_3d(nx, ny, nz, ms%h_layer, this%h_pair_prev%data)
         end if
         call cgm_h_x_impl(nx, ny, nz, dt, gm%uhD, metrics%iareaT, ms%h_layer)
         if (tracer_mode /= TR_MODE_ACCUMULATE) then
            call gm_tracer_advect_x(grid, metrics, this, ms, gm%uhD, dt, budget_w, &
                                    this%h_pair_prev%data)
         end if
      end subroutine x_half

      subroutine y_half()
         !! The y transport: tracers at the thickness it starts from, then that thickness moved.
         if (tracer_mode == TR_MODE_ACCUMULATE) then
            call cgm_acc_y_impl(nx, ny, nz, dt, gm%vhD, this%vhtr)
         else
            ! Shared `h⁻ → h⁺` pair: snapshot h⁻, update h, advect with the pair.
            call drain_copy_3d(nx, ny, nz, ms%h_layer, this%h_pair_prev%data)
         end if
         call cgm_h_y_impl(nx, ny, nz, dt, gm%vhD, metrics%iareaT, ms%h_layer)
         if (tracer_mode /= TR_MODE_ACCUMULATE) then
            call gm_tracer_advect_y(grid, metrics, this, ms, gm%vhD, dt, budget_w, &
                                    this%h_pair_prev%data)
         end if
      end subroutine y_half

   end subroutine continuity_gm_apply

   pure subroutine cgm_edge_impl(nx, ny, nz, nghost, nx_phys, ny_phys, keep_w, keep_e, keep_s, keep_n, uhD, vhD)
      !! Flat explicit-shape impl of `continuity_gm_apply`: close `uhD`/`vhD` on the non-periodic, non-fold edges.
      !! Indexing `gm%`/`ms%`/`this%`/`metrics%` made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz, nghost, nx_phys, ny_phys
      logical, intent(in) :: keep_w, keep_e, keep_s, keep_n
      real(wp), intent(inout) :: uhD(nx + 1, ny, nz), vhD(nx, ny + 1, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny)
         if (.not. keep_w) uhD(nghost + 1, j, k) = 0.0_wp
         if (.not. keep_e) uhD(nghost + nx_phys + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, i=1:nx)
         if (.not. keep_s) vhD(i, nghost + 1, k) = 0.0_wp
         if (.not. keep_n) vhD(i, nghost + ny_phys + 1, k) = 0.0_wp
      end do
   end subroutine cgm_edge_impl

   pure subroutine cgm_acc_x_impl(nx, ny, nz, dt, uhD, uhtr)
      !! Flat explicit-shape impl of `continuity_gm_apply`: add `uhD·dt` to the window accumulator `uhtr`.
      !! Indexing `gm%`/`ms%`/`this%`/`metrics%` made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: uhD(nx + 1, ny, nz)
      real(wp), intent(inout) :: uhtr(nx + 1, ny, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1)
         uhtr(i, j, k) = uhtr(i, j, k) + uhD(i, j, k)*dt
      end do
   end subroutine cgm_acc_x_impl

   pure subroutine cgm_h_x_impl(nx, ny, nz, dt, uhD, iareaT, h_layer)
      !! Flat explicit-shape impl of `continuity_gm_apply`: the x-half thickness update.
      !! Indexing `gm%`/`ms%`/`this%`/`metrics%` made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: uhD(nx + 1, ny, nz)
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(inout) :: h_layer(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: div

      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div)
         div = (uhD(i + 1, j, k) - uhD(i, j, k))*iareaT(i, j)
         h_layer(i, j, k) = h_layer(i, j, k) - dt*div
      end do
   end subroutine cgm_h_x_impl

   pure subroutine cgm_fh_x_impl(nx, ny, nz, uhD, iareaT, flux_h_layer)
      !! Flat explicit-shape impl of `continuity_gm_apply`: the x-half bolus divergence (`set_flux_h`).
      !! Indexing `gm%`/`ms%`/`this%`/`metrics%` made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: uhD(nx + 1, ny, nz)
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(inout) :: flux_h_layer(nx, ny, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         flux_h_layer(i, j, k) = (uhD(i + 1, j, k) - uhD(i, j, k))*iareaT(i, j)
      end do
   end subroutine cgm_fh_x_impl

   pure subroutine cgm_acc_y_impl(nx, ny, nz, dt, vhD, vhtr)
      !! Flat explicit-shape impl of `continuity_gm_apply`: add `vhD·dt` to the window accumulator `vhtr`.
      !! Indexing `gm%`/`ms%`/`this%`/`metrics%` made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: vhD(nx, ny + 1, nz)
      real(wp), intent(inout) :: vhtr(nx, ny + 1, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx)
         vhtr(i, j, k) = vhtr(i, j, k) + vhD(i, j, k)*dt
      end do
   end subroutine cgm_acc_y_impl

   pure subroutine cgm_h_y_impl(nx, ny, nz, dt, vhD, iareaT, h_layer)
      !! Flat explicit-shape impl of `continuity_gm_apply`: the y-half thickness update.
      !! Indexing `gm%`/`ms%`/`this%`/`metrics%` made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: vhD(nx, ny + 1, nz)
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(inout) :: h_layer(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: div

      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div)
         div = (vhD(i, j + 1, k) - vhD(i, j, k))*iareaT(i, j)
         h_layer(i, j, k) = h_layer(i, j, k) - dt*div
      end do
   end subroutine cgm_h_y_impl

   pure subroutine cgm_fh_y_impl(nx, ny, nz, vhD, iareaT, flux_h_layer)
      !! Flat explicit-shape impl of `continuity_gm_apply`: add the y-half bolus divergence (`set_flux_h`).
      !! Indexing `gm%`/`ms%`/`this%`/`metrics%` made ifx re-map the parents every launch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: vhD(nx, ny + 1, nz)
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(inout) :: flux_h_layer(nx, ny, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         flux_h_layer(i, j, k) = flux_h_layer(i, j, k) + &
                                 (vhD(i, j + 1, k) - vhD(i, j, k))*iareaT(i, j)
      end do
   end subroutine cgm_fh_y_impl

   pure subroutine gm_tracer_advect_x(grid, metrics, this, ms, uflux, dt, budget_w, h_before)
      !! Zonal PPM tracer advection of every horizontally-advected tracer by
      !! the GM bolus flux `uflux` (the resolved path's own kernel,
      !! `tracer_advect_zonal_one_impl`; heat/salt budgets weighted by
      !! `budget_w`).  No OBC ghost override: `continuity_gm_apply` has
      !! closed every non-periodic edge face.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: uflux(grid%nx_total + 1, grid%ny_total, ms%nz_ml)
         !! GM zonal bolus transport (m^3/s).
      real(wp), intent(in) :: dt, budget_w
      real(wp), intent(in) :: h_before(grid%nx_total, grid%ny_total, ms%nz_ml)
         !! Layer thickness before this direction's continuity update (`h⁻`).
      integer :: it
      if (.not. allocated(ms%tracers)) return
      do it = 1, size(ms%tracers)
         if (.not. ms%tracers(it)%do_horizontal_advection) cycle
         select case (ms%tracers(it)%budget_id)
         case (TRACER_BUDGET_HEAT)
            call tracer_advect_zonal_one_impl(grid%nx_total, grid%ny_total, ms%nz_ml, &
                                              dt, metrics%iareaT, metrics%wet_T, h_before, &
                                              ms%tracers(it)%c, uflux, &
                                              this%h_face_left_x%data, this%h_face_right_x%data, &
                                              budget_adv=ms%heat_budget_horiz_adv, budget_w=budget_w, h3=this%tracer_h3)
         case (TRACER_BUDGET_SALT)
            call tracer_advect_zonal_one_impl(grid%nx_total, grid%ny_total, ms%nz_ml, &
                                              dt, metrics%iareaT, metrics%wet_T, h_before, &
                                              ms%tracers(it)%c, uflux, &
                                              this%h_face_left_x%data, this%h_face_right_x%data, &
                                              budget_adv=ms%salt_budget_horiz_adv, budget_w=budget_w, h3=this%tracer_h3)
         case default
            call tracer_advect_zonal_one_impl(grid%nx_total, grid%ny_total, ms%nz_ml, &
                                              dt, metrics%iareaT, metrics%wet_T, h_before, &
                                              ms%tracers(it)%c, uflux, &
                                              this%h_face_left_x%data, this%h_face_right_x%data, h3=this%tracer_h3)
         end select
      end do
   end subroutine gm_tracer_advect_x

   pure subroutine gm_tracer_advect_y(grid, metrics, this, ms, vflux, dt, budget_w, h_before)
      !! Meridional twin of `gm_tracer_advect_x`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: vflux(grid%nx_total, grid%ny_total + 1, ms%nz_ml)
         !! GM meridional bolus transport (m^3/s).
      real(wp), intent(in) :: dt, budget_w
      real(wp), intent(in) :: h_before(grid%nx_total, grid%ny_total, ms%nz_ml)
         !! Layer thickness before this direction's continuity update (`h⁻`).
      integer :: it
      if (.not. allocated(ms%tracers)) return
      do it = 1, size(ms%tracers)
         if (.not. ms%tracers(it)%do_horizontal_advection) cycle
         select case (ms%tracers(it)%budget_id)
         case (TRACER_BUDGET_HEAT)
            call tracer_advect_meridional_one_impl(grid%nx_total, grid%ny_total, ms%nz_ml, &
                                                   dt, metrics%iareaT, metrics%wet_T, h_before, &
                                                   ms%tracers(it)%c, vflux, &
                                                   this%h_face_left_y%data, this%h_face_right_y%data, &
                                                   budget_adv=ms%heat_budget_horiz_adv, budget_w=budget_w, h3=this%tracer_h3)
         case (TRACER_BUDGET_SALT)
            call tracer_advect_meridional_one_impl(grid%nx_total, grid%ny_total, ms%nz_ml, &
                                                   dt, metrics%iareaT, metrics%wet_T, h_before, &
                                                   ms%tracers(it)%c, vflux, &
                                                   this%h_face_left_y%data, this%h_face_right_y%data, &
                                                   budget_adv=ms%salt_budget_horiz_adv, budget_w=budget_w, h3=this%tracer_h3)
         case default
            call tracer_advect_meridional_one_impl(grid%nx_total, grid%ny_total, ms%nz_ml, &
                                                   dt, metrics%iareaT, metrics%wet_T, h_before, &
                                                   ms%tracers(it)%c, vflux, &
                                                   this%h_face_left_y%data, this%h_face_right_y%data, h3=this%tracer_h3)
         end select
      end do
   end subroutine gm_tracer_advect_y

   subroutine pd_limit_zonal_impl(nx, ny, nz, dt, h_lim, iareaT, h_layer, &
                                  mass_flux_x, theta, n_limited, u_cor)
      !! Positive-definite per-donor outflux limiter, zonal (x) pass.  Scales east
      !! face fluxes DOWN (never up, so no mass is created) so `h_layer >= h_lim`
      !! after `continuity_apply_zonal`: per-cell `θ = min(1, avail/demand)`
      !! (`demand = dt·outflow·iareaT`, `avail = max(h - h_lim, 0)`, over ghosts too),
      !! then each interior face takes its upwind donor's `θ`, which alone bounds the
      !! outflow by `avail`.  Seam faces get the same `θ` on both ranks.
      !! `n_limited` counts scaled faces (`reduce(+:)`, not `sum()`, which reads a
      !! stale host shadow under mem:separate).  Optional `u_cor` is rescaled by
      !! `th_face` to keep flux and velocity matched (unfixed: late CFL blow-up).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt, h_lim
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(inout) :: mass_flux_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: theta(nx, ny, nz)
      integer, intent(inout) :: n_limited
      real(wp), intent(inout), optional :: u_cor(nx + 1, ny, nz)
         !! MOM6 `u_cor` capture (transport-matched velocity); when present,
         !! re-scaled by the SAME per-face θ as `mass_flux_x` so it stays
         !! consistent with the limited flux the mom6-scheme corrector reads.

      integer :: i, j, k, n_lim
      real(wp) :: out_e, out_w, outflow, demand, avail, th_face
      logical :: do_ucor

      do_ucor = present(u_cor)

      do concurrent(k=1:nz, j=1:ny, i=1:nx) &
         local(out_e, out_w, outflow, demand, avail)
         out_e = max(mass_flux_x(i + 1, j, k), 0.0_wp)
         out_w = max(-mass_flux_x(i, j, k), 0.0_wp)
         outflow = out_e + out_w
         demand = dt*outflow*iareaT(i, j)
         avail = max(h_layer(i, j, k) - h_lim, 0.0_wp)
         theta(i, j, k) = merge(avail/max(demand, H_DIV_EPS), 1.0_wp, demand > avail)
      end do

      ! v1.1: re-match u_cor to the limited flux, reading the UNSCALED-flux
      ! donor sign (runs before the mass-flux sweep below).  Host-flag-guarded
      ! do concurrent = the renorm's proven optional-device-array pattern.
      if (do_ucor) then
         do concurrent(k=1:nz, j=1:ny, i=2:nx) local(th_face)
            if (mass_flux_x(i, j, k) >= 0.0_wp) then
               th_face = theta(i - 1, j, k)
            else
               th_face = theta(i, j, k)
            end if
            u_cor(i, j, k) = u_cor(i, j, k)*th_face
         end do
      end if

      n_lim = 0
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(th_face) reduce(+:n_lim)
         if (mass_flux_x(i, j, k) >= 0.0_wp) then
            th_face = theta(i - 1, j, k)
         else
            th_face = theta(i, j, k)
         end if
         if (th_face < 1.0_wp .and. mass_flux_x(i, j, k) /= 0.0_wp) n_lim = n_lim + 1
         mass_flux_x(i, j, k) = mass_flux_x(i, j, k)*th_face
      end do
      n_limited = n_limited + n_lim
   end subroutine pd_limit_zonal_impl

   subroutine pd_limit_meridional_impl(nx, ny, nz, dt, h_lim, iareaT, h_layer, &
                                       mass_flux_y, theta, n_limited, v_cor)
      !! Positive-definite outflux limiter, meridional (y) pass: the twin of
      !! `pd_limit_zonal_impl`, reading the post-zonal `h_layer` (= h*) and scaling
      !! `mass_flux_y` so `h_layer >= h_lim` after `continuity_apply_meridional`.
      !! Optional `v_cor` is rescaled with the same per-face `θ` as the zonal twin.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt, h_lim
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(inout) :: mass_flux_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: theta(nx, ny, nz)
      integer, intent(inout) :: n_limited
      real(wp), intent(inout), optional :: v_cor(nx, ny + 1, nz)
         !! MOM6 `v_cor` capture; when present, re-scaled by the SAME per-face θ
         !! as `mass_flux_y` so it stays consistent with the limited flux the
         !! mom6-scheme corrector reads.

      integer :: i, j, k, n_lim
      real(wp) :: out_n, out_s, outflow, demand, avail, th_face
      logical :: do_vcor

      do_vcor = present(v_cor)

      do concurrent(k=1:nz, j=1:ny, i=1:nx) &
         local(out_n, out_s, outflow, demand, avail)
         out_n = max(mass_flux_y(i, j + 1, k), 0.0_wp)
         out_s = max(-mass_flux_y(i, j, k), 0.0_wp)
         outflow = out_n + out_s
         demand = dt*outflow*iareaT(i, j)
         avail = max(h_layer(i, j, k) - h_lim, 0.0_wp)
         theta(i, j, k) = merge(avail/max(demand, H_DIV_EPS), 1.0_wp, demand > avail)
      end do

      ! v1.1: re-match v_cor to the limited flux (UNSCALED-flux donor sign),
      ! before the mass-flux sweep.  See the zonal twin.
      if (do_vcor) then
         do concurrent(k=1:nz, j=2:ny, i=1:nx) local(th_face)
            if (mass_flux_y(i, j, k) >= 0.0_wp) then
               th_face = theta(i, j - 1, k)
            else
               th_face = theta(i, j, k)
            end if
            v_cor(i, j, k) = v_cor(i, j, k)*th_face
         end do
      end if

      n_lim = 0
      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(th_face) reduce(+:n_lim)
         if (mass_flux_y(i, j, k) >= 0.0_wp) then
            th_face = theta(i, j - 1, k)
         else
            th_face = theta(i, j, k)
         end if
         if (th_face < 1.0_wp .and. mass_flux_y(i, j, k) /= 0.0_wp) n_lim = n_lim + 1
         mass_flux_y(i, j, k) = mass_flux_y(i, j, k)*th_face
      end do
      n_limited = n_limited + n_lim
   end subroutine pd_limit_meridional_impl

   pure subroutine accumulate_flux_x(nx_face, ny, nz, dt, wgt, mass_flux_x, uhtr)
      !! Accumulate one stage's zonal mass flux into the windowed
      !! accumulator: `uhtr += wgt·mass_flux_x·dt`.  `wgt` is the scheme's
      !! step-mean weight: 0.5 per `ssp_rk2` stage (the two-stage average),
      !! 1.0 for the single `pred_corr` corrector.  `mass_flux_x` is already
      !! area-weighted (m³/s = u·h_face·dy_cu); the product is m³.
      integer, intent(in) :: nx_face, ny, nz
      real(wp), intent(in) :: dt, wgt
      real(wp), intent(in) :: mass_flux_x(nx_face, ny, nz)
      real(wp), intent(inout) :: uhtr(nx_face, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx_face)
         uhtr(i, j, k) = uhtr(i, j, k) + wgt*mass_flux_x(i, j, k)*dt
      end do
   end subroutine accumulate_flux_x

   pure subroutine accumulate_flux_y(nx, ny_face, nz, dt, wgt, mass_flux_y, vhtr)
      !! Meridional analogue of `accumulate_flux_x`.
      integer, intent(in) :: nx, ny_face, nz
      real(wp), intent(in) :: dt, wgt
      real(wp), intent(in) :: mass_flux_y(nx, ny_face, nz)
      real(wp), intent(inout) :: vhtr(nx, ny_face, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx)
         vhtr(i, j, k) = vhtr(i, j, k) + wgt*mass_flux_y(i, j, k)*dt
      end do
   end subroutine accumulate_flux_y

   pure subroutine tracer_advect_zonal_one_impl(nx, ny, nz, dt, iareaT, wet_T, h_before, c, &
                                                mass_flux_x, &
                                                Tr_face_left_x, Tr_face_right_x, &
                                                budget_adv, budget_w, h3, h_floor, drains)
      !! Zonal half of `tracer_advect_one_impl`: PPM reconstruction, upwind pick
      !! into the tracer mass flux, forward-Euler update, x-direction only.
      !! Reads the input `h` for the Tr = c/h reconstruction; the flux inherits
      !! `dy_cu`, and the divergence closes with `iareaT`.  Land neighbours are
      !! mirror-T: a held land column's tracer is reflected to the local cell.
      !!
      !! Optional `budget_adv` accumulates the same divergence into a separate
      !! array; the prognostic `c` loop is unchanged, and the array is absent in
      !! the default path.  Used by the console salt/heat closure.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: h_before(nx, ny, nz)
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in) :: mass_flux_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: Tr_face_left_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: Tr_face_right_x(nx + 1, ny, nz)
      real(wp), intent(inout), optional :: budget_adv(nx, ny, nz)
         !! Per-cell accumulator for the horizontal-advection budget
         !! (same sign/units as c).  When present, the zonal-flux
         !! divergence is added (+=) here after the prognostic update.
         !! Absent ⇒ inert (byte-identical to the pre-feature build).
      real(wp), intent(in), optional :: budget_w
         !! Bookkeeping weight on the `budget_adv` increment (absent ⇒ 1,
         !! bit-identical).  A caller writing OUTSIDE an RK2 stage (the GM
         !! operator, after the stage average) passes the reciprocal of the
         !! console's per-step weight, `1/ocean_budget_stage_weight`.
      logical, intent(in), optional :: h3
         !! `.true.` selects the `ppm_h3` flux (see `ppm_h3_face_flux`).
         !! Absent or `.false.` ⇒ the PPM path below, textually unchanged.
      real(wp), intent(in), optional :: h_floor
         !! Angstrom floor (m) the paired continuity stored as `max(h⁺, h_floor)`.
         !! > 0 ⇒ where the floor binds the update divides by the floored
         !! thickness and dilutes c, so Sum(h·c) is unchanged by the floor
         !! (KEEP-CONTENT semantics; the injected water carries no tracer).
         !! Absent or 0 ⇒ the loop below is textually unchanged.

      logical, intent(in), optional :: drains
         !! `.true.`: a layer may lose most of itself in this update, so blend
         !! its edge values (`blend_drained_edges_x`).  Absent => skipped.

      integer :: i, j, k
      real(wp) :: div_m, div_f, h_new, hf
      logical :: use_h3
      real(wp) :: Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2
      real(wp) :: dh_m1, dh_0, dh_p1, Tr_left, Tr_right
      real(wp) :: mass_x, Tr_face, dt_b, hc, wm
      integer :: ic

      hf = 0.0_wp
      if (present(h_floor)) hf = h_floor
      use_h3 = .false.
      if (present(h3)) use_h3 = h3

      if (use_h3) then
         ! ppm_h3: Huynh 3rd-order edges, CW84 limiter, swept-volume flux.
         ! Interior faces need cells i-2..i+1; the two faces next to each
         ! wall fall back to the first-order upwind cell value.
         do concurrent(k=1:nz, j=1:ny, i=3:nx - 1) &
            local(Tr_m1, Tr_0, Tr_p1, mass_x, hc, wm, ic)
            mass_x = mass_flux_x(i, j, k)
            if (mass_x >= 0.0_wp) then
               ic = i - 1
            else
               ic = i
            end if
            hc = h_before(ic, j, k)
            Tr_0 = c(ic, j, k)
            Tr_m1 = ppm_mirror_h(c(ic - 1, j, k), Tr_0, wet_T(ic - 1, j))
            Tr_p1 = ppm_mirror_h(c(ic + 1, j, k), Tr_0, wet_T(ic + 1, j))
            wm = wet_T(ic - 1, j)*wet_T(ic, j)*wet_T(ic + 1, j)
            Tr_face_left_x(i, j, k) = ppm_h3_face_flux(Tr_m1, Tr_0, Tr_p1, wm, &
                                                       mass_x, abs(mass_x)*dt*iareaT(ic, j)/hc)
         end do
         ! Upwind faces next to each wall: 1:2 and nx:nx+1, disjoint from the
         ! interior 3:nx-1 (and together the whole 1:nx+1 when nx <= 3).
         do concurrent(k=1:nz, j=1:ny, i=1:min(2, nx + 1)) local(mass_x, ic)
            mass_x = mass_flux_x(i, j, k)
            if (mass_x >= 0.0_wp) then
               ic = i - 1
            else
               ic = i
            end if
            ic = max(1, min(nx, ic))
            Tr_face_left_x(i, j, k) = mass_x*(c(ic, j, k))
         end do
         do concurrent(k=1:nz, j=1:ny, i=max(3, nx):nx + 1) local(mass_x, ic)
            mass_x = mass_flux_x(i, j, k)
            if (mass_x >= 0.0_wp) then
               ic = i - 1
            else
               ic = i
            end if
            ic = max(1, min(nx, ic))
            Tr_face_left_x(i, j, k) = mass_x*(c(ic, j, k))
         end do
      else
         do concurrent(k=1:nz, j=1:ny, i=3:nx - 2) &
            local(Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2, &
                  dh_m1, dh_0, dh_p1, Tr_left, Tr_right)
            Tr_0 = c(i, j, k)
            Tr_m1 = ppm_mirror_h(c(i - 1, j, k), Tr_0, wet_T(i - 1, j))
            Tr_p1 = ppm_mirror_h(c(i + 1, j, k), Tr_0, wet_T(i + 1, j))
            Tr_m2 = ppm_mirror_h(c(i - 2, j, k), Tr_m1, wet_T(i - 2, j))
            Tr_p2 = ppm_mirror_h(c(i + 2, j, k), Tr_p1, wet_T(i + 2, j))
            call ppm_limited_slope(Tr_m2, Tr_m1, Tr_0, dh_m1)
            call ppm_limited_slope(Tr_m1, Tr_0, Tr_p1, dh_0)
            call ppm_limited_slope(Tr_0, Tr_p1, Tr_p2, dh_p1)
            dh_0 = dh_0*wet_T(i - 1, j)*wet_T(i, j)*wet_T(i + 1, j)
            Tr_left = 0.5_wp*(Tr_m1 + Tr_0) - (dh_0 - dh_m1)/6.0_wp
            Tr_right = 0.5_wp*(Tr_0 + Tr_p1) - (dh_p1 - dh_0)/6.0_wp
            call ppm_cell_limiter(Tr_0, Tr_left, Tr_right)
            Tr_face_right_x(i, j, k) = Tr_left
            Tr_face_left_x(i + 1, j, k) = Tr_right
         end do
         do concurrent(k=1:nz, j=1:ny)
            Tr_face_left_x(1, j, k) = c(1, j, k)
            Tr_face_right_x(1, j, k) = c(1, j, k)
            Tr_face_left_x(2, j, k) = c(1, j, k)
            Tr_face_right_x(2, j, k) = c(2, j, k)
            Tr_face_left_x(3, j, k) = c(2, j, k)
            Tr_face_right_x(3, j, k) = c(2, j, k)
            Tr_face_right_x(nx - 1, j, k) = c(nx - 1, j, k)
            Tr_face_left_x(nx, j, k) = c(nx - 1, j, k)
            Tr_face_right_x(nx, j, k) = c(nx, j, k)
            Tr_face_left_x(nx + 1, j, k) = c(nx, j, k)
            Tr_face_right_x(nx + 1, j, k) = c(nx, j, k)
         end do

         if (present(drains)) then
            if (drains) call blend_drained_edges_x(nx, ny, nz, dt, iareaT, h_before, c, mass_flux_x, &
                                                   Tr_face_left_x, Tr_face_right_x)
         end if

         do concurrent(k=1:nz, j=1:ny, i=1:nx + 1) local(mass_x, Tr_face)
            mass_x = mass_flux_x(i, j, k)
            if (mass_x >= 0.0_wp) then
               Tr_face = Tr_face_left_x(i, j, k)
            else
               Tr_face = Tr_face_right_x(i, j, k)
            end if
            Tr_face_left_x(i, j, k) = mass_x*Tr_face
         end do
      end if

      ! Concentration update, c+ = c + dt*(c*div(Phi) - div(F))/h+, algebraically
      ! (c h- - dt div F)/h+ with h+ = h- - dt div(Phi) (Griffies et al. 2020;
      ! Adcroft & Hallberg 2006).  h+ is the UNFLOORED thickness continuity
      ! computes from the same fluxes, so a uniform c is reproduced to round-off
      ! whatever h does; a layer left empty (h+ <= H_DIV_EPS) keeps its c.
      ! With an Angstrom floor (hf > 0) that binds, continuity STORES hf > h+:
      ! c is then formed against the stored hf, (h- c - dt div F)/hf, so the
      ! floor dilutes c and leaves the content h*c alone (no tracer is created
      ! with the injected water).  An overdrawn cell (h+ <= H_DIV_EPS) is not
      ! physical content: it keeps c, so the floor creates at most hf*c there.
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_m, div_f, h_new)
         div_m = (mass_flux_x(i + 1, j, k) - mass_flux_x(i, j, k))*iareaT(i, j)
         h_new = h_before(i, j, k) - dt*div_m
         if (hf > 0.0_wp .and. h_new > H_DIV_EPS .and. h_new < hf) then
            ! Angstrom floor binds: continuity stored hf, not h_new.  Divide by
            ! the stored thickness so h*c is unchanged by the floor.  Only for
            ! H_DIV_EPS < h_new < hf: an overdrawn cell (h_new <= H_DIV_EPS)
            ! is not physical content (c*h_new/hf would blow c up as h_new
            ! goes negative), so it falls through, c is kept (bounded), and the
            ! floor then creates at most hf*c per floored cell.
            div_f = (Tr_face_left_x(i + 1, j, k) - Tr_face_left_x(i, j, k))*iareaT(i, j)
            c(i, j, k) = c(i, j, k) + (c(i, j, k)*(h_before(i, j, k) - hf) - dt*div_f)/hf
         else if (h_new > H_DIV_EPS) then
            div_f = (Tr_face_left_x(i + 1, j, k) - Tr_face_left_x(i, j, k))*iareaT(i, j)
            c(i, j, k) = c(i, j, k) + dt*(c(i, j, k)*div_m - div_f)/h_new
         end if
      end do

      ! Budget accumulator: separate guarded loop so the prognostic update above
      ! is UNCHANGED (byte-identical when budget_adv is absent).  Mirrors the
      ! same divergence that was just applied to c — the console uses it to
      ! close the salt/heat conservation residual.
      if (present(budget_adv)) then
         dt_b = dt
         if (present(budget_w)) dt_b = dt*budget_w
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            budget_adv(i, j, k) = budget_adv(i, j, k) - dt_b* &
                                  (Tr_face_left_x(i + 1, j, k) - Tr_face_left_x(i, j, k))*iareaT(i, j)
         end do
      end if
   end subroutine tracer_advect_zonal_one_impl

   pure subroutine blend_drained_edges_x(nx, ny, nz, dt, iareaT, h_before, c, mass_flux_x, &
                                         Tr_face_left_x, Tr_face_right_x)
      !! Zonal edge values of a layer that loses most of itself in one update.
      !! The tracer flux carries the PPM edge value, so once an outflow fraction
      !! `a` has left, the rest holds `c - a/(1 - a)*(c_edge - c)`.  A limited
      !! profile keeps that inside its own range only up to `a = 1/3`; near
      !! `a = 1` it runs away.  Pull the edges towards the layer mean by
      !! `min(1, (1 - a)/(2 a))`: untouched up to 1/3, the mean at full drain.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: h_before(nx, ny, nz)
      real(wp), intent(in) :: c(nx, ny, nz)
      real(wp), intent(in) :: mass_flux_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: Tr_face_left_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: Tr_face_right_x(nx + 1, ny, nz)
      integer :: i, j, k
      real(wp) :: a, w

      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(a, w)
         a = dt*iareaT(i, j)*(max(mass_flux_x(i + 1, j, k), 0.0_wp) + max(-mass_flux_x(i, j, k), 0.0_wp))
         a = min(a/max(h_before(i, j, k), H_DIV_EPS), 1.0_wp)
         w = min(1.0_wp, (1.0_wp - a)/max(2.0_wp*a, H_DIV_EPS))
         if (w < 1.0_wp) then
            Tr_face_left_x(i + 1, j, k) = c(i, j, k) + w*(Tr_face_left_x(i + 1, j, k) - c(i, j, k))
            Tr_face_right_x(i, j, k) = c(i, j, k) + w*(Tr_face_right_x(i, j, k) - c(i, j, k))
         end if
      end do
   end subroutine blend_drained_edges_x

   pure subroutine tracer_advect_meridional_one_impl(nx, ny, nz, dt, iareaT, wet_T, h_before, c, &
                                                     mass_flux_y, &
                                                     Tr_face_left_y, Tr_face_right_y, &
                                                     budget_adv, budget_w, h3, h_floor, drains)
      !! Meridional half of `tracer_advect_one_impl`, the y-direction twin of the
      !! zonal impl.  In the split flow `h` is the post-zonal thickness, matching
      !! what `continuity_meridional_flux` used.  The divergence closes with
      !! `iareaT`; `mass_flux_y` carries `dx_cv`.  Land neighbours are mirror-T.
      !!
      !! Optional `budget_adv` accumulates `−dt·(Tr_face_left_y(i,j+1) −
      !! Tr_face_left_y(i,j))·iareaT`; absent means inert.  Called after the zonal
      !! impl, so the two directions compose via `+=`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: h_before(nx, ny, nz)
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in) :: mass_flux_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: Tr_face_left_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: Tr_face_right_y(nx, ny + 1, nz)
      real(wp), intent(inout), optional :: budget_adv(nx, ny, nz)
         !! Per-cell meridional-advection budget accumulator (PSU·m or
         !! °C·m per cell).  Added to the same array as the zonal half
         !! so the net entry covers both directions.  Absent ⇒ inert.
      real(wp), intent(in), optional :: budget_w
         !! Bookkeeping weight on the `budget_adv` increment; see the
         !! zonal impl.  Absent ⇒ 1, bit-identical.
      logical, intent(in), optional :: h3
         !! `.true.` selects the `ppm_h3` flux (see `ppm_h3_face_flux`).
         !! Absent or `.false.` ⇒ the PPM path below, textually unchanged.
      real(wp), intent(in), optional :: h_floor
         !! Angstrom floor (m) the paired continuity stored as `max(h⁺, h_floor)`.
         !! > 0 ⇒ where the floor binds the update divides by the floored
         !! thickness and dilutes c, so Sum(h·c) is unchanged by the floor
         !! (KEEP-CONTENT semantics; the injected water carries no tracer).
         !! Absent or 0 ⇒ the loop below is textually unchanged.

      logical, intent(in), optional :: drains
         !! `.true.`: a layer may lose most of itself in this update, so blend
         !! its edge values (`blend_drained_edges_y`).  Absent => skipped.

      integer :: i, j, k
      real(wp) :: div_m, div_f, h_new, hf
      logical :: use_h3
      real(wp) :: Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2
      real(wp) :: dh_m1, dh_0, dh_p1, Tr_left, Tr_right
      real(wp) :: mass_y, Tr_face, dt_b, hc, wm
      integer :: jc

      hf = 0.0_wp
      if (present(h_floor)) hf = h_floor
      use_h3 = .false.
      if (present(h3)) use_h3 = h3

      if (use_h3) then
         ! ppm_h3: see the zonal impl.
         do concurrent(k=1:nz, j=3:ny - 1, i=1:nx) &
            local(Tr_m1, Tr_0, Tr_p1, mass_y, hc, wm, jc)
            mass_y = mass_flux_y(i, j, k)
            if (mass_y >= 0.0_wp) then
               jc = j - 1
            else
               jc = j
            end if
            hc = h_before(i, jc, k)
            Tr_0 = c(i, jc, k)
            Tr_m1 = ppm_mirror_h(c(i, jc - 1, k), Tr_0, wet_T(i, jc - 1))
            Tr_p1 = ppm_mirror_h(c(i, jc + 1, k), Tr_0, wet_T(i, jc + 1))
            wm = wet_T(i, jc - 1)*wet_T(i, jc)*wet_T(i, jc + 1)
            Tr_face_left_y(i, j, k) = ppm_h3_face_flux(Tr_m1, Tr_0, Tr_p1, wm, &
                                                       mass_y, abs(mass_y)*dt*iareaT(i, jc)/hc)
         end do
         ! Upwind faces next to each wall: 1:2 and ny:ny+1 (see the zonal impl).
         do concurrent(k=1:nz, j=1:min(2, ny + 1), i=1:nx) local(mass_y, jc)
            mass_y = mass_flux_y(i, j, k)
            if (mass_y >= 0.0_wp) then
               jc = j - 1
            else
               jc = j
            end if
            jc = max(1, min(ny, jc))
            Tr_face_left_y(i, j, k) = mass_y*(c(i, jc, k))
         end do
         do concurrent(k=1:nz, j=max(3, ny):ny + 1, i=1:nx) local(mass_y, jc)
            mass_y = mass_flux_y(i, j, k)
            if (mass_y >= 0.0_wp) then
               jc = j - 1
            else
               jc = j
            end if
            jc = max(1, min(ny, jc))
            Tr_face_left_y(i, j, k) = mass_y*(c(i, jc, k))
         end do
      else
         do concurrent(k=1:nz, j=3:ny - 2, i=1:nx) &
            local(Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2, &
                  dh_m1, dh_0, dh_p1, Tr_left, Tr_right)
            Tr_0 = c(i, j, k)
            Tr_m1 = ppm_mirror_h(c(i, j - 1, k), Tr_0, wet_T(i, j - 1))
            Tr_p1 = ppm_mirror_h(c(i, j + 1, k), Tr_0, wet_T(i, j + 1))
            Tr_m2 = ppm_mirror_h(c(i, j - 2, k), Tr_m1, wet_T(i, j - 2))
            Tr_p2 = ppm_mirror_h(c(i, j + 2, k), Tr_p1, wet_T(i, j + 2))
            call ppm_limited_slope(Tr_m2, Tr_m1, Tr_0, dh_m1)
            call ppm_limited_slope(Tr_m1, Tr_0, Tr_p1, dh_0)
            call ppm_limited_slope(Tr_0, Tr_p1, Tr_p2, dh_p1)
            dh_0 = dh_0*wet_T(i, j - 1)*wet_T(i, j)*wet_T(i, j + 1)
            Tr_left = 0.5_wp*(Tr_m1 + Tr_0) - (dh_0 - dh_m1)/6.0_wp
            Tr_right = 0.5_wp*(Tr_0 + Tr_p1) - (dh_p1 - dh_0)/6.0_wp
            call ppm_cell_limiter(Tr_0, Tr_left, Tr_right)
            Tr_face_right_y(i, j, k) = Tr_left
            Tr_face_left_y(i, j + 1, k) = Tr_right
         end do
         do concurrent(k=1:nz, i=1:nx)
            Tr_face_left_y(i, 1, k) = c(i, 1, k)
            Tr_face_right_y(i, 1, k) = c(i, 1, k)
            Tr_face_left_y(i, 2, k) = c(i, 1, k)
            Tr_face_right_y(i, 2, k) = c(i, 2, k)
            Tr_face_left_y(i, 3, k) = c(i, 2, k)
            Tr_face_right_y(i, 3, k) = c(i, 2, k)
            Tr_face_right_y(i, ny - 1, k) = c(i, ny - 1, k)
            Tr_face_left_y(i, ny, k) = c(i, ny - 1, k)
            Tr_face_right_y(i, ny, k) = c(i, ny, k)
            Tr_face_left_y(i, ny + 1, k) = c(i, ny, k)
            Tr_face_right_y(i, ny + 1, k) = c(i, ny, k)
         end do

         if (present(drains)) then
            if (drains) call blend_drained_edges_y(nx, ny, nz, dt, iareaT, h_before, c, mass_flux_y, &
                                                   Tr_face_left_y, Tr_face_right_y)
         end if

         do concurrent(k=1:nz, j=1:ny + 1, i=1:nx) local(mass_y, Tr_face)
            mass_y = mass_flux_y(i, j, k)
            if (mass_y >= 0.0_wp) then
               Tr_face = Tr_face_left_y(i, j, k)
            else
               Tr_face = Tr_face_right_y(i, j, k)
            end if
            Tr_face_left_y(i, j, k) = mass_y*Tr_face
         end do
      end if

      ! Concentration update; see the zonal half.
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_m, div_f, h_new)
         div_m = (mass_flux_y(i, j + 1, k) - mass_flux_y(i, j, k))*iareaT(i, j)
         h_new = h_before(i, j, k) - dt*div_m
         if (hf > 0.0_wp .and. h_new > H_DIV_EPS .and. h_new < hf) then
            ! Angstrom floor binds: continuity stored hf, not h_new.  Divide by
            ! the stored thickness so h*c is unchanged by the floor.  Only for
            ! H_DIV_EPS < h_new < hf: an overdrawn cell (h_new <= H_DIV_EPS)
            ! is not physical content (c*h_new/hf would blow c up as h_new
            ! goes negative), so it falls through, c is kept (bounded), and the
            ! floor then creates at most hf*c per floored cell.
            div_f = (Tr_face_left_y(i, j + 1, k) - Tr_face_left_y(i, j, k))*iareaT(i, j)
            c(i, j, k) = c(i, j, k) + (c(i, j, k)*(h_before(i, j, k) - hf) - dt*div_f)/hf
         else if (h_new > H_DIV_EPS) then
            div_f = (Tr_face_left_y(i, j + 1, k) - Tr_face_left_y(i, j, k))*iareaT(i, j)
            c(i, j, k) = c(i, j, k) + dt*(c(i, j, k)*div_m - div_f)/h_new
         end if
      end do

      ! Budget accumulator: same guarded pattern as the zonal half.
      if (present(budget_adv)) then
         dt_b = dt
         if (present(budget_w)) dt_b = dt*budget_w
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            budget_adv(i, j, k) = budget_adv(i, j, k) - dt_b* &
                                  (Tr_face_left_y(i, j + 1, k) - Tr_face_left_y(i, j, k))*iareaT(i, j)
         end do
      end if
   end subroutine tracer_advect_meridional_one_impl

   pure subroutine blend_drained_edges_y(nx, ny, nz, dt, iareaT, h_before, c, mass_flux_y, &
                                         Tr_face_left_y, Tr_face_right_y)
      !! Meridional twin of `blend_drained_edges_x`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: h_before(nx, ny, nz)
      real(wp), intent(in) :: c(nx, ny, nz)
      real(wp), intent(in) :: mass_flux_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: Tr_face_left_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: Tr_face_right_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: a, w

      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(a, w)
         a = dt*iareaT(i, j)*(max(mass_flux_y(i, j + 1, k), 0.0_wp) + max(-mass_flux_y(i, j, k), 0.0_wp))
         a = min(a/max(h_before(i, j, k), H_DIV_EPS), 1.0_wp)
         w = min(1.0_wp, (1.0_wp - a)/max(2.0_wp*a, H_DIV_EPS))
         if (w < 1.0_wp) then
            Tr_face_left_y(i, j + 1, k) = c(i, j, k) + w*(Tr_face_left_y(i, j + 1, k) - c(i, j, k))
            Tr_face_right_y(i, j, k) = c(i, j, k) + w*(Tr_face_right_y(i, j, k) - c(i, j, k))
         end if
      end do
   end subroutine blend_drained_edges_y

   subroutine continuity_save_h_pair(this, ms)
      !! Snapshot `ms%h_layer` into `this%h_pair_prev` (the `h_before` of the
      !! `(h_before, h_after)` pair) BEFORE continuity writes `h_after`.  The
      !! unsplit reference path's analogue of the snapshot the split drivers
      !! take inline; call it between `continuity_compute_fluxes` and
      !! `continuity_apply_fluxes`.
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      call drain_copy_3d(size(ms%h_layer, 1), size(ms%h_layer, 2), ms%nz_ml, ms%h_layer, this%h_pair_prev%data)
   end subroutine continuity_save_h_pair

   subroutine tracer_advect(grid, metrics, this, ms, dt, h_before)
      !! **Test-only** (no production caller): unsplit 2-D tracer advection, the
      !! reference oracle for the split `tracer_advect_zonal`/`_meridional`.  Per-layer
      !! PPM advection over the registry `ms%tracers(:)`; per-tracer gate
      !! `tracer_t%do_horizontal_advection`.  CWC: the kernel consumes the same
      !! `mass_flux_*_layer` as continuity, so a uniform tracer stays uniform
      !! (`tracer_cwc_uniform` in `test_ocean_tracer_adv`).  Scratch is borrowed from
      !! the `continuity_t` face buffers, free at this point in the step.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: h_before(grid%nx_total, grid%ny_total, ms%nz_ml)
         !! Layer thickness before the continuity update (`h⁻`); the
         !! caller snapshots it with `continuity_save_h_pair`.

      integer :: it

      if (.not. allocated(ms%tracers)) return

      do it = 1, size(ms%tracers)
         if (.not. ms%tracers(it)%do_horizontal_advection) cycle
         call tracer_advect_one_impl( &
            grid%nx_total, grid%ny_total, ms%nz_ml, &
            dt, metrics%iareaT, metrics%wet_T, &
            h_before, &
            ms%tracers(it)%c, &
            ms%mass_flux_x_layer, &
            ms%mass_flux_y_layer, &
            this%h_face_left_x%data, &
            this%h_face_right_x%data, &
            this%h_face_left_y%data, &
            this%h_face_right_y%data)
      end do
   end subroutine tracer_advect

   pure subroutine tracer_advect_one_impl(nx, ny, nz, dt, iareaT, wet_T, h_before, c, &
                                          mass_flux_x, mass_flux_y, &
                                          Tr_face_left_x, Tr_face_right_x, &
                                          Tr_face_left_y, Tr_face_right_y)
      !! One-tracer PPM advection on bare 3D arrays (no derived-type deref inside
      !! `do concurrent`, for NVHPC stdpar).  Three passes per direction:
      !!   1. PPM reconstruction on Tr = c/h (Colella-Woodward limiter), storing
      !!      left/right face states in scratch;
      !!   2. upwind pick by mass-flux sign, overwriting scratch with
      !!      `mass_flux * Tr_face`;
      !!   3. flux divergence and forward-Euler update of c.
      !!
      !! Wall faces have zero mass flux from continuity, so no tracer flux
      !! crosses them.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: h_before(nx, ny, nz)
         !! Thickness before the continuity update (`h⁻`).
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in) :: mass_flux_x(nx + 1, ny, nz)
      real(wp), intent(in) :: mass_flux_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: Tr_face_left_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: Tr_face_right_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: Tr_face_left_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: Tr_face_right_y(nx, ny + 1, nz)

      integer :: i, j, k
      real(wp) :: div_m, div_f, h_new
      real(wp) :: Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2
      real(wp) :: dh_m1, dh_0, dh_p1, Tr_left, Tr_right
      real(wp) :: mass_x, mass_y, Tr_face

      ! ===== X-direction PPM reconstruction =====
      ! Interior cells with full 5-point stencil.  Mirror-T at land
      ! neighbours (C2); bit-identical for all-wet.
      do concurrent(k=1:nz, j=1:ny, i=3:nx - 2) &
         local(Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2, &
               dh_m1, dh_0, dh_p1, Tr_left, Tr_right)
         Tr_0 = c(i, j, k)
         Tr_m1 = ppm_mirror_h(c(i - 1, j, k), Tr_0, wet_T(i - 1, j))
         Tr_p1 = ppm_mirror_h(c(i + 1, j, k), Tr_0, wet_T(i + 1, j))
         Tr_m2 = ppm_mirror_h(c(i - 2, j, k), Tr_m1, wet_T(i - 2, j))
         Tr_p2 = ppm_mirror_h(c(i + 2, j, k), Tr_p1, wet_T(i + 2, j))
         call ppm_limited_slope(Tr_m2, Tr_m1, Tr_0, dh_m1)
         call ppm_limited_slope(Tr_m1, Tr_0, Tr_p1, dh_0)
         call ppm_limited_slope(Tr_0, Tr_p1, Tr_p2, dh_p1)
         dh_0 = dh_0*wet_T(i - 1, j)*wet_T(i, j)*wet_T(i + 1, j)
         Tr_left = 0.5_wp*(Tr_m1 + Tr_0) - (dh_0 - dh_m1)/6.0_wp
         Tr_right = 0.5_wp*(Tr_0 + Tr_p1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(Tr_0, Tr_left, Tr_right)
         Tr_face_right_x(i, j, k) = Tr_left
         Tr_face_left_x(i + 1, j, k) = Tr_right
      end do
      ! Boundary cells (i=1, 2, nx-1, nx): 1st-order fallback (face
      ! value = abutting cell's concentration).  Mass flux is zero
      ! at i=1 and i=nx+1 walls anyway, so the wall faces' Tr value
      ! doesn't enter the divergence.
      do concurrent(k=1:nz, j=1:ny)
         Tr_face_left_x(1, j, k) = c(1, j, k)
         Tr_face_right_x(1, j, k) = c(1, j, k)
         Tr_face_left_x(2, j, k) = c(1, j, k)
         Tr_face_right_x(2, j, k) = c(2, j, k)
         ! Face 3: cell 2's 5-point stencil is short, so its right
         ! edge falls back to 1st order — match continuity's fix.
         Tr_face_left_x(3, j, k) = c(2, j, k)
         Tr_face_right_x(3, j, k) = c(2, j, k)
         ! Face nx-1: mirror of face 3.
         Tr_face_right_x(nx - 1, j, k) = c(nx - 1, j, k)
         Tr_face_left_x(nx, j, k) = c(nx - 1, j, k)
         Tr_face_right_x(nx, j, k) = c(nx, j, k)
         Tr_face_left_x(nx + 1, j, k) = c(nx, j, k)
         Tr_face_right_x(nx + 1, j, k) = c(nx, j, k)
      end do

      ! Upwind pick at east faces -> overwrite Tr_face_left_x with
      ! the per-face tracer mass flux (mass_flux_x * Tr_face_upwind).
      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1) local(mass_x, Tr_face)
         mass_x = mass_flux_x(i, j, k)
         if (mass_x >= 0.0_wp) then
            Tr_face = Tr_face_left_x(i, j, k)
         else
            Tr_face = Tr_face_right_x(i, j, k)
         end if
         Tr_face_left_x(i, j, k) = mass_x*Tr_face
      end do

      ! ===== Y-direction PPM reconstruction =====
      do concurrent(k=1:nz, j=3:ny - 2, i=1:nx) &
         local(Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2, &
               dh_m1, dh_0, dh_p1, Tr_left, Tr_right)
         Tr_0 = c(i, j, k)
         Tr_m1 = ppm_mirror_h(c(i, j - 1, k), Tr_0, wet_T(i, j - 1))
         Tr_p1 = ppm_mirror_h(c(i, j + 1, k), Tr_0, wet_T(i, j + 1))
         Tr_m2 = ppm_mirror_h(c(i, j - 2, k), Tr_m1, wet_T(i, j - 2))
         Tr_p2 = ppm_mirror_h(c(i, j + 2, k), Tr_p1, wet_T(i, j + 2))
         call ppm_limited_slope(Tr_m2, Tr_m1, Tr_0, dh_m1)
         call ppm_limited_slope(Tr_m1, Tr_0, Tr_p1, dh_0)
         call ppm_limited_slope(Tr_0, Tr_p1, Tr_p2, dh_p1)
         dh_0 = dh_0*wet_T(i, j - 1)*wet_T(i, j)*wet_T(i, j + 1)
         Tr_left = 0.5_wp*(Tr_m1 + Tr_0) - (dh_0 - dh_m1)/6.0_wp
         Tr_right = 0.5_wp*(Tr_0 + Tr_p1) - (dh_p1 - dh_0)/6.0_wp
         call ppm_cell_limiter(Tr_0, Tr_left, Tr_right)
         Tr_face_right_y(i, j, k) = Tr_left
         Tr_face_left_y(i, j + 1, k) = Tr_right
      end do
      do concurrent(k=1:nz, i=1:nx)
         Tr_face_left_y(i, 1, k) = c(i, 1, k)
         Tr_face_right_y(i, 1, k) = c(i, 1, k)
         Tr_face_left_y(i, 2, k) = c(i, 1, k)
         Tr_face_right_y(i, 2, k) = c(i, 2, k)
         Tr_face_left_y(i, 3, k) = c(i, 2, k)
         Tr_face_right_y(i, 3, k) = c(i, 2, k)
         Tr_face_right_y(i, ny - 1, k) = c(i, ny - 1, k)
         Tr_face_left_y(i, ny, k) = c(i, ny - 1, k)
         Tr_face_right_y(i, ny, k) = c(i, ny, k)
         Tr_face_left_y(i, ny + 1, k) = c(i, ny, k)
         Tr_face_right_y(i, ny + 1, k) = c(i, ny, k)
      end do

      ! Upwind pick at north faces
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx) local(mass_y, Tr_face)
         mass_y = mass_flux_y(i, j, k)
         if (mass_y >= 0.0_wp) then
            Tr_face = Tr_face_left_y(i, j, k)
         else
            Tr_face = Tr_face_right_y(i, j, k)
         end if
         Tr_face_left_y(i, j, k) = mass_y*Tr_face
      end do

      ! ===== Apply: forward-Euler c update (transport div · iareaT) =====
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_m, div_f, h_new)
         div_m = ((mass_flux_x(i + 1, j, k) - mass_flux_x(i, j, k)) + &
                  (mass_flux_y(i, j + 1, k) - mass_flux_y(i, j, k)))*iareaT(i, j)
         h_new = h_before(i, j, k) - dt*div_m
         if (h_new > H_DIV_EPS) then
            div_f = ((Tr_face_left_x(i + 1, j, k) - Tr_face_left_x(i, j, k)) + &
                     (Tr_face_left_y(i, j + 1, k) - Tr_face_left_y(i, j, k)))*iareaT(i, j)
            c(i, j, k) = c(i, j, k) + dt*(c(i, j, k)*div_m - div_f)/h_new
         end if
      end do
   end subroutine tracer_advect_one_impl

   pure elemental function ppm_mirror_h(h_nbr, h_loc, w_nbr) result(h_out)
      !$acc routine seq
      !! Mirror-h at a land neighbour (MOM6's reflected-coast PPM): substitute the
      !! LOCAL thickness (or tracer) for a land neighbour's held floor value, so
      !! the PPM parabola sees a flat, reflected coast.  Branchless:
      !!   `h_out = w_nbr·h_nbr + (1-w_nbr)·h_loc`
      !! (wet neighbour gives `h_nbr`, land gives `h_loc`).
      !!
      !! Also reused verbatim by `rdb_ice_transport` for the category-summed
      !! ice/snow PPM parabola (SIS2 `mask2dT` substitution).
      real(wp), intent(in) :: h_nbr  !! neighbour value
      real(wp), intent(in) :: h_loc  !! local-cell value (the mirror target)
      real(wp), intent(in) :: w_nbr  !! neighbour wet mask (0/1)
      real(wp) :: h_out
      h_out = w_nbr*h_nbr + (1.0_wp - w_nbr)*h_loc
   end function ppm_mirror_h

   pure elemental function ppm_h3_face_flux(Tm, Tc, Tp, w3, U, cfl) result(F)
      !$acc routine seq
      !! Tracer flux through the face of cell `c` the flow leaves (`U >= 0`:
      !! right face; `U < 0`: left), `ppm_h3` scheme, width-3 stencil from `Tm`,
      !! `Tc`, `Tp`.  Huynh (1997) 3rd-order edge values
      !! (`aL = (5 Tc + 2 Tm - Tp)/6`), bounded to their two cells; Colella &
      !! Woodward (1984) monotonic limiter (piecewise constant at a local extremum
      !! or `w3 = 0`); swept-volume integral over `cfl = |U|*dt/(area*h_prev(c))`
      !! (CW84 eq. 1.12-1.13), times `U`.  `cfl` is capped at 1 (a face cannot
      !! sweep more than the donor holds), where the flux is `U` times the
      !! donor-cell mean.
      real(wp), intent(in) :: Tm, Tc, Tp
      real(wp), intent(in) :: w3   !! product of the three cell wet masks
      real(wp), intent(in) :: U    !! volume transport RATE (m^3/s), the same units as the face mass flux
      real(wp), intent(in) :: cfl  !! |U| / h_prev(upwind cell) / area, >= 0
      real(wp) :: F
      real(wp) :: aL, aR, dA, mA, a6, c
      c = min(cfl, 1.0_wp)
      aL = (5.0_wp*Tc + 2.0_wp*Tm - Tp)/6.0_wp
      aL = max(min(Tc, Tm), min(aL, max(Tc, Tm)))
      aR = (5.0_wp*Tc + 2.0_wp*Tp - Tm)/6.0_wp
      aR = max(min(Tc, Tp), min(aR, max(Tc, Tp)))
      if ((Tp - Tc)*(Tc - Tm) <= 0.0_wp .or. w3 < 0.5_wp) then
         aL = Tc
         aR = Tc
      else
         dA = aR - aL
         mA = 0.5_wp*(aR + aL)
         if (dA*(Tc - mA) > dA*dA/6.0_wp) then
            aL = 3.0_wp*Tc - 2.0_wp*aR
         else if (dA*(Tc - mA) < -dA*dA/6.0_wp) then
            aR = 3.0_wp*Tc - 2.0_wp*aL
         end if
      end if
      dA = aR - aL
      a6 = 6.0_wp*Tc - 3.0_wp*(aR + aL)
      if (U >= 0.0_wp) then
         F = U*(aR - 0.5_wp*c*(dA - a6*(1.0_wp - 2.0_wp/3.0_wp*c)))
      else
         F = U*(aL + 0.5_wp*c*(dA + a6*(1.0_wp - 2.0_wp/3.0_wp*c)))
      end if
   end function ppm_h3_face_flux

   pure elemental function volcfl_face(h_edge, dh, curv3, cfl) result(h_face)
      !$acc routine seq
      !! MOM6 swept-volume continuity-PPM face thickness (Lin & Rood): integrates
      !! the donor's parabola over the swept volume instead of sampling the edge,
      !!   `h_face = h_edge + CFL·(0.5·dh + curv3·(CFL − 1.5))`.
      !! `h_edge` is the downwind-facing PPM edge value, `dh` the left-minus-right
      !! edge difference in upwind→downwind orientation, `curv3 = (h_L + h_R) −
      !! 2·h_centre`, and `CFL = |u|·dt·dy_Cu·IareaT` of the DONOR.  At `CFL = 0`
      !! this is exactly `h_edge`, so the `vol_cfl = .false.` path is bit-identical.
      !! Also reused by `rdb_ice_transport` (SIS2 `zonal_mass_flux` face integral).
      real(wp), intent(in) :: h_edge  !! downwind-facing donor PPM edge value
      real(wp), intent(in) :: dh      !! swept-oriented donor edge difference
      real(wp), intent(in) :: curv3   !! donor parabola curvature (h_L+h_R−2h)
      real(wp), intent(in) :: cfl     !! donor-cell Courant number (>= 0)
      real(wp) :: h_face
      h_face = h_edge + cfl*(0.5_wp*dh + curv3*(cfl - 1.5_wp))
   end function volcfl_face

   pure subroutine ppm_limited_slope(h_im1, h_i, h_ip1, dh)
      !$acc routine seq
      !! Van Leer monotonized centred slope for cell i.  Returns 0
      !! at local extrema (sign change between left and right
      !! differences) and the slope-limited centred derivative
      !! otherwise.  Standard PPM convention; see Colella-Woodward
      !! 1984.
      !!
      !! Consumer: `rdb_ice_transport` (sea-ice PR 4b), same role as here
      !! (SIS2 Lin-94 slope + limit, `SIS_continuity.F90:1464-1468`).
      real(wp), intent(in) :: h_im1, h_i, h_ip1
      real(wp), intent(out) :: dh
      real(wp) :: dh_centered, dh_left, dh_right

      dh_left = h_i - h_im1
      dh_right = h_ip1 - h_i
      dh_centered = 0.5_wp*(dh_left + dh_right)
      if (dh_left*dh_right > 0.0_wp) then
         dh = sign(min(abs(dh_centered), &
                       2.0_wp*abs(dh_left), &
                       2.0_wp*abs(dh_right)), &
                   dh_centered)
      else
         dh = 0.0_wp
      end if
   end subroutine ppm_limited_slope

   pure subroutine ppm_cell_limiter(h_centre, h_left, h_right)
      !$acc routine seq
      !! Colella-Woodward 1984 eq 1.10 monotonic limiter on the parabola in one
      !! cell.  A local extremum (`h_centre` outside the neighbours' range)
      !! flattens it to `h_left = h_right = h_centre`; an overshoot at one edge
      !! resets that edge so the extremum sits at the other.
      !!
      !! Consumer: `rdb_ice_transport` (SIS2 `PPM_limit_CW84`).
      !! `PPM_limit_CW84`.
      real(wp), intent(in) :: h_centre
      real(wp), intent(inout) :: h_left, h_right
      real(wp) :: dh_lr, h_six

      dh_lr = h_right - h_left
      h_six = 6.0_wp*(h_centre - 0.5_wp*(h_left + h_right))
      if ((h_right - h_centre)*(h_centre - h_left) <= 0.0_wp) then
         h_left = h_centre
         h_right = h_centre
      else if (dh_lr*h_six > dh_lr*dh_lr) then
         h_left = 3.0_wp*h_centre - 2.0_wp*h_right
      else if (dh_lr*h_six < -dh_lr*dh_lr) then
         h_right = 3.0_wp*h_centre - 2.0_wp*h_left
      end if
   end subroutine ppm_cell_limiter

   pure subroutine ppm_limit_pos(h_centre, h_left, h_right, h_min)
      !$acc routine seq
      !! Positivity-preserving limiter on the PPM reconstruction (MOM6
      !! `PPM_limit_pos`).  If the parabola has an interior minimum that dips below
      !! `h_min`, shrink `h_left` / `h_right` toward `h_centre` so the minimum sits
      !! at `h_min`.  Runs after `ppm_cell_limiter`.  `h_min = 0` gives pure
      !! positivity.  No-op when the parabola has no interior minimum.
      !!
      !! Consumer: `rdb_ice_transport`, which always applies it (SIS2 runs it
      !! unconditionally, unlike the ocean's `use_ppm_limit_pos` knob).
      real(wp), intent(in) :: h_centre, h_min
      real(wp), intent(inout) :: h_left, h_right
      real(wp) :: curv, dh, loc_scale

      curv = 3.0_wp*((h_left + h_right) - 2.0_wp*h_centre)
      if (curv > 0.0_wp) then
         dh = h_right - h_left
         if (abs(dh) < curv) then
            if (h_centre <= h_min) then
               h_left = h_centre
               h_right = h_centre
            else if (12.0_wp*curv*(h_centre - h_min) < (curv*curv + 3.0_wp*dh*dh)) then
               loc_scale = 12.0_wp*curv*(h_centre - h_min)/(curv*curv + 3.0_wp*dh*dh)
               h_left = h_centre + loc_scale*(h_left - h_centre)
               h_right = h_centre + loc_scale*(h_right - h_centre)
            end if
         end if
      end if
   end subroutine ppm_limit_pos

   subroutine continuity_tracer_drain(grid, metrics, this, ms, ratio, bc, post_weight)
      !! Windowed horizontal tracer-advection drain: spends the face transports
      !! `this%uhtr/vhtr` (accumulated over `ratio` steps) onto the held tracer
      !! `ms%tracers(:)%c` with a fixed-budget Colella-Woodward swept-average PPM
      !! sub-cycle (Adcroft & Hallberg 2006).  `hprev = areaT·h_end + div(uhtr)`
      !! evolves to `h_end`, so `Σ(Tr·hprev)` is conserved to round-off.  The pass
      !! cap `2*ratio+1` may leave transport undrained; it is carried into the next
      !! window.  Known gaps: the carry is not in the restart file; an ALE remap
      !! re-grids under it; `max(0,vol)` in `drain_reconstruct_hprev` is
      !! non-conservative if the availability limiter does not converge.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: ratio
         !! `dt_tracer_advect_ratio` for this window; sets the
         !! fixed-budget pass count `max_iter = 2·ratio+1` (ratio is an
         !! integer ⇒ ceil(ratio) = ratio).
      type(ocean_bc_state_t), intent(in), optional :: bc
      real(wp), intent(in), optional :: post_weight
         !! Budget pre-multiplier for the post-average writes (un-hold +
         !! drain sub-cycle): `1/ocean_budget_stage_weight(is_pc)`, i.e. 2.0
         !! under `ssp_rk2` (absent default) and 1.0 under `pred_corr`.

      integer :: nx, ny, nz, nx_phys, ny_phys, nghost
      real(wp) :: post_w
      integer :: max_iter, ipass, it, t, t0, nbk
      integer(int64) :: ncarry
      real(wp) :: cfl_max, cfl_loc
      logical :: per_x, per_y, fold_n
      logical :: open_w, open_e, open_s, open_n

      if (.not. allocated(ms%tracers)) return

      post_w = DRAIN_BUDGET_POST_AVERAGE_WEIGHT
      if (present(post_weight)) post_w = post_weight

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nx_phys = grid%nx_phys
      ny_phys = grid%ny_phys
      nghost = grid%nghost
      ! Call scratch: the drain layout of the shared field pool, held until the return below.
      call field_pool_acquire(drain_fp_real(nx, ny, nz, this%ntb, this%nbc), 0_int64, "continuity_drain")
      call drain_fp_bind(this, nx, ny, nz)

      per_x = .false.
      per_y = .false.
      fold_n = .false.
      if (present(bc)) then
         per_x = bc%periodic_x .and. .not. ocean_halo_is_decomposed_x()
         per_y = bc%periodic_y .and. .not. ocean_halo_is_decomposed_y()
         fold_n = bc%north_fold
      end if
      ! WENO rung ladder: a side that continues into more domain (periodic
      ! axis, or an inter-rank neighbour) reads the full stencil; only a
      ! physical wall side degrades.  Keyed on the GLOBAL geometry so every
      ! decomposition picks the same rung at the same face.
      open_w = .false.
      open_e = .false.
      open_s = .false.
      open_n = .false.
      if (present(bc)) then
         open_w = bc%periodic_x .or. .not. bc%has_west
         open_e = bc%periodic_x .or. .not. bc%has_east
         open_s = bc%periodic_y .or. .not. bc%has_south
         open_n = bc%periodic_y .or. .not. bc%has_north
      end if

      ! ---- Halo of the accumulators (single-rank seams) ----
      ! hprev reads neighbour uhtr/vhtr across the ghost, so wrap them
      ! first (inter-rank face halo when decomposed, else the seam wrap).
      call drain_wrap_face_x(this%uhtr, nx, ny, nz, nx_phys, ny_phys, nghost, &
                             per_x, per_y, fold_n)
      call drain_wrap_face_y(this%vhtr, nx, ny, nz, nx_phys, ny_phys, nghost, &
                             per_x, per_y, fold_n)

      ! ---- Conservative availability limiter ----
      ! Tighten the accumulated window transports so every cell's reconstructed
      ! window-start volume stays >= areaT·h_min (a thin z* surface layer can
      ! otherwise go vol < 0 and leak tracer through the clamp below).  Limited
      ! uhtr/vhtr feed both the reconstruction and the sub-cycle seed, so the
      ! drain still telescopes onto h_end and Σ(areaT·h·c) is conserved.  Inert
      ! when no cell would drop to vol <= areaT·h_min.  `tr_work` is reused as
      ! scale scratch.  Fixed-budget FCT tighten (GPU-uniform); `AVAIL_LIMIT_PASS`
      ! bounds the diffusion across the stencil.
      do ipass = 1, AVAIL_LIMIT_PASS
         call drain_avail_limit(nx, ny, nz, metrics%areaT, this%h_min, &
                                ms%h_layer, this%uhtr, this%vhtr, this%tr_work)
         call drain_wrap_centre(this%tr_work, nx, ny, nz, nx_phys, ny_phys, &
                                nghost, per_x, per_y, fold_n)
         call drain_avail_scale_x(nx, ny, nz, this%tr_work, this%uhtr)
         call drain_avail_scale_y(nx, ny, nz, this%tr_work, this%vhtr)
         call drain_wrap_face_x(this%uhtr, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n)
         call drain_wrap_face_y(this%vhtr, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n)
      end do

      ! ---- Reconstruct hprev = areaT·h_end + div(uhtr) (volume → thickness) ----
      ! + vanishing-layer hatch.  Done on the FROZEN window-start grid: the cell's
      ! window-start thickness, against which the held concentration is
      ! consistent.
      call drain_reconstruct_hprev(nx, ny, nz, metrics%areaT, metrics%iareaT, &
                                   ms%h_layer, this%uhtr, this%vhtr, this%hprev_work)
      call drain_wrap_centre(this%hprev_work, nx, ny, nz, nx_phys, ny_phys, nghost, &
                             per_x, per_y, fold_n)

      ! Release the per-stage budget hold booked by
      ! `continuity_tracer_step_split`: `c` is the held window-start
      ! concentration and the sub-cycle below weights it by the window-START
      ! thickness `hprev` it just reconstructed, so the `Σ c·δh` booked per
      ! stage against the evolving `h_layer` is cancelled here.
      if (this%window_hold_open) then
         call tracer_window_release(this, ms, nx, ny, nz, post_w)
         this%window_hold_open = .false.
      end if

      ! ---- Seam-wrap the held tracer before the first reconstruction ----
      ! The PPM parabola reads the seam-adjacent tracer in the ±2 ghost band, but
      ! the held `c` is not guaranteed periodic there (the dynamics wrap h_layer,
      ! not the windowed c).  Without this, pass 1 reads stale ghosts and breaks
      ! bit-exact translation invariance; later passes re-wrap c themselves.  Wrap
      ! every advected tracer's c once here.  No-op on non-periodic walls.
      if (this%ntb > 0) then
         ! Batched ppm_h3: pack the advected tracers; the passes run on the packed array.
         do t = 1, this%ntb
            call drain_copy_3d(nx, ny, nz, ms%tracers(this%tb_it(t))%c, this%trb(:, :, :, t))
         end do
         call drain_refresh_batch(this, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n)
      else
         call drain_refresh_tracers(ms, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n)
      end if

      ! ---- Seed remaining transport from the accumulators ----
      call drain_copy_3d(nx + 1, ny, nz, this%uhtr, this%uhr_x)
      call drain_copy_3d(nx, ny + 1, nz, this%vhtr, this%uhr_y)

      ! ---- Fixed-budget sub-cycle, budget sized to the ACTUAL courant ----
      ! The worst case is `2*ratio+1` (per-step CFL ~ 1), but a real run's
      ! accumulated tracer courant is much smaller, so most of those passes are
      ! exact no-ops (once a face's transport is drained the hup/hlos limiter
      ! yields uhh=0 and the pass changes nothing).  Reduce the max per-cell
      ! accumulated courant ONCE (grid-uniform — every column runs the same
      ! `max_iter`, so no warp divergence; no per-pass early-exit) and size the
      ! fixed loop with the SAME `2*ceil(C)+1` form, capped at the worst case.
      ! Dropping the no-op passes is BIT-IDENTICAL (verified vs `2*ratio+1`).
      call drain_cfl_max(nx, ny, nz, metrics%areaT, this%h_min, this%hprev_work, &
                         this%uhr_x, this%uhr_y, cfl_max)
      ! Passes needed = ceiling(2·cfl_max): each pass moves at least 0.5·hup
      ! (`drain_limit_x` floor), so this is provably sufficient.  At the default
      ! ratio = 1 a stable step needs ONE pass.  Still grid-uniform (one
      ! reduction), capped at the worst case `2*ratio+1`.
      ! Decomposed: every rank must run the SAME pass count (collective halo
      ! exchanges), so take the global max of the tile CFL (exact in FP).
      if (ocean_halo_is_decomposed_x() .or. ocean_halo_is_decomposed_y()) then
         cfl_loc = cfl_max
         call halo_allreduce_max(cfl_loc, cfl_max)
      end if
      max_iter = ceiling(2.0_wp*cfl_max)
      if (max_iter > 2*ratio + 1) max_iter = 2*ratio + 1
      if (max_iter < 1) max_iter = 1
      this%drain_iter_max = max(this%drain_iter_max, max_iter)
      do ipass = 1, max_iter
         ! Zonal then meridional sub-pass, or the reverse with `y_first`.
         if (this%y_first) then
            call meridional_pass()
            call zonal_pass()
         else
            call zonal_pass()
            call meridional_pass()
         end if
      end do
      ! The per-half-pass refreshes are direction-split (each sweep's own ghosts only): restore
      ! every ghost -- both directions, the wraps and the fold -- once the passes are done.
      if (this%ntb > 0) then
         call drain_refresh_batch(this, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n)
         do t = 1, this%ntb
            call drain_copy_3d(nx, ny, nz, this%trb(:, :, :, t), ms%tracers(this%tb_it(t))%c)
         end do
      else
         call drain_refresh_tracers(ms, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n)
      end if

      ! ---- Carry undrained transport into the next window ----
      ! A `2*ratio+1` pass cap can stop the sub-cycle with transport left in
      ! `uhr_x/uhr_y`.  That leftover is CARRIED: `uhtr/vhtr` are seeded from it,
      ! and the next drain's `drain_reconstruct_hprev` rebuilds the thickness `c`
      ! was paired with.  `c` is untouched, so a uniform tracer stays uniform and
      ! Sum(areaT*hprev*c) is conserved across windows (Adcroft & Hallberg 2006;
      ! Griffies et al. 2020).  A fully drained window leaves exactly 0.0.
      ! Known gaps: the carry is not in the restart file; an ALE remap re-grids
      ! under it; `max(0,vol)` in `drain_reconstruct_hprev` is non-conservative
      ! when the availability limiter does not converge.
      call drain_carry_transport(nx, ny, nz, this%uhr_x, this%uhr_y, this%uhtr, this%vhtr, &
                                 ncarry)
      if (ncarry > 0_int64) then
         this%drain_carry_windows = this%drain_carry_windows + 1
         this%drain_carry_faces = this%drain_carry_faces + ncarry
      end if
      ! ---- Reset the window clock for the next window ----
      this%t_dyn_rel_adv = 0.0_wp
      call drain_fp_unbind(this)
      call field_pool_release("continuity_drain")

   contains

      subroutine zonal_pass()
         !! One x sub-pass: limit, advect every tracer, advance `hprev_work`, spend `uhr_x`.
         call drain_limit_x(nx, ny, nz, metrics%areaT, this%h_min, &
                            this%uhr_x, this%hprev_work, this%uhh_x)
         ! Wrap the limited per-pass transport so the swept flux at the
         ! periodic seam / north fold reads the SAME uhh from both sides of
         ! the wrapped face (drain_limit_x writes only interior faces 2..nx
         ! + zeros the array edges; without the wrap the two images of a
         ! seam face disagree ⇒ the flux divergence does not telescope and
         ! Σ(areaT·h·c) leaks at the seam).  No-op on non-periodic walls.
         call drain_wrap_face_x(this%uhh_x, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n, skip_halo=.true.)
         if (this%ntb > 0) then
            ! In chunks of `nbc` packed slots (contiguous slot ranges of the pointer, no copies);
            ! chunk k+1's flux reuses `fbx` after chunk k's update on the same async queue.
            do t0 = 1, this%ntb, this%nbc
               nbk = min(this%nbc, this%ntb - t0 + 1)
               call drain_flux_x_h3_batch(nx, ny, nz, nbk, metrics%areaT, this%uhh_x, this%hprev_work, &
                                          this%trb(:, :, :, t0:t0 + nbk - 1), metrics%wet_T, this%fbx)
               call drain_update_x_batch(nx, ny, nz, nbk, metrics%iareaT, this%fbx, this%uhh_x, &
                                         this%hprev_work, post_w, this%tb_bud(t0), this%trb(:, :, :, t0:t0 + nbk - 1), &
                                         ms%heat_budget_horiz_adv, ms%salt_budget_horiz_adv)
            end do
         end if
         do it = 1, size(ms%tracers)
            if (this%ntb > 0) exit
            if (.not. allocated(ms%tracers(it)%c)) cycle
            if (.not. ms%tracers(it)%do_horizontal_advection) cycle
            if (this%tracer_h3) then
               ! ppm_h3: Huynh edges + CW84 limiter on Tr = c; uhh is
               ! a volume so the flux below is a tracer volume.
               ! c's ghosts are current (drain_refresh_tracers: halo + wrap + fold after every
               ! half-pass), so the H3 stencil reads c itself -- no copy + re-wrap per pass.
               call drain_swept_flux_x_h3(nx, ny, nz, metrics%areaT, this%uhh_x, &
                                          this%hprev_work, ms%tracers(it)%c, metrics%wet_T, &
                                          this%tr_flux_x)
            else if (this%tracer_recon == TRACER_RECON_PPM) then
               call drain_parabola_x(nx, ny, nz, metrics%wet_T, ms%tracers(it)%c, &
                                     this%pal, this%par, this%pa6, this%uhh_x)
               ! Wrap the parabola coefficients so a seam-face donor that lands
               ! in a ghost column carries the SAME (full-PPM) reconstruction as
               ! its physical image — the ghost band is otherwise PCM, which
               ! makes the two seam-face flux evaluations disagree (seam leak).
               ! Batch the 3 independent parabola-coeff wraps async on queue 1,
               ! sync once before the swept flux reads them.
               call drain_wrap_centre(this%pal, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                      per_x, per_y, fold_n, no_wait=.true., skip_halo=.true.)
               call drain_wrap_centre(this%par, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                      per_x, per_y, fold_n, no_wait=.true., skip_halo=.true.)
               call drain_wrap_centre(this%pa6, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                      per_x, per_y, fold_n, no_wait=.true., skip_halo=.true.)
               !$acc wait(1)
               call drain_swept_flux_x(nx, ny, nz, metrics%areaT, this%uhh_x, &
                                       this%hprev_work, this%pal, this%par, this%pa6, &
                                       this%tr_flux_x)
            else
               ! Q6 WENO drain: reconstruct the swept-average donor-edge
               ! concentration with the WENO ladder instead of the CW
               ! parabola.  Build Tr = c, wrap it so seam-adjacent
               ! stencils read consistent ghosts (the WENO reach is wider
               ! than PPM's — the wrap must cover the widest rung), then
               ! evaluate the swept face flux directly from Tr.
               call drain_fill_conc(nx, ny, nz, ms%tracers(it)%c, this%tr_work)
               call drain_wrap_centre(this%tr_work, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                      per_x, per_y, fold_n, skip_halo=.true.)
               call drain_swept_flux_x_weno(nx, ny, nz, nghost, open_w, open_e, metrics%areaT, &
                                            this%uhh_x, this%hprev_work, this%tr_work, &
                                            metrics%wet_T, this%tracer_recon, this%tr_flux_x)
            end if
            select case (ms%tracers(it)%budget_id)
            case (TRACER_BUDGET_HEAT)
               call drain_update_tracer_x_budget(nx, ny, nz, metrics%iareaT, this%tr_flux_x, &
                                                 this%uhh_x, this%hprev_work, post_w, &
                                                 ms%tracers(it)%c, ms%heat_budget_horiz_adv)
            case (TRACER_BUDGET_SALT)
               call drain_update_tracer_x_budget(nx, ny, nz, metrics%iareaT, this%tr_flux_x, &
                                                 this%uhh_x, this%hprev_work, post_w, &
                                                 ms%tracers(it)%c, ms%salt_budget_horiz_adv)
            case default
               call drain_update_tracer_x(nx, ny, nz, metrics%iareaT, this%tr_flux_x, &
                                          this%uhh_x, this%hprev_work, ms%tracers(it)%c)
            end select
            ! The PPM / WENO paths run synchronous kernels (parabola wraps, fold, conc fill) inside
            ! this loop: drain the async update before the next tracer touches the shared work arrays.
            if (.not. this%tracer_h3) then
               !$acc wait(1)
            end if
         end do
         !$acc wait(1)
         ! Every tracer's ghosts at once: one batched exchange (bitwise the per-tracer exchanges
         ! -- no tracer reads another's ghosts inside the loop), then each field's local
         ! periodic wrap + fold in the original halo -> wrap -> fold order.
         if (this%ntb > 0) then
            call drain_refresh_batch(this, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n, dir=1)
         else
            call drain_refresh_tracers(ms, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n, dir=1)
         end if
         ! Advance the (shared) thickness + remaining transport once.
         call drain_update_h_x(nx, ny, nz, metrics%iareaT, this%uhh_x, this%hprev_work)
         call drain_subtract_3d(nx + 1, ny, nz, this%uhh_x, this%uhr_x)
         call drain_wrap_centre(this%hprev_work, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n)
         call drain_wrap_face_x(this%uhr_x, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n)
      end subroutine zonal_pass

      subroutine meridional_pass()
         !! One y sub-pass, the mirror of `zonal_pass`.
         call drain_limit_y(nx, ny, nz, metrics%areaT, this%h_min, &
                            this%uhr_y, this%hprev_work, this%uhh_y)
         ! Wrap the limited meridional transport (see the zonal note above).
         call drain_wrap_face_y(this%uhh_y, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n, skip_halo=.true.)
         if (this%ntb > 0) then
            ! In chunks of `nbc` packed slots (contiguous slot ranges of the pointer, no copies);
            ! chunk k+1's flux reuses `fby` after chunk k's update on the same async queue.
            do t0 = 1, this%ntb, this%nbc
               nbk = min(this%nbc, this%ntb - t0 + 1)
               call drain_flux_y_h3_batch(nx, ny, nz, nbk, metrics%areaT, this%uhh_y, this%hprev_work, &
                                          this%trb(:, :, :, t0:t0 + nbk - 1), metrics%wet_T, this%fby)
               call drain_update_y_batch(nx, ny, nz, nbk, metrics%iareaT, this%fby, this%uhh_y, &
                                         this%hprev_work, post_w, this%tb_bud(t0), this%trb(:, :, :, t0:t0 + nbk - 1), &
                                         ms%heat_budget_horiz_adv, ms%salt_budget_horiz_adv)
            end do
         end if
         do it = 1, size(ms%tracers)
            if (this%ntb > 0) exit
            if (.not. allocated(ms%tracers(it)%c)) cycle
            if (.not. ms%tracers(it)%do_horizontal_advection) cycle
            if (this%tracer_h3) then
               ! ppm_h3: Huynh edges + CW84 limiter on Tr = c; uhh is
               ! a volume so the flux below is a tracer volume.
               ! c's ghosts are current (drain_refresh_tracers: halo + wrap + fold after every
               ! half-pass), so the H3 stencil reads c itself -- no copy + re-wrap per pass.
               call drain_swept_flux_y_h3(nx, ny, nz, metrics%areaT, this%uhh_y, &
                                          this%hprev_work, ms%tracers(it)%c, metrics%wet_T, &
                                          this%tr_flux_y)
            else if (this%tracer_recon == TRACER_RECON_PPM) then
               call drain_parabola_y(nx, ny, nz, metrics%wet_T, ms%tracers(it)%c, &
                                     this%pal, this%par, this%pa6, this%uhh_y)
               ! Wrap the meridional parabola coefficients (see the zonal note).
               ! Batch the 3 independent parabola-coeff wraps async on queue 1,
               ! sync once before the swept flux reads them.
               call drain_wrap_centre(this%pal, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                      per_x, per_y, fold_n, no_wait=.true., skip_halo=.true.)
               call drain_wrap_centre(this%par, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                      per_x, per_y, fold_n, no_wait=.true., skip_halo=.true.)
               call drain_wrap_centre(this%pa6, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                      per_x, per_y, fold_n, no_wait=.true., skip_halo=.true.)
               !$acc wait(1)
               call drain_swept_flux_y(nx, ny, nz, metrics%areaT, this%uhh_y, &
                                       this%hprev_work, this%pal, this%par, this%pa6, &
                                       this%tr_flux_y)
            else
               ! Q6 WENO drain (meridional; see the zonal branch note).
               call drain_fill_conc(nx, ny, nz, ms%tracers(it)%c, this%tr_work)
               call drain_wrap_centre(this%tr_work, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                      per_x, per_y, fold_n, skip_halo=.true.)
               call drain_swept_flux_y_weno(nx, ny, nz, nghost, open_s, open_n, metrics%areaT, &
                                            this%uhh_y, this%hprev_work, this%tr_work, &
                                            metrics%wet_T, this%tracer_recon, this%tr_flux_y)
            end if
            select case (ms%tracers(it)%budget_id)
            case (TRACER_BUDGET_HEAT)
               call drain_update_tracer_y_budget(nx, ny, nz, metrics%iareaT, this%tr_flux_y, &
                                                 this%uhh_y, this%hprev_work, post_w, &
                                                 ms%tracers(it)%c, ms%heat_budget_horiz_adv)
            case (TRACER_BUDGET_SALT)
               call drain_update_tracer_y_budget(nx, ny, nz, metrics%iareaT, this%tr_flux_y, &
                                                 this%uhh_y, this%hprev_work, post_w, &
                                                 ms%tracers(it)%c, ms%salt_budget_horiz_adv)
            case default
               call drain_update_tracer_y(nx, ny, nz, metrics%iareaT, this%tr_flux_y, &
                                          this%uhh_y, this%hprev_work, ms%tracers(it)%c)
            end select
            ! The PPM / WENO paths run synchronous kernels (parabola wraps, fold, conc fill) inside
            ! this loop: drain the async update before the next tracer touches the shared work arrays.
            if (.not. this%tracer_h3) then
               !$acc wait(1)
            end if
         end do
         !$acc wait(1)
         ! Every tracer's ghosts at once: one batched exchange (bitwise the per-tracer exchanges
         ! -- no tracer reads another's ghosts inside the loop), then each field's local
         ! periodic wrap + fold in the original halo -> wrap -> fold order.
         if (this%ntb > 0) then
            call drain_refresh_batch(this, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n, dir=2)
         else
            call drain_refresh_tracers(ms, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n, dir=2)
         end if
         call drain_update_h_y(nx, ny, nz, metrics%iareaT, this%uhh_y, this%hprev_work)
         call drain_subtract_3d(nx, ny + 1, nz, this%uhh_y, this%uhr_y)
         call drain_wrap_centre(this%hprev_work, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n)
         call drain_wrap_face_y(this%uhr_y, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n)
      end subroutine meridional_pass

   end subroutine continuity_tracer_drain

   pure subroutine drain_cfl_max(nx, ny, nz, areaT, h_min, hprev, uhr_x, uhr_y, cfl_max)
      !! Largest per-cell drain CFL `max|uhr| / (areaT*max(hprev, h_min))` over the four faces.
      !! Explicit-shape so the reduction reads the pool regions through plain dummies (a
      !! pointer component reached through the slot inside a kernel would read its stale
      !! device descriptor).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: areaT(nx, ny), hprev(nx, ny, nz)
      real(wp), intent(in) :: h_min
      real(wp), intent(in) :: uhr_x(nx + 1, ny, nz), uhr_y(nx, ny + 1, nz)
      real(wp), intent(out) :: cfl_max
      integer :: i, j, k
      real(wp) :: denom, fmax
      cfl_max = 0.0_wp
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(denom, fmax) reduce(max:cfl_max)
         denom = areaT(i, j)*max(hprev(i, j, k), h_min)
         fmax = max(abs(uhr_x(i, j, k)), abs(uhr_x(i + 1, j, k)), &
                    abs(uhr_y(i, j, k)), abs(uhr_y(i, j + 1, k)))
         cfl_max = max(cfl_max, fmax/denom)
      end do
   end subroutine drain_cfl_max

   pure function drain_fp_real(nx, ny, nz, ntb, nbc) result(n)
      !! Real elements of the drain's field-pool layout (`drain_fp_bind`): the batched ppm_h3
      !! layout when `ntb > 0`, else the per-tracer one.
      integer, intent(in) :: nx, ny, nz, ntb, nbc
      integer(int64) :: n
      integer(int64) :: nfx, nfy, nc
      nfx = int(nx + 1, int64)*ny*nz
      nfy = int(nx, int64)*(ny + 1)*nz
      nc = int(nx, int64)*ny*nz
      if (ntb > 0) then
         n = 2*nfx + 2*nfy + nc + nc*ntb + nfx*nbc + nfy*nbc
      else
         n = 3*nfx + 3*nfy + 4*nc
      end if
   end function drain_fp_real

   subroutine drain_fp_bind(this, nx, ny, nz)
      !! Point the drain's scratch at consecutive regions of the (acquired) field pool.  Both
      !! layouts: `uhr_x`, `uhh_x` `(nx+1,ny,nz)`, `uhr_y`, `uhh_y` `(nx,ny+1,nz)`, `tr_work
      !! (nx,ny,nz)`; then the batched ppm_h3 path `trb(nx,ny,nz,ntb)`, `fbx(nx+1,ny,nz,nbc)`,
      !! `fby(nx,ny+1,nz,nbc)`, or the per-tracer path `tr_flux_x/y` and the PPM edges
      !! `pal/par/pa6 (nx,ny,nz)`.  The fields the active path does not use stay null.
      type(continuity_t), intent(inout) :: this
      integer, intent(in) :: nx, ny, nz
      integer(int64) :: o, nfx, nfy, nc
      nfx = int(nx + 1, int64)*ny*nz
      nfy = int(nx, int64)*(ny + 1)*nz
      nc = int(nx, int64)*ny*nz
      o = 1
      this%uhr_x(1:nx + 1, 1:ny, 1:nz) => fld_pool(o:o + nfx - 1)
      o = o + nfx
      this%uhh_x(1:nx + 1, 1:ny, 1:nz) => fld_pool(o:o + nfx - 1)
      o = o + nfx
      this%uhr_y(1:nx, 1:ny + 1, 1:nz) => fld_pool(o:o + nfy - 1)
      o = o + nfy
      this%uhh_y(1:nx, 1:ny + 1, 1:nz) => fld_pool(o:o + nfy - 1)
      o = o + nfy
      this%tr_work(1:nx, 1:ny, 1:nz) => fld_pool(o:o + nc - 1)
      o = o + nc
      if (this%ntb > 0) then
         this%trb(1:nx, 1:ny, 1:nz, 1:this%ntb) => fld_pool(o:o + nc*this%ntb - 1)
         o = o + nc*this%ntb
         this%fbx(1:nx + 1, 1:ny, 1:nz, 1:this%nbc) => fld_pool(o:o + nfx*this%nbc - 1)
         o = o + nfx*this%nbc
         this%fby(1:nx, 1:ny + 1, 1:nz, 1:this%nbc) => fld_pool(o:o + nfy*this%nbc - 1)
      else
         this%tr_flux_x(1:nx + 1, 1:ny, 1:nz) => fld_pool(o:o + nfx - 1)
         o = o + nfx
         this%tr_flux_y(1:nx, 1:ny + 1, 1:nz) => fld_pool(o:o + nfy - 1)
         o = o + nfy
         this%pal(1:nx, 1:ny, 1:nz) => fld_pool(o:o + nc - 1)
         o = o + nc
         this%par(1:nx, 1:ny, 1:nz) => fld_pool(o:o + nc - 1)
         o = o + nc
         this%pa6(1:nx, 1:ny, 1:nz) => fld_pool(o:o + nc - 1)
      end if
   end subroutine drain_fp_bind

   subroutine drain_fp_unbind(this)
      !! Nullify the drain's field-pool views (end of the drain call, and teardown).
      type(continuity_t), intent(inout) :: this
      nullify (this%uhr_x, this%uhh_x, this%uhr_y, this%uhh_y, this%tr_work, this%trb, this%fbx, &
               this%fby, this%tr_flux_x, this%tr_flux_y, this%pal, this%par, this%pa6)
   end subroutine drain_fp_unbind

   ! ====================================================================
   ! Drain seam helpers (single-rank periodic + north-fold wraps).
   ! ====================================================================

   subroutine continuity_batch_setup(this, ms, nbc)
      !! Windowed drain, ppm_h3: pack every horizontally advected tracer into one 4-D work array
      !! for the passes, so each sweep reads the per-pass transport once for all of them.  Called
      !! at configure time (once `tracer_h3` is known, before the device mapping).  It records the
      !! tracer list (`tb_it`, `tb_bud`, host components) and reserves the packed tracers and the
      !! face fluxes in the shared field pool, which the drain acquires per call: they are not
      !! components of the slot, not mapped by `enter_data` and not counted in `bytes`.  The list
      !! is frozen here: a tracer registered after this call is never advected by the drain.  A
      !! second call rebuilds the list (before the device mapping only).
      class(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      integer, intent(in) :: nbc
         !! Slots per flux/update launch (the face-flux buffers' depth).
      integer :: it, n, nx, ny, nz
      this%ntb = 0
      if (.not. (this%windowed_advection .and. this%tracer_h3)) return
      if (.not. allocated(ms%tracers)) return
      if (.not. allocated(this%hprev_work)) return
      nx = size(this%hprev_work, 1)
      ny = size(this%hprev_work, 2)
      nz = size(this%hprev_work, 3)
      n = 0
      do it = 1, size(ms%tracers)
         if (ms%tracers(it)%do_horizontal_advection) n = n + 1
      end do
      if (allocated(this%tb_it)) deallocate (this%tb_it)
      if (allocated(this%tb_bud)) deallocate (this%tb_bud)
      if (n == 0) return
      allocate (this%tb_it(n), this%tb_bud(n), source=0)
      n = 0
      do it = 1, size(ms%tracers)
         if (.not. ms%tracers(it)%do_horizontal_advection) cycle
         n = n + 1
         this%tb_it(n) = it
         select case (ms%tracers(it)%budget_id)
         case (TRACER_BUDGET_HEAT)
            this%tb_bud(n) = 1
         case (TRACER_BUDGET_SALT)
            this%tb_bud(n) = 2
         case default
            this%tb_bud(n) = 0
         end select
      end do
      this%ntb = n
      this%nbc = max(1, min(nbc, n))
      ! The packed tracers `trb(nx,ny,nz,ntb)` and the per-launch face fluxes
      ! `fbx(nx+1,ny,nz,nbc)` / `fby(nx,ny+1,nz,nbc)` are drain call scratch (field pool).
      call field_pool_reserve(drain_fp_real(nx, ny, nz, this%ntb, this%nbc), 0_int64)
   end subroutine continuity_batch_setup

   pure subroutine drain_flux_x_h3_batch(nx, ny, nz, nb, areaT, uhh, hprev, trb, wet_T, F)
      !! `drain_swept_flux_x_h3` for all `nb` packed tracers in one launch: the face transport,
      !! donor and swept volume are read once per face, then each tracer's H3 flux.
      integer, intent(in) :: nx, ny, nz, nb
      real(wp), intent(in) :: areaT(nx, ny), uhh(nx + 1, ny, nz), hprev(nx, ny, nz)
      real(wp), intent(in) :: trb(nx, ny, nz, nb), wet_T(nx, ny)
      real(wp), intent(inout) :: F(nx + 1, ny, nz, nb)
      integer :: i, j, k, t, ic, im, ip
      real(wp) :: u, vol, t0, tm, tp, w3
      !$acc kernels async(1)
      do concurrent(t=1:nb, k=1:nz, j=1:ny)
         F(1, j, k, t) = 0.0_wp
         F(nx + 1, j, k, t) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(u, vol, t0, tm, tp, w3, ic, im, ip, t)
         u = uhh(i, j, k)
         if (u == 0.0_wp) then
            !$acc loop seq
            do t = 1, nb
               F(i, j, k, t) = 0.0_wp
            end do
         else
            if (u > 0.0_wp) then
               ic = i - 1
            else
               ic = i
            end if
            im = max(ic - 1, 1)
            ip = min(ic + 1, nx)
            vol = max(areaT(ic, j)*hprev(ic, j, k), DRAIN_MIN_VOL)
            w3 = wet_T(im, j)*wet_T(ic, j)*wet_T(ip, j)
            if (ic - 1 < 1 .or. ic + 1 > nx) w3 = 0.0_wp
            !$acc loop seq
            do t = 1, nb
               t0 = trb(ic, j, k, t)
               tm = ppm_mirror_h(trb(im, j, k, t), t0, wet_T(im, j))
               tp = ppm_mirror_h(trb(ip, j, k, t), t0, wet_T(ip, j))
               F(i, j, k, t) = ppm_h3_face_flux(tm, t0, tp, w3, u, abs(u)/vol)
            end do
         end if
      end do
      !$acc end kernels
   end subroutine drain_flux_x_h3_batch

   pure subroutine drain_flux_y_h3_batch(nx, ny, nz, nb, areaT, uhh, hprev, trb, wet_T, F)
      !! Meridional twin of `drain_flux_x_h3_batch`.
      integer, intent(in) :: nx, ny, nz, nb
      real(wp), intent(in) :: areaT(nx, ny), uhh(nx, ny + 1, nz), hprev(nx, ny, nz)
      real(wp), intent(in) :: trb(nx, ny, nz, nb), wet_T(nx, ny)
      real(wp), intent(inout) :: F(nx, ny + 1, nz, nb)
      integer :: i, j, k, t, jc, jm, jp
      real(wp) :: u, vol, t0, tm, tp, w3
      !$acc kernels async(1)
      do concurrent(t=1:nb, k=1:nz, i=1:nx)
         F(i, 1, k, t) = 0.0_wp
         F(i, ny + 1, k, t) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(u, vol, t0, tm, tp, w3, jc, jm, jp, t)
         u = uhh(i, j, k)
         if (u == 0.0_wp) then
            !$acc loop seq
            do t = 1, nb
               F(i, j, k, t) = 0.0_wp
            end do
         else
            if (u > 0.0_wp) then
               jc = j - 1
            else
               jc = j
            end if
            jm = max(jc - 1, 1)
            jp = min(jc + 1, ny)
            vol = max(areaT(i, jc)*hprev(i, jc, k), DRAIN_MIN_VOL)
            w3 = wet_T(i, jm)*wet_T(i, jc)*wet_T(i, jp)
            if (jc - 1 < 1 .or. jc + 1 > ny) w3 = 0.0_wp
            !$acc loop seq
            do t = 1, nb
               t0 = trb(i, jc, k, t)
               tm = ppm_mirror_h(trb(i, jm, k, t), t0, wet_T(i, jm))
               tp = ppm_mirror_h(trb(i, jp, k, t), t0, wet_T(i, jp))
               F(i, j, k, t) = ppm_h3_face_flux(tm, t0, tp, w3, u, abs(u)/vol)
            end do
         end if
      end do
      !$acc end kernels
   end subroutine drain_flux_y_h3_batch

   pure subroutine drain_update_x_batch(nx, ny, nz, nb, iareaT, F, uhh, hprev, w, bud, trb, heat_adv, salt_adv)
      !! `drain_update_tracer_x[_budget]` for all packed tracers in one launch (a cell with no
      !! transport on either face is skipped once for all of them).  Slot `t` books its flux
      !! divergence into the heat (`bud = 1`) or salt (`bud = 2`) budget, exactly as before.
      integer, intent(in) :: nx, ny, nz, nb
      real(wp), intent(in) :: iareaT(nx, ny), F(nx + 1, ny, nz, nb), uhh(nx + 1, ny, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: w
      integer, intent(in) :: bud(nb)
      real(wp), intent(inout) :: trb(nx, ny, nz, nb), heat_adv(nx, ny, nz), salt_adv(nx, ny, nz)
      integer :: i, j, k, t
      real(wp) :: div_u, div_f, h_new
      !$acc kernels async(1)
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_u, div_f, h_new, t)
         if (uhh(i, j, k) == 0.0_wp .and. uhh(i + 1, j, k) == 0.0_wp) cycle
         div_u = (uhh(i + 1, j, k) - uhh(i, j, k))*iareaT(i, j)
         h_new = hprev(i, j, k) - div_u
         !$acc loop seq
         do t = 1, nb
            if (bud(t) == 0) then
               if (h_new > H_DIV_EPS) then
                  div_f = (F(i + 1, j, k, t) - F(i, j, k, t))*iareaT(i, j)
                  trb(i, j, k, t) = trb(i, j, k, t) + (trb(i, j, k, t)*div_u - div_f)/h_new
               end if
            else
               div_f = (F(i + 1, j, k, t) - F(i, j, k, t))*iareaT(i, j)
               if (h_new > H_DIV_EPS) then
                  trb(i, j, k, t) = trb(i, j, k, t) + (trb(i, j, k, t)*div_u - div_f)/h_new
               end if
               if (bud(t) == 1) then
                  heat_adv(i, j, k) = heat_adv(i, j, k) - w*div_f
               else
                  salt_adv(i, j, k) = salt_adv(i, j, k) - w*div_f
               end if
            end if
         end do
      end do
      !$acc end kernels
   end subroutine drain_update_x_batch

   pure subroutine drain_update_y_batch(nx, ny, nz, nb, iareaT, F, uhh, hprev, w, bud, trb, heat_adv, salt_adv)
      !! Meridional twin of `drain_update_x_batch`.
      integer, intent(in) :: nx, ny, nz, nb
      real(wp), intent(in) :: iareaT(nx, ny), F(nx, ny + 1, nz, nb), uhh(nx, ny + 1, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: w
      integer, intent(in) :: bud(nb)
      real(wp), intent(inout) :: trb(nx, ny, nz, nb), heat_adv(nx, ny, nz), salt_adv(nx, ny, nz)
      integer :: i, j, k, t
      real(wp) :: div_u, div_f, h_new
      !$acc kernels async(1)
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_u, div_f, h_new, t)
         if (uhh(i, j, k) == 0.0_wp .and. uhh(i, j + 1, k) == 0.0_wp) cycle
         div_u = (uhh(i, j + 1, k) - uhh(i, j, k))*iareaT(i, j)
         h_new = hprev(i, j, k) - div_u
         !$acc loop seq
         do t = 1, nb
            if (bud(t) == 0) then
               if (h_new > H_DIV_EPS) then
                  div_f = (F(i, j + 1, k, t) - F(i, j, k, t))*iareaT(i, j)
                  trb(i, j, k, t) = trb(i, j, k, t) + (trb(i, j, k, t)*div_u - div_f)/h_new
               end if
            else
               div_f = (F(i, j + 1, k, t) - F(i, j, k, t))*iareaT(i, j)
               if (h_new > H_DIV_EPS) then
                  trb(i, j, k, t) = trb(i, j, k, t) + (trb(i, j, k, t)*div_u - div_f)/h_new
               end if
               if (bud(t) == 1) then
                  heat_adv(i, j, k) = heat_adv(i, j, k) - w*div_f
               else
                  salt_adv(i, j, k) = salt_adv(i, j, k) - w*div_f
               end if
            end if
         end do
      end do
      !$acc end kernels
   end subroutine drain_update_y_batch

   subroutine drain_refresh_batch(this, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n, dir)
      !! `drain_refresh_tracers` on the packed tracers: one batched exchange, then each slot's
      !! local wrap + fold, direction-split the same way (`dir` 1: y ghosts, 2: x ghosts, 0: all).
      type(continuity_t), intent(inout) :: this
      integer, intent(in) :: nx, ny, nz, nx_phys, ny_phys, nghost
      logical, intent(in) :: per_x, per_y, fold_n
      integer, intent(in), optional :: dir
      integer :: t, d
      logical :: wx, wy, wf
      d = 0
      if (present(dir)) d = dir
      wx = per_x .and. d /= 1
      wy = per_y .and. d /= 2
      wf = fold_n .and. d /= 2
      if (drain_do_halo()) then
         if (d == 0) then
            call ocean_halo_exchange_centre_batch(this%trb, nz, this%ntb)
         else
            call ocean_halo_exchange_centre_batch(this%trb, nz, this%ntb, only_pass=3 - d)
         end if
      end if
      do t = 1, this%ntb
         call drain_wrap_centre(this%trb(:, :, :, t), nx, ny, nz, nx_phys, ny_phys, &
                                nghost, wx, wy, wf, skip_halo=.true.)
      end do
   end subroutine drain_refresh_batch

   subroutine drain_refresh_tracers(ms, nx, ny, nz, nx_phys, ny_phys, nghost, per_x, per_y, fold_n, dir)
      !! `drain_wrap_centre` on every horizontally advected tracer, with the inter-rank part as ONE
      !! batched exchange (one message per neighbour per pass instead of one per tracer).
      !! `dir` (optional) refreshes only the ghosts the NEXT 1-D sweep reads: 1 = after the x
      !! half-pass, the y ghosts (south/north exchange, periodic-y wrap, the fold); 2 = after the y
      !! half-pass, the x ghosts (east/west exchange, periodic-x wrap).  An owned cell's sweep
      !! reads only its own row (x) or column (y), so the other direction's ghosts feed nothing
      !! but ghost cells, which every later refresh overwrites; the drain ends with a full one.
      integer, intent(in) :: nx, ny, nz, nx_phys, ny_phys, nghost
      type(multilayer_state_t), intent(inout) :: ms
      logical, intent(in) :: per_x, per_y, fold_n
      integer, intent(in), optional :: dir
      integer :: it, d
      logical :: wx, wy, wf
      if (.not. allocated(ms%tracers)) return
      d = 0
      if (present(dir)) d = dir
      wx = per_x .and. d /= 1
      wy = per_y .and. d /= 2
      wf = fold_n .and. d /= 2
      if (drain_do_halo()) then
         if (d == 0) then
            call ocean_halo_exchange_centre_tracers(ms, nz, include_h=.false., advected_only=.true.)
         else
            call ocean_halo_exchange_centre_tracers(ms, nz, include_h=.false., advected_only=.true., &
                                                    only_pass=3 - d)
         end if
      end if
      do it = 1, size(ms%tracers)
         if (.not. allocated(ms%tracers(it)%c)) cycle
         if (.not. ms%tracers(it)%do_horizontal_advection) cycle
         call drain_wrap_centre(ms%tracers(it)%c, nx, ny, nz, nx_phys, ny_phys, &
                                nghost, wx, wy, wf, skip_halo=.true.)
      end do
   end subroutine drain_refresh_tracers

   function drain_do_halo(skip_halo) result(do_halo)
      !! True when this drain field needs an inter-rank exchange: the run is
      !! decomposed and the caller did not mark the field locally recomputable.
      logical, intent(in), optional :: skip_halo
      logical :: do_halo
      do_halo = ocean_halo_is_decomposed_x() .or. ocean_halo_is_decomposed_y()
      if (present(skip_halo)) then
         if (skip_halo) do_halo = .false.
      end if
   end function drain_do_halo

   subroutine drain_wrap_centre(fld, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n, no_wait, skip_halo)
      !! Inter-rank halo exchange (decomposed runs only), then periodic wrap
      !! (+ north fold) of a cell-centred drain field.  The exchange precedes the
      !! wrap so seams read exchanged ghosts; on one rank the wrap is the whole path.
      !! `skip_halo`: the ghost band is recomputed locally, so only the wrap runs.
      !! `no_wait`: when .true. and not folding, the periodic wrap is issued async
      !! on queue 1 (no sync), so callers can batch wraps before one `!$acc wait(1)`.
      !! Ignored when `fold_n`, since the fold reads the wrapped field.
      integer, intent(in) :: nx, ny, nz, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: fld(nx, ny, nz)
      logical, intent(in) :: per_x, per_y, fold_n
      logical, intent(in), optional :: no_wait
      logical, intent(in), optional :: skip_halo
      logical :: nw
      if (drain_do_halo(skip_halo)) call ocean_halo_centre(fld, nz)
      nw = .false.
      if (present(no_wait)) nw = no_wait .and. .not. fold_n
      if (per_x .or. per_y) then
         call ocean_periodic_wrap_centre_3d(fld, nx, ny, nz, &
                                            nx_phys, ny_phys, nghost, per_x, per_y, no_wait=nw)
      end if
      if (fold_n) call ocean_fold_north_centre(fld, nx, ny, nz, nx_phys, ny_phys, nghost)
   end subroutine drain_wrap_centre

   subroutine drain_wrap_face_x(fld, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n, skip_halo)
      !! Halo exchange (decomposed runs) + periodic wrap (+ north fold) of an
      !! x-face drain field (nx+1,ny,nz).  See `drain_wrap_centre`.
      integer, intent(in) :: nx, ny, nz, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: fld(nx + 1, ny, nz)
      logical, intent(in) :: per_x, per_y, fold_n
      logical, intent(in), optional :: skip_halo
      if (drain_do_halo(skip_halo)) call ocean_halo_face_x(fld, nz)
      if (per_x .or. per_y) then
         call ocean_periodic_wrap_face_x_3d(fld, nx + 1, ny, nz, &
                                            nx_phys, ny_phys, nghost, per_x, per_y)
      end if
      if (fold_n) call ocean_fold_north_u_face(fld, nx + 1, ny, nz, nx_phys, ny_phys, nghost)
   end subroutine drain_wrap_face_x

   subroutine drain_wrap_face_y(fld, nx, ny, nz, nx_phys, ny_phys, nghost, &
                                per_x, per_y, fold_n, skip_halo)
      !! Halo exchange (decomposed runs) + periodic wrap (+ north fold) of a
      !! y-face drain field (nx,ny+1,nz).  See `drain_wrap_centre`.
      integer, intent(in) :: nx, ny, nz, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: fld(nx, ny + 1, nz)
      logical, intent(in) :: per_x, per_y, fold_n
      logical, intent(in), optional :: skip_halo
      if (drain_do_halo(skip_halo)) call ocean_halo_face_y(fld, nz)
      if (per_x .or. per_y) then
         call ocean_periodic_wrap_face_y_3d(fld, nx, ny + 1, nz, &
                                            nx_phys, ny_phys, nghost, per_x, per_y)
      end if
      if (fold_n) call ocean_fold_north_v_face(fld, nx, ny + 1, nz, nx_phys, ny_phys, nghost)
   end subroutine drain_wrap_face_y

   ! ====================================================================
   ! Drain compute kernels (flat-impl, explicit-shape, do concurrent).
   ! Face convention: x-face i lies between cell (i-1) and cell (i);
   ! positive uhtr(i) ⇒ rightward ⇒ donor = cell (i-1).  Mirrors the
   ! every-step advect (divergence c(i) -= (F(i+1)-F(i))·iareaT/h).
   ! Transport (uhr/uhh) and the limiter work in area-weighted VOLUME
   ! (m^3); thickness `hprev_work` is m; `Vprev = areaT·hprev_work`.
   ! ====================================================================

   pure subroutine drain_carry_transport(nx, ny, nz, uhr_x, uhr_y, uhtr, vhtr, ncarry)
      !! uhtr <- uhr_x, vhtr <- uhr_y (the transport the pass cap left
      !! undrained) and count the faces where it is non-zero.  Interior faces
      !! only (2..nx / 2..ny): the boundary faces are never drained
      !! (`drain_limit_*` forces them to zero), so they are zeroed as before
      !! rather than carried forever.  A fully drained window yields exactly
      !! 0.0 everywhere (`uhr - uhh` with `uhh == uhr`), so it is unchanged.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: uhr_x(nx + 1, ny, nz), uhr_y(nx, ny + 1, nz)
      real(wp), intent(inout) :: uhtr(nx + 1, ny, nz), vhtr(nx, ny + 1, nz)
      integer(int64), intent(out) :: ncarry
      integer :: i, j, k
      integer(int64) :: nc
      nc = 0_int64
      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1) reduce(+:nc)
         if (i == 1 .or. i == nx + 1) then
            uhtr(i, j, k) = 0.0_wp
         else
            uhtr(i, j, k) = uhr_x(i, j, k)
            if (uhr_x(i, j, k) /= 0.0_wp) nc = nc + 1_int64
         end if
      end do
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx) reduce(+:nc)
         if (j == 1 .or. j == ny + 1) then
            vhtr(i, j, k) = 0.0_wp
         else
            vhtr(i, j, k) = uhr_y(i, j, k)
            if (uhr_y(i, j, k) /= 0.0_wp) nc = nc + 1_int64
         end if
      end do
      ncarry = nc
   end subroutine drain_carry_transport

   pure subroutine drain_reconstruct_hprev(nx, ny, nz, areaT, iareaT, h_end, &
                                           uhtr, vhtr, hprev)
      !! hprev = max(0, areaT·h_end + div(uhtr,vhtr)) · iareaT, then the
      !! vanishing-layer hatch `hprev += max(0, 1e-13·hprev − h_end)`
      !! (Adcroft & Hallberg 2006; reuse of VANISHING_LAYER_TOL thinking).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: areaT(nx, ny), iareaT(nx, ny)
      real(wp), intent(in) :: h_end(nx, ny, nz)
      real(wp), intent(in) :: uhtr(nx + 1, ny, nz)
      real(wp), intent(in) :: vhtr(nx, ny + 1, nz)
      real(wp), intent(inout) :: hprev(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: vol, eps_h
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(vol, eps_h)
         vol = areaT(i, j)*h_end(i, j, k) &
               + (uhtr(i + 1, j, k) - uhtr(i, j, k)) &
               + (vhtr(i, j + 1, k) - vhtr(i, j, k))
         hprev(i, j, k) = max(0.0_wp, vol)*iareaT(i, j)
         eps_h = max(0.0_wp, 1.0e-13_wp*hprev(i, j, k) - h_end(i, j, k))
         hprev(i, j, k) = hprev(i, j, k) + eps_h
      end do
   end subroutine drain_reconstruct_hprev

   pure subroutine drain_avail_limit(nx, ny, nz, areaT, h_min, h_end, &
                                     uhtr, vhtr, scratch)
      !! Conservative upfront availability limiter on the window transports
      !! `uhtr/vhtr`, applied BEFORE `drain_reconstruct_hprev`: keeps every cell's
      !! reconstructed window-start volume >= areaT·h_min, so the non-conservative
      !! `max(0,·)` clamp and vanishing-layer hatch never fire.
      !!   vol = areaT·h_end + (uhtr(i+1)-uhtr(i)) + (vhtr(j+1)-vhtr(j)) >= areaT·h_min
      !! Thin z* layers under Fox-Kemper (2008, 2011) overturning can overdraw.  One
      !! FCT inflow-scaling pass per call (caller loops `AVAIL_MAX_PASS` with a seam
      !! re-wrap of `scratch`); the same limited transport feeds reconstruction and
      !! sub-cycle, so Σ(areaT·h·c) is conserved.  Inert when no cell is short.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: h_min
      real(wp), intent(in) :: h_end(nx, ny, nz)
      real(wp), intent(inout) :: uhtr(nx + 1, ny, nz)
      real(wp), intent(inout) :: vhtr(nx, ny + 1, nz)
      real(wp), intent(inout) :: scratch(nx, ny, nz)
         !! Per-cell inflow scale factor in [0,1] (centre-shaped slot).
      integer :: i, j, k
      real(wp) :: vol, vmin, inflow, deficit, sfac
      ! ---- Per-cell inflow scale factor ----
      do concurrent(k=1:nz, j=1:ny, i=1:nx) &
         local(vol, vmin, inflow, deficit)
         vmin = areaT(i, j)*h_min
         vol = areaT(i, j)*h_end(i, j, k) &
               + (uhtr(i + 1, j, k) - uhtr(i, j, k)) &
               + (vhtr(i, j + 1, k) - vhtr(i, j, k))
         ! Inflow into this cell across its four faces (volume, ≥ 0):
         !   west  face uhtr(i)   inflow if > 0
         !   east  face uhtr(i+1) inflow if < 0
         !   south face vhtr(j)   inflow if > 0
         !   north face vhtr(j+1) inflow if < 0
         inflow = max(0.0_wp, uhtr(i, j, k)) &
                  + max(0.0_wp, -uhtr(i + 1, j, k)) &
                  + max(0.0_wp, vhtr(i, j, k)) &
                  + max(0.0_wp, -vhtr(i, j + 1, k))
         if (vol < vmin .and. inflow > 0.0_wp) then
            deficit = vmin - vol
            scratch(i, j, k) = max(0.0_wp, (inflow - deficit)/inflow)
         else
            scratch(i, j, k) = 1.0_wp
         end if
      end do
   end subroutine drain_avail_limit

   pure subroutine drain_avail_scale_x(nx, ny, nz, scratch, uhtr)
      !! Scale each interior x-face transport by its INFLOW-receiving cell's
      !! factor (drain_avail_limit step 2).  Face i between cell (i-1) and
      !! cell (i): uhtr(i)>0 ⇒ receiver i, uhtr(i)<0 ⇒ receiver i-1.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: scratch(nx, ny, nz)
      real(wp), intent(inout) :: uhtr(nx + 1, ny, nz)
      integer :: i, j, k
      real(wp) :: sfac
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(sfac)
         if (uhtr(i, j, k) > 0.0_wp) then
            sfac = scratch(i, j, k)
         else if (uhtr(i, j, k) < 0.0_wp) then
            sfac = scratch(i - 1, j, k)
         else
            sfac = 1.0_wp
         end if
         uhtr(i, j, k) = uhtr(i, j, k)*sfac
      end do
   end subroutine drain_avail_scale_x

   pure subroutine drain_avail_scale_y(nx, ny, nz, scratch, vhtr)
      !! Meridional analogue of drain_avail_scale_x.  Face j between cell
      !! (j-1) and cell (j): vhtr(j)>0 ⇒ receiver j, vhtr(j)<0 ⇒ receiver j-1.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: scratch(nx, ny, nz)
      real(wp), intent(inout) :: vhtr(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: sfac
      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(sfac)
         if (vhtr(i, j, k) > 0.0_wp) then
            sfac = scratch(i, j, k)
         else if (vhtr(i, j, k) < 0.0_wp) then
            sfac = scratch(i, j - 1, k)
         else
            sfac = 1.0_wp
         end if
         vhtr(i, j, k) = vhtr(i, j, k)*sfac
      end do
   end subroutine drain_avail_scale_y

   pure subroutine tracer_window_latch(this, ms, nx, ny, nz, latch_start)
      !! THE windowed-advection LATCH (step 1 of a stage; `tracer_window_hold`
      !! is step 2): snapshot the pre-stage thickness `ms%h_layer` into
      !! `this%hprev_work` and, on the first accumulate stage of a window
      !! (`latch_start`), also the window-start thickness `this%h_win_start`
      !! the drain uses to undo the hold exactly.  With `tracer_window_hold`
      !! and `tracer_window_release` this is the whole `h`-bookkeeping of the
      !! windowed hold, which a concentration-valued prognostic does not need.
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      integer, intent(in) :: nx, ny, nz
      logical, intent(in) :: latch_start
         !! `.true.` on the first accumulate stage of a window.
      if (latch_start) call drain_copy_3d(nx, ny, nz, ms%h_layer, this%h_win_start)
      call drain_copy_3d(nx, ny, nz, ms%h_layer, this%hprev_work)
   end subroutine tracer_window_latch

   pure subroutine tracer_window_hold(this, ms, nx, ny, nz, w)
      !! THE windowed-advection HOLD (step 2 of a stage; the latch that fills
      !! `hprev_work` with the pre-stage thickness is step 1).  The horizontal
      !! tracer advect is deferred to the end-of-window drain, so `c` does not
      !! move while `h_layer` does.  Heat/salt record the console-total change
      !! `Σ c·δh` in their horizontal-advection budget with weight `w`, so the
      !! console closes at every report (`drain_hold_budget`).  Tracers with no
      !! budget slot need nothing: there is no content to rescale.
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: w
         !! Budget weight on the recorded content change.
      integer :: it

      if (.not. allocated(ms%tracers)) return
      do it = 1, size(ms%tracers)
         if (.not. allocated(ms%tracers(it)%c)) cycle
         if (.not. ms%tracers(it)%do_horizontal_advection) cycle
         select case (ms%tracers(it)%budget_id)
         case (TRACER_BUDGET_HEAT)
            call drain_hold_budget(nx, ny, nz, ms%h_layer, this%hprev_work, &
                                   w, ms%tracers(it)%c, ms%heat_budget_horiz_adv)
         case (TRACER_BUDGET_SALT)
            call drain_hold_budget(nx, ny, nz, ms%h_layer, this%hprev_work, &
                                   w, ms%tracers(it)%c, ms%salt_budget_horiz_adv)
         case default
         end select
      end do
   end subroutine tracer_window_hold

   pure subroutine tracer_window_release(this, ms, nx, ny, nz, w)
      !! THE windowed-advection RELEASE: the budget inverse of the accumulated
      !! `tracer_window_hold` calls.  The drain consumes the frozen
      !! concentration against the window-START thickness `this%h_win_start`,
      !! so the accumulated `Σ c·δh` records are cancelled here.  Budget weight
      !! `w` is the post-`rk2_average` one, so hold and release cancel exactly.
      type(continuity_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: w
         !! Budget weight on the recorded content change.
      integer :: it

      if (.not. allocated(ms%tracers)) return
      do it = 1, size(ms%tracers)
         if (.not. allocated(ms%tracers(it)%c)) cycle
         if (.not. ms%tracers(it)%do_horizontal_advection) cycle
         select case (ms%tracers(it)%budget_id)
         case (TRACER_BUDGET_HEAT)
            call drain_hold_budget(nx, ny, nz, this%h_win_start, ms%h_layer, &
                                   w, ms%tracers(it)%c, ms%heat_budget_horiz_adv)
         case (TRACER_BUDGET_SALT)
            call drain_hold_budget(nx, ny, nz, this%h_win_start, ms%h_layer, &
                                   w, ms%tracers(it)%c, ms%salt_budget_horiz_adv)
         case default
         end select
      end do
   end subroutine tracer_window_release

   pure subroutine drain_hold_budget(nx, ny, nz, h_new, h_old, w, c, budget_adv)
      !! Closed-budget record of a concentration HOLD.  On the windowed path
      !! (`dt_tracer_advect_ratio > 1`) `c` is not touched while `h` moves (frozen
      !! until the end-of-window drain, Griffies et al. 2020), but the console
      !! total `Σ h·c` moves by `Σ c·δh`, so it is recorded:
      !!   `budget_adv += w·(c·h_new - c·h_old)`.
      !! The un-hold at the drain calls this with the thicknesses swapped, so hold
      !! and release cancel.  `w` is `DRAIN_BUDGET_IN_STAGE_WEIGHT` per stage, or
      !! `DRAIN_BUDGET_POST_AVERAGE_WEIGHT` for the release after `rk2_average`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_new(nx, ny, nz), h_old(nx, ny, nz)
      real(wp), intent(in) :: w
      real(wp), intent(in) :: c(nx, ny, nz)
      real(wp), intent(inout) :: budget_adv(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: p_new, p_old
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(p_new, p_old)
         p_new = c(i, j, k)*h_new(i, j, k)
         p_old = c(i, j, k)*h_old(i, j, k)
         budget_adv(i, j, k) = budget_adv(i, j, k) + w*(p_new - p_old)
      end do
   end subroutine drain_hold_budget

   pure subroutine drain_copy_3d(n1, n2, n3, src, dst)
      !! dst = src (explicit-shape device copy).
      integer, intent(in) :: n1, n2, n3
      real(wp), intent(in) :: src(n1, n2, n3)
      real(wp), intent(inout) :: dst(n1, n2, n3)
      integer :: i, j, k
      do concurrent(k=1:n3, j=1:n2, i=1:n1)
         dst(i, j, k) = src(i, j, k)
      end do
   end subroutine drain_copy_3d

   pure subroutine drain_subtract_3d(n1, n2, n3, sub, fld)
      !! fld = fld - sub  (uhr -= uhh).
      integer, intent(in) :: n1, n2, n3
      real(wp), intent(in) :: sub(n1, n2, n3)
      real(wp), intent(inout) :: fld(n1, n2, n3)
      integer :: i, j, k
      do concurrent(k=1:n3, j=1:n2, i=1:n1)
         fld(i, j, k) = fld(i, j, k) - sub(i, j, k)
      end do
   end subroutine drain_subtract_3d

   pure subroutine drain_limit_x(nx, ny, nz, areaT, h_min, uhr_x, hprev, uhh_x)
      !! MOM6 hup/hlos/min_h two-test limiter on the zonal face transport
      !! (volume units).  Face i between cell (i-1) and cell (i).
      !! Positive flow (uhr_x(i) > 0), donor = cell (i-1):
      !!   hup  = areaT(i-1)·hprev(i-1) − areaT(i-1)·min_h
      !!   hlos = max(0, −uhr_x(i-1))   (already-committed outflow via the
      !!          donor's OTHER (west) face)
      !!   cap when (hup−hlos)−uhr < 0 AND 0.5·hup−uhr < 0.
      !! Negative flow mirror, donor = cell (i).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: h_min
      real(wp), intent(in) :: uhr_x(nx + 1, ny, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(inout) :: uhh_x(nx + 1, ny, nz)
      integer :: i, j, k
      real(wp) :: uhr, hup, hlos
      ! Interior faces 2..nx (each has a left cell i-1 and right cell i).
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(uhr, hup, hlos)
         uhr = uhr_x(i, j, k)
         if (uhr > 0.0_wp) then
            hup = areaT(i - 1, j)*hprev(i - 1, j, k) - areaT(i - 1, j)*h_min
            hlos = max(0.0_wp, -uhr_x(i - 1, j, k))
            if (((hup - hlos) - uhr < 0.0_wp) .and. (0.5_wp*hup - uhr < 0.0_wp)) then
               uhh_x(i, j, k) = max(0.0_wp, max(0.5_wp*hup, hup - hlos))
            else
               uhh_x(i, j, k) = uhr
            end if
         else if (uhr < 0.0_wp) then
            hup = areaT(i, j)*hprev(i, j, k) - areaT(i, j)*h_min
            hlos = max(0.0_wp, uhr_x(i + 1, j, k))
            if (((hup - hlos) + uhr < 0.0_wp) .and. (0.5_wp*hup + uhr < 0.0_wp)) then
               uhh_x(i, j, k) = -max(0.0_wp, max(0.5_wp*hup, hup - hlos))
            else
               uhh_x(i, j, k) = uhr
            end if
         else
            uhh_x(i, j, k) = 0.0_wp
         end if
      end do
      ! Boundary faces 1 and nx+1: no interior donor on one side ⇒ no flux.
      do concurrent(k=1:nz, j=1:ny)
         uhh_x(1, j, k) = 0.0_wp
         uhh_x(nx + 1, j, k) = 0.0_wp
      end do
   end subroutine drain_limit_x

   pure subroutine drain_limit_y(nx, ny, nz, areaT, h_min, uhr_y, hprev, uhh_y)
      !! Meridional analogue of drain_limit_x.  Face j between cell (i,j-1)
      !! and cell (i,j); positive donor = cell (i,j-1).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: h_min
      real(wp), intent(in) :: uhr_y(nx, ny + 1, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(inout) :: uhh_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: uhr, hup, hlos
      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(uhr, hup, hlos)
         uhr = uhr_y(i, j, k)
         if (uhr > 0.0_wp) then
            hup = areaT(i, j - 1)*hprev(i, j - 1, k) - areaT(i, j - 1)*h_min
            hlos = max(0.0_wp, -uhr_y(i, j - 1, k))
            if (((hup - hlos) - uhr < 0.0_wp) .and. (0.5_wp*hup - uhr < 0.0_wp)) then
               uhh_y(i, j, k) = max(0.0_wp, max(0.5_wp*hup, hup - hlos))
            else
               uhh_y(i, j, k) = uhr
            end if
         else if (uhr < 0.0_wp) then
            hup = areaT(i, j)*hprev(i, j, k) - areaT(i, j)*h_min
            hlos = max(0.0_wp, uhr_y(i, j + 1, k))
            if (((hup - hlos) + uhr < 0.0_wp) .and. (0.5_wp*hup + uhr < 0.0_wp)) then
               uhh_y(i, j, k) = -max(0.0_wp, max(0.5_wp*hup, hup - hlos))
            else
               uhh_y(i, j, k) = uhr
            end if
         else
            uhh_y(i, j, k) = 0.0_wp
         end if
      end do
      do concurrent(k=1:nz, i=1:nx)
         uhh_y(i, 1, k) = 0.0_wp
         uhh_y(i, ny + 1, k) = 0.0_wp
      end do
   end subroutine drain_limit_y

   pure subroutine drain_parabola_x(nx, ny, nz, wet_T, c, aL, aR, a6, uhh)
      !! Rebuild the per-cell zonal CW PPM parabola from the CURRENT Tr = c, on
      !! every pass.  Interior cells (3..nx-2) use the limited PPM edges; the
      !! 2-cell boundary band falls back to PCM (`aL = aR = Tr`, first order), as
      !! `tracer_advect_zonal_one_impl` does near walls.  `a6 = 6·Tr − 3·(aL+aR)`.
      !! Mirror-T at land neighbours; bit-identical for all-wet.
      !! TODO(MOM6-fidelity): MOM6 keeps full PPM up to a true WALL (PCM only at
      !! extrema / masked faces), so the 2 cells nearest a wall are 1st order here.
      !! Periodic seams are unaffected.  Revisit if near-wall diffusion matters.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: c(nx, ny, nz)
      real(wp), intent(inout) :: aL(nx, ny, nz), aR(nx, ny, nz)
         !! `tr` is no longer written (the stencil reads `c` directly); kept for the call shape.
      real(wp), intent(inout) :: a6(nx, ny, nz)
      real(wp), intent(in) :: uhh(nx + 1, ny, nz)
         !! This pass's transport.  The swept flux reads a cell's parabola only when the cell
         !! DONATES to one of its two faces, so a cell that donates to neither gets the cheap PCM
         !! values instead of the 5-point PPM stencil (after the first pass only the few cells
         !! with transport left are rebuilt).
      integer :: i, j, k, ib
      real(wp) :: Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2
      real(wp) :: dh_m1, dh_0, dh_p1, Tr_left, Tr_right

      ! Interior PPM parabola, donor cells only.
      do concurrent(k=1:nz, j=1:ny, i=3:nx - 2) &
         local(Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2, dh_m1, dh_0, dh_p1, Tr_left, Tr_right)
         if (.not. (uhh(i, j, k) < 0.0_wp .or. uhh(i + 1, j, k) > 0.0_wp)) then
            ! Donates to neither face this pass: the swept flux never reads it.  Store the
            ! cheap PCM values anyway so the arrays are always fully defined.
            aL(i, j, k) = c(i, j, k)
            aR(i, j, k) = c(i, j, k)
            a6(i, j, k) = 0.0_wp
         else
            Tr_0 = c(i, j, k)
            Tr_m1 = ppm_mirror_h(c(i - 1, j, k), Tr_0, wet_T(i - 1, j))
            Tr_p1 = ppm_mirror_h(c(i + 1, j, k), Tr_0, wet_T(i + 1, j))
            Tr_m2 = ppm_mirror_h(c(i - 2, j, k), Tr_m1, wet_T(i - 2, j))
            Tr_p2 = ppm_mirror_h(c(i + 2, j, k), Tr_p1, wet_T(i + 2, j))
            call ppm_limited_slope(Tr_m2, Tr_m1, Tr_0, dh_m1)
            call ppm_limited_slope(Tr_m1, Tr_0, Tr_p1, dh_0)
            call ppm_limited_slope(Tr_0, Tr_p1, Tr_p2, dh_p1)
            dh_0 = dh_0*wet_T(i - 1, j)*wet_T(i, j)*wet_T(i + 1, j)
            Tr_left = 0.5_wp*(Tr_m1 + Tr_0) - (dh_0 - dh_m1)/6.0_wp
            Tr_right = 0.5_wp*(Tr_0 + Tr_p1) - (dh_p1 - dh_0)/6.0_wp
            call ppm_cell_limiter(Tr_0, Tr_left, Tr_right)
            aL(i, j, k) = Tr_left
            aR(i, j, k) = Tr_right
            a6(i, j, k) = 6.0_wp*Tr_0 - 3.0_wp*(Tr_left + Tr_right)
         end if
      end do
      ! Boundary band (i=1,2 and nx-1,nx): PCM donor (aL=aR=c, a6=0) -- the four columns only.
      do concurrent(k=1:nz, j=1:ny, ib=1:4) local(i)
         i = merge(ib, nx - 4 + ib, ib <= 2)
         aL(i, j, k) = c(i, j, k)
         aR(i, j, k) = c(i, j, k)
         a6(i, j, k) = 0.0_wp
      end do
   end subroutine drain_parabola_x

   pure subroutine drain_parabola_y(nx, ny, nz, wet_T, c, aL, aR, a6, uhh)
      !! Meridional analogue of drain_parabola_x.  aL = south-edge,
      !! aR = north-edge value of each cell.  Mirror-T at land
      !! neighbours (C2); bit-identical for all-wet.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: c(nx, ny, nz)
      real(wp), intent(inout) :: aL(nx, ny, nz), aR(nx, ny, nz)
         !! `tr` is no longer written (the stencil reads `c` directly); kept for the call shape.
      real(wp), intent(inout) :: a6(nx, ny, nz)
      real(wp), intent(in) :: uhh(nx, ny + 1, nz)
         !! This pass's transport.  The swept flux reads a cell's parabola only when the cell
         !! DONATES to one of its two faces, so a cell that donates to neither gets the cheap PCM
         !! values instead of the 5-point PPM stencil (after the first pass only the few cells
         !! with transport left are rebuilt).
      integer :: i, j, k, jb
      real(wp) :: Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2
      real(wp) :: dh_m1, dh_0, dh_p1, Tr_left, Tr_right

      do concurrent(k=1:nz, j=3:ny - 2, i=1:nx) &
         local(Tr_m2, Tr_m1, Tr_0, Tr_p1, Tr_p2, dh_m1, dh_0, dh_p1, Tr_left, Tr_right)
         if (.not. (uhh(i, j, k) < 0.0_wp .or. uhh(i, j + 1, k) > 0.0_wp)) then
            ! Donates to neither face this pass: the swept flux never reads it.  Store the
            ! cheap PCM values anyway so the arrays are always fully defined.
            aL(i, j, k) = c(i, j, k)
            aR(i, j, k) = c(i, j, k)
            a6(i, j, k) = 0.0_wp
         else
            Tr_0 = c(i, j, k)
            Tr_m1 = ppm_mirror_h(c(i, j - 1, k), Tr_0, wet_T(i, j - 1))
            Tr_p1 = ppm_mirror_h(c(i, j + 1, k), Tr_0, wet_T(i, j + 1))
            Tr_m2 = ppm_mirror_h(c(i, j - 2, k), Tr_m1, wet_T(i, j - 2))
            Tr_p2 = ppm_mirror_h(c(i, j + 2, k), Tr_p1, wet_T(i, j + 2))
            call ppm_limited_slope(Tr_m2, Tr_m1, Tr_0, dh_m1)
            call ppm_limited_slope(Tr_m1, Tr_0, Tr_p1, dh_0)
            call ppm_limited_slope(Tr_0, Tr_p1, Tr_p2, dh_p1)
            dh_0 = dh_0*wet_T(i, j - 1)*wet_T(i, j)*wet_T(i, j + 1)
            Tr_left = 0.5_wp*(Tr_m1 + Tr_0) - (dh_0 - dh_m1)/6.0_wp
            Tr_right = 0.5_wp*(Tr_0 + Tr_p1) - (dh_p1 - dh_0)/6.0_wp
            call ppm_cell_limiter(Tr_0, Tr_left, Tr_right)
            aL(i, j, k) = Tr_left
            aR(i, j, k) = Tr_right
            a6(i, j, k) = 6.0_wp*Tr_0 - 3.0_wp*(Tr_left + Tr_right)
         end if
      end do
      do concurrent(k=1:nz, jb=1:4, i=1:nx) local(j)
         j = merge(jb, ny - 4 + jb, jb <= 2)
         aL(i, j, k) = c(i, j, k)
         aR(i, j, k) = c(i, j, k)
         a6(i, j, k) = 0.0_wp
      end do
   end subroutine drain_parabola_y

   pure subroutine drain_swept_flux_x(nx, ny, nz, areaT, uhh, hprev, aL, aR, a6, F)
      !! MOM6 swept-average CW parabola flux for the zonal faces.
      !! Face i, donor = cell (i-1) if uhh>0 else cell (i).  Per-pass
      !! Courant CFL = |uhh| / (areaT·hprev) on the donor, clamped [0,1].
      !!   uhh >= 0: F = uhh·( aR − 0.5·CFL·((aR−aL) − a6·(1 − ⅔·CFL)) )
      !!   uhh <  0: F = uhh·( aL + 0.5·CFL·((aR−aL) + a6·(1 − ⅔·CFL)) )
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: uhh(nx + 1, ny, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: aL(nx, ny, nz), aR(nx, ny, nz), a6(nx, ny, nz)
      real(wp), intent(inout) :: F(nx + 1, ny, nz)
      integer :: i, j, k
      real(wp) :: u, cfl, vol, conc
      ! Array-edge faces (1, nx+1) have no donor cell -- the u>0 donor at
      ! face 1 is cell 0 and the u<0 donor at face nx+1 is cell nx+1, both
      ! off the [1,nx] cell arrays.  They feed only ghost cells the caller
      ! re-wraps, so set them to zero.  Explicit do concurrent (not the
      ! F(1,:,:)=0 array-section assignment, which does not reliably
      ! offload under stdpar).
      do concurrent(k=1:nz, j=1:ny)
         F(1, j, k) = 0.0_wp
         F(nx + 1, j, k) = 0.0_wp
      end do
      ! Interior faces 2..nx: the u>0 donor i-1 >= 1 and the u<0 donor i
      ! <= nx are both in range.  (Was i=1:nx+1, which read cell 0 / nx+1
      ! at the edge faces -- a latent OOB that only faults once the array
      ! is page-aligned at large grids.)
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(u, cfl, vol, conc)
         u = uhh(i, j, k)
         if (u > 0.0_wp) then
            vol = max(areaT(i - 1, j)*hprev(i - 1, j, k), DRAIN_MIN_VOL)
            cfl = min(u/vol, 1.0_wp)
            conc = aR(i - 1, j, k) - 0.5_wp*cfl* &
                   ((aR(i - 1, j, k) - aL(i - 1, j, k)) &
                    - a6(i - 1, j, k)*(1.0_wp - (2.0_wp/3.0_wp)*cfl))
            F(i, j, k) = u*conc
         else if (u < 0.0_wp) then
            vol = max(areaT(i, j)*hprev(i, j, k), DRAIN_MIN_VOL)
            cfl = min(-u/vol, 1.0_wp)
            conc = aL(i, j, k) + 0.5_wp*cfl* &
                   ((aR(i, j, k) - aL(i, j, k)) &
                    + a6(i, j, k)*(1.0_wp - (2.0_wp/3.0_wp)*cfl))
            F(i, j, k) = u*conc
         else
            F(i, j, k) = 0.0_wp
         end if
      end do
   end subroutine drain_swept_flux_x

   pure subroutine drain_swept_flux_y(nx, ny, nz, areaT, uhh, hprev, aL, aR, a6, F)
      !! Meridional analogue of drain_swept_flux_x.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: uhh(nx, ny + 1, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: aL(nx, ny, nz), aR(nx, ny, nz), a6(nx, ny, nz)
      real(wp), intent(inout) :: F(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: u, cfl, vol, conc
      ! Array-edge faces (1, ny+1) have no donor cell (cell 0 / ny+1 are
      ! off-array); they feed only re-wrapped ghosts, so zero them.
      ! Explicit do concurrent (not F(:,1,:)=0 array syntax -- offload).
      do concurrent(k=1:nz, i=1:nx)
         F(i, 1, k) = 0.0_wp
         F(i, ny + 1, k) = 0.0_wp
      end do
      ! Interior faces 2..ny: donors j-1 >= 1 (u>0) and j <= ny (u<0) in
      ! range.  (Was j=1:ny+1, reading cell 0 / ny+1 -- latent OOB.)
      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(u, cfl, vol, conc)
         u = uhh(i, j, k)
         if (u > 0.0_wp) then
            vol = max(areaT(i, j - 1)*hprev(i, j - 1, k), DRAIN_MIN_VOL)
            cfl = min(u/vol, 1.0_wp)
            conc = aR(i, j - 1, k) - 0.5_wp*cfl* &
                   ((aR(i, j - 1, k) - aL(i, j - 1, k)) &
                    - a6(i, j - 1, k)*(1.0_wp - (2.0_wp/3.0_wp)*cfl))
            F(i, j, k) = u*conc
         else if (u < 0.0_wp) then
            vol = max(areaT(i, j)*hprev(i, j, k), DRAIN_MIN_VOL)
            cfl = min(-u/vol, 1.0_wp)
            conc = aL(i, j, k) + 0.5_wp*cfl* &
                   ((aR(i, j, k) - aL(i, j, k)) &
                    + a6(i, j, k)*(1.0_wp - (2.0_wp/3.0_wp)*cfl))
            F(i, j, k) = u*conc
         else
            F(i, j, k) = 0.0_wp
         end if
      end do
   end subroutine drain_swept_flux_y

   ! ---- WENO drain helpers ----
   ! Same swept-average convention as the CW-PPM path (`drain_parabola_*` and
   ! `drain_swept_flux_*`), but the face reconstruction is WENO, evaluated from
   ! Tr = c.  The donor is cell f-1 for u>0 and f for u<0 (`uhh(f)` sits between
   ! f-1 and f); `cfl = min(|uhh|/(areaT·hprev_donor), 1)` is the donor Courant
   ! number and sets the integration window.  The u<0 branch gathers the stencil
   ! in downwind-positive order, so it is mirror-exact.  Land faces carry zero
   ! transport; land cells in a stencil are mirror-reflected (`ppm_mirror_h`).
   ! Domain walls degrade through the rung ladder (`recon_rung_for_face`), so reads
   ! stay in [1,nx]/[1,ny] for nghost >= the configure minimum (weno5→3, 7→4, 9→5).

   pure subroutine drain_fill_conc(nx, ny, nz, c, tr)
      !! Concentration field Tr = c for the WENO drain (the stored tracer IS the concentration,
      !! so this is a copy into the drain's work field).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: c(nx, ny, nz)
      real(wp), intent(inout) :: tr(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         tr(i, j, k) = c(i, j, k)
      end do
   end subroutine drain_fill_conc

   pure function weno_face_conc_x(nx, ny, nz, tr, wet_T, cc, jj, kk, d, &
                                  avail_up, avail_down, rung_max, cfl) result(conc)
      !! Swept-average WENO donor concentration at a zonal face.  `cc` is
      !! the donor cell (i-index), `d = +1` (u>0, downwind toward +i) or
      !! `d = -1` (u<0, downwind toward -i).  Gathers the mirrored/clamped
      !! stencil in downwind-positive order and dispatches to the coastal
      !! swept-average face helper at the highest feasible rung.
      !$acc routine seq
      integer, intent(in) :: nx, ny, nz, cc, jj, kk, d, avail_up, avail_down, rung_max
      real(wp), intent(in) :: tr(nx, ny, nz), wet_T(nx, ny)
      real(wp), intent(in) :: cfl
      real(wp) :: conc
      integer :: rung, ip, im
      real(wp) :: q0, qp1, qp2, qp3, qp4, qm1, qm2, qm3, qm4
      rung = recon_rung_for_face(avail_up, avail_down, rung_max)
      q0 = tr(cc, jj, kk)
      if (rung <= 0) then
         conc = q0                     ! donor cell (0th order)
         return
      end if
      ip = min(max(cc + d, 1), nx)
      im = min(max(cc - d, 1), nx)
      qp1 = ppm_mirror_h(tr(ip, jj, kk), q0, wet_T(ip, jj))
      qm1 = ppm_mirror_h(tr(im, jj, kk), q0, wet_T(im, jj))
      if (rung == 1) then
         conc = plm_face_swept(qm1, q0, qp1, cfl)
         return
      end if
      ip = min(max(cc + 2*d, 1), nx)
      im = min(max(cc - 2*d, 1), nx)
      qp2 = ppm_mirror_h(tr(ip, jj, kk), qp1, wet_T(ip, jj))
      qm2 = ppm_mirror_h(tr(im, jj, kk), qm1, wet_T(im, jj))
      if (rung == 2) then
         conc = weno5_face_swept(qm2, qm1, q0, qp1, qp2, cfl)
         return
      end if
      ip = min(max(cc + 3*d, 1), nx)
      im = min(max(cc - 3*d, 1), nx)
      qp3 = ppm_mirror_h(tr(ip, jj, kk), qp2, wet_T(ip, jj))
      qm3 = ppm_mirror_h(tr(im, jj, kk), qm2, wet_T(im, jj))
      if (rung == 3) then
         conc = weno7_face_swept(qm3, qm2, qm1, q0, qp1, qp2, qp3, cfl)
         return
      end if
      ip = min(max(cc + 4*d, 1), nx)
      im = min(max(cc - 4*d, 1), nx)
      qp4 = ppm_mirror_h(tr(ip, jj, kk), qp3, wet_T(ip, jj))
      qm4 = ppm_mirror_h(tr(im, jj, kk), qm3, wet_T(im, jj))
      conc = weno9_face_swept(qm4, qm3, qm2, qm1, q0, qp1, qp2, qp3, qp4, cfl)
   end function weno_face_conc_x

   pure function weno_face_conc_y(nx, ny, nz, tr, wet_T, ii, cc, kk, d, &
                                  avail_up, avail_down, rung_max, cfl) result(conc)
      !! Meridional analogue of weno_face_conc_x.  `cc` is the donor cell
      !! (j-index); the stencil steps along j with `d = +1` (u>0) / `-1` (u<0).
      !$acc routine seq
      integer, intent(in) :: nx, ny, nz, ii, cc, kk, d, avail_up, avail_down, rung_max
      real(wp), intent(in) :: tr(nx, ny, nz), wet_T(nx, ny)
      real(wp), intent(in) :: cfl
      real(wp) :: conc
      integer :: rung, jp, jm
      real(wp) :: q0, qp1, qp2, qp3, qp4, qm1, qm2, qm3, qm4
      rung = recon_rung_for_face(avail_up, avail_down, rung_max)
      q0 = tr(ii, cc, kk)
      if (rung <= 0) then
         conc = q0
         return
      end if
      jp = min(max(cc + d, 1), ny)
      jm = min(max(cc - d, 1), ny)
      qp1 = ppm_mirror_h(tr(ii, jp, kk), q0, wet_T(ii, jp))
      qm1 = ppm_mirror_h(tr(ii, jm, kk), q0, wet_T(ii, jm))
      if (rung == 1) then
         conc = plm_face_swept(qm1, q0, qp1, cfl)
         return
      end if
      jp = min(max(cc + 2*d, 1), ny)
      jm = min(max(cc - 2*d, 1), ny)
      qp2 = ppm_mirror_h(tr(ii, jp, kk), qp1, wet_T(ii, jp))
      qm2 = ppm_mirror_h(tr(ii, jm, kk), qm1, wet_T(ii, jm))
      if (rung == 2) then
         conc = weno5_face_swept(qm2, qm1, q0, qp1, qp2, cfl)
         return
      end if
      jp = min(max(cc + 3*d, 1), ny)
      jm = min(max(cc - 3*d, 1), ny)
      qp3 = ppm_mirror_h(tr(ii, jp, kk), qp2, wet_T(ii, jp))
      qm3 = ppm_mirror_h(tr(ii, jm, kk), qm2, wet_T(ii, jm))
      if (rung == 3) then
         conc = weno7_face_swept(qm3, qm2, qm1, q0, qp1, qp2, qp3, cfl)
         return
      end if
      jp = min(max(cc + 4*d, 1), ny)
      jm = min(max(cc - 4*d, 1), ny)
      qp4 = ppm_mirror_h(tr(ii, jp, kk), qp3, wet_T(ii, jp))
      qm4 = ppm_mirror_h(tr(ii, jm, kk), qm3, wet_T(ii, jm))
      conc = weno9_face_swept(qm4, qm3, qm2, qm1, q0, qp1, qp2, qp3, qp4, cfl)
   end function weno_face_conc_y

   pure subroutine drain_swept_flux_x_weno(nx, ny, nz, nghost, open_lo, open_hi, areaT, uhh, &
                                           hprev, tr, wet_T, recon, F)
      !! WENO analogue of `drain_swept_flux_x`: swept-average zonal face flux from
      !! the concentration `tr` on the WENO rung ladder.  `recon` is
      !! TRACER_RECON_WENO5/7/9 (1/2/3); the internal `rung_max` is recon + 1
      !! (WENO5→2, WENO7→3, WENO9→4).  Periodic axes force the full rung: the
      !! ghost band is a wrapped copy of the interior, so both images of a seam
      !! face are bit-identical and Σ(areaT·h·c) is conserved.  The per-rung nghost
      !! minimum (configure-enforced) keeps seam reads in [1, nx].  On walls the
      !! ladder degrades toward the array edge; wall faces carry no transport.
      integer, intent(in) :: nx, ny, nz, nghost, recon
      logical, intent(in) :: open_lo, open_hi
         !! The low/high side of the array continues into more domain (a
         !! periodic axis or an inter-rank neighbour): the full-rung stencil
         !! is valid there, so no position-based degradation.  Only a
         !! physical wall side degrades through the rung ladder.
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: uhh(nx + 1, ny, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: tr(nx, ny, nz)
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(inout) :: F(nx + 1, ny, nz)
      integer :: i, j, k, rung_max, avail_up, avail_down
      real(wp) :: u, cfl, vol, conc
      rung_max = recon + 1
      do concurrent(k=1:nz, j=1:ny)
         F(1, j, k) = 0.0_wp
         F(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(u, cfl, vol, conc, avail_up, avail_down)
         u = uhh(i, j, k)
         if (u > 0.0_wp) then
            ! donor = cell i-1, downwind = +i
            vol = max(areaT(i - 1, j)*hprev(i - 1, j, k), DRAIN_MIN_VOL)
            cfl = min(u/vol, 1.0_wp)
            avail_up = merge(nx, i - nghost, open_lo)
            avail_down = merge(nx, nx - nghost - i + 2, open_hi)
            conc = weno_face_conc_x(nx, ny, nz, tr, wet_T, i - 1, j, k, 1, &
                                    avail_up, avail_down, rung_max, cfl)
            F(i, j, k) = u*conc
         else if (u < 0.0_wp) then
            ! donor = cell i, downwind = -i
            vol = max(areaT(i, j)*hprev(i, j, k), DRAIN_MIN_VOL)
            cfl = min(-u/vol, 1.0_wp)
            avail_up = merge(nx, nx - nghost - i + 2, open_hi)
            avail_down = merge(nx, i - nghost, open_lo)
            conc = weno_face_conc_x(nx, ny, nz, tr, wet_T, i, j, k, -1, &
                                    avail_up, avail_down, rung_max, cfl)
            F(i, j, k) = u*conc
         else
            F(i, j, k) = 0.0_wp
         end if
      end do
   end subroutine drain_swept_flux_x_weno

   pure subroutine drain_swept_flux_y_weno(nx, ny, nz, nghost, open_lo, open_hi, areaT, uhh, &
                                           hprev, tr, wet_T, recon, F)
      !! Meridional analogue of drain_swept_flux_x_weno.
      integer, intent(in) :: nx, ny, nz, nghost, recon
      logical, intent(in) :: open_lo, open_hi
         !! The low/high side of the array continues into more domain (a
         !! periodic axis or an inter-rank neighbour): the full-rung stencil
         !! is valid there, so no position-based degradation.  Only a
         !! physical wall side degrades through the rung ladder.
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: uhh(nx, ny + 1, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: tr(nx, ny, nz)
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(inout) :: F(nx, ny + 1, nz)
      integer :: i, j, k, rung_max, avail_up, avail_down
      real(wp) :: u, cfl, vol, conc
      rung_max = recon + 1
      do concurrent(k=1:nz, i=1:nx)
         F(i, 1, k) = 0.0_wp
         F(i, ny + 1, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(u, cfl, vol, conc, avail_up, avail_down)
         u = uhh(i, j, k)
         if (u > 0.0_wp) then
            vol = max(areaT(i, j - 1)*hprev(i, j - 1, k), DRAIN_MIN_VOL)
            cfl = min(u/vol, 1.0_wp)
            avail_up = merge(ny, j - nghost, open_lo)
            avail_down = merge(ny, ny - nghost - j + 2, open_hi)
            conc = weno_face_conc_y(nx, ny, nz, tr, wet_T, i, j - 1, k, 1, &
                                    avail_up, avail_down, rung_max, cfl)
            F(i, j, k) = u*conc
         else if (u < 0.0_wp) then
            vol = max(areaT(i, j)*hprev(i, j, k), DRAIN_MIN_VOL)
            cfl = min(-u/vol, 1.0_wp)
            avail_up = merge(ny, ny - nghost - j + 2, open_hi)
            avail_down = merge(ny, j - nghost, open_lo)
            conc = weno_face_conc_y(nx, ny, nz, tr, wet_T, i, j, k, -1, &
                                    avail_up, avail_down, rung_max, cfl)
            F(i, j, k) = u*conc
         else
            F(i, j, k) = 0.0_wp
         end if
      end do
   end subroutine drain_swept_flux_y_weno

   pure subroutine drain_swept_flux_x_h3(nx, ny, nz, areaT, uhh, hprev, tr, wet_T, F)
      !! `ppm_h3` analogue of `drain_swept_flux_x`: swept-average zonal face
      !! flux VOLUME (`uhh` is a per-pass volume, not a rate) from the
      !! concentration field `tr = c`.  The donor Courant number is
      !! `uhh/(areaT*hprev)` and `ppm_h3_face_flux` returns `uhh` times the
      !! swept mean, so `F` has the units `drain_update_tracer_x` expects.
      !! Stencil is donor +-1 (Huynh 1997 edges, Colella & Woodward 1984
      !! limiter); a donor at the array edge has no neighbour and is
      !! treated as a local extremum (piecewise constant).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: uhh(nx + 1, ny, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: tr(nx, ny, nz)
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(inout) :: F(nx + 1, ny, nz)
      integer :: i, j, k, ic, im, ip
      real(wp) :: u, vol, t0, tm, tp, w3
      ! Async on queue 1: the drain issues a whole half-pass of tracers, then waits once.
      !$acc kernels async(1)
      do concurrent(k=1:nz, j=1:ny)
         F(1, j, k) = 0.0_wp
         F(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(u, vol, t0, tm, tp, w3, ic, im, ip)
         u = uhh(i, j, k)
         if (u == 0.0_wp) then
            F(i, j, k) = 0.0_wp
         else
            if (u > 0.0_wp) then
               ic = i - 1
            else
               ic = i
            end if
            im = max(ic - 1, 1)
            ip = min(ic + 1, nx)
            vol = max(areaT(ic, j)*hprev(ic, j, k), DRAIN_MIN_VOL)
            t0 = tr(ic, j, k)
            tm = ppm_mirror_h(tr(im, j, k), t0, wet_T(im, j))
            tp = ppm_mirror_h(tr(ip, j, k), t0, wet_T(ip, j))
            w3 = wet_T(im, j)*wet_T(ic, j)*wet_T(ip, j)
            if (ic - 1 < 1 .or. ic + 1 > nx) w3 = 0.0_wp
            F(i, j, k) = ppm_h3_face_flux(tm, t0, tp, w3, u, abs(u)/vol)
         end if
      end do
      !$acc end kernels
   end subroutine drain_swept_flux_x_h3

   pure subroutine drain_swept_flux_y_h3(nx, ny, nz, areaT, uhh, hprev, tr, wet_T, F)
      !! Meridional analogue of `drain_swept_flux_x_h3`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: uhh(nx, ny + 1, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: tr(nx, ny, nz)
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(inout) :: F(nx, ny + 1, nz)
      integer :: i, j, k, jc, jm, jp
      real(wp) :: u, vol, t0, tm, tp, w3
      ! Async on queue 1: the drain issues a whole half-pass of tracers, then waits once.
      !$acc kernels async(1)
      do concurrent(k=1:nz, i=1:nx)
         F(i, 1, k) = 0.0_wp
         F(i, ny + 1, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(u, vol, t0, tm, tp, w3, jc, jm, jp)
         u = uhh(i, j, k)
         if (u == 0.0_wp) then
            F(i, j, k) = 0.0_wp
         else
            if (u > 0.0_wp) then
               jc = j - 1
            else
               jc = j
            end if
            jm = max(jc - 1, 1)
            jp = min(jc + 1, ny)
            vol = max(areaT(i, jc)*hprev(i, jc, k), DRAIN_MIN_VOL)
            t0 = tr(i, jc, k)
            tm = ppm_mirror_h(tr(i, jm, k), t0, wet_T(i, jm))
            tp = ppm_mirror_h(tr(i, jp, k), t0, wet_T(i, jp))
            w3 = wet_T(i, jm)*wet_T(i, jc)*wet_T(i, jp)
            if (jc - 1 < 1 .or. jc + 1 > ny) w3 = 0.0_wp
            F(i, j, k) = ppm_h3_face_flux(tm, t0, tp, w3, u, abs(u)/vol)
         end if
      end do
      !$acc end kernels
   end subroutine drain_swept_flux_y_h3

   pure subroutine drain_update_tracer_x(nx, ny, nz, iareaT, F, uhh, hprev, c)
      !! Concentration update of one drain sub-pass:
      !! `c+ = (c·hprev - div F)/hprev+`, `hprev+ = hprev - div uhh`, written
      !! as `c + (c·div uhh - div F)/hprev+` (dt is baked into `uhh`/`F`).  A
      !! cell the pass empties (`hprev+ <= H_DIV_EPS`) keeps its `c`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: F(nx + 1, ny, nz)
      real(wp), intent(in) :: uhh(nx + 1, ny, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
         !! Thickness BEFORE this pass (the `h-` of the pair).
      real(wp), intent(inout) :: c(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: div_u, div_f, h_new
      ! Async on queue 1: the drain issues a whole half-pass of tracers, then waits once.
      !$acc kernels async(1)
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_u, div_f, h_new)
         ! No transport on either face this pass: c (and the budget) change by exactly 0.
         if (uhh(i, j, k) == 0.0_wp .and. uhh(i + 1, j, k) == 0.0_wp) cycle
         div_u = (uhh(i + 1, j, k) - uhh(i, j, k))*iareaT(i, j)
         h_new = hprev(i, j, k) - div_u
         if (h_new > H_DIV_EPS) then
            div_f = (F(i + 1, j, k) - F(i, j, k))*iareaT(i, j)
            c(i, j, k) = c(i, j, k) + (c(i, j, k)*div_u - div_f)/h_new
         end if
      end do
      !$acc end kernels
   end subroutine drain_update_tracer_x

   pure subroutine drain_update_tracer_y(nx, ny, nz, iareaT, F, uhh, hprev, c)
      !! Concentration update of one drain sub-pass:
      !! `c+ = (c·hprev - div F)/hprev+`, `hprev+ = hprev - div uhh`, written
      !! as `c + (c·div uhh - div F)/hprev+` (dt is baked into `uhh`/`F`).  A
      !! cell the pass empties (`hprev+ <= H_DIV_EPS`) keeps its `c`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: F(nx, ny + 1, nz)
      real(wp), intent(in) :: uhh(nx, ny + 1, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
         !! Thickness BEFORE this pass (the `h-` of the pair).
      real(wp), intent(inout) :: c(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: div_u, div_f, h_new
      ! Async on queue 1: the drain issues a whole half-pass of tracers, then waits once.
      !$acc kernels async(1)
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_u, div_f, h_new)
         ! No transport on either face this pass: c (and the budget) change by exactly 0.
         if (uhh(i, j, k) == 0.0_wp .and. uhh(i, j + 1, k) == 0.0_wp) cycle
         div_u = (uhh(i, j + 1, k) - uhh(i, j, k))*iareaT(i, j)
         h_new = hprev(i, j, k) - div_u
         if (h_new > H_DIV_EPS) then
            div_f = (F(i, j + 1, k) - F(i, j, k))*iareaT(i, j)
            c(i, j, k) = c(i, j, k) + (c(i, j, k)*div_u - div_f)/h_new
         end if
      end do
      !$acc end kernels
   end subroutine drain_update_tracer_y

   pure subroutine drain_update_tracer_x_budget(nx, ny, nz, iareaT, F, uhh, hprev, w, c, budget_adv)
      !! `drain_update_tracer_x` + the closed-budget fill: the flux
      !! divergence `-w·div F` (the transport the drain performs) is
      !! accumulated into `budget_adv`, so the console `out` term sees the
      !! horizontal tracer transport.  `w` is
      !! `DRAIN_BUDGET_POST_AVERAGE_WEIGHT` for every drain call site.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: F(nx + 1, ny, nz)
      real(wp), intent(in) :: uhh(nx + 1, ny, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: w
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: budget_adv(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: div_u, div_f, h_new
      ! Async on queue 1: the drain issues a whole half-pass of tracers, then waits once.
      !$acc kernels async(1)
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_u, div_f, h_new)
         ! No transport on either face this pass: c (and the budget) change by exactly 0.
         if (uhh(i, j, k) == 0.0_wp .and. uhh(i + 1, j, k) == 0.0_wp) cycle
         div_u = (uhh(i + 1, j, k) - uhh(i, j, k))*iareaT(i, j)
         div_f = (F(i + 1, j, k) - F(i, j, k))*iareaT(i, j)
         h_new = hprev(i, j, k) - div_u
         if (h_new > H_DIV_EPS) then
            c(i, j, k) = c(i, j, k) + (c(i, j, k)*div_u - div_f)/h_new
         end if
         budget_adv(i, j, k) = budget_adv(i, j, k) - w*div_f
      end do
      !$acc end kernels
   end subroutine drain_update_tracer_x_budget

   pure subroutine drain_update_tracer_y_budget(nx, ny, nz, iareaT, F, uhh, hprev, w, c, budget_adv)
      !! `drain_update_tracer_y` + the closed-budget fill: the flux
      !! divergence `-w·div F` (the transport the drain performs) is
      !! accumulated into `budget_adv`, so the console `out` term sees the
      !! horizontal tracer transport.  `w` is
      !! `DRAIN_BUDGET_POST_AVERAGE_WEIGHT` for every drain call site.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: F(nx, ny + 1, nz)
      real(wp), intent(in) :: uhh(nx, ny + 1, nz)
      real(wp), intent(in) :: hprev(nx, ny, nz)
      real(wp), intent(in) :: w
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: budget_adv(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: div_u, div_f, h_new
      ! Async on queue 1: the drain issues a whole half-pass of tracers, then waits once.
      !$acc kernels async(1)
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(div_u, div_f, h_new)
         ! No transport on either face this pass: c (and the budget) change by exactly 0.
         if (uhh(i, j, k) == 0.0_wp .and. uhh(i, j + 1, k) == 0.0_wp) cycle
         div_u = (uhh(i, j + 1, k) - uhh(i, j, k))*iareaT(i, j)
         div_f = (F(i, j + 1, k) - F(i, j, k))*iareaT(i, j)
         h_new = hprev(i, j, k) - div_u
         if (h_new > H_DIV_EPS) then
            c(i, j, k) = c(i, j, k) + (c(i, j, k)*div_u - div_f)/h_new
         end if
         budget_adv(i, j, k) = budget_adv(i, j, k) - w*div_f
      end do
      !$acc end kernels
   end subroutine drain_update_tracer_y_budget

   pure subroutine drain_update_h_x(nx, ny, nz, iareaT, uhh, hprev)
      !! hprev(i) -= (uhh(i+1) - uhh(i))·iareaT  (volume div → thickness).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: uhh(nx + 1, ny, nz)
      real(wp), intent(inout) :: hprev(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         hprev(i, j, k) = hprev(i, j, k) - (uhh(i + 1, j, k) - uhh(i, j, k))*iareaT(i, j)
      end do
   end subroutine drain_update_h_x

   pure subroutine drain_update_h_y(nx, ny, nz, iareaT, uhh, hprev)
      !! Meridional analogue of drain_update_h_x.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: iareaT(nx, ny)
      real(wp), intent(in) :: uhh(nx, ny + 1, nz)
      real(wp), intent(inout) :: hprev(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         hprev(i, j, k) = hprev(i, j, k) - (uhh(i, j + 1, k) - uhh(i, j, k))*iareaT(i, j)
      end do
   end subroutine drain_update_h_y

   pure function continuity_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the continuity-PPM slot
      !! (0 when unallocated). One arr_bytes term per array — add a
      !! term here when a new allocatable joins the type.
      class(continuity_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = this%h_face_left_x%bytes() &
               + this%h_face_right_x%bytes() &
               + this%h_face_left_y%bytes() &
               + this%h_face_right_y%bytes() &
               + this%mt_h_new%bytes() &
               + this%mt_grounded%bytes() &
               + this%pd_theta%bytes() &
               + this%h_pair_prev%bytes() &
               + arr_bytes(this%uhtr) &
               + arr_bytes(this%vhtr) &
               + arr_bytes(this%hprev_work) &
               + arr_bytes(this%h_win_start) &
               + arr_bytes(this%tb_it) + arr_bytes(this%tb_bud)
      ! The drain's call scratch lives in the shared field pool, counted on its own report line.
   end function continuity_bytes

#include "rdb_tracer_conc.inc"

   pure subroutine clamp_tracer_block_impl(nxt, nyt, nzt, c, i0, i1, j0, j1, nz, v)
      !! Set `c(i0:i1, j0:j1, 1:nz) = v`: the clamped-OBC ghost-strip fill.
      !! Flat explicit-shape impl: written inline over `ms%tracers(it)%c`,
      !! the `do concurrent` crashed ifx 2026.1's spir64 offload (ICE #5633).
      integer, intent(in) :: nxt, nyt, nzt, i0, i1, j0, j1, nz
      real(wp), intent(inout) :: c(nxt, nyt, nzt)
      real(wp), intent(in) :: v
      integer :: i, j, k

      do concurrent(k=1:nz, j=j0:j1, i=i0:i1)
         c(i, j, k) = v
      end do
   end subroutine clamp_tracer_block_impl

end module rdb_continuity
