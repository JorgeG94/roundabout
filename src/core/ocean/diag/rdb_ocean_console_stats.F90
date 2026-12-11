!! MOM6-style console-line statistics for the ocean dynamical core.
module rdb_ocean_console_stats
   !! Periodic conservation + stability scalars printed to stdout at the driver's `status_interval`
   !! cadence (separate from the diag manager's NetCDF). Mirrors MOM6's "MOM Day N:" status line:
   !!
   !!   * `Total mass`    — Σ h·areaT·ρ_0                            (kg)
   !!   * `Total KE`      — Σ 0.5·h·(u_c²+v_c²)·areaT·ρ_0            (J)
   !!   * `Mean salinity` — Σ hS·areaT / Σ h·areaT                  (PSU)
   !!   * `Mean temp`     — Σ hT·areaT / Σ h·areaT                  (°C)
   !!   * `Max CFL`       — max (|u_c|·dt·idxT + |v_c|·dt·idyT)
   !!
   !! Reductions run on device. Tracer sums go through a flat-impl helper because NVHPC cannot
   !! follow the registry deref (`ms%tracers(idx)%c`) inside an inlined reduction kernel. Initial
   !! values are captured on the first call; later calls report relative drift.
   use, intrinsic :: iso_fortran_env, only: int64, real64
   use rdb_constants, only: wp, RHO_WATER
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_console_stats, only: console_stats_t, console_stats_report, &
                                console_snapshot_t, conservation_budget_t
   use rdb_halo, only: halo_allreduce_sum, halo_allreduce_max, halo_allreduce_efp_list
   use rdb_ocean_halo_counters, only: oh_counters_format
   use rdb_ocean_budgets, only: RK2_STAGE_WEIGHT, ocean_budget_src, ocean_budget_out, &
                                ocean_budget_is_active, &
                                ocean_heat_src_sum, ocean_salt_src_sum, ocean_frazil_heat_src
   use rdb_efp, only: efp_t, EFP_DIGITS, &
                      efp_carry, efp_to_real, efp_from_real, efp_plus, &
                      efp_decompose_impl, efp_summands_guard
   use pic_logger, only: logger => global_logger
   implicit none
   private

   public :: console_stats_t
       !! Re-exported from `rdb_console_stats` so the driver keeps a single import; the
       !! reference-snapshot state and the line format live in the shared module.
   public :: ocean_console_stats_report

#ifdef RDB_ENABLE_TESTING
   public :: compute_max_cfl
   public :: compute_ice_totals
       !! Public only for the unit-test suite (`test_ocean_ice_diags`), which pins this
       !! console-side gather copy against the fills' copy.
   public :: compute_total_h_efp, compute_total_tracer_efp, compute_total_content_efp
   public :: compute_total_ke_efp, compute_ice_totals_efp
   public :: compute_total_h, compute_total_tracer, compute_total_content, compute_total_ke
       !! Public only for the unit-test suite (`test_ocean_console_stats_efp`), which pins
       !! `rdb_efp::efp_decompose_impl` (the `!$acc routine seq` twin of
       !! `rdb_efp::efp_decompose`) against the canonical procedure and compares the EFP reduction
       !! kernels with their FP twins (`compute_total_h`/`_tracer`/`_ke`).
#endif

   integer, parameter :: IX_H = 1, IX_KE = 2, IX_HEAT = 3, IX_SALT = 4, IX_AGE = 5
   integer, parameter :: IX_WET = 6, IX_CI = 7, IX_HI = 8, IX_MOUT = 9, IX_MSRC = 10
   integer, parameter :: IX_SB_SURF = 11, IX_SB_SPONGE = 12, IX_SB_ADV = 13, IX_SB_HDIFF = 14
   integer, parameter :: IX_HB_SURF = 15, IX_HB_GEO = 16, IX_HB_SPONGE = 17, IX_HB_ADV = 18
   integer, parameter :: IX_HB_HDIFF = 19, IX_HB_FRAZIL = 20
   integer, parameter :: NSLOT = 20
      !! Slot layout of one console block's sums: totals, ice areas, mass out/src, then the
      !! salt and heat closed-budget terms. Fixed length so every collective's size is rank-uniform.

   type :: console_sums_t
      !! Sums behind one console block: rank-local after `console_gather`, global after
      !! `console_combine`. An inactive slot is never written and stays zero.
      real(wp) :: fp(NSLOT) = 0.0_wp
         !! FP-path local sums; the GLOBAL sums on both paths after combine.
      type(efp_t) :: efp(NSLOT)
         !! EFP-path bins (default-initialised = exact zero).
      real(wp) :: max_cfl = 0.0_wp
      logical :: exact = .false.
         !! `reproducing_sums`.
      logical :: has_temp = .false., has_salt = .false., has_age = .false.
      logical :: ice_on = .false.
      logical :: mass_active = .false., salt_active = .false., heat_active = .false.
   end type console_sums_t

contains

   subroutine ocean_console_stats_report(this, grid, metrics, ms, t, dt, step, &
                                         horiz_adv_budget_valid, &
                                         cfl_vanish_tol, heat_budget_frazil, &
                                         ice_aice, ice_vice, &
                                         compute_rank, reproducing_sums, &
                                         budget_stage_weight, budget_out, ice_totals_out, snapshot)
       !! Gather, combine, derive and emit: compute current totals + means + max-CFL and print a
       !! MOM6-style console block via the shared `console_stats_report` formatter.
       !!
       !! COLLECTIVE: must be called by ALL compute ranks. Per-rank local sums are reduced globally
       !! (`halo_allreduce_sum` / `_max`) before any derived quantity is formed; the shared
       !! formatter then prints on rank 0 only (`is_root`) while its NaN / CFL panic `error stop`
       !! stays collective on every rank. Single-rank allreduce is an identity.
       !!
       !! Reductions run on device; the tracer registry indirection is dereferenced on the host
       !! shim before each flat-impl helper.
       !!
       !! Optional `horiz_adv_budget_valid`: salt/heat closed-budget fall-back gate (see
       !! `ocean_budget_is_active`). Absent ⇒ budget active.
       !!
       !! Optional `cfl_vanish_tol`: when present AND > 0 the LOCAL MaxCFL reduction excludes
       !! cells with `h_layer <= vanish_tol` before the global `allreduce_max`. Absent or
       !! `<= 0` ⇒ un-gated.
      type(console_stats_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: t, dt
      integer, intent(in) :: step
      logical, intent(in), optional :: horiz_adv_budget_valid
          !! When `.false.` the horizontal-advection accumulator is incomplete; revert to raw drift
          !! for salt/heat.
      real(wp), intent(in), optional :: cfl_vanish_tol
          !! When present and > 0: vanish-gated MaxCFL. Absent or `<= 0` ⇒ un-gated.
      real(wp), intent(in), optional :: heat_budget_frazil(:, :, :)
          !! Sea-ice frazil heat-budget accumulator (`ocean_sea_ice_t%heat_budget_frazil`, K·m per
          !! cell), folded into `heat_src` at FULL weight (`ocean_frazil_heat_src`) so the closed
          !! heat budget closes with ice on. Absent (ice off: the driver passes the slot's
          !! unallocated array) ⇒ no frazil term.
      real(wp), intent(in), optional :: ice_aice(:, :)
          !! Cell ice concentration aggregate (`ocean_sea_ice_t%aice`, scheme-neutral). Absent
          !! (ice off: the driver passes the slot's unallocated array) ⇒ no ice line.
      real(wp), intent(in), optional :: ice_vice(:, :)
         !! Ice volume per cell area aggregate, m (`ocean_sea_ice_t%vice`).
      integer, intent(in) :: compute_rank
         !! Caller's compute-communicator rank (0 = print, others silent).
      logical, intent(in), optional :: reproducing_sums
          !! `.true.` routes every reduction (totals, ice areas, mass out/src and the salt/heat
          !! budget terms) and its cross-rank combine through the order-invariant EFP path
          !! (`rdb_efp` + `halo_allreduce_efp_list`, ONE collective) instead of the FP
          !! `!$acc parallel loop reduction(+:acc)` kernels + one `halo_allreduce_sum` per slot.
          !! Absent / `.false.` runs the FP path. Every printed number is independent of the
          !! rank count on the EFP path; the primary totals feeding the
          !! `Error` residual use `efp_real_diff`. The cumulative `mass_out` is accumulated per
          !! step in EFP bins too (`mass_out_efp_on`, set from this knob); the cavity-only
          !! `mass_src` stays an FP running sum, booked on one tile (global cell (1,1)) so the
          !! cross-rank sum is the global source once.
      real(wp), intent(in), optional :: budget_stage_weight
          !! Per-outer-step weight for the salt/heat budget accumulators, from
          !! `ocean_budget_stage_weight(is_pc)`. Absent ⇒ 0.5. MUST be 1.0 under
          !! `[ocean.bt] split_scheme="pred_corr"`, whose single prognostic tracer update fills the
          !! accumulators once per step; otherwise the reported `src`/`out` are exactly half.
      real(wp), intent(out), optional :: ice_totals_out(3)
          !! The global ice sums behind the console line, `[wet area, ice-covered area, ice
          !! volume]` (m2, m2, m3; zero without ice arrays): the test seam that lets a
          !! decomposition test compare them bitwise with the serial run.
      type(conservation_budget_t), intent(out), optional :: budget_out
          !! Hands the computed closed-budget totals (`mass_out`/`salt_out`/`heat_out`/`*_src`/
          !! `*_active`) back to the caller instead of only formatting them into the
          !! console line. Absent ⇒ inert. Consumer: `tests/mpi/test_ocean_decomp_bitid_mpi`, which
          !! asserts they are bit-identical across every `px x py` factorisation
          !! (`compare_budget`) and, on `periodic_sponge`, against the serial reference
          !! (`check_periodic_sponge_serial_out`); the EFP `reproducing_sums` path makes the
          !! boundary `out` terms order-invariant across rank counts.

      type(console_snapshot_t), intent(out), optional :: snapshot
          !! The full derived snapshot handed to the formatter (see `console_snapshot_t`).

      type(console_sums_t) :: loc, glob
      type(console_snapshot_t) :: snap
      logical :: hav, use_efp
      real(wp) :: bud_w

      use_efp = .false.
      if (present(reproducing_sums)) use_efp = reproducing_sums
      hav = .true.
      if (present(horiz_adv_budget_valid)) hav = horiz_adv_budget_valid
      bud_w = RK2_STAGE_WEIGHT
      if (present(budget_stage_weight)) bud_w = budget_stage_weight

      call console_gather(grid, metrics, ms, dt, use_efp, hav, loc, &
                          cfl_vanish_tol, heat_budget_frazil, ice_aice, ice_vice)
      call console_combine(loc, glob)
      snap = console_derive(glob, t, step, bud_w)
      if (present(budget_out)) budget_out = snap%budget
      if (present(ice_totals_out)) ice_totals_out = snap%ice_totals
      if (present(snapshot)) snapshot = snap

      ! COLLECTIVE: all ranks call the formatter (its NaN/CFL panic error-stops on every rank);
      ! `is_root` gates the printed lines to rank 0.
      call console_stats_report(this, snap, is_root=(compute_rank == 0))

      ! Halo-exchange counter line: cumulative semantic exchange counts, rank 0 only.
      if (compute_rank == 0) call logger%info("    "//trim(oh_counters_format()))
   end subroutine ocean_console_stats_report

   subroutine console_gather(grid, metrics, ms, dt, use_efp, hav, loc, &
                             cfl_vanish_tol, heat_budget_frazil, ice_aice, ice_vice)
      !! Rank-local sums behind one console block, into `loc` (EFP bins on the EFP path, plain
      !! FP otherwise). Reductions run on device; the tracer registry indirection is
      !! dereferenced on the host before each flat-impl kernel. Gates (tracer registered, ice
      !! arrays present, budget active, frazil present) are rank-uniform; a kernel behind a
      !! closed gate does not run and its slot stays zero. Not pure (device kernels).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in) :: use_efp
         !! `reproducing_sums`.
      logical, intent(in) :: hav
         !! Horizontal-advection budget validity (see `ocean_budget_is_active`).
      type(console_sums_t), intent(out) :: loc
      real(wp), intent(in), optional :: cfl_vanish_tol
      real(wp), intent(in), optional :: heat_budget_frazil(:, :, :)
      real(wp), intent(in), optional :: ice_aice(:, :)
      real(wp), intent(in), optional :: ice_vice(:, :)

      real(wp) :: l_wet_area, l_ci_area, l_hi_area
      type(efp_t) :: src_efp_v
      logical :: src_efp_on, gate_cfl

      loc%exact = use_efp
      loc%has_temp = ms%idx_temperature > 0
      loc%has_salt = ms%idx_salinity > 0
      loc%has_age = ms%idx_age > 0
      loc%ice_on = present(ice_aice) .and. present(ice_vice)
      loc%mass_active = ms%mass_out_tracked
      loc%salt_active = ocean_budget_is_active(ms%idx_salinity, hav)
      loc%heat_active = ocean_budget_is_active(ms%idx_temperature, hav)

      ! Physical integrals are area-weighted: `compute_total_*` fold areaT so `total_h` is
      ! Σ h·areaT [m³] (ghosts excluded ⇒ no double-count on a seam). The vanish gate applies to
      ! the LOCAL max before allreduce_max; MaxCFL is unaffected by `reproducing_sums` (max is
      ! exact in FP).
      gate_cfl = .false.
      if (present(cfl_vanish_tol)) gate_cfl = cfl_vanish_tol > 0.0_wp
      if (gate_cfl) then
         loc%max_cfl = compute_max_cfl(ms%u_face_x_layer, ms%v_face_y_layer, &
                                       metrics%idxT, metrics%idyT, dt, grid%nghost, &
                                       ms%h_layer, cfl_vanish_tol)
      else
         loc%max_cfl = compute_max_cfl(ms%u_face_x_layer, ms%v_face_y_layer, &
                                       metrics%idxT, metrics%idyT, dt, grid%nghost)
      end if

      if (use_efp) then
         ! ---- EFP path: k-slab-blocked fixed-point reductions.
         loc%efp(IX_H) = compute_total_h_efp(ms%h_layer, metrics%areaT, grid%nghost)
         loc%efp(IX_KE) = compute_total_ke_efp(ms%h_layer, ms%u_face_x_layer, &
                                               ms%v_face_y_layer, metrics%areaT, grid%nghost)
         if (ms%idx_temperature > 0) then
            loc%efp(IX_HEAT) = compute_total_tracer_efp(ms%tracers(ms%idx_temperature)%c, ms%h_layer, &
                                                        metrics%areaT, grid%nghost)
         end if
         if (ms%idx_salinity > 0) then
            loc%efp(IX_SALT) = compute_total_tracer_efp(ms%tracers(ms%idx_salinity)%c, ms%h_layer, &
                                                        metrics%areaT, grid%nghost)
         end if
         if (ms%idx_age > 0) then
            loc%efp(IX_AGE) = compute_total_tracer_efp(ms%tracers(ms%idx_age)%c, ms%h_layer, &
                                                       metrics%areaT, grid%nghost)
         end if
         if (loc%ice_on) then
            call compute_ice_totals_efp(metrics%wet_T, metrics%areaT, ice_aice, ice_vice, &
                                        grid%nghost, &
                                        loc%efp(IX_WET), loc%efp(IX_CI), loc%efp(IX_HI))
         end if
         if (ms%mass_out_efp_on) then
            loc%efp(IX_MOUT)%v = ms%mass_out_efp
            loc%efp(IX_MOUT)%poison = ms%mass_out_efp_poison
         else
            loc%efp(IX_MOUT) = efp_from_real(real(ms%mass_out, real64))
         end if
         loc%efp(IX_MSRC) = efp_from_real(real(ms%mass_src, real64))
         ! The surface fresh-water mass step books its source per call in EFP bins (owned cells,
         ! no collective); folded in only when it ran.
         if (any(ms%mass_src_efp /= 0_int64) .or. ms%mass_src_efp_poison /= 0_int64) then
            src_efp_v%v = ms%mass_src_efp
            src_efp_v%poison = ms%mass_src_efp_poison
            loc%efp(IX_MSRC) = efp_plus(loc%efp(IX_MSRC), src_efp_v)
         end if
         ! Order-invariant budget terms, so `out` / `src` print the same digits on every rank
         ! count.
         if (loc%salt_active) then
            loc%efp(IX_SB_SURF) = compute_total_content_efp(ms%salt_budget_surface, metrics%areaT, grid%nghost)
            loc%efp(IX_SB_SPONGE) = compute_total_content_efp(ms%salt_budget_sponge, metrics%areaT, grid%nghost)
            loc%efp(IX_SB_ADV) = compute_total_content_efp(ms%salt_budget_horiz_adv, metrics%areaT, grid%nghost)
            loc%efp(IX_SB_HDIFF) = compute_total_content_efp(ms%salt_budget_hdiff, metrics%areaT, grid%nghost)
         end if
         if (loc%heat_active) then
            loc%efp(IX_HB_SURF) = compute_total_content_efp(ms%heat_budget_surface, metrics%areaT, grid%nghost)
            loc%efp(IX_HB_GEO) = compute_total_content_efp(ms%heat_budget_geothermal, metrics%areaT, grid%nghost)
            loc%efp(IX_HB_SPONGE) = compute_total_content_efp(ms%heat_budget_sponge, metrics%areaT, grid%nghost)
            loc%efp(IX_HB_ADV) = compute_total_content_efp(ms%heat_budget_horiz_adv, metrics%areaT, grid%nghost)
            loc%efp(IX_HB_HDIFF) = compute_total_content_efp(ms%heat_budget_hdiff, metrics%areaT, grid%nghost)
            if (present(heat_budget_frazil)) then
               loc%efp(IX_HB_FRAZIL) = compute_total_content_efp(heat_budget_frazil, metrics%areaT, grid%nghost)
            end if
         end if
      else
         ! ---- FP path ---------------------------------------------------
         loc%fp(IX_H) = compute_total_h(ms%h_layer, metrics%areaT, grid%nghost)
         loc%fp(IX_KE) = compute_total_ke(ms%h_layer, ms%u_face_x_layer, &
                                          ms%v_face_y_layer, metrics%areaT, grid%nghost)
         if (ms%idx_temperature > 0) then
            loc%fp(IX_HEAT) = compute_total_tracer(ms%tracers(ms%idx_temperature)%c, ms%h_layer, &
                                                   metrics%areaT, grid%nghost)
         end if
         if (ms%idx_salinity > 0) then
            loc%fp(IX_SALT) = compute_total_tracer(ms%tracers(ms%idx_salinity)%c, ms%h_layer, &
                                                   metrics%areaT, grid%nghost)
         end if
         ! Ideal-age tracer: passive, reported whenever registered (volume-mean).
         if (ms%idx_age > 0) then
            loc%fp(IX_AGE) = compute_total_tracer(ms%tracers(ms%idx_age)%c, ms%h_layer, &
                                                  metrics%areaT, grid%nghost)
         end if
         if (loc%ice_on) then
            call compute_ice_totals(metrics%wet_T, metrics%areaT, ice_aice, ice_vice, &
                                    grid%nghost, l_wet_area, l_ci_area, l_hi_area)
            loc%fp(IX_WET) = l_wet_area
            loc%fp(IX_CI) = l_ci_area
            loc%fp(IX_HI) = l_hi_area
         end if
         loc%fp(IX_MOUT) = ms%mass_out
         loc%fp(IX_MSRC) = ms%mass_src
         src_efp_on = any(ms%mass_src_efp /= 0_int64) .or. ms%mass_src_efp_poison /= 0_int64
         if (src_efp_on) then
            src_efp_v%v = ms%mass_src_efp
            src_efp_v%poison = ms%mass_src_efp_poison
            loc%fp(IX_MSRC) = loc%fp(IX_MSRC) + real(efp_to_real(src_efp_v), wp)
         end if
         if (loc%salt_active) then
            loc%fp(IX_SB_SURF) = compute_total_content(ms%salt_budget_surface, metrics%areaT, grid%nghost)
            loc%fp(IX_SB_SPONGE) = compute_total_content(ms%salt_budget_sponge, metrics%areaT, grid%nghost)
            loc%fp(IX_SB_ADV) = compute_total_content(ms%salt_budget_horiz_adv, metrics%areaT, grid%nghost)
            loc%fp(IX_SB_HDIFF) = compute_total_content(ms%salt_budget_hdiff, metrics%areaT, grid%nghost)
         end if
         if (loc%heat_active) then
            loc%fp(IX_HB_SURF) = compute_total_content(ms%heat_budget_surface, metrics%areaT, grid%nghost)
            loc%fp(IX_HB_GEO) = compute_total_content(ms%heat_budget_geothermal, metrics%areaT, grid%nghost)
            loc%fp(IX_HB_SPONGE) = compute_total_content(ms%heat_budget_sponge, metrics%areaT, grid%nghost)
            loc%fp(IX_HB_ADV) = compute_total_content(ms%heat_budget_horiz_adv, metrics%areaT, grid%nghost)
            loc%fp(IX_HB_HDIFF) = compute_total_content(ms%heat_budget_hdiff, metrics%areaT, grid%nghost)
            if (present(heat_budget_frazil)) then
               loc%fp(IX_HB_FRAZIL) = compute_total_content(heat_budget_frazil, &
                                                            metrics%areaT, grid%nghost)
            end if
         end if
      end if
   end subroutine console_gather

   subroutine console_combine(loc, glob)
      !! Global sums from the rank-local ones. COLLECTIVE: every compute rank calls it with the
      !! same flags. EFP path: ONE `halo_allreduce_efp_list` over all slots (exact: the bins are
      !! integers, so slots do not interact), each slot then converted to `real(wp)`. FP path:
      !! one scalar `halo_allreduce_sum` per slot (inactive slots reduce zeros). MaxCFL is a
      !! `halo_allreduce_max`. `loc` and `glob` must be distinct objects.
      type(console_sums_t), intent(in) :: loc
      type(console_sums_t), intent(out) :: glob
      integer :: i

      glob = loc
      if (loc%exact) then
         call halo_allreduce_efp_list(loc%efp, glob%efp, NSLOT)
         do i = 1, NSLOT
            glob%fp(i) = real(efp_to_real(glob%efp(i)), wp)
         end do
      else
         do i = 1, NSLOT
            call halo_allreduce_sum(loc%fp(i), glob%fp(i))
         end do
      end if
      call halo_allreduce_max(loc%max_cfl, glob%max_cfl)
   end subroutine console_combine

   pure function console_derive(g, t, step, stage_weight) result(snap)
      !! Conserved totals, means and closed-budget terms from the GLOBAL sums `g`, with the
      !! per-stage weight and sign/density scaling applied by the `ocean_budget_*` helpers.
      type(console_sums_t), intent(in) :: g
      real(wp), intent(in) :: t
      integer, intent(in) :: step
      real(wp), intent(in) :: stage_weight
         !! Per-outer-step weight of the salt/heat budget accumulators.
      type(console_snapshot_t) :: snap

      real(wp) :: total_h

      snap%t = t
      snap%step = step
      snap%max_cfl = g%max_cfl
      snap%has_temp = g%has_temp
      snap%has_salt = g%has_salt
      snap%has_age = g%has_age
      total_h = g%fp(IX_H)
      snap%total_mass = total_h*RHO_WATER
      snap%total_ke = g%fp(IX_KE)*RHO_WATER
      if (g%has_temp) then
         if (total_h > 0.0_wp) then
            snap%mean_T = g%fp(IX_HEAT)/total_h
         else
            snap%mean_T = 0.0_wp
         end if
         snap%total_heat = g%fp(IX_HEAT)*RHO_WATER
      else
         snap%total_heat = 0.0_wp
         snap%mean_T = 0.0_wp
      end if
      if (g%has_salt) then
         if (total_h > 0.0_wp) then
            snap%mean_S = g%fp(IX_SALT)/total_h
         else
            snap%mean_S = 0.0_wp
         end if
         snap%total_salt = g%fp(IX_SALT)*RHO_WATER
      else
         snap%total_salt = 0.0_wp
         snap%mean_S = 0.0_wp
      end if
      if (g%has_age .and. total_h > 0.0_wp) then
         snap%mean_age = g%fp(IX_AGE)/total_h
      else
         snap%mean_age = 0.0_wp
      end if

      snap%ice_on = g%ice_on
      snap%ice_totals = [g%fp(IX_WET), g%fp(IX_CI), g%fp(IX_HI)]
      snap%mean_ci = 0.0_wp
      snap%mean_hi = 0.0_wp
      if (g%ice_on) then
         if (g%fp(IX_WET) > tiny(0.0_wp)) then
            snap%mean_ci = g%fp(IX_CI)/g%fp(IX_WET)
            snap%mean_hi = g%fp(IX_HI)/g%fp(IX_WET)
         end if
      end if

      ! Cumulative open-boundary volume out, and the tracked mass source (zero except on the
      ! ice-shelf real-freshwater path and its volume-compensation sink); both are already
      ! weighted per RK2 stage at accumulation time.
      snap%budget%mass_out = g%fp(IX_MOUT)
      snap%budget%mass_src = g%fp(IX_MSRC)
      snap%budget%mass_active = g%mass_active
      if (g%salt_active) then
         snap%budget%salt_src = ocean_budget_src(ocean_salt_src_sum(g%fp(IX_SB_SURF), &
                                                                    g%fp(IX_SB_SPONGE)), &
                                                 stage_weight=stage_weight)
         snap%budget%salt_out = ocean_budget_out(g%fp(IX_SB_ADV), g%fp(IX_SB_HDIFF), &
                                                 stage_weight=stage_weight)
         snap%budget%salt_active = .true.
      end if
      if (g%heat_active) then
         ! Sea-ice frazil source: full weight, see `ocean_frazil_heat_src`; an unfilled slot is 0.
         snap%budget%heat_src = ocean_budget_src(ocean_heat_src_sum(g%fp(IX_HB_SURF), &
                                                                    g%fp(IX_HB_GEO), &
                                                                    g%fp(IX_HB_SPONGE)), &
                                                 stage_weight=stage_weight) &
                                + ocean_frazil_heat_src(g%fp(IX_HB_FRAZIL))
         snap%budget%heat_out = ocean_budget_out(g%fp(IX_HB_ADV), g%fp(IX_HB_HDIFF), &
                                                 stage_weight=stage_weight)
         snap%budget%heat_active = .true.
      end if

      ! The EFP totals are re-decompositions of the scalar products above (a lone multiply has
      ! no accumulation-order issue; only the summation behind `total_h` needed fixed point).
      snap%exact = g%exact
      if (g%exact) then
         snap%mass_efp = efp_from_real(real(snap%total_mass, real64))
         snap%salt_efp = efp_from_real(real(snap%total_salt, real64))
         snap%heat_efp = efp_from_real(real(snap%total_heat, real64))
      end if
   end function console_derive

   ! -------- device-side reductions over flat arrays -----------------
   ! Registry indirection is dereferenced once on the host before each call.

   function compute_total_h(h_layer, areaT, nghost) result(total)
      !! `Σ h_layer(i,j,k)·areaT(i,j)` over PHYSICAL cells (ghosts
      !! excluded). Explicit OpenACC reduction — the `sum()` intrinsic on
      !! a present-mapped array silently runs host-side under NVHPC
      !! non-managed mode and returns the stale host shadow.
      real(wp), intent(in) :: h_layer(:, :, :)
      real(wp), intent(in) :: areaT(:, :)
      integer, intent(in) :: nghost
      real(wp) :: total
      real(wp) :: acc
      integer :: i, j, k, nx, ny, nz, i_lo, i_hi, j_lo, j_hi
      nx = min(size(h_layer, 1), size(areaT, 1))
      ny = min(size(h_layer, 2), size(areaT, 2))
      nz = size(h_layer, 3)
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      acc = 0.0_wp
      ! acc-kept: assumed-shape dummy h_layer/areaT (dc-assumed-shape)
      !$acc parallel loop collapse(3) reduction(+:acc) present(h_layer, areaT)
      do k = 1, nz
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               acc = acc + h_layer(i, j, k)*areaT(i, j)
            end do
         end do
      end do
      total = acc
   end function compute_total_h

   function compute_total_tracer(c, h, areaT, nghost) result(total)
      !! `Σ h(i,j,k)·c(i,j,k)·areaT(i,j)` over PHYSICAL cells (ghosts excluded).
      !! Same explicit-reduction pattern as `compute_total_h`.
      real(wp), intent(in) :: c(:, :, :)
         !! Tracer concentration `c`.
      real(wp), intent(in) :: h(:, :, :)
         !! Layer thickness; the total is `Σ h·c·areaT`.
      real(wp), intent(in) :: areaT(:, :)
      integer, intent(in) :: nghost
      real(wp) :: total
      real(wp) :: acc, p
      integer :: i, j, k, nx, ny, nz, i_lo, i_hi, j_lo, j_hi
      nx = min(size(c, 1), size(areaT, 1))
      ny = min(size(c, 2), size(areaT, 2))
      nz = size(c, 3)
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      acc = 0.0_wp
      ! acc-kept: assumed-shape dummy c/areaT (dc-assumed-shape)
      !$acc parallel loop collapse(3) reduction(+:acc) present(c, h, areaT)
      do k = 1, nz
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               p = h(i, j, k)*c(i, j, k)
               acc = acc + p*areaT(i, j)
            end do
         end do
      end do
      total = acc
   end function compute_total_tracer

   function compute_total_content(content, areaT, nghost) result(total)
      !! `Σ content(i,j,k)·areaT(i,j)` over PHYSICAL cells (ghosts excluded).
      !! Same explicit-reduction pattern as `compute_total_h`.
      real(wp), intent(in) :: content(:, :, :)
      real(wp), intent(in) :: areaT(:, :)
      integer, intent(in) :: nghost
      real(wp) :: total
      real(wp) :: acc
      integer :: i, j, k, nx, ny, nz, i_lo, i_hi, j_lo, j_hi
      nx = min(size(content, 1), size(areaT, 1))
      ny = min(size(content, 2), size(areaT, 2))
      nz = size(content, 3)
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      acc = 0.0_wp
      ! acc-kept: assumed-shape dummy content/areaT (dc-assumed-shape)
      !$acc parallel loop collapse(3) reduction(+:acc) present(content, areaT)
      do k = 1, nz
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               acc = acc + content(i, j, k)*areaT(i, j)
            end do
         end do
      end do
      total = acc
   end function compute_total_content

   subroutine compute_ice_totals(wet_T, areaT, aice, vice, nghost, &
                                 wet_area, ci_area, hi_area)
       !! Σ wet_T·areaT, Σ aice·areaT and Σ vice·areaT over PHYSICAL cells (ghosts excluded) on WET
       !! cells; `aice`/`vice` are the scheme-neutral cell aggregates (`ice_aggregates_fill`, which
       !! owns the category gather). One pass, three `reduction(+:)` accumulators.
      real(wp), intent(in) :: wet_T(:, :), areaT(:, :)
      real(wp), intent(in) :: aice(:, :), vice(:, :)
      integer, intent(in) :: nghost
      real(wp), intent(out) :: wet_area, ci_area, hi_area
      real(wp) :: acc_w, acc_c, acc_h
      integer :: i, j, nx, ny, i_lo, i_hi, j_lo, j_hi

      nx = min(size(wet_T, 1), size(areaT, 1), size(aice, 1))
      ny = min(size(wet_T, 2), size(areaT, 2), size(aice, 2))
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      acc_w = 0.0_wp
      acc_c = 0.0_wp
      acc_h = 0.0_wp
      ! acc-kept: assumed-shape dummy wet_T/areaT/aice/vice (dc-assumed-shape)
      !$acc parallel loop collapse(2) reduction(+:acc_w, acc_c, acc_h) &
      !$acc&         present(wet_T, areaT, aice, vice)
      do j = j_lo, j_hi
         do i = i_lo, i_hi
            acc_w = acc_w + wet_T(i, j)*areaT(i, j)
            if (wet_T(i, j) > 0.5_wp) then
               acc_c = acc_c + aice(i, j)*areaT(i, j)
               acc_h = acc_h + vice(i, j)*areaT(i, j)
            end if
         end do
      end do
      wet_area = acc_w
      ci_area = acc_c
      hi_area = acc_h
   end subroutine compute_ice_totals

   function compute_total_ke(h_layer, u_face, v_face, areaT, nghost) result(total)
      !! Σ 0.5·h·(u_c²+v_c²)·areaT over PHYSICAL cells (ghosts excluded),
      !! using cell-centred face averages. Direct OpenACC reduction.
      real(wp), intent(in) :: h_layer(:, :, :)
      real(wp), intent(in) :: u_face(:, :, :), v_face(:, :, :)
      real(wp), intent(in) :: areaT(:, :)
      integer, intent(in) :: nghost
      real(wp) :: total
      real(wp) :: acc, uc, vc
      integer :: i, j, k, nx, ny, nz, i_lo, i_hi, j_lo, j_hi
      nx = min(size(h_layer, 1), size(u_face, 1) - 1, size(v_face, 1), size(areaT, 1))
      ny = min(size(h_layer, 2), size(u_face, 2), size(v_face, 2) - 1, size(areaT, 2))
      nz = min(size(h_layer, 3), size(u_face, 3), size(v_face, 3))
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      acc = 0.0_wp
      ! acc-kept: assumed-shape dummy h_layer/u_face/v_face/areaT (dc-assumed-shape)
      !$acc parallel loop collapse(3) reduction(+:acc) &
      !$acc&         private(uc, vc) present(h_layer, u_face, v_face, areaT)
      do k = 1, nz
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               uc = 0.5_wp*(u_face(i, j, k) + u_face(i + 1, j, k))
               vc = 0.5_wp*(v_face(i, j, k) + v_face(i, j + 1, k))
               acc = acc + 0.5_wp*h_layer(i, j, k)*(uc*uc + vc*vc)*areaT(i, j)
            end do
         end do
      end do
      total = acc
   end function compute_total_ke

   ! -------- EFP (order-invariant) reduction twins ------------
   ! Behind `[ocean.diag] reproducing_sums`; otherwise the FP kernels above run. See `rdb_efp`
   ! for the fixed-point decomposition + the cross-rank combine (`halo_allreduce_efp_list`), and
   ! `docs/CAPABILITIES_AND_LIMITATIONS.md` for the achievable guarantee.

   function compute_total_h_efp(h_layer, areaT, nghost) result(total)
       !! EFP twin of `compute_total_h`: order-invariant fixed-point Sigma h_layer*areaT over
       !! PHYSICAL cells. K-SLAB BLOCKED: a host loop over `k`, one device `reduction(+:e1..e6)`
       !! per slab, then a host-side `efp_carry` into the running total, which keeps each device
       !! reduction within `EFP_MAX_SUMMANDS` (MOM6's i/j block partition is not ported; the
       !! k-slab suffices at `EFP_PREC_WIDTH = 36`). Ghost exclusion + extent clamping match
       !! `compute_total_h`; a divergence would change what is summed between the FP and EFP paths.
      real(wp), intent(in) :: h_layer(:, :, :)
      real(wp), intent(in) :: areaT(:, :)
      integer, intent(in) :: nghost
      type(efp_t) :: total
      integer :: i, j, k, nx, ny, nz, i_lo, i_hi, j_lo, j_hi
      integer(int64) :: e1, e2, e3, e4, e5, e6, epoison
      integer(int64) :: d1, d2, d3, d4, d5, d6, dpoison
      integer(int64) :: slab_e(EFP_DIGITS)
      real(real64) :: val

      nx = min(size(h_layer, 1), size(areaT, 1))
      ny = min(size(h_layer, 2), size(areaT, 2))
      nz = size(h_layer, 3)
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      call efp_summands_guard(i_hi - i_lo + 1, j_hi - j_lo + 1, "compute_total_h_efp")

      total%v = 0_int64
      total%poison = 0_int64
      do k = 1, nz
         e1 = 0_int64
         e2 = 0_int64
         e3 = 0_int64
         e4 = 0_int64
         e5 = 0_int64
         e6 = 0_int64
         epoison = 0_int64
         ! acc-kept: EFP reproducing-sum path, left exactly as-is + assumed-shape dummy
         !$acc parallel loop collapse(2) reduction(+:e1,e2,e3,e4,e5,e6,epoison) &
         !$acc&         private(val, d1, d2, d3, d4, d5, d6, dpoison) present(h_layer, areaT)
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               val = real(h_layer(i, j, k), real64)*real(areaT(i, j), real64)
               call efp_decompose_impl(val, d1, d2, d3, d4, d5, d6, dpoison)
               e1 = e1 + d1
               e2 = e2 + d2
               e3 = e3 + d3
               e4 = e4 + d4
               e5 = e5 + d5
               e6 = e6 + d6
               epoison = epoison + dpoison
            end do
         end do
         slab_e = [e1, e2, e3, e4, e5, e6]
         call efp_carry(slab_e)
         total%v = total%v + slab_e
         call efp_carry(total%v)
         total%poison = total%poison + epoison
      end do
   end function compute_total_h_efp

   function compute_total_tracer_efp(c, h, areaT, nghost) result(total)
       !! EFP twin of `compute_total_tracer`; see `compute_total_h_efp` for the k-slab blocking.
       !! Ghost exclusion + extent clamping match `compute_total_tracer`.
      real(wp), intent(in) :: c(:, :, :)
         !! Tracer concentration `c`.
      real(wp), intent(in) :: h(:, :, :)
         !! Layer thickness; the total is `Σ h·c·areaT`.
      real(wp), intent(in) :: areaT(:, :)
      integer, intent(in) :: nghost
      type(efp_t) :: total
      integer :: i, j, k, nx, ny, nz, i_lo, i_hi, j_lo, j_hi
      integer(int64) :: e1, e2, e3, e4, e5, e6, epoison
      integer(int64) :: d1, d2, d3, d4, d5, d6, dpoison
      integer(int64) :: slab_e(EFP_DIGITS)
      real(real64) :: val

      nx = min(size(c, 1), size(areaT, 1))
      ny = min(size(c, 2), size(areaT, 2))
      nz = size(c, 3)
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      call efp_summands_guard(i_hi - i_lo + 1, j_hi - j_lo + 1, "compute_total_tracer_efp")

      total%v = 0_int64
      total%poison = 0_int64
      do k = 1, nz
         e1 = 0_int64
         e2 = 0_int64
         e3 = 0_int64
         e4 = 0_int64
         e5 = 0_int64
         e6 = 0_int64
         epoison = 0_int64
         ! acc-kept: EFP reproducing-sum path, left exactly as-is + assumed-shape dummy
         !$acc parallel loop collapse(2) reduction(+:e1,e2,e3,e4,e5,e6,epoison) &
         !$acc&         private(val, d1, d2, d3, d4, d5, d6, dpoison) present(c, h, areaT)
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               val = real(h(i, j, k)*c(i, j, k), real64)*real(areaT(i, j), real64)
               call efp_decompose_impl(val, d1, d2, d3, d4, d5, d6, dpoison)
               e1 = e1 + d1
               e2 = e2 + d2
               e3 = e3 + d3
               e4 = e4 + d4
               e5 = e5 + d5
               e6 = e6 + d6
               epoison = epoison + dpoison
            end do
         end do
         slab_e = [e1, e2, e3, e4, e5, e6]
         call efp_carry(slab_e)
         total%v = total%v + slab_e
         total%poison = total%poison + epoison
         call efp_carry(total%v)
      end do
   end function compute_total_tracer_efp

   function compute_total_content_efp(content, areaT, nghost) result(total)
       !! EFP twin of `compute_total_content`; see `compute_total_h_efp` for the k-slab blocking.
       !! Ghost exclusion + extent clamping match `compute_total_content`.
      real(wp), intent(in) :: content(:, :, :)
      real(wp), intent(in) :: areaT(:, :)
      integer, intent(in) :: nghost
      type(efp_t) :: total
      integer :: i, j, k, nx, ny, nz, i_lo, i_hi, j_lo, j_hi
      integer(int64) :: e1, e2, e3, e4, e5, e6, epoison
      integer(int64) :: d1, d2, d3, d4, d5, d6, dpoison
      integer(int64) :: slab_e(EFP_DIGITS)
      real(real64) :: val

      nx = min(size(content, 1), size(areaT, 1))
      ny = min(size(content, 2), size(areaT, 2))
      nz = size(content, 3)
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      call efp_summands_guard(i_hi - i_lo + 1, j_hi - j_lo + 1, "compute_total_content_efp")

      total%v = 0_int64
      total%poison = 0_int64
      do k = 1, nz
         e1 = 0_int64
         e2 = 0_int64
         e3 = 0_int64
         e4 = 0_int64
         e5 = 0_int64
         e6 = 0_int64
         epoison = 0_int64
         ! acc-kept: EFP reproducing-sum path, left exactly as-is + assumed-shape dummy
         !$acc parallel loop collapse(2) reduction(+:e1,e2,e3,e4,e5,e6,epoison) &
         !$acc&         private(val, d1, d2, d3, d4, d5, d6, dpoison) present(content, areaT)
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               val = real(content(i, j, k), real64)*real(areaT(i, j), real64)
               call efp_decompose_impl(val, d1, d2, d3, d4, d5, d6, dpoison)
               e1 = e1 + d1
               e2 = e2 + d2
               e3 = e3 + d3
               e4 = e4 + d4
               e5 = e5 + d5
               e6 = e6 + d6
               epoison = epoison + dpoison
            end do
         end do
         slab_e = [e1, e2, e3, e4, e5, e6]
         call efp_carry(slab_e)
         total%v = total%v + slab_e
         total%poison = total%poison + epoison
         call efp_carry(total%v)
      end do
   end function compute_total_content_efp

   function compute_total_ke_efp(h_layer, u_face, v_face, areaT, nghost) result(total)
       !! EFP twin of `compute_total_ke`; see `compute_total_h_efp` for the k-slab blocking.
       !! Face averaging + extent clamping match `compute_total_ke`.
      real(wp), intent(in) :: h_layer(:, :, :)
      real(wp), intent(in) :: u_face(:, :, :), v_face(:, :, :)
      real(wp), intent(in) :: areaT(:, :)
      integer, intent(in) :: nghost
      type(efp_t) :: total
      integer :: i, j, k, nx, ny, nz, i_lo, i_hi, j_lo, j_hi
      integer(int64) :: e1, e2, e3, e4, e5, e6, epoison
      integer(int64) :: d1, d2, d3, d4, d5, d6, dpoison
      integer(int64) :: slab_e(EFP_DIGITS)
      real(real64) :: val
      real(wp) :: uc, vc

      nx = min(size(h_layer, 1), size(u_face, 1) - 1, size(v_face, 1), size(areaT, 1))
      ny = min(size(h_layer, 2), size(u_face, 2), size(v_face, 2) - 1, size(areaT, 2))
      nz = min(size(h_layer, 3), size(u_face, 3), size(v_face, 3))
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      call efp_summands_guard(i_hi - i_lo + 1, j_hi - j_lo + 1, "compute_total_ke_efp")

      total%v = 0_int64
      total%poison = 0_int64
      do k = 1, nz
         e1 = 0_int64
         e2 = 0_int64
         e3 = 0_int64
         e4 = 0_int64
         e5 = 0_int64
         e6 = 0_int64
         epoison = 0_int64
         ! acc-kept: EFP reproducing-sum path, left exactly as-is + assumed-shape dummy
         !$acc parallel loop collapse(2) reduction(+:e1,e2,e3,e4,e5,e6,epoison) &
         !$acc&         private(val, uc, vc, d1, d2, d3, d4, d5, d6, dpoison) &
         !$acc&         present(h_layer, u_face, v_face, areaT)
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               uc = 0.5_wp*(u_face(i, j, k) + u_face(i + 1, j, k))
               vc = 0.5_wp*(v_face(i, j, k) + v_face(i, j + 1, k))
               val = real(0.5_wp*h_layer(i, j, k)*(uc*uc + vc*vc)*areaT(i, j), real64)
               call efp_decompose_impl(val, d1, d2, d3, d4, d5, d6, dpoison)
               e1 = e1 + d1
               e2 = e2 + d2
               e3 = e3 + d3
               e4 = e4 + d4
               e5 = e5 + d5
               e6 = e6 + d6
               epoison = epoison + dpoison
            end do
         end do
         slab_e = [e1, e2, e3, e4, e5, e6]
         call efp_carry(slab_e)
         total%v = total%v + slab_e
         total%poison = total%poison + epoison
         call efp_carry(total%v)
      end do
   end function compute_total_ke_efp

   subroutine compute_ice_totals_efp(wet_T, areaT, aice, vice, nghost, &
                                     wet_area_efp, ci_area_efp, hi_area_efp)
       !! EFP twin of `compute_ice_totals`. 2D only (no k-slab blocking), so a single
       !! `efp_summands_guard` call suffices. THREE SEPARATE single-pass reductions (one per
       !! accumulator, 7 reduction scalars each) rather than one kernel with all 21: the ice
       !! diagnostics are a status-cadence cold path, so the extra pass is free.
       !!
       !! **GPU defect this avoids** (NVHPC `-acc=gpu`): one `!$acc parallel loop reduction(...)`
       !! carrying 21 scalar accumulators (`ew*`/`ec*`/`eh*`) plus ~17 private scratch scalars and
       !! an un-annotated inner category-gather `do` ahead of the multi-`intent(out)`
       !! `efp_decompose_impl` call silently corrupted the reductions: the `poison` counter came
       !! back as run-invariant garbage, `efp_to_real` returned NaN, and the console's
       !! `g_wet_area > tiny(0.0_wp)` guard (false for NaN) left the ice mean at its `0.0_wp`
       !! default. Both the three-pass split and an explicit `!$acc loop seq` on any inner serial
       !! loop are required. Gate: `test_ocean_console_stats_efp`
       !! `test_ice_totals_efp_many_accumulators` (pins the VALUES, which must match
       !! `compute_ice_totals` on every backend). The category gather itself is no longer in these
       !! passes (the per-cell `aice`/`vice` aggregates come from `ice_aggregates_fill`); the
       !! three-pass shape is kept as proven.
      real(wp), intent(in) :: wet_T(:, :), areaT(:, :)
      real(wp), intent(in) :: aice(:, :), vice(:, :)
      integer, intent(in) :: nghost
      type(efp_t), intent(out) :: wet_area_efp, ci_area_efp, hi_area_efp
      integer :: i, j, nx, ny, i_lo, i_hi, j_lo, j_hi
      integer(int64) :: ew1, ew2, ew3, ew4, ew5, ew6, ewp
      integer(int64) :: ec1, ec2, ec3, ec4, ec5, ec6, ecp
      integer(int64) :: eh1, eh2, eh3, eh4, eh5, eh6, ehp
      integer(int64) :: dw1, dw2, dw3, dw4, dw5, dw6, dwp
      real(real64) :: val_w
      real(wp) :: ci, mice

      nx = min(size(wet_T, 1), size(areaT, 1), size(aice, 1))
      ny = min(size(wet_T, 2), size(areaT, 2), size(aice, 2))
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      call efp_summands_guard(i_hi - i_lo + 1, j_hi - j_lo + 1, "compute_ice_totals_efp")

      ! ---- Pass 1: wet area -- Sigma wet_T*areaT (does not touch part_size/m_ice).
      ew1 = 0_int64
      ew2 = 0_int64
      ew3 = 0_int64
      ew4 = 0_int64
      ew5 = 0_int64
      ew6 = 0_int64
      ewp = 0_int64
      ! acc-kept: EFP reproducing-sum path, left exactly as-is + assumed-shape dummy
      !$acc parallel loop collapse(2) reduction(+:ew1,ew2,ew3,ew4,ew5,ew6,ewp) &
      !$acc&    private(val_w, dw1, dw2, dw3, dw4, dw5, dw6, dwp) present(wet_T, areaT)
      do j = j_lo, j_hi
         do i = i_lo, i_hi
            val_w = real(wet_T(i, j)*areaT(i, j), real64)
            call efp_decompose_impl(val_w, dw1, dw2, dw3, dw4, dw5, dw6, dwp)
            ew1 = ew1 + dw1
            ew2 = ew2 + dw2
            ew3 = ew3 + dw3
            ew4 = ew4 + dw4
            ew5 = ew5 + dw5
            ew6 = ew6 + dw6
            ewp = ewp + dwp
         end do
      end do
      wet_area_efp%v = [ew1, ew2, ew3, ew4, ew5, ew6]
      wet_area_efp%poison = ewp
      call efp_carry(wet_area_efp%v)

      ! ---- Pass 2: ice-covered area -- Sigma ci*areaT. `dw1..dwp` are reused as the per-cell
      ! decompose scratch.
      ec1 = 0_int64
      ec2 = 0_int64
      ec3 = 0_int64
      ec4 = 0_int64
      ec5 = 0_int64
      ec6 = 0_int64
      ecp = 0_int64
      ! acc-kept: EFP reproducing-sum path, left exactly as-is + assumed-shape dummy
      !$acc parallel loop collapse(2) reduction(+:ec1,ec2,ec3,ec4,ec5,ec6,ecp) &
      !$acc&    private(ci, val_w, dw1, dw2, dw3, dw4, dw5, dw6, dwp) &
      !$acc&    present(wet_T, areaT, aice)
      do j = j_lo, j_hi
         do i = i_lo, i_hi
            ci = 0.0_wp
            if (wet_T(i, j) > 0.5_wp) ci = aice(i, j)
            val_w = real(ci*areaT(i, j), real64)
            call efp_decompose_impl(val_w, dw1, dw2, dw3, dw4, dw5, dw6, dwp)
            ec1 = ec1 + dw1
            ec2 = ec2 + dw2
            ec3 = ec3 + dw3
            ec4 = ec4 + dw4
            ec5 = ec5 + dw5
            ec6 = ec6 + dw6
            ecp = ecp + dwp
         end do
      end do
      ci_area_efp%v = [ec1, ec2, ec3, ec4, ec5, ec6]
      ci_area_efp%poison = ecp
      call efp_carry(ci_area_efp%v)

      ! ---- Pass 3: ice volume (as area) -- Sigma vice*areaT.
      eh1 = 0_int64
      eh2 = 0_int64
      eh3 = 0_int64
      eh4 = 0_int64
      eh5 = 0_int64
      eh6 = 0_int64
      ehp = 0_int64
      ! acc-kept: EFP reproducing-sum path, left exactly as-is + assumed-shape dummy
      !$acc parallel loop collapse(2) reduction(+:eh1,eh2,eh3,eh4,eh5,eh6,ehp) &
      !$acc&    private(mice, val_w, dw1, dw2, dw3, dw4, dw5, dw6, dwp) &
      !$acc&    present(wet_T, areaT, vice)
      do j = j_lo, j_hi
         do i = i_lo, i_hi
            mice = 0.0_wp
            if (wet_T(i, j) > 0.5_wp) mice = vice(i, j)
            val_w = real(mice*areaT(i, j), real64)
            call efp_decompose_impl(val_w, dw1, dw2, dw3, dw4, dw5, dw6, dwp)
            eh1 = eh1 + dw1
            eh2 = eh2 + dw2
            eh3 = eh3 + dw3
            eh4 = eh4 + dw4
            eh5 = eh5 + dw5
            eh6 = eh6 + dw6
            ehp = ehp + dwp
         end do
      end do
      hi_area_efp%v = [eh1, eh2, eh3, eh4, eh5, eh6]
      hi_area_efp%poison = ehp
      call efp_carry(hi_area_efp%v)
   end subroutine compute_ice_totals_efp

   pure function cfl_cell_value(u_l, u_r, v_l, v_r, idx, idy, dt) result(cfl)
       !! Per-cell advective CFL from the C-grid face-velocity pairs and metric inverses:
       !! `cfl = (|u_c|·idx + |v_c|·idy)·dt`, `u_c`/`v_c` the face averages. `!$acc routine seq`
       !! so it inlines into the reduction loops below. Sole home of the CFL formula, shared by
       !! the gated and un-gated `compute_max_cfl` loops.
      !$acc routine seq
      real(wp), intent(in) :: u_l, u_r, v_l, v_r, idx, idy, dt
      real(wp) :: cfl, uc, vc
      uc = 0.5_wp*(u_l + u_r)
      vc = 0.5_wp*(v_l + v_r)
      cfl = (abs(uc)*idx + abs(vc)*idy)*dt
   end function cfl_cell_value

   function compute_max_cfl(u_face, v_face, idxT, idyT, dt, nghost, h_layer, vanish_tol) &
      result(max_cfl)
       !! max (|u_c|·dt·idxT + |v_c|·dt·idyT) over PHYSICAL cells (ghosts excluded). idxT/idyT are
       !! metric inverses (= 1/dx,1/dy on uniform).
       !!
       !! Optional gate: when `h_layer` + `vanish_tol` are BOTH present, cells with
       !! `h_layer(i,j,k) <= vanish_tol` are skipped: a vanished cell carries no real momentum and
       !! its face-averaged velocity spike should not trigger a CFL panic. Absent ⇒ un-gated.
       !!
       !! The gated and un-gated forms are separate loops, dispatched before the
       !! `!$acc parallel loop`, to keep absent optionals out of the parallel body.
      real(wp), intent(in) :: u_face(:, :, :), v_face(:, :, :)
      real(wp), intent(in) :: idxT(:, :), idyT(:, :)
      real(wp), intent(in) :: dt
      integer, intent(in) :: nghost
      real(wp), intent(in), optional :: h_layer(:, :, :)
         !! Centre-cell thickness (m). Required together with `vanish_tol`.
      real(wp), intent(in), optional :: vanish_tol
         !! Cells with h_layer <= vanish_tol are excluded. Required
         !! together with `h_layer`.
      real(wp) :: max_cfl
      real(wp) :: acc
      integer :: i, j, k, nx, ny, nz, i_lo, i_hi, j_lo, j_hi
      logical :: gate

      nx = min(size(u_face, 1) - 1, size(v_face, 1), size(idxT, 1))
      ny = min(size(u_face, 2), size(v_face, 2) - 1, size(idyT, 2))
      nz = min(size(u_face, 3), size(v_face, 3))
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      gate = present(h_layer) .and. present(vanish_tol)

      if (gate) then
         ! Gated path: skip cells where h_layer <= vanish_tol.
         ! Separate loop so the compiler keeps the !$acc parallel region clean
         ! (no absent-optional reference inside the parallel body).
         acc = 0.0_wp
         ! acc-kept: assumed-shape dummy u_face/v_face/h_layer/idxT/idyT (dc-assumed-shape)
         !$acc parallel loop collapse(3) reduction(max:acc) &
         !$acc&         present(u_face, v_face, h_layer, idxT, idyT)
         do k = 1, nz
            do j = j_lo, j_hi
               do i = i_lo, i_hi
                  if (h_layer(i, j, k) > vanish_tol) then
                     acc = max(acc, cfl_cell_value( &
                               u_face(i, j, k), u_face(i + 1, j, k), &
                               v_face(i, j, k), v_face(i, j + 1, k), &
                               idxT(i, j), idyT(i, j), dt))
                  end if
               end do
            end do
         end do
      else
         ! Un-gated path: all layers contribute.
         acc = 0.0_wp
         ! acc-kept: assumed-shape dummy u_face/v_face/idxT/idyT (dc-assumed-shape)
         !$acc parallel loop collapse(3) reduction(max:acc) &
         !$acc&         present(u_face, v_face, idxT, idyT)
         do k = 1, nz
            do j = j_lo, j_hi
               do i = i_lo, i_hi
                  acc = max(acc, cfl_cell_value( &
                            u_face(i, j, k), u_face(i + 1, j, k), &
                            v_face(i, j, k), v_face(i, j + 1, k), &
                            idxT(i, j), idyT(i, j), dt))
               end do
            end do
         end do
      end if
      max_cfl = acc
   end function compute_max_cfl

end module rdb_ocean_console_stats
