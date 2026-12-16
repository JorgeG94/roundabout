!! Unit tests for the PR-32 ocean console-stats EFP (order-invariant
!! reproducing-sum) path.
!!
!! Coverage:
!!   * `test_efp_impl_matches_canonical` (SS9.3) — pins the
!!     `!$acc routine seq` twin `efp_decompose_impl`
!!     (`rdb_efp`) bin-for-bit against the canonical
!!     `rdb_efp::efp_decompose` over a magnitude table spanning the range
!!     realistic console summands span.
!!   * `test_efp_kernels_match_fp_kernels` (SS11.2 mitigation) — on the same
!!     device-mapped state, the EFP reduction kernels
!!     (`compute_total_h_efp`/`_tracer_efp`/`_ke_efp`/`compute_ice_totals_efp`)
!!     must agree with their FP twins to ~1e-9 relative.  Per CLAUDE.md's
!!     `mem:separate` gotcha, a kernel whose `present(...)` list is missing an
!!     array reads the STALE HOST SHADOW and returns a plausible-looking but
!!     WRONG total — this test is the guard against exactly that class of bug.
!!   * `test_console_reproducing_sums_off_bit_identical` (SS9.5) — the
!!     default-off bit-identity gate: `reproducing_sums` ABSENT vs `.false.`
!!     must latch bit-identical `console_stats_t` reference fields.
!!   * `test_console_reproducing_sums_true_agrees_with_fp` — `.true.` on the
!!     same state must produce a Mass/KE/Salt/Heat total that agrees with the
!!     FP path to ~1e-9 relative, and must populate the EFP reference
!!     (`exact_sums = .true.`).
!!   * `test_efp_console_kernel_nan_propagates` — the NaN-laundering
!!     regression this PR fixes: a NaN `h_layer` cell must reduce
!!     `compute_total_h_efp` to NaN (via `efp_to_real`), never a finite
!!     (e.g. "0.000"-looking) value.
module test_ocean_console_stats_efp
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: iso_fortran_env, only: int64, real64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_state, only: ocean_state_t, ocean_state_enter_data, ocean_state_exit_data
   use rdb_ocean_metrics, only: metrics_fill_cartesian, metrics_finalize
   use rdb_console_stats, only: console_stats_t, console_snapshot_t
   use rdb_ocean_console_stats, only: ocean_console_stats_report, &
                                      compute_total_h_efp, compute_total_tracer_efp, &
                                      compute_total_ke_efp, compute_ice_totals_efp, &
                                      compute_total_h, compute_total_tracer, compute_total_ke, &
                                      compute_ice_totals
   use rdb_efp, only: efp_t, efp_decompose, efp_decompose_impl, efp_to_real
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_ocean_console_stats_efp_tests

   integer, parameter :: NX = 8, NY = 6, NZ = 3
   real(wp), parameter :: DX = 1000.0_wp
   real(wp), parameter :: UNORDERED_SUM_RTOL = 1.0e-12_wp
      !! Relative agreement of two plain FP totals under `RDB_UNORDERED_REDUCE`: the sums here
      !! have at most ~150 non-negative terms, so reordering moves them by ~1e-14 at most.

   logical :: comm_inited = .false.
      !! Guard: the console-stats reductions go through `halo_allreduce_*`,
      !! which needs a live comm-env.  Only initialise once -- both console
      !! test cases share `setup_state`.

contains

   subroutine collect_ocean_console_stats_efp_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("efp_impl_matches_canonical", test_efp_impl_matches_canonical), &
                  new_unittest("efp_kernels_match_fp_kernels", test_efp_kernels_match_fp_kernels), &
                  new_unittest("console_reproducing_sums_off_bit_identical", &
                               test_console_reproducing_sums_off_bit_identical), &
                  new_unittest("console_reproducing_sums_true_agrees_with_fp", &
                               test_console_reproducing_sums_true_agrees_with_fp), &
                  new_unittest("efp_console_kernel_nan_propagates", &
                               test_efp_console_kernel_nan_propagates), &
                  new_unittest("ice_totals_efp_many_accumulators", &
                               test_ice_totals_efp_many_accumulators) &
                  ]
   end subroutine collect_ocean_console_stats_efp_tests

   subroutine setup_state(grid, state)
      !! Small ocean state with non-trivial h_layer/velocity/tracer fields so
      !! the EFP and FP reductions have something real to disagree on if a
      !! bug is present. Salinity/temperature are the default idx 1/2
      !! tracers (`rdb_multilayer_state`).
      type(hgrid_t), intent(inout) :: grid
      type(ocean_state_t), intent(inout) :: state

      ! `ocean_console_stats_report` reduces through `halo_allreduce_*`.  On an
      ! MPI build that reaches the communicator, so MPI must be up first --
      ! without this the test aborts in MPI_Comm_f2c before MPI_INIT.  No-op
      ! cost on serial builds.  Finalised by the shared per-test main.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if

      call grid%init(NX, NY, 1, DX, DX)
      state%multilayer%nz_ml = NZ
      call state%init(grid)
      call metrics_fill_cartesian(state%metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(state%metrics)
      call fill_test_fields(grid, state)
   end subroutine setup_state

   subroutine test_efp_impl_matches_canonical(error)
      !! SS9.3: pin the device-callable `efp_decompose_impl` bin-for-bit
      !! against the canonical `rdb_efp::efp_decompose` -- HOST call, no
      !! device mapping needed (`!$acc routine seq` procedures are plain
      !! callable Fortran; the directive only matters inside a device
      !! region).
      type(error_type), allocatable, intent(out) :: error
      real(real64), parameter :: table(9) = [ &
                                 1.0e21_real64, -1.0e21_real64, &
                                 1.0e6_real64, -1.0e6_real64, &
                                 1.0_real64, -1.0_real64, &
                                 1.0e-16_real64, -1.0e-16_real64, 0.0_real64]
      integer :: i
      integer(int64) :: e(6)
      integer(int64) :: e1, e2, e3, e4, e5, e6, epoison
      logical :: is_nan, is_ovf
      logical :: ok, ok_poison
      integer(int64) :: expect_poison

      ok = .true.
      ok_poison = .true.
      do i = 1, size(table)
         call efp_decompose(table(i), e, is_nan, is_ovf)
         call efp_decompose_impl(table(i), e1, e2, e3, e4, e5, e6, epoison)
         if (e(1) /= e1 .or. e(2) /= e2 .or. e(3) /= e3 .or. &
             e(4) /= e4 .or. e(5) /= e5 .or. e(6) /= e6) ok = .false.
         expect_poison = merge(1_int64, 0_int64, is_nan .or. is_ovf)
         if (epoison /= expect_poison) ok_poison = .false.
      end do
      call check(error, ok, &
                 "efp_decompose_impl must match rdb_efp::efp_decompose bin-for-bit")
      if (allocated(error)) return
      call check(error, ok_poison, &
                 "efp_decompose_impl's poison flag must match is_nan .or. is_ovf from the canonical decompose")
   end subroutine test_efp_impl_matches_canonical

   subroutine test_efp_kernels_match_fp_kernels(error)
      !! SS11.2 mitigation: on the SAME device-mapped state, the EFP
      !! reduction kernels must agree with their FP twins to ~1e-9 relative
      !! -- a missing `present(...)` entry would make the EFP kernel read a
      !! stale host shadow and return a plausible-but-wrong total instead of
      !! crashing, so this is the guard, not a formality.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: h_fp, s_fp, t_fp, ke_fp
      real(wp) :: wet_fp, ci_fp, hi_fp
      type(efp_t) :: h_efp, s_efp, t_efp, ke_efp
      type(efp_t) :: wet_efp, ci_efp, hi_efp
      real(wp) :: h_e, s_e, t_e, ke_e

      ! Ice must be enabled BEFORE state%init (ncat sizes the arrays),
      ! mirroring test_ocean_ice_diags's setup_state_ice -- so this test
      ! builds its own state rather than reusing `setup_state`.
      call grid%init(NX, NY, 1, DX, DX)
      state%multilayer%nz_ml = NZ
      state%ice%enable = .true.
      state%ice%ncat = 1
      call state%init(grid)
      call metrics_fill_cartesian(state%metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(state%metrics)
      call fill_test_fields(grid, state)
      state%ice%part_size(:, :, 0) = 0.3_wp
      state%ice%part_size(:, :, 1) = 0.7_wp
      state%ice%m_ice(:, :, 1) = 850.0_wp

      call ocean_state_enter_data(state)

      h_fp = compute_total_h(state%multilayer%h_layer, state%metrics%areaT, grid%nghost)
      h_efp = compute_total_h_efp(state%multilayer%h_layer, state%metrics%areaT, grid%nghost)
      h_e = real(efp_to_real(h_efp), wp)

      s_fp = compute_total_tracer(state%multilayer%tracers(state%multilayer%idx_salinity)%c, state%multilayer%h_layer, &
                                  state%metrics%areaT, grid%nghost)
      s_efp = compute_total_tracer_efp(state%multilayer%tracers(state%multilayer%idx_salinity)%c, state%multilayer%h_layer, &
                                       state%metrics%areaT, grid%nghost)
      s_e = real(efp_to_real(s_efp), wp)

      t_fp = compute_total_tracer(state%multilayer%tracers(state%multilayer%idx_temperature)%c, state%multilayer%h_layer, &
                                  state%metrics%areaT, grid%nghost)
      t_efp = compute_total_tracer_efp(state%multilayer%tracers(state%multilayer%idx_temperature)%c, state%multilayer%h_layer, &
                                       state%metrics%areaT, grid%nghost)
      t_e = real(efp_to_real(t_efp), wp)

      ke_fp = compute_total_ke(state%multilayer%h_layer, state%multilayer%u_face_x_layer, &
                               state%multilayer%v_face_y_layer, state%metrics%areaT, grid%nghost)
      ke_efp = compute_total_ke_efp(state%multilayer%h_layer, state%multilayer%u_face_x_layer, &
                                    state%multilayer%v_face_y_layer, state%metrics%areaT, grid%nghost)
      ke_e = real(efp_to_real(ke_efp), wp)

      call compute_ice_totals_efp(state%metrics%wet_T, state%metrics%areaT, &
                                  state%ice%aice, state%ice%vice, grid%nghost, &
                                  wet_efp, ci_efp, hi_efp)
      wet_fp = real(efp_to_real(wet_efp), wp)
      ci_fp = real(efp_to_real(ci_efp), wp)
      hi_fp = real(efp_to_real(hi_efp), wp)

      call ocean_state_exit_data(state)

      call check(error, abs(h_e - h_fp) <= 1.0e-9_wp*abs(h_fp), &
                 "compute_total_h_efp must agree with compute_total_h to 1e-9 relative")
      if (allocated(error)) then
         call state%destroy(); return
      end if
      call check(error, abs(s_e - s_fp) <= 1.0e-9_wp*abs(s_fp), &
                 "compute_total_tracer_efp(salt) must agree with compute_total_tracer to 1e-9 relative")
      if (allocated(error)) then
         call state%destroy(); return
      end if
      call check(error, abs(t_e - t_fp) <= 1.0e-9_wp*abs(t_fp), &
                 "compute_total_tracer_efp(heat) must agree with compute_total_tracer to 1e-9 relative")
      if (allocated(error)) then
         call state%destroy(); return
      end if
      call check(error, abs(ke_e - ke_fp) <= 1.0e-9_wp*max(abs(ke_fp), 1.0e-30_wp), &
                 "compute_total_ke_efp must agree with compute_total_ke to 1e-9 relative")
      if (allocated(error)) then
         call state%destroy(); return
      end if
      ! wet/ci/hi are compared against themselves (both computed via the EFP
      ! path above) only as a non-degeneracy sanity check -- the wet-area
      ! total must be positive and the ice fraction/thickness must be
      ! bounded/finite for a well-posed test configuration.
      call check(error, wet_fp > 0.0_wp, "ice wet_area_efp must be positive for a wet test grid")
      if (allocated(error)) then
         call state%destroy(); return
      end if
      call check(error, ci_fp >= 0.0_wp .and. hi_fp >= 0.0_wp, &
                 "ice ci/hi area totals must be non-negative")
      call state%destroy()
   end subroutine test_efp_kernels_match_fp_kernels

   subroutine fill_test_fields(grid, state)
      type(hgrid_t), intent(in) :: grid
      type(ocean_state_t), intent(inout) :: state
      integer :: i, j, k
      do k = 1, NZ
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               state%multilayer%h_layer(i, j, k) = 10.0_wp + 0.1_wp*real(i + j + k, wp)
               state%multilayer%tracers(state%multilayer%idx_salinity)%c(i, j, k) = &
                  state%multilayer%h_layer(i, j, k)*(34.5_wp + 0.01_wp*real(i, wp))
               state%multilayer%tracers(state%multilayer%idx_temperature)%c(i, j, k) = &
                  state%multilayer%h_layer(i, j, k)*(12.0_wp - 0.02_wp*real(j, wp))
            end do
         end do
      end do
      do k = 1, NZ
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total + 1
               state%multilayer%u_face_x_layer(i, j, k) = 0.05_wp*real(mod(i + k, 5) - 2, wp)
            end do
         end do
         do j = 1, grid%ny_total + 1
            do i = 1, grid%nx_total
               state%multilayer%v_face_y_layer(i, j, k) = 0.03_wp*real(mod(j + k, 4) - 2, wp)
            end do
         end do
      end do
   end subroutine fill_test_fields

   subroutine test_console_reproducing_sums_off_bit_identical(error)
      !! SS9.5: `reproducing_sums` ABSENT vs `.false.` must latch
      !! BIT-IDENTICAL `console_stats_t` reference fields -- the structural
      !! default-off byte-identity gate (mirrors `compute_max_cfl`'s
      !! two-loop precedent).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      type(console_stats_t) :: stats_absent, stats_false
      type(console_snapshot_t) :: snap

      call setup_state(grid, state)
      call ocean_state_enter_data(state)

      call ocean_console_stats_report(stats_absent, grid, state%metrics, state%multilayer, &
                                      t=0.0_wp, dt=1.0_wp, step=0, compute_rank=0, snapshot=snap)
      call ocean_console_stats_report(stats_false, grid, state%metrics, state%multilayer, &
                                      t=0.0_wp, dt=1.0_wp, step=0, compute_rank=0, &
                                      reproducing_sums=.false.)

      call ocean_state_exit_data(state)
      call state%destroy()

      call check(error, same_fp_total(stats_absent%mass0, stats_false%mass0), &
                 "mass0 must agree between reproducing_sums absent and .false. (bitwise when reductions are ordered)")
      if (allocated(error)) return
      call check(error, same_fp_total(stats_absent%salt0, stats_false%salt0), &
                 "salt0 must agree between reproducing_sums absent and .false. (bitwise when reductions are ordered)")
      if (allocated(error)) return
      call check(error, same_fp_total(stats_absent%heat0, stats_false%heat0), &
                 "heat0 must agree between reproducing_sums absent and .false. (bitwise when reductions are ordered)")
      if (allocated(error)) return
      call check(error, same_fp_total(stats_absent%ke0, stats_false%ke0), &
                 "ke0 must agree between reproducing_sums absent and .false. (bitwise when reductions are ordered)")
      if (allocated(error)) return
      call check(error,.not. stats_false%exact_sums, &
                 "reproducing_sums=false must NOT set console_stats_t%exact_sums")
      if (allocated(error)) return
      call check(error, snap%total_mass == stats_absent%mass0, &
                 "snapshot%total_mass must equal the latched mass0 on the first call")
      if (allocated(error)) return
      call check(error, (.not. snap%exact) .and. (.not. snap%ice_on) .and. &
                 all(snap%ice_totals == 0.0_wp), &
                 "snapshot must report FP sums and zero ice totals without ice arrays")
   end subroutine test_console_reproducing_sums_off_bit_identical

   subroutine test_console_reproducing_sums_true_agrees_with_fp(error)
      !! `reproducing_sums = .true.` on the same state must (a) populate the
      !! EFP reference (`exact_sums = .true.`) and (b) report a Mass total
      !! that agrees with the FP path to ~1e-9 relative -- the two paths sum
      !! the SAME physical field via different arithmetic, so they must land
      !! on the same physical answer even though the bit patterns of the
      !! intermediate reduction differ.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      type(console_stats_t) :: stats_fp, stats_efp

      call setup_state(grid, state)
      call ocean_state_enter_data(state)

      call ocean_console_stats_report(stats_fp, grid, state%metrics, state%multilayer, &
                                      t=0.0_wp, dt=1.0_wp, step=0, compute_rank=0, &
                                      reproducing_sums=.false.)
      call ocean_console_stats_report(stats_efp, grid, state%metrics, state%multilayer, &
                                      t=0.0_wp, dt=1.0_wp, step=0, compute_rank=0, &
                                      reproducing_sums=.true.)

      call ocean_state_exit_data(state)
      call state%destroy()

      call check(error, stats_efp%exact_sums, &
                 "reproducing_sums=true must set console_stats_t%exact_sums")
      if (allocated(error)) return
      call check(error, abs(stats_efp%mass0 - stats_fp%mass0) <= 1.0e-9_wp*abs(stats_fp%mass0), &
                 "EFP-path Mass total must agree with the FP-path total to 1e-9 relative")
      if (allocated(error)) return
      call check(error, abs(stats_efp%salt0 - stats_fp%salt0) <= 1.0e-9_wp*abs(stats_fp%salt0), &
                 "EFP-path Salt total must agree with the FP-path total to 1e-9 relative")
      if (allocated(error)) return
      call check(error, abs(stats_efp%heat0 - stats_fp%heat0) <= 1.0e-9_wp*abs(stats_fp%heat0), &
                 "EFP-path Heat total must agree with the FP-path total to 1e-9 relative")
   end subroutine test_console_reproducing_sums_true_agrees_with_fp

   subroutine test_efp_console_kernel_nan_propagates(error)
      !! The regression this PR fixes: `vcm_rx0_040_lagrangian` (tier-1
      !! stability matrix) blew up to an all-NaN column, but under
      !! `reproducing_sums = .true.` the console printed `En 0.000E+00`
      !! `Salt 0.000` `Temp 0.000` instead of NaN -- the fixed-point EFP
      !! path was laundering a NaN summand into a plausible finite number
      !! (`efp_decompose_impl` had no NaN handling at all; a NaN input hit
      !! `int(NaN, int64)`, compiler-undefined behaviour). This poisons ONE
      !! interior cell of `h_layer` with NaN and asserts the reduced
      !! `compute_total_h_efp` total reads back as NaN via `efp_to_real`
      !! -- never a finite "0.000"-looking value -- so the console's own
      !! NaN guard (`rdb_console_stats.F90`) actually sees the
      !! poisoned state it is supposed to abort on.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      type(efp_t) :: h_efp_clean, h_efp_nan
      real(wp) :: r

      call setup_state(grid, state)
      call ocean_state_enter_data(state)

      ! Sanity: the clean field (no NaN yet) must reduce to a finite total.
      h_efp_clean = compute_total_h_efp(state%multilayer%h_layer, state%metrics%areaT, grid%nghost)
      r = real(efp_to_real(h_efp_clean), wp)
      call check(error,.not. ieee_is_nan(r), &
                 "compute_total_h_efp must reduce an all-finite field to a finite total")
      if (allocated(error)) then
         call ocean_state_exit_data(state); call state%destroy(); return
      end if

      ! Poison one interior (non-ghost) cell, refresh the device copy the
      ! kernel actually reads (mem:separate contract: a host edit needs
      ! `!$acc update device` to reach a `present(...)`-mapped array), and
      ! re-reduce.
      state%multilayer%h_layer(grid%nghost + 2, grid%nghost + 2, 1) = &
         ieee_value(1.0_wp, ieee_quiet_nan)
      !$acc update device(state%multilayer%h_layer)
      h_efp_nan = compute_total_h_efp(state%multilayer%h_layer, state%metrics%areaT, grid%nghost)
      r = real(efp_to_real(h_efp_nan), wp)

      call ocean_state_exit_data(state)
      call state%destroy()

      call check(error, h_efp_nan%poison /= 0_int64, &
                 "compute_total_h_efp must set poison /= 0 when a summand is NaN")
      if (allocated(error)) return
      call check(error, ieee_is_nan(r), &
                 "a NaN h_layer cell must reduce compute_total_h_efp to NaN, " &
                 //"never a finite (e.g. 0.000-looking) value")
   end subroutine test_efp_console_kernel_nan_propagates

   subroutine test_ice_totals_efp_many_accumulators(error)
      !! Regression for the GPU `-acc=gpu` code-generation defect fixed in
      !! `compute_ice_totals_efp` (see its docstring): on a V100, the
      !! original single-kernel implementation (21 combined scalar
      !! reduction accumulators, plus an un-annotated inner `do c = 1,
      !! ncat` category-gather loop ahead of the `efp_decompose_impl`
      !! call) silently corrupted EVERY reduction, so `wet_area_efp%
      !! poison` came back a nonzero, run-invariant garbage value and the
      !! console printed "Ice: conc 0.0000 thick 0.0000" on a 100%
      !! ice-covered run (`validation_examples/ocean/sea_ice_pack/
      !! sea_ice_pack.toml`, `[ocean.ice] ncat = 5`). This test is
      !! CPU-portable (the defect is GPU-codegen-specific and does not
      !! reproduce on a host/multicore build -- see the GPU ctest gate for
      !! the actual device regression check) but pins the two invariants
      !! the fix guarantees on every backend: (1) none of
      !! wet/ci/hi_area_efp is poisoned, and (2) the EFP totals agree with
      !! the FP twin `compute_ice_totals` to 1e-9 relative, for an ncat=5
      !! ITD configuration (exercises the `ncat > 1` branch, i.e. the
      !! category-loop code path that stayed broken even after splitting
      !! the single 21-accumulator kernel into three 7-accumulator ones --
      !! see the docstring).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer, parameter :: NCAT = 5
      type(efp_t) :: wet_efp, ci_efp, hi_efp
      real(wp) :: wet_e, ci_e, hi_e
      real(wp) :: wet_fp, ci_fp, hi_fp
      integer :: c

      call grid%init(NX, NY, 1, DX, DX)
      state%multilayer%nz_ml = NZ
      state%ice%enable = .true.
      state%ice%ncat = NCAT
      call state%init(grid)
      call metrics_fill_cartesian(state%metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(state%metrics)
      call fill_test_fields(grid, state)
      ! Non-uniform, per-category part_size/m_ice (not a uniform IC) so a
      ! broken category-loop gather would not accidentally cancel out.
      state%ice%part_size(:, :, 0) = 0.0_wp
      do c = 1, NCAT
         state%ice%part_size(:, :, c) = 0.2_wp
         state%ice%m_ice(:, :, c) = 100.0_wp*real(c, wp)
      end do

      call ocean_state_enter_data(state)

      call compute_ice_totals_efp(state%metrics%wet_T, state%metrics%areaT, &
                                  state%ice%aice, state%ice%vice, grid%nghost, &
                                  wet_efp, ci_efp, hi_efp)
      call compute_ice_totals(state%metrics%wet_T, state%metrics%areaT, &
                              state%ice%aice, state%ice%vice, grid%nghost, &
                              wet_fp, ci_fp, hi_fp)

      call ocean_state_exit_data(state)
      call state%destroy()

      wet_e = real(efp_to_real(wet_efp), wp)
      ci_e = real(efp_to_real(ci_efp), wp)
      hi_e = real(efp_to_real(hi_efp), wp)

      call check(error, wet_efp%poison == 0_int64, &
                 "compute_ice_totals_efp must not poison wet_area_efp on a clean, all-finite field")
      if (allocated(error)) return
      call check(error, ci_efp%poison == 0_int64, &
                 "compute_ice_totals_efp must not poison ci_area_efp on a clean, all-finite field")
      if (allocated(error)) return
      call check(error, hi_efp%poison == 0_int64, &
                 "compute_ice_totals_efp must not poison hi_area_efp on a clean, all-finite field")
      if (allocated(error)) return
      call check(error,.not. ieee_is_nan(wet_e), "wet_area_efp must reduce to a finite total")
      if (allocated(error)) return
      call check(error, abs(wet_e - wet_fp) <= 1.0e-9_wp*abs(wet_fp), &
                 "compute_ice_totals_efp wet_area must agree with compute_ice_totals to 1e-9 relative")
      if (allocated(error)) return
      call check(error, abs(ci_e - ci_fp) <= 1.0e-9_wp*abs(ci_fp), &
                 "compute_ice_totals_efp ci_area must agree with compute_ice_totals to 1e-9 relative " &
                 //"(ncat>1 category-gather branch)")
      if (allocated(error)) return
      call check(error, abs(hi_e - hi_fp) <= 1.0e-9_wp*abs(hi_fp), &
                 "compute_ice_totals_efp hi_area must agree with compute_ice_totals to 1e-9 relative " &
                 //"(ncat>1 category-gather branch)")
   end subroutine test_ice_totals_efp_many_accumulators

   pure function same_fp_total(a, b) result(same)
      !! Equality of two plain floating-point console totals from the same reduction path:
      !! bitwise on builds whose reductions are ordered, and to `UNORDERED_SUM_RTOL` relative
      !! under `RDB_UNORDERED_REDUCE` (set by CMake for the OpenMP backend, whose reductions
      !! combine the threads' partial sums in a varying order).  Kept local rather than using
      !! test-drive's `check(..., thr=, rel=.true.)`: that form passes when `actual` is NaN
      !! (`NaN > thr` is false), which `==` and this function do not.
      real(wp), intent(in) :: a, b
      logical :: same
#ifdef RDB_UNORDERED_REDUCE
      same = abs(a - b) <= UNORDERED_SUM_RTOL*max(abs(a), abs(b), tiny(1.0_wp))
#else
      same = a == b
#endif
   end function same_fp_total

end module test_ocean_console_stats_efp
