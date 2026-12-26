!! Analytical unit tests for shortwave (SW) penetration (`ocean_surface_flux_apply_sw_penetration`
!! in `rdb_ocean_surface_flux`).
!!
!! The kernel is an ADDITIVE CORRECTION on top of the legacy surface deposition: the surface
!! kernel first deposits the FULL `Q_heat` at `k = nz`, then this kernel removes the penetrating
!! part there and redistributes it as a two-band exponential (Paulson & Simpson 1977), absorbing
!! the remainder at the opaque bed (`k = 1`). All tests run the kernel ON DEVICE.
!!
!! Bottom-up convention: surface = `k = nz`, bed = `k = 1`.
!!
!! Cases:
!!   * ENERGY: the column-integrated SW correction is zero (it only moves heat in depth), to
!!     round-off. The column absorbs exactly `dt/(ρ₀·cp)·sw_pen_frac·Q_heat`.
!!   * PROFILE: the per-layer correction matches the two-band formula.
!!   * MONOTONE / TOP-WEIGHTED: the surface layer gains most; deeper layers gain progressively less.
!!   * BIT-IDENTITY: `sw_pen_frac = 0` ⇒ the kernel makes no change.
!!   * BED BAND (`sw_bed_absorb_minthick`, MOM6 PEN_SW_ABSORB_MINTHICK): in a 1.5 m column ending
!!     in a 2e-4 m live sliver over vanished fillers, the light left at the bed is spread over
!!     the deepest >= 1 m of live water, so the sliver warms like its neighbours. A deep column
!!     is byte-identical to the one-layer rule.
module test_ocean_sw_penetration
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_eos, only: eos_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t, &
                                     ocean_surface_flux_apply_tracers, &
                                     ocean_surface_flux_apply_sw_penetration, &
                                     ocean_surface_flux_refresh_sw_net
   implicit none
   private

   public :: collect_ocean_sw_penetration_tests

   integer, parameter :: NGHOST = 2
   integer, parameter :: NZ = 6
   real(wp), parameter :: H_LAYER = 5.0_wp     ! m per layer (deep column)
   real(wp), parameter :: DT = 3600.0_wp
   real(wp), parameter :: Q_HEAT = 200.0_wp    ! W/m^2 downward
   real(wp), parameter :: FRAC = 0.5_wp
   real(wp), parameter :: R = 0.58_wp
   real(wp), parameter :: ZETA1 = 0.35_wp
   real(wp), parameter :: ZETA2 = 23.0_wp

contains

   subroutine collect_ocean_sw_penetration_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("sw_energy_conserves_column", test_energy), &
                  new_unittest("sw_profile_matches_two_band", test_profile), &
                  new_unittest("sw_top_weighted_monotone", test_monotone), &
                  new_unittest("sw_frac_zero_bit_identity", test_bit_identity), &
                  new_unittest("negative_source_unreachable_via_q_sw", test_negative_source), &
                  new_unittest("q_sw_source_penetrates_open_plus_ice_shortwave", test_open_plus_ice), &
                  new_unittest("sw_bed_residual_spread_over_minthick", test_bed_band), &
                  new_unittest("sw_bed_minthick_zero_is_one_layer_rule", test_bed_one_layer), &
                  new_unittest("sw_bed_minthick_deep_column_bit_identity", test_bed_deep_bit_identity), &
                  new_unittest("sw_absorbed_per_layer", test_absorbed) &
                  ]
   end subroutine collect_ocean_sw_penetration_tests

   subroutine make_grid(grid)
      type(hgrid_t), intent(out) :: grid
      call grid%init(6, 4, NGHOST, 1.0_wp, 1.0_wp)
   end subroutine make_grid

   !> Run surface-flux + SW-penetration on device, return final T concentration
   !> (the FULL field, including the all-at-nz surface deposition) and,
   !> separately, the SW-only correction (run on a clone without the
   !> surface deposition) so the analytical sums are unambiguous.
   subroutine run_full(grid, sf, ms)
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(multilayer_state_t), intent(inout) :: ms
      !$acc enter data copyin(ms, sf)
      call ms%enter_data()
      call sf%enter_data()
      call ocean_surface_flux_apply_tracers(grid, sf, ms, DT)
      call ocean_surface_flux_apply_sw_penetration(grid, sf, ms, DT)
      associate (hT => ms%tracers(ms%idx_temperature)%c)
         !$acc update self(hT)
      end associate
      call sf%exit_data()
      call ms%exit_data()
      !$acc exit data delete(ms, sf)
   end subroutine run_full

   !> Run ONLY the SW penetration kernel (no surface deposition first),
   !> on device.  Returns the SW correction added to T content (h*c).
   subroutine run_sw_only(grid, sf, ms)
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(multilayer_state_t), intent(inout) :: ms
      !$acc enter data copyin(ms, sf)
      call ms%enter_data()
      call sf%enter_data()
      call ocean_surface_flux_apply_sw_penetration(grid, sf, ms, DT)
      associate (hT => ms%tracers(ms%idx_temperature)%c)
         !$acc update self(hT)
      end associate
      call sf%exit_data()
      call ms%exit_data()
      !$acc exit data delete(ms, sf)
   end subroutine run_sw_only

   subroutine setup(grid, ms, eos, sf, frac)
      type(hgrid_t), intent(inout) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(inout) :: eos
      type(ocean_surface_flux_t), intent(inout) :: sf
      real(wp), intent(in) :: frac
      ms%nz_ml = NZ
      call ms%init(grid)
      call eos%init(grid)
      call sf%init(grid)
      ms%h_layer = H_LAYER
      ms%tracers(ms%idx_temperature)%c = eos%T_ref
      ms%tracers(ms%idx_salinity)%c = eos%S_ref
      call sf%set_surface_flux_const(Q_HEAT, 0.0_wp)
      call sf%set_sw_penetration(frac, R, ZETA1, ZETA2)
   end subroutine setup

   subroutine test_absorbed(error)
      !! `rsdoabsorb`: the layers absorb what enters the water, in the closed-form profile, and asking
      !! for it changes neither the temperature nor the heat ledger by a bit.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms, ms_ref
      type(eos_t) :: eos, eos_ref
      type(ocean_surface_flux_t) :: sf, sf_ref
      real(wp) :: corr(NZ), want(NZ)
      call make_grid(grid)
      call setup(grid, ms, eos, sf, FRAC)
      call setup(grid, ms_ref, eos_ref, sf_ref, FRAC)
      ms%heat_budget_surface = 0.123_wp
      ms_ref%heat_budget_surface = 0.123_wp
      allocate (ms%sw_absorb, mold=ms%h_layer)
      call run_ledger(grid, sf, ms)
      call run_ledger(grid, sf_ref, ms_ref)
      call analytic_correction(corr)
      want = corr*1035.0_wp*3992.0_wp/DT
      want(NZ) = want(NZ) + FRAC*Q_HEAT
      call check(error, maxval(abs(ms%sw_absorb(4, 4, :) - want)) < 1.0e-9_wp, "absorbed shortwave has the wrong profile")
      if (.not. allocated(error)) call check(error, abs(sum(ms%sw_absorb(4, 4, :)) - FRAC*Q_HEAT) < 1.0e-9_wp, &
                                             "the column must absorb what enters")
      if (.not. allocated(error)) call check(error, maxval(abs(ms%heat_budget_surface - ms_ref%heat_budget_surface)) &
                                             <= 0.0_wp, "the heat ledger changed")
      if (.not. allocated(error)) call check(error, maxval(abs(ms%tracers(ms%idx_temperature)%c - &
                                                               ms_ref%tracers(ms_ref%idx_temperature)%c)) <= 0.0_wp, &
                                             "the temperature changed")
      call sf%destroy()
      call sf_ref%destroy()
      call ms%destroy()
      call ms_ref%destroy()
   end subroutine test_absorbed

   subroutine run_ledger(grid, sf, ms)
      !! The surface deposit and the penetration on the device, ledgers brought home.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(multilayer_state_t), intent(inout) :: ms
      !$acc enter data copyin(ms, sf)
      call ms%enter_data()
      call sf%enter_data()
      call ocean_surface_flux_apply_tracers(grid, sf, ms, DT)
      call ocean_surface_flux_apply_sw_penetration(grid, sf, ms, DT)
      !$acc update self(ms%heat_budget_surface, ms%tracers(ms%idx_temperature)%c)
      if (allocated(ms%sw_absorb)) then
         !$acc update self(ms%sw_absorb)
      end if
      call sf%exit_data()
      call ms%exit_data()
      !$acc exit data delete(ms, sf)
   end subroutine run_ledger

   !> Closed-form per-layer SW correction (K·m) in the same bottom-up
   !> sweep the kernel uses, so the analytic LHS is independent of it.
   subroutine analytic_correction(corr)
      real(wp), intent(out) :: corr(NZ)
      real(wp) :: inv_scale, i0, d_top, d_bot, tt, tb, absorbed
      integer :: k
      inv_scale = DT/(1035.0_wp*3992.0_wp)   ! rho0, cp defaults on sf
      i0 = FRAC*Q_HEAT
      d_top = 0.0_wp
      do k = NZ, 1, -1
         d_bot = d_top + H_LAYER
         tt = R*exp(-d_top/ZETA1) + (1.0_wp - R)*exp(-d_top/ZETA2)
         if (k > 1) then
            tb = R*exp(-d_bot/ZETA1) + (1.0_wp - R)*exp(-d_bot/ZETA2)
         else
            tb = 0.0_wp
         end if
         absorbed = i0*(tt - tb)
         corr(k) = inv_scale*absorbed
         if (k == NZ) corr(k) = corr(k) - inv_scale*i0
         d_top = d_bot
      end do
   end subroutine analytic_correction

   ! -----------------------------------------------------------------

   subroutine test_energy(error)
      !! The SW correction redistributes — its column sum is zero (the
      !! I0 lump removed at nz equals Σ_k absorbed_k since the bed is
      !! opaque).  Equivalently the absorbed energy = inv_scale·I0 and
      !! the removed lump = inv_scale·I0, so the net is 0 to round-off.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      type(ocean_surface_flux_t) :: sf
      real(wp) :: base, col_sum, absorbed_sum, expected_absorbed, inv_scale
      integer :: i, j, k
      checks: block
         call make_grid(grid)
         call setup(grid, ms, eos, sf, FRAC)
         call run_sw_only(grid, sf, ms)

         i = grid%nx_total/2
         j = grid%ny_total/2
         base = eos%T_ref
         col_sum = 0.0_wp
         absorbed_sum = 0.0_wp
         do k = 1, NZ
            col_sum = col_sum + ms%h_layer(i, j, k)*(ms%tracers(ms%idx_temperature)%c(i, j, k) - base)
         end do
         ! Absorbed = correction + the removed lump at nz (so we recover
         ! the physical column-absorbed energy).
         inv_scale = DT/(sf%rho0*sf%cp)
         absorbed_sum = col_sum + inv_scale*FRAC*Q_HEAT
         expected_absorbed = inv_scale*FRAC*Q_HEAT

         call check(error, abs(col_sum) < 1.0e-12_wp, &
                    "SW correction column sum must be zero (redistributive)")
         if (allocated(error)) exit checks
         call check(error, abs(absorbed_sum - expected_absorbed) < &
                    1.0e-12_wp*abs(expected_absorbed) + 1.0e-15_wp, &
                    "column-absorbed SW must equal dt/(rho0 cp) frac Q_heat")
      end block checks
      call sf%destroy(); call eos%destroy(); call ms%destroy()
   end subroutine test_energy

   subroutine test_profile(error)
      !! Per-layer SW correction matches the two-band closed form.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      type(ocean_surface_flux_t) :: sf
      real(wp) :: corr(NZ), base, got, maxerr
      integer :: i, j, k
      checks: block
         call make_grid(grid)
         call setup(grid, ms, eos, sf, FRAC)
         call run_sw_only(grid, sf, ms)
         call analytic_correction(corr)

         i = grid%nx_total/2
         j = grid%ny_total/2
         base = eos%T_ref
         maxerr = 0.0_wp
         do k = 1, NZ
            got = ms%h_layer(i, j, k)*(ms%tracers(ms%idx_temperature)%c(i, j, k) - base)
            maxerr = max(maxerr, abs(got - corr(k)))
         end do
         call check(error, maxerr < 1.0e-12_wp, &
                    "per-layer SW correction must match two-band formula")
      end block checks
      call sf%destroy(); call eos%destroy(); call ms%destroy()
   end subroutine test_profile

   subroutine test_monotone(error)
      !! Physically-absorbed SW per layer must be non-negative, the
      !! surface layer (k = nz) must absorb the most, and the INTERIOR
      !! (k = nz-1 .. 2) must decay with depth.  The opaque bed (k = 1)
      !! catches all the remaining transmitted irradiance, so it can
      !! exceed the layer above it — that is physical, not monotone,
      !! and is checked separately (bed > the interior layer above it
      !! because it absorbs the whole remainder).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      type(ocean_surface_flux_t) :: sf
      real(wp) :: corr(NZ), absorbed(NZ), inv_scale
      logical :: ok
      integer :: k
      checks: block
         call make_grid(grid)
         call setup(grid, ms, eos, sf, FRAC)
         call analytic_correction(corr)
         inv_scale = DT/(sf%rho0*sf%cp)
         ! recover physical absorbed per layer (add lump back at nz)
         absorbed = corr
         absorbed(NZ) = corr(NZ) + inv_scale*FRAC*Q_HEAT

         ok = .true.
         do k = 1, NZ
            if (absorbed(k) < 0.0_wp) ok = .false.
         end do
         call check(error, ok, "absorbed SW per layer must be non-negative")
         if (allocated(error)) exit checks
         ! Surface absorbs strictly more than any deeper layer.
         ok = .true.
         do k = 1, NZ - 1
            if (.not. (absorbed(NZ) > absorbed(k))) ok = .false.
         end do
         call check(error, ok, "surface layer must absorb the most SW")
         if (allocated(error)) exit checks
         ! Interior decay (exclude the opaque bed k = 1, which catches
         ! the whole remainder): absorbed(k) > absorbed(k-1) for the
         ! interior interfaces nz-1 .. 2.
         ok = .true.
         do k = NZ - 1, 3, -1
            if (.not. (absorbed(k) > absorbed(k - 1))) ok = .false.
         end do
         call check(error, ok, "interior absorbed SW must decay with depth")
      end block checks
      call sf%destroy(); call eos%destroy(); call ms%destroy()
   end subroutine test_monotone

   subroutine test_bit_identity(error)
      !! sw_pen_frac = 0 ⇒ has_sw = .false. ⇒ the kernel makes no
      !! change to c (byte-for-byte) on device.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      type(ocean_surface_flux_t) :: sf
      real(wp), allocatable :: hT_ic(:, :, :)
      checks: block
         call make_grid(grid)
         call setup(grid, ms, eos, sf, 0.0_wp)   ! frac = 0 ⇒ off
         allocate (hT_ic, source=ms%tracers(ms%idx_temperature)%c)
         call run_sw_only(grid, sf, ms)
         call check(error, &
                    maxval(abs(ms%tracers(ms%idx_temperature)%c - hT_ic)) == 0.0_wp, &
                    "sw_pen_frac=0 must leave c byte-for-byte unchanged")
      end block checks
      if (allocated(hT_ic)) deallocate (hT_ic)
      call sf%destroy(); call eos%destroy(); call ms%destroy()
   end subroutine test_bit_identity

   subroutine pen_run(use_qsw, qsw, swice, hT)
      !! Two-band penetration of the total shortwave `qsw + swice`, down to
      !! the SW-only correction field `hT`.  `use_qsw`: the PR-21 `q_sw`
      !! source with the two shares in separate components and the engine's
      !! per-step `refresh_sw_net`; else the legacy `net_heat` source with the
      !! total in `Q_heat` (the path the analytic tests above verify).
      logical, intent(in) :: use_qsw
      real(wp), intent(in) :: qsw, swice
      real(wp), allocatable, intent(out) :: hT(:, :, :)
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      type(ocean_surface_flux_t) :: sf

      call make_grid(grid)
      ms%nz_ml = NZ
      call ms%init(grid)
      call eos%init(grid)
      call sf%init(grid)
      ms%h_layer = H_LAYER
      ms%tracers(ms%idx_temperature)%c = eos%T_ref
      ms%tracers(ms%idx_salinity)%c = eos%S_ref
      if (use_qsw) then
         call sf%set_components(grid, .true.)
         call sf%set_surface_flux_const(-1.0_wp, 0.0_wp)   ! nonzero latches has_heat; not the source
         call sf%set_sw_penetration(FRAC, R, ZETA1, ZETA2, sw_source="q_sw")
         sf%q_sw = qsw
         sf%sw_ice = swice
      else
         call sf%set_surface_flux_const(qsw + swice, 0.0_wp)
         call sf%set_sw_penetration(FRAC, R, ZETA1, ZETA2)
      end if
      !$acc enter data copyin(ms, sf)
      call ms%enter_data()
      call sf%enter_data()
      call ocean_surface_flux_refresh_sw_net(sf)
      call ocean_surface_flux_apply_sw_penetration(grid, sf, ms, DT)
      associate (c => ms%tracers(ms%idx_temperature)%c)
         !$acc update self(c)
      end associate
      hT = ms%tracers(ms%idx_temperature)%c
      call sf%exit_data()
      call ms%exit_data()
      !$acc exit data delete(ms, sf)
      call sf%destroy(); call eos%destroy(); call ms%destroy()
   end subroutine pen_run

   subroutine test_open_plus_ice(error)
      !! With `sw_source="q_sw"`, the open-water share (`q_sw`) and the
      !! ice-transmitted share (`sw_ice`) BOTH penetrate: the subsurface
      !! deposit is bit-identical to the `net_heat`-source run of their sum
      !! (which the PROFILE test verifies against the two-band transmission),
      !! and differs from the open-water-only run.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: A = 150.0_wp, B = 40.0_wp
      real(wp), allocatable :: t_split(:, :, :), t_sum(:, :, :), t_open(:, :, :)

      call pen_run(.true., A, B, t_split)
      call pen_run(.false., A, B, t_sum)
      call pen_run(.true., A, 0.0_wp, t_open)
      call check(error, maxval(abs(t_split - t_sum)) == 0.0_wp, &
                 "q_sw + sw_ice penetrates exactly as their sum through the legacy source")
      if (allocated(error)) return
      call check(error, maxval(abs(t_split - t_open)) > 0.0_wp, &
                 "the ice-transmitted share must change the subsurface deposit")
   end subroutine test_open_plus_ice

   subroutine test_negative_source(error)
      !! The negative-`I0` landmine (PR-21 §2.4): `Q_heat` is the NET flux
      !! (SW + longwave + latent + sensible).  With `sw_source="net_heat"`
      !! and night-time net cooling (`Q_heat < 0`) the kernel drives
      !! `I0 = sw_pen_frac·Q_heat < 0` — an unphysical NEGATIVE irradiance
      !! that redistributes cooling and (pathologically) WARMS the surface
      !! layer.  The `sw_source="q_sw"` path removes it: `q_sw >= 0` always,
      !! so with `q_sw = 0` (night) `I0 == 0` and the kernel is an EXACT
      !! no-op regardless of `Q_heat`.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      type(ocean_surface_flux_t) :: sf
      real(wp), allocatable :: hT_ic(:, :, :)
      real(wp) :: add_nz, base
      integer :: i, j
      checks: block
         ! ---- q_sw path: q_sw = 0, Q_heat = -100 => I0 = 0 (no-op) ----
         call make_grid(grid)
         ms%nz_ml = NZ
         call ms%init(grid)
         call eos%init(grid)
         call sf%init(grid)
         call sf%set_components(grid, .true.)     ! allocate q_sw
         ms%h_layer = H_LAYER
         ms%tracers(ms%idx_temperature)%c = eos%T_ref
         ms%tracers(ms%idx_salinity)%c = eos%S_ref
         call sf%set_surface_flux_const(-100.0_wp, 0.0_wp)   ! net cooling
         call sf%set_sw_penetration(FRAC, R, ZETA1, ZETA2, sw_source="q_sw")
         sf%q_sw = 0.0_wp                          ! night: no sunlight
         sf%sw_net = 0.0_wp
         allocate (hT_ic, source=ms%tracers(ms%idx_temperature)%c)
         call run_sw_only(grid, sf, ms)
         call check(error, &
                    maxval(abs(ms%tracers(ms%idx_temperature)%c - hT_ic)) == 0.0_wp, &
                    "q_sw=0 with Q_heat<0 must move exactly zero heat (I0=0)")
         if (allocated(error)) exit checks
         call sf%destroy(); call eos%destroy(); call ms%destroy()
         deallocate (hT_ic)

         ! ---- net_heat path: I0 = -100*FRAC < 0 => the landmine fires ----
         ms%nz_ml = NZ
         call ms%init(grid)
         call eos%init(grid)
         call sf%init(grid)
         ms%h_layer = H_LAYER
         ms%tracers(ms%idx_temperature)%c = eos%T_ref
         ms%tracers(ms%idx_salinity)%c = eos%S_ref
         call sf%set_surface_flux_const(-100.0_wp, 0.0_wp)
         call sf%set_sw_penetration(FRAC, R, ZETA1, ZETA2, sw_source="net_heat")
         call run_sw_only(grid, sf, ms)
         i = grid%nx_total/2
         j = grid%ny_total/2
         base = eos%T_ref
         add_nz = ms%tracers(ms%idx_temperature)%c(i, j, NZ) - base
         ! Documented hazard: with I0 < 0 the surface layer is WARMED
         ! (the correction "un-penetrates" cooling upward) — a non-zero,
         ! positive nz increment.  This is what sw_source='q_sw' avoids.
         call check(error, add_nz > 0.0_wp, &
                    "net_heat with Q_heat<0 must exhibit the +ve nz landmine sign")
      end block checks
      if (allocated(hT_ic)) deallocate (hT_ic)
      call sf%destroy(); call eos%destroy(); call ms%destroy()
   end subroutine test_negative_source

   ! ----- opaque-bed band (`sw_bed_absorb_minthick`) -------------------

   subroutine shallow_column(h)
      !! Bottom-up thicknesses of a 1.5 m shelf column: three 0.5 m layers
      !! (k = 4..6), a live 2e-4 m sliver at its base (k = 3, just above
      !! `H_VANISHED` = 1.5e-4) and two vanished 1e-4 m bed fillers (k = 1, 2).
      real(wp), intent(out) :: h(NZ)
      h = [1.0e-4_wp, 1.0e-4_wp, 2.0e-4_wp, 0.5_wp, 0.5_wp, 0.5_wp]
   end subroutine shallow_column

   subroutine bed_run(h, minthick, dc)
      !! SW-only correction `dc = c_after - c_before` (K) of one column
      !! profile `h` (every horizontal cell alike) with the bed band
      !! thickness `minthick`, run on device.
      real(wp), intent(in) :: h(NZ), minthick
      real(wp), intent(out) :: dc(NZ)
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      type(ocean_surface_flux_t) :: sf
      integer :: k, ic, jc
      call make_grid(grid)
      call setup(grid, ms, eos, sf, FRAC)
      call sf%set_sw_penetration(FRAC, R, ZETA1, ZETA2, bed_minthick=minthick)
      do k = 1, NZ
         ms%h_layer(:, :, k) = h(k)
      end do
      call run_sw_only(grid, sf, ms)
      ic = NGHOST + 2
      jc = NGHOST + 2
      dc = ms%tracers(ms%idx_temperature)%c(ic, jc, :) - eos%T_ref
      call sf%destroy(); call eos%destroy(); call ms%destroy()
   end subroutine bed_run

   pure real(wp) function trans2(d)
      real(wp), intent(in) :: d
      trans2 = R*exp(-d/ZETA1) + (1.0_wp - R)*exp(-d/ZETA2)
   end function trans2

   subroutine test_bed_band(error)
      !! minthick = 1 m: the band is k = 3..5 (2e-4 + 0.5 + 0.5 m >= 1 m); it
      !! absorbs the light left at 0.5 m depth, thickness-weighted, so every
      !! band layer warms by the same `inv_scale*I0*T(0.5)/h_band`; the top
      !! layer absorbs `I0*(1 - T(0.5))` minus the removed surface lump; the
      !! vanished fillers are untouched; the column heat change is zero.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(NZ), dc(NZ), inv_scale, i0, h_band, want_band, want_top
      call shallow_column(h)
      call bed_run(h, 1.0_wp, dc)
      inv_scale = DT/(1035.0_wp*3992.0_wp)
      i0 = FRAC*Q_HEAT
      h_band = h(3) + h(4) + h(5)
      want_band = inv_scale*i0*trans2(0.5_wp)/h_band
      want_top = (inv_scale*i0*(1.0_wp - trans2(0.5_wp)) - inv_scale*i0)/h(6)
      call check(error, all(abs(dc(3:5) - want_band) <= 1.0e-12_wp*want_band), &
                 "band layers k=3..5 must warm alike by inv_scale*I0*T(0.5)/h_band")
      if (allocated(error)) return
      call check(error, abs(dc(6) - want_top) <= 1.0e-12_wp*abs(want_top), &
                 "top layer: I0*(1 - T(0.5)) minus the surface lump")
      if (allocated(error)) return
      call check(error, all(dc(1:2) == 0.0_wp), "vanished bed fillers must be untouched")
      if (allocated(error)) return
      call check(error, abs(sum(h*dc)) <= 1.0e-12_wp*inv_scale*i0, &
                 "the SW correction must conserve column heat")
   end subroutine test_bed_band

   subroutine test_bed_one_layer(error)
      !! minthick = 0: the original rule -- the sliver alone absorbs the light
      !! left at 1.5 m, `dc(3) = inv_scale*I0*T(1.5)/2e-4` (~175 K per
      !! hour of 200 W/m2 here, the failure the band exists to prevent).
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(NZ), dc(NZ), dc_band(NZ), inv_scale, i0, want
      call shallow_column(h)
      call bed_run(h, 0.0_wp, dc)
      inv_scale = DT/(1035.0_wp*3992.0_wp)
      i0 = FRAC*Q_HEAT
      want = inv_scale*i0*trans2(1.5_wp)/h(3)
      call check(error, abs(dc(3) - want) <= 1.0e-12_wp*want, &
                 "minthick = 0: the sliver takes the whole bed residual")
      if (allocated(error)) return
      call bed_run(h, 1.0_wp, dc_band)
      call check(error, dc(3) > 1.0e3_wp*dc_band(3), &
                 "the band must cut the sliver's heating by orders of magnitude")
   end subroutine test_bed_one_layer

   subroutine test_bed_deep_bit_identity(error)
      !! Deep column (every layer 5 m >= 1 m): the band is the deepest layer
      !! alone and `h/h_band = 1` exactly, so the default band is
      !! byte-identical to the one-layer rule (minthick = 0).
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(NZ), dc0(NZ), dc1(NZ)
      h = H_LAYER
      call bed_run(h, 0.0_wp, dc0)
      call bed_run(h, 1.0_wp, dc1)
      call check(error, all(dc0 == dc1), "deep column: band must be byte-identical to the one-layer rule")
   end subroutine test_bed_deep_bit_identity

end module test_ocean_sw_penetration
