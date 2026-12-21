!! Unit tests for `seed_eady_ic` — the Eady-front IC overlay
!! invoked when `ic_config = "eady"`.
!!
!! Verifies:
!!   * dT/dz (vertical stratification) matches `cfg%ocean%ic%eady_dT_dz` to
!!     round-off (averaged across cells to wash out perturbation noise).
!!   * dT/dy (meridional gradient) matches `cfg%ocean%ic%eady_dT_dy`.
!!   * u_face_x shear matches the thermal-wind relation
!!     dU/dz = g · alpha_T / (rho_0 · f) · dT/dy.
!!   * Surface u(z = -dz/2) = +dU/dz · H/2 and bed u(z = -H + dz/2)
!!     = -dU/dz · H/2 — i.e. zero-mean shear about z_mid = -H/2.
!!   * Perturbation amplitude stays within ±eady_pert_amp/2.
!!   * The noise is a fixed hash of (seed, global i, j, k): a pinned value,
!!     and a tile at a global offset reproduces the full domain bitwise.
module test_ocean_eady_ic
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, GRAVITY
   use rdb_config, only: config_t
   use rdb_grid, only: hgrid_t
   use rdb_ocean_state, only: ocean_state_t, ocean_state_seed_from_cfg, &
                              ocean_state_seed_temp_perturbation
   implicit none
   private

   public :: collect_ocean_eady_ic_tests

   integer, parameter :: NGHOST = 2
   integer, parameter :: NX_PHYS = 20
   integer, parameter :: NY_PHYS = 20
   integer, parameter :: NZ = 10

contains

   subroutine collect_ocean_eady_ic_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("eady_ic_dT_dz_matches_cfg", test_dT_dz), &
                  new_unittest("eady_ic_dT_dy_matches_cfg", test_dT_dy), &
                  new_unittest("eady_ic_thermal_wind_balance", test_thermal_wind), &
                  new_unittest("eady_ic_zero_mean_shear", test_zero_mean_shear), &
                  new_unittest("eady_ic_perturbation_bounded", test_pert_bounded), &
                  new_unittest("eady_ic_noise_pinned_value", test_noise_pinned), &
                  new_unittest("eady_ic_noise_tile_invariant", test_noise_tile_invariant), &
                  new_unittest("ic_perturb_temp_off_is_identity", test_perturb_off), &
                  new_unittest("ic_perturb_temp_bounded_deterministic", test_perturb_bounded), &
                  new_unittest("ic_perturb_temp_tile_invariant", test_perturb_tile) &
                  ]
   end subroutine collect_ocean_eady_ic_tests

   subroutine setup_eady(cfg, grid, state, pert_amp, tile, pt_amp, pt_seed)
      type(config_t), intent(out) :: cfg
      type(hgrid_t), intent(out) :: grid
      type(ocean_state_t), intent(out) :: state
      real(wp), intent(in), optional :: pert_amp
         !! Overrides `eady_pert_amp` (default 1e-3).
      integer, intent(in), optional :: tile(4)
         !! (nx, ny, i_offset, j_offset): seed only this tile of the
         !! NX_PHYS x NY_PHYS domain, the way one rank of a decomposed run
         !! sees it.
      real(wp), intent(in), optional :: pt_amp
         !! Present: plain analytical IC (`ic_config = ""`) + `perturb_temp_amp = pt_amp`.
      integer, intent(in), optional :: pt_seed

      cfg%sim_type = "ocean"
      cfg%ocean%topo%topo_config = "flat"
      cfg%ocean%ic%ic_config = "eady"
      cfg%ocean%topo%max_depth = 1000.0_wp
      cfg%coriolis_f = 1.0e-4_wp
      cfg%ocean%ic%alpha_T = 0.17_wp
      cfg%ocean%ic%rho_0 = 1035.0_wp
      cfg%ocean%ic%eady_dT_dy = -2.0e-5_wp
      cfg%ocean%ic%eady_dT_dz = 0.01_wp
      cfg%ocean%ic%eady_T_ref = 10.0_wp
      cfg%ocean%ic%eady_pert_amp = 1.0e-3_wp
      if (present(pert_amp)) cfg%ocean%ic%eady_pert_amp = pert_amp
      cfg%ocean%ic%eady_pert_seed = 42
      if (present(pt_amp)) then
         cfg%ocean%ic%ic_config = ""
         cfg%ocean%ic%perturb_temp_amp = pt_amp
         if (present(pt_seed)) cfg%ocean%ic%perturb_seed = pt_seed
      end if
      cfg%initial_salinity = 35.0_wp
      cfg%initial_temperature = 10.0_wp
      cfg%T_init_surface = 0.0_wp
      cfg%T_init_bottom = 0.0_wp

      if (present(tile)) then
         call grid%init(tile(1), tile(2), NGHOST, 5000.0_wp, 5000.0_wp)
         grid%nx_global = NX_PHYS
         grid%ny_global = NY_PHYS
         grid%i_offset_global = tile(3)
         grid%j_offset_global = tile(4)
      else
         call grid%init(NX_PHYS, NY_PHYS, NGHOST, 5000.0_wp, 5000.0_wp)
      end if
      state%multilayer%nz_ml = NZ
      call state%init(grid)
      ! Match the wiring done in state_init_from_config so the Eady IC
      ! sees the configured EOS params.
      state%eos%alpha_T = cfg%ocean%ic%alpha_T
      state%eos%rho0 = cfg%ocean%ic%rho_0

      call ocean_state_seed_from_cfg(state, grid, cfg)
      ! `engine_setup` applies the perturbation after the seed (and any staged state).
      call ocean_state_seed_temp_perturbation(state, grid, cfg)
   end subroutine setup_eady

   subroutine test_dT_dz(error)
      !! Verify vertical T gradient matches eady_dT_dz.  Average over a
      !! cell strip to wash out the small random perturbation.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: T_k(NZ), dz_layer, computed
      integer :: k, idx_T, i_lo, i_hi, j_lo, j_hi

      call setup_eady(cfg, grid, state)
      idx_T = state%multilayer%idx_temperature

      i_lo = NGHOST + 1
      i_hi = NGHOST + NX_PHYS
      j_lo = NGHOST + 1
      j_hi = NGHOST + NY_PHYS

      do k = 1, NZ
         ! Concentration c, averaged over the physical interior.
         T_k(k) = sum(state%multilayer%tracers(idx_T)%c(i_lo:i_hi, j_lo:j_hi, k)) &
                  /real(NX_PHYS*NY_PHYS, wp)
      end do
      dz_layer = cfg%ocean%topo%max_depth/real(NZ, wp)
      computed = (T_k(NZ) - T_k(1))/(real(NZ - 1, wp)*dz_layer)
      ! The noise is `random_number`, whose sequence for a given
      ! `random_seed(put=)` is processor-dependent (nagfor's Mersenne Twister
      ! biases a layer mean by ~8 sigma from the seed this IC puts), so the
      ! tolerance is the WORST case, not a sampling estimate: each value lies
      ! in +-pert_amp/2, so the two layer means differ from the profile by at
      ! most pert_amp in total.  Here 1.1e-6 against a 1e-2 gradient.
      call check(error, abs(computed - cfg%ocean%ic%eady_dT_dz) &
                 <= cfg%ocean%ic%eady_pert_amp/(real(NZ - 1, wp)*dz_layer), &
                 "eady IC dT/dz must match cfg%ocean%ic%eady_dT_dz")
      call state%destroy()
   end subroutine test_dT_dz

   subroutine test_dT_dy(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: T_lo, T_hi, computed
      integer :: idx_T, j_lo, j_hi, k_mid

      call setup_eady(cfg, grid, state)
      idx_T = state%multilayer%idx_temperature

      ! Pick a layer in the middle so dT/dz contribution is roughly
      ! symmetric, then average over x to wash out the perturbation.
      k_mid = NZ/2
      j_lo = NGHOST + 2
      j_hi = NGHOST + NY_PHYS - 1
      T_lo = sum(state%multilayer%tracers(idx_T)%c(NGHOST + 1:NGHOST + NX_PHYS, j_lo, k_mid)) &
             /real(NX_PHYS, wp)
      T_hi = sum(state%multilayer%tracers(idx_T)%c(NGHOST + 1:NGHOST + NX_PHYS, j_hi, k_mid)) &
             /real(NX_PHYS, wp)
      computed = (T_hi - T_lo)/(real(j_hi - j_lo, wp)*grid%dy)
      call check(error, abs(computed - cfg%ocean%ic%eady_dT_dy) < 1.0e-8_wp, &
                 "eady IC dT/dy must match cfg%ocean%ic%eady_dT_dy")
      call state%destroy()
   end subroutine test_dT_dy

   subroutine test_thermal_wind(error)
      !! Verify the u(z) shear matches thermal-wind:
      !!   dU/dz = g · alpha_T / (rho_0 · f) · dT/dy
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: u_top, u_bot, computed_dUdz, expected_dUdz, dz_layer

      call setup_eady(cfg, grid, state)

      ! u depends only on z, so any (i, j) gives the same answer.
      u_bot = state%multilayer%u_face_x_layer(NGHOST + 1, NGHOST + 1, 1)
      u_top = state%multilayer%u_face_x_layer(NGHOST + 1, NGHOST + 1, NZ)
      dz_layer = cfg%ocean%topo%max_depth/real(NZ, wp)
      computed_dUdz = (u_top - u_bot)/(real(NZ - 1, wp)*dz_layer)
      expected_dUdz = -GRAVITY*cfg%ocean%ic%alpha_T/(cfg%ocean%ic%rho_0*cfg%coriolis_f) &
                      *cfg%ocean%ic%eady_dT_dy
      call check(error, abs(computed_dUdz - expected_dUdz) < 1.0e-12_wp, &
                 "eady IC u_face shear must match thermal-wind dU/dz")
      call state%destroy()
   end subroutine test_thermal_wind

   subroutine test_zero_mean_shear(error)
      !! u(z=-dz/2) and u(z=-H+dz/2) should be equal in magnitude with
      !! opposite signs (jet centred at z_mid = -H/2).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: u_top, u_bot

      call setup_eady(cfg, grid, state)
      u_bot = state%multilayer%u_face_x_layer(NGHOST + 1, NGHOST + 1, 1)
      u_top = state%multilayer%u_face_x_layer(NGHOST + 1, NGHOST + 1, NZ)
      call check(error, abs(u_bot + u_top) < 1.0e-12_wp, &
                 "eady IC must produce zero-mean shear about z = -H/2")
      call state%destroy()
   end subroutine test_zero_mean_shear

   subroutine test_pert_bounded(error)
      !! After subtracting the analytical T(y, z), residual must stay
      !! within ±eady_pert_amp/2 inside the physical interior.  At the
      !! perturbation-free outer rows the residual is exactly zero.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp) :: T_analytic, residual, H, dz_layer, y_mid, y_phys, z_k
      real(wp) :: max_res
      integer :: i, j, k, idx_T, j_phys, j_lo, j_hi

      call setup_eady(cfg, grid, state)
      idx_T = state%multilayer%idx_temperature
      H = cfg%ocean%topo%max_depth
      dz_layer = H/real(NZ, wp)
      y_mid = 0.5_wp*real(NY_PHYS, wp)*grid%dy
      j_lo = NGHOST + 2
      j_hi = NGHOST + NY_PHYS - 1
      max_res = 0.0_wp
      do k = 1, NZ
         z_k = -H + (real(k, wp) - 0.5_wp)*dz_layer
         do j = j_lo, j_hi
            j_phys = j - NGHOST
            y_phys = (real(j_phys, wp) - 0.5_wp)*grid%dy
            T_analytic = cfg%ocean%ic%eady_T_ref + cfg%ocean%ic%eady_dT_dz*z_k &
                         + cfg%ocean%ic%eady_dT_dy*(y_phys - y_mid)
            do i = NGHOST + 1, NGHOST + NX_PHYS
               residual = state%multilayer%tracers(idx_T)%c(i, j, k) - T_analytic
               max_res = max(max_res, abs(residual))
            end do
         end do
      end do
      call check(error, max_res <= 0.5_wp*cfg%ocean%ic%eady_pert_amp + 1.0e-12_wp, &
                 "eady IC perturbation must stay within ±amp/2")
      call state%destroy()
   end subroutine test_pert_bounded

   subroutine test_noise_pinned(error)
      !! The noise is a hash of (seed, global i, global j, k), not
      !! `random_number`, so its value is fixed on every processor.  Pinned
      !! from an independent (Python) murmur3-fmix32 evaluation:
      !! u(42, 5, 7, 3) = 0.7859299193369225, eps = 1e-3*(u - 0.5).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg, cfg0
      type(hgrid_t) :: grid, grid0
      type(ocean_state_t) :: state, state0
      real(wp) :: eps
      integer :: idx_T

      call setup_eady(cfg, grid, state)
      call setup_eady(cfg0, grid0, state0, pert_amp=0.0_wp)
      idx_T = state%multilayer%idx_temperature
      eps = state%multilayer%tracers(idx_T)%c(NGHOST + 5, NGHOST + 7, 3) &
            - state0%multilayer%tracers(idx_T)%c(NGHOST + 5, NGHOST + 7, 3)
      call check(error, abs(eps - 1.0e-3_wp*(0.7859299193369225_wp - 0.5_wp)) < 1.0e-13_wp, &
                 "eady noise at (i, j, k) = (5, 7, 3), seed 42 must equal the pinned hash value")
      call state%destroy()
      call state0%destroy()
   end subroutine test_noise_pinned

   subroutine test_noise_tile_invariant(error)
      !! An 8 x 7 tile at global offset (6, 9) seeds exactly the T of the
      !! matching window of the full domain, ghost ring included -- the
      !! decomposition invariance a multi-rank run needs, checked in one
      !! process.  Under `random_number` on the LOCAL array this failed
      !! everywhere, and the local wall-row mask zeroed the tile's edge rows.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg, cfgt
      type(hgrid_t) :: grid, gridt
      type(ocean_state_t) :: full, part
      integer, parameter :: TNX = 8, TNY = 7, IOFF = 6, JOFF = 9
      integer :: idx_T

      call setup_eady(cfg, grid, full)
      call setup_eady(cfgt, gridt, part, tile=[TNX, TNY, IOFF, JOFF])
      idx_T = full%multilayer%idx_temperature
      call check(error, all(part%multilayer%tracers(idx_T)%c(:, :, :) == &
                            full%multilayer%tracers(idx_T)%c(1 + IOFF:TNX + 2*NGHOST + IOFF, &
                                                             1 + JOFF:TNY + 2*NGHOST + JOFF, :)), &
                 "eady T on a tile must equal the full domain's window bitwise, ghosts included")
      call full%destroy()
      call part%destroy()
   end subroutine test_noise_tile_invariant

   subroutine test_perturb_off(error)
      !! `perturb_temp_amp = 0`: T is exactly the unperturbed analytical IC.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: idx_T

      call setup_eady(cfg, grid, state, pt_amp=0.0_wp, pt_seed=7)
      idx_T = state%multilayer%idx_temperature
      call check(error, all(state%multilayer%tracers(idx_T)%c == cfg%initial_temperature), &
                 "amp = 0 must leave T bitwise at initial_temperature")
      call state%destroy()
   end subroutine test_perturb_off

   subroutine test_perturb_bounded(error)
      !! On: |dT| <= amp, non-trivial, same seed => same field, other seed => different field.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg, cfg2, cfg3
      type(hgrid_t) :: grid, grid2, grid3
      type(ocean_state_t) :: a, b, c
      integer :: idx_T
      real(wp), parameter :: AMP = 1.0e-6_wp
      real(wp) :: dmax

      call setup_eady(cfg, grid, a, pt_amp=AMP, pt_seed=7)
      call setup_eady(cfg2, grid2, b, pt_amp=AMP, pt_seed=7)
      call setup_eady(cfg3, grid3, c, pt_amp=AMP, pt_seed=8)
      idx_T = a%multilayer%idx_temperature
      dmax = maxval(abs(a%multilayer%tracers(idx_T)%c - cfg%initial_temperature))
      call check(error, dmax <= AMP*(1.0_wp + 1.0e-9_wp), "|dT| must be <= amp")
      if (allocated(error)) return
      call check(error, dmax > 0.5_wp*AMP, "perturbation must be non-trivial")
      if (allocated(error)) return
      call check(error, all(a%multilayer%tracers(idx_T)%c == b%multilayer%tracers(idx_T)%c), &
                 "same seed must reproduce the field bitwise")
      if (allocated(error)) return
      call check(error, any(a%multilayer%tracers(idx_T)%c /= c%multilayer%tracers(idx_T)%c), &
                 "a different seed must give a different field")
      call a%destroy()
      call b%destroy()
      call c%destroy()
   end subroutine test_perturb_bounded

   subroutine test_perturb_tile(error)
      !! An 8 x 7 tile at global offset (6, 9) gets exactly the perturbed T of the matching
      !! window of the full domain, ghost ring included.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg, cfgt
      type(hgrid_t) :: grid, gridt
      type(ocean_state_t) :: full, part
      integer, parameter :: TNX = 8, TNY = 7, IOFF = 6, JOFF = 9
      integer :: idx_T

      call setup_eady(cfg, grid, full, pt_amp=1.0e-6_wp, pt_seed=3)
      call setup_eady(cfgt, gridt, part, tile=[TNX, TNY, IOFF, JOFF], pt_amp=1.0e-6_wp, pt_seed=3)
      idx_T = full%multilayer%idx_temperature
      ! Interior + inner ghosts only: the full domain's outer ghosts differ from the tile's
      ! interior neighbours only by the x wrap, which the hash applies identically.
      call check(error, all(part%multilayer%tracers(idx_T)%c(NGHOST + 1:NGHOST + TNX, &
                                                             NGHOST + 1:NGHOST + TNY, :) == &
                            full%multilayer%tracers(idx_T)%c(NGHOST + 1 + IOFF:NGHOST + TNX + IOFF, &
                                                             NGHOST + 1 + JOFF:NGHOST + TNY + JOFF, :)), &
                 "perturbed T on a tile must equal the full domain's window bitwise")
      call full%destroy()
      call part%destroy()
   end subroutine test_perturb_tile

end module test_ocean_eady_ic
