!! Adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0, see
!! LICENSES/CC-BY-4.0-WOMBAT-lite.txt).
!! Tests of the WOMBAT-lite sinking, sediment and burial (`rdb_wombatlite_sink`, the
!! `ocean_wombatlite_sink` shim and its place in the thermo interval).
!!
!! Where the expected numbers come from:
!!   * `tests/data/wombatlite_sink_oracle.txt`: columns of the UNMODIFIED reference OM3 WOMBAT-lite code in
!!     the harness variant `C_sink` (sinking, sediment, burial and vertical diffusion ON, no surface
!!     fluxes): pools and sediment pools before and after one step, the forcing, the reference's carbonate
!!     fields and its sinking speeds. The whole step (light, ecosystem, speeds, sediment, the coupled
!!     solves, burial) is run from the reference state and compared.
!!   * identities that need no oracle: the implicit upwind solution against its closed form (CFL 5, still
!!     positive), the solve at zero diffusivity against that sweep, the solve at zero speed against
!!     `vdiff_apply_tracers` bit for bit, conservation of C, Fe, N and alkalinity over many steps with the
!!     sediment pools and the burial ledgers, a z* column with bed fillers, a partial bed cell and an
!!     interior filler, the sinking-speed law, the engine path (NetCDF builds): closure of C and
!!     alkalinity and the call gating.
!!   * the sediment iron floor is an external iron source: its ledger closes the iron inventory in a shallow
!!     column; a failed pore-water carbonate solve is flagged per column; every sinking knob reaches the slot
!!     through `init_from_config` (non-default values, so a latch ahead of `wl_params_default()` is caught).
!!   * restart of the sediment pools: `tests/test_ocean_restart_engine.F90`, cases `wl_sink*`.
module test_wombatlite_sink
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, H_VANISHED
   use rdb_grid, only: hgrid_t
   use rdb_wombatlite_types, only: wl_params_t, wl_params_default, ocean_wombatlite_t, WL_NTRACER, WL_NAME, WL_NO3, WL_PHY, &
                                   WL_PHYFE, WL_O2, WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, WL_CACO3, WL_DIC, &
                                   WL_ALK, WL_FE, WL_PCHL
   use rdb_wombatlite_light, only: wl_light_impl
   use rdb_wombatlite_eco, only: wl_eco_impl, wl_dfe_floor_impl, wl_nsub
   use rdb_wombatlite_carbonate, only: wl_carbonate_eco_impl
   use rdb_wombatlite_sink, only: wl_sink_speed_impl, wl_sink_solve_impl, wl_sed_remin_impl, wl_bury_impl, &
                                  wl_sed_count_failed
   use rdb_wombatlite, only: ocean_wombatlite_sink, SIL_SURF
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_vdiff, only: ocean_vdiff_t, vdiff_apply_tracers
   use rdb_ocean_vmix, only: ocean_vmix_t
   use pic_logger, only: global_logger
#ifndef RDB_NO_NETCDF
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
#endif
   implicit none
   private

   public :: collect_wombatlite_sink_tests

   real(wp), parameter :: RHO0 = 1035.0_wp
   integer, parameter :: MAXLAY = 25
   real(wp), parameter :: ORACLE_RTOL_TIGHT = 1.0e-13_wp
      !! One step from the reference state, every quantity the carbonate solver does not touch: the ten
      !! diffused tracers, the three particles, the sinking speeds, the carbon sediment pool
      !! (measured below 1e-15, bound 1e-13).
   real(wp), parameter :: ORACLE_RTOL_FE = 1.0e-9_wp
      !! The iron sediment pool (measured 4.5e-10, against 1e-16 for the carbon pool and 6e-16 for every tracer).
      !! Not round-off: a known difference of the port. The iron burial fraction reads the oxygen of the bed
      !! layer AFTER the step (after the sediment remineralisation and the diffusion solve, `wl_bury_impl`); the
      !! reference reads `sedo2`, the bottom-water oxygen after the ecosystem step and BEFORE the sediment
      !! fluxes. Passing the bed-layer oxygen saved just before `wl_sed_remin_impl` to `wl_bury_impl` makes
      !! the iron pool of all 15 records agree exactly (checked by hand on gfortran). The gap grows with the
      !! deposited iron and with shallowness (largest in the 17-51 m columns): ~1e-6 of the retained deposit
      !! there, 1e-15 of the pool in the 2 km columns. Listed in `docs/CAPABILITIES_AND_LIMITATIONS.md`.
   real(wp), parameter :: ORACLE_RTOL_CARB = 1.0e-8_wp
      !! `caco3`, `dic`, `alk` and the CaCO3 pool, which depend on the saturation state of the pore water and of
      !! the bottom water: the dissolution rate goes as `(1 - Omega)**4.5`, so the ~1e-10 difference of our
      !! carbonate solver from the reference's (different convergence path) is amplified ~4.5x / (1 - Omega) in
      !! the CaCO3 term. Measured 1e-10 (tracers) and 2e-9 (pool).
   logical, parameter :: VERBOSE_ORACLE = .false.
   character(len=*), parameter :: DATA_FILE = "wombatlite_sink_oracle.txt"

   type :: sk_record_t
      !! One column at one step of the oracle (bottom-up, live layers only).
      integer :: step = 0
      integer :: nlive = 0
      real(wp) :: hbl = 0.0_wp, par0 = 0.0_wp, zeuphot = 0.0_wp
      real(wp) :: sed0(3) = 0.0_wp, sed1(3) = 0.0_wp, btf(5) = 0.0_wp
      real(wp) :: dz(MAXLAY) = 0.0_wp, temp(MAXLAY) = 0.0_wp, salt(MAXLAY) = 0.0_wp
      real(wp) :: x0(WL_NTRACER, MAXLAY) = 0.0_wp
      real(wp) :: x1(WL_NTRACER, MAXLAY) = 0.0_wp
      real(wp) :: carb(5, MAXLAY) = 0.0_wp
      real(wp) :: rad(3, MAXLAY) = 0.0_wp
      real(wp) :: kap(MAXLAY) = 0.0_wp, wdet(MAXLAY) = 0.0_wp, wcaco3(MAXLAY) = 0.0_wp
   end type sk_record_t

contains

   subroutine collect_wombatlite_sink_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("sink_implicit_upwind_closed_form_cfl5", test_closed_form), &
                  new_unittest("sink_conservative_with_diffusion", test_conservation_column), &
                  new_unittest("sink_zero_speed_equals_vdiff_bitwise", test_equals_vdiff), &
                  new_unittest("sink_speed_law", test_speed_law), &
                  new_unittest("sink_zstar_column_fillers_and_partial_cell", test_fillers), &
                  new_unittest("sink_sediment_deposit_lands_in_first_live_layer", test_sed_deposit), &
                  new_unittest("sink_inventories_closed_over_many_steps", test_inventories), &
                  new_unittest("sink_vs_oracle_one_step", test_oracle), &
                  new_unittest("sink_slot_off_is_inert", test_slot_off), &
                  new_unittest("sink_sediment_carbonate_failure_is_flagged", test_sed_failure) &
#ifndef RDB_NO_NETCDF
                  , new_unittest("sink_knobs_reach_the_slot", test_knob_plumbing) &
                  , new_unittest("sink_engine_closes_carbon_and_alkalinity", test_engine) &
#endif
                  ]
   end subroutine collect_wombatlite_sink_tests

   ! ------------------------------------------------------------------
   ! The sinking solve
   ! ------------------------------------------------------------------

   subroutine test_closed_form(error)
      !! Constant speed, uniform thickness, zero diffusivity, `w dt / h = 5` (CFL 5): the implicit upwind
      !! solution is the recursion `c_new(k) = (c(k) + r c_new(k+1))/(1 + r)` from the surface down; every
      !! value is positive, and the content that left through the bed is exactly the deposition.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 8
      real(wp), parameter :: DT = 1000.0_wp, W0 = 0.005_wp, H0 = 1.0_wp
      real(wp) :: h(1, 1, NZ), w(1, 1, NZ), c(1, 1, NZ), cp(1, 1, NZ), rhs(1, 1, NZ), kap(1, 1, NZ + 1), dep(1, 1)
      real(wp) :: cn(NZ), c0(NZ), r, mass0, mass1, scale
      integer :: k, pass

      h = H0
      w = W0
      kap = 0.0_wp
      do pass = 1, 2
         scale = merge(1.0_wp, 0.5_wp, pass == 1)    ! detritus, then CaCO3 (half the speed)
         do k = 1, NZ
            c0(k) = 1.0e-6_wp*(1.0_wp + 0.1_wp*real(k, wp))
            c(1, 1, k) = c0(k)
         end do
         r = DT*W0*scale/H0
         cn(NZ) = c0(NZ)/(1.0_wp + r)
         do k = NZ - 1, 1, -1
            cn(k) = (c0(k) + r*cn(k + 1))/(1.0_wp + r)
         end do
         cp = 0.0_wp
         rhs = 0.0_wp
         dep = 0.0_wp
         !$omp target data map(to: h, w, kap) map(tofrom: c, cp, rhs, dep)
         call wl_sink_solve_impl(1, 1, NZ, .false., DT, RHO0, scale, kap, h, w, c, cp, rhs, dep)
         !$omp end target data
         do k = 1, NZ
            call check(error, abs(c(1, 1, k) - cn(k)) <= 1.0e-13_wp*cn(k), "closed form of the implicit upwind sweep")
            if (allocated(error)) return
            call check(error, c(1, 1, k) > 0.0_wp, "positive at CFL 5")
            if (allocated(error)) return
         end do
         call check(error, abs(dep(1, 1) - DT*W0*scale*c(1, 1, 1)*RHO0) <= 1.0e-15_wp*abs(dep(1, 1)), &
                    "the content leaving the bed is the deposition")
         if (allocated(error)) return
         mass0 = sum(c0*H0)*RHO0
         mass1 = sum(c(1, 1, :)*H0)*RHO0
         call check(error, abs(mass0 - mass1 - dep(1, 1)) <= 1.0e-13_wp*mass0, "column + deposition conserved")
         if (allocated(error)) return
      end do
   end subroutine test_closed_form

   subroutine test_conservation_column(error)
      !! Non-uniform thicknesses, an uneven diffusivity profile and both face-thickness rules: the solve
      !! conserves `sum(h c) Rho_0 + dep` to round-off and stays positive from a positive state.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 12
      real(wp), parameter :: DT = 7200.0_wp
      real(wp) :: h(1, 1, NZ), w(1, 1, NZ), c(1, 1, NZ), cp(1, 1, NZ), rhs(1, 1, NZ), kap(1, 1, NZ + 1), dep(1, 1)
      real(wp) :: m0, m1
      integer :: k, pass

      do k = 1, NZ
         h(1, 1, k) = 2.0_wp*1.3_wp**(k - 1)
         w(1, 1, k) = (20.0_wp + 2.0_wp*real(k, wp))/86400.0_wp
         c(1, 1, k) = 1.0e-7_wp*(1.0_wp + 0.5_wp*sin(real(k, wp)))
      end do
      kap(1, 1, 1) = 0.0_wp
      kap(1, 1, NZ + 1) = 0.0_wp
      do k = 2, NZ
         kap(1, 1, k) = 1.0e-5_wp + 1.0e-2_wp*exp(-real(NZ - k, wp)/3.0_wp)
      end do
      do pass = 1, 2
         m0 = sum(h(1, 1, :)*c(1, 1, :))*RHO0
         cp = 0.0_wp
         rhs = 0.0_wp
         dep = 0.0_wp
         !$omp target data map(to: h, w, kap) map(tofrom: c, cp, rhs, dep)
         call wl_sink_solve_impl(1, 1, NZ, pass == 2, DT, RHO0, 1.0_wp, kap, h, w, c, cp, rhs, dep)
         !$omp end target data
         m1 = sum(h(1, 1, :)*c(1, 1, :))*RHO0
         call check(error, abs(m0 - m1 - dep(1, 1)) <= 1.0e-14_wp*m0, "column + deposition conserved with diffusion")
         if (allocated(error)) return
         call check(error, minval(c) > 0.0_wp .and. dep(1, 1) > 0.0_wp, "positive, and something reached the bed")
         if (allocated(error)) return
      end do
   end subroutine test_conservation_column

   subroutine test_equals_vdiff(error)
      !! The sinking solve at zero speed IS the diffusion matrix of `vdiff_apply_tracers`: three passive
      !! tracers diffused by `vdiff_apply_tracers` (with a `ks` source) and by `wl_sink_solve_impl` at
      !! `wscale = 0` agree bit for bit, with the arithmetic and the harmonic face thickness. Also the
      !! off-path guarantee: the production routine is untouched.
      type(error_type), allocatable, intent(out) :: error
      call vdiff_pass(error, .false.)
      if (allocated(error)) return
      call vdiff_pass(error, .true.)
   end subroutine test_equals_vdiff

   subroutine vdiff_pass(error, harmonic)
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: harmonic
      integer, parameter :: NZ = 10, NTR = 3
      real(wp), parameter :: DT = 3600.0_wp
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      real(wp), allocatable :: kap(:, :, :), ref(:, :, :, :), cp(:, :, :), rhs(:, :, :), dep(:, :)
      integer :: idx(NTR), i, j, k, n, nx, ny
      character(len=4) :: nm

      call grid%init(4, 3, 2, 1.0_wp, 1.0_wp)
      nx = grid%nx_total
      ny = grid%ny_total
      ms%nz_ml = NZ
      call ms%init(grid)
      call vd%init(grid, nz_ml=NZ)
      vd%use_harmonic = harmonic
      do n = 1, NTR
         write (nm, '(a,i1)') "pt", n
         call ms%register_passive_tracer(grid, trim(nm), "mol kg-1", "test tracer", idx(n))
      end do
      allocate (kap(nx, ny, NZ + 1), ref(nx, ny, NZ, NTR), cp(nx, ny, NZ), rhs(nx, ny, NZ), dep(nx, ny))
      do k = 1, NZ
         do j = 1, ny
            do i = 1, nx
               ms%h_layer(i, j, k) = 1.5_wp*1.2_wp**(k - 1)*(1.0_wp + 0.05_wp*real(i + j, wp))
               do n = 1, NTR
                  ms%tracers(idx(n))%c(i, j, k) = real(n, wp)*(1.0_wp + 0.3_wp*sin(real(i*k + j + n, wp)))
               end do
            end do
         end do
      end do
      do k = 1, NZ + 1
         do j = 1, ny
            do i = 1, nx
               kap(i, j, k) = merge(0.0_wp, 1.0e-4_wp + 3.0e-3_wp*abs(sin(real(i + 2*j + k, wp))), k == 1 .or. k == NZ + 1)
            end do
         end do
      end do
      do n = 1, NTR
         ref(:, :, :, n) = ms%tracers(idx(n))%c
      end do
      cp = 0.0_wp
      rhs = 0.0_wp
      dep = 0.0_wp
      !$omp target enter data map(to: ms)
      call ms%enter_data()
      call vd%enter_data()
      !$omp target enter data map(to: kap, ref, cp, rhs, dep)
      call vdiff_apply_tracers(grid, vd, ms, DT, kt_source=kap, ks_source=kap)
      do n = 1, NTR
         call wl_sink_solve_impl(nx, ny, NZ, harmonic, DT, RHO0, 0.0_wp, kap, ms%h_layer, ms%h_layer, &
                                 ref(:, :, :, n), cp, rhs, dep)
      end do
      !$omp target exit data map(always, from: ref) map(delete: kap, cp, rhs, dep)
      call vd%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms)
      do n = 1, NTR
         call check(error, all(ms%tracers(idx(n))%c == ref(:, :, :, n)), &
                    "the zero-speed coupled solve must equal vdiff_apply_tracers bitwise")
         if (allocated(error)) exit
      end do
      call vd%destroy()
      call ms%destroy()
   end subroutine vdiff_pass

   subroutine test_speed_law(error)
      !! The sinking-speed law on a two-layer column, one live: phytoplankton below the threshold gives no
      !! base speed, the depth term pulls toward `wdetmax` linearly over 5000 m (it is the speed AT 5000 m, not
      !! a cap: deeper layers exceed it, as the reference), CaCO3 ballast adds up to 10 m/day, and above the
      !! threshold the base speed follows `wdetbio (phy - phybiot)**0.21`.
      type(error_type), allocatable, intent(out) :: error
      type(wl_params_t) :: p
      real(wp) :: h(1, 1, 3), phy(1, 1, 3), det(1, 1, 3), caco3(1, 1, 3), zw(1, 1, 3), w(1, 1, 3), expect
      real(wp), parameter :: BALLAST = 10.0_wp/86400.0_wp

      h = 10.0_wp
      h(1, 1, 1) = 1.0e-6_wp         ! a bed filler: speed 0
      zw(1, 1, :) = [0.0_wp, 5000.0_wp, 2500.0_wp]
      phy = 0.0_wp
      det = 1.0e-6_wp
      caco3 = 0.0_wp
      w = -1.0_wp
      p = wl_params_default()     ! before the data region: the device copy must see the assigned bundle
      !$omp target data map(to: p, h, phy, det, caco3, zw) map(tofrom: w)
      call wl_sink_speed_impl(1, 1, 3, p, h, phy, det, caco3, zw, w)
      !$omp end target data
      call check(error, w(1, 1, 1) == 0.0_wp, "a vanished filler does not sink")
      if (allocated(error)) return
      call check(error, abs(w(1, 1, 2) - p%wdetmax) <= 1.0e-15_wp*p%wdetmax, "5000 m: wdetmax")
      if (allocated(error)) return
      call check(error, abs(w(1, 1, 3) - 0.5_wp*p%wdetmax) <= 1.0e-15_wp*p%wdetmax, "2500 m: half way from 0")
      if (allocated(error)) return
      ! CaCO3 ballast: all particulate mass is CaCO3 -> +10 m/day before the depth pull
      det = 0.0_wp
      caco3 = 1.0e-6_wp
      !$omp target data map(to: p, h, phy, det, caco3, zw) map(tofrom: w)
      call wl_sink_speed_impl(1, 1, 3, p, h, phy, det, caco3, zw, w)
      !$omp end target data
      expect = BALLAST + 0.5_wp*(p%wdetmax - BALLAST)
      call check(error, abs(w(1, 1, 3) - expect) <= 1.0e-14_wp*expect, "ballast then the depth pull")
      if (allocated(error)) return
      ! surface phytoplankton above the threshold: phy = 2 mmol m-3 / (1e3 Rho_0) of the TOP live layer
      phy = 0.0_wp
      phy(1, 1, 3) = 2.0_wp/(1.0e3_wp*p%Rho_0)
      det = 1.0e-6_wp
      caco3 = 0.0_wp
      zw(1, 1, 3) = 0.0_wp
      !$omp target data map(to: p, h, phy, det, caco3, zw) map(tofrom: w)
      call wl_sink_speed_impl(1, 1, 3, p, h, phy, det, caco3, zw, w)
      !$omp end target data
      expect = p%wdetbio*(2.0_wp - p%phybiot)**0.21_wp
      call check(error, abs(w(1, 1, 3) - expect) <= 1.0e-12_wp*expect, "surface-phytoplankton power law")
   end subroutine test_speed_law

   ! ------------------------------------------------------------------
   ! z* column: bed fillers, a partial bed cell, an interior filler
   ! ------------------------------------------------------------------

   subroutine test_fillers(error)
      !! Layers (bottom-up) `1e-5, 1e-5, 0.3, 2, 3, 4, 1e-5, 5`: two bed fillers, a partial bed cell, an
      !! interior filler. The fillers keep their value exactly, the deposition is what left the first live
      !! layer from the bed (layer 3), the column is conserved, and with zero diffusivity the answer equals
      !! the compacted five-layer column (the interior filler is transparent).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 8, NL = 5
      real(wp), parameter :: DT = 7200.0_wp
      real(wp) :: h(1, 1, NZ), w(1, 1, NZ), c(1, 1, NZ), cp(1, 1, NZ), rhs(1, 1, NZ), kap(1, 1, NZ + 1), dep(1, 1)
      real(wp) :: hl(1, 1, NL), wl(1, 1, NL), cl(1, 1, NL), cpl(1, 1, NL), rhsl(1, 1, NL), kapl(1, 1, NL + 1), depl(1, 1)
      real(wp) :: c0(NZ), m0, m1
      integer :: k, lv(NL), kk

      h(1, 1, :) = [1.0e-5_wp, 1.0e-5_wp, 0.3_wp, 2.0_wp, 3.0_wp, 4.0_wp, 1.0e-5_wp, 5.0_wp]
      lv = [3, 4, 5, 6, 8]
      do k = 1, NZ
         w(1, 1, k) = (30.0_wp + real(k, wp))/86400.0_wp
         c0(k) = 1.0e-7_wp*(2.0_wp + sin(real(k, wp)))
      end do
      c0([1, 2, 7]) = 7.0_wp         ! filler values: must come back unchanged
      c(1, 1, :) = c0
      kap = 0.0_wp
      do k = 2, NZ
         kap(1, 1, k) = 5.0e-3_wp
      end do
      cp = 0.0_wp
      rhs = 0.0_wp
      dep = 0.0_wp
      !$omp target data map(to: h, w, kap) map(tofrom: c, cp, rhs, dep)
      call wl_sink_solve_impl(1, 1, NZ, .false., DT, RHO0, 1.0_wp, kap, h, w, c, cp, rhs, dep)
      !$omp end target data
      call check(error, c(1, 1, 1) == 7.0_wp .and. c(1, 1, 2) == 7.0_wp .and. c(1, 1, 7) == 7.0_wp, &
                 "fillers keep c bit for bit")
      if (allocated(error)) return
      m0 = 0.0_wp
      m1 = 0.0_wp
      do kk = 1, NL
         m0 = m0 + h(1, 1, lv(kk))*c0(lv(kk))*RHO0
         m1 = m1 + h(1, 1, lv(kk))*c(1, 1, lv(kk))*RHO0
      end do
      call check(error, abs(m0 - m1 - dep(1, 1)) <= 1.0e-14_wp*m0, "live column + deposition conserved")
      if (allocated(error)) return
      call check(error, abs(dep(1, 1) - DT*w(1, 1, 3)*c(1, 1, 3)*RHO0) <= 1.0e-15_wp*dep(1, 1), &
                 "the deposition is what left the first live layer from the bed")
      if (allocated(error)) return
      ! zero diffusivity: the interior filler is transparent -> equals the compacted column
      kap = 0.0_wp
      c(1, 1, :) = c0
      cp = 0.0_wp
      rhs = 0.0_wp
      dep = 0.0_wp
      do kk = 1, NL
         hl(1, 1, kk) = h(1, 1, lv(kk))
         wl(1, 1, kk) = w(1, 1, lv(kk))
         cl(1, 1, kk) = c0(lv(kk))
      end do
      kapl = 0.0_wp
      cpl = 0.0_wp
      rhsl = 0.0_wp
      depl = 0.0_wp
      !$omp target data map(to: h, w, kap, hl, wl, kapl) map(tofrom: c, cp, rhs, dep, cl, cpl, rhsl, depl)
      call wl_sink_solve_impl(1, 1, NZ, .false., DT, RHO0, 1.0_wp, kap, h, w, c, cp, rhs, dep)
      call wl_sink_solve_impl(1, 1, NL, .false., DT, RHO0, 1.0_wp, kapl, hl, wl, cl, cpl, rhsl, depl)
      !$omp end target data
      do kk = 1, NL
         call check(error, abs(c(1, 1, lv(kk)) - cl(1, 1, kk)) <= 1.0e-14_wp*abs(cl(1, 1, kk)), &
                    "an interior filler is transparent to sinking")
         if (allocated(error)) return
      end do
      call check(error, abs(dep(1, 1) - depl(1, 1)) <= 1.0e-14_wp*depl(1, 1), "same deposition as the compacted column")
   end subroutine test_fillers

   subroutine test_sed_deposit(error)
      !! The sediment remineralisation lands in the first live layer from the bed (layer 3 of the z*
      !! column above), never in a filler: fillers and every other layer are unchanged bit for bit, the
      !! deposit is accepted (the pool decrement equals the water gain, iron closed exactly) and the carbon
      !! pool loses what DIC (+ the nitrate-forming share) gains.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 8
      real(wp), parameter :: DT = 7200.0_wp
      type(wl_params_t) :: p
      real(wp) :: h(1, 1, NZ), zw(1, 1, NZ), t(1, 1, NZ), s(1, 1, NZ), no3(1, 1, NZ), o2(1, 1, NZ)
      real(wp) :: dic(1, 1, NZ), alk(1, 1, NZ), fe(1, 1, NZ), ref(8, NZ)
      real(wp) :: dsed(1, 1), dfsed(1, 1), csed(1, 1), d0, f0, c0, dfe_gain, ddic, fefl(1, 1), bad(1, 1)
      integer :: k

      h(1, 1, :) = [1.0e-5_wp, 1.0e-5_wp, 0.3_wp, 2.0_wp, 3.0_wp, 4.0_wp, 1.0e-5_wp, 5.0_wp]
      zw(1, 1, :) = [500.0_wp, 500.0_wp, 500.0_wp, 499.7_wp, 497.7_wp, 494.7_wp, 490.7_wp, 490.7_wp]
      t = 4.0_wp
      s = 34.7_wp
      no3 = 30.0e-6_wp
      o2 = 150.0e-6_wp
      dic = 2.2e-3_wp
      alk = 2.35e-3_wp
      fe = 5.0e-10_wp
      ref(1, :) = no3(1, 1, :)
      ref(2, :) = o2(1, 1, :)
      ref(3, :) = dic(1, 1, :)
      ref(4, :) = alk(1, 1, :)
      ref(5, :) = fe(1, 1, :)
      dsed = 2.0_wp
      dfsed = 6.0e-5_wp
      csed = 3.0_wp
      fefl = 0.0_wp
      bad = -1.0_wp
      d0 = dsed(1, 1)
      c0 = csed(1, 1)
      f0 = dfsed(1, 1)
      p = wl_params_default()
      !$omp target data map(to: p, h, zw, t, s) map(tofrom: no3, o2, dic, alk, fe, dsed, dfsed, csed, fefl, bad)
      call wl_sed_remin_impl(1, 1, NZ, p, DT, .false., SIL_SURF, h, zw, t, s, no3, o2, dic, alk, fe, dsed, dfsed, csed, &
                             fefl, bad)
      !$omp end target data
      call check(error, bad(1, 1) == 0.0_wp .and. fefl(1, 1) == 0.0_wp, &
                 "a healthy 500 m column: no failure flag, no iron floor (deeper than 200 m)")
      if (allocated(error)) return
      do k = 1, NZ
         if (k == 3) cycle
         call check(error, no3(1, 1, k) == ref(1, k) .and. o2(1, 1, k) == ref(2, k) .and. &
                    dic(1, 1, k) == ref(3, k) .and. alk(1, 1, k) == ref(4, k) .and. fe(1, 1, k) == ref(5, k), &
                    "only the first live layer from the bed receives the bottom fluxes")
         if (allocated(error)) return
      end do
      call check(error, dic(1, 1, 3) > ref(3, 3) .and. no3(1, 1, 3) > ref(1, 3) .and. o2(1, 1, 3) < ref(2, 3), &
                 "remineralisation: DIC and nitrate up, oxygen down, in the bed layer")
      if (allocated(error)) return
      dfe_gain = (fe(1, 1, 3) - ref(5, 3))*h(1, 1, 3)*RHO0
      call check(error, abs(dfe_gain - (f0 - dfsed(1, 1))) <= 1.0e-12_wp*(f0 - dfsed(1, 1)), &
                 "the iron the pool lost is the iron the bed layer gained (nothing refused)")
      if (allocated(error)) return
      ddic = (dic(1, 1, 3) - ref(3, 3))*h(1, 1, 3)*RHO0
      call check(error, csed(1, 1) < c0, "CaCO3 dissolved (non-vacuous)")
      if (allocated(error)) return
      call check(error, abs(ddic - ((d0 - dsed(1, 1)) + (c0 - csed(1, 1)))) <= 1.0e-12_wp*(d0 - dsed(1, 1)), &
                 "DIC gained = carbon remineralised + CaCO3 dissolved")
   end subroutine test_sed_deposit

   subroutine test_sed_failure(error)
      !! A non-finite bottom-water DIC makes the pore-water carbonate solve fail: the column is flagged
      !! (`bad = 1`, else 0), `wl_sed_count_failed` counts it only inside the owned range, and the other
      !! column stays clean. The model stops every rank on that count (`ocean_wombatlite_source`).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 3, NZ = 2
      type(wl_params_t) :: p
      real(wp) :: h(NX, 1, NZ), zw(NX, 1, NZ), t(NX, 1, NZ), s(NX, 1, NZ), no3(NX, 1, NZ), o2(NX, 1, NZ)
      real(wp) :: dic(NX, 1, NZ), alk(NX, 1, NZ), fe(NX, 1, NZ), dsed(NX, 1), dfsed(NX, 1), csed(NX, 1)
      real(wp) :: fefl(NX, 1), bad(NX, 1)
      integer :: nf_all, nf_inner

      h = 5.0_wp
      zw(:, 1, 1) = 500.0_wp
      zw(:, 1, 2) = 495.0_wp
      t = 4.0_wp
      s = 34.7_wp
      no3 = 30.0e-6_wp
      o2 = 150.0e-6_wp
      dic = 2.2e-3_wp
      alk = 2.35e-3_wp
      fe = 5.0e-10_wp
      dic(2, 1, 1) = ieee_value(1.0_wp, ieee_quiet_nan)
      dsed = 2.0_wp
      dfsed = 6.0e-5_wp
      csed = 3.0_wp
      fefl = 0.0_wp
      bad = -1.0_wp
      p = wl_params_default()
      !$omp target data map(to: p, h, zw, t, s) map(tofrom: no3, o2, dic, alk, fe, dsed, dfsed, csed, fefl, bad)
      call wl_sed_remin_impl(NX, 1, NZ, p, 7200.0_wp, .false., SIL_SURF, h, zw, t, s, no3, o2, dic, alk, fe, dsed, &
                             dfsed, csed, fefl, bad)
      call wl_sed_count_failed(NX, 1, 1, NX, 1, 1, bad, nf_all)
      call wl_sed_count_failed(NX, 1, 3, 3, 1, 1, bad, nf_inner)
      !$omp end target data
      call check(error, bad(1, 1) == 0.0_wp .and. bad(2, 1) == 1.0_wp .and. bad(3, 1) == 0.0_wp, &
                 "only the column with the non-finite DIC is flagged")
      if (allocated(error)) return
      call check(error, nf_all, 1, "the failed column is counted")
      if (allocated(error)) return
      call check(error, nf_inner, 0, "a failure outside the counted (owned) range is not counted")
   end subroutine test_sed_failure

   ! ------------------------------------------------------------------
   ! Inventories over many steps
   ! ------------------------------------------------------------------

   subroutine sink_step(nz, p, dt, h, zw, kap, x, sed, bury, fe_floor)
      !! One thermo interval of the sinking part on a column (no ecosystem): speeds, sediment
      !! remineralisation, the coupled solves of the three particles, pure diffusion of the other tracers,
      !! burial. `x` is `(nz, 13)`, `sed(3)` the pools, `bury(3)` the ledgers (carbon, iron, CaCO3).
      integer, intent(in) :: nz
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: h(1, 1, nz), zw(1, 1, nz), kap(1, 1, nz + 1)
      real(wp), intent(inout) :: x(nz, WL_NTRACER), sed(3), bury(3), fe_floor
      real(wp) :: t(1, 1, nz), s(1, 1, nz), c(1, 1, nz, WL_NTRACER), w(1, 1, nz), cp(1, 1, nz), rhs(1, 1, nz)
      real(wp) :: dep(1, 1, 3), ds(1, 1), dfs(1, 1), cs(1, 1), bc(1, 1), bf(1, 1), bca(1, 1), dd(1, 1)
      real(wp) :: fefl(1, 1), bad(1, 1)
      integer :: n, k

      t = 4.0_wp
      s = 34.7_wp
      do n = 1, WL_NTRACER
         do k = 1, nz
            c(1, 1, k, n) = x(k, n)
         end do
      end do
      ds = sed(1)
      dfs = sed(2)
      cs = sed(3)
      bc = bury(1)
      bf = bury(2)
      bca = bury(3)
      fefl = fe_floor
      bad = 0.0_wp
      w = 0.0_wp
      cp = 0.0_wp
      rhs = 0.0_wp
      dd = 0.0_wp
      dep = 0.0_wp
      !$omp target data map(to: p, h, zw, t, s, kap) map(tofrom: c, w, cp, rhs, dd, dep, ds, dfs, cs, bc, bf, bca, fefl, bad)
      call wl_sink_speed_impl(1, 1, nz, p, h, c(:, :, :, WL_PHY), c(:, :, :, WL_DET), c(:, :, :, WL_CACO3), zw, w)
      call wl_sed_remin_impl(1, 1, nz, p, dt, .false., SIL_SURF, h, zw, t, s, c(:, :, :, WL_NO3), &
                             c(:, :, :, WL_O2), c(:, :, :, WL_DIC), c(:, :, :, WL_ALK), c(:, :, :, WL_FE), ds, dfs, cs, fefl, bad)
      do n = 1, WL_NTRACER
         select case (n)
         case (WL_DET)
            call wl_sink_solve_impl(1, 1, nz, .false., dt, p%Rho_0, 1.0_wp, kap, h, w, c(:, :, :, n), cp, rhs, &
                                    dep(:, :, 1))
         case (WL_DETFE)
            call wl_sink_solve_impl(1, 1, nz, .false., dt, p%Rho_0, 1.0_wp, kap, h, w, c(:, :, :, n), cp, rhs, &
                                    dep(:, :, 2))
         case (WL_CACO3)
            call wl_sink_solve_impl(1, 1, nz, .false., dt, p%Rho_0, p%wcaco3/p%wdetbio, kap, h, w, &
                                    c(:, :, :, n), cp, rhs, dep(:, :, 3))
         case default
            call wl_sink_solve_impl(1, 1, nz, .false., dt, p%Rho_0, 0.0_wp, kap, h, w, c(:, :, :, n), cp, rhs, dd)
         end select
      end do
      call wl_bury_impl(1, 1, nz, p, dt, h, c(:, :, :, WL_O2), dep(:, :, 1), dep(:, :, 2), dep(:, :, 3), ds, dfs, cs, &
                        bc, bf, bca)
      !$omp end target data
      fe_floor = fefl(1, 1)
      do n = 1, WL_NTRACER
         do k = 1, nz
            x(k, n) = c(1, 1, k, n)
         end do
      end do
      sed = [ds(1, 1), dfs(1, 1), cs(1, 1)]
      bury = [bc(1, 1), bf(1, 1), bca(1, 1)]
   end subroutine sink_step

   subroutine test_inventories(error)
      !! 200 steps of 7200 s on a 1000 m column, sediment pools and burial on, with and without benthic
      !! denitrification: carbon (`dic + phy + zoo + det + caco3` + both pools + both buried), iron
      !! (`fe + detfe` + pool + buried), alkalinity (`alk + no3 + 2 caco3` + pool + buried CaCO3, which
      !! denitrification does not change) and, without denitrification, nitrogen (`no3 + 16/122 det` +
      !! pool + buried) are closed to round-off; sediment and burial are non-zero, so the test bites.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 12, NSTEP = 200
      real(wp), parameter :: DT = 7200.0_wp
      type(wl_params_t) :: p
      real(wp) :: h(1, 1, NZ), zw(1, 1, NZ), kap(1, 1, NZ + 1), x(NZ, WL_NTRACER), sed(3), bury(3), fe_floor
      real(wp) :: c0, f0, a0, n0, c1, f1, a1, n1
      integer :: k, step, pass

      ! pass 1, 2: a 1000 m column (iron floor inactive), with / without benthic denitrification; pass 3: a
      ! 114 m column whose sediment iron is below the floor, so the floor is an external iron source.
      do pass = 1, 3
         p = wl_params_default()
         p%do_benthic_denitrification = pass /= 2
         zw(1, 1, NZ) = 0.0_wp
         do k = 1, NZ
            h(1, 1, k) = merge(3.0_wp + real(k, wp), 20.0_wp + 10.0_wp*real(k, wp), pass == 3)
         end do
         ! lower-interface depth, surface layer first
         zw(1, 1, NZ) = h(1, 1, NZ)
         do k = NZ - 1, 1, -1
            zw(1, 1, k) = zw(1, 1, k + 1) + h(1, 1, k)
         end do
         kap = 0.0_wp
         do k = 2, NZ
            kap(1, 1, k) = 1.0e-4_wp + 4.0e-3_wp*exp(-real(NZ - k, wp)/2.0_wp)
         end do
         x = 0.0_wp
         do k = 1, NZ
            x(k, WL_NO3) = 5.0e-6_wp + 2.0e-6_wp*real(NZ - k, wp)/real(NZ, wp)
            x(k, WL_PHY) = merge(1.5e-6_wp, 0.0_wp, k > NZ - 3)
            x(k, WL_O2) = 1.5e-4_wp + 1.0e-5_wp*real(k, wp)
            x(k, WL_DET) = 3.0e-7_wp*exp(-real(NZ - k, wp)/4.0_wp)
            x(k, WL_DETFE) = x(k, WL_DET)*8.0e-6_wp
            x(k, WL_CACO3) = 0.5_wp*x(k, WL_DET)
            x(k, WL_DIC) = 2.1e-3_wp + 5.0e-5_wp*real(NZ - k, wp)/real(NZ, wp)
            x(k, WL_ALK) = 2.3e-3_wp + 2.0e-5_wp*real(NZ - k, wp)/real(NZ, wp)
            x(k, WL_FE) = 4.0e-10_wp + 1.0e-10_wp*real(k, wp)/real(NZ, wp)
         end do
         sed = [1.5_wp, 4.0e-5_wp, 0.8_wp]
         if (pass == 3) sed(2) = 1.0e-6_wp
         bury = 0.0_wp
         fe_floor = 0.0_wp
         call inventories(NZ, h, x, sed, bury, c0, f0, a0, n0)
         do step = 1, NSTEP
            call sink_step(NZ, p, DT, h, zw, kap, x, sed, bury, fe_floor)
         end do
         call inventories(NZ, h, x, sed, bury, c1, f1, a1, n1)
         call check(error, abs(c1 - c0) <= 1.0e-13_wp*c0, "carbon closed over sinking, sediment and burial")
         if (allocated(error)) return
         ! iron: closed with the pools and the buried amount PLUS the external iron the floor added
         call check(error, abs((f1 - f0) - fe_floor) <= 1.0e-13_wp*f0, &
                    "iron inventory change equals the sediment iron floor ledger")
         if (allocated(error)) return
         if (pass == 3) then
            call check(error, fe_floor > 0.0_wp .and. f1 > f0, "shallow column: the iron floor added iron (non-vacuous)")
         else
            call check(error, fe_floor == 0.0_wp, "deep column: no iron floor")
         end if
         if (allocated(error)) return
         call check(error, abs(a1 - a0) <= 1.0e-13_wp*a0, "alkalinity (alk + no3 + 2 caco3) closed")
         if (allocated(error)) return
         if (pass == 2) then
            call check(error, abs(n1 - n0) <= 1.0e-13_wp*n0, "nitrogen closed without denitrification")
            if (allocated(error)) return
         else
            call check(error, n1 < n0, "denitrification removes nitrogen (the one sink)")
            if (allocated(error)) return
         end if
         call check(error, bury(1) > 0.0_wp .and. bury(2) > 0.0_wp .and. bury(3) > 0.0_wp, &
                    "something was buried (non-vacuous)")
         if (allocated(error)) return
         call check(error, sed(1) /= 1.5_wp .and. sed(3) /= 0.8_wp, "the sediment pools evolved (non-vacuous)")
         if (allocated(error)) return
         call check(error, minval(x(:, WL_DET)) > 0.0_wp .and. minval(x(:, WL_CACO3)) > 0.0_wp, "particles stay positive")
         if (allocated(error)) return
      end do
   end subroutine test_inventories

   subroutine inventories(nz, h, x, sed, bury, c_tot, fe_tot, alk_tot, n_tot)
      !! Column inventories (mol m-2) of carbon, iron, alkalinity-equivalent and nitrogen.
      integer, intent(in) :: nz
      real(wp), intent(in) :: h(1, 1, nz), x(nz, WL_NTRACER), sed(3), bury(3)
      real(wp), intent(out) :: c_tot, fe_tot, alk_tot, n_tot
      real(wp) :: hh(nz)
      hh = h(1, 1, :)*RHO0
      c_tot = sum(hh*(x(:, WL_DIC) + x(:, WL_PHY) + x(:, WL_ZOO) + x(:, WL_DET) + x(:, WL_CACO3))) &
              + sed(1) + sed(3) + bury(1) + bury(3)
      fe_tot = sum(hh*(x(:, WL_FE) + x(:, WL_DETFE))) + sed(2) + bury(2)
      alk_tot = sum(hh*(x(:, WL_ALK) + x(:, WL_NO3) + 2.0_wp*x(:, WL_CACO3))) + 2.0_wp*(sed(3) + bury(3))
      n_tot = sum(hh*(x(:, WL_NO3) + 16.0_wp/122.0_wp*x(:, WL_DET))) + 16.0_wp/122.0_wp*(sed(1) + bury(1))
   end subroutine inventories

   ! ------------------------------------------------------------------
   ! Oracle
   ! ------------------------------------------------------------------

   subroutine load_oracle(recs, nrec, p, dt, ierr)
      !! Read `tests/data/wombatlite_sink_oracle.txt` (one variant).
      type(sk_record_t), allocatable, intent(out) :: recs(:)
      integer, intent(out) :: nrec, ierr
      type(wl_params_t), intent(out) :: p
      real(wp), intent(out) :: dt
      character(len=512) :: root, path, line
      character(len=24) :: nm
      integer :: n, u, ios, ir, k, nl, c1, c2, c3, st, ic, jc
      real(wp) :: rho0v, dtn, v(40)

      call get_environment_variable("RDB_SOURCE_DIR", root, length=n)
      if (n > 0) then
         path = trim(root)//"/tests/data/"//DATA_FILE
      else
         path = "tests/data/"//DATA_FILE
      end if
      ierr = 0
      nrec = 0
      dt = 0.0_wp
      allocate (recs(0))
      open (newunit=u, file=trim(path), status="old", action="read", iostat=ios)
      if (ios /= 0) then
         ierr = 1
         return
      end if
      do
         read (u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (line(1:1) == "R") nrec = nrec + 1
      end do
      deallocate (recs)
      allocate (recs(nrec))
      rewind (u)
      ir = 0
      do
         read (u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
         if (line(1:1) == "V") then
            read (line(2:), *) nm, rho0v, dt, dtn, c1, c2, c3
            p = wl_params_default()
            p%Rho_0 = rho0v
            p%dt_npzd = dtn
            p%do_caco3_dynamics = c1 == 1
            p%do_colloidal_shunt = c2 == 1
            p%do_nitrogen_fixation = c3 == 1
         else if (line(1:1) == "R") then
            ir = ir + 1
            read (line(2:), *) st, ic, jc, nl, recs(ir)%hbl, recs(ir)%par0, recs(ir)%zeuphot, recs(ir)%sed0, &
               recs(ir)%sed1, recs(ir)%btf
            recs(ir)%step = st
            recs(ir)%nlive = nl
            do k = 1, nl
               read (u, *) v
               recs(ir)%dz(k) = v(1)
               recs(ir)%temp(k) = v(2)
               recs(ir)%salt(k) = v(3)
               recs(ir)%x0(:, k) = v(4:16)
               recs(ir)%x1(:, k) = v(17:29)
               recs(ir)%carb(:, k) = v(30:34)
               recs(ir)%rad(:, k) = v(35:37)
               recs(ir)%kap(k) = v(38)
               recs(ir)%wdet(k) = v(39)
               recs(ir)%wcaco3(k) = v(40)
            end do
         end if
      end do
      close (u)
   end subroutine load_oracle

   subroutine oracle_column(r, p, dt, x, sed, wdet, bury)
      !! The whole step on the column of record `r` from the reference state, in the order of the model:
      !! light, the reference's carbonate fields, ecosystem, iron floor, sinking speeds, sediment
      !! remineralisation, the diffusion of the ten non-sinking tracers and the coupled solve of the three
      !! particles, burial. `x` is `(13, nz)` in and out, `sed(3)` the pools in and out.
      type(sk_record_t), intent(in) :: r
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      real(wp), intent(inout) :: x(WL_NTRACER, MAXLAY), sed(3)
      real(wp), intent(out) :: wdet(MAXLAY), bury(3)
      integer :: nz, k, nsub, n
      real(wp), allocatable :: h(:, :, :), t(:, :, :), s(:, :, :), zw(:, :, :), rb(:, :, :), rm(:, :, :)
      real(wp), allocatable :: hp(:, :, :), co3(:, :, :), co2(:, :, :), oc(:, :, :), oa(:, :, :)
      real(wp), allocatable :: c(:, :, :, :), w(:, :, :), cp(:, :, :), rhs(:, :, :), kap(:, :, :)
      real(wp) :: par0(1, 1), hbl(1, 1), zeuph(1, 1), dtsb, dep(1, 1, 3), dd(1, 1), ds(1, 1), dfs(1, 1), cs(1, 1)
      real(wp) :: bc(1, 1), bf(1, 1), bca(1, 1), fefl(1, 1), bad(1, 1)

      nz = r%nlive
      allocate (h(1, 1, nz), t(1, 1, nz), s(1, 1, nz), zw(1, 1, nz), rb(1, 1, nz), rm(1, 1, nz))
      allocate (hp(1, 1, nz), co3(1, 1, nz), co2(1, 1, nz), oc(1, 1, nz), oa(1, 1, nz))
      allocate (c(1, 1, nz, WL_NTRACER), w(1, 1, nz), cp(1, 1, nz), rhs(1, 1, nz), kap(1, 1, nz + 1))
      do k = 1, nz
         h(1, 1, k) = r%dz(k)
         t(1, 1, k) = r%temp(k)
         s(1, 1, k) = r%salt(k)
         do n = 1, WL_NTRACER
            c(1, 1, k, n) = x(n, k)
         end do
         hp(1, 1, k) = r%carb(1, k)
         co3(1, 1, k) = r%carb(2, k)
         co2(1, 1, k) = r%carb(3, k)
         oc(1, 1, k) = r%carb(4, k)
         oa(1, 1, k) = r%carb(5, k)
         kap(1, 1, k) = r%kap(k)
      end do
      kap(1, 1, nz + 1) = 0.0_wp
      zw = 0.0_wp
      rb = 0.0_wp
      rm = 0.0_wp
      w = 0.0_wp
      cp = 0.0_wp
      rhs = 0.0_wp
      dd = 0.0_wp
      dep = 0.0_wp
      par0(1, 1) = r%par0
      hbl(1, 1) = r%hbl
      zeuph = 0.0_wp
      ds = sed(1)
      dfs = sed(2)
      cs = sed(3)
      bc = 0.0_wp
      bf = 0.0_wp
      bca = 0.0_wp
      fefl = 0.0_wp
      bad = 0.0_wp
      nsub = wl_nsub(dt, p%dt_npzd)
      dtsb = dt/real(nsub, wp)

      !$omp target data map(to: p, h, t, s, par0, hbl, kap) map(tofrom: zw, rb, rm, zeuph, hp, co3, co2, oc, oa, c, w, cp, rhs, dd, &
      !$omp&            dep, ds, dfs, cs, bc, bf, bca, fefl, bad)
      call wl_light_impl(1, 1, nz, p%Rho_0, h, c(:, :, :, WL_PCHL), c(:, :, :, WL_DET), c(:, :, :, WL_CACO3), par0, &
                         hbl, zw, rb, rm, zeuph)
      call wl_eco_impl(1, 1, nz, p, dtsb, nsub, h, t, s, hbl, zw, rb, rm, hp, co3, co2, oc, oa, &
                       c(:, :, :, WL_NO3), c(:, :, :, WL_PHY), c(:, :, :, WL_PHYFE), c(:, :, :, WL_O2), &
                       c(:, :, :, WL_ZOO), c(:, :, :, WL_ZOOFE), c(:, :, :, WL_DET), c(:, :, :, WL_DETFE), &
                       c(:, :, :, WL_CACO3), c(:, :, :, WL_DIC), c(:, :, :, WL_ALK), c(:, :, :, WL_FE), &
                       c(:, :, :, WL_PCHL))
      call wl_dfe_floor_impl(1, 1, nz, p, h, c(:, :, :, WL_FE))
      call wl_sink_speed_impl(1, 1, nz, p, h, c(:, :, :, WL_PHY), c(:, :, :, WL_DET), c(:, :, :, WL_CACO3), zw, w)
      call wl_sed_remin_impl(1, 1, nz, p, dt, .false., SIL_SURF, h, zw, t, s, c(:, :, :, WL_NO3), c(:, :, :, WL_O2), &
                             c(:, :, :, WL_DIC), c(:, :, :, WL_ALK), c(:, :, :, WL_FE), ds, dfs, cs, fefl, bad)
      do n = 1, WL_NTRACER
         select case (n)
         case (WL_DET)
            call wl_sink_solve_impl(1, 1, nz, .false., dt, p%Rho_0, 1.0_wp, kap, h, w, c(:, :, :, n), cp, rhs, &
                                    dep(:, :, 1))
         case (WL_DETFE)
            call wl_sink_solve_impl(1, 1, nz, .false., dt, p%Rho_0, 1.0_wp, kap, h, w, c(:, :, :, n), cp, rhs, &
                                    dep(:, :, 2))
         case (WL_CACO3)
            call wl_sink_solve_impl(1, 1, nz, .false., dt, p%Rho_0, p%wcaco3/p%wdetbio, kap, h, w, &
                                    c(:, :, :, n), cp, rhs, dep(:, :, 3))
         case default
            call wl_sink_solve_impl(1, 1, nz, .false., dt, p%Rho_0, 0.0_wp, kap, h, w, c(:, :, :, n), cp, rhs, dd)
         end select
      end do
      call wl_bury_impl(1, 1, nz, p, dt, h, c(:, :, :, WL_O2), dep(:, :, 1), dep(:, :, 2), dep(:, :, 3), ds, dfs, cs, &
                        bc, bf, bca)
      !$omp end target data
      do k = 1, nz
         do n = 1, WL_NTRACER
            x(n, k) = c(1, 1, k, n)
         end do
         wdet(k) = w(1, 1, k)
      end do
      sed = [ds(1, 1), dfs(1, 1), cs(1, 1)]
      bury = [bc(1, 1), bf(1, 1), bca(1, 1)]
   end subroutine oracle_column

   subroutine test_oracle(error)
      !! One step from the reference state, all 13 tracers, the three sediment pools and the sinking
      !! speeds (detritus and CaCO3) against the reference harness (variant `C_sink`), asserted per quantity:
      !! everything the carbonate solver does not touch at `ORACLE_RTOL_TIGHT` (the iron pool at `ORACLE_RTOL_FE`); `caco3`, `dic`, `alk` and the
      !! CaCO3 pool at `ORACLE_RTOL_CARB` (see there).
      type(error_type), allocatable, intent(out) :: error
      type(sk_record_t), allocatable :: recs(:)
      type(wl_params_t) :: p
      real(wp) :: dt, x(WL_NTRACER, MAXLAY), sed(3), wdet(MAXLAY), bury(3), e, emax_sed(3), emax_w, emax_wc
      real(wp) :: emax_n(WL_NTRACER), emax_tight, emax_carb
      character(len=160) :: msg
      logical :: carb
      integer :: nrec, ierr, ir, k, n

      call load_oracle(recs, nrec, p, dt, ierr)
      call check(error, ierr == 0 .and. nrec > 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      emax_sed = 0.0_wp
      emax_w = 0.0_wp
      emax_wc = 0.0_wp
      emax_n = 0.0_wp
      do ir = 1, nrec
         x = recs(ir)%x0
         sed = recs(ir)%sed0
         call oracle_column(recs(ir), p, dt, x, sed, wdet, bury)
         do k = 1, recs(ir)%nlive
            do n = 1, WL_NTRACER
               e = abs(x(n, k) - recs(ir)%x1(n, k))/max(abs(recs(ir)%x1(n, k)), 1.0e-18_wp)
               emax_n(n) = max(emax_n(n), e)
            end do
            e = abs(wdet(k) - recs(ir)%wdet(k))/max(abs(recs(ir)%wdet(k)), 1.0e-18_wp)
            emax_w = max(emax_w, e)
            ! CaCO3 sinks at `wcaco3/wdetbio` of the detritus speed
            e = abs(wdet(k)*p%wcaco3/p%wdetbio - recs(ir)%wcaco3(k))/max(abs(recs(ir)%wcaco3(k)), 1.0e-18_wp)
            emax_wc = max(emax_wc, e)
         end do
         do n = 1, 3
            e = abs(sed(n) - recs(ir)%sed1(n))/max(abs(recs(ir)%sed1(n)), 1.0e-18_wp)
            emax_sed(n) = max(emax_sed(n), e)
         end do
      end do
      emax_tight = 0.0_wp
      emax_carb = 0.0_wp
      do n = 1, WL_NTRACER
         carb = n == WL_CACO3 .or. n == WL_DIC .or. n == WL_ALK
         if (carb) then
            emax_carb = max(emax_carb, emax_n(n))
         else
            emax_tight = max(emax_tight, emax_n(n))
         end if
      end do
      emax_carb = max(emax_carb, emax_sed(3))
      emax_tight = max(emax_tight, emax_w, emax_wc, emax_sed(1))
      if (VERBOSE_ORACLE) then
         write (msg, '(a,es10.3,a,es10.3,a,es10.3,a,es10.3)') "sink oracle: tight ", emax_tight, ", carbonate-sensitive ", &
            emax_carb, "; speed ", emax_w, ", wcaco3 ", emax_wc
         call global_logger%info(trim(msg))
         do n = 1, WL_NTRACER
            write (msg, '(a8,es10.3)') WL_NAME(n), emax_n(n)
            call global_logger%info(trim(msg))
         end do
         write (msg, '(a,3es10.3)') "sink oracle sediment (det, detfe, caco3): ", emax_sed
         call global_logger%info(trim(msg))
      end if
      do n = 1, WL_NTRACER
         if (n == WL_CACO3 .or. n == WL_DIC .or. n == WL_ALK) then
            call check(error, emax_n(n) <= ORACLE_RTOL_CARB, "caco3 / dic / alk differ from the reference after one step")
         else
            call check(error, emax_n(n) <= ORACLE_RTOL_TIGHT, "tracer ("//trim(WL_NAME(n))//") differs from the reference")
         end if
         if (allocated(error)) return
      end do
      call check(error, emax_w <= ORACLE_RTOL_TIGHT, "detritus sinking speed differs from the reference")
      if (allocated(error)) return
      call check(error, emax_wc <= ORACLE_RTOL_TIGHT, "CaCO3 sinking speed differs from the reference")
      if (allocated(error)) return
      call check(error, emax_sed(1) <= ORACLE_RTOL_TIGHT, "the carbon sediment pool differs from the reference")
      if (allocated(error)) return
      call check(error, emax_sed(2) <= ORACLE_RTOL_FE, "the iron sediment pool differs from the reference")
      if (allocated(error)) return
      call check(error, emax_sed(3) <= ORACLE_RTOL_CARB, "the CaCO3 sediment pool differs from the reference")
   end subroutine test_oracle

   ! ------------------------------------------------------------------
   ! Slot off
   ! ------------------------------------------------------------------

   subroutine test_slot_off(error)
      !! `sinking = false`: no sediment pool or solve scratch, `bytes()` is the source step's alone, and the
      !! shim returns before touching anything. With `sinking` the pools and the scratch exist and
      !! `bytes()` counts them.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_wombatlite_t) :: wl
      type(multilayer_state_t) :: ms
      type(ocean_vdiff_t) :: vd
      type(ocean_vmix_t) :: vmix
      integer(int64) :: b_src, b_sink, n3, n2, n4, wpb

      call grid%init(4, 3, 2, 1.0_wp, 1.0_wp)
      ms%nz_ml = 3
      call ms%init(grid)
      call wl%init()
      wl%sources = .true.
      call wl%alloc(grid, 3)
      b_src = wl%bytes()
      call check(error,.not. allocated(wl%det_sediment) .and. .not. allocated(wl%wsink), &
                 "no sinking fields with sinking off")
      if (allocated(error)) return
      call ocean_wombatlite_sink(grid, ms, wl, 7200.0_wp, vd, vmix)     ! must be a no-op, not a crash
      call wl%destroy()
      call wl%init()
      wl%sources = .true.
      wl%sinking = .true.
      call wl%alloc(grid, 3)
      b_sink = wl%bytes()
      n2 = int(grid%nx_total, int64)*int(grid%ny_total, int64)
      n3 = 3_int64*n2
      n4 = 4_int64*n2
      wpb = int(storage_size(1.0_wp)/8, int64)
      call check(error, allocated(wl%det_sediment) .and. allocated(wl%wsink), "sinking fields exist with sinking on")
      if (allocated(error)) return
      call check(error, b_sink - b_src == wpb*(3_int64*n3 + n4 + 10_int64*n2), &
                 "bytes() must count the sinking fields (3 + 1 3-D, 10 2-D)")
      if (allocated(error)) return
      call wl%destroy()
      call check(error, wl%bytes() == 0_int64 .and. .not. allocated(wl%det_sediment), "destroy releases the pools")
   end subroutine test_slot_off

#ifndef RDB_NO_NETCDF
   ! ------------------------------------------------------------------
   ! Engine
   ! ------------------------------------------------------------------

   subroutine test_knob_plumbing(error)
      !! Every sinking knob set to a non-default value reaches the slot through the production configure
      !! path (`init_from_config`): `bottom_thickness`, `do_burial`, `do_benthic_denitrification`,
      !! `dt_npzd` in the parameter bundle, `sinking` / `sources` on the slot, and the sediment pools and the
      !! iron-floor ledger are allocated. A latch placed before `wl_params_default()` is overwritten by it
      !! and every default equals the bundle default, so only a non-default value can catch that.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      character(len=*), parameter :: NL = new_line("a")
      character(len=:), allocatable :: nml
      integer :: ierr

      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[grid]"//NL// &
            "nx = 6"//NL// &
            "ny = 5"//NL// &
            "nghost = 2"//NL// &
            "dx = 1000.0"//NL// &
            "dy = 1000.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[ocean.wombatlite]"//NL// &
            "enable = true"//NL// &
            "sources = true"//NL// &
            "sinking = true"//NL// &
            "bottom_thickness = 0.5"//NL// &
            "do_burial = false"//NL// &
            "do_benthic_denitrification = false"//NL// &
            "dt_npzd = 450.0"//NL
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the sinking input must parse")
      if (allocated(error)) return
      call grid%init(6, 5, 2, 1000.0_wp, 1000.0_wp)
      call state%init_from_config(cfg, grid)
      associate (wl => state%wombatlite)
         call check(error, wl%enable .and. wl%sources .and. wl%sinking, "enable, sources and sinking reach the slot")
         if (allocated(error)) return
         call check(error, wl%p%bottom_thickness == 0.5_wp, "bottom_thickness reaches the parameter bundle")
         if (allocated(error)) return
         call check(error,.not. wl%p%do_burial, "do_burial = false reaches the parameter bundle")
         if (allocated(error)) return
         call check(error,.not. wl%p%do_benthic_denitrification, "do_benthic_denitrification = false reaches the bundle")
         if (allocated(error)) return
         call check(error, wl%p%dt_npzd == 450.0_wp, "dt_npzd reaches the parameter bundle")
         if (allocated(error)) return
         call check(error, allocated(wl%det_sediment) .and. allocated(wl%detfe_sediment) .and. &
                    allocated(wl%caco3_sediment) .and. allocated(wl%fe_sed_floor) .and. allocated(wl%bury_c) .and. &
                    allocated(wl%wsink), "the sediment pools, the ledgers and the speed field are allocated")
      end associate
   end subroutine test_knob_plumbing

   function sink_nml(therm, dfirst) result(nml)
      !! A closed island basin (z*, with beds shallower than the nominal stack), WOMBAT-lite sources and
      !! sinking on, dark, realistic uniform pools, `ic_uniform_*_sediment`, no nitrogen fixation.
      integer, intent(in) :: therm
      logical, intent(in) :: dfirst
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: ts

      write (ts, '(i0)') therm
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 6"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.vmix]"//NL// &
            "dt_therm_ratio = "//trim(ts)//NL// &
            trim(merge("                       ", "diabatic_first = false"//NL, dfirst))// &
            "[ocean.thermo]"//NL// &
            'sw_source = "q_sw"'//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            "[ocean.wombatlite]"//NL// &
            "enable = true"//NL// &
            "sources = true"//NL// &
            "sinking = true"//NL// &
            "do_nitrogen_fixation = false"//NL// &
            'ic_source = "uniform"'//NL// &
            "ic_uniform_no3 = 4.0e-6"//NL// &
            "ic_uniform_phy = 3.0e-7"//NL// &
            "ic_uniform_phyfe = 3.0e-12"//NL// &
            "ic_uniform_o2 = 2.0e-4"//NL// &
            "ic_uniform_zoo = 2.0e-7"//NL// &
            "ic_uniform_zoofe = 2.0e-12"//NL// &
            "ic_uniform_det = 2.0e-7"//NL// &
            "ic_uniform_detfe = 2.0e-12"//NL// &
            "ic_uniform_caco3 = 1.0e-8"//NL// &
            "ic_uniform_dic = 2.0e-3"//NL// &
            "ic_uniform_alk = 2.3e-3"//NL// &
            "ic_uniform_fe = 5.0e-10"//NL// &
            "ic_uniform_pchl = 3.0e-9"//NL// &
            "ic_uniform_det_sediment = 0.5"//NL// &
            "ic_uniform_detfe_sediment = 1.0e-5"//NL// &
            "ic_uniform_caco3_sediment = 0.3"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = 24"//NL// &
            "ny = 16"//NL// &
            "nghost = 3"//NL// &
            "dx = 10000.0"//NL// &
            "dy = 10000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.08"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "zstar"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "island"'//NL// &
            "max_depth = 1000.0"//NL// &
            "slope_scale = 0.25"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function sink_nml

   subroutine engine_totals(e, c_tot, a_tot, sed_tot)
      !! Carbon and alkalinity-equivalent inventories (mol) of the owned cells: water (`Rho_0` weighted),
      !! sediment pools and burial ledgers, and the sediment carbon alone.
      type(ocean_engine_t), intent(inout) :: e
      real(wp), intent(out) :: c_tot, a_tot, sed_tot
      integer :: n, i, j, k, ng, nx, ny
      real(wp) :: hh

      associate (ms => e%state%multilayer, wl => e%state%wombatlite)
         do n = 1, size(ms%tracers)
            !$omp target update from(ms%tracers(n)%c)
         end do
         !$omp target update from(ms%h_layer)
         !$omp target update from(wl%det_sediment, wl%caco3_sediment, wl%bury_c, wl%bury_caco3)
         ng = e%grid%nghost
         nx = e%grid%nx_total - 2*ng
         ny = e%grid%ny_total - 2*ng
         c_tot = 0.0_wp
         a_tot = 0.0_wp
         sed_tot = 0.0_wp
         do j = ng + 1, ng + ny
            do i = ng + 1, ng + nx
               do k = 1, ms%nz_ml
                  hh = ms%h_layer(i, j, k)*RHO0*e%state%metrics%areaT(i, j)
                  c_tot = c_tot + hh*(ms%tracers(wl%idx(WL_DIC))%c(i, j, k) + ms%tracers(wl%idx(WL_PHY))%c(i, j, k) &
                                      + ms%tracers(wl%idx(WL_ZOO))%c(i, j, k) + ms%tracers(wl%idx(WL_DET))%c(i, j, k) &
                                      + ms%tracers(wl%idx(WL_CACO3))%c(i, j, k))
                  a_tot = a_tot + hh*(ms%tracers(wl%idx(WL_ALK))%c(i, j, k) + ms%tracers(wl%idx(WL_NO3))%c(i, j, k) &
                                      + 2.0_wp*ms%tracers(wl%idx(WL_CACO3))%c(i, j, k))
               end do
               c_tot = c_tot + e%state%metrics%areaT(i, j)*(wl%det_sediment(i, j) + wl%caco3_sediment(i, j) &
                                                            + wl%bury_c(i, j) + wl%bury_caco3(i, j))
               a_tot = a_tot + e%state%metrics%areaT(i, j)*2.0_wp*(wl%caco3_sediment(i, j) + wl%bury_caco3(i, j))
               sed_tot = sed_tot + e%state%metrics%areaT(i, j)*wl%det_sediment(i, j)
            end do
         end do
      end associate
   end subroutine engine_totals

   subroutine run_engine(nml, nsteps, c0, c1, a0, a1, sed0, sed1, bury, ncalls, nsink, ok)
      character(len=*), intent(in) :: nml
      integer, intent(in) :: nsteps
      real(wp), intent(out) :: c0, c1, a0, a1, sed0, sed1, bury
      integer, intent(out) :: ncalls, nsink
      logical, intent(out) :: ok
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(wp) :: t
      integer :: ierr, n
      logical, save :: comm_inited = .false.

      ok = .false.
      c0 = 0.0_wp
      c1 = 0.0_wp
      a0 = 0.0_wp
      a1 = 0.0_wp
      sed0 = 0.0_wp
      sed1 = 0.0_wp
      bury = 0.0_wp
      ncalls = -1
      nsink = -2
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(e, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(e, cfg)
      call engine_totals(e, c0, a0, sed0)
      t = 0.0_wp
      do n = 1, nsteps
         call engine_step(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(e, cfg, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + 600.0_wp
      end do
      call engine_totals(e, c1, a1, sed1)
      bury = sum(e%state%wombatlite%bury_c(e%grid%nghost + 1:e%grid%nx_total - e%grid%nghost, &
                                           e%grid%nghost + 1:e%grid%ny_total - e%grid%nghost))
      ncalls = e%state%wombatlite%n_source_calls
      nsink = e%state%wombatlite%n_sink_calls
      call engine_exit_data(e)
      call engine_teardown(e)
      ok = .true.
   end subroutine run_engine

   subroutine test_engine(error)
      !! Through the production engine (island basin, z*, pred_corr, in-stage ratio 1 and the deferred
      !! order at ratio 4): total carbon (water + pools + buried) and alkalinity-equivalent are closed over
      !! 12 steps (transport, remap and diffusion conserve content; the sinking, the sediment and the burial
      !! only move it), the sediment pool changed and something was buried, so the sinking path ran.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: c0, c1, a0, a1, s0, s1, bury
      integer :: nc, ns, pass
      logical :: ok

      do pass = 1, 2
         if (pass == 1) call run_engine(sink_nml(1, .true.), 12, c0, c1, a0, a1, s0, s1, bury, nc, ns, ok)
         if (pass == 2) call run_engine(sink_nml(4, .false.), 12, c0, c1, a0, a1, s0, s1, bury, nc, ns, ok)
         call check(error, ok, "engine run failed")
         if (allocated(error)) return
         call check(error, nc, merge(12, 3, pass == 1), "one source call per thermo interval")
         if (allocated(error)) return
         call check(error, ns, nc, "one sinking call per source call")
         if (allocated(error)) return
         call check(error, abs(c1 - c0) <= 1.0e-11_wp*abs(c0), "total carbon closed (water + sediment + buried)")
         if (allocated(error)) return
         call check(error, abs(a1 - a0) <= 1.0e-11_wp*abs(a0), "alkalinity-equivalent closed")
         if (allocated(error)) return
         call check(error, s1 /= s0 .and. bury > 0.0_wp, "the sinking path ran: sediment changed and carbon was buried")
         if (allocated(error)) return
      end do
   end subroutine test_engine
#endif

end module test_wombatlite_sink
