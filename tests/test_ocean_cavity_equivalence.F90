!! THE CAVITY EQUIVALENCE GATE: a flat ice lid is indistinguishable from
!! a shallower ocean — unloaded (P5.1) and loaded (P5.2).
module test_ocean_cavity_equivalence
   !! A uniform draft `d` over a flat bed `b` must evolve like a cavity-free ocean over bed `b-d`:
   !! the datum gives `bt_H_ref = b-d`, `sum(h_layer) = b-d` and `bt_eta = 0`. The paired cases
   !! differ only in bed depth and cavity settings; at `t=0` their prognostics are bitwise
   !! identical.
   !!
   !! FV_MOM6's pressure stack depends on absolute `z`: the surface condition `pa(nz+1) =
   !! rho_ref*GRAVITY*eta_geo`, with `eta_geo = -b + sum(h)`, adds a constant `C = rho_ref*g*draft`
   !! (about 5.08e6 Pa). It cancels from pressure gradients in exact arithmetic, not in rounding.
   !! P5.1 and P5.2 assert derived round-off bounds (`bound_accel`, `bound_accel_loaded`). The
   !! `[ocean.pgf] p_top_in_bc` load removes the offset, leaving the anomaly scale `PA_ANOM` (about
   !! 5 Pa); a uniform draft does not need it, since its load has no gradient. The EOS reference
   !! pressure is scalar, `in_eos` is off, z-level T/S overlays are refused under a cavity, and the
   !! remaining forcing, Coriolis and metrics depend on horizontal position only.
   !!
   !! An initial zonal jet (`U_SEED`) keeps the comparison non-vacuous. Loaded thickness and SSH can
   !! differ by an ulp under FMA rounding, so the tests allow `thickness_floor` and `eta_floor` and
   !! include the gravity-wave response in `gw_response`. Seam tests check zero and live
   !! surface-pressure seams; the API test refuses a bathymetry change under an active cavity.
   use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double, c_null_ptr, c_f_pointer
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, GRAVITY
   use rdb_ocean_api, only: rdb_ocean_create_from_string, rdb_ocean_step, &
                            rdb_ocean_destroy, rdb_ocean_refresh_host, &
                            rdb_ocean_get_h_layer_ptr, rdb_ocean_get_u_face_x_layer_ptr, &
                            rdb_ocean_get_v_face_y_layer_ptr, rdb_ocean_get_bt_eta_ptr, &
                            rdb_ocean_set_bathymetry, rdb_ocean_set_u, &
                            rdb_ocean_get_grid_info
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   implicit none
   private

   public :: collect_ocean_cavity_equivalence_tests

   character(len=*), parameter :: LID_CAVITY = &
                                  "enable = true"//new_line("a")//'draft_config = "flat"'//new_line("a")// &
                                  "draft_depth = 500.0"
      !! The cavity group body of the full-domain flat lid, one key per line.
   real(wp), parameter :: BED = 1000.0_wp
      !! Bed depth of the CAVITY run (m).
   real(wp), parameter :: DRAFT = 500.0_wp
      !! Uniform ice draft (m).  The shallow twin's bed is `BED - DRAFT`.
   real(wp), parameter :: DX = 4000.0_wp
   integer, parameter :: N_STEPS = 6
   real(wp), parameter :: DT = 300.0_wp
   real(wp), parameter :: ALPHA_T = 1.7e-4_wp
      !! `[ocean.ic] alpha_T` at its default (kg/m^3 per degC) — the
      !! config below does not set it.
   real(wp), parameter :: T_HALF_RANGE = 6.0_wp
      !! Largest `|T - T_ref|` in the IC: T runs 4..12 degC about the
      !! default `T_ref = 10`.  S is uniform at `S_ref`, so the density
      !! anomaly is thermal only.
   real(wp), parameter :: U_SEED = 1.0e-3_wp
      !! Amplitude of the INITIAL zonal jet (m/s) both runs are seeded with; the `1 - cos` profile
      !! peaks at `2*U_SEED`.
      !!
      !! Not a wind stress: P2c masks every atmospheric forcing term with `1 - cover_frac`, and a
      !! flat lid covers the whole domain, so the cavity run would feel no wind while its shallow
      !! twin felt the full stress, comparing two different experiments. An initial velocity is a
      !! prognostic, not a forcing, so no cover mask touches it. It is written through
      !! `rdb_ocean_set_u` with the same array in both runs, and excites the same baroclinic
      !! pressure stack.
   real(wp), parameter :: P_SURF_SEAM = 2000.0_wp
      !! Atmospheric load (Pa) for the seam cases — ~20 hPa, i.e. a
      !! 0.197 m inverse-barometer elevation.  Small enough that the
      !! 5.08e6 Pa ice load would stand out by 2500x in `eta_ib` if it
      !! ever leaked onto the seam.

   ! Reference density of record for this config (`[ocean.ic] rho_0`
   ! default), i.e. the `rho_ref` the FV_MOM6 stack is an anomaly about.
   real(wp), parameter :: RHO_REF = 1035.0_wp

   real(wp), parameter :: PA_ANOM = (ALPHA_T*T_HALF_RANGE)*GRAVITY*(BED - DRAFT)
      !! Bound on `|pa|` once the load is cancelled at `pa(nz+1)`: the
      !! density anomaly integrated over the water column, ~5 Pa — the
      !! anomaly scale the FV_MOM6 stack is SUPPOSED to live on, against
      !! the 5.08e6 Pa the unloaded run carries.

contains

   subroutine collect_ocean_cavity_equivalence_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("cavity_flat_lid_seed_bit_identical", test_seed_identical), &
                  new_unittest("cavity_flat_lid_equivalence", test_flat_lid_equivalence), &
                  new_unittest("cavity_flat_lid_equivalence_loaded", &
                               test_flat_lid_equivalence_loaded), &
                  new_unittest("cavity_seam_zero_p_surf_inert", test_seam_zero_p_surf_inert), &
                  new_unittest("cavity_seam_matches_cavity_free", &
                               test_seam_matches_cavity_free), &
                  new_unittest("cavity_api_bathymetry_swap_refused", test_api_bathy_refused) &
                  ]
   end subroutine collect_ocean_cavity_equivalence_tests

   function case_nml(max_depth, cavity, loaded, psurf) result(nml)
      !! The two runs differ in EXACTLY two lines: the bed depth and the
      !! cavity group.  Everything else — grid, layers, dt, stratification,
      !! wind, PGF form, vcoord, the PINNED `n_inner` — is shared text.
      !!
      !! `n_inner` is pinned rather than auto-derived on purpose:
      !! `auto_n_inner` takes its gravity-wave speed from `max(b)`, the
      !! BED, so the two runs would otherwise choose different substep
      !! counts (99 m/s over 1000 m vs 70 m/s over 500 m) and there would
      !! be nothing to compare.  That conservatism is deliberate and
      !! documented at the latch; here it simply must not be in the way.
      real(wp), intent(in) :: max_depth
      character(len=*), intent(in) :: cavity
      logical, intent(in), optional :: loaded
         !! `[ocean.pgf] p_top_in_bc` — the P5.2 load in the FV_MOM6
         !! `pa(nz+1)` surface BC.  Default `.false.` = the P5.1
         !! datum-only run this suite was written for.  A UNIFORM draft
         !! is the one cavity configuration that does not REQUIRE it (a
         !! load with no gradient is provably inert in the top BC), which
         !! is exactly why both variants are expressible here.
      real(wp), intent(in), optional :: psurf
         !! When present: `[ocean.psurf] enable` + the PR-12 component
         !! set, with `p_surf_const` set to this value (Pa), so the
         !! `eta_ib = -p_surf/(rho0 g_bt)` seam is LIVE.  Absent ⇒ no
         !! psurf group at all and no seam.
      character(len=:), allocatable :: nml
      character(len=32) :: depth_s, psurf_s
      character(len=:), allocatable :: pgf_l
      logical :: want_psurf

      pgf_l = "[ocean.pgf]"//new_line("a")//'form = "fv_mom6"'//new_line("a")
      if (present(loaded)) then
         if (loaded) pgf_l = pgf_l//"p_top_in_bc = true"//new_line("a")
      end if
      want_psurf = present(psurf)
      psurf_s = "0.0"
      if (want_psurf) write (psurf_s, '(ES16.8)') psurf

      write (depth_s, '(F12.2)') max_depth
      nml = "[sim]"//new_line("a")// &
            'sim_type = "ocean"'//new_line("a")// &
            "[grid]"//new_line("a")// &
            "nx = 12"//new_line("a")// &
            "ny = 10"//new_line("a")// &
            "nghost = 2"//new_line("a")// &
            "dx = 4000.0"//new_line("a")// &
            "dy = 4000.0"//new_line("a")// &
            "[nonhydrostatic]"//new_line("a")// &
            "nz_layers = 6"//new_line("a")// &
            "[time]"//new_line("a")// &
            "t_end = 100000.0"//new_line("a")// &
            "dt_fixed = 300.0"//new_line("a")// &
            ! No wind: under a full-domain lid the P2c cover mask zeroes
            ! it in the cavity run and not in the twin, which would make
            ! the two runs different experiments.  The stirrer is the
            ! `U_SEED` initial jet `run_case` writes into both — see
            ! that parameter's docstring.
            "[ocean.topo]"//new_line("a")// &
            "max_depth = "//trim(adjustl(depth_s))//new_line("a")// &
            "[physics]"//new_line("a")// &
            "coriolis_f = 1.0e-4"//new_line("a")// &
            ! Stratified: T from 4 degC at the bed to 12 degC at the
            ! surface, so every layer carries a different density and the
            ! baroclinic pressure gradient is live.
            "[tracer]"//new_line("a")// &
            "initial_salinity = 35.0"//new_line("a")// &
            "T_init_bottom = 4.0"//new_line("a")// &
            "T_init_surface = 12.0"//new_line("a")// &
            pgf_l// &
            "[vcoord]"//new_line("a")// &
            'vcoord_type = "sigma"'//new_line("a")// &
            "[ocean.bt]"//new_line("a")// &
            'split_scheme = "pred_corr"'//new_line("a")// &
            "auto_n_inner = false"//new_line("a")// &
            "n_inner = 12"//new_line("a")// &
            "[ocean.diag]"//new_line("a")// &
            "enabled = false"//new_line("a")// &
            "[output]"//new_line("a")// &
            "output_to_file = false"//new_line("a")
      if (want_psurf) then
         nml = nml//"[ocean.forcing]"//new_line("a")// &
               "enable_components = true"//new_line("a")// &
               "[ocean.psurf]"//new_line("a")// &
               "enable = true"//new_line("a")// &
               "p_surf_const = "//trim(adjustl(psurf_s))//new_line("a")
      end if
      if (len_trim(cavity) > 0) then
         nml = nml//"[ocean.cavity_dyn]"//new_line("a")//cavity//new_line("a")
      end if
   end function case_nml

   subroutine run_case(max_depth, cavity, n_steps, h, u, v, eta, ok, loaded, psurf)
      !! Create an ocean from the config, step it, and snapshot the
      !! prognostics into caller-owned arrays.  The handle is destroyed
      !! before returning: the API holds ONE live ocean at a time, so the
      !! two runs are sequential and each reads its own snapshot back.
      !!
      !! Every read goes through `rdb_ocean_refresh_host` first — the D<->H
      !! contract.  A getter alone never triggers a device->host copy, so
      !! skipping it would compare stale host memory on the GPU build and
      !! could pass for the wrong reason.
      real(wp), intent(in) :: max_depth
      character(len=*), intent(in) :: cavity
      integer, intent(in) :: n_steps
      real(wp), allocatable, intent(out) :: h(:, :, :), u(:, :, :), v(:, :, :)
      real(wp), allocatable, intent(out) :: eta(:, :)
      logical, intent(out) :: ok
      logical, intent(in), optional :: loaded
      real(wp), intent(in), optional :: psurf

      type(c_ptr) :: handle, ptr
      integer(c_int) :: status, nx, ny, nz, gen
      real(wp), pointer :: f3(:, :, :), f2(:, :)
      character(len=:), allocatable :: nml

      ok = .false.
      handle = c_null_ptr
      if (present(psurf)) then
         nml = case_nml(max_depth, cavity, loaded=loaded, psurf=psurf)
      else
         nml = case_nml(max_depth, cavity, loaded=loaded)
      end if
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      if (status /= OCEAN_STATUS_OK) return

      ! The stirrer: an identical initial zonal jet in BOTH runs, written
      ! through the API (which narrow-pushes it to the device, so this is
      ! correct on the GPU build too).  See `U_SEED`.
      status = seed_initial_jet(handle)
      if (status /= OCEAN_STATUS_OK) then
         status = rdb_ocean_destroy(handle)
         return
      end if

      if (n_steps > 0) then
         status = rdb_ocean_step(handle, int(n_steps, c_int))
         if (status /= OCEAN_STATUS_OK) then
            status = rdb_ocean_destroy(handle)
            return
         end if
      end if

      status = rdb_ocean_refresh_host(handle)
      if (status /= OCEAN_STATUS_OK) then
         status = rdb_ocean_destroy(handle)
         return
      end if

      status = rdb_ocean_get_h_layer_ptr(handle, ptr, nx, ny, nz, gen)
      if (status /= OCEAN_STATUS_OK) then
         status = rdb_ocean_destroy(handle)
         return
      end if
      call c_f_pointer(ptr, f3, [int(nx), int(ny), int(nz)])
      allocate (h(nx, ny, nz))
      h = f3

      status = rdb_ocean_get_u_face_x_layer_ptr(handle, ptr, nx, ny, nz, gen)
      call c_f_pointer(ptr, f3, [int(nx), int(ny), int(nz)])
      allocate (u(nx, ny, nz))
      u = f3

      status = rdb_ocean_get_v_face_y_layer_ptr(handle, ptr, nx, ny, nz, gen)
      call c_f_pointer(ptr, f3, [int(nx), int(ny), int(nz)])
      allocate (v(nx, ny, nz))
      v = f3

      status = rdb_ocean_get_bt_eta_ptr(handle, ptr, nx, ny, gen)
      call c_f_pointer(ptr, f2, [int(nx), int(ny)])
      allocate (eta(nx, ny))
      eta = f2

      status = rdb_ocean_destroy(handle)
      ok = (status == OCEAN_STATUS_OK)
   end subroutine run_case

   function seed_initial_jet(handle) result(status)
      !! Write the `U_SEED` initial zonal jet into `u_face_x_layer` over the physical interior,
      !! depth-uniform and meridionally shaped:
      !!
      !!     u(i, j, k) = U_SEED * (1 - cos(2*pi*(j_phys - 0.5)/ny_phys))
      !!
      !! The profile depends only on the PHYSICAL index, so the cavity run and its shallow twin get
      !! bit-identical arrays (`cavity_flat_lid_seed_bit_identical`). `rdb_ocean_set_u` pushes the
      !! seed to the device under `mem:separate`; it does NOT re-derive `hu_face_x_layer`, which the
      !! first step recomputes.
      type(c_ptr), intent(in) :: handle
      integer(c_int) :: status
      integer(c_int) :: nx_p, ny_p, nz_p, ng
      real(c_double), allocatable :: ubuf(:, :, :)
      real(wp), parameter :: TWO_PI = 8.0_wp*atan(1.0_wp)
      integer :: i, j, k

      status = rdb_ocean_get_grid_info(handle, nx_p, ny_p, nz_p, ng)
      if (status /= OCEAN_STATUS_OK) return

      allocate (ubuf(nx_p + 1, ny_p, nz_p))
      do k = 1, nz_p
         do j = 1, ny_p
            do i = 1, nx_p + 1
               ubuf(i, j, k) = U_SEED* &
                               (1.0_wp - cos(TWO_PI*(real(j, wp) - 0.5_wp)/real(ny_p, wp)))
            end do
         end do
      end do
      status = rdb_ocean_set_u(handle, ubuf, nx_p, ny_p, nz_p)
   end function seed_initial_jet

   pure function bound_accel_from(dp_scale) result(tol_u)
      !! Velocity-difference bound from a PRESSURE-difference scale. A `dp_scale` (Pa) discrepancy
      !! between the two runs' pressure stacks becomes an acceleration `~ dp_scale/(rho_0*dx)` in
      !! the Pass-3 face force (a `pa*h` difference over `(h_L+h_R)`), which integrates over
      !! `N_STEPS` steps of `DT` to `dp_scale*DT*N_STEPS/(rho_0*dx)`. The factor 64 covers the
      !! roundings per pass (three passes, barotropic substeps, ALE remap) and mild step-to-step
      !! amplification. It is the same in both variants, so the two bounds differ only by their
      !! physics.
      real(wp), intent(in) :: dp_scale
      real(wp) :: tol_u
      tol_u = 64.0_wp*dp_scale*DT*real(N_STEPS, wp)/(RHO_REF*DX)
   end function bound_accel_from

   pure function bound_accel() result(tol_u)
      !! UNLOADED variant.  The two `pa` stacks are offset by the constant
      !! `C = rho_ref*g*DRAFT ~ 5e6 Pa`, so every `pa` entry in the cavity
      !! run carries an absolute rounding of order `C*eps` that the
      !! shallow run's `O(1e4 Pa)` stack does not.
      real(wp) :: tol_u
      tol_u = bound_accel_from((RHO_REF*GRAVITY*DRAFT)*epsilon(1.0_wp))
   end function bound_accel

   pure function bound_accel_loaded() result(tol_u)
      !! LOADED variant. `p_top = p_ice_ref` cancels `C` in `pa(nz+1)`, so the `C*eps` term is
      !! gone and only the density-anomaly stack remains, bounded by
      !!
      !!     |pa| <= (ALPHA_T * T_HALF_RANGE) * GRAVITY * (BED - DRAFT)
      !!
      !! `ALPHA_T` is the `[ocean.ic]` linear-EOS coefficient at its default; `T_HALF_RANGE` is the
      !! largest `|T - T_ref|` of the 4..12 degC profile. Salinity is uniform. This bound is about
      !! six decades tighter than the unloaded one (`PA_ANOM` ~ 5 Pa against `C`).
      real(wp) :: tol_u
      tol_u = bound_accel_from(epsilon(1.0_wp)*PA_ANOM)
   end function bound_accel_loaded

   pure function thickness_floor(h_max) result(tol)
      !! The smallest `dh` bound the pair can represent: ONE ulp of the
      !! thickest layer per step.  Each step rounds `h` once in the
      !! continuity update (and once in the remap), and when two runs'
      !! exact results sit on either side of a rounding boundary they come
      !! out one ulp apart (module header).  Neighbours cannot amplify a
      !! flip: a one-ulp `h` difference moves the flux divergence by
      !! `u*DT*spacing(h)/DX ~ 2e-18 m`, far below an ulp.  So the per-step
      !! flips add up, and `N_STEPS` of them bound the window.  (Measured:
      !! 2 ulp at step 6 under `-march=x86-64-v3`.)
      real(wp), intent(in) :: h_max
      real(wp) :: tol
      tol = real(N_STEPS, wp)*spacing(h_max)
   end function thickness_floor

   pure function eta_floor() result(tol)
      !! The `eta` twin of `thickness_floor`.  `bt_eta` is reconciled from
      !! column totals and interface stacks whose magnitude reaches `BED`,
      !! the deeper of the two runs' z bookkeeping, so one rounding flip
      !! costs `spacing(BED)`, not an ulp of `eta` itself.  (Measured: 2 ulp
      !! of 1000 m at step 6.)
      real(wp) :: tol
      tol = real(N_STEPS, wp)*spacing(BED)
   end function eta_floor

   pure function gw_response(d_col) result(tol_u)
      !! Velocity the pair may acquire from a column-thickness discrepancy `d_col` (m). In the
      !! linear shallow-water limit a surface-height difference becomes a barotropic velocity
      !! `c*d_col/H = sqrt(g/H)*d_col`, with `H` the SHALLOW twin's column (`BED - DRAFT`), since a
      !! smaller `H` gives the larger response. `d_col` is the end-of-window `max(dh, deta)`: once a
      !! flip has happened nothing restores bit-identity, so the largest value in the window is
      !! used. It is asserted under `thickness_floor`/`eta_floor` before use, so it is capped a
      !! priori, and it is exactly zero when the thicknesses agree bit for bit.
      real(wp), intent(in) :: d_col
      real(wp) :: tol_u
      tol_u = sqrt(GRAVITY/(BED - DRAFT))*d_col
   end function gw_response

   subroutine test_seed_identical(error)
      !! At `t = 0` the two runs are BIT-for-bit identical — the datum
      !! absorption is exact arithmetic, not an approximation.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: h_a(:, :, :), u_a(:, :, :), v_a(:, :, :), eta_a(:, :)
      real(wp), allocatable :: h_b(:, :, :), u_b(:, :, :), v_b(:, :, :), eta_b(:, :)
      logical :: ok_a, ok_b

      call run_case(BED, LID_CAVITY, 0, h_a, u_a, v_a, eta_a, ok_a)
      call check(error, ok_a, "the cavity run must create")
      if (allocated(error)) return
      call run_case(BED - DRAFT, "", 0, h_b, u_b, v_b, eta_b, ok_b)
      call check(error, ok_b, "the shallow twin must create")
      if (allocated(error)) return

      call check(error, all(h_a == h_b), &
                 "h_layer under a 500 m lid over a 1000 m bed must be BIT-identical "// &
                 "to a 500 m ocean at t = 0")
      if (allocated(error)) return
      call check(error, all(eta_a == eta_b), &
                 "bt_eta must be BIT-identical at t = 0 (both exactly zero: the "// &
                 "datum absorbed the draft)")
      if (allocated(error)) return
      call check(error, all(eta_a == 0.0_wp), &
                 "bt_eta must be exactly zero under the lid — the free surface is "// &
                 "measured from the LOADED equilibrium, not from z = 0")
      if (allocated(error)) return
      call check(error, all(u_a == u_b) .and. all(v_a == v_b), &
                 "the velocity seeds must be BIT-identical at t = 0")
   end subroutine test_seed_identical

   subroutine test_flat_lid_equivalence(error)
      !! The gate itself: several steps of the full `pred_corr` split
      !! solver, stratified and wind-driven, and the two runs stay
      !! together to the round-off bound above.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: h_a(:, :, :), u_a(:, :, :), v_a(:, :, :), eta_a(:, :)
      real(wp), allocatable :: h_b(:, :, :), u_b(:, :, :), v_b(:, :, :), eta_b(:, :)
      logical :: ok_a, ok_b
      real(wp) :: du, dv, dh, deta, tol_u, tol_h, tol_eta, signal

      call run_case(BED, LID_CAVITY, N_STEPS, h_a, u_a, v_a, eta_a, ok_a)
      call check(error, ok_a, "the cavity run must step")
      if (allocated(error)) return
      call run_case(BED - DRAFT, "", N_STEPS, h_b, u_b, v_b, eta_b, ok_b)
      call check(error, ok_b, "the shallow twin must step")
      if (allocated(error)) return

      call check(error, all(ieee_is_finite(u_a)) .and. all(ieee_is_finite(h_a)), &
                 "the cavity run must stay finite")
      if (allocated(error)) return

      du = maxval(abs(u_a - u_b))
      dv = maxval(abs(v_a - v_b))
      dh = maxval(abs(h_a - h_b))
      deta = maxval(abs(eta_a - eta_b))
      ! A thickness difference is a velocity difference integrated by the
      ! continuity divergence: `dh ~ du*(dt*N)*H/dx` -- but never below
      ! what `h`/`eta` can represent (`thickness_floor`, `eta_floor`).
      tol_h = max(bound_accel()*DT*real(N_STEPS, wp)*BED/DX, &
                  thickness_floor(maxval(abs(h_b))))
      tol_eta = max(bound_accel()*DT*real(N_STEPS, wp)*BED/DX, eta_floor())
      tol_u = bound_accel() + gw_response(max(dh, deta))

      ! NON-VACUITY FIRST: if the ocean never moved, everything below is
      ! 0 == 0 and the gate is worthless.
      signal = maxval(abs(u_a))
      call check(error, signal > 1.0e4_wp*tol_u, &
                 "the seeded jet must keep the flow decades above the bound, else "// &
                 "the equivalence gate is vacuous")
      if (allocated(error)) return

      ! Thickness first: `tol_u` spends `max(dh, deta)`, so it is only a
      ! bound once those are known to sit under their own.
      call check(error, dh <= tol_h, "h_layer must match the shallow twin")
      if (allocated(error)) return
      call check(error, deta <= tol_eta, "bt_eta must match the shallow twin")
      if (allocated(error)) return
      call check(error, du <= tol_u, "u_face_x_layer must match the shallow twin to "// &
                 "the pa-offset round-off bound")
      if (allocated(error)) return
      call check(error, dv <= tol_u, "v_face_y_layer must match the shallow twin")
   end subroutine test_flat_lid_equivalence

   subroutine test_flat_lid_equivalence_loaded(error)
      !! P5.2: the SAME pair with the load wired through
      !! `[ocean.pgf] p_top_in_bc`, so `pa(nz+1) = rho_ref*g*eta_geo +
      !! p_ice_ref` cancels the `C = rho_ref*g*DRAFT ~ 5.08e6 Pa` offset
      !! at the top of the stack instead of carrying it through every
      !! entry.  The `dp_scale` the bound is built from loses that term
      !! and keeps only the irreducible one (the two runs stack their
      !! interfaces from different beds) — see `bound_accel_loaded`.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: h_a(:, :, :), u_a(:, :, :), v_a(:, :, :), eta_a(:, :)
      real(wp), allocatable :: h_b(:, :, :), u_b(:, :, :), v_b(:, :, :), eta_b(:, :)
      logical :: ok_a, ok_b
      real(wp) :: du, dv, dh, deta, tol_u, tol_h, tol_eta, signal

      call run_case(BED, LID_CAVITY, N_STEPS, h_a, u_a, v_a, eta_a, ok_a, loaded=.true.)
      call check(error, ok_a, "the LOADED cavity run must step")
      if (allocated(error)) return
      call run_case(BED - DRAFT, "", N_STEPS, h_b, u_b, v_b, eta_b, ok_b, loaded=.true.)
      call check(error, ok_b, "the shallow twin must step")
      if (allocated(error)) return

      call check(error, all(ieee_is_finite(u_a)) .and. all(ieee_is_finite(h_a)), &
                 "the loaded cavity run must stay finite")
      if (allocated(error)) return

      du = maxval(abs(u_a - u_b))
      dv = maxval(abs(v_a - v_b))
      dh = maxval(abs(h_a - h_b))
      deta = maxval(abs(eta_a - eta_b))
      ! `dh ~ du*(dt*N)*H/dx` is below `spacing(h)` for the 83 m layers, so on its own it would
      ! demand bit-identical thickness. That is not a claim rounding can make (module header), so
      ! floor it.
      !
      ! The COLUMN-thickness and eta bounds keep one term of the unloaded size: `pa(nz+1) =
      ! rho_ref*g*eta_geo + p_top` cancels `C` between two products that each round at `eps*C`, and
      ! the residue is the same in every layer. The MOM6 split (`[ocean.bt] bc_pgf_forcing`,
      ! default) forces the barotropic substep with the depth mean of the full layer PGF, so this
      ! residue reaches `eta`; the legacy split discarded it. A few ulp of `dh` is therefore
      ! expected, and the floor admits it.
      tol_h = max(bound_accel_loaded()*DT*real(N_STEPS, wp)*BED/DX, &
                  bound_accel()*DT*real(N_STEPS, wp)*BED/DX, &
                  thickness_floor(maxval(abs(h_b))))
      tol_eta = max(bound_accel_loaded()*DT*real(N_STEPS, wp)*BED/DX, &
                    bound_accel()*DT*real(N_STEPS, wp)*BED/DX, eta_floor())
      tol_u = bound_accel_loaded() + gw_response(max(dh, deta))

      signal = maxval(abs(u_a))
      call check(error, signal > 1.0e4_wp*tol_u, &
                 "the seeded jet must keep the flow decades above the bound, else "// &
                 "the loaded equivalence gate is vacuous")
      if (allocated(error)) return

      call check(error, dh <= tol_h, "h_layer must match the shallow twin to a "// &
                 "few ulp (one rounding flip per step)")
      if (allocated(error)) return
      call check(error, deta <= tol_eta, "bt_eta must match the shallow twin to a "// &
                 "few ulp of the z bookkeeping")
      if (allocated(error)) return
      call check(error, du <= tol_u, "u_face_x_layer must match the shallow twin to "// &
                 "the TIGHTER load-cancelled round-off bound (plus the gravity-wave "// &
                 "response to any thickness rounding flip)")
      if (allocated(error)) return
      call check(error, dv <= tol_u, "v_face_y_layer must match the shallow twin")
      if (allocated(error)) return

      ! The point of the slice: cancelling the load at the top of the
      ! stack must make the pair AGREE BETTER, not merely still agree.
      call check(error, tol_u < bound_accel(), &
                 "the loaded bound must be tighter than the unloaded one — else "// &
                 "the load bought nothing")
   end subroutine test_flat_lid_equivalence_loaded

   subroutine test_seam_zero_p_surf_inert(error)
      !! SEAM PROOF, part 1: a cavity with `p_surf = 0` sends the `eta_forcing` seam NOTHING.
      !!
      !! Run the loaded cavity twice: once with no `[ocean.psurf]` group (no seam array,
      !! `eta_forcing` absent from the barotropic substep's arguments) and once with the seam LIVE
      !! at `p_surf_const = 0`. If the static ice load had been assembled into `sf%p_surf` (the
      !! array `eta_ib = -p_surf/(rho0 g_bt)` is built from), the second run would carry a large
      !! seam elevation and could not match bit for bit. It does, because `p_ice_ref` goes to
      !! `ms%p_top` and the datum only: `eta_ib = -0/(rho0 g_bt)` is `-0.0`, and `eta - (-0.0)` is
      !! `eta` exactly under IEEE-754.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: h_a(:, :, :), u_a(:, :, :), v_a(:, :, :), eta_a(:, :)
      real(wp), allocatable :: h_b(:, :, :), u_b(:, :, :), v_b(:, :, :), eta_b(:, :)
      logical :: ok_a, ok_b
      character(len=*), parameter :: LID = LID_CAVITY

      call run_case(BED, LID, N_STEPS, h_a, u_a, v_a, eta_a, ok_a, loaded=.true.)
      call check(error, ok_a, "the seam-free cavity run must step")
      if (allocated(error)) return
      call run_case(BED, LID, N_STEPS, h_b, u_b, v_b, eta_b, ok_b, &
                    loaded=.true., psurf=0.0_wp)
      call check(error, ok_b, "the cavity run with a live zero seam must step")
      if (allocated(error)) return

      call check(error, maxval(abs(u_a)) > 1.0e-6_wp, &
                 "the wind-driven flow must be non-trivial, else the seam gate is "// &
                 "vacuous")
      if (allocated(error)) return
      call check(error, all(u_a == u_b) .and. all(v_a == v_b), &
                 "turning the eta_forcing seam ON at p_surf = 0 must be BIT-identical "// &
                 "under a cavity — the static ice load never reaches sf%p_surf")
      if (allocated(error)) return
      call check(error, all(h_a == h_b) .and. all(eta_a == eta_b), &
                 "h_layer and bt_eta must be BIT-identical too")
   end subroutine test_seam_zero_p_surf_inert

   subroutine test_seam_matches_cavity_free(error)
      !! SEAM PROOF, part 2: with `p_surf /= 0` the seam the cavity run feeds the barotropic substep
      !! is the one a cavity-free run feeds it, so the loaded pair still tracks.
      !!
      !! The bound is the OFFSET-scale `bound_accel`, not the tighter `bound_accel_loaded`. That is
      !! a property of this configuration, not a concession: the cavity run forms `p_top = p_ice_ref
      !! + sf%p_surf`, and the small addend inherits the large one's ulp (one rounding at
      !! `eps*rho_ref*g*DRAFT`, the `dp_scale` the unloaded bound is built from). The cavity-free
      !! twin adds `0 + p_surf` exactly and pays nothing.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: h_a(:, :, :), u_a(:, :, :), v_a(:, :, :), eta_a(:, :)
      real(wp), allocatable :: h_b(:, :, :), u_b(:, :, :), v_b(:, :, :), eta_b(:, :)
      logical :: ok_a, ok_b
      real(wp) :: du, tol_u

      call run_case(BED, LID_CAVITY, N_STEPS, h_a, u_a, v_a, eta_a, ok_a, &
                    loaded=.true., psurf=P_SURF_SEAM)
      call check(error, ok_a, "the loaded cavity run with a live seam must step")
      if (allocated(error)) return
      call run_case(BED - DRAFT, "", N_STEPS, h_b, u_b, v_b, eta_b, ok_b, &
                    loaded=.true., psurf=P_SURF_SEAM)
      call check(error, ok_b, "the shallow twin with the same seam must step")
      if (allocated(error)) return

      du = maxval(abs(u_a - u_b))
      tol_u = bound_accel()
      call check(error, maxval(abs(u_a)) > 1.0e4_wp*tol_u, &
                 "the flow must be decades above the bound, else the seam gate is "// &
                 "vacuous")
      if (allocated(error)) return
      call check(error, du <= tol_u, &
                 "with the SAME p_surf the cavity run and the cavity-free twin must "// &
                 "still agree to the load-cancelled bound — i.e. the cavity put "// &
                 "nothing of its own on the eta_ib seam")
   end subroutine test_seam_matches_cavity_free

   subroutine test_api_bathy_refused(error)
      !! The one API entry point that could silently destroy the datum:
      !! `rdb_ocean_set_bathymetry` re-derives `bt_H_ref = b`, which under
      !! a cavity drops the ice load out of the reference depth — and even
      !! re-deriving it correctly would not be enough, because a new bed
      !! changes which columns GROUND and this call does not rebuild the
      !! wet mask.  It must refuse, and it must still work without a
      !! cavity (else the test proves only that the call is broken).
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      integer(c_int) :: status
      character(len=:), allocatable :: nml
      real(c_double) :: b_new(12, 10)

      b_new = 900.0_c_double

      nml = case_nml(BED, LID_CAVITY)
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, "the cavity run must create")
      if (allocated(error)) return
      status = rdb_ocean_set_bathymetry(handle, b_new, 12_c_int, 10_c_int)
      call check(error, status /= OCEAN_STATUS_OK, &
                 "a mid-run bathymetry swap must be REFUSED under a cavity — it "// &
                 "would silently reset bt_H_ref to the bed")
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return

      nml = case_nml(BED - DRAFT, "")
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, "the cavity-free run must create")
      if (allocated(error)) return
      status = rdb_ocean_set_bathymetry(handle, b_new, 12_c_int, 10_c_int)
      call check(error, status == OCEAN_STATUS_OK, &
                 "without a cavity the same call must still be accepted")
      status = rdb_ocean_destroy(handle)
   end subroutine test_api_bathy_refused

end module test_ocean_cavity_equivalence
