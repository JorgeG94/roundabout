!! ROTATING CLOSED-BASIN NON-GROWTH: the barotropic Coriolis-reference gate for the
!! `pred_corr` outer split scheme.
!!
!! The split-explicit driver hands the barotropic substep a frozen forcing `F_bt_u/v`
!! holding the depth mean of the slow Coriolis-advection tendency; the substep then
!! integrates its own live `(ζ+f)·v − ∇KE`. `subtract_fast_cor_ref` removes the double
!! count with a reference evaluated at `bt_work%cor_ref_u/v` (MOM6 `Cor_ref_u`).
!!
!! The reference must be the depth mean of the layer velocity the slow tendency used:
!! `ssp_rk2` uses `u^n`; `pred_corr` uses `u_av/v_av`. Using `u^n` under `pred_corr`
!! leaves `f × (v̄_av − v̄^n)` as a near-constant forcing on every substep, which pumps
!! the gravest Poincaré seiche exponentially (growth ∝ dt, rising with substep count).
!!
!! The property is energetic: the basin is closed, unforced, undamped, inviscid and
!! uniform-density, so `KE + PE` is conserved and any sustained gain is the integrator.
!! `ssp_rk2` runs first as a control: both sides sit on `u^n` and cancel, which proves
!! the bar is achievable on this case.
!!
!! `energy_form_masked_walls_no_growth` runs the same basin with the production wall
!! convention (`mask_wall_velocity`) under `sadourny_energy` and `sadourny_hk`, from a jet
!! unmasked at the wall faces. A stale wall `u_av` fed the fast-loop reference but not the
!! transport forms, forcing the wall-adjacent rows. `mask_time_mean_velocities` on the
!! `pred_corr` step-0 seed fixes it.
module test_ocean_cor_ref_seiche
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_continuity, only: continuity_t
   use rdb_coriolis_adv, only: coriolis_adv_t, PV_VARIANT_SADOURNY_ENERGY, &
                               PV_VARIANT_SADOURNY_HK
   use rdb_eos, only: eos_t
   use rdb_ocean_pressure_force, only: ocean_pressure_force_t, OPGF_VARIANT_FV_LITE
   use rdb_ocean_horizontal_viscosity, only: ocean_horizontal_viscosity_t
   use rdb_ocean_bottom_drag, only: ocean_bottom_drag_t
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_vertical_advection, only: ocean_vertical_advection_t
   use rdb_ocean_hdiff_tracer, only: ocean_hdiff_tracer_t
   use rdb_ocean_vdiff, only: ocean_vdiff_t
   use rdb_ocean_vmix, only: ocean_vmix_t
   use rdb_ocean_dyn, only: ocean_dyn_t, ocean_dyn_step_split, &
                            SPLIT_SCHEME_PRED_CORR, SPLIT_SCHEME_SSP_RK2
   use rdb_ocean_vcoord, only: ocean_vcoord_t, VCOORD_LAGRANGIAN
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private

   public :: collect_ocean_cor_ref_seiche_tests

   integer, parameter :: NGHOST = 3
   integer, parameter :: NXP = 32
   integer, parameter :: NYP = 8
   integer, parameter :: NZ = 2
   integer, parameter :: N_INNER = 24
   real(wp), parameter :: DX = 1000.0_wp
   real(wp), parameter :: H0 = 200.0_wp        !! flat total depth (m)
   real(wp), parameter :: GRAV = 9.80665_wp
   real(wp), parameter :: JET_CELLS = 8.0_wp   !! seed wavelength (grid cells)
   real(wp), parameter :: PI_L = 3.14159265358979324_wp

   ! Small seed amplitude: the reference residual is a LINEAR instability, so its growth
   ! factor does not depend on the seed, while the nonlinear cascade of an undamped jet does.
   ! A small seed buys a long clean window in which only the defect can grow. Rotation is
   ! stronger than Earth's and the outer step is long because the residual scales like
   ! `(f·dt)²` per outer step, which makes the signal decisive in ~1200 cheap steps. The
   ! substep count resolves the gravity CFL: c·dt_inner·sqrt(2)/dx = 0.78.
   real(wp), parameter :: F0 = 2.0e-4_wp       !! f-plane Coriolis (1/s)
   real(wp), parameter :: DT = 300.0_wp        !! outer step (s)
   real(wp), parameter :: V0 = 1.0e-3_wp       !! seed jet amplitude (m/s)
   integer, parameter :: N_STEPS = 1200

   real(wp), parameter :: ENERGY_GROWTH_BAR = 2.0_wp
      !! Bar for `(KE+PE)_end / (KE+PE)_0` on this case (1200 steps). The correct
      !! `pred_corr` and the `ssp_rk2` control sit well below it; the defect sits far above.
      !! Not a tuned threshold: it must never be widened, since a ratio creeping up means
      !! the residual is back.

   real(wp), parameter :: OMEGA_SEICHE = PI_L*44.2865_wp/(real(NXP, wp)*DX)
      !! Gravest seiche frequency `π·c/L` (1/s), `c = √(g·H0) = 44.29 m/s`
      !! written as a literal (an intrinsic `sqrt` in a constant
      !! expression is F2008 but not every toolchain here folds it).
   real(wp), parameter :: ENERGY_NONINCREASE_BAR = &
                          1.0_wp + 0.5_wp*OMEGA_SEICHE*DT/real(N_INNER, wp)
      !! DERIVED bar `1 + ω·dt_inner/2 = 1.027` for the masked-wall transport-form gate
      !! (the derivation of `test_ocean_zfixed_cor_ref`'s bar on this basin). `pred_corr`
      !! at `pc_be = 0.6` gives `|G|² < 1` for every slow mode. The forward-backward substep
      !! is neutral but conserves a modified energy, from which the sampled `KE+PE` departs
      !! by at most `ω·dt_inner/2`; the gravest seiche is the largest `ω` holding a finite
      !! share of the seed. The seed is linear, so no nonlinear allowance is owed.

contains

   subroutine collect_ocean_cor_ref_seiche_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("cor_ref_rotating_basin_no_growth", test_rotating_basin_no_growth), &
                  new_unittest("energy_form_masked_walls_no_growth", test_energy_form_masked_walls) &
                  ]
   end subroutine collect_ocean_cor_ref_seiche_tests

   subroutine run_basin(split_scheme, finite, energy_ratio, pv_variant, solid_walls, stale_av)
      !! Integrate `N_STEPS` outer steps of the closed f-plane basin under `split_scheme`
      !! and report `(KE+PE)_end / (KE+PE)_0`.
      !!
      !! All signal-hiding or faking terms are off: no wind, drag, viscosity, tracer
      !! diffusion, vertical mixing or thermodynamics; uniform density (PGF zero); a
      !! Lagrangian vertical coordinate (no remap). `ocean_dyn_step_split` is called
      !! without `bc`, so every edge defaults to `OBC_WALL`: a genuinely closed basin.
      integer, intent(in) :: split_scheme
      logical, intent(out) :: finite
      real(wp), intent(out) :: energy_ratio
      integer, intent(in), optional :: pv_variant
         !! Coriolis form (`PV_VARIANT_*`).  Absent ⇒ the `coriolis_adv_t`
         !! default (enstrophy), as the original case runs.
      logical, intent(in), optional :: solid_walls
         !! `.true.` ⇒ the production wall convention (`wet_u = wet_v = 0`
         !! on the wall faces).  Absent ⇒ the legacy unmasked walls, as
         !! the original case runs.
      real(wp), intent(out), optional :: stale_av
         !! max `|u_av|`, `|v_av|` over the faces with `wet = 0` after the
         !! run — the land contract says exactly zero.

      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(coriolis_adv_t) :: cor
      type(ocean_pressure_force_t) :: pgf
      type(ocean_horizontal_viscosity_t) :: hv
      type(ocean_bottom_drag_t) :: bd
      type(ocean_surface_stress_t) :: ss
      type(ocean_vertical_advection_t) :: va
      type(ocean_hdiff_tracer_t) :: hd
      type(ocean_vdiff_t) :: vd
      type(ocean_vmix_t) :: vmix
      type(eos_t) :: eos
      type(ocean_dyn_t) :: dyn
      type(ocean_vcoord_t) :: vc

      integer :: i, j, k, ig, i0, i1, j0, j1, step
      real(wp) :: x_f, vjet, energy0, energy1
      logical :: walls

      ig = NGHOST
      call grid%init(NXP, NYP, NGHOST, DX, DX)
      ms%nz_ml = NZ
      call ms%init(grid)
      call ct%init(grid, nz_ml=NZ)
      cor%f_0 = F0
      call cor%init(grid, nz_ml=NZ)
      if (present(pv_variant)) cor%pv_variant = pv_variant
      walls = .false.
      if (present(solid_walls)) walls = solid_walls
      call pgf%init(grid, nz_ml=NZ)
      pgf%variant = OPGF_VARIANT_FV_LITE
      call hv%init(grid, nz_ml=NZ)
      call bd%init(grid, nz_ml=NZ)
      call ss%init(grid, nz_ml=NZ)
      call va%init(grid, nz_ml=NZ)
      call hd%init(grid, nz_ml=NZ)
      call vd%init(grid, nz_ml=NZ)
      call vmix%init(grid, nz_ml=NZ)
      call eos%init(grid)
      call dyn%init(grid, nz_ml=NZ)
      call vc%init(grid, nz_ml=NZ)
      vc%coord_type = VCOORD_LAGRANGIAN
      dyn%split_scheme = split_scheme

      dyn%enable_thermodynamics = .false.
      vmix%use_closure = .false.
      vmix%use_kpp = .false.
      vd%K_v_tracer = 0.0_wp
      vd%K_v_momentum = 0.0_wp
      hv%nu_h = 0.0_wp
      hd%kappa_h = 0.0_wp
      bd%c_drag = 0.0_wp
      bd%r_linear = 0.0_wp
      call ss%set_wind_stress_const(0.0_wp, 0.0_wp)

      i0 = ig + 1; i1 = ig + NXP
      j0 = ig + 1; j1 = ig + NYP

      ! Flat two-layer column, uniform density, depth-uniform
      ! (barotropic) sinusoidal v-seed in x.
      do j = 1, grid%ny_total
         do i = 1, grid%nx_total
            ms%h_layer(i, j, 1) = 0.5_wp*H0
            ms%h_layer(i, j, 2) = 0.5_wp*H0
            ms%rho_layer(i, j, :) = eos%rho0
            do k = 1, NZ
               if (allocated(ms%tracers)) then
                  if (ms%idx_salinity > 0) &
                     ms%tracers(ms%idx_salinity)%c(i, j, k) = eos%S_ref
                  if (ms%idx_temperature > 0) &
                     ms%tracers(ms%idx_temperature)%c(i, j, k) = eos%T_ref
               end if
            end do
            x_f = real(i - ig, wp)
            vjet = V0*sin(2.0_wp*PI_L*x_f/JET_CELLS)
            ms%u_face_x_layer(i, j, :) = 0.0_wp
            ms%v_face_y_layer(i, j, :) = vjet
            dyn%bt_work%bt_H_ref(i, j) = H0
         end do
      end do
      ms%u_face_x_layer(grid%nx_total + 1, :, :) = 0.0_wp
      ms%v_face_y_layer(:, grid%ny_total + 1, :) = 0.0_wp

      energy0 = basin_energy(ms, i0, i1, j0, j1)

      ! The seed above is deliberately NOT masked: with `solid_walls` the
      ! wall faces carry the jet at step 0, which is what the transport-
      ! form gate needs (see the module docstring).
      call make_cartesian_metrics(metrics, grid, solid_walls=walls)
      !$omp target enter data map(to: ms)
      call ms%enter_data()
      !$omp target enter data map(to: ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call ct%enter_data(); call cor%enter_data(); call pgf%enter_data()
      call hv%enter_data(); call bd%enter_data(); call ss%enter_data()
      call va%enter_data(); call hd%enter_data()
      call vd%enter_data(); call vmix%enter_data(); call dyn%enter_data()
      call vc%enter_data()

      do step = 1, N_STEPS
         call ocean_dyn_step_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                   va, hd, vd, vmix, ms, DT, N_INNER, vcoord=vc)
      end do

      !$omp target update from(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer)
      finite = .true.
      do j = j0, j1
         do i = i0, i1
            do k = 1, NZ
               if (.not. ieee_is_finite(ms%h_layer(i, j, k))) finite = .false.
               if (.not. ieee_is_finite(ms%u_face_x_layer(i, j, k))) finite = .false.
               if (.not. ieee_is_finite(ms%v_face_y_layer(i, j, k))) finite = .false.
            end do
         end do
      end do

      if (present(stale_av)) then
         !$omp target update from(ms%u_av_layer, ms%v_av_layer)
         stale_av = 0.0_wp
         do k = 1, NZ
            stale_av = max(stale_av, maxval(abs(ms%u_av_layer(:, :, k))*(1.0_wp - metrics%wet_u)))
            stale_av = max(stale_av, maxval(abs(ms%v_av_layer(:, :, k))*(1.0_wp - metrics%wet_v)))
         end do
      end if

      energy1 = basin_energy(ms, i0, i1, j0, j1)
      if (finite .and. energy0 > 0.0_wp .and. ieee_is_finite(energy1)) then
         energy_ratio = energy1/energy0
      else
         energy_ratio = huge(1.0_wp)
      end if

      call vc%exit_data()
      call dyn%exit_data(); call vmix%exit_data(); call vd%exit_data()
      call hd%exit_data(); call va%exit_data()
      call ss%exit_data(); call bd%exit_data(); call hv%exit_data()
      call pgf%exit_data(); call cor%exit_data(); call ct%exit_data()
      !$omp target exit data map(delete: ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call ms%exit_data()
      !$omp target exit data map(delete: ms)
      call destroy_cartesian_metrics(metrics)
      call ms%destroy()
   end subroutine run_basin

   pure function basin_energy(ms, i0, i1, j0, j1) result(energy)
      !! Depth-integrated `KE + PE` over the interior, per unit area and
      !! per unit density: `Σ_k h·(u² + v²)/2 + g·η²/2`, with
      !! `η = Σ_k h − H0` (flat bottom, `bt_H_ref = H0`).  Face
      !! velocities are squared in place — a monotone energy DIAGNOSTIC,
      !! not a discretely conserved energy, which is all a non-growth
      !! assertion needs.
      type(multilayer_state_t), intent(in) :: ms
      integer, intent(in) :: i0, i1, j0, j1
      real(wp) :: energy
      integer :: i, j, k
      real(wp) :: eta, h_col

      energy = 0.0_wp
      do j = j0, j1
         do i = i0, i1
            h_col = 0.0_wp
            do k = 1, NZ
               h_col = h_col + ms%h_layer(i, j, k)
               energy = energy + 0.5_wp*ms%h_layer(i, j, k)* &
                        (ms%u_face_x_layer(i, j, k)**2 + ms%v_face_y_layer(i, j, k)**2)
            end do
            eta = h_col - H0
            energy = energy + 0.5_wp*GRAV*eta*eta
         end do
      end do
   end function basin_energy

   subroutine test_rotating_basin_no_growth(error)
      !! `ssp_rk2` control first (must itself clear the bar), then
      !! `pred_corr` on the identical configuration.
      type(error_type), allocatable, intent(out) :: error
      logical :: fin_pc, fin_rk2
      real(wp) :: ratio_pc, ratio_rk2
      character(len=320) :: msg

      call run_basin(SPLIT_SCHEME_SSP_RK2, fin_rk2, ratio_rk2)
      call check(error, fin_rk2, "ssp_rk2 rotating basin: the control went non-finite")
      if (allocated(error)) return
      write (msg, '("ssp_rk2 rotating basin control: KE+PE ratio = ", es11.3, &
            &" (the control must itself not grow, else the case is unusable)")') ratio_rk2
      call check(error, ratio_rk2 < ENERGY_GROWTH_BAR, trim(msg))
      if (allocated(error)) return

      call run_basin(SPLIT_SCHEME_PRED_CORR, fin_pc, ratio_pc)
      call check(error, fin_pc, &
                 "pred_corr rotating basin: went non-finite (the seiche blew up)")
      if (allocated(error)) return

      write (msg, '("pred_corr rotating basin: KE+PE ratio = ", es11.3, " vs ssp_rk2 ", &
            &es11.3, ". Unforced + undamped, so growth is manufactured energy;", &
            &" suspect the fast-loop Coriolis reference (set_cor_ref_velocity).")') &
         ratio_pc, ratio_rk2
      call check(error, ratio_pc < ENERGY_GROWTH_BAR, trim(msg))
   end subroutine test_rotating_basin_no_growth

   subroutine test_energy_form_masked_walls(error)
      !! `pred_corr` + the TRANSPORT Coriolis forms (`sadourny_energy`,
      !! `sadourny_hk`) on the production masked walls, from a seed that
      !! is not masked at the wall faces: `KE+PE` must stay under the
      !! derived `ENERGY_NONINCREASE_BAR`, and `u_av` must be exactly
      !! zero on every masked face (a product with `wet = 0`, not a
      !! cancellation, so exact zero is the right assertion).
      !!
      !! Fails before / passes after, measured (gfortran 15.1 Release,
      !! 1200 steps): energy 1.262E+02 → 0.892, HK 1.287E+02 → 0.892;
      !! wall `v_av` 1.0E-03 (the seed amplitude, for the whole run) → 0.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: forms(2) = [PV_VARIANT_SADOURNY_ENERGY, PV_VARIANT_SADOURNY_HK]
      character(len=15), parameter :: names(2) = ["sadourny_energy", "sadourny_hk    "]
      logical :: fin
      real(wp) :: ratio, stale
      integer :: n
      character(len=640) :: msg

      do n = 1, size(forms)
         call run_basin(SPLIT_SCHEME_PRED_CORR, fin, ratio, pv_variant=forms(n), &
                        solid_walls=.true., stale_av=stale)
         call check(error, fin, "pred_corr + "//trim(names(n))//" masked-wall basin went non-finite")
         if (allocated(error)) return
         write (msg, '("pred_corr + ",a," on masked walls: KE+PE ratio = ",es11.3, &
               &" over ",I0," steps; derived bar ",f6.4,". Unforced + inviscid: growth is ", &
               &"manufactured. Suspect a reference/slow-Coriolis mismatch at the walls ", &
               &"(u_av vs the metric-masked transports). Do NOT widen this bar.")') &
            trim(names(n)), ratio, N_STEPS, ENERGY_NONINCREASE_BAR
         call check(error, ratio <= ENERGY_NONINCREASE_BAR, trim(msg))
         if (allocated(error)) return
         write (msg, '("pred_corr + ",a,": u_av on a masked face = ",es11.3, &
               &" after the run; the land contract says exactly 0. A non-zero value is ", &
               &"read by the fast-loop Coriolis reference but not by the transport forms.")') &
            trim(names(n)), stale
         call check(error, stale == 0.0_wp, trim(msg))
         if (allocated(error)) return
      end do
   end subroutine test_energy_form_masked_walls

end module test_ocean_cor_ref_seiche
