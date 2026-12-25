!! Unit and analytical tests of cascade shear adjustment (`rdb_ocean_shear_adjust`).
!! Interfaces are bottom-up: `kd_int(:,:,1)` is the bed, `kd_int(:,:,nz+1)` the surface.
module test_ocean_shear_adjust
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, GRAVITY
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_shear_adjust, only: ocean_shear_adjust_t, shear_adjust_compute, &
                                     shear_adjust_merge_into_kv_kt
   use rdb_ocean_vdiff, only: ocean_vdiff_t, vdiff_apply_momentum, vdiff_apply_tracers
   use rdb_eos, only: EOS_VARIANT_LINEAR, EOS_VARIANT_WRIGHT_97
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private

   public :: collect_ocean_shear_adjust_tests

   integer, parameter :: NGHOST = 2
   integer, parameter :: IP = 4, JP = 4
      !! Probe column (columns are identical unless a test says otherwise).
   real(wp), parameter :: RHO0_SA = 1025.0_wp
   real(wp), parameter :: ALPHA_K = 2.0e-4_wp, BETA_K = 7.6e-4_wp
      !! Relative expansion and contraction coefficients (1/K, 1/PSU).
   real(wp), parameter :: RI_M = 0.25_wp

contains

   subroutine collect_ocean_shear_adjust_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("shadj_stable_column_is_zero", test_stable_zero), &
                  new_unittest("shadj_isolated_interface_reaches_ri_m", test_isolated_interface), &
                  new_unittest("shadj_golden_tanh", test_golden_tanh), &
                  new_unittest("shadj_golden_overflow", test_golden_overflow), &
                  new_unittest("shadj_golden_vanished_layers", test_golden_vanished), &
                  new_unittest("shadj_golden_options_fine", test_golden_options_fine), &
                  new_unittest("shadj_golden_options_coarse", test_golden_options_coarse), &
                  new_unittest("shadj_golden_options_uneven", test_golden_options_uneven), &
                  new_unittest("shadj_options_degenerate_finite", test_options_degenerate), &
                  new_unittest("shadj_self_limiting", test_self_limiting), &
                  new_unittest("shadj_coarsest_factors", test_coarsest_factors), &
                  new_unittest("shadj_degenerate_columns_finite", test_degenerate_finite), &
                  new_unittest("shadj_conserves_momentum_and_tracers", test_conservation), &
                  new_unittest("shadj_merge", test_merge), &
                  new_unittest("shadj_dry_columns_and_nwork", test_dry_and_nwork) &
                  ]
   end subroutine collect_ocean_shear_adjust_tests

   ! ------------------------------------------------------------------
   ! Helpers
   ! ------------------------------------------------------------------

   subroutine make_case(grid, ms, sa, nz)
      !! A small grid, its state, and a slot with the default knobs and a linear EOS.
      type(hgrid_t), intent(inout) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_shear_adjust_t), intent(inout) :: sa
      integer, intent(in) :: nz

      call grid%init(4, 4, NGHOST, 1.0_wp, 1.0_wp)
      ms%nz_ml = nz
      call ms%init(grid)
      call sa%init(grid, nz_ml=nz)
      sa%enable = .true.
      sa%rho0 = RHO0_SA
      sa%eos%variant = EOS_VARIANT_LINEAR
      sa%eos%rho0 = RHO0_SA
      sa%eos%alpha_T = RHO0_SA*ALPHA_K
      sa%eos%beta_S = RHO0_SA*BETA_K
   end subroutine make_case

   subroutine set_layer(ms, k, h, u, v, t, s)
      !! Horizontally uniform layer `k`; equal faces, so the cell-centre velocity is `(u, v)`.
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: k
      real(wp), intent(in) :: h, u, v, t, s

      ms%h_layer(:, :, k) = h
      ms%u_face_x_layer(:, :, k) = u
      ms%v_face_y_layer(:, :, k) = v
      ms%tracers(ms%idx_temperature)%c(:, :, k) = t
      ms%tracers(ms%idx_salinity)%c(:, :, k) = s
   end subroutine set_layer

   subroutine set_tanh_column(ms, nz)
      !! Unit layers, a shear layer of half width 6 m with centre Ri 0.1 (off the middle, so that a
      !! flipped or shifted index shows).
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: nz
      integer :: k
      real(wp) :: tanh_eta

      do k = 1, nz
         tanh_eta = tanh(((real(k, wp) - 0.5_wp) - 50.3_wp)/6.0_wp)
         call set_layer(ms, k, 1.0_wp, 0.2_wp*tanh_eta, 0.0_wp, 10.0_wp + 0.34_wp*tanh_eta, 35.0_wp)
      end do
   end subroutine set_tanh_column

   subroutine set_overflow_column(ms, nz)
      !! A salty bottom current under still, weakly stratified water: 20 m layers.
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: nz
      integer :: k
      real(wp) :: z, tanh_eta

      do k = 1, nz
         z = 20.0_wp*(real(k, wp) - 0.5_wp)
         tanh_eta = tanh((z - 110.0_wp)/20.0_wp)
         call set_layer(ms, k, 20.0_wp, 0.25_wp*(1.0_wp - tanh_eta), 0.1_wp*(1.0_wp - tanh_eta), &
                        6.0_wp + 0.0005_wp*max(0.0_wp, z - 100.0_wp), 35.0_wp - 0.06_wp*tanh_eta)
      end do
   end subroutine set_overflow_column

   subroutine set_vanished_column(ms, nz, h_thin)
      !! 10 m layers with pairs of vanished ones inside and three at the surface.
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_thin
         !! Thickness of the vanished layers (m).
      integer :: k
      real(wp) :: h, z, z_bot

      z_bot = 0.0_wp
      do k = 1, nz
         h = 10.0_wp
         if (mod(k, 7) == 3 .or. mod(k, 7) == 4 .or. k >= 28) h = h_thin
         z = z_bot + 0.5_wp*h
         z_bot = z_bot + h
         call set_layer(ms, k, h, 0.3_wp*tanh((z - 90.0_wp)/25.0_wp), 0.05_wp*sin(z/40.0_wp), &
                        8.0_wp + 0.01_wp*z, 35.0_wp)
      end do
   end subroutine set_vanished_column

   subroutine set_step_column(ms, h)
      !! A shear layer of half width 1.5 m centred 16 m above the bed, with a weak background
      !! stratification: sampled finely by 1 m layers, by one interface on 4 m layers.
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: h(:)
         !! Layer thicknesses from the bed (m).
      integer :: k
      real(wp) :: z, z_bot, tanh_eta

      z_bot = 0.0_wp
      do k = 1, size(h)
         z = z_bot + 0.5_wp*h(k)
         z_bot = z_bot + h(k)
         tanh_eta = tanh((z - 16.0_wp)/1.5_wp)
         call set_layer(ms, k, h(k), 0.2_wp*tanh_eta, 0.05_wp*tanh_eta, &
                        10.0_wp + 0.4_wp*tanh_eta + 0.02_wp*z, 35.0_wp - 0.02_wp*tanh_eta)
      end do
   end subroutine set_step_column

   subroutine mix_column(grid, vd, ms, sa, dt)
      !! The model's own backward-Euler vertical solves with the closure's diffusivity.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vdiff_t), intent(inout) :: vd
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_shear_adjust_t), intent(in) :: sa
      real(wp), intent(in) :: dt

      call vdiff_apply_momentum(grid, vd, ms, dt, kv_source=sa%kd_int)
      call vdiff_apply_tracers(grid, vd, ms, dt, kt_source=sa%kd_int)
   end subroutine mix_column

   pure function interface_ri(ms, k) result(ri)
      !! Gradient Richardson number of interface `k` of the probe column (linear EOS).
      type(multilayer_state_t), intent(in) :: ms
      integer, intent(in) :: k
      real(wp) :: ri
      real(wp) :: dz, db, du2

      dz = 0.5_wp*(ms%h_layer(IP, JP, k - 1) + ms%h_layer(IP, JP, k))
      db = GRAVITY*(ALPHA_K*(ms%tracers(ms%idx_temperature)%c(IP, JP, k) &
                             - ms%tracers(ms%idx_temperature)%c(IP, JP, k - 1)) &
                    - BETA_K*(ms%tracers(ms%idx_salinity)%c(IP, JP, k) &
                              - ms%tracers(ms%idx_salinity)%c(IP, JP, k - 1)))
      du2 = (ms%u_face_x_layer(IP, JP, k) - ms%u_face_x_layer(IP, JP, k - 1))**2 &
            + (ms%v_face_y_layer(IP, JP, k) - ms%v_face_y_layer(IP, JP, k - 1))**2
      ri = huge(1.0_wp)
      if (du2 > 0.0_wp) ri = db*dz/du2
   end function interface_ri

   subroutine check_golden(error, sa, nz, k_first, golden, tol_rel, label, tol_abs)
      !! Match of the probe column to `golden` from interface `k_first` up, within `tol_rel` of each
      !! value, and exactly 0 at every other interface. The reference values were computed in 80-bit
      !! arithmetic, so the tolerance only has to cover the kernel's own round-off.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_shear_adjust_t), intent(in) :: sa
      integer, intent(in) :: nz, k_first
      real(wp), intent(in) :: golden(:)
      real(wp), intent(in) :: tol_rel
      character(len=*), intent(in) :: label
      real(wp), intent(in), optional :: tol_abs
         !! A smaller error than this (m^2/s) passes whatever the reference value.
      integer :: k, m
      real(wp) :: kd, tol
      character(len=140) :: msg

      do k = 1, nz + 1
         kd = sa%kd_int(IP, JP, k)
         m = k - k_first + 1
         if (m >= 1 .and. m <= size(golden)) then
            write (msg, '(a,a,i0,a,es23.16,a,es23.16)') label, ": k=", k, " kd=", kd, " ref=", golden(m)
            tol = tol_rel*golden(m)
            if (present(tol_abs)) tol = max(tol, tol_abs)
            call check(error, abs(kd - golden(m)) <= tol, trim(msg))
         else
            write (msg, '(a,a,i0,a,es23.16)') label, ": k=", k, " must be exactly 0, got ", kd
            call check(error, kd == 0.0_wp, trim(msg))
         end if
         if (allocated(error)) return
      end do
   end subroutine check_golden

   ! ------------------------------------------------------------------
   ! Tests
   ! ------------------------------------------------------------------

   subroutine test_stable_zero(error)
      !! Sheared, but every interface at Ri 0.26 (just above `ri_m`): the answer is exactly 0. The
      !! same column at Ri 0.24 mixes.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 20
      real(wp), parameter :: DZ = 10.0_wp, DU = 0.05_wp, DT = 1800.0_wp
      real(wp), parameter :: RI_TEST(2) = [0.26_wp, 0.24_wp]
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      integer :: k, n
      real(wp) :: dtemp
      checks: block
         call make_case(grid, ms, sa, NZ)
         do n = 1, 2
            dtemp = RI_TEST(n)*DU**2/(DZ*GRAVITY*ALPHA_K)
            do k = 1, NZ
               call set_layer(ms, k, DZ, DU*real(k, wp), 0.0_wp, 5.0_wp + dtemp*real(k, wp), 35.0_wp)
            end do
            sa%kd_int = 7.0_wp
            call shear_adjust_compute(grid, sa, ms, DT)
            if (n == 1) then
               call check(error, all(sa%kd_int == 0.0_wp), "Ri 0.26 everywhere: kd must be exactly 0")
            else
               call check(error, all(sa%kd_int(:, :, 2:NZ) > 0.0_wp), "Ri 0.24 everywhere: kd must be > 0")
               if (allocated(error)) exit checks
               call check(error, all(sa%kd_int(:, :, 1) == 0.0_wp) .and. &
                          all(sa%kd_int(:, :, NZ + 1) == 0.0_wp), "kd must be 0 at bed and surface")
            end if
            if (allocated(error)) exit checks
         end do
      end block checks
      call sa%destroy()
      call ms%destroy()
   end subroutine test_stable_zero

   subroutine test_isolated_interface(error)
      !! Two uniform layers: the model's own implicit solve must land the one interface on `ri_m`, for
      !! any time step, as long as the cap does not bind. The second state is split between T and S
      !! and between u and v, in unequal layers.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: DT_CASE(4) = [60.0_wp, 7200.0_wp, 7200.0_wp, 7200.0_wp]
      real(wp), parameter :: RI_CASE(4) = [0.24_wp, 0.24_wp, 0.10_wp, 0.10_wp]
      real(wp), parameter :: H1(4) = [50.0_wp, 50.0_wp, 50.0_wp, 30.0_wp]
      real(wp), parameter :: H2 = 50.0_wp, DU = 0.4_wp, DV = 0.3_wp
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      type(ocean_vdiff_t) :: vd
      integer :: n
      real(wp) :: db, dz, kd, cap
      character(len=100) :: msg
      checks: block
         call make_case(grid, ms, sa, 2)
         call vd%init(grid, nz_ml=2)
         do n = 1, 4
            dz = 0.5_wp*(H1(n) + H2)
            db = RI_CASE(n)*(DU**2 + DV**2)/dz
            call set_layer(ms, 1, H1(n), 0.0_wp, 0.0_wp, 10.0_wp, 35.0_wp)
            ! 60 % of the buoyancy jump in T, the rest in S.
            call set_layer(ms, 2, H2, DU, DV, 10.0_wp + 0.6_wp*db/(GRAVITY*ALPHA_K), &
                           35.0_wp - 0.4_wp*db/(GRAVITY*BETA_K))
            call shear_adjust_compute(grid, sa, ms, DT_CASE(n))
            kd = sa%kd_int(IP, JP, 2)
            cap = sa%c_r*sqrt(DU**2 + DV**2)/dz*min(dz, H1(n))**2
            call check(error, kd > 0.0_wp .and. kd < 0.999_wp*cap, "isolated interface: the cap must not bind")
            if (allocated(error)) exit checks
            call mix_column(grid, vd, ms, sa, DT_CASE(n))
            write (msg, '(a,i0,a,es23.16)') "isolated interface, case ", n, ": Ri after mixing ", &
               interface_ri(ms, 2)
            call check(error, abs(interface_ri(ms, 2) - RI_M) < 1.0e-10_wp, trim(msg))
            if (allocated(error)) exit checks
         end do
      end block checks
      call sa%destroy()
      call vd%destroy()
      call ms%destroy()
   end subroutine test_isolated_interface

   subroutine test_golden_tanh(error)
      !! 96 layers of 1 m, dt 600 s: the cascade reaches the full grid from factor 8.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 96
      real(wp), parameter :: GOLDEN(25) = [ &
                             6.55652186678715512e-04_wp, 2.91106102433381052e-03_wp, 6.73270428582828893e-03_wp, &
                             1.20247063020404339e-02_wp, 1.85089970935639024e-02_wp, 2.59233798679546525e-02_wp, &
                             3.39358035318916007e-02_wp, 4.21454348401806567e-02_wp, 5.00809939465242937e-02_wp, &
                             5.72192879173468866e-02_wp, 6.30239834306222518e-02_wp, 6.70059883299339437e-02_wp, &
                             6.87983264045044646e-02_wp, 6.82225710626613024e-02_wp, 6.53261019472168858e-02_wp, &
                             6.03718847802374378e-02_wp, 5.37883790737841011e-02_wp, 4.60962313051919426e-02_wp, &
                             3.78389168650489077e-02_wp, 2.95307388567901015e-02_wp, 2.16273219071997543e-02_wp, &
                             1.45204517665179552e-02_wp, 8.53846134003848588e-03_wp, 4.04573460199862765e-03_wp, &
                             1.20533384279511327e-03_wp]
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa

      call make_case(grid, ms, sa, NZ)
      call set_tanh_column(ms, NZ)
      call shear_adjust_compute(grid, sa, ms, 600.0_wp)
      call check_golden(error, sa, NZ, 39, GOLDEN, 1.0e-11_wp, "tanh")
      call sa%destroy()
      call ms%destroy()
   end subroutine test_golden_tanh

   subroutine test_golden_overflow(error)
      !! 50 layers of 20 m, dt 3600 s, buoyancy from T and S, shear in u and v.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 50
      real(wp), parameter :: GOLDEN(2) = [ &
                             5.16192962123182206e-02_wp, 5.07139908284883409e-02_wp]
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa

      call make_case(grid, ms, sa, NZ)
      call set_overflow_column(ms, NZ)
      call shear_adjust_compute(grid, sa, ms, 3600.0_wp)
      call check_golden(error, sa, NZ, 6, GOLDEN, 1.0e-11_wp, "overflow")
      call sa%destroy()
      call ms%destroy()
   end subroutine test_golden_overflow

   subroutine test_golden_vanished(error)
      !! 30 layers, some 1e-6 m thick, dt 1800 s; the top group of the coarsest grid holds 6 layers.
      !! Looser tolerance: between two vanished layers T differs by 1e-8 K out of 9 K, so rounding T
      !! to double already moves the local Ri, and kd, by about 1e-6 of its value.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 30
      real(wp), parameter :: GOLDEN(7) = [ &
                             8.86139438116667448e-03_wp, 8.86139700828646355e-03_wp, 8.86139973304749494e-03_wp, &
                             4.71299120689490994e-02_wp, 6.84494985216000384e-02_wp, 4.84641995084813815e-02_wp, &
                             1.11215573285484374e-02_wp]
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa

      call make_case(grid, ms, sa, NZ)
      call set_vanished_column(ms, NZ, 1.0e-6_wp)
      call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
      call check_golden(error, sa, NZ, 10, GOLDEN, 1.0e-5_wp, "vanished layers")
      call sa%destroy()
      call ms%destroy()
   end subroutine test_golden_vanished

   subroutine check_options(error, h, label, bulk_length, use_spread, dt, k_first, golden)
      !! `set_step_column` on layers `h` with the two options against `golden` (from interface
      !! `k_first` up, 0 elsewhere). The absolute tolerance is for the far tail of a spread, where
      !! kd falls to 1e-13 and less as `exp(-dz/lam)` and the rounding of `dz/lam` shows.
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: h(:)
      character(len=*), intent(in) :: label
      logical, intent(in) :: bulk_length, use_spread
      real(wp), intent(in) :: dt
      integer, intent(in) :: k_first
      real(wp), intent(in) :: golden(:)
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      character(len=80) :: case_name

      call make_case(grid, ms, sa, size(h))
      sa%bulk_length = bulk_length
      sa%spread = use_spread
      call set_step_column(ms, h)
      call shear_adjust_compute(grid, sa, ms, dt)
      write (case_name, '(a,a,l1,a,l1,a,f6.0)') label, " bulk=", bulk_length, " spread=", use_spread, " dt=", dt
      call check_golden(error, sa, size(h), k_first, golden, 1.0e-10_wp, trim(case_name), &
                        tol_abs=1.0e-20_wp)
      call sa%destroy()
      call ms%destroy()
   end subroutine check_options

   subroutine test_golden_options_fine(error)
      !! 40 layers of 1 m. In all three columns the cap binds at dt 10 s, so `bulk_length` acts, and
      !! at no grid of the cascade at dt 3600 s, where it must change nothing.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 40
      real(wp), parameter :: BULK(13) = [ &
                             1.00946823298373053e-03_wp, 1.18923856126203098e-01_wp, 3.23934709782411123e-01_wp, &
                             4.98729838812399962e-01_wp, 6.79250636449536982e-01_wp, 8.31226344151787866e-01_wp, &
                             9.77493698806441103e-01_wp, 9.56147418605748589e-01_wp, 8.99432331262262075e-01_wp, &
                             6.60737203147526708e-01_wp, 4.37379221205128177e-01_wp, 1.68630128357026343e-01_wp, &
                             2.26361241747613205e-02_wp]
      real(wp), parameter :: SPREAD_KD(39) = [ &
                             2.48647874218454468e-02_wp, 3.97836598749527134e-02_wp, 5.16422507992174706e-02_wp, &
                             6.19400981437725345e-02_wp, 7.12407415560023377e-02_wp, 7.98277557037634228e-02_wp, &
                             8.78685012851864039e-02_wp, 9.54720444444016880e-02_wp, 1.02714420071161203e-01_wp, &
                             1.09651289165207888e-01_wp, 1.16324935700741233e-01_wp, 1.22606499322658963e-01_wp, &
                             1.27582124855087076e-01_wp, 1.30699051813461975e-01_wp, 1.31780236984255505e-01_wp, &
                             1.31306765794938274e-01_wp, 1.29657435879831889e-01_wp, 1.27070080243767508e-01_wp, &
                             1.23747735235081910e-01_wp, 1.20195609660794400e-01_wp, 1.16496223445926153e-01_wp, &
                             1.12663884966263353e-01_wp, 1.08749000645486024e-01_wp, 1.04744732595310752e-01_wp, &
                             1.00643201156319265e-01_wp, 9.64352433894730271e-02_wp, 9.21100934358748819e-02_wp, &
                             8.76549511157740241e-02_wp, 8.30543864215852606e-02_wp, 7.82894956020519922e-02_wp, &
                             7.33366675362357029e-02_wp, 6.81657120545786227e-02_wp, 6.27368879773120697e-02_wp, &
                             5.69959074505297716e-02_wp, 5.08648987640472200e-02_wp, 4.42243687067949906e-02_wp, &
                             3.68718489094449348e-02_wp, 2.84049799006094311e-02_wp, 1.77531124378808927e-02_wp]
      real(wp), parameter :: BOTH(39) = [ &
                             4.71255748797063528e-02_wp, 7.54009198075301645e-02_wp, 9.78761939809285747e-02_wp, &
                             1.17393432069570036e-01_wp, 1.35020695883110942e-01_wp, 1.51295436999855176e-01_wp, &
                             1.66534849730691742e-01_wp, 1.80945644257970439e-01_wp, 1.94671927500028596e-01_wp, &
                             2.07819192279578263e-01_wp, 2.20458442837006691e-01_wp, 2.31765399616679468e-01_wp, &
                             2.40749440914704460e-01_wp, 2.47039972779050848e-01_wp, 2.50440502002674259e-01_wp, &
                             2.51001938840194505e-01_wp, 2.48831420673065573e-01_wp, 2.44593958361563751e-01_wp, &
                             2.38889956693312616e-01_wp, 2.32646940089290988e-01_wp, 2.25865862299682418e-01_wp, &
                             2.18499542985803874e-01_wp, 2.10907043977019648e-01_wp, 2.03141194794578012e-01_wp, &
                             1.95186713682641344e-01_wp, 1.87025830101937685e-01_wp, 1.78637664821739373e-01_wp, &
                             1.69997393263819602e-01_wp, 1.61075090580418606e-01_wp, 1.51834094969828498e-01_wp, &
                             1.42228615190818752e-01_wp, 1.32200100641721330e-01_wp, 1.21671477559104665e-01_wp, &
                             1.10537460462428516e-01_wp, 9.86470255068118557e-02_wp, 8.57684284024461813e-02_wp, &
                             7.15090034234821814e-02_wp, 5.50884174521640499e-02_wp, 3.44302609076025321e-02_wp]
      real(wp), parameter :: LONG_DT(17) = [ &
                             3.75175856641904844e-05_wp, 4.06621411275101075e-04_wp, 1.10460172401580107e-03_wp, &
                             2.15275356106338356e-03_wp, 3.54650561668883686e-03_wp, 5.26530400190359550e-03_wp, &
                             7.20398997522672842e-03_wp, 8.99803643264272118e-03_wp, 9.80707073437210239e-03_wp, &
                             8.99803643264272465e-03_wp, 7.20398997522672668e-03_wp, 5.26530400190358856e-03_wp, &
                             3.54650561668883339e-03_wp, 2.15275356106338269e-03_wp, 1.10460172401580258e-03_wp, &
                             4.06621411275098689e-04_wp, 3.75175856641895222e-05_wp]
      real(wp), parameter :: LONG_DT_SPREAD(38) = [ &
                             2.94448002229373313e-04_wp, 4.71116803566997333e-04_wp, 6.43341250363219487e-04_wp, &
                             8.40183086574824989e-04_wp, 1.06343882137622105e-03_wp, 1.31038019330296704e-03_wp, &
                             1.57910145902876733e-03_wp, 1.86837818808867242e-03_wp, 2.17640324263202291e-03_wp, &
                             2.49363835344994060e-03_wp, 2.81283738328343223e-03_wp, 3.14235511173540250e-03_wp, &
                             3.52486857153258256e-03_wp, 4.04094269504870051e-03_wp, 4.69461038395558618e-03_wp, &
                             5.02534106742284943e-03_wp, 4.69379943685788604e-03_wp, 4.03948054462904479e-03_wp, &
                             3.52298074385008373e-03_wp, 3.14013685287440388e-03_wp, 2.81028314274828824e-03_wp, &
                             2.49066780216660507e-03_wp, 2.17286647014971980e-03_wp, 1.86403950768247490e-03_wp, &
                             1.57359484262831846e-03_wp, 1.30311926241478060e-03_wp, 1.05343691844609396e-03_wp, &
                             8.25671553561456700e-04_wp, 6.21199674470141968e-04_wp, 4.41696749139000719e-04_wp, &
                             2.89228244808074138e-04_wp, 1.66367573383148227e-04_wp, 7.62551625081029158e-05_wp, &
                             2.20268055379255265e-05_wp, 2.24596450002164523e-06_wp, 2.54838756002670190e-08_wp, &
                             3.95389822496804493e-13_wp, 6.68743384367109031e-96_wp]
      real(wp) :: h(NZ)

      h = 1.0_wp
      call check_options(error, h, "fine", .true., .false., 10.0_wp, 11, BULK)
      if (allocated(error)) return
      call check_options(error, h, "fine", .false., .true., 10.0_wp, 2, SPREAD_KD)
      if (allocated(error)) return
      call check_options(error, h, "fine", .true., .true., 10.0_wp, 2, BOTH)
      if (allocated(error)) return
      call check_options(error, h, "fine", .false., .false., 3600.0_wp, 9, LONG_DT)
      if (allocated(error)) return
      call check_options(error, h, "fine", .true., .false., 3600.0_wp, 9, LONG_DT)
      if (allocated(error)) return
      call check_options(error, h, "fine", .false., .true., 3600.0_wp, 2, LONG_DT_SPREAD)
      if (allocated(error)) return
      call check_options(error, h, "fine", .true., .true., 3600.0_wp, 2, LONG_DT_SPREAD)
   end subroutine test_golden_options_fine

   subroutine test_golden_options_coarse(error)
      !! 10 layers of 4 m: one interface holds the shear layer.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 10
      real(wp), parameter :: BULK(3) = [ &
                             3.29508423212633350e-01_wp, 9.92546679835252577e-01_wp, 3.36289552016252713e-01_wp]
      real(wp), parameter :: SPREAD_KD(9) = [ &
                             5.31891582497943730e-02_wp, 8.51026531996709884e-02_wp, 1.10469790211111377e-01_wp, &
                             1.28639747534753657e-01_wp, 1.11073408855214453e-01_wp, 9.65725186934932450e-02_wp, &
                             8.05168603237499253e-02_wp, 6.20278035086666082e-02_wp, 3.87673771929166328e-02_wp]
      real(wp), parameter :: BOTH(9) = [ &
                             1.11170642481129622e-01_wp, 1.77873027969807390e-01_wp, 2.30892872845423064e-01_wp, &
                             2.50573948151366410e-01_wp, 2.26380812036264228e-01_wp, 1.96826273970918703e-01_wp, &
                             1.64102933461425543e-01_wp, 1.26420037629542653e-01_wp, 7.90125235184641478e-02_wp]
      real(wp), parameter :: LONG_DT(3) = [ &
                             3.60438759717534923e-03_wp, 1.14168295933609557e-02_wp, 3.60438759717534923e-03_wp]
      real(wp), parameter :: LONG_DT_SPREAD(9) = [ &
                             8.17877176670469869e-04_wp, 1.76533456932483177e-03_wp, 3.47413183915997034e-03_wp, &
                             6.00449474531721157e-03_wp, 3.46477712168360508e-03_wp, 1.74430740557717802e-03_wp, &
                             8.22609925133343275e-04_wp, 2.53517505805381878e-04_wp, 2.98702986124734090e-05_wp]
      real(wp) :: h(NZ)

      h = 4.0_wp
      call check_options(error, h, "coarse", .true., .false., 10.0_wp, 4, BULK)
      if (allocated(error)) return
      call check_options(error, h, "coarse", .false., .true., 10.0_wp, 2, SPREAD_KD)
      if (allocated(error)) return
      call check_options(error, h, "coarse", .true., .true., 10.0_wp, 2, BOTH)
      if (allocated(error)) return
      call check_options(error, h, "coarse", .false., .false., 3600.0_wp, 4, LONG_DT)
      if (allocated(error)) return
      call check_options(error, h, "coarse", .true., .false., 3600.0_wp, 4, LONG_DT)
      if (allocated(error)) return
      call check_options(error, h, "coarse", .false., .true., 3600.0_wp, 2, LONG_DT_SPREAD)
      if (allocated(error)) return
      call check_options(error, h, "coarse", .true., .true., 3600.0_wp, 2, LONG_DT_SPREAD)
   end subroutine test_golden_options_coarse

   subroutine test_golden_options_uneven(error)
      !! 16 layers of 0.875 to 3.625 m.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 16
      real(wp), parameter :: BULK(5) = [ &
                             1.73136022474330402e-02_wp, 3.44033982900333324e-01_wp, 6.87892299209913571e-01_wp, &
                             7.52931635976234581e-01_wp, 6.25304100875648694e-01_wp]
      real(wp), parameter :: SPREAD_KD(15) = [ &
                             1.65848165570963400e-02_wp, 2.83610176627268791e-02_wp, 3.98449596702705258e-02_wp, &
                             5.15470436705404225e-02_wp, 6.35624667722398395e-02_wp, 7.59037514088343607e-02_wp, &
                             8.17460397255760363e-02_wp, 8.66403857803578897e-02_wp, 8.74607019013779741e-02_wp, &
                             8.32825614445409645e-02_wp, 7.45131818291655396e-02_wp, 6.37848305163820767e-02_wp, &
                             5.04201291787108527e-02_wp, 4.03299670516855391e-02_wp, 2.59008010620824930e-02_wp]
      real(wp), parameter :: BOTH(15) = [ &
                             4.19428886432503603e-02_wp, 7.17248214076884882e-02_wp, 1.00767632894309997e-01_wp, &
                             1.30362124001736163e-01_wp, 1.60749047572529641e-01_wp, 1.91960072756034383e-01_wp, &
                             2.06369208277012078e-01_wp, 2.18413241795017837e-01_wp, 2.21034340790241313e-01_wp, &
                             2.12721329631893802e-01_wp, 1.90322473743296944e-01_wp, 1.62919988559972140e-01_wp, &
                             1.28783706133359488e-01_wp, 1.03011291516987305e-01_wp, 6.61561405520207368e-02_wp]
      real(wp), parameter :: LONG_DT(6) = [ &
                             1.81774175850548704e-03_wp, 3.73190772365645206e-03_wp, 7.00593303847219222e-03_wp, &
                             9.92678141172103137e-03_wp, 5.68217945876670419e-03_wp, 1.37974215945670890e-03_wp]
      real(wp), parameter :: LONG_DT_SPREAD(15) = [ &
                             2.64173186883770428e-04_wp, 4.54453610970960680e-04_wp, 7.13353270999543022e-04_wp, &
                             1.12260666689007198e-03_wp, 1.74600104581055333e-03_wp, 2.66946518033637538e-03_wp, &
                             3.15035926022416007e-03_wp, 4.02596983802081584e-03_wp, 5.10474356685331528e-03_wp, &
                             3.72257812166186140e-03_wp, 2.45363127799186819e-03_wp, 1.49946357465195507e-03_wp, &
                             7.52042496977471837e-04_wp, 4.07744836975699988e-04_wp, 1.35004149144645022e-04_wp]
      real(wp) :: h(NZ)
      integer :: k

      do k = 1, NZ
         h(k) = 0.5_wp + 0.25_wp*real(mod(k, 7), wp) + 0.125_wp*real(k, wp)
      end do
      call check_options(error, h, "uneven", .true., .false., 10.0_wp, 7, BULK)
      if (allocated(error)) return
      call check_options(error, h, "uneven", .false., .true., 10.0_wp, 2, SPREAD_KD)
      if (allocated(error)) return
      call check_options(error, h, "uneven", .true., .true., 10.0_wp, 2, BOTH)
      if (allocated(error)) return
      call check_options(error, h, "uneven", .false., .false., 3600.0_wp, 7, LONG_DT)
      if (allocated(error)) return
      call check_options(error, h, "uneven", .true., .false., 3600.0_wp, 7, LONG_DT)
      if (allocated(error)) return
      call check_options(error, h, "uneven", .false., .true., 3600.0_wp, 2, LONG_DT_SPREAD)
      if (allocated(error)) return
      call check_options(error, h, "uneven", .true., .true., 3600.0_wp, 2, LONG_DT_SPREAD)
   end subroutine test_golden_options_uneven

   subroutine test_options_degenerate(error)
      !! Both options on columns that could divide by 0: one and two layers, layers of exactly 0 m, a
      !! statically unstable column (no bulk length, N = 0) and one without shear. Finite and >= 0
      !! always, 0 at bed and surface; `c_q = 0` leaves a stratified column unspread.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ_CASE(4) = [1, 2, 30, 30]
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      real(wp), allocatable :: kd_plain(:, :, :)
      integer :: k, n, nz
      character(len=64) :: msg
      checks: block
         do n = 1, 4
            nz = NZ_CASE(n)
            call make_case(grid, ms, sa, nz)
            sa%bulk_length = .true.
            sa%spread = .true.
            if (n == 3) then
               call set_vanished_column(ms, nz, 0.0_wp)
            else
               do k = 1, nz
                  call set_layer(ms, k, 5.0_wp, 0.02_wp*real(k, wp), 0.0_wp, 20.0_wp - 0.1_wp*real(k, wp), 35.0_wp)
               end do
            end if
            call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
            write (msg, '(a,i0)') "both options, degenerate column ", n
            call check(error, all(ieee_is_finite(sa%kd_int)) .and. all(sa%kd_int >= 0.0_wp) &
                       .and. all(sa%kd_int(:, :, 1) == 0.0_wp) .and. all(sa%kd_int(:, :, nz + 1) == 0.0_wp) &
                       .and. (nz == 1 .or. maxval(sa%kd_int) > 0.0_wp), trim(msg))
            if (allocated(error)) exit checks
            if (n < 4) then
               call sa%destroy()
               call ms%destroy()
            end if
         end do

         ms%u_face_x_layer = 0.3_wp
         call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
         call check(error, all(sa%kd_int < 1.0e-12_wp) .and. all(sa%kd_int >= 0.0_wp), &
                    "both options: without shear kd must be 0 to round-off")
         if (allocated(error)) exit checks

         do k = 1, nz
            call set_layer(ms, k, 5.0_wp, 0.1_wp*tanh(real(k - 12, wp)), 0.0_wp, 10.0_wp + 0.01_wp*real(k, wp), 35.0_wp)
         end do
         sa%spread = .false.
         call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
         kd_plain = sa%kd_int
         sa%spread = .true.
         call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
         call check(error, maxval(abs(sa%kd_int - kd_plain)) > 0.1_wp*maxval(kd_plain), "spread must act")
         if (allocated(error)) exit checks
         sa%c_q = 0.0_wp
         call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
         call check(error, all(abs(sa%kd_int - kd_plain) <= 1.0e-14_wp*kd_plain), "c_q = 0 must not spread")
      end block checks
      call sa%destroy()
      call ms%destroy()
   end subroutine test_options_degenerate

   subroutine test_self_limiting(error)
      !! After one diffusion with the closure's kd no mixed interface may stand above `ri_m` by more
      !! than 1 %, none may be left near its first Ri, and a second call must find little to do: the
      !! reference gives a second peak kd 2.3 % (overflow) and 8 % (tanh, held by the cap) of the first.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ_CASE(2) = [50, 96]
      real(wp), parameter :: DT_CASE(2) = [3600.0_wp, 600.0_wp]
      real(wp), parameter :: SECOND_MAX(2) = [0.05_wp, 0.15_wp]
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      type(ocean_vdiff_t) :: vd
      integer :: n, k, nz
      real(wp) :: kd_first, ri_hi, ri_lo
      checks: block
         do n = 1, 2
            nz = NZ_CASE(n)
            call make_case(grid, ms, sa, nz)
            call vd%init(grid, nz_ml=nz)
            if (n == 1) call set_overflow_column(ms, nz)
            if (n == 2) call set_tanh_column(ms, nz)
            call shear_adjust_compute(grid, sa, ms, DT_CASE(n))
            kd_first = maxval(sa%kd_int)
            call mix_column(grid, vd, ms, sa, DT_CASE(n))
            ri_hi = 0.0_wp
            ri_lo = huge(1.0_wp)
            do k = 2, nz
               ri_lo = min(ri_lo, interface_ri(ms, k))
               if (sa%kd_int(IP, JP, k) > 0.0_wp) ri_hi = max(ri_hi, interface_ri(ms, k))
            end do
            call check(error, kd_first > 0.0_wp .and. ri_hi < 1.01_wp*RI_M, &
                       "self-limiting: a mixed interface was carried above ri_m")
            if (allocated(error)) exit checks
            call check(error, ri_lo > 0.18_wp, "self-limiting: an interface was left far below ri_m")
            if (allocated(error)) exit checks
            call shear_adjust_compute(grid, sa, ms, DT_CASE(n))
            call check(error, maxval(sa%kd_int) < SECOND_MAX(n)*kd_first, &
                       "self-limiting: the second call must find little left to mix")
            if (allocated(error)) exit checks
            call sa%destroy()
            call vd%destroy()
            call ms%destroy()
         end do
      end block checks
      call sa%destroy()
      call vd%destroy()
      call ms%destroy()
   end subroutine test_self_limiting

   subroutine test_coarsest_factors(error)
      !! `coarsest_factor` 1, 2, 8 and 32 on columns of 1, 2, 5 (fewer layers than the factor) and 96
      !! layers: finite, >= 0, 0 at bed and surface. A factor whose grid would have under 3 layers is
      !! skipped, so on 5 layers 8 and 32 give the answer of 2 to the bit.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ_CASE(4) = [1, 2, 5, 96]
      integer, parameter :: FACTOR(4) = [1, 2, 8, 32]
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      real(wp), allocatable :: kd_two(:, :, :)
      integer :: m, n, k, nz
      logical :: ok
      character(len=64) :: msg
      checks: block
         do n = 1, 4
            nz = NZ_CASE(n)
            call make_case(grid, ms, sa, nz)
            if (nz == 96) then
               call set_tanh_column(ms, nz)
            else
               do k = 1, nz
                  call set_layer(ms, k, 10.0_wp, 0.1_wp*real(k*k, wp), 0.0_wp, 10.0_wp + 0.1_wp*real(k, wp), &
                                 35.0_wp)
               end do
            end if
            do m = 1, 4
               sa%coarsest_factor = FACTOR(m)
               call shear_adjust_compute(grid, sa, ms, 900.0_wp)
               ok = all(ieee_is_finite(sa%kd_int)) .and. all(sa%kd_int >= 0.0_wp) &
                    .and. all(sa%kd_int(:, :, 1) == 0.0_wp) .and. all(sa%kd_int(:, :, nz + 1) == 0.0_wp)
               if (nz > 1) ok = ok .and. maxval(sa%kd_int) > 0.0_wp
               write (msg, '(a,i0,a,i0)') "coarsest_factor ", FACTOR(m), " on layers ", nz
               call check(error, ok, trim(msg))
               if (allocated(error)) exit checks
               if (nz == 5 .and. FACTOR(m) == 2) kd_two = sa%kd_int
               if (nz == 5 .and. FACTOR(m) > 2) then
                  call check(error, all(sa%kd_int == kd_two), "a skipped factor must not change the answer")
                  if (allocated(error)) exit checks
               end if
            end do
            call sa%destroy()
            call ms%destroy()
         end do
      end block checks
      call sa%destroy()
      call ms%destroy()
   end subroutine test_coarsest_factors

   subroutine test_degenerate_finite(error)
      !! Layers of exactly 0 m, a statically unstable column, one without shear, and a nonlinear EOS:
      !! finite and >= 0 always; 0 to round-off without shear.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 30
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      integer :: k
      checks: block
         call make_case(grid, ms, sa, NZ)
         call set_vanished_column(ms, NZ, 0.0_wp)
         call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
         call check(error, all(ieee_is_finite(sa%kd_int)) .and. all(sa%kd_int >= 0.0_wp) &
                    .and. maxval(sa%kd_int) > 0.0_wp, "layers of 0 m: kd must be finite and >= 0")
         if (allocated(error)) exit checks

         call set_vanished_column(ms, NZ, 1.0e-6_wp)
         sa%eos%variant = EOS_VARIANT_WRIGHT_97
         call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
         call check(error, all(ieee_is_finite(sa%kd_int)) .and. all(sa%kd_int >= 0.0_wp) &
                    .and. maxval(sa%kd_int) > 0.0_wp, "nonlinear EOS: kd must be finite and >= 0")
         if (allocated(error)) exit checks
         sa%eos%variant = EOS_VARIANT_LINEAR

         ! Dense over light, sheared: no diffusivity reaches ri_m, so the cap answers.
         do k = 1, NZ
            call set_layer(ms, k, 5.0_wp, 0.02_wp*real(k, wp), 0.0_wp, 20.0_wp - 0.1_wp*real(k, wp), 35.0_wp)
         end do
         call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
         call check(error, all(ieee_is_finite(sa%kd_int)) .and. all(sa%kd_int(:, :, 2:NZ) > 0.0_wp), &
                    "statically unstable: kd must be finite and > 0 at every interior interface")
         if (allocated(error)) exit checks

         ms%u_face_x_layer = 0.3_wp
         call shear_adjust_compute(grid, sa, ms, 1800.0_wp)
         ! The means of a merged grid leave rounding differences of 1e-17 m/s between groups.
         call check(error, all(sa%kd_int < 1.0e-12_wp), "without shear kd must be 0 to round-off")
      end block checks
      call sa%destroy()
      call ms%destroy()
   end subroutine test_degenerate_finite

   subroutine test_conservation(error)
      !! Column integrals of u, v, T and S are unchanged by compute + the implicit solves.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 50
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      type(ocean_vdiff_t) :: vd
      real(wp) :: before(4), after(4), u_old(NZ)
      checks: block
         call make_case(grid, ms, sa, NZ)
         call vd%init(grid, nz_ml=NZ)
         call set_overflow_column(ms, NZ)
         u_old = ms%u_face_x_layer(IP, JP, :)
         before = column_sums(ms)
         call shear_adjust_compute(grid, sa, ms, 3600.0_wp)
         call mix_column(grid, vd, ms, sa, 3600.0_wp)
         after = column_sums(ms)
         call check(error, maxval(abs(ms%u_face_x_layer(IP, JP, :) - u_old)) > 1.0e-3_wp, &
                    "conservation: the column must have mixed")
         if (allocated(error)) exit checks
         call check(error, all(abs(after - before) <= 1.0e-13_wp*abs(before)), &
                    "column integrals of u, v, T, S must be conserved to round-off")
      end block checks
      call sa%destroy()
      call vd%destroy()
      call ms%destroy()
   end subroutine test_conservation

   pure function column_sums(ms) result(sums)
      !! Thickness-weighted sums of u, v, T, S over the probe column.
      type(multilayer_state_t), intent(in) :: ms
      real(wp) :: sums(4)
      sums(1) = sum(ms%h_layer(IP, JP, :)*ms%u_face_x_layer(IP, JP, :))
      sums(2) = sum(ms%h_layer(IP, JP, :)*ms%v_face_y_layer(IP, JP, :))
      sums(3) = sum(ms%h_layer(IP, JP, :)*ms%tracers(ms%idx_temperature)%c(IP, JP, :))
      sums(4) = sum(ms%h_layer(IP, JP, :)*ms%tracers(ms%idx_salinity)%c(IP, JP, :))
   end function column_sums

   subroutine test_merge(error)
      !! The merge adds `kd_int` to both `kt` and `kv` (Prandtl number 1), interior interfaces only.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 6
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      real(wp), allocatable :: kv(:, :, :), kt(:, :, :)
      integer :: k, nx, ny
      checks: block
         call make_case(grid, ms, sa, NZ)
         nx = grid%nx_total
         ny = grid%ny_total
         do k = 1, NZ + 1
            sa%kd_int(:, :, k) = 0.25_wp*real(k, wp)
         end do
         allocate (kv(nx, ny, NZ + 1), source=2.0_wp)
         allocate (kt(nx, ny, NZ + 1), source=1.0_wp)
         call shear_adjust_merge_into_kv_kt(sa, nx, ny, NZ + 1, kv, kt)
         call check(error, all(kv(:, :, 2:NZ) == 2.0_wp + sa%kd_int(:, :, 2:NZ)), "merge must add kd to kv")
         if (allocated(error)) exit checks
         call check(error, all(kt(:, :, 2:NZ) == 1.0_wp + sa%kd_int(:, :, 2:NZ)), "merge must add kd to kt")
         if (allocated(error)) exit checks
         call check(error, all(kv(:, :, 1) == 2.0_wp) .and. all(kt(:, :, NZ + 1) == 1.0_wp), &
                    "merge must leave bed and surface alone")
      end block checks
      call sa%destroy()
      call ms%destroy()
   end subroutine test_merge

   subroutine test_dry_and_nwork(error)
      !! Dry columns come out 0 and the answer does not depend on the number of workers, to the bit,
      !! in a field whose columns differ.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 96
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_shear_adjust_t) :: sa
      real(wp), allocatable :: kd_ref(:, :, :)
      integer :: i, n, nwork_full
      checks: block
         call make_case(grid, ms, sa, NZ)
         call set_tanh_column(ms, NZ)
         do i = 1, grid%nx_total + 1
            ms%u_face_x_layer(i, :, :) = ms%u_face_x_layer(i, :, :)*(0.6_wp + 0.1_wp*real(i, wp))
         end do
         ms%wet_mask(3, 5) = 0.0_wp
         sa%kd_int = -1.0_wp
         nwork_full = sa%nwork
         call shear_adjust_compute(grid, sa, ms, 600.0_wp)
         kd_ref = sa%kd_int
         call check(error, all(kd_ref(3, 5, :) == 0.0_wp) .and. maxval(kd_ref(4, 5, :)) > 0.0_wp, &
                    "a dry column must be 0, its wet neighbour not")
         if (allocated(error)) exit checks
         call check(error, all(kd_ref >= 0.0_wp), "every column must have been written")
         if (allocated(error)) exit checks
         do n = 1, 3
            sa%nwork = max(1, nwork_full/(3*n))
            sa%kd_int = -1.0_wp
            call shear_adjust_compute(grid, sa, ms, 600.0_wp)
            call check(error, all(sa%kd_int == kd_ref), "kd must not depend on the number of workers")
            if (allocated(error)) exit checks
         end do
      end block checks
      call sa%destroy()
      call ms%destroy()
   end subroutine test_dry_and_nwork

end module test_ocean_shear_adjust
