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

   subroutine check_golden(error, sa, nz, k_first, golden, tol_rel, label)
      !! Match of the probe column to `golden` from interface `k_first` up, within `tol_rel` of each
      !! value, and exactly 0 at every other interface. The reference values were computed in 80-bit
      !! arithmetic, so the tolerance only has to cover the kernel's own round-off.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_shear_adjust_t), intent(in) :: sa
      integer, intent(in) :: nz, k_first
      real(wp), intent(in) :: golden(:)
      real(wp), intent(in) :: tol_rel
      character(len=*), intent(in) :: label
      integer :: k, m
      real(wp) :: kd
      character(len=100) :: msg

      do k = 1, nz + 1
         kd = sa%kd_int(IP, JP, k)
         m = k - k_first + 1
         if (m >= 1 .and. m <= size(golden)) then
            write (msg, '(a,a,i0,a,es23.16,a,es23.16)') label, ": k=", k, " kd=", kd, " ref=", golden(m)
            call check(error, abs(kd - golden(m)) <= tol_rel*golden(m), trim(msg))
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
