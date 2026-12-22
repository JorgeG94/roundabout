!! `vcoord_type = "sigma_shelf_zstar"`: MOM6 SIGMA_SHELF_ZSTAR, the `VCOORD_ZSTAR` kernel
!! (`ocean_vcoord_zstar_target`) reading the ice draft from `vcoord%z_top`, and its seams.
!!
!! Under a draft `d` over a bed `D` the nominal interface depths are scaled by `(D - d)/D`, so the
!! whole profile is squeezed between the ice base and the bed. The column cases compare that with
!! `mom6_zstar_column`, an independent transcription of MOM6's `build_zstar_column`, which works
!! from the total thickness top-down and shares no code or ordering with the kernel.
!!
!! `eta` here is the anomaly about the resting ice base, so MOM6's total thickness is
!! `(D - d) + eta`. The two agree to round-off at `eta = 0`. Otherwise they differ because the
!! kernel dilates only the water above the `n_f` bed fillers, and MOM6 the whole column: by at
!! most `n_f*h_min*|eta|/H`, against errors of metres for a mis-scaled profile.
module test_ocean_vcoord_sigma_shelf_zstar
   use rdb_constants, only: wp, H_VANISHED, VCOORD_ZSTAR, VCOORD_Z_FIXED
   use rdb_grid, only: hgrid_t
   use rdb_config, only: config_t, read_config_from_toml_string
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_ocean_vcoord, only: ocean_vcoord_t, ocean_vcoord_set_z_fixed_profile, &
                               ocean_vcoord_eta0_target
   use rdb_ocean_state, only: ocean_state_t, ocean_state_seed_from_cfg
   use rdb_ocean_setup, only: configure_ocean_z_fixed_profile, configure_ocean_bt_split, &
                              configure_ocean_closed_faces
   use pic_logger, only: global_logger
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use testdrive, only: error_type, check, new_unittest, unittest_type
   implicit none
   private

   public :: collect_ocean_vcoord_sigma_shelf_zstar_tests

   logical :: comm_inited = .false.
      !! `test_seed` and `test_staircase` reach collectives; an MPI build needs the comm set up first.
   integer, parameter :: NZ = 10
   integer, parameter :: NBED = 6
      !! Beds of the column sweep, one per i-column of the slot.
   real(wp), parameter :: H_MIN = 1.0e-4_wp
      !! `zstar_h_min`, and MOM6's MIN_THICKNESS in the transcription.
   real(wp), parameter :: DZ_STRETCH(NZ) = [10.0_wp, 20.0_wp, 30.0_wp, 50.0_wp, 80.0_wp, &
                                            110.0_wp, 140.0_wp, 160.0_wp, 190.0_wp, 210.0_wp]
      !! Nominal profile, surface first; sums to 1000 m.
   real(wp), parameter :: BED(NBED) = [1000.0_wp, 650.0_wp, 250.0_wp, 120.0_wp, 45.0_wp, &
                                       1400.0_wp]
      !! From a shallow shelf to deeper than the profile.
   real(wp), parameter :: H_REF_UNIFORM = 1200.0_wp
      !! `z_fixed_h_ref` of the uniform profile: 120 m layers, on none of the beds' own spacing.
   integer, parameter :: N_FILL(NBED, 2) = reshape([0, 1, 4, 5, 7, 0, &
                                                    1, 4, 7, 9, 9, 0], [NBED, 2])
      !! Bed fillers of each bed on the listed (1) and uniform (2) profile: the layers whose
      !! nominal TOP is at or below the bed. Counted by hand. The drafts below keep them.
   character(len=7), parameter :: PROFILE(2) = ["list   ", "uniform"]
   real(wp), parameter :: DRAFT_FRAC(4) = [0.1_wp, 0.5_wp, 0.9_wp, 0.99_wp]
      !! Draft over bed depth.

contains

   subroutine collect_ocean_vcoord_sigma_shelf_zstar_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("column_matches_mom6_under_a_draft", test_matches_mom6), &
                  new_unittest("bed_fillers_are_those_of_the_ice_free_column", test_filler_count), &
                  new_unittest("total_exact_and_no_vanished_layer_at_the_ice", test_total_and_top), &
                  new_unittest("grounded_and_very_thin_columns", test_grounded_and_thin), &
                  new_unittest("thin_columns_keep_mom6s_minimum_thickness", test_thin_matches_mom6), &
                  new_unittest("no_draft_is_the_previous_zstar_bit_for_bit", test_no_draft_bitwise), &
                  new_unittest("eta0_target_reads_the_draft", test_eta0_target), &
                  new_unittest("seed_is_the_first_regrid_target", test_seed), &
                  new_unittest("staircase_check_uses_this_target", test_staircase) &
                  ]
   end subroutine collect_ocean_vcoord_sigma_shelf_zstar_tests

   ! ------------------------------------------------------------------
   ! Helpers
   ! ------------------------------------------------------------------

   subroutine make_slot(vc, grid, coord_type, uniform)
      !! A one-ghost slot whose `NBED` i-columns (ghosts included) are the sweep's beds, on
      !! `DZ_STRETCH` or, with `uniform`, on the default uniform profile.
      type(ocean_vcoord_t), intent(out) :: vc
      type(hgrid_t), intent(out) :: grid
      integer, intent(in) :: coord_type
      logical, intent(in), optional :: uniform
      logical :: use_list
      call grid%init(NBED - 2, 1, 1, 1.0_wp, 1.0_wp)
      call vc%init(grid, nz_ml=NZ)
      vc%coord_type = coord_type
      vc%zstar_h_min = H_MIN
      use_list = .true.
      if (present(uniform)) use_list = .not. uniform
      if (use_list) then
         call ocean_vcoord_set_z_fixed_profile(vc, DZ_STRETCH)
      else
         vc%z_fixed_h_ref = H_REF_UNIFORM
      end if
   end subroutine make_slot

   pure subroutine mom6_zstar_column(dz, depth, total_thickness, h_col)
      !! MOM6 `build_zstar_column` (`src/ALE/coord_zlike.F90`), the branch that
      !! `REGRIDDING_SIGMA_SHELF_ZSTAR` takes: no `z_rigid_top`, interfaces top-down from
      !! `eta = total - depth`, nominal spacing times `total/depth`, then the bottom-up
      !! minimum-thickness sweep. In thin water that sweep lifts the top interface above `eta`;
      !! the last loop puts it back and lowers the interfaces below it by as little as keeps the
      !! minimum thickness (no effect where MOM6's own column already closes).
      !! `h_col` is returned in this code's bottom-up order.
      real(wp), intent(in) :: dz(:)
         !! Nominal thicknesses (m), surface first.
      real(wp), intent(in) :: depth
         !! Bed depth `D` (m).
      real(wp), intent(in) :: total_thickness
         !! Water thickness (m).
      real(wp), intent(out) :: h_col(size(dz))
      real(wp) :: z_interface(size(dz) + 1), eta, min_thickness, stretching
      integer :: k, nk
      nk = size(dz)
      min_thickness = min(H_MIN, total_thickness/real(nk, wp))
      stretching = total_thickness/depth
      eta = total_thickness - depth
      z_interface(1) = eta
      do k = 1, nk
         z_interface(k + 1) = z_interface(k) - stretching*dz(k)
      end do
      z_interface(nk + 1) = -depth
      do k = nk, 1, -1
         if (z_interface(k) < z_interface(k + 1) + min_thickness) then
            z_interface(k) = z_interface(k + 1) + min_thickness
         end if
      end do
      do k = 1, nk
         z_interface(k) = min(z_interface(k), eta - real(k - 1, wp)*min_thickness)
      end do
      do k = 1, nk
         h_col(nk + 1 - k) = z_interface(k) - z_interface(k + 1)
      end do
   end subroutine mom6_zstar_column

   pure subroutine zstar_target_before_the_draft(target_h, total_h, eta, nx, ny, nz_l, &
                                                 h_nominal, use_profile, zi)
      !! The `ocean_vcoord_zstar_target` kernel as it stood before it read `z_top`, statement for
      !! statement. A device kernel like the original, so both sides of the bitwise comparison see
      !! the same contraction rules.
      integer, intent(in) :: nx, ny, nz_l
      real(wp), intent(out) :: target_h(nx, ny, nz_l)
      real(wp), intent(in) :: total_h(nx, ny), eta(nx, ny)
      real(wp), intent(in) :: h_nominal
      logical, intent(in) :: use_profile
      real(wp), intent(in) :: zi(0:nz_l)
      integer :: i, j, k, n_f
      real(wp) :: z_below_loc, z_nom_loc, z_above_loc, stretch_loc, l0_loc
      real(wp) :: bed_partial_min
      logical :: walking_loc

      bed_partial_min = max(H_MIN, H_VANISHED)
      do concurrent(j=1:ny, i=1:nx) &
         local(k, n_f, z_below_loc, z_nom_loc, z_above_loc, stretch_loc, l0_loc, walking_loc)
         n_f = 0
         z_below_loc = total_h(i, j)
         walking_loc = .true.
         do k = 1, nz_l - 1
            if (walking_loc) then
               if (use_profile) then
                  z_nom_loc = zi(k)
               else
                  z_nom_loc = real(nz_l - k, wp)*h_nominal
               end if
               if (z_nom_loc >= z_below_loc - bed_partial_min) then
                  n_f = n_f + 1
                  z_below_loc = z_below_loc - H_MIN
               else
                  walking_loc = .false.
               end if
            end if
         end do
         l0_loc = total_h(i, j) - real(n_f, wp)*H_MIN
         if (l0_loc > H_MIN) then
            stretch_loc = max(((total_h(i, j) + eta(i, j)) - real(n_f, wp)*H_MIN)/l0_loc, &
                              0.0_wp)
         else
            stretch_loc = 1.0_wp
         end if
         z_below_loc = total_h(i, j) + eta(i, j)
         do k = 1, nz_l
            if (k <= n_f) then
               target_h(i, j, k) = H_MIN
               z_below_loc = z_below_loc - H_MIN
            else if (k == nz_l) then
               if (0.0_wp > z_below_loc - H_MIN) then
                  target_h(i, j, k) = H_MIN
               else
                  target_h(i, j, k) = z_below_loc
               end if
            else
               if (use_profile) then
                  z_nom_loc = zi(k)
               else
                  z_nom_loc = real(nz_l - k, wp)*h_nominal
               end if
               z_above_loc = stretch_loc*z_nom_loc
               target_h(i, j, k) = z_below_loc - z_above_loc
               z_below_loc = z_above_loc
            end if
         end do
      end do
   end subroutine zstar_target_before_the_draft

   ! ------------------------------------------------------------------
   ! The column
   ! ------------------------------------------------------------------

   subroutine test_matches_mom6(error)
      !! Every layer against MOM6's column, over profiles, beds, drafts and free surfaces.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: ETAS(3) = [0.0_wp, 0.75_wp, -0.75_wp]
      type(ocean_vcoord_t) :: vc
      type(hgrid_t) :: grid
      real(wp) :: total_h(NBED, 3), eta(NBED, 3), h_mom6(NZ), dz(NZ), tol, miss
      integer :: i, id, ie, ip
      character(len=180) :: msg
      sweep: do ip = 1, 2
         call make_slot(vc, grid, VCOORD_ZSTAR, uniform=ip == 2)
         dz = DZ_STRETCH
         if (ip == 2) dz = H_REF_UNIFORM/real(NZ, wp)
         do ie = 1, size(ETAS)
            do id = 1, size(DRAFT_FRAC)
               do i = 1, NBED
                  vc%z_top(i, :) = DRAFT_FRAC(id)*BED(i)
                  total_h(i, :) = BED(i) - DRAFT_FRAC(id)*BED(i)
                  ! Keep the thinnest cavities wet at the negative anomaly.
                  eta(i, :) = ETAS(ie)*min(1.0_wp, 0.4_wp*total_h(i, 1))
               end do
               call vc%compute_target_h(total_h, eta)
               do i = 1, NBED
                  tol = 1.0e-9_wp + real(N_FILL(i, ip), wp)*H_MIN*abs(eta(i, 2))/total_h(i, 2)
                  call mom6_zstar_column(dz, BED(i), total_h(i, 2) + eta(i, 2), h_mom6)
                  miss = maxval(abs(vc%target_h(i, 2, :) - h_mom6))
                  write (msg, "(3a,f8.1,a,f8.1,a,f7.3,a,es10.3,a)") trim(PROFILE(ip)), &
                     " profile, ", "bed ", BED(i), " m, draft ", vc%z_top(i, 2), " m, eta ", &
                     eta(i, 2), " m: off MOM6's column by ", miss, " m"
                  call check(error, miss <= tol, trim(msg))
                  if (allocated(error)) exit sweep
               end do
            end do
         end do
         call vc%destroy()
      end do sweep
      call vc%destroy()
   end subroutine test_matches_mom6

   subroutine test_filler_count(error)
      !! The bed fillers under these drafts are the ice-free column's (`N_FILL`, by hand), sit at
      !! the bed at exactly `h_min`, and do not move with `eta`. A filler test on the unsqueezed
      !! profile would instead count the fillers of a column only `D - d` deep.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_vcoord_t) :: vc
      type(hgrid_t) :: grid
      real(wp) :: total_h(NBED, 3), eta(NBED, 3)
      integer :: i, id, ie, ip, nf
      character(len=140) :: msg
      sweep: do ip = 1, 2
         call make_slot(vc, grid, VCOORD_ZSTAR, uniform=ip == 2)
         do ie = -1, 1
            do id = 0, size(DRAFT_FRAC)
               do i = 1, NBED
                  vc%z_top(i, :) = 0.0_wp
                  if (id > 0) vc%z_top(i, :) = DRAFT_FRAC(id)*BED(i)
                  total_h(i, :) = BED(i) - vc%z_top(i, 1)
                  eta(i, :) = real(ie, wp)*0.3_wp*total_h(i, 1)
               end do
               call vc%compute_target_h(total_h, eta)
               do i = 1, NBED
                  nf = count(vc%target_h(i, 2, :) <= H_VANISHED)
                  write (msg, "(3a,f8.1,a,f8.1,a,i0,a,i0)") trim(PROFILE(ip)), " profile, ", &
                     "bed ", BED(i), " m, draft ", vc%z_top(i, 2), " m: ", nf, &
                     " bed fillers, expected ", N_FILL(i, ip)
                  call check(error, nf == N_FILL(i, ip) .and. &
                             all(vc%target_h(i, 2, 1:N_FILL(i, ip)) == H_MIN), trim(msg))
                  if (allocated(error)) exit sweep
               end do
            end do
         end do
         call vc%destroy()
      end do sweep
      call vc%destroy()
   end subroutine test_filler_count

   subroutine test_total_and_top(error)
      !! `Σ target_h = H + eta` to round-off, and the ice-adjacent layer is LIVE at the squeezed
      !! nominal thickness `(D - d)/D * dz_1` (the property `z_fixed` lacks: it stacks fillers
      !! against the ice).
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: ETAS(3) = [0.0_wp, 0.6_wp, -0.6_wp]
      type(ocean_vcoord_t) :: vc
      type(hgrid_t) :: grid
      real(wp) :: total_h(NBED, 3), eta(NBED, 3), want
      integer :: i, id, ie
      character(len=140) :: msg
      call make_slot(vc, grid, VCOORD_ZSTAR)
      sweep: do ie = 1, size(ETAS)
         do id = 1, size(DRAFT_FRAC)
            do i = 1, NBED
               vc%z_top(i, :) = DRAFT_FRAC(id)*BED(i)
               total_h(i, :) = BED(i) - vc%z_top(i, 1)
               eta(i, :) = ETAS(ie)*min(1.0_wp, 0.4_wp*total_h(i, 1))
            end do
            call vc%compute_target_h(total_h, eta)
            do i = 1, NBED
               want = total_h(i, 2) + eta(i, 2)
               write (msg, "(a,f8.1,a,f8.1,a,es10.3,a)") "bed ", BED(i), " m, draft ", &
                  vc%z_top(i, 2), " m: sum(target_h) misses H + eta by ", &
                  sum(vc%target_h(i, 2, :)) - want, " m"
               call check(error, abs(sum(vc%target_h(i, 2, :)) - want) <= 1.0e-13_wp*BED(i), &
                          trim(msg))
               if (allocated(error)) exit sweep
               want = want/BED(i)*DZ_STRETCH(1)
               write (msg, "(a,f8.1,a,f8.1,a,es11.4,a,es11.4)") "bed ", BED(i), " m, draft ", &
                  vc%z_top(i, 2), " m: ice-adjacent layer ", vc%target_h(i, 2, NZ), &
                  " m, squeezed nominal ", want
               call check(error, vc%target_h(i, 2, NZ) > H_VANISHED .and. &
                          abs(vc%target_h(i, 2, NZ) - want) <= real(NZ, wp)*H_MIN, trim(msg))
               if (allocated(error)) exit sweep
            end do
         end do
      end do sweep
      call vc%destroy()
   end subroutine test_total_and_top

   subroutine test_grounded_and_thin(error)
      !! No water under the ice (`H = 0`, or `H < 0` where the draft is below the bed, with
      !! `H + z_top` positive, zero and negative) gives a column of fillers, never a negative or
      !! non-finite thickness. A 10 cm cavity under 999.9 m of ice still conserves, all layers live.
      !! What counts is `H + eta`: 1 m of water drained by 1.5 m is fillers too, and a grounded
      !! column raised by 0.5 m holds that water.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: WATER(NBED) = [0.0_wp, -200.0_wp, -300.0_wp, -400.0_wp, 0.1_wp, &
                                            1.0_wp]
      real(wp), parameter :: DRAFT(NBED) = [300.0_wp, 300.0_wp, 300.0_wp, 300.0_wp, 999.9_wp, &
                                            999.0_wp]
      type(ocean_vcoord_t) :: vc
      type(hgrid_t) :: grid
      real(wp) :: total_h(NBED, 3), eta(NBED, 3)
      integer :: i
      character(len=100) :: msg
      call make_slot(vc, grid, VCOORD_ZSTAR)
      eta = 0.0_wp
      do i = 1, NBED
         total_h(i, :) = WATER(i)
         vc%z_top(i, :) = DRAFT(i)
      end do
      call vc%compute_target_h(total_h, eta)
      do i = 1, NBED
         write (msg, "(a,f8.2,a,f8.1,a,2es11.3)") "water ", WATER(i), " m under ", DRAFT(i), &
            " m of draft: min, max target_h = ", minval(vc%target_h(i, 2, :)), &
            maxval(vc%target_h(i, 2, :))
         if (WATER(i) <= 0.0_wp) then
            call check(error, all(vc%target_h(i, 2, :) == H_MIN), &
                       "grounded column must be all fillers; "//trim(msg))
         else
            call check(error, minval(vc%target_h(i, 2, :)) > H_VANISHED .and. &
                       abs(sum(vc%target_h(i, 2, :)) - WATER(i)) <= 1.0e-12_wp, &
                       "thin cavity must conserve with every layer live; "//trim(msg))
         end if
         if (allocated(error)) exit
      end do
      total_h = 0.0_wp
      total_h(1, :) = 1.0_wp
      eta = 0.5_wp
      eta(1, :) = -1.5_wp
      vc%z_top = 500.0_wp
      call vc%compute_target_h(total_h, eta)
      if (.not. allocated(error)) then
         call check(error, all(vc%target_h(1, 2, :) == H_MIN), &
                    "a column drained by eta must be all fillers")
      end if
      if (.not. allocated(error)) then
         call check(error, minval(vc%target_h(2, 2, :)) >= H_MIN*(1.0_wp - 1.0e-12_wp) .and. &
                    abs(sum(vc%target_h(2, 2, :)) - 0.5_wp) <= 1.0e-12_wp, &
                    "a grounded column raised by eta must hold the water")
      end if
      call vc%destroy()
   end subroutine test_grounded_and_thin

   subroutine test_thin_matches_mom6(error)
      !! Water from none to a normal column over three beds and three profiles (75 layers growing
      !! from 1 m to a 5000 m total, the 10-layer list, uniform), at `eta = 0` and `±0.3 H`:
      !! finite, nothing under MOM6's floor `min(h_min, total/nz)`, the sum on `H + eta`, the
      !! documented bed fillers, and each layer on MOM6's column. The tolerance adds the module
      !! header's `n_f*h_min*|eta|/H` and, only where MOM6 keeps a bed cell in
      !! `(h_min, H_VANISHED]` that is a filler here, that cell's excess over `h_min`.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ_DEEP = 75
      real(wp), parameter :: WATER(NBED + 2) = [-5.0_wp, 0.0_wp, 1.0e-3_wp, 0.1_wp, 0.2_wp, &
                                                1.0_wp, 10.0_wp, 1000.0_wp]
      real(wp), parameter :: BEDS(3) = [3000.0_wp, 1100.0_wp, 1400.0_wp]
      real(wp), parameter :: ETA_FRAC(3) = [0.0_wp, 0.3_wp, -0.3_wp]
      real(wp), parameter :: GROWTH = 1.08388_wp
         !! Ratio of successive layers: 75 of them from 1 m sum to 5000 m.
      type(ocean_vcoord_t) :: vc
      type(hgrid_t) :: grid
      real(wp), allocatable :: dz(:), h_col(:), h_mom6(:)
      real(wp) :: total_h(NBED + 2, 3), eta(NBED + 2, 3), total, floor_h, slack, miss
      integer :: i, ib, ie, ip, k, nf, nk
      logical :: finite
      character(len=200) :: msg
      call grid%init(NBED, 1, 1, 1.0_wp, 1.0_wp)
      sweep: do ip = 1, 3
         nk = merge(NZ_DEEP, NZ, ip == 1)
         dz = [(H_REF_UNIFORM/real(NZ, wp), k=1, nk)]
         if (ip == 1) dz = [(GROWTH**(k - 1), k=1, nk)]
         if (ip == 2) dz = DZ_STRETCH
         if (allocated(h_mom6)) deallocate (h_mom6)
         allocate (h_mom6(nk))
         call vc%init(grid, nz_ml=nk)
         vc%coord_type = VCOORD_ZSTAR
         vc%zstar_h_min = H_MIN
         if (ip == 3) then
            vc%z_fixed_h_ref = H_REF_UNIFORM
         else
            call ocean_vcoord_set_z_fixed_profile(vc, dz)
         end if
         do ib = 1, size(BEDS)
            do ie = 1, size(ETA_FRAC)
               do i = 1, size(WATER)
                  total_h(i, :) = WATER(i)
                  vc%z_top(i, :) = BEDS(ib) - WATER(i)
                  eta(i, :) = ETA_FRAC(ie)*max(WATER(i), 0.0_wp)
               end do
               call vc%compute_target_h(total_h, eta)
               do i = 1, size(WATER)
                  h_col = vc%target_h(i, 2, :)
                  total = total_h(i, 2) + eta(i, 2)
                  finite = all(ieee_is_finite(h_col))
                  write (msg, "(a,i0,a,f7.1,a,es9.2,a,es9.2,a,es10.3,a,es10.3)") "profile ", ip, &
                     ", bed ", BEDS(ib), " m, water ", WATER(i), " m, eta ", eta(i, 2), &
                     " m: min(h) = ", minval(h_col), ", sum(h) - total = ", sum(h_col) - total
                  if (WATER(i) <= 0.0_wp) then
                     call check(error, finite .and. all(h_col == H_MIN), &
                                "a grounded column must be all fillers; "//trim(msg))
                     if (allocated(error)) exit sweep
                     cycle
                  end if
                  floor_h = min(H_MIN, total/real(nk, wp))
                  call check(error, finite .and. &
                             minval(h_col) >= floor_h*(1.0_wp - 1.0e-12_wp) .and. &
                             abs(sum(h_col) - total) <= 1.0e-13_wp*BEDS(ib), &
                             "floor or total broken; "//trim(msg))
                  if (allocated(error)) exit sweep
                  call mom6_zstar_column(dz, BEDS(ib), total, h_mom6)
                  nf = n_bed_fillers(dz, BEDS(ib), WATER(i))
                  slack = real(nf, wp)*H_MIN*abs(eta(i, 2))/WATER(i)
                  if (nf > 0) then
                     call check(error, maxval(abs(h_col(1:nf) - floor_h)) <= 1.0e-15_wp .and. &
                                maxval(h_mom6(1:nf)) <= H_VANISHED*(1.0_wp + ETA_FRAC(2)) &
                                + slack, &
                                "a documented bed filler is not one; "//trim(msg))
                     if (allocated(error)) exit sweep
                     slack = slack + maxval(h_mom6(1:nf)) - floor_h
                  end if
                  miss = maxval(abs(h_col - h_mom6))
                  write (msg, "(a,i0,a,f7.1,a,es9.2,a,es9.2,a,es10.3,a,es10.3)") "profile ", ip, &
                     ", bed ", BEDS(ib), " m, water ", WATER(i), " m, eta ", eta(i, 2), &
                     " m: off MOM6's column by ", miss, " m, allowed ", slack
                  call check(error, miss <= 1.0e-9_wp + slack, trim(msg))
                  if (allocated(error)) exit sweep
               end do
            end do
         end do
         call vc%destroy()
      end do sweep
      call vc%destroy()
   end subroutine test_thin_matches_mom6

   pure function n_bed_fillers(dz, depth, water) result(nf)
      !! Bed fillers by the documented rule: from the bed up, a layer is one where the squeezed
      !! height of its nominal top over the bed is at most `H_VANISHED` plus the fillers below.
      real(wp), intent(in) :: dz(:), depth, water
      integer :: nf
      integer :: k
      nf = 0
      do k = size(dz), 2, -1
         if ((depth - sum(dz(1:k - 1)))*water/depth > H_VANISHED + real(nf, wp)*H_MIN) exit
         nf = nf + 1
      end do
   end function n_bed_fillers

   subroutine test_no_draft_bitwise(error)
      !! `z_top = 0` reproduces the pre-draft kernel with `==`, on both profiles, on beds on, just
      !! above and just below the list's partial-cell threshold, a bed thinner than its fillers and
      !! a drained column. `sigma_shelf_zstar` without a shelf IS `zstar` because both names give
      !! this code path (`test_vcoord_parse`).
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: BEDS(NBED) = [1000.0_wp, 110.0_wp + H_VANISHED, 110.00016_wp, &
                                           110.00014_wp, 237.3_wp, 3.0e-4_wp]
      real(wp), parameter :: ETAS(5) = [0.0_wp, 0.37_wp, -0.37_wp, 1.0e-10_wp, -4.2_wp]
      type(ocean_vcoord_t) :: vc
      type(hgrid_t) :: grid
      real(wp) :: total_h(NBED, 3), eta(NBED, 3), before(NBED, 3, NZ), zi(0:NZ), dz_uni
      integer :: i, ie, ip
      dz_uni = H_REF_UNIFORM/real(NZ, wp)
      do i = 1, NBED
         total_h(i, :) = BEDS(i)
      end do
      sweep: do ip = 1, 2
         call make_slot(vc, grid, VCOORD_ZSTAR, uniform=ip == 2)
         zi = vc%z_fixed_zi
         do ie = 1, size(ETAS)
            eta = ETAS(ie)
            call vc%compute_target_h(total_h, eta)
            call zstar_target_before_the_draft(before, total_h, eta, NBED, 3, NZ, dz_uni, &
                                               ip == 1, zi)
            call check(error, all(vc%target_h == before), trim(PROFILE(ip))// &
                       " profile: z_top = 0 must reproduce the zstar target bit for bit")
            if (allocated(error)) exit sweep
         end do
         call vc%destroy()
      end do sweep
      call vc%destroy()
   end subroutine test_no_draft_bitwise

   subroutine test_eta0_target(error)
      !! `ocean_vcoord_eta0_target` (closed-face mask, staircase check) carries the draft too: the
      !! same bits as the regrid target at `eta = 0`.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_vcoord_t) :: vc
      type(hgrid_t) :: grid
      real(wp) :: total_h(NBED, 3), eta(NBED, 3), tgt(NBED, 3, NZ)
      integer :: i
      call make_slot(vc, grid, VCOORD_ZSTAR)
      eta = 0.0_wp
      tgt = 0.0_wp
      do i = 1, NBED
         vc%z_top(i, :) = 0.5_wp*BED(i)
         total_h(i, :) = 0.5_wp*BED(i)
      end do
      call vc%compute_target_h(total_h, eta)
      call ocean_vcoord_eta0_target(vc, tgt, total_h, NBED, 3, NZ)
      call check(error, all(tgt == vc%target_h), &
                 "the eta = 0 target must be the regrid target under a draft")
      call vc%destroy()
   end subroutine test_eta0_target

   ! ------------------------------------------------------------------
   ! The seams. `validate_config` refuses this coordinate under a cavity, so these go through
   ! the setup routines directly, in `engine_setup`'s order.
   ! ------------------------------------------------------------------

   function shelf_nml() result(nml)
      !! A 300 m flat draft over the west half of a 1000 m basin with a 450 m bank, four stretched
      !! layers, and an initial column trimmed to the ice load. The trim reads only the `lin_*`
      !! profile, so `[ocean.zinit] enable` stays off: its overlay needs a NetCDF build, and it
      !! would select the coordinate's seed by itself, without the cavity.
      character(len=:), allocatable :: nml
      character(len=1), parameter :: NL = new_line("a")
      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[grid]"//NL//"nx = 8"//NL//"ny = 6"//NL//"nghost = 2"//NL// &
            "dx = 1000.0"//NL//"dy = 1000.0"//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 4"//NL// &
            "[time]"//NL//"t_end = 3600.0"//NL//"dt_fixed = 60.0"//NL// &
            "[ocean.topo]"//NL//'topo_config = "seamount"'//NL//"max_depth = 1000.0"//NL// &
            "edge_depth = 450.0"//NL//"slope_scale = 2000.0"//NL// &
            "[ocean.ic]"//NL//"alpha_T = 0.2"//NL//"beta_S = 0.0"//NL// &
            "T_ref = 8.0"//NL//"S_ref = 35.0"//NL// &
            "[ocean.zinit]"//NL// &
            "lin_t_ref = 10.0"//NL//"lin_dt_dz = 0.0"//NL// &
            "lin_s_ref = 35.0"//NL//"lin_ds_dz = 0.0"//NL// &
            "[ocean.pgf]"//NL//'form = "fv_mom6"'//NL//"p_top_in_bc = true"//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = false"//NL//"n_inner = 8"//NL// &
            "[vcoord]"//NL//'vcoord_type = "sigma_shelf_zstar"'//NL// &
            'z_fixed_profile = "list"'//NL//"z_fixed_dz = [100.0, 200.0, 300.0, 400.0]"//NL// &
            "[ocean.cavity_dyn]"//NL//"enable = true"//NL//'draft_config = "flat"'//NL// &
            "draft_depth = 300.0"//NL//"draft_x1 = 4000.0"//NL// &
            "trim_ic_for_p_surf = true"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[output]"//NL//"output_to_file = false"//NL
   end function shelf_nml

   subroutine build_seeded(cfg, grid, state, ierr)
      !! `engine_setup` down to the seeded state: the slot (code, `zstar_h_min`, profile) before
      !! the seed; `vcoord%z_top` still zero, as `configure_ocean_cavity` runs after it.
      type(config_t), intent(out) :: cfg
      type(hgrid_t), intent(out) :: grid
      type(ocean_state_t), intent(out) :: state
      integer, intent(out) :: ierr
      call read_config_from_toml_string(shelf_nml(), cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call grid%init(8, 6, 2, cfg%dx, cfg%dy)
      call state%init_from_config(cfg, grid)
      state%vcoord%coord_type = VCOORD_ZSTAR
      state%vcoord%zstar_h_min = cfg%zstar_h_min
      call configure_ocean_z_fixed_profile(cfg, state)
      call ocean_state_seed_from_cfg(state, grid, cfg, ierr=ierr)
   end subroutine build_seeded

   subroutine ensure_comm()
      !! Set up the comm environment once, as the engine does before any collective.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   subroutine test_seed(error)
      !! The seeded `h_layer` is the target the first regrid computes, with the draft AND the
      !! trimmed free surface. Any other seed (the sigma split, or an `eta = 0` or draft-blind
      !! target) makes step 1 remap the initial T/S.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      real(wp), allocatable :: water(:, :), eta(:, :)
      character(len=100) :: msg
      integer :: ierr

      call ensure_comm()
      checks: block
         call build_seeded(cfg, grid, state, ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the shelf input must seed")
         if (allocated(error)) exit checks
         water = state%barotropic%b - state%metrics%z_draft
         eta = state%barotropic%h - water
         ! Not vacuous: iced and ice-free columns, a trim, and a bed filler.
         call check(error, maxval(state%metrics%z_draft) > 299.0_wp .and. &
                    minval(state%metrics%z_draft) <= 0.0_wp .and. &
                    maxval(abs(eta)) > 0.05_wp .and. &
                    any(state%multilayer%h_layer(:, :, 1) <= H_VANISHED), &
                    "the fixture must have a calving front, a trimmed eta and a bed filler")
         if (allocated(error)) exit checks
         state%vcoord%z_top = state%metrics%z_draft
         call state%vcoord%compute_target_h(water, eta)
         write (msg, "(a,es10.3,a)") "seeded h_layer is off the first regrid target by ", &
            maxval(abs(state%multilayer%h_layer - state%vcoord%target_h)), " m"
         call check(error, maxval(abs(state%multilayer%h_layer - state%vcoord%target_h)) &
                    <= 1.0e-9_wp, trim(msg))
      end block checks
      call state%destroy()
   end subroutine test_seed

   subroutine test_staircase(error)
      !! The open-staircase check counts steps on the running coordinate's own target. The bed
      !! steps by 1 mm across a nominal interface (300 m) under a 270 m draft: `z_fixed` keeps that
      !! millimetre as a live partial cell, a step, while the squeeze takes it to 0.1 mm, below the
      !! live threshold, no step. A real step (300 m to 700 m) must still warn.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: LOG_NAME = "sigma_shelf_zstar_staircase.log"
      real(wp), parameter :: Z_ICE = 270.0009_wp
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      integer :: ierr
      logical :: warned

      call ensure_comm()
      call delete_file(LOG_NAME)
      checks: block
         call build_seeded(cfg, grid, state, ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the shelf input must seed")
         if (allocated(error)) exit checks
         call configure_ocean_bt_split(cfg, state, grid, 0)
         state%metrics%dy_cu = 1000.0_wp
         state%metrics%dx_cv = 1000.0_wp
         state%vcoord%z_top = Z_ICE

         call warns_over(300.001_wp, warned)
         call check(error,.not. warned, &
                    "a sliver the squeeze makes a filler is not a step of this coordinate")
         if (allocated(error)) exit checks

         state%vcoord%coord_type = VCOORD_Z_FIXED
         call warns_over(300.001_wp, warned)
         call check(error, ierr /= OCEAN_STATUS_OK, &
                    "control: the same bed IS a step on z_fixed (refused)")
         if (allocated(error)) exit checks

         state%vcoord%coord_type = VCOORD_ZSTAR
         call warns_over(700.0_wp, warned)
         call check(error, warned .and. ierr == OCEAN_STATUS_OK, &
                    "a real bed step under the ice must still warn")
      end block checks
      call delete_file(LOG_NAME)
      call state%destroy()

   contains

      subroutine warns_over(bed_east, found)
         !! Run the check over a 300 m bed stepping to `bed_east`; `found`: did it warn?
         real(wp), intent(in) :: bed_east
         logical, intent(out) :: found
         state%dyn%bt_work%bt_H_ref = 300.0_wp - Z_ICE
         state%dyn%bt_work%bt_H_ref(7:, :) = bed_east - Z_ICE
         call global_logger%configure_file_output(LOG_NAME)
         call configure_ocean_closed_faces(cfg, state, grid, 0, ierr=ierr)
         call global_logger%close_log_file()
         found = log_contains(LOG_NAME, "over a stepped bed")
         call delete_file(LOG_NAME)
      end subroutine warns_over

   end subroutine test_staircase

   function log_contains(fname, marker) result(found)
      !! Does the log file `fname` hold a line containing `marker`?
      character(len=*), intent(in) :: fname, marker
      logical :: found
      integer :: u, ios
      character(len=8192) :: line
      found = .false.
      open (newunit=u, file=fname, status="old", action="read", iostat=ios)
      if (ios /= 0) return
      do
         read (u, "(a)", iostat=ios) line
         if (ios /= 0) exit
         if (index(line, marker) > 0) then
            found = .true.
            exit
         end if
      end do
      close (u)
   end function log_contains

   subroutine delete_file(fname)
      !! Remove the scratch log.
      character(len=*), intent(in) :: fname
      integer :: u, ios
      open (newunit=u, file=fname, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
   end subroutine delete_file

end module test_ocean_vcoord_sigma_shelf_zstar
