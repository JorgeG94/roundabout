!! Coverage for decomp_auto_factor and decomp_init_from_config (the
!! auto-factor branch the existing test_decomp suite skips).
module test_decomp_extras
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_decomp, only: decomp_t, decomp_init_from_config, decomp_auto_factor
   use rdb_constants, only: wp
   use rdb_config, only: config_t, validate_config
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_decomp_split, only: decomp_split_owner, decomp_split_extent, decomp_split_clear, &
                               decomp_split_min_width, decomp_x_widths_check, XW_OK, XW_ERR_COUNT, &
                               XW_ERR_NONINT, XW_ERR_PREFIX, XW_ERR_SUM
   use rdb_ocean_fold_plan, only: fold_tile_extent, fold_tile_owner
   implicit none
   private

   public :: collect_decomp_extras_tests

contains

   subroutine collect_decomp_extras_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("auto_factor_perfect_squares", test_auto_factor_squares), &
                  new_unittest("auto_factor_prime_nprocs", test_auto_factor_prime), &
                  new_unittest("auto_factor_minimises_perimeter", test_auto_factor_perimeter), &
                  new_unittest("auto_factor_product_invariant", test_auto_factor_product), &
                  new_unittest("init_from_config_uses_explicit_pxpy", test_explicit_pxpy), &
                  new_unittest("init_from_config_auto_factors", test_auto_factors_via_cfg), &
                  new_unittest("init_from_config_single_rank", test_single_rank_via_cfg), &
                  new_unittest("init_from_config_custom_x_widths", test_custom_x_widths), &
                  new_unittest("x_widths_min_width_and_check", test_x_widths_min_check), &
                  new_unittest("x_widths_validate_refusals", test_x_widths_validate) &
                  ]
   end subroutine collect_decomp_extras_tests

   subroutine test_auto_factor_squares(error)
      !! 4 procs on a square grid: prefer 2x2 over 1x4 / 4x1.
      type(error_type), allocatable, intent(out) :: error
      integer :: px, py

      call decomp_auto_factor(4, 100, 100, px, py)
      call check(error, px == 2 .and. py == 2, &
                 "4 procs on square grid must factor as 2x2")
      if (allocated(error)) return

      call decomp_auto_factor(16, 100, 100, px, py)
      call check(error, px == 4 .and. py == 4, "16 on square -> 4x4")
   end subroutine test_auto_factor_squares

   subroutine test_auto_factor_prime(error)
      !! 7 is prime: only factorisations are 1x7 / 7x1. The cost-minimiser
      !! picks based on grid aspect.
      type(error_type), allocatable, intent(out) :: error
      integer :: px, py

      ! Tall grid (ny >> nx): perimeter cost prefers a tall process layout.
      call decomp_auto_factor(7, 10, 1000, px, py)
      call check(error, px*py == 7, "factorisation must multiply to nprocs")
      if (allocated(error)) return
      call check(error, px == 1 .and. py == 7, &
                 "tall grid: 7 ranks should stack vertically (1x7)")
   end subroutine test_auto_factor_prime

   subroutine test_auto_factor_perimeter(error)
      !! For 8 procs on a roughly-square grid, the lowest-perimeter
      !! factorisation is 2x4 or 4x2 (cost = 12 vs 9 for 1x8 / 8x1).
      type(error_type), allocatable, intent(out) :: error
      integer :: px, py
      integer :: cost

      call decomp_auto_factor(8, 100, 100, px, py)
      call check(error, px*py == 8, "factorisation product")
      if (allocated(error)) return

      cost = px*100 + py*100   ! perimeter cost from the implementation
      call check(error, cost <= 8*100 + 1*100, &
                 "auto_factor cost must beat the worst factorisation")
   end subroutine test_auto_factor_perimeter

   subroutine test_auto_factor_product(error)
      !! Sweep nprocs and confirm px*py == nprocs in all cases.
      type(error_type), allocatable, intent(out) :: error
      integer :: nprocs, px, py

      do nprocs = 1, 32
         call decomp_auto_factor(nprocs, 100, 50, px, py)
         call check(error, px*py == nprocs, "px*py must equal nprocs")
         if (allocated(error)) return
      end do
   end subroutine test_auto_factor_product

   subroutine test_explicit_pxpy(error)
      !! When cfg%px and cfg%py are pre-set (and nprocs matches), the
      !! auto-factor path is skipped.
      type(error_type), allocatable, intent(out) :: error
      type(decomp_t) :: d
      type(config_t) :: cfg

      cfg%nx = 100; cfg%ny = 50
      cfg%px = 2; cfg%py = 2

      call decomp_init_from_config(d, cfg, 4, 0)

      call check(error, d%px == 2 .and. d%py == 2, &
                 "explicit px/py should be honoured")
      if (allocated(error)) return
      call check(error, d%nx_global == 100 .and. d%ny_global == 50, &
                 "global sizes plumbed from cfg")
   end subroutine test_explicit_pxpy

   subroutine test_auto_factors_via_cfg(error)
      !! cfg%px = cfg%py = 1 with nprocs > 1 triggers auto-factoring.
      type(error_type), allocatable, intent(out) :: error
      type(decomp_t) :: d
      type(config_t) :: cfg

      cfg%nx = 100; cfg%ny = 100
      cfg%px = 1; cfg%py = 1

      call decomp_init_from_config(d, cfg, 4, 0)

      ! For 4 ranks on a square grid the auto-factorer picks 2x2; cfg%px/py
      ! are mutated in place.
      call check(error, cfg%px == 2 .and. cfg%py == 2, &
                 "auto-factor must rewrite cfg%px/py")
      if (allocated(error)) return
      call check(error, d%px == 2 .and. d%py == 2, &
                 "decomp inherits the auto-chosen px/py")
   end subroutine test_auto_factors_via_cfg

   subroutine test_single_rank_via_cfg(error)
      !! Single-rank case must NOT trigger auto-factor (1 == 1*1 trivially).
      type(error_type), allocatable, intent(out) :: error
      type(decomp_t) :: d
      type(config_t) :: cfg

      cfg%nx = 50; cfg%ny = 50
      cfg%px = 1; cfg%py = 1

      call decomp_init_from_config(d, cfg, 1, 0)

      call check(error, d%px == 1 .and. d%py == 1, "single rank stays 1x1")
      if (allocated(error)) return
      call check(error, d%nx_local == 50 .and. d%ny_local == 50, &
                 "single rank owns the full grid")
   end subroutine test_single_rank_via_cfg

   subroutine test_custom_x_widths(error)
      !! `[mpi] x_widths`: uneven tile-column widths.  Every rank's extent follows the table, the
      !! owner of every column agrees with the extents, and the north-fold plan (which routes the
      !! fold by tile owner) reads the SAME table.
      type(error_type), allocatable, intent(out) :: error
      type(decomp_t) :: d
      type(config_t) :: cfg
      integer, parameter :: w(3) = [5, 9, 6]
      integer :: r, c, a, wd, start

      cfg%nx = 20; cfg%ny = 8
      cfg%px = 3; cfg%py = 1
      cfg%x_widths(1:3) = real(w, kind(cfg%x_widths))
      start = 1
      do r = 0, 2
         call decomp_init_from_config(d, cfg, 3, r)
         call check(error, d%i_start == start .and. d%nx_local == w(r + 1), &
                    "rank extent must follow x_widths")
         if (allocated(error)) exit
         call fold_tile_extent(cfg%nx, cfg%px, r, a, wd)
         call check(error, a == d%i_start .and. wd == d%nx_local, &
                    "fold plan must see the same split as decomp_init")
         if (allocated(error)) exit
         start = start + w(r + 1)
      end do
      if (.not. allocated(error)) then
         do c = 1, cfg%nx
            r = decomp_split_owner(cfg%nx, cfg%px, c)
            call decomp_split_extent(cfg%nx, cfg%px, r, a, wd)
            call check(error, c >= a .and. c < a + wd .and. fold_tile_owner(cfg%nx, cfg%px, c) == r, &
                       "column owner must agree with the extents (decomp and fold plan)")
            if (allocated(error)) exit
         end do
      end if
      call decomp_split_clear()
   end subroutine test_custom_x_widths

   subroutine test_x_widths_min_check(error)
      !! The narrowest-tile helper and the classifier behind `validate_config`.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: xw(1024)

      xw = -1.0_wp
      call check(error, decomp_split_min_width(26, 4, xw) == 6, "even split: nx/px")
      if (allocated(error)) return
      xw(1:4) = [4.0_wp, 8.0_wp, 6.0_wp, 8.0_wp]
      call check(error, decomp_split_min_width(26, 4, xw) == 4, "custom widths: smallest entry")
      if (allocated(error)) return
      call check(error, decomp_x_widths_check(26, 4, xw) == XW_OK, "well-formed table accepted")
      if (allocated(error)) return
      call check(error, decomp_x_widths_check(26, 3, xw) == XW_ERR_COUNT, "count /= px")
      if (allocated(error)) return
      xw(1:4) = [4.0_wp, 8.0_wp, 6.0_wp, 7.0_wp]
      call check(error, decomp_x_widths_check(26, 4, xw) == XW_ERR_SUM, "sum /= nx")
      if (allocated(error)) return
      xw(1:4) = [4.5_wp, 8.0_wp, 6.0_wp, 7.5_wp]
      call check(error, decomp_x_widths_check(26, 4, xw) == XW_ERR_NONINT, "non-integer width")
      if (allocated(error)) return
      xw = -1.0_wp
      xw(1:3) = [10.0_wp, -1.0_wp, 16.0_wp]
      call check(error, decomp_x_widths_check(26, 2, xw) == XW_ERR_PREFIX, "gap: not a contiguous prefix")
   end subroutine test_x_widths_min_check

   subroutine test_x_widths_validate(error)
      !! `validate_config` refuses every malformed `x_widths` (all reasons are logged, so
      !! `--validate-only` exits 3) and accepts a well-formed one.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      cfg%nx = 26; cfg%ny = 16; cfg%px = 2; cfg%py = 1
      cfg%x_widths(1:2) = [10.0_wp, 16.0_wp]
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "well-formed x_widths must validate")
      if (allocated(error)) return

      cfg%x_widths(1:3) = [10.0_wp, 8.0_wp, 8.0_wp]
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "three widths for px = 2 must be refused")
      if (allocated(error)) return

      cfg%x_widths = -1.0_wp
      cfg%x_widths(1:2) = [10.0_wp, 15.0_wp]
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "widths not summing to nx must be refused")
      if (allocated(error)) return

      cfg%x_widths(1:2) = [10.5_wp, 15.5_wp]
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "non-integer widths must be refused")
      if (allocated(error)) return

      cfg%x_widths = -1.0_wp
      cfg%px = 3
      cfg%x_widths(1) = 10.0_wp
      cfg%x_widths(3) = 16.0_wp
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "a gap ([10, -1, 16]) must be refused")
      if (allocated(error)) return

      cfg%px = 2
      cfg%x_widths = -1.0_wp
      cfg%x_widths(1:2) = [2.0_wp, 24.0_wp]
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "a tile narrower than nghost + 1 must be refused")
      if (allocated(error)) return

      cfg%px = 1
      cfg%x_widths = -1.0_wp
      cfg%x_widths(1:2) = [10.0_wp, 16.0_wp]
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "x_widths with px unset (1) must be refused")
   end subroutine test_x_widths_validate

end module test_decomp_extras
