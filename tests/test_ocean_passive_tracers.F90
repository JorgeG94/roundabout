!! Unit tests for the tracers named by `[ocean.tracers] passive` (`rdb_ocean_passive_tracers`): the list
!! as written, the refusals, and registration with the starting concentration. Their transport is that of
!! the registry (`test_ocean_pseudo_salt`); runs are in `python/tests/test_passive_tracers.py`.
module test_ocean_passive_tracers
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use ocean_test_metrics, only: destroy_cartesian_metrics, make_cartesian_metrics
   use rdb_constants, only: wp
   use rdb_continuity, only: continuity_t, continuity_tracer_step_split
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_passive_tracers, only: ocean_passive_tracers_register, ocean_passive_tracers_seed, &
                                        parse_passive_tracers, passive_tracer_t
   use rdb_ocean_load_tracers, only: ocean_load_tracers_register
   use rdb_ocean_pseudo_salt, only: ocean_pseudo_salt_register
   use rdb_wombatlite_types, only: WL_NAME, WL_NTRACER
   implicit none
   private

   public :: collect_ocean_passive_tracers_tests

contains

   subroutine collect_ocean_passive_tracers_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("passive_list_is_read", test_list), &
                  new_unittest("passive_bad_lists_are_refused", test_refusals), &
                  new_unittest("passive_model_names_are_refused", test_model_names), &
                  new_unittest("passive_register_and_seed", test_register), &
                  new_unittest("passive_transport_conserves", test_transport) &
                  ]
   end subroutine collect_ocean_passive_tracers_tests

   subroutine test_list(error)
      type(error_type), allocatable, intent(out) :: error
      type(passive_tracer_t), allocatable :: list(:)
      character(len=:), allocatable :: reason
      character(len=60) :: padded

      call parse_passive_tracers("", list, reason)
      call check(error, size(list) == 0 .and. len(reason) == 0, "an empty list names no tracer")
      if (allocated(error)) return
      padded = "dye, cfc11: mol m-3: 2.5e-1,sf6:pmol l-1"
      call parse_passive_tracers(padded, list, reason)
      call check(error, len(reason), 0, "a good list is accepted")
      if (allocated(error)) return
      call check(error, size(list), 3, "three tracers")
      if (allocated(error)) return
      call check(error, list(1)%name == "dye" .and. list(1)%units == "1" .and. &
                 abs(list(1)%initial) <= 0.0_wp, "defaults: units 1, concentration 0")
      if (allocated(error)) return
      call check(error, list(2)%name == "cfc11" .and. list(2)%units == "mol m-3" .and. &
                 abs(list(2)%initial - 0.25_wp) <= 0.0_wp, "units and concentration")
      if (allocated(error)) return
      call check(error, list(3)%name == "sf6" .and. list(3)%units == "pmol l-1", "units alone")
   end subroutine test_list

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: BAD(9) = [character(len=40) :: &
                                               "dye,", ",dye", "2dye", "my dye", "dye,dye", "temperature", &
                                               "load_001", "dye:1:lots", "a,b,c,d,e,f,g,h,i"]
      type(passive_tracer_t), allocatable :: list(:)
      character(len=:), allocatable :: reason
      integer :: n

      do n = 1, size(BAD)
         call parse_passive_tracers(BAD(n), list, reason)
         call check(error, len(reason) > 0 .and. size(list) == 0, "refused: "//trim(BAD(n)))
         if (allocated(error)) return
      end do
   end subroutine test_refusals

   subroutine test_model_names(error)
      !! A name the model registers itself is refused, whether or not that tracer is on: the list in
      !! `rdb_ocean_passive_tracers` is a copy, compared here with the registry and with `WL_NAME`.
      type(error_type), allocatable, intent(out) :: error
      type(passive_tracer_t), allocatable :: list(:)
      character(len=:), allocatable :: reason
      type(multilayer_state_t) :: ms
      type(hgrid_t) :: grid
      integer :: n

      do n = 1, WL_NTRACER
         call parse_passive_tracers(trim(WL_NAME(n)), list, reason)
         call check(error, len(reason) > 0, "a WOMBAT-lite name is taken: "//trim(WL_NAME(n)))
         if (allocated(error)) return
      end do
      call grid%init(4, 3, 2, 1000.0_wp, 1000.0_wp)
      ms%nz_ml = 3
      call ms%init(grid, with_ideal_age=.true.)
      call ocean_pseudo_salt_register(ms, grid)
      call ocean_load_tracers_register(ms, grid, 2)
      do n = 1, size(ms%tracers)
         call parse_passive_tracers(trim(ms%tracers(n)%name), list, reason)
         call check(error, len(reason) > 0, "a registered name is taken: "//trim(ms%tracers(n)%name))
         if (allocated(error)) return
      end do
      call ms%destroy()
   end subroutine test_model_names

   subroutine test_register(error)
      type(error_type), allocatable, intent(out) :: error
      type(passive_tracer_t), allocatable :: list(:)
      character(len=:), allocatable :: reason
      type(multilayer_state_t) :: ms
      type(hgrid_t) :: grid
      integer :: n_before

      call grid%init(4, 3, 2, 1000.0_wp, 1000.0_wp)
      ms%nz_ml = 3
      call ms%init(grid)
      n_before = size(ms%tracers)
      call parse_passive_tracers("dye:kg m-3:1.5, blank", list, reason)
      call ocean_passive_tracers_register(list, ms, grid)
      call ocean_passive_tracers_seed(list, ms)
      call check(error, size(ms%tracers), n_before + 2, "two tracers more")
      if (allocated(error)) return
      call check(error, ms%tracers(list(1)%idx)%name == "dye" .and. ms%tracers(list(1)%idx)%units == "kg m-3", &
                 "name and units are in the registry")
      if (allocated(error)) return
      call check(error, all(abs(ms%tracers(list(1)%idx)%c - 1.5_wp) <= 0.0_wp) .and. &
                 all(abs(ms%tracers(list(2)%idx)%c) <= 0.0_wp), "the starting concentration, ghosts included")
      if (allocated(error)) return
      call check(error, abs(ms%tracers(list(1)%idx)%eos_coeff) <= 0.0_wp, "no effect on density")
      call ms%destroy()
   end subroutine test_register

   subroutine test_transport(error)
      !! 50 transport steps of a patch of dye in a closed basin: its amount is that of the start to
      !! round-off, it spreads, no new extreme appears, and a uniform tracer stays uniform.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 24, NY = 12, NG = 3, NZ = 3
      real(wp), parameter :: DYE = 2.0_wp, EVEN = 1.5_wp
      type(passive_tracer_t), allocatable :: list(:)
      character(len=:), allocatable :: reason
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(ocean_metrics_t) :: metrics
      type(hgrid_t) :: grid
      real(wp) :: before, after
      integer :: i, j, k, n

      call grid%init(NX, NY, NG, 1.0_wp, 1.0_wp)
      call make_cartesian_metrics(metrics, grid)
      ms%nz_ml = NZ
      call ms%init(grid)
      call ct%init(grid, nz_ml=NZ)
      ms%h_layer = 10.0_wp
      ms%u_face_x_layer = 0.0_wp
      ms%v_face_y_layer = 0.0_wp
      ! Interior faces only: nothing crosses the walls.
      do k = 1, NZ
         do j = NG + 1, NG + NY
            do i = NG + 2, NG + NX
               ms%u_face_x_layer(i, j, k) = 0.3_wp*sin(0.4_wp*real(i + j*k, wp))
            end do
         end do
         do j = NG + 2, NG + NY
            do i = NG + 1, NG + NX
               ms%v_face_y_layer(i, j, k) = 0.3_wp*cos(0.4_wp*real(i*k + j, wp))
            end do
         end do
      end do
      call parse_passive_tracers("dye, even:1:1.5", list, reason)
      call ocean_passive_tracers_register(list, ms, grid)
      call ocean_passive_tracers_seed(list, ms)
      ms%tracers(list(1)%idx)%c(NG + 5:NG + 10, NG + 4:NG + 8, :) = DYE
      before = amount(ms, list(1)%idx)

      !$acc enter data copyin(ms, ct)
      call ms%enter_data()
      call ct%enter_data()
      do n = 1, 50
         call continuity_tracer_step_split(grid, metrics, ct, ms, 0.05_wp)
      end do
      call ct%exit_data()
      call ms%exit_data()
      !$acc exit data delete(ms, ct)

      after = amount(ms, list(1)%idx)
      associate (c => ms%tracers(list(1)%idx)%c(NG + 1:NG + NX, NG + 1:NG + NY, :), &
                 e => ms%tracers(list(2)%idx)%c(NG + 1:NG + NX, NG + 1:NG + NY, :))
         checks: block
            call check(error, abs(after - before) <= 1.0e-12_wp*before, "the amount of dye is kept")
            if (allocated(error)) exit checks
            call check(error, count(c > 1.0e-6_wp) > 6*5*NZ, "the dye spreads")
            if (allocated(error)) exit checks
            call check(error, minval(c) >= -1.0e-12_wp .and. maxval(c) <= DYE + 1.0e-12_wp, "no new extreme")
            if (allocated(error)) exit checks
            call check(error, maxval(abs(e - EVEN)) <= 1.0e-12_wp, "a uniform tracer stays uniform")
         end block checks
      end associate
      call ct%destroy()
      call ms%destroy()
      call destroy_cartesian_metrics(metrics)

   contains

      real(wp) function amount(state, idx)
         !! Thickness times concentration, summed over the physical cells.
         type(multilayer_state_t), intent(in) :: state
         integer, intent(in) :: idx

         amount = sum(state%h_layer(NG + 1:NG + NX, NG + 1:NG + NY, :)* &
                      state%tracers(idx)%c(NG + 1:NG + NX, NG + 1:NG + NY, :))
      end function amount
   end subroutine test_transport

end module test_ocean_passive_tracers
