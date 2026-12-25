!! The ice ledger's resets leave no value of the previous step or run behind.
!!
!! nvfortran 26.9 does not reset a derived type's default-initialised ARRAY components through its empty
!! structure constructor (`x = some_t()`), so the ledger clears its table (`ice_ledger_tab_t%reset`) and its EFP
!! values (`efp_zero`) one component at a time (`docs/codebase/GOTCHAS.md`).  These tests fail on any compiler if
!! a reset misses a component:
!!
!!   * `efp_zero_clears_every_component`: an `efp_t` filled with nonzero bits comes back all zero bits, and an
!!     accumulation after `efp_zero` equals the same accumulation from a fresh value.
!!   * `ledger_tab_reset_clears_every_component`: the same for the step table, so a component added to
!!     `ice_ledger_tab_t` and forgotten in `tab_reset` fails here.
!!   * `ledger_reset_then_step_matches_fresh`: one step, `reset`, a second step that probes only `therm1`; the
!!     table and every accumulator equal those of a fresh ledger that ran only the second step.
!!   * `ledger_clear_step_then_step_matches_fresh`: the same without `reset`, as `begin` runs two steps back to back:
!!     the table of the second step equals the fresh one.
!!
!! The steps are driven through `clear_step` (what `begin` runs) and `end_step` with the local EFP values set by
!! hand, so no ice state, device or engine is needed.
module test_ice_ledger_reset
   use, intrinsic :: iso_fortran_env, only: int8, int64, real64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_efp, only: efp_t, efp_zero, efp_from_real, efp_plus
   use rdb_ice_ledger_terms, only: ice_term_ledger_t, ice_ledger_tab_t, ice_lt_ix_state, ice_lt_ix_flux, &
                                   ICE_LT_NV, ICE_LT_NSTAGE, ICE_LT_THERM1
   implicit none
   private

   public :: collect_ice_ledger_reset_tests

   real(wp), parameter :: DT = 1800.0_wp

contains

   subroutine collect_ice_ledger_reset_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("efp_zero_clears_every_component", test_efp_zero), &
                  new_unittest("ledger_tab_reset_clears_every_component", test_tab_reset), &
                  new_unittest("ledger_reset_then_step_matches_fresh", test_reset_then_step), &
                  new_unittest("ledger_clear_step_then_step_matches_fresh", test_clear_step_then_step) &
                  ]
   end subroutine collect_ice_ledger_reset_tests

   subroutine test_efp_zero(error)
      type(error_type), allocatable, intent(out) :: error
      type(efp_t) :: a, b, fresh, arr(3)
      integer(int8), allocatable :: bytes(:)
      integer :: k

      ! every bit pattern of the object, whatever its components
      allocate (bytes(storage_size(a)/8))
      bytes = 1_int8
      a = transfer(bytes, a)
      call efp_zero(a)
      bytes = transfer(a, bytes)
      call check(error, all(bytes == 0_int8), "efp_zero leaves a nonzero bit")
      if (allocated(error)) return

      ! elemental over an array
      do k = 1, size(arr)
         arr(k) = efp_from_real(real(k, real64)*1.5e3_real64)
         arr(k)%poison = 2_int64
      end do
      call efp_zero(arr)
      do k = 1, size(arr)
         call check(error, all(arr(k)%v == 0_int64) .and. arr(k)%poison == 0_int64, "efp_zero on an array element")
         if (allocated(error)) return
      end do

      ! accumulate, reset, accumulate again: the same bins as one accumulation from a fresh value
      b = efp_from_real(7.25e9_real64)
      b%poison = 1_int64
      do k = 1, 5
         b = efp_plus(b, efp_from_real(real(k, real64)*3.1e4_real64))
      end do
      call efp_zero(b)
      do k = 1, 5
         b = efp_plus(b, efp_from_real(real(k, real64)*0.7_real64))
         fresh = efp_plus(fresh, efp_from_real(real(k, real64)*0.7_real64))
      end do
      call check(error, all(b%v == fresh%v) .and. b%poison == fresh%poison, &
                 "accumulating after efp_zero differs from a fresh accumulation")
   end subroutine test_efp_zero

   subroutine test_tab_reset(error)
      type(error_type), allocatable, intent(out) :: error
      type(ice_ledger_tab_t) :: t
      integer(int8), allocatable :: bytes(:)

      allocate (bytes(storage_size(t)/8))
      bytes = 1_int8
      t = transfer(bytes, t)
      call t%reset()
      bytes = transfer(t, bytes)
      call check(error, all(bytes == 0_int8), "ice_ledger_tab_t%reset leaves a nonzero bit: a component is missing")
   end subroutine test_tab_reset

   subroutine test_reset_then_step(error)
      type(error_type), allocatable, intent(out) :: error
      type(ice_term_ledger_t) :: twice, once

      call set_constants(twice)
      call set_constants(once)
      ! accumulate a full step, reset, accumulate a partial one
      call full_step(twice)
      call check(error, twice%valid .and. twice%nsteps == 1.0_wp, "the full step closed")
      if (allocated(error)) return
      call twice%reset()
      call partial_step(twice)
      ! the partial one alone
      call partial_step(once)

      call check_same_tab(error, once%tab, twice%tab, "after reset")
      if (allocated(error)) return
      call check(error, same_bits(reshape(once%cum_res, [size(once%cum_res)]), &
                                  reshape(twice%cum_res, [size(twice%cum_res)])), "cum_res after reset")
      if (allocated(error)) return
      call check(error, same_bits(once%cum_scale, twice%cum_scale), "cum_scale after reset")
      if (allocated(error)) return
      call check(error, same_bits(once%worst, twice%worst), "worst after reset")
      if (allocated(error)) return
      call check(error, same_bits(once%cum_clip, twice%cum_clip), "cum_clip after reset")
      if (allocated(error)) return
      call check(error, same_bits(once%cum_zap, twice%cum_zap), "cum_zap after reset")
      if (allocated(error)) return
      call check(error, same_bits([once%cum_snow_reset, once%nsteps], [twice%cum_snow_reset, twice%nsteps]), &
                 "cum_snow_reset or nsteps after reset")
   end subroutine test_reset_then_step

   subroutine test_clear_step_then_step(error)
      type(error_type), allocatable, intent(out) :: error
      type(ice_term_ledger_t) :: twice, once

      call set_constants(twice)
      call set_constants(once)
      call full_step(twice)
      call partial_step(twice)
      call partial_step(once)
      call check(error, twice%nsteps == 2.0_wp, "both steps closed")
      if (allocated(error)) return
      call check_same_tab(error, once%tab, twice%tab, "after a full step")
   end subroutine test_clear_step_then_step

   subroutine set_constants(L)
      type(ice_term_ledger_t), intent(inout) :: L

      L%dt = DT
      L%rhoi = 917.0_wp
      L%rhos = 330.0_wp
      L%lfresh = 3.34e5_wp
      L%sref = 4.0_wp
   end subroutine set_constants

   subroutine full_step(L)
      !! Every probe, the sources and the clip record booked, every local value nonzero: every value of the table
      !! is set.
      type(ice_term_ledger_t), intent(inout) :: L
      integer :: k

      call L%clear_step()
      do k = 1, ICE_LT_NV
         L%lv(k) = efp_from_real(1.0e3_real64*real(k, real64) + 0.375_real64)
      end do
      L%probed = .true.
      L%have_clip = .true.
      L%with_sources = .true.
      L%is_open = .true.
      call L%end_step()
   end subroutine full_step

   subroutine partial_step(L)
      !! Only `begin` and `therm1` probed, no sources, no clip record, and the snow-reset and heat-bound values left
      !! at zero: every other value of the table must come out zero, whatever the previous step booked.
      type(ice_term_ledger_t), intent(inout) :: L
      integer :: q

      call L%clear_step()
      do q = 1, 3
         L%lv(ice_lt_ix_state(q, 0)) = efp_from_real(5.0e6_real64*real(q, real64))
         L%lv(ice_lt_ix_state(q, ICE_LT_THERM1)) = efp_from_real(5.0e6_real64*real(q, real64) + 12.5_real64)
         L%lv(ice_lt_ix_flux(q, ICE_LT_THERM1)) = efp_from_real(-2.0e-3_real64*real(q, real64))
      end do
      L%probed(0) = .true.
      L%probed(ICE_LT_THERM1) = .true.
      L%with_sources = .false.
      L%is_open = .true.
      call L%end_step()
   end subroutine partial_step

   subroutine check_same_tab(error, a, b, what)
      !! Bitwise equality of two tables, every component.
      type(error_type), allocatable, intent(out) :: error
      type(ice_ledger_tab_t), intent(in) :: a, b
      character(len=*), intent(in) :: what
      integer(int8), allocatable :: ba(:), bb(:)
      integer :: s

      allocate (ba(storage_size(a)/8), bb(storage_size(b)/8))
      ba = transfer(a, ba)
      bb = transfer(b, bb)
      if (all(ba == bb)) return
      do s = 1, ICE_LT_NSTAGE
         if (.not. same_bits(a%dstate(:, s), b%dstate(:, s))) then
            call check(error, .false., what//": a stale stage in the table (dstate of a stage the step did not probe)")
            return
         end if
      end do
      call check(error, .false., what//": the table differs from a fresh ledger's")
   end subroutine check_same_tab

   pure function same_bits(a, b) result(same)
      real(wp), intent(in) :: a(:), b(:)
      logical :: same
      integer(int8), allocatable :: ba(:), bb(:)

      ba = transfer(a, [0_int8])
      bb = transfer(b, [0_int8])
      same = size(ba) == size(bb)
      if (same) same = all(ba == bb)
   end function same_bits

end module test_ice_ledger_reset
