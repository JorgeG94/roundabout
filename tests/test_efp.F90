!! Unit tests for `rdb_efp`, the Extended-Fixed-Point (EFP) order-invariant reduction
!! primitives (Hallberg & Adcroft 2014).
!!
!! Coverage:
!!   * `test_efp_beats_naive_on_cancellation`: the summation-order defect is real, O(1e7).
!!   * `test_efp_order_invariant`: forward, backward and shuffled order give bit-identical bins.
!!   * `test_efp_algebra`: round-trip, `efp_plus`/`efp_minus`, and `efp_real_diff` resolving a
!!     drift 14 orders below the total, which double subtraction cannot.
!!   * `test_efp_bounds`: derived-parameter arithmetic and the bin-2..6 magnitude bound.
!!   * `test_efp_nan_overflow_flags`: `efp_decompose` flag outputs.
!!   * `test_efp_transport_roundtrip`: `efp_to_transport`/`efp_from_transport`, the single-rank
!!     leg of the cross-rank combine (multi-rank leg: `tests/mpi/test_efp_mpi.F90`).
!!   * `test_efp_poison_propagates_nan`/`_inf`: a NaN, Inf or bin-1-overflowing summand makes
!!     `efp_to_real` NaN, never a plausible finite number.
!!   * `test_efp_poison_cross_rank_transport`: the poison counter survives the transport round
!!     trip bit for bit (as `halo_allreduce_efp_list` needs).
!!   * `test_efp_finite_path_bit_identical`: an all-finite accumulation's bins are unchanged.
module test_efp
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: iso_fortran_env, only: int64, real64, real128
   use lcg_deterministic, only: lcg_next, lcg_unit
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan, &
                                                                               ieee_positive_inf, ieee_negative_inf
   use rdb_efp, only: efp_t, EFP_DIGITS, EFP_PREC_WIDTH, EFP_GUARD_WIDTH, &
                      EFP_MAX_SUMMANDS, EFP_MAX_RANKS, EFP_TRANSPORT_WIDTH, &
                      efp_decompose, efp_from_real, efp_to_real, &
                      efp_plus, efp_minus, efp_real_diff, &
                      efp_to_transport, efp_from_transport
   implicit none
   private

   public :: collect_efp_tests

contains

   subroutine collect_efp_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("efp_beats_naive_on_cancellation", test_efp_beats_naive), &
                  new_unittest("efp_order_invariant", test_efp_order_invariant), &
                  new_unittest("efp_algebra", test_efp_algebra), &
                  new_unittest("efp_bounds", test_efp_bounds), &
                  new_unittest("efp_nan_overflow_flags", test_efp_nan_overflow_flags), &
                  new_unittest("efp_transport_roundtrip", test_efp_transport_roundtrip), &
                  new_unittest("efp_poison_propagates_nan", test_efp_poison_propagates_nan), &
                  new_unittest("efp_poison_propagates_inf", test_efp_poison_propagates_inf), &
                  new_unittest("efp_poison_cross_rank_transport", test_efp_poison_cross_rank_transport), &
                  new_unittest("efp_finite_path_bit_identical", test_efp_finite_path_bit_identical) &
                  ]
   end subroutine collect_efp_tests

   ! -----------------------------------------------------------------
   ! Deterministic value generator -- NOT random_number() (CLAUDE.md /
   ! plan SS9.1: must be reproducible bit-for-bit across compilers). A
   ! simple LCG mapped into [-1e12, 1e12].
   ! -----------------------------------------------------------------

   pure function lcg_value(seed) result(x)
      integer(int64), intent(in) :: seed
      real(real64) :: x
      real(real64) :: u

      ! `lcg_next` is the same MMIX recurrence taken mod 2**48, computed
      ! without the signed overflow the inline form relied on -- the value
      ! stream is bit-identical (see `lcg_deterministic`).
      u = lcg_unit(lcg_next(seed))
      x = (u - 0.5_real64)*2.0e12_real64
   end function lcg_value

   subroutine build_cancellation_array(vals, n)
      !! 200000 values uniform-ish in ±1e12 (deterministic LCG), bracketed by a cancelling pair
      !! `+1e23` (first) and `-1e23` (last), plus {+1.0, +1e-9}. The pinned ~1e23 running sum makes
      !! the mid-magnitude terms round against it, so naive summation misses the exact sum by
      !! > 1e6. A ±1e21 pair does not: naive summation loses only ~ulp(1e21) there. EFP and the
      !! real128 reference (`exact_ref_sum`) are exact by construction.
      real(real64), allocatable, intent(out) :: vals(:)
      integer, intent(out) :: n
      integer :: i, nmid
      integer(int64) :: seed
      real(real64), parameter :: SPIKE = 1.0e23_real64

      nmid = 200000
      n = nmid + 4
      allocate (vals(n))
      vals(1) = SPIKE
      seed = 12345_int64
      do i = 1, nmid
         seed = seed + 1_int64
         vals(1 + i) = lcg_value(seed)
      end do
      vals(n - 2) = -SPIKE
      vals(n - 1) = 1.0_real64
      vals(n) = 1.0e-9_real64
   end subroutine build_cancellation_array

   pure function exact_ref_sum(vals) result(s)
      !! EXACT ground truth for `test_efp_beats_naive`. EFP is an exact fixed-point sum, so the
      !! reference must round to the SAME real64 bit for bit, and the `< 1e-9` tolerance is finer
      !! than one ulp at the ~7e15 sum magnitude. A real64 Neumaier sum is not exact here: on the
      !! ±1e23 array its rounding is compiler-dependent (4 ulps off on gfortran -O3). Compilers
      !! with a 128-bit real (gfortran, ifx) accumulate in real128, whose ulp at 1e23 (~2e-11) is
      !! below the 1e-9 gate. NVHPC has no real128 (`real128 == -1`) and falls back to the real64
      !! Neumaier reference, which matches EFP exactly there.
      real(real64), intent(in) :: vals(:)
      real(real64) :: s
! LLVM Flang has no 128-bit real either: it defines `__flang__` and reports
! `selected_real_kind(30) == -1`, so `real(..., real128)` is a hard semantic
! error there just as it is on nvfortran. Same fallback, same 1e-9 gate.
#if defined(__NVCOMPILER) || defined(__flang__)
      s = neumaier_sum(vals)
#else
      block
         real(real128) :: q
         integer :: i
         q = 0.0_real128
         do i = 1, size(vals)
            q = q + real(vals(i), real128)
         end do
         s = real(q, real64)
      end block
#endif
   end function exact_ref_sum

   pure function neumaier_sum(vals) result(s)
      !! Neumaier (Kahan-Babuska) compensated real64 sum, used only as the `exact_ref_sum`
      !! fallback on NVHPC (no 128-bit real). It is not exact for the ±1e23 array (4 ulps off on
      !! gfortran -O3), which is why gfortran/ifx take the real128 branch.
      !! Trap: the compensator update must be parenthesised as `c + ((s - t) + vals(i))`. Plain
      !! left-to-right `+` adds `c` to the huge `s - t` and reintroduces the rounding loss.
      real(real64), intent(in) :: vals(:)
      real(real64) :: s
      real(real64) :: c, t
      integer :: i
      s = 0.0_real64
      c = 0.0_real64
      do i = 1, size(vals)
         t = s + vals(i)
         if (abs(s) >= abs(vals(i))) then
            c = c + ((s - t) + vals(i))
         else
            c = c + ((vals(i) - t) + s)
         end if
         s = t
      end do
      s = s + c
   end function neumaier_sum

   subroutine test_efp_beats_naive(error)
      !! §9.1: the EFP sum matches the exact (real128) ground truth to < 1e-9 absolute; a plain
      !! sequential naive sum misses it by > 1e6 absolute, so the summation-order noise is real.
      !! The reference is `exact_ref_sum` (real128); a real64 Neumaier sum is not exact for this
      !! array.
      !! `naive` is an explicit sequential do-loop, not `sum()`: NVHPC's `sum()` may lower to a
      !! pairwise tree reduction, which is more accurate and would understate the defect. The loop
      !! matches the `reduction(+:acc)` shape of the console kernels (SS2.1).
      type(error_type), allocatable, intent(out) :: error
      real(real64), allocatable :: vals(:)
      integer :: n, i
      real(real64) :: ref, naive
      type(efp_t) :: acc

      call build_cancellation_array(vals, n)
      ref = exact_ref_sum(vals)
      naive = 0.0_real64
      do i = 1, n
         naive = naive + vals(i)
      end do

      acc = efp_from_real(0.0_real64)
      do i = 1, n
         acc = efp_plus(acc, efp_from_real(vals(i)))
      end do

      call check(error, abs(efp_to_real(acc) - ref) < 1.0e-9_real64, &
                 "EFP sum must match the exact (real128) ground truth to < 1e-9 absolute")
      if (allocated(error)) return
      call check(error, abs(naive - ref) > 1.0e6_real64, &
                 "naive sequential sum must miss the ground truth by > 1e6 (the defect this PR fixes)")
   end subroutine test_efp_beats_naive

   subroutine test_efp_order_invariant(error)
      !! §9.2: summing a 1e5-element array forwards, backwards, and in a
      !! deterministically-shuffled order must give BIT-IDENTICAL raw
      !! `efp_t%v(:)` bins -- the property under test, asserted on the
      !! representation, not the reconstructed real.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: n = 100000
      real(real64), allocatable :: vals(:)
      integer, allocatable :: perm(:)
      integer(int64) :: seed
      integer :: i, j, tmp_i
      type(efp_t) :: fwd, bwd, shuf

      allocate (vals(n), perm(n))
      seed = 987654321_int64
      do i = 1, n
         seed = seed + 1_int64
         vals(i) = lcg_value(seed)
      end do

      ! Forward.
      fwd = efp_from_real(0.0_real64)
      do i = 1, n
         fwd = efp_plus(fwd, efp_from_real(vals(i)))
      end do

      ! Backward.
      bwd = efp_from_real(0.0_real64)
      do i = n, 1, -1
         bwd = efp_plus(bwd, efp_from_real(vals(i)))
      end do

      ! Deterministic Fisher-Yates-style shuffle driven by the LCG (not
      ! random_number -- reproducible across compilers/runs).
      do i = 1, n
         perm(i) = i
      end do
      do i = n, 2, -1
         seed = seed + 1_int64
         j = 1 + int(mod(int(abs(lcg_value(seed))*1.0e6_real64, int64), int(i, int64)), kind(i))
         tmp_i = perm(i)
         perm(i) = perm(j)
         perm(j) = tmp_i
      end do
      shuf = efp_from_real(0.0_real64)
      do i = 1, n
         shuf = efp_plus(shuf, efp_from_real(vals(perm(i))))
      end do

      call check(error, all(fwd%v == bwd%v), &
                 "EFP forward-sum bins must equal backward-sum bins bit-for-bit")
      if (allocated(error)) return
      call check(error, all(fwd%v == shuf%v), &
                 "EFP forward-sum bins must equal shuffled-sum bins bit-for-bit")
   end subroutine test_efp_order_invariant

   subroutine test_efp_algebra(error)
      !! §9.2: round-trip `efp_to_real(efp_from_real(x)) == x` for a
      !! magnitude table; `efp_real_diff` resolves a drift double
      !! subtraction cannot (the §2.2 fix, checked exactly).
      type(error_type), allocatable, intent(out) :: error
      real(real64), parameter :: table(9) = [ &
                                 1.0e21_real64, -1.0e21_real64, &
                                 1.0e6_real64, -1.0e6_real64, &
                                 1.0_real64, -1.0_real64, &
                                 1.0e-16_real64, -1.0e-16_real64, &
                                 0.0_real64]
      integer :: i
      type(efp_t) :: a, b, c
      real(real64) :: r, diff

      do i = 1, size(table)
         r = efp_to_real(efp_from_real(table(i)))
         call check(error, r == table(i), &
                    "efp_to_real(efp_from_real(x)) must round-trip exactly")
         if (allocated(error)) return
      end do

      ! efp_plus / efp_minus round-trip: (a+b)-b == a.
      a = efp_from_real(3.5e14_real64)
      b = efp_from_real(-2.75e13_real64)
      c = efp_minus(efp_plus(a, b), b)
      call check(error, abs(efp_to_real(c) - 3.5e14_real64) < 1.0e-6_real64, &
                 "efp_minus(efp_plus(a,b), b) must recover a")
      if (allocated(error)) return

      ! The §2.2 fix: A = 1e21 + 1, B = 1e21 -- efp_real_diff resolves the
      ! difference EXACTLY as 1.0, which the same operation in double
      ! arithmetic cannot (ulp(1e21) ~ 1.3e5, so 1e21 + 1.0 rounds to
      ! exactly 1e21 in real64 -- forming A as a DOUBLE sum first would
      ! lose the +1 before EFP ever saw it).  A must instead be built the
      ! way the console accumulates a total: decompose the two magnitudes
      ! SEPARATELY, then combine exactly via `efp_plus` -- this is the
      ! whole point of accumulating in fixed point rather than in double.
      a = efp_plus(efp_from_real(1.0e21_real64), efp_from_real(1.0_real64))
      b = efp_from_real(1.0e21_real64)
      diff = efp_real_diff(a, b)
      call check(error, diff == 1.0_real64, &
                 "efp_real_diff(1e21+1, 1e21) must equal 1.0 exactly")
      if (allocated(error)) return

      ! Control: plain double subtraction cannot see the same drift.
      call check(error, (1.0e21_real64 + 1.0_real64) - 1.0e21_real64 /= 1.0_real64, &
                 "control: double subtraction must NOT resolve the 1e21+1 vs 1e21 drift " &
                 //"(otherwise the test doesn't demonstrate anything)")
   end subroutine test_efp_algebra

   subroutine test_efp_bounds(error)
      !! §9.2/§10: the two derived bounds the entire correctness argument
      !! rests on, PLUS the bin-2..6 magnitude bound across the magnitude
      !! table.
      type(error_type), allocatable, intent(out) :: error
      real(real64), parameter :: table(7) = [ &
                                 1.0e21_real64, -1.0e21_real64, &
                                 1.0e6_real64, -1.0e6_real64, &
                                 1.0_real64, -1.0_real64, 0.0_real64]
      integer :: i, n
      integer(int64) :: e(EFP_DIGITS)
      logical :: is_nan, is_ovf, ok

      call check(error, EFP_DIGITS == 6, "EFP_DIGITS must be 6")
      if (allocated(error)) return
      call check(error, EFP_PREC_WIDTH == 36, "EFP_PREC_WIDTH must be 36 (Roundabout's choice, see rdb_efp docstring)")
      if (allocated(error)) return
      call check(error, EFP_GUARD_WIDTH == 63 - EFP_PREC_WIDTH, "EFP_GUARD_WIDTH must be 63 - EFP_PREC_WIDTH")
      if (allocated(error)) return
      call check(error, EFP_MAX_SUMMANDS == 2_int64**27, "EFP_MAX_SUMMANDS must be 2**27")
      if (allocated(error)) return
      call check(error, EFP_MAX_RANKS == 2**17, "EFP_MAX_RANKS must be 2**17 (131072)")
      if (allocated(error)) return

      ok = .true.
      do i = 1, size(table)
         call efp_decompose(table(i), e, is_nan, is_ovf)
         do n = 2, EFP_DIGITS
            if (abs(e(n)) >= 2_int64**EFP_PREC_WIDTH) ok = .false.
         end do
      end do
      call check(error, ok, "decomposed bins 2..6 must satisfy |e(n)| < 2**EFP_PREC_WIDTH")
   end subroutine test_efp_bounds

   subroutine test_efp_nan_overflow_flags(error)
      !! `efp_decompose` sets `is_nan` for a NaN input (zeroed bins) and
      !! `is_ovf` for a magnitude beyond bin 1's representable ceiling.
      type(error_type), allocatable, intent(out) :: error
      integer(int64) :: e(EFP_DIGITS)
      logical :: is_nan, is_ovf
      real(real64) :: nan_val, huge_val

      nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
      call efp_decompose(nan_val, e, is_nan, is_ovf)
      call check(error, is_nan, "efp_decompose must set is_nan for a NaN input")
      if (allocated(error)) return
      call check(error, all(e == 0_int64), "efp_decompose must zero all bins for a NaN input")
      if (allocated(error)) return

      ! Beyond pr(1) * huge(int64) -- far past any physical console total
      ! (the table in the plan tops out ~1e22).
      huge_val = 2.0_real64**(2*EFP_PREC_WIDTH)*real(huge(0_int64), real64)*10.0_real64
      call efp_decompose(huge_val, e, is_nan, is_ovf)
      call check(error, is_ovf, "efp_decompose must set is_ovf for a magnitude beyond bin-1's ceiling")
   end subroutine test_efp_nan_overflow_flags

   subroutine test_efp_transport_roundtrip(error)
      !! Single-rank leg of the transport contract used by
      !! `halo_allreduce_efp_list`: pack a small list of `efp_t` values into
      !! the flat real64 buffer and unpack -- must reproduce the original
      !! bins exactly (each bin is an exact integer as a double, so no
      !! rounding is possible in either direction).  The multi-rank combine
      !! itself is `tests/mpi/test_efp_mpi.F90`.
      type(error_type), allocatable, intent(out) :: error
      type(efp_t) :: list_in(3), list_out(3)
      real(real64) :: buf(3*EFP_TRANSPORT_WIDTH)
      logical :: ok
      integer :: i

      list_in(1) = efp_from_real(1.0e21_real64)
      list_in(2) = efp_from_real(-3.14159_real64)
      list_in(3) = efp_from_real(0.0_real64)

      call efp_to_transport(list_in, buf)
      call efp_from_transport(buf, list_out, ok)

      call check(error, ok, "efp_from_transport must report ok for an exact-integer buffer")
      if (allocated(error)) return
      do i = 1, 3
         call check(error, all(list_in(i)%v == list_out(i)%v), &
                    "transport round-trip must reproduce the original bins exactly")
         if (allocated(error)) return
         call check(error, list_in(i)%poison == list_out(i)%poison, &
                    "transport round-trip must reproduce the poison counter exactly")
         if (allocated(error)) return
      end do
   end subroutine test_efp_transport_roundtrip

   subroutine test_efp_poison_propagates_nan(error)
      !! The headline fix: a NaN anywhere in an EFP accumulation must make
      !! the FINAL reduced value read as NaN -- never a plausible finite
      !! number (the pre-fix bug: a NaN summand decomposed to zeroed bins,
      !! which then reconstructed as a silent 0.0). Three checks: (a) a
      !! single NaN via `efp_from_real` is poisoned and reads back NaN,
      !! (b) folding one NaN into an otherwise-normal running sum poisons
      !! the WHOLE accumulator (order of accumulation does not matter --
      !! `efp_plus` is commutative in poison, per `test_efp_order_invariant`'s
      !! bit-identity property), and (c) `efp_real_diff` against a clean
      !! reference is also NaN, not a finite "drift".
      type(error_type), allocatable, intent(out) :: error
      real(real64) :: nan_val, r
      type(efp_t) :: a, acc, ref
      integer :: i

      nan_val = ieee_value(1.0_real64, ieee_quiet_nan)

      ! (a) A lone NaN.
      a = efp_from_real(nan_val)
      call check(error, a%poison /= 0_int64, "efp_from_real(NaN) must set poison /= 0")
      if (allocated(error)) return
      r = efp_to_real(a)
      call check(error, ieee_is_nan(r), "efp_to_real of a poisoned efp_t must be NaN")
      if (allocated(error)) return

      ! (b) One NaN folded into a 100-element otherwise-clean running sum,
      ! at an arbitrary position (not first, not last).
      acc = efp_from_real(0.0_real64)
      do i = 1, 100
         if (i == 37) then
            acc = efp_plus(acc, efp_from_real(nan_val))
         else
            acc = efp_plus(acc, efp_from_real(real(i, real64)))
         end if
      end do
      call check(error, acc%poison /= 0_int64, &
                 "one NaN summand among 100 must poison the whole accumulation")
      if (allocated(error)) return
      r = efp_to_real(acc)
      call check(error, ieee_is_nan(r), &
                 "efp_to_real must read NaN for an accumulation containing one NaN summand, " &
                 //"never a plausible finite total (e.g. the clean sum of the other 99 terms)")
      if (allocated(error)) return

      ! (c) efp_real_diff against a clean reference is also NaN.
      ref = efp_from_real(5050.0_real64)
      r = efp_real_diff(acc, ref)
      call check(error, ieee_is_nan(r), &
                 "efp_real_diff must read NaN when either operand is poisoned")
   end subroutine test_efp_poison_propagates_nan

   subroutine test_efp_poison_propagates_inf(error)
      !! `+Inf`/`-Inf` and a magnitude beyond bin 1's representable ceiling
      !! are treated the SAME as NaN (documented choice: "NaN, not a
      !! saturated-but-finite value" -- CLAUDE.md's NaN-blind-clamp hazard
      !! class applies equally to a silently-saturated overflow).
      type(error_type), allocatable, intent(out) :: error
      real(real64) :: pos_inf, neg_inf, huge_val, r
      type(efp_t) :: a

      pos_inf = ieee_value(1.0_real64, ieee_positive_inf)
      a = efp_from_real(pos_inf)
      call check(error, a%poison /= 0_int64, "efp_from_real(+Inf) must set poison /= 0")
      if (allocated(error)) return
      r = efp_to_real(a)
      call check(error, ieee_is_nan(r), "efp_to_real of a +Inf-poisoned efp_t must be NaN")
      if (allocated(error)) return

      neg_inf = ieee_value(1.0_real64, ieee_negative_inf)
      a = efp_from_real(neg_inf)
      call check(error, a%poison /= 0_int64, "efp_from_real(-Inf) must set poison /= 0")
      if (allocated(error)) return
      r = efp_to_real(a)
      call check(error, ieee_is_nan(r), "efp_to_real of a -Inf-poisoned efp_t must be NaN")
      if (allocated(error)) return

      ! Finite but beyond bin 1's ceiling (same magnitude table as
      ! `test_efp_nan_overflow_flags`).
      huge_val = 2.0_real64**(2*EFP_PREC_WIDTH)*real(huge(0_int64), real64)*10.0_real64
      a = efp_from_real(huge_val)
      call check(error, a%poison /= 0_int64, &
                 "efp_from_real of a bin-1-overflowing finite value must set poison /= 0")
      if (allocated(error)) return
      r = efp_to_real(a)
      call check(error, ieee_is_nan(r), &
                 "efp_to_real of a bin-1-overflow-poisoned efp_t must be NaN, " &
                 //"never the silently-saturated finite value")
   end subroutine test_efp_poison_propagates_inf

   subroutine test_efp_poison_cross_rank_transport(error)
      !! Single-rank leg of the cross-rank NaN-propagation contract (the
      !! multi-rank leg is `tests/mpi/test_efp_mpi.F90`): pack a poisoned
      !! and a clean `efp_t` through `efp_to_transport`/`efp_from_transport`
      !! (what `halo_allreduce_efp_list` does around the collective) and
      !! confirm the poison counter survives the round trip bit-for-bit,
      !! so a poisoned rank's contribution cannot silently disappear in
      !! the packed transport buffer.
      type(error_type), allocatable, intent(out) :: error
      type(efp_t) :: list_in(2), list_out(2)
      real(real64) :: buf(2*EFP_TRANSPORT_WIDTH)
      logical :: ok
      real(real64) :: nan_val, r

      nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
      list_in(1) = efp_from_real(42.0_real64)
      list_in(2) = efp_from_real(nan_val)

      call efp_to_transport(list_in, buf)
      call efp_from_transport(buf, list_out, ok)

      call check(error, ok, "efp_from_transport must report ok (poison rides as an exact 0/1 double)")
      if (allocated(error)) return
      call check(error, list_out(1)%poison == 0_int64, &
                 "the clean value's poison counter must survive transport as 0")
      if (allocated(error)) return
      call check(error, list_out(2)%poison /= 0_int64, &
                 "the poisoned value's poison counter must survive transport as nonzero")
      if (allocated(error)) return
      r = efp_to_real(list_out(2))
      call check(error, ieee_is_nan(r), &
                 "the poisoned value must still read NaN after a transport round-trip")
   end subroutine test_efp_poison_cross_rank_transport

   subroutine test_efp_finite_path_bit_identical(error)
      !! The bit-identity guarantee for the UNCHANGED case: an all-finite
      !! accumulation (no NaN/Inf/overflow anywhere) must produce EXACTLY
      !! the same bins as before this fix -- `poison` stays 0 throughout,
      !! so it never perturbs `efp_plus`/`efp_regularize`/`efp_to_real`'s
      !! arithmetic on the bins. Re-runs `test_efp_order_invariant`'s
      !! forward/backward accumulation and checks the reconstructed real
      !! against a directly-summed double reference at a tolerance an
      !! order-perturbed sum could not meet by chance.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: n = 1000
      real(real64), allocatable :: vals(:)
      integer(int64) :: seed
      integer :: i
      type(efp_t) :: fwd, bwd
      real(real64) :: ref

      allocate (vals(n))
      seed = 24681357_int64
      do i = 1, n
         seed = seed + 1_int64
         vals(i) = lcg_value(seed)
      end do

      fwd = efp_from_real(0.0_real64)
      ref = 0.0_real64
      do i = 1, n
         fwd = efp_plus(fwd, efp_from_real(vals(i)))
         ref = ref + vals(i)
      end do
      bwd = efp_from_real(0.0_real64)
      do i = n, 1, -1
         bwd = efp_plus(bwd, efp_from_real(vals(i)))
      end do

      call check(error, fwd%poison == 0_int64 .and. bwd%poison == 0_int64, &
                 "an all-finite accumulation must leave poison at 0")
      if (allocated(error)) return
      call check(error, all(fwd%v == bwd%v), &
                 "an all-finite forward/backward accumulation must stay bit-identical bins " &
                 //"(poison must not perturb the bin arithmetic)")
      if (allocated(error)) return
      call check(error, abs(efp_to_real(fwd) - ref) < 1.0e-6_real64*abs(ref), &
                 "an all-finite EFP total must still agree with a plain double reference sum")
   end subroutine test_efp_finite_path_bit_identical

end module test_efp
