!! Extended-Fixed-Point (EFP) order-invariant reduction primitives.
module rdb_efp
   !! Order-invariant real-to-integer summation (Hallberg & Adcroft, 2014, Parallel Computing
   !! 40(5-6), doi:10.1016/j.parco.2014.04.007).
   !!
   !! Floating-point addition is not associative, so `Sum x_i` depends on reduction-tree shape, rank
   !! count and decomposition. Each real maps onto a fixed-point integer vector (`efp_t`), so
   !! accumulation is exact `integer(int64)` addition. A base exponent `P` (`EFP_PREC_WIDTH`) splits
   !! the mantissa into `EFP_DIGITS = 6` bins of weight `2**(P*(3-n))`; `efp_decompose` is a pure
   !! function of the value, so summing bins (`efp_plus`) is order-invariant. Pure arithmetic:
   !! depends only on `iso_fortran_env` and `pic_logger`, so `src/comm/` (`halo_allreduce_efp_list`)
   !! and `rdb_console_stats` can use it.
   !!
   !! **Parameter choice**: `EFP_PREC_WIDTH = 36` (MOM6 uses 46). The cross-rank transport has no
   !! int64 MPI allreduce (`pic_mpi_lib` binds only `dp`/`sp`/`i32`), so bins travel as `real64`
   !! summed by `MPI_SUM`, exact only while partial sums stay within the 53-bit mantissa. At `P =
   !! 36` this bounds the rank count (`EFP_MAX_RANKS`) and the summands per block
   !! (`EFP_MAX_SUMMANDS`); see `docs/CAPABILITIES_AND_LIMITATIONS.md`. **Do NOT** widen
   !! `EFP_PREC_WIDTH` without re-deriving both (`test_efp_bounds` pins the arithmetic).
   !!
   !! **Non-finite propagation.** A fixed-point decomposition cannot hold NaN or `+-Inf`, and
   !! zeroing the bins would silently drop a poisoned summand. `efp_t` therefore carries a `poison`
   !! counter that every entry point propagates, so a NaN/`+-Inf`/bin-1-overflow summand anywhere
   !! makes `efp_to_real` return a quiet NaN on every rank. The device twin `efp_decompose_impl`
   !! keeps the same handling.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite, &
                                                                               ieee_value, ieee_quiet_nan
   use, intrinsic :: iso_fortran_env, only: int64, real64
   use pic_logger, only: logger => global_logger
   implicit none
   private

   public :: efp_t
   public :: EFP_DIGITS, EFP_PREC_WIDTH, EFP_GUARD_WIDTH
   public :: EFP_MAX_SUMMANDS, EFP_MAX_RANKS
   public :: EFP_TRANSPORT_WIDTH
   public :: efp_decompose, efp_carry, efp_regularize
   public :: efp_zero
   public :: efp_from_real, efp_to_real
   public :: efp_plus, efp_minus, efp_real_diff
   public :: efp_to_transport, efp_from_transport
   public :: efp_bin1_within_transport_bound
   public :: efp_decompose_impl, efp_summands_guard

   integer, parameter :: EFP_DIGITS = 6
      !! Number of fixed-point bins per `efp_t` value.
   integer, parameter :: EFP_PREC_WIDTH = 36
      !! Bits per bin (`P`).  See the module docstring for the derivation.
   integer, parameter :: EFP_GUARD_WIDTH = 63 - EFP_PREC_WIDTH
      !! = 27.  `int64` has 63 usable bits (sign-magnitude use); this is the headroom for
      !! accumulating multiple summands into one bin before it could overflow.
   integer(int64), parameter :: EFP_MAX_SUMMANDS = 2_int64**EFP_GUARD_WIDTH
      !! = 134217728 (~1.34e8).  Local (single-rank, single k-slab) upper bound on the number of
      !! values accumulated into one bin via `efp_plus` before an `efp_carry` is required to keep
      !! `|bin| < 2**63`.  Enforced fail-loud at the kernel call site (`rdb_ocean_console_stats`).
   integer, parameter :: EFP_MAX_RANKS = 2**(53 - EFP_PREC_WIDTH)
      !! = 131072.  Upper bound on the number of MPI ranks the double-precision transport
      !! (`halo_allreduce_efp_list`) can combine exactly: after a local `efp_carry`, bins 2..6
      !! satisfy `|e(n)| < 2**P`, so a partial sum over `EFP_MAX_RANKS` ranks stays `<= 2**53`.
   integer, parameter :: EFP_TRANSPORT_WIDTH = EFP_DIGITS + 1
      !! Reals transported per `efp_t` value by `efp_to_transport`/`efp_from_transport`: the
      !! `EFP_DIGITS` bins plus ONE slot for the `poison` counter.  Callers that size their own
      !! send/recv buffers (`halo_allreduce_efp_list`) MUST use this, not `EFP_DIGITS`, or the
      !! poison slot aliases the next value's bin 1.

   ! -- fixed-point bin weights pr(n) = 2**(P*(3-n)), n = 1..6, and their exact reciprocals
   ! I_pr(n) = 2**(-P*(3-n)).  Six NAMED SCALARS (not an array) so the decomposition unrolls
   ! with no array indexing, matching the `!$acc routine seq` twin
   ! `efp_decompose_impl` (below) (OpenACC has no portable array
   ! reduction).
   real(real64), parameter :: EFP_PR1 = 2.0_real64**(2*EFP_PREC_WIDTH)
   real(real64), parameter :: EFP_PR2 = 2.0_real64**(1*EFP_PREC_WIDTH)
   real(real64), parameter :: EFP_PR3 = 1.0_real64
   real(real64), parameter :: EFP_PR4 = 2.0_real64**(-1*EFP_PREC_WIDTH)
   real(real64), parameter :: EFP_PR5 = 2.0_real64**(-2*EFP_PREC_WIDTH)
   real(real64), parameter :: EFP_PR6 = 2.0_real64**(-3*EFP_PREC_WIDTH)
   real(real64), parameter :: EFP_IPR1 = 1.0_real64/EFP_PR1
   real(real64), parameter :: EFP_IPR2 = 1.0_real64/EFP_PR2
   real(real64), parameter :: EFP_IPR3 = 1.0_real64/EFP_PR3
   real(real64), parameter :: EFP_IPR4 = 1.0_real64/EFP_PR4
   real(real64), parameter :: EFP_IPR5 = 1.0_real64/EFP_PR5
   real(real64), parameter :: EFP_IPR6 = 1.0_real64/EFP_PR6

   integer(int64), parameter :: EFP_PREC_I64 = 2_int64**EFP_PREC_WIDTH
      !! `2**P` as an int64 -- the bin-2..6 magnitude bound used by
      !! `efp_carry` / `efp_regularize`.

   type :: efp_t
      !! An order-invariant fixed-point value: `Sum_n v(n) * pr(n)`.  The component is PUBLIC
      !! (unlike MOM6's private `EFP_type%v`) so the comm facade (`halo_allreduce_efp_list`) can
      !! pack/unpack it: the arithmetic lives here, the collective in `src/comm/`.  Tests asserting
      !! bit-identity compare `v(:)` directly, never the reconstructed real.
      integer(int64) :: v(EFP_DIGITS) = 0_int64
      integer(int64) :: poison = 0_int64
         !! Non-finite "poison" counter: the number of NaN / +-Inf / bin-1-overflow summands
         !! folded into this value (0 = clean).  `efp_decompose`/`efp_from_real` seed it from
         !! `is_nan .or. is_ovf`; `efp_plus`/`efp_minus` add it forward (never reset it);
         !! `efp_to_real` returns a quiet NaN whenever it is nonzero instead of reconstructing from
         !! `v(:)`.  `efp_to_transport`/`efp_from_transport` carry it in the SAME collective as the
         !! bins (see `EFP_TRANSPORT_WIDTH`), summed by the same `MPI_SUM`, so one poisoned rank makes
         !! every rank's `efp_to_real` report NaN identically.  A plain count (not a flag): still an
         !! exact double under `MPI_SUM` at any realistic magnitude.
   end type efp_t

contains

   pure subroutine efp_decompose(r, e, is_nan, is_ovf)
      !! Greedy sign-magnitude fixed-point decomposition of `r` into six `int64` bins of weight
      !! `pr(n)`, `n = 1..6`.  Unrolled (no loop, no array indexing over `pr`/`I_pr`) so the
      !! `!$acc routine seq` twin (`efp_decompose_impl` in this module,
      !! pinned by `test_efp_impl_matches_canonical`) can mirror it exactly.
      !!
      !! `is_nan` is set (and `e = 0`) for a NaN input, by structural comparison.  `is_ovf` is set
      !! when `|r| >= pr(1) * huge(1_int64)` (the largest magnitude bin 1 can represent) and `e` is
      !! truncated to that bound rather than wrapping.  `+-Inf` is caught by the same `is_ovf` flag
      !! via an explicit `ieee_is_finite` check: a plain `>=` against Infinity is not safe under
      !! relaxed-FP reassociation (`-fast`, no `-Kieee`).
      real(real64), intent(in) :: r
      integer(int64), intent(out) :: e(EFP_DIGITS)
      logical, intent(out) :: is_nan
      logical, intent(out) :: is_ovf
      real(real64) :: rs, s
      real(real64), parameter :: MAX_E1 = real(huge(0_int64), real64)
         !! `huge(0_int64)` widened to real64 rounds UP to exactly 2**63: the overflow ceiling for
         !! the `>=` test below (every double under it converts exactly).  Not an int64 value, so
         !! the saturated bin is set from `huge(0_int64)`, never by converting `MAX_E1` (x86 gives
         !! -2**63 there, the wrong sign for a positive overflow).

      is_nan = ieee_is_nan(r)
      is_ovf = .false.
      e = 0_int64
      if (is_nan) return

      if (.not. ieee_is_finite(r)) then
         ! +-Inf: bin 1's ceiling is exceeded by construction; `r < 0` picks the saturated sign.
         ! Callers (`efp_from_real`) fold `is_ovf` into the poison counter, so the saturated bin
         ! is never read back; it only keeps `efp_carry`/`efp_regularize` off a NaN-to-integer
         ! conversion.
         is_ovf = .true.
         e(1) = huge(0_int64)
         if (r < 0.0_real64) e(1) = -huge(0_int64)
         return
      end if

      s = 1.0_real64
      rs = r
      if (rs < 0.0_real64) then
         s = -1.0_real64
         rs = -rs
      end if

      if (rs*EFP_IPR1 >= MAX_E1) then
         is_ovf = .true.
         e(1) = huge(0_int64)
         if (s < 0.0_real64) e(1) = -huge(0_int64)
         return
      end if

      e(1) = int(s*aint(rs*EFP_IPR1), int64)
      rs = rs - real(abs(e(1)), real64)*EFP_PR1

      e(2) = int(s*aint(rs*EFP_IPR2), int64)
      rs = rs - real(abs(e(2)), real64)*EFP_PR2

      e(3) = int(s*aint(rs*EFP_IPR3), int64)
      rs = rs - real(abs(e(3)), real64)*EFP_PR3

      e(4) = int(s*aint(rs*EFP_IPR4), int64)
      rs = rs - real(abs(e(4)), real64)*EFP_PR4

      e(5) = int(s*aint(rs*EFP_IPR5), int64)
      rs = rs - real(abs(e(5)), real64)*EFP_PR5

      e(6) = int(s*aint(rs*EFP_IPR6), int64)
      ! Remainder `rs - |e(6)|*pr(6)` is the deterministic dropped quantum,
      ! `0 <= remainder < pr(6) = 2**-3P` -- not retained (matches MOM6:
      ! only six bins are kept).
   end subroutine efp_decompose

   pure subroutine efp_carry(e)
      !! Renormalise bins 6..2 into `(-2**P, 2**P)`, propagating the excess into the next-more-
      !! significant bin, without changing the represented value.  Bin 1 is left untouched
      !! (unbounded; see `EFP_MAX_RANKS`).  Mirrors MOM6 `carry_overflow`.
      integer(int64), intent(inout) :: e(EFP_DIGITS)
      integer :: n
      integer(int64) :: carry_amt

      do n = EFP_DIGITS, 2, -1
         if (e(n) >= EFP_PREC_I64 .or. e(n) <= -EFP_PREC_I64) then
            carry_amt = e(n)/EFP_PREC_I64
            e(n) = e(n) - carry_amt*EFP_PREC_I64
            e(n - 1) = e(n - 1) + carry_amt
         end if
      end do
   end subroutine efp_carry

   pure subroutine efp_regularize(e)
      !! `efp_carry` plus: force every bin to share the overall sign, so a single FP accumulation
      !! (`efp_to_real`) can form `Sum pr(n)*e(n)` without alternating-sign cancellation error.
      !! Mirrors MOM6 `regularize_ints`.
      !!
      !! After `efp_carry`, bins 2..6 satisfy `|e(n)| < 2**P`.  The overall sign is that of the
      !! first nonzero bin.  A single descending pass borrows/carries any opposite-sign bin from
      !! its more-significant neighbour (exact, since `e(n-1)*2**P + e(n)` is invariant under
      !! `(e(n-1) -+ 1, e(n) +- 2**P)`), cascading as needed.
      integer(int64), intent(inout) :: e(EFP_DIGITS)
      integer :: n
      logical :: positive

      call efp_carry(e)

      positive = .true.
      do n = 1, EFP_DIGITS
         if (e(n) /= 0_int64) then
            positive = e(n) > 0_int64
            exit
         end if
      end do

      if (positive) then
         do n = EFP_DIGITS, 2, -1
            if (e(n) < 0_int64) then
               e(n) = e(n) + EFP_PREC_I64
               e(n - 1) = e(n - 1) - 1_int64
            end if
         end do
      else
         do n = EFP_DIGITS, 2, -1
            if (e(n) > 0_int64) then
               e(n) = e(n) - EFP_PREC_I64
               e(n - 1) = e(n - 1) + 1_int64
            end if
         end do
      end if
   end subroutine efp_regularize

   elemental subroutine efp_zero(a)
      !! Reset `a` to an exact zero with no poison, component by component.  Use this, never
      !! `a = efp_t()`: nvfortran 26.9 does not reset the default-initialised ARRAY component
      !! `v(:)` through the empty structure constructor, so an accumulator "cleared" that way
      !! keeps its previous bins (`docs/codebase/GOTCHAS.md`).
      type(efp_t), intent(inout) :: a
      a%v = 0_int64
      a%poison = 0_int64
   end subroutine efp_zero

   pure function efp_from_real(r) result(a)
      !! `real64 -> efp_t`.  Wraps `efp_decompose`; the NaN / overflow flags seed `a%poison`
      !! (nonzero iff `is_nan .or. is_ovf`), so a poisoned summand taints every later
      !! `efp_plus`/`efp_to_real`.  Callers needing the raw flags call `efp_decompose`.
      real(real64), intent(in) :: r
      type(efp_t) :: a
      logical :: is_nan, is_ovf
      call efp_decompose(r, a%v, is_nan, is_ovf)
      a%poison = merge(1_int64, 0_int64, is_nan .or. is_ovf)
   end function efp_from_real

   pure function efp_to_real(a) result(r)
      !! `efp_t -> real64`.  Regularises a LOCAL COPY of `a` (`pure`, `intent(in)`; MOM6's
      !! `EFP_to_real` mutates its argument).  `a%poison /= 0` short-circuits to a quiet NaN (see
      !! `efp_t`).
      type(efp_t), intent(in) :: a
      real(real64) :: r
      integer(int64) :: e(EFP_DIGITS)
      if (a%poison /= 0_int64) then
         r = ieee_value(r, ieee_quiet_nan)
         return
      end if
      e = a%v
      call efp_regularize(e)
      r = real(e(1), real64)*EFP_PR1 + real(e(2), real64)*EFP_PR2 &
          + real(e(3), real64)*EFP_PR3 + real(e(4), real64)*EFP_PR4 &
          + real(e(5), real64)*EFP_PR5 + real(e(6), real64)*EFP_PR6
   end function efp_to_real

   pure function efp_plus(a, b) result(c)
       !! Exact bin-wise integer addition, REGULARISED (not merely carried). Order-invariant
       !! bit-for-bit: `efp_plus(a,b)%v == efp_plus(b,a)%v`, and a fold over any permutation of the
       !! summands converges to the SAME raw bins (`test_efp_order_invariant`). `efp_carry` alone is
       !! not sufficient: a mixed-sign bin vector is a redundant representation of a value, so
       !! `efp_regularize` forces a common sign. Non-finite propagation: `c%poison = a%poison +
       !! b%poison`, additive, so it composes in any order.
      type(efp_t), intent(in) :: a, b
      type(efp_t) :: c
      c%v = a%v + b%v
      call efp_regularize(c%v)
      c%poison = a%poison + b%poison
   end function efp_plus

   pure function efp_minus(a, b) result(c)
      !! Exact bin-wise integer subtraction, regularised.  See `efp_plus` for why regularisation
      !! is required and for the `poison` propagation (additive here too).
      type(efp_t), intent(in) :: a, b
      type(efp_t) :: c
      c%v = a%v - b%v
      call efp_regularize(c%v)
      c%poison = a%poison + b%poison
   end function efp_minus

   pure function efp_real_diff(a, b) result(r)
      !! `real64 = efp_to_real(efp_minus(a, b))`: the difference of two ~1e21-scale EFP totals
      !! resolved to the EFP quantum (`2**-3P`), NOT to `ulp(1e21)`.  Converting both operands to
      !! `real64` FIRST and subtracting loses the benefit of this module.
      type(efp_t), intent(in) :: a, b
      real(real64) :: r
      r = efp_to_real(efp_minus(a, b))
   end function efp_real_diff

   pure subroutine efp_to_transport(list, buf)
      !! Pack a list of `efp_t` values into a flat `real64(EFP_TRANSPORT_WIDTH*n)` buffer for a
      !! single collective (`halo_allreduce_efp_list`).  Each bin, PLUS the `poison` counter, is
      !! transported as an EXACTLY-representable double (see `EFP_MAX_RANKS`):
      !! `buf((i-1)*EFP_TRANSPORT_WIDTH + n) = real(list(i)%v(n))` for `n = 1..EFP_DIGITS`, and
      !! `buf((i-1)*EFP_TRANSPORT_WIDTH + EFP_DIGITS+1) = real(list(i)%poison)`.  Summing `poison`
      !! through the same `MPI_SUM` is what reaches every rank identically.
      type(efp_t), intent(in) :: list(:)
      real(real64), intent(out) :: buf(:)
      integer :: i, n
      do i = 1, size(list)
         do n = 1, EFP_DIGITS
            buf((i - 1)*EFP_TRANSPORT_WIDTH + n) = real(list(i)%v(n), real64)
         end do
         buf((i - 1)*EFP_TRANSPORT_WIDTH + EFP_DIGITS + 1) = real(list(i)%poison, real64)
      end do
   end subroutine efp_to_transport

   pure subroutine efp_from_transport(buf, list, ok)
      !! Inverse of `efp_to_transport`: unpack a post-collective `real64(EFP_TRANSPORT_WIDTH*n)`
      !! buffer back into `efp_t` values, converting each bin AND the summed `poison` counter to
      !! `int64` and carrying the bins.  `ok = .false.` iff any unpacked double is not an exact
      !! integer (the transport-exactness bound was violated); the caller
      !! (`halo_allreduce_efp_list`) turns that into a fail-loud `error stop`.
      real(real64), intent(in) :: buf(:)
      type(efp_t), intent(out) :: list(:)
      logical, intent(out) :: ok
      integer :: i, n
      real(real64) :: val

      ok = .true.
      do i = 1, size(list)
         do n = 1, EFP_DIGITS
            val = buf((i - 1)*EFP_TRANSPORT_WIDTH + n)
            if (val /= aint(val)) ok = .false.
            list(i)%v(n) = int(val, int64)
         end do
         val = buf((i - 1)*EFP_TRANSPORT_WIDTH + EFP_DIGITS + 1)
         if (val /= aint(val)) ok = .false.
         list(i)%poison = int(val, int64)
         ! Regularise (not merely carry) so the post-combine bins are the SAME canonical
         ! representation a single-rank EFP sum would produce (see `efp_plus`).  Harmless when
         ! `poison /= 0`, since `efp_to_real` never reads `v(:)` then.
         call efp_regularize(list(i)%v)
      end do
   end subroutine efp_from_transport

   pure function efp_bin1_within_transport_bound(a, nranks) result(ok)
      !! Bin 1 is NOT bounded by `efp_carry` (only bins 2..6), so the double-precision transport
      !! needs its own guard: after summing `nranks` local values, the bin-1 partial sum must stay
      !! `<= 2**53 / nranks` for the MPI_SUM-on-doubles combine to remain exact (the analogue of
      !! MOM6's `prec_error = huge(1_int64) / num_PEs`).  `.false.` => the caller must `error stop`.
      type(efp_t), intent(in) :: a
      integer, intent(in) :: nranks
      logical :: ok
      integer(int64) :: bound
      if (nranks <= 0) then
         ok = .true.
         return
      end if
      bound = (2_int64**53)/int(nranks, int64)
      ok = abs(a%v(1)) <= bound
   end function efp_bin1_within_transport_bound

   pure subroutine efp_decompose_impl(r, e1, e2, e3, e4, e5, e6, epoison)
        !! `!$acc routine seq` twin of `efp_decompose` with six SCALAR bin outputs (not an
        !! `int64(6)` array), so callers accumulate into `reduction(+:e1..e6,epoison)` (OpenACC has
        !! no portable array reduction). Called OUT OF LINE from other modules (nvfortran does not
        !! inline this size across a module boundary). `test_efp_impl_matches_canonical` pins it.
        !!
        !! `epoison` is the device twin of `efp_t%poison`: 1 when `r` is NaN, +-Inf, or exceeds bin
        !! 1's ceiling, else 0. The caller sums it into the running `efp_t%poison`, so a non-finite
        !! summand makes the final total read NaN. `ieee_is_finite` (not a `>=`/`<` chain) is the
        !! guard: it is immune to `-fast` reassociation (see the NaN-blind clamp gotcha in
        !! CLAUDE.md).
      !$acc routine seq
      real(real64), intent(in) :: r
      integer(int64), intent(out) :: e1, e2, e3, e4, e5, e6
      integer(int64), intent(out) :: epoison
      real(real64) :: rs, s
      real(real64), parameter :: PR1 = 2.0_real64**(2*EFP_PREC_WIDTH)
      real(real64), parameter :: PR2 = 2.0_real64**(1*EFP_PREC_WIDTH)
      real(real64), parameter :: PR3 = 1.0_real64
      real(real64), parameter :: PR4 = 2.0_real64**(-1*EFP_PREC_WIDTH)
      real(real64), parameter :: PR5 = 2.0_real64**(-2*EFP_PREC_WIDTH)
      real(real64), parameter :: PR6 = 2.0_real64**(-3*EFP_PREC_WIDTH)
      real(real64), parameter :: IPR1 = 1.0_real64/PR1
      real(real64), parameter :: IPR2 = 1.0_real64/PR2
      real(real64), parameter :: IPR3 = 1.0_real64/PR3
      real(real64), parameter :: IPR4 = 1.0_real64/PR4
      real(real64), parameter :: IPR5 = 1.0_real64/PR5
      real(real64), parameter :: IPR6 = 1.0_real64/PR6
      real(real64), parameter :: MAX_E1 = real(huge(0_int64), real64)
         !! Same bin-1 ceiling as `rdb_efp::efp_decompose`'s `MAX_E1`.

      e1 = 0_int64
      e2 = 0_int64
      e3 = 0_int64
      e4 = 0_int64
      e5 = 0_int64
      e6 = 0_int64
      epoison = 0_int64

      if (.not. ieee_is_finite(r)) then
         ! Covers NaN and +-Inf alike: zeroed bins (as the canonical `efp_decompose`'s NaN branch)
         ! plus the poison flag; never an `int(NaN, int64)` conversion, which is
         ! compiler-undefined.
         epoison = 1_int64
         return
      end if

      s = 1.0_real64
      rs = r
      if (rs < 0.0_real64) then
         s = -1.0_real64
         rs = -rs
      end if

      if (rs*IPR1 >= MAX_E1) then
         epoison = 1_int64
         return
      end if

      e1 = int(s*aint(rs*IPR1), int64)
      rs = rs - real(abs(e1), real64)*PR1
      e2 = int(s*aint(rs*IPR2), int64)
      rs = rs - real(abs(e2), real64)*PR2
      e3 = int(s*aint(rs*IPR3), int64)
      rs = rs - real(abs(e3), real64)*PR3
      e4 = int(s*aint(rs*IPR4), int64)
      rs = rs - real(abs(e4), real64)*PR4
      e5 = int(s*aint(rs*IPR5), int64)
      rs = rs - real(abs(e5), real64)*PR5
      e6 = int(s*aint(rs*IPR6), int64)
   end subroutine efp_decompose_impl

   subroutine efp_summands_guard(nx, ny, name)
       !! Fail-loud guard: a k-slab's physical cell count must not exceed `EFP_MAX_SUMMANDS`, else
       !! a bin could overflow `int64` before the next `efp_carry`. 1.34e8 is an 11500^2
       !! single-rank layer; the check costs one comparison at status cadence.
      integer, intent(in) :: nx, ny
      character(len=*), intent(in) :: name
      if (int(nx, int64)*int(ny, int64) > EFP_MAX_SUMMANDS) then
         call logger%error("============================================")
         call logger%error("[panic] "//name//": k-slab cell count exceeds EFP_MAX_SUMMANDS")
         call logger%error("============================================")
         error stop "EFP k-slab reduction: EFP_MAX_SUMMANDS exceeded"
      end if
   end subroutine efp_summands_guard

end module rdb_efp
