!! Deterministic pseudo-random values for tests, without signed overflow.
module lcg_deterministic
   !! A linear congruential generator whose arithmetic is DEFINED.
   !!
   !! Tests need value streams that are reproducible bit for bit across compilers (`random_number()`
   !! is not), so several suites carried their own copy of Knuth's MMIX LCG:
   !!
   !!     s = 6364136223846793005*seed + 1442695040888963407
   !!
   !! That product overflows `integer(int64)` on nearly every call. Fortran leaves signed overflow
   !! undefined and GCC may optimise on the assumption it cannot happen, so the wrapping form
   !! cannot guarantee reproducibility. Here the state is the low 48 bits and the multiply is done
   !! in 24-bit halves, so no intermediate exceeds 2**50, far below `huge(0_int64)`. Every
   !! operation is defined and the result is bit-identical to the wrapping form, since
   !! `(A*seed + C) mod 2**48` depends only on `seed mod 2**48`.
   !!
   !! Not used by `test_ocean_ppm_h4_remap` or `test_remap_pqm`: they take `mod(state*A + C, p)`
   !! of an already wrapped product, which cannot be reproduced without emulating the wraparound.
   !! Substituting this generator there is not value-preserving, and `test_order_of_accuracy`
   !! fits a convergence slope against a hand-tuned 0.1 margin, so it is sensitive to the grid
   !! realisation. Migrating them needs a defined 64-bit wraparound helper or a more robust
   !! assertion, plus a local test run.
   use, intrinsic :: iso_fortran_env, only: int64, real64
   implicit none
   private

   public :: lcg_next
   public :: lcg_unit

   integer(int64), parameter :: M48 = 281474976710655_int64  !! 2**48 - 1
   integer(int64), parameter :: M24 = 16777215_int64         !! 2**24 - 1
   integer(int64), parameter :: A_HI = 16002380_int64        !! (A mod 2**48) >> 24
   integer(int64), parameter :: A_LO = 9797421_int64         !! (A mod 2**48) & M24
   integer(int64), parameter :: C48 = 135785246851407_int64  !! C mod 2**48
   real(real64), parameter :: TWO48 = 281474976710656.0_real64  !! 2**48

contains

   pure function lcg_next(state) result(next)
      !! Advance the 48-bit LCG state. Any `state` is accepted; only its
      !! low 48 bits affect the result, so a caller may seed with a loop
      !! index (or a negative value) without masking first.
      integer(int64), intent(in) :: state
      integer(int64) :: next
      integer(int64) :: s, s_hi, s_lo, mid

      s = iand(state, M48)
      s_hi = ishft(s, -24)
      s_lo = iand(s, M24)
      ! `mid` carries only the 24 bits that survive into the high half;
      ! masking it here is what keeps the final sum below 2**50.
      mid = iand(A_LO*s_hi + A_HI*s_lo, M24)
      next = iand(A_LO*s_lo + ishft(mid, 24) + C48, M48)
   end function lcg_next

   pure function lcg_unit(state) result(u)
      !! Map a 48-bit state to [0, 1). Uses the full 48 bits, not a
      !! low-order remainder -- the low bits of an LCG modulo a power of
      !! two have short periods and make poor value streams.
      integer(int64), intent(in) :: state
      real(real64) :: u

      u = real(iand(state, M48), real64)/TWO48
   end function lcg_unit

end module lcg_deterministic
