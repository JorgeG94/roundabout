!! Position-independent transcendental functions: the host / setup / test face of
!! `src/shared_module_utilities/rdb_safe_math_*.inc`.
module rdb_safe_math
   !! `exp`, `log`, `sin`, `cos`, `tan`, `atan`, `atan2`, `tanh`, `cosh`, `acosh`, `pow`, `cbrt`
   !! and `erfc` (`safe_*`), written only in IEEE `+ - * /`, `sqrt` and exact scaling. The value
   !! is a function of the argument alone: not of vector lane, tile, rank, compiler math library
   !! or optimisation level. Use these in any kernel that must reproduce bitwise across
   !! decompositions.
   !!
   !! Always on (no build option or knob). The bodies live in `rdb_safe_math_*.inc`, `#include`d
   !! by kernel modules; this module exports elemental wrappers for host code. Both carry
   !! `!$acc routine seq`.
   !!
   !! Special values propagate (NaN in, NaN out; `exp(+Inf) = +Inf`, `log(0) = -Inf`). No
   !! function returns a subnormal: results with |r| < `tiny` are flushed to zero. `sin`, `cos`,
   !! `tan` return NaN beyond 1.6e6 rad: reduce a growing phase (e.g. tidal `omega*t`) on the
   !! host first. Each function's docstring gives its valid range.
   !!
   !! Contraction: the library adds no per-file flag and follows the build's FMA setting. CPU
   !! builds compile with contraction OFF, where values are bitwise identical on every compiler
   !! and `tests/test_safe_math.F90` pins them. A contracting or GPU build differs by 1-2 ulp,
   !! so its test asserts device-vs-scalar agreement, the ulp bounds and the special values.
   !! Both working precisions are supported (`RDB_ENABLE_DOUBLE`): the same bodies run with the
   !! constants of `wp`. Only the pi/2 reduction of the trig functions is always real64.
   !!
   !! `sqrt` is IEEE-exact on every target (`safe_sqrt`); integer powers `x**n` are exact products.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp
   implicit none
   private

   public :: safe_exp, safe_log, safe_sin, safe_cos, safe_tan
   public :: safe_atan, safe_atan2, safe_tanh, safe_cosh, safe_acosh
   public :: safe_pow, safe_cbrt, safe_erfc, safe_sqrt

#include "rdb_safe_math_consts.inc"

contains

   elemental function safe_exp(x) result(y)
      !! `exp(x)`; see `rdb_sm_exp`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_exp(x)
   end function safe_exp

   elemental function safe_log(x) result(y)
      !! `log(x)`; see `rdb_sm_log`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_log(x)
   end function safe_log

   elemental function safe_sin(x) result(y)
      !! `sin(x)`, |x| <= 1.6e6; see `rdb_sm_sin`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_sin(x)
   end function safe_sin

   elemental function safe_cos(x) result(y)
      !! `cos(x)`, |x| <= 1.6e6; see `rdb_sm_cos`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_cos(x)
   end function safe_cos

   elemental function safe_tan(x) result(y)
      !! `tan(x)`, |x| <= 1.6e6; see `rdb_sm_tan`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_tan(x)
   end function safe_tan

   elemental function safe_atan(x) result(y)
      !! `atan(x)`; see `rdb_sm_atan`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_atan(x)
   end function safe_atan

   elemental function safe_atan2(y, x) result(r)
      !! `atan2(y, x)`; see `rdb_sm_atan2`.
      !$omp declare target
      real(wp), intent(in) :: y, x
      real(wp) :: r
      r = rdb_sm_atan2(y, x)
   end function safe_atan2

   elemental function safe_tanh(x) result(y)
      !! `tanh(x)`; see `rdb_sm_tanh`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_tanh(x)
   end function safe_tanh

   elemental function safe_cosh(x) result(y)
      !! `cosh(x)`; see `rdb_sm_cosh`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_cosh(x)
   end function safe_cosh

   elemental function safe_acosh(x) result(y)
      !! `acosh(x)`, x >= 1; see `rdb_sm_acosh`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_acosh(x)
   end function safe_acosh

   elemental function safe_pow(base, expo) result(y)
      !! `base**expo` for real arguments; see `rdb_sm_pow`.
      !$omp declare target
      real(wp), intent(in) :: base, expo
      real(wp) :: y
      y = rdb_sm_pow(base, expo)
   end function safe_pow

   elemental function safe_cbrt(x) result(y)
      !! Real cube root; see `rdb_sm_cbrt`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_cbrt(x)
   end function safe_cbrt

   elemental function safe_erfc(x) result(y)
      !! `erfc(x)`; see `rdb_sm_erfc`.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = rdb_sm_erfc(x)
   end function safe_erfc

   elemental function safe_sqrt(x) result(y)
      !! `sqrt(x)`: IEEE-754 requires a correctly rounded result, so the intrinsic
      !! is already reproducible on every conforming target.
      !$omp declare target
      real(wp), intent(in) :: x
      real(wp) :: y
      y = sqrt(x)
   end function safe_sqrt

#include "rdb_safe_math_core.inc"
#include "rdb_safe_math_pow.inc"
#include "rdb_safe_math_trig.inc"
#include "rdb_safe_math_atan.inc"
#include "rdb_safe_math_hyp.inc"
#include "rdb_safe_math_erfc.inc"

end module rdb_safe_math
