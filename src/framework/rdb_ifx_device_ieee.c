/* Device definitions of the IEEE classification helpers ifx lowers
 * ieee_is_nan / ieee_is_finite to when it does not inline them.
 *
 * ifx 2026.1 (-fopenmp-targets=spir64*) emits calls to __isnand / __isinfd
 * (and the float forms) from device code but its device libraries do not
 * define them, so Level Zero refuses the module at load time ("Module link
 * failed: Unresolved Symbol <__isnand>"). CMake adds it only to the ifx GPU
 * build; fpm compiles every C file under src/, so the body is also guarded
 * on the ifx OpenMP-offload compile and is empty everywhere else.
 *
 * Bit tests, not x != x: they survive relaxed floating-point models. The
 * host copies match glibc's results (__isinf* return -1 for -inf), so
 * overriding them changes nothing. */
#if defined(__INTEL_LLVM_COMPILER) && defined(_OPENMP)
#include <stdint.h>
#include <string.h>

#pragma omp declare target
int __isnand(double x)
{
   uint64_t b;
   memcpy(&b, &x, sizeof b);
   return (b & 0x7fffffffffffffffULL) > 0x7ff0000000000000ULL;
}

int __isinfd(double x)
{
   uint64_t b;
   memcpy(&b, &x, sizeof b);
   if ((b & 0x7fffffffffffffffULL) != 0x7ff0000000000000ULL) return 0;
   return (b >> 63) ? -1 : 1;
}

int __isnanf(float x)
{
   uint32_t b;
   memcpy(&b, &x, sizeof b);
   return (b & 0x7fffffffU) > 0x7f800000U;
}

int __isinff(float x)
{
   uint32_t b;
   memcpy(&b, &x, sizeof b);
   if ((b & 0x7fffffffU) != 0x7f800000U) return 0;
   return (b >> 31) ? -1 : 1;
}
#pragma omp end declare target
#else
/* ISO C forbids an empty translation unit. */
typedef int rdb_ifx_device_ieee_unused;
#endif
