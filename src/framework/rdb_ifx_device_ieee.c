/* Device definitions of the IEEE classification helpers ifx lowers
 * ieee_is_nan / ieee_is_finite to when it does not inline them.
 *
 * ifx 2026.1 (-fopenmp-targets=spir64*) emits calls to __isnand / __isinfd
 * (and the float forms) from device code but its device libraries do not
 * define them, so Level Zero refuses the module at load time ("Module link
 * failed: Unresolved Symbol <__isnand>"). Built only for the ifx GPU build.
 *
 * Bit tests, not x != x: they survive relaxed floating-point models. The
 * host copies match libm's results, so overriding them changes nothing. */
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
   return (b & 0x7fffffffffffffffULL) == 0x7ff0000000000000ULL;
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
   return (b & 0x7fffffffU) == 0x7f800000U;
}
#pragma omp end declare target
