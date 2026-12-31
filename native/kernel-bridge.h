#ifndef RAKU_RMATH_KERNEL_BRIDGE_H
#define RAKU_RMATH_KERNEL_BRIDGE_H
#include <stdlib.h>
/* math.h must come first, so that the macro below leaves its declaration alone. */
#include <math.h>
#include "accurate-pow.h"
extern void rkm_kernel_abort(int);
#define exit(status) rkm_kernel_abort(status)
/* The Mathlib sources use the same pow on every platform. */
#define pow(x, y) rkm_accurate_pow(x, y)
#endif
