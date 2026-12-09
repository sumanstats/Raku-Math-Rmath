#ifndef RAKU_RMATH_KERNEL_BRIDGE_H
#define RAKU_RMATH_KERNEL_BRIDGE_H
#include <stdlib.h>
extern void rkm_kernel_abort(int);
#define exit(status) rkm_kernel_abort(status)
#endif
