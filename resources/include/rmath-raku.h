/* Math::Rmath NativeCall ABI 1. GPL-2.0-or-later. Dr Suman Khanal.
 * RNG handles are owned: free only with rkm_rng_free, never another allocator.
 * Returned error strings are borrowed thread-local storage. Data pointers
 * supplied by callers remain owned by callers. All lengths count elements.
 */
#ifndef RAKU_MATH_RMATH_ABI_H
#define RAKU_MATH_RMATH_ABI_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef struct RkmRng RkmRng;
typedef double (*RkmCallback)(void);
int rkm_abi_version(void);
double rkm_scalbn(double,int);
int rkm_exponent(double);
double rkm_power(double,double);
double rkm_remainder(double,double);
const char *rkm_last_error(void);
RkmRng *rkm_rng_new(int kind,uint32_t seed);
RkmRng *rkm_rng_copy(RkmRng *);
void rkm_rng_free(RkmRng *);
int rkm_rng_seed(RkmRng *,uint32_t seed);
int rkm_rng_switch(RkmRng *old,RkmRng *next);
int rkm_rng_normal(RkmRng *,int normal_kind);
void rkm_rng_callbacks(RkmRng *,RkmCallback uniform,RkmCallback normal);
double rkm_rng_cache(RkmRng *,int write,double value);
int rkm_rng_state(RkmRng *,int32_t *words,size_t length,int write);
int rkm_rng_jump(RkmRng *,int substream);
int rkm_eval(int operation,size_t length,int arity,const double *arguments,
             int lower_tail,int log_probability,RkmRng *,double *out);
int rkm_multinom(size_t draws,int size,int categories,const double *prob,RkmRng *,double *out);
int rkm_cumsum(size_t length,const double *,double *out);
double rkm_reduce(int operation,size_t length,const double *,const uint8_t *valid);
int rkm_order(size_t length,const double *,const uint8_t *valid,
              int missing_placement,int decreasing,int64_t *out);
#ifdef __cplusplus
}
#endif
#endif
