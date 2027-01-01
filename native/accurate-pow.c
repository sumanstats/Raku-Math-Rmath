/* Correctly rounded x^y in practice, independent of the C library's pow, exp
 * and log, whose accuracy differs between systems. GPL-2-or-later.
 *
 * Two steps. The fast one is the algorithm of Arm Optimized Routines, also used
 * by glibc: a table-based logarithm and exponential with about 2^-57 relative
 * error before the final rounding. When that error could change the result,
 * ln x and exp are evaluated again in double-double arithmetic (about 32
 * digits). A middle step, between them, settles most doubtful cases cheaply.
 * All use only +, -, *, / and exact scaling, so every IEEE binary64
 * platform gets the same result. Compile with -ffp-contract=off: a fused
 * multiply-add would break the error-free transformations. */
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "accurate-pow.h"
#include "pow-tables.h"

#include "dd.h"

static const dd LN2 = {0.69314718055994530942, 2.3190468138462995842e-17};

/* ln x for finite x > 0: x = m 2^e with m near 1, ln m = 2 atanh((m-1)/(m+1)). */
static dd log_dd(double x) {
    int e;
    double m = frexp(x, &e);
    if (m < 0.70710678118654752440) { m *= 2; e--; }
    dd s = divide((dd){m - 1, 0}, two_sum(m, 1));
    dd square = mul(s, s), power = s, sum = s;
    for (int k = 3; k <= 11; k += 2) {
        power = mul(power, square);
        sum = add(sum, divide_by(power, k));
    }
    /* The remaining terms are so small that double precision is enough. */
    double z = square.hi, tail = 0;
    for (int k = 31; k >= 13; k -= 2) tail = tail * z + 1.0 / k;
    sum = add(sum, (dd){power.hi * z * tail, 0});
    sum.hi *= 2;
    sum.lo *= 2;
    return add(mul(LN2, (dd){e, 0}), sum);
}

/* sign * exp(t), rounded once, including subnormal results. */
static double exp_dd(dd t, double sign) {
    double k = nearbyint(t.hi / LN2.hi);
    dd r = add(t, mul(LN2, (dd){-k, 0}));
    r.hi /= 32;
    r.lo /= 32;
    dd sum = {1, 0}, term = {1, 0};
    for (int n = 1; n <= 5; n++) {
        term = divide_by(mul(term, r), n);
        sum = add(sum, term);
    }
    double tail = term.hi, extra = 0;
    for (int n = 6; n <= 12; n++) {
        tail *= r.hi / n;
        extra += tail;
    }
    sum = add(sum, (dd){extra, 0});
    for (int i = 0; i < 5; i++) sum = mul(sum, sum);
    int scale = (int)k;
    int exponent;
    frexp(sum.hi, &exponent);
    if (exponent + scale > -1022) return sign * scalbn(sum.hi, scale);
    /* Count in units of the smallest subnormal and round half to even. */
    double high = scalbn(sum.hi, scale + 1074), low = scalbn(sum.lo, scale + 1074);
    double units = floor(high), rest = (high - units) + low;
    if (rest > 0.5 || (rest == 0.5 && fmod(units, 2) != 0)) units += 1;
    return sign * scalbn(units, -1074);
}

static uint64_t bits_of(double x) { uint64_t u; memcpy(&u, &x, sizeof u); return u; }
static double double_of(uint64_t u) { double x; memcpy(&x, &u, sizeof x); return x; }

/* About one result in ten is too close to halfway for the fast evaluation. The
 * same reduction and polynomial are then summed without rounding the large
 * terms, for about 2^-65 relative error, and few cases remain in doubt. */
static int middle_pow(double ehi, double elo, double shifted, double tail,
                      double scale, double *result) {
    /* Outside this range the exact products lose bits. */
    if (!(scale > 0x1p-900 && scale < 0x1p900)) return 0;
    dd first = two_sum(ehi + shifted * EXP_NEGLN2HIN, shifted * EXP_NEGLN2LON);
    dd reduced = two_sum(first.hi, elo);
    double x = reduced.hi, low = first.lo + reduced.lo, x2 = x * x;
    double rest = x2 * (EXP_POLY[0] + x * EXP_POLY[1])
        + x2 * x2 * (EXP_POLY[2] + x * EXP_POLY[3]);
    /* exp(x) - 1, and the table's correction with its cross term */
    dd sum = two_sum(x, rest);
    dd series = two_sum(sum.hi, tail);
    double series_low = sum.lo + series.lo + tail * sum.hi + low * (1 + x);
    dd product = two_prod(scale, series.hi);
    dd value = two_sum(scale, product.hi);
    double correction = value.lo + product.lo + scale * series_low;
    double error = scale * (0x1.8p-65 + fabs(ehi) * 0x1p-67);
    double below = value.hi + (correction - error), above = value.hi + (correction + error);
    if (below != above) return 0;
    *result = below;
    return 1;
}

/* ax^y for finite ax > 0 and finite y, following pow.c of Arm Optimized
 * Routines (Copyright (c) 2018-2020, Arm Limited, MIT licence). Returns 0,
 * leaving the case to the slow path, when the result is near the ends of the
 * range or too close to halfway between two doubles to be sure of. */
static int fast_pow(double ax, double y, double *result) {
    if (!(fabs(y) >= 0x1p-65 && fabs(y) < 0x1p63)) return 0;
    uint64_t ix = bits_of(ax);
    if (ix >> 52 == 0) { /* normalise a subnormal */
        ix = bits_of(ax * 0x1p52);
        ix -= 52ULL << 52;
    }

    /* ln ax = hi + lo: ax = 2^k z, with z near c from the table. */
    uint64_t tmp = ix - 0x3fe6955500000000ULL;
    int i = (tmp >> 45) % 128;
    double kd = (double)((int64_t)tmp >> 52);
    uint64_t iz = ix - (tmp & 0xfffULL << 52);
    double z = double_of(iz);
    double zhi = double_of((iz + (1ULL << 31)) & (~0ULL << 32)), zlo = z - zhi;
    double rhi = zhi * LOG_TABLE[i].invc - 1.0, rlo = zlo * LOG_TABLE[i].invc;
    double r = rhi + rlo;
    double t1 = kd * LOG_LN2HI + LOG_TABLE[i].logc, t2 = t1 + r;
    double lo1 = kd * LOG_LN2LO + LOG_TABLE[i].logctail, lo2 = t1 - t2 + r;
    const double *A = LOG_POLY;
    double ar = A[0] * r, ar2 = r * ar, ar3 = r * ar2;
    double arhi = A[0] * rhi, arhi2 = rhi * arhi;
    double high = t2 + arhi2;
    double lo3 = rlo * (ar + arhi), lo4 = t2 - high + arhi2;
    double p = ar3 * (A[1] + r * A[2] + ar2 * (A[3] + r * A[4] + ar2 * (A[5] + r * A[6])));
    double low = lo1 + lo2 + lo3 + lo4 + p;
    double hi = high + low, lo = high - hi + low;

    /* y ln ax = ehi + elo */
    double yhi = double_of(bits_of(y) & (~0ULL << 27)), ylo = y - yhi;
    double lhi = double_of(bits_of(hi) & (~0ULL << 27)), llo = hi - lhi + lo;
    double ehi = yhi * lhi, elo = ylo * lhi + y * llo;
    if (!(fabs(ehi) >= 0x1p-54 && fabs(ehi) < 700)) return 0;

    /* exp: 2^(k/128) exp(r) = scale * (1 + t) */
    double shifted = EXP_INVLN2N * ehi + EXP_SHIFT;
    uint64_t ki = bits_of(shifted);
    shifted -= EXP_SHIFT;
    double x = ehi + shifted * EXP_NEGLN2HIN + shifted * EXP_NEGLN2LON + elo;
    int idx = 2 * (ki % 128);
    double tail = double_of(EXP_TABLE[idx]);
    double scale = double_of(EXP_TABLE[idx + 1] + (ki << 45));
    double x2 = x * x;
    double t = tail + x + x2 * (EXP_POLY[0] + x * EXP_POLY[1])
        + x2 * x2 * (EXP_POLY[2] + x * EXP_POLY[3]);

    /* Accept only if both ends of the error interval round to the same value. */
    double product = scale * t;
    double error = scale * (0x1p-57 + fabs(ehi) * 0x1p-67);
    double below = scale + (product - error), above = scale + (product + error);
    if (below != above) return middle_pow(ehi, elo, shifted, tail, scale, result);
    *result = below;
    return 1;
}

/* Binary digits needed for the significand of finite non-zero x. */
static int significant_bits(double x) {
    int e, bits = 53;
    double m = ldexp(frexp(fabs(x), &e), 53);
    while (fmod(m, 2) == 0) { m /= 2; bits--; }
    return bits;
}

double rkm_accurate_pow(double x, double y) {
    if (y == 0 || x == 1) return 1;
    if (isnan(x) || isnan(y)) return x + y;
    if (y == 1) return x;
    if (y == 2) return x * x;
    if (y == -1) return 1 / x;
    double ax = fabs(x);
    if (isinf(y)) {
        if (ax == 1) return 1;
        return (ax > 1) == (y > 0) ? INFINITY : 0;
    }
    int integer = floor(y) == y;
    int odd = integer && fmod(fabs(y), 2) == 1;
    double sign = odd && signbit(x) ? -1 : 1;
    if (x == 0 || isinf(x))
        return sign * ((isinf(x) != 0) == (y > 0) ? INFINITY : 0);
    if (x < 0 && !integer) return NAN;
    if (ax == 1) return sign;
    if (y == 0.5) return sqrt(ax);
    /* Small integer powers whose exact value fits in 104 bits: multiply out,
     * so that values halfway between two doubles round to even. */
    if (integer && y > 2 && y <= 64 && significant_bits(x) * y <= 104) {
        dd result = {ax, 0};
        for (int i = 1; i < (int)y; i++) result = mul(result, (dd){ax, 0});
        if (result.hi > 0x1p-960 && result.hi < 0x1p960) return sign * result.hi;
    }
    double fast;
    if (fast_pow(ax, y, &fast)) return sign * fast;
    dd logarithm = log_dd(ax);
    double estimate = y * logarithm.hi;
    if (estimate > 710) return sign * INFINITY;
    if (estimate < -746) return sign * 0.0;
    /* |estimate| is bounded, so |y| is far below the range of two_prod. */
    return exp_dd(mul(logarithm, (dd){y, 0}), sign);
}
