/* Correctly rounded x^y in practice, independent of the C library's pow, exp
 * and log, whose accuracy differs between systems. GPL-2-or-later.
 *
 * ln x and exp are evaluated in double-double arithmetic (about 32 digits)
 * using only +, -, *, / and exact scaling, so every IEEE binary64 platform
 * gets the same result. Compile with -ffp-contract=off: a fused multiply-add
 * would break the error-free transformations. */
#include <math.h>
#include "accurate-pow.h"

typedef struct { double hi, lo; } dd;

/* Exact a + b when |a| >= |b|. */
static dd quick_sum(double a, double b) {
    double s = a + b;
    return (dd){s, b - (s - a)};
}
static dd two_sum(double a, double b) {
    double s = a + b, v = s - a;
    return (dd){s, (a - (s - v)) + (b - v)};
}
/* Exact product (Dekker); operands must be below about 1e300. */
static dd two_prod(double a, double b) {
    const double split = 134217729.0;
    double p = a * b, t = split * a, u = split * b;
    double ah = t - (t - a), al = a - ah, bh = u - (u - b), bl = b - bh;
    return (dd){p, ((ah * bh - p) + ah * bl + al * bh) + al * bl};
}
static dd add(dd a, dd b) {
    dd s = two_sum(a.hi, b.hi), t = two_sum(a.lo, b.lo);
    s = quick_sum(s.hi, s.lo + t.hi);
    return quick_sum(s.hi, s.lo + t.lo);
}
static dd mul(dd a, dd b) {
    dd p = two_prod(a.hi, b.hi);
    return quick_sum(p.hi, p.lo + a.hi * b.lo + a.lo * b.hi);
}
static dd divide(dd a, dd b) {
    double q1 = a.hi / b.hi;
    dd r = add(a, mul(b, (dd){-q1, 0}));
    double q2 = r.hi / b.hi;
    r = add(r, mul(b, (dd){-q2, 0}));
    return add(quick_sum(q1, q2), (dd){r.hi / b.hi, 0});
}

/* a / b for an exactly representable b; much cheaper than divide. */
static dd divide_by(dd a, double b) {
    double q = a.hi / b;
    dd p = two_prod(q, b);
    return quick_sum(q, (a.hi - p.hi - p.lo + a.lo) / b);
}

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
    dd logarithm = log_dd(ax);
    double estimate = y * logarithm.hi;
    if (estimate > 710) return sign * INFINITY;
    if (estimate < -746) return sign * 0.0;
    /* |estimate| is bounded, so |y| is far below the range of two_prod. */
    return exp_dd(mul(logarithm, (dd){y, 0}), sign);
}
