/* Double-double arithmetic: a value is the unevaluated sum hi + lo.
 * GPL-2-or-later. Used by accurate-pow.c and special.h. */
#ifndef RAKU_RMATH_DD_H
#define RAKU_RMATH_DD_H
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
#endif
