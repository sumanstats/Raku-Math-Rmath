#!/usr/bin/env python3
# Author: Dr Suman Khanal
"""Write t/accuracy-reference.tsv: reference values for extreme cases.

Values are computed with mpmath at 60 or more digits from the exact binary64
inputs. SciPy supplies the families mpmath has no practical formula for
(noncentral t and F, studentized range); those rows are marked "scipy".

Usage (from the project root, needs mpmath, numpy and scipy):
    python3 tools/accuracy-reference.py
"""
import math
from fractions import Fraction

import mpmath as mp
from scipy import stats

mp.mp.dps = 60
INF = float("inf")
rows = []


def fmt(v):
    v = float(v)
    if math.isnan(v):
        return "NaN"
    if math.isinf(v):
        return "Inf" if v > 0 else "-Inf"
    return repr(v)


# Results next to a zero of the function. R gives the same values as this
# module: the absolute error is tiny but the relative error is not. These rows
# are checked against an absolute bound.
NEAR_ZERO = {("besselJ", (2.404825557695773, 0)): 1e-15,
             ("qlogis", (0.5000000001,)): 1e-18,
             ("lgamma", (0.999999999,)): 1e-15,
             ("lgamma", (2.000000001,)): 1e-15,
             ("lgamma", (-2.457024738220801,)): 1e-15,
             ("digamma", (1.4616321449683623,)): 1e-15}


def row(group, fn, args, value, opts=None, tol=1e-13):
    near = NEAR_ZERO.get((fn, tuple(args))) if all(
        not isinstance(v, (list, tuple)) for v in args) else None
    if near is not None:
        group, tol = "near-zero", near
    a = " ".join(",".join(fmt(x) for x in v) if isinstance(v, (list, tuple)) else fmt(v)
                 for v in args)
    o = ";".join(f"{k}={fmt(v)}" for k, v in (opts or {}).items())
    rows.append("\t".join([group, fn, a, o, fmt(value), repr(tol)]))


M = mp.mpf


def phi(z):
    return mp.erfc(-z / mp.sqrt(2)) / 2


def tails(group, fn, args, lower, upper, opts=None, tol=1e-13):
    """Rows for both tails, plain and logged."""
    for is_lower, value in ((1, lower), (0, upper)):
        base = dict(opts or {})
        base["lower_tail"] = is_lower
        row(group, fn, args, value, base, tol)
        other = upper if is_lower else lower
        if value > M("0.5"):
            logv = mp.log1p(-other)
        else:
            logv = mp.log(value) if value > 0 else -mp.inf
        row(group, fn, args, logv, dict(base, log_p=1), tol)


def quantile(group, fn, args, p, cdf, lo, hi, opts=None, tol=1e-13, geometric=False):
    """True quantile by bisection on an increasing cdf."""
    lo, hi, p = M(lo), M(hi), M(p)
    for _ in range(400):
        mid = mp.sqrt(lo * hi) if geometric else (lo + hi) / 2
        if cdf(mid) < p:
            lo = mid
        else:
            hi = mid
        if abs(hi - lo) <= abs(hi) * M("1e-25"):
            break
    row(group, fn, args, hi, opts, tol)


# ---- continuous families ------------------------------------------------
for x in (-37.5, -10, -1e-8, 0, 1.5, 8.25, 37.5):
    z = M(x)
    row("norm", "dnorm", [x], mp.npdf(z))
    row("norm", "dnorm", [x], -z * z / 2 - mp.log(2 * mp.pi) / 2, {"log": 1})
    tails("norm", "pnorm", [x], phi(z), phi(-z))
for x in (-1e5, 1e5):
    z = M(x)
    row("norm", "dnorm", [x], -z * z / 2 - mp.log(2 * mp.pi) / 2, {"log": 1})
for p in (1e-300, 1e-16, 0.025, 0.5000000001, 0.975, 1 - 1e-12):
    quantile("norm", "qnorm", [p], p, phi, -40, 40)

for x, rate in ((1e-300, 1), (1e-12, 3), (1, 0.5), (700, 1), (1e-8, 1e8)):
    l = M(rate) * M(x)
    row("exp", "dexp", [x, rate], M(rate) * mp.exp(-l))
    tails("exp", "pexp", [x, rate], -mp.expm1(-l), mp.exp(-l))
for p in (1e-300, 1e-17, 0.5, 1 - 1e-12):
    row("exp", "qexp", [p, 2], -mp.log1p(-M(p)) / 2)

for x in (-800, -40, 0, 1e-12, 40, 800):
    z = M(x)
    lo, hi = 1 / (1 + mp.exp(-z)), 1 / (1 + mp.exp(z))
    row("logis", "dlogis", [x], mp.log(lo) + mp.log(hi), {"log": 1})
    tails("logis", "plogis", [x], lo, hi)
for p in (1e-300, 1e-10, 0.5000000001, 1 - 1e-10):
    row("logis", "qlogis", [p], mp.log(M(p)) - mp.log1p(-M(p)))

for x in (-1e200, -1e10, -1, 0, 0.5, 1e10):
    z = M(x)
    lo = mp.atan(-1 / z) / mp.pi if z < 0 else M("0.5") + mp.atan(z) / mp.pi
    hi = mp.atan(1 / z) / mp.pi if z > 0 else M("0.5") - mp.atan(z) / mp.pi
    row("cauchy", "dcauchy", [x], 1 / (mp.pi * (1 + z * z)))
    tails("cauchy", "pcauchy", [x], lo, hi)
for p in (1e-200, 1e-10, 0.25, 0.75, 1 - 1e-10):
    q = M(p)
    row("cauchy", "qcauchy", [p], -1 / mp.tan(mp.pi * q) if q < M("0.5")
        else (M(0) if q == M("0.5") else 1 / mp.tan(mp.pi * (1 - q))))

for x, k, s in ((1e-10, 0.5, 1), (2, 3, 1.5), (30, 2, 1), (1e-200, 1.5, 1), (1.01, 500, 1)):
    k_, t = M(k), (M(x) / M(s)) ** M(k)
    row("weibull", "dweibull", [x, k, s], k_ / M(x) * t * mp.exp(-t), tol=3e-13)
    tails("weibull", "pweibull", [x, k, s], -mp.expm1(-t), mp.exp(-t), tol=3e-13)
    row("weibull", "qweibull", [0.001, k, s], M(s) * (-mp.log1p(-M(0.001))) ** (1 / k_))

for x, m, s in ((1e-300, 0, 1), (1, 0, 1), (1e10, 0, 3), (1.000001, 0, 1e-6)):
    z = (mp.log(M(x)) - m) / M(s)
    row("lnorm", "dlnorm", [x, m, s], -z * z / 2 - mp.log(M(x) * M(s) * mp.sqrt(2 * mp.pi)),
        {"log": 1})
    tails("lnorm", "plnorm", [x, m, s], phi(z), phi(-z))


def gamma_tails(a, x):
    a, x = M(a), M(x)
    if x < a + 1:
        lo = mp.gammainc(a, 0, x, regularized=True)
        return lo, 1 - lo
    hi = mp.gammainc(a, x, mp.inf, regularized=True)
    return 1 - hi, hi


with mp.workdps(400):
    for x, a in ((1e-10, 0.5), (1e-3, 2), (1, 1), (30, 2.5), (200, 3), (50, 100),
                 (100, 100), (200, 100), (1e-5, 1e-5), (700, 0.5)):
        lo, hi = gamma_tails(a, x)
        a_, x_ = M(a), M(x)
        row("gamma", "dgamma", [x, a], mp.exp((a_ - 1) * mp.log(x_) - x_ - mp.loggamma(a_)))
        tails("gamma", "pgamma", [x, a], lo, hi)
for p, a in ((1e-100, 2), (1e-5, 0.5), (0.5, 100), (0.999999, 3), (0.01, 0.1)):
    quantile("gamma", "qgamma", [p, a], p, lambda v: gamma_tails(a, v)[0],
             "1e-320", "1e4", geometric=True, tol=1e-12)
for x, df in ((1e-8, 1), (3.84, 1), (100, 5), (1500, 1000), (0.5, 0.01)):
    lo, hi = gamma_tails(M(df) / 2, M(x) / 2)
    tails("chisq", "pchisq", [x, df], lo, hi)


def beta_lower(a, b, x):
    return mp.betainc(M(a), M(b), 0, M(x), regularized=True)


for x, a, b in ((1e-10, 0.5, 0.5), (0.5, 2, 3), (0.999999, 2, 0.5), (0.01, 50, 2),
                (0.3, 100, 200), (1e-5, 1e-3, 5), (0.5, 1000, 1000)):
    with mp.workdps(120):
        lo = beta_lower(a, b, x)
        hi = beta_lower(b, a, 1 - M(x))
    a_, b_, x_ = M(a), M(b), M(x)
    row("beta", "dbeta", [x, a, b], mp.exp(
        (a_ - 1) * mp.log(x_) + (b_ - 1) * mp.log1p(-x_) - mp.log(mp.beta(a_, b_))))
    tails("beta", "pbeta", [x, a, b], lo, hi)
for p, a, b in ((1e-50, 2, 3), (0.5, 0.5, 0.5), (0.999, 10, 2), (0.01, 100, 200)):
    quantile("beta", "qbeta", [p, a, b], p, lambda v: beta_lower(a, b, v), "1e-60", 1,
             geometric=True, tol=1e-12)


def t_upper(x, df):
    x, df = M(x), M(df)
    tail = mp.betainc(df / 2, M("0.5"), 0, df / (df + x * x), regularized=True) / 2
    return tail if x >= 0 else 1 - tail


for x, df in ((0, 1), (1.96, 30), (-5, 2.5), (40, 10), (1e10, 1), (1e100, 2), (3, 1e6)):
    with mp.workdps(120):
        hi, lo = t_upper(x, df), t_upper(-x, df)
    x_, v = M(x), M(df)
    row("t", "dt", [x, df], mp.exp(
        mp.loggamma((v + 1) / 2) - mp.loggamma(v / 2) - mp.log(v * mp.pi) / 2
        - (v + 1) / 2 * mp.log1p(x_ * x_ / v)))
    tails("t", "pt", [x, df], lo, hi)
for p, df in ((1e-20, 3), (0.025, 1), (0.975, 30), (0.6, 0.5)):
    with mp.workdps(120):
        quantile("t", "qt", [p, df], p, lambda v: t_upper(-v, df), "-1e40", "1e40", tol=1e-12)

for x, a, b in ((1e-8, 1, 5), (1, 10, 10), (50, 3, 8), (1e6, 2, 30), (0.5, 100, 100)):
    a_, b_, x_ = M(a), M(b), M(x)
    with mp.workdps(120):
        lo = beta_lower(a_ / 2, b_ / 2, a_ * x_ / (a_ * x_ + b_))
        hi = beta_lower(b_ / 2, a_ / 2, b_ / (a_ * x_ + b_))
    tails("f", "pf", [x, a, b], lo, hi)

# ---- discrete families ---------------------------------------------------
for k, n, p in ((0, 10, 0.5), (3, 10, 1e-10), (999, 1000, 0.999), (500, 1000, 0.5),
                (0, 1000000, 1e-7), (7, 50, 0.9)):
    n_, p_ = M(n), M(p)
    with mp.workdps(400):
        pmf = mp.binomial(n, k) * p_ ** k * (1 - p_) ** (n - k)
        hi = beta_lower(k + 1, n - k, p_) if k < n else M(0)
        lo = beta_lower(n - k, k + 1, 1 - p_) if k < n else M(1)
    row("binom", "dbinom", [k, n, p], pmf)
    tails("binom", "pbinom", [k, n, p], lo, hi)
for k, lam in ((0, 1e-10), (5, 3), (100, 10), (0, 700), (1000, 1000), (50, 200)):
    with mp.workdps(400):
        hi, lo = gamma_tails(k + 1, lam)
    row("pois", "dpois", [k, lam], mp.exp(k * mp.log(M(lam)) - M(lam) - mp.loggamma(k + 1)))
    tails("pois", "ppois", [k, lam], lo, hi)
for k, p in ((0, 1e-12), (10, 0.5), (1000, 0.01), (100000, 1e-7)):
    q = 1 - M(p)
    row("geom", "dgeom", [k, p], M(p) * q ** k)
    tails("geom", "pgeom", [k, p], -mp.expm1((k + 1) * mp.log1p(-M(p))), q ** (k + 1))
for k, size, p in ((0, 1, 1e-10), (5, 3, 0.5), (100, 0.5, 0.1), (20, 1000, 0.99)):
    s, p_ = M(size), M(p)
    with mp.workdps(120):
        lo = beta_lower(s, k + 1, p_)
        hi = beta_lower(k + 1, s, 1 - p_)
    row("nbinom", "dnbinom", [k, size, p],
        mp.gamma(k + s) / (mp.gamma(s) * mp.factorial(k)) * p_ ** s * (1 - p_) ** k)
    tails("nbinom", "pnbinom", [k, size, p], lo, hi)
for k, m, n, d in ((0, 10, 7, 8), (5, 10, 7, 8), (50, 1000, 1000, 100), (0, 500, 500, 500),
                   (300, 500, 500, 500)):
    total = math.comb(m + n, d)
    pmf = [Fraction(math.comb(m, i) * math.comb(n, d - i), total) for i in range(d + 1)]
    exact = lambda f: M(f.numerator) / f.denominator
    row("hyper", "dhyper", [k, m, n, d], exact(pmf[k]))
    tails("hyper", "phyper", [k, m, n, d], exact(sum(pmf[:k + 1])), exact(sum(pmf[k + 1:])))
for k, n in ((0, 10), (20, 10), (100, 40), (400, 50)):
    counts = [1]
    for i in range(1, n + 1):
        counts = [(counts[j] if j < len(counts) else 0) + (counts[j - i] if j >= i else 0)
                  for j in range(len(counts) + i)]
    total = 2 ** n
    row("signrank", "dsignrank", [k, n], M(counts[k]) / total)
    row("signrank", "psignrank", [k, n], M(sum(counts[:k + 1])) / total)
for k, m, n in ((0, 5, 7), (12, 5, 7), (100, 20, 30)):
    table = {}

    def ways(u, a, b):
        if u < 0:
            return 0
        if a == 0 or b == 0:
            return 1 if u == 0 else 0
        if (u, a, b) not in table:
            table[u, a, b] = ways(u - b, a - 1, b) + ways(u, a, b - 1)
        return table[u, a, b]

    total = math.comb(m + n, n)
    row("wilcox", "dwilcox", [k, m, n], M(ways(k, m, n)) / total)
    row("wilcox", "pwilcox", [k, m, n], M(sum(ways(i, m, n) for i in range(k + 1))) / total)


# ---- noncentral families -------------------------------------------------
def nchisq_lower(x, df, ncp):
    x, df, half = M(x), M(df), M(ncp) / 2
    total, weight, j = M(0), mp.exp(-half), 0
    while j < half or weight > M("1e-45"):
        total += weight * mp.gammainc(df / 2 + j, 0, x / 2, regularized=True)
        j += 1
        weight *= half / j
    return total


for x, df, ncp in ((0.5, 3, 1), (10, 2, 5), (1e-3, 1, 0.5), (100, 5, 50), (200, 3, 100)):
    lo = nchisq_lower(x, df, ncp)
    row("noncentral", "pchisq", [x, df], lo, {"ncp": ncp}, tol=1e-10)
for x, df, ncp in ((1, 5, 0.5), (5, 10, 3), (-2, 4, 1), (30, 20, 25)):
    row("noncentral", "pt", [x, df], stats.nct.cdf(x, df, ncp), {"ncp": ncp}, tol=1e-9)
    row("noncentral", "dt", [x, df], stats.nct.pdf(x, df, ncp), {"ncp": ncp}, tol=1e-9)
for x, a, b, ncp in ((1, 3, 10, 2), (4, 5, 20, 8)):
    row("noncentral", "pf", [x, a, b], stats.ncf.cdf(x, a, b, ncp), {"ncp": ncp}, tol=1e-8)
for q, k, df in ((3.5, 3, 12), (5, 6, 30), (1, 2, 5)):
    row("tukey", "ptukey", [q, 1, k, df], stats.studentized_range.cdf(q, k, df), tol=1e-7)

# ---- special functions ---------------------------------------------------
for x in (1e-300, 1e-10, 0.5, 1.4616321449683623, 10.5, 170.5, -0.5, -1.5 + 1e-10, -100.5):
    row("special", "gamma", [x], mp.gamma(M(x)))
for x in (1e-300, 1e-10, 0.999999999, 2.000000001, 1e10, 1e300, -2.5, -2.457024738220801):
    row("special", "lgamma", [x], mp.log(abs(mp.gamma(M(x)))) if abs(x) < 1e5
        else mp.loggamma(M(x)))
for x in (1e-10, 0.5, 1.4616321449683623, 10, 1e10, -0.5000001):
    row("special", "digamma", [x], mp.digamma(M(x)))
    row("special", "trigamma", [x], mp.polygamma(1, M(x)))
for x, n in ((0.5, 2), (3, 3), (20, 5)):
    row("special", "psigamma", [x, n], mp.polygamma(n, M(x)))
for a, b in ((1e-10, 1), (0.5, 0.5), (100, 200), (1e-3, 1e3), (1e5, 1e-5)):
    v = mp.gamma(M(a)) * mp.gamma(M(b)) / mp.gamma(M(a) + M(b))
    row("special", "beta", [a, b], v)
    row("special", "lbeta", [a, b], mp.log(v))
for n, k in ((50, 3), (100, 50), (1000, 500), (5.5, 2), (-3.5, 4)):
    v = mp.binomial(M(n), k)
    row("special", "choose", [n, k], v)
    row("special", "lchoose", [n, k], mp.log(abs(v)))
for x in (-0.999999, -1e-10, 1e-300, 1e-8, 0.5, 100):
    z = M(x)
    row("special", "log1pmx", [x], mp.log1p(z) - z)
    row("special", "log1p", [x], mp.log1p(z))
    row("special", "expm1", [x], mp.expm1(z))
for x in (-800, -40, 1e-12, 18, 33.3, 40, 800):
    row("special", "log1pexp", [x], mp.log1p(mp.exp(M(x))))
for x in (1e-300, 1e-10, 0.5, math.log(2), 0.7, 40, 700):
    row("special", "log1mexp", [x], mp.log(-mp.expm1(-M(x))) if x < 1 else mp.log1p(-mp.exp(-M(x))))
for x in (-0.5, -1e-10, 1e-300, 1e-8, 0.5, 1, 100):
    z = M(x)
    row("special", "lgamma1p", [x], mp.loggamma(1 + z) if abs(x) > 1e-100 else -mp.euler * z)
for x, y in ((0, -40), (1000, 1000), (-1000, -1001), (1e-20, -50)):
    row("special", "logspace_add", [x, y], M(x) + mp.log1p(mp.exp(M(y) - M(x))))
for x, y in ((0, -40), (1000, 999.999999), (-1000, -1001), (1e-10, 0)):
    row("special", "logspace_sub", [x, y], M(x) + mp.log(-mp.expm1(M(y) - M(x))))
for x in (1e-20, 0.25, 0.5, 1.0000000001, 12345.678, 1e10 + 0.5):
    for name, f in (("sinpi", mp.sinpi), ("cospi", mp.cospi),
                    ("tanpi", lambda v: mp.sinpi(v) / mp.cospi(v))):
        if name == "tanpi" and x % 1 == 0.5:
            continue
        row("special", name, [x], f(M(x)))
for name, x in (("cospi", 0.4999999999), ("cospi", 1.5000000001), ("cospi", -12345.5000001),
                ("sinpi", 0.9999999999), ("sinpi", -2.0000000001), ("tanpi", 0.4999999999),
                ("tanpi", 0.9999999999), ("tanpi", 1.4999999)):
    f = {"cospi": mp.cospi, "sinpi": mp.sinpi,
         "tanpi": lambda v: mp.sinpi(v) / mp.cospi(v)}[name]
    row("special", name, [x], f(M(x)))
for x, nu in ((1e-10, 0), (1, 0.5), (10, 2), (50, 1), (500, 3), (2.404825557695773, 0)):
    with mp.workdps(300):
        z, v = M(x), M(nu)
        row("bessel", "besselJ", [x, nu], mp.besselj(v, z), tol=1e-12)
        row("bessel", "besselY", [x, nu], mp.bessely(v, z), tol=1e-12)
        row("bessel", "besselI", [x, nu], mp.besseli(v, z), tol=1e-12)
        row("bessel", "besselK", [x, nu], mp.besselk(v, z), tol=1e-12)


# ---- vector summaries ----------------------------------------------------
def exact(xs):
    return [Fraction(float(x)) for x in xs]


def real(f):
    return M(f.numerator) / f.denominator


def moments(x, y):
    x, y = exact(x), exact(y)
    mx, my = sum(x) / len(x), sum(y) / len(y)
    return (sum((a - mx) * (b - my) for a, b in zip(x, y)),
            sum((a - mx) ** 2 for a in x), sum((b - my) ** 2 for b in y))


vectors = [
    [1e15 + 1, 1e15 + 2, 1e15 + 4], [1e8 + 0.1, 1e8 + 0.2, 1e8 + 0.7, 1e8 + 0.3],
    [1.0, 1.0000000000000002, 1.0000000000000004, 1.0], [1e200, 2e200, 4e200],
    [1e-200, 2e-200, 4e-200], [1e16, 1.0, -1e16, 3.0, 7.0], [1e308, 1e308, -1e308],
    [0.1] * 9 + [0.2],
]
for v in vectors:
    xs = exact(v)
    n = len(xs)
    mean = sum(xs) / n
    ss = sum((a - mean) ** 2 for a in xs)
    var = real(ss) / (n - 1)
    row("summary", "sum", [v], real(sum(xs)), tol=0.0)
    row("summary", "mean", [v], real(mean), tol=0.0)
    row("summary", "sd", [v], mp.sqrt(var))
    if var < M("1e308"):
        row("summary", "var", [v], var)
    if mean != 0:
        row("summary", "cv", [v], mp.sqrt(var) / real(mean))
for x, y in (
        ([1e15 + 1, 1e15 + 2, 1e15 + 4], [1.0, 2.0, 4.0]),
        ([1e8 + 0.1, 1e8 + 0.2, 1e8 + 0.7, 1e8 + 0.3], [3.0, 1.0, 2.0, 5.0]),
        ([1.0, 1.0000000000000002, 1.0000000000000004, 1.0], [1.0, 2.0, 3.0, 4.0]),
        ([1e200, 2e200, 4e200], [1e-200, 3e-200, 2e-200]),
        ([1e16, 1.0, -1e16, 3.0, 7.0], [1.0, 2.0, 3.0, 4.0, 5.0])):
    sxy, sxx, syy = moments(x, y)
    cov = real(sxy) / (len(x) - 1)
    row("summary", "cov", [x, y], cov)
    row("summary", "cor", [x, y], real(sxy) / mp.sqrt(real(sxx) * real(syy)))
for v in ([1e200, -1e200], [3e-200, 4e-200], [1.0, 1e-9, -3.0]):
    row("summary", "norm", [v], mp.sqrt(sum(M(a) ** 2 for a in v)))
for x, y in (([1e8 + 1, -1e8], [1e8 - 1, 1e8]), ([0.1, 0.2, -0.3], [3.0, 3.0, 3.0]),
             ([1 + 2.0 ** -30, -1.0], [1 - 2.0 ** -30, 1.0])):
    row("summary", "dot", [x, y], real(sum(a * b for a, b in zip(exact(x), exact(y)))), tol=0.0)
for v, p in (([1e308, -1e308], 0.25), ([-1e308, 1e308], 0.75), ([1.0, 2.0, 4.0, 8.0], 0.9),
             ([1e15 + 1, 1e15 + 2, 1e15 + 4], 0.3)):
    xs = sorted(exact(v))
    h = (len(xs) - 1) * Fraction(p)
    lo = math.floor(h)
    row("summary", "quantile", [v, p], real(xs[lo] + (h - lo) * (xs[lo + 1] - xs[lo])),
        tol=2e-16)
for a, b, n in ((0.0, 1.0, 11), (-1e308, 1e308, 5), (1e16, 1e16 + 8, 5), (0.1, 0.7, 7)):
    for i in range(n):
        v = Fraction(a) + (Fraction(b) - Fraction(a)) * i / (n - 1)
        row("summary", "linspace", [a, b, n, i], real(v), tol=4e-16)

for v in vectors:
    xs = exact(v)
    n = len(xs)
    mean = sum(xs) / n
    sd = mp.sqrt(real(sum((a - mean) ** 2 for a in xs)) / (n - 1))
    for i in range(n):
        row("summary", "scale", [v, i], real(xs[i] - mean) / sd)
    o = sorted(xs)
    row("summary", "median", [v], real((o[(n - 1) // 2] + o[n // 2]) / 2), tol=2e-16)
for v in ([1e200, -1e200, 3e199], [1.0, 2.0, 3.0], [1e-200, 5e-201]):
    for p in (1.5, 3, 40, 1000):
        row("summary", "pnorm_of", [v, p], mp.power(sum(abs(M(a)) ** p for a in v), 1 / M(p)),
            tol=1e-12)
for v in ([0.0, -40.0], [-1000.0, -1000.5, -1040.0], [700.0, 700.0, 660.0]):
    row("summary", "logspace_sum", [v], max(v) + mp.log(sum(mp.exp(M(a) - max(v)) for a in v)))
for v in ([1e-200] * 4 + [1e200] * 4, [1.0000001] * 40, [0.1, 3.0, -7.0, 1e150, 1e-150]):
    product = M(1)
    for i, a in enumerate(v):
        product *= M(a)
        if abs(product) < M("1e308"):
            row("summary", "cumprod", [v, i], product, tol=5e-15)
for a, b, step in ((0.0, 1.0, 0.1), (1e10, 1e10 + 1, 0.1), (-1.0, 1.0, 0.2)):
    for i in range(int(round((b - a) / step)) + 1):
        # R defines the elements as from + i * by in double arithmetic.
        row("summary", "seq", [a, b, step, i], a + i * step, tol=0.0)


def ranks(v):
    return [sum(b < a for b in v) + (sum(b == a for b in v) + 1) / 2 for a in v]


for x, y in (([1e15 + 1, 1e15 + 2, 1e15 + 4, 1e15 + 3], [1.0, 2.0, 4.0, 4.0]),
             ([1.0, 2.0, 2.0, 1e300, -1e300], [3.0, 1.0, 2.0, 5.0, 4.0])):
    sxy, sxx, syy = moments(ranks(x), ranks(y))
    row("summary", "spearman", [x, y], real(sxy) / mp.sqrt(real(sxx) * real(syy)))


def biweight(v, c=9):
    o = sorted(v)
    med = (o[(len(o) - 1) // 2] + o[len(o) // 2]) / 2
    dev = [a - med for a in v]
    o = sorted(abs(d) for d in dev)
    mad = (o[(len(o) - 1) // 2] + o[len(o) // 2]) / 2
    w = [d * (1 - (d / (c * mad)) ** 2) ** 2 if abs(d / (c * mad)) < 1 else 0 for d in dev]
    size = mp.sqrt(sum(real(a * a) for a in w))
    return [real(Fraction(a)) / size for a in w]


for x, y in (([1e15 + 1, 1e15 + 2, 1e15 + 4, 1e15 + 3, 1e15 + 9], [1.0, 2.0, 4.0, 3.0, 5.0]),
             ([1.0, 2.0, 3.0, 4.0, 100.0], [2.0, 1.0, 4.0, 3.0, -50.0])):
    wx, wy = biweight(exact(x)), biweight(exact(y))
    row("summary", "bicor", [x, y], sum(a * b for a, b in zip(wx, wy)))

with open("t/accuracy-reference.tsv", "w") as out:
    out.write(f"# mpmath {mp.__version__}; group, function, arguments, options, value, tolerance\n")
    out.write("\n".join(rows) + "\n")
print(len(rows), "rows")
