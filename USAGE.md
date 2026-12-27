# Using Math::Rmath from Raku

**Author:** Dr Suman Khanal

Build with `raku tools/build.raku`, test with `raku tools/test.raku`, and install
with `zef install .`. For source-tree examples use `raku -Ilib script.raku`.
See README for GCC/CMake/Ninja and OS-specific requirements.

## Start here

```raku
use Math::Rmath;
my $v = mv(1, 2, 3, 4);
say $v + 10;                  # MathVector(11, 12, 13, 14)
say $v * mv(2, 3);            # MathVector(2, 6, 6, 12)
say $v.mean.to_scalar;        # ordinary number: 2.5
say $v.pnorm;                 # one probability per element
say $v.slice('1:3');          # inclusive range, shared storage
say $v.slice('0:-1:2');       # positions 0,2, independent gather
say $v.where($v > 2);         # MathVector(3, 4)
```

Use quoted slice strings: `1:3` alone is not the range-string syntax.
Indexing/order/argsort start at zero. Use `.at(-1)` for the last value.
Lengths 4 and 2 recycle exactly; lengths 3 and 2 throw. Native storage contains
C doubles, so arbitrary-precision Raku integers/rationals are rounded on import.

## Complete public argument reference

These tables cover the supported high-level **Raku** API in `Math::Rmath`,
including qualified-only functions, optional imports and vector/RNG methods.
Inherited Raku methods and low-level `Native`/`Registry` implementation routines
are not ordinary end-user API. `NA`, `true`, `false` and `$*RMATH-RNG` are
exported values/variables, not functions.

### How to read the tables

* Mandatory arguments have **no default**. For functions in the generated
  numerical table only the first input may be positional; supply all further
  parameters by name.
  For example `dnorm(0, :mean(2), :sd(3))`, not `dnorm(0,2,3)`.
  Fully named `dnorm(:x(0), :mean(2), :sd(3))` is also valid.
* `x` means an observed value, `q` a cutoff, and `p` a probability. For `r*`,
  the leading mandatory `n` is the **draw count**, never a distribution
  parameter. In `rhyper`, `rwilcox` and `rsignrank` the count's named spelling
  is **nn** because the distribution itself already has an `n` parameter.
* An optional argument shown as `name=value` uses that value if omitted.
  “Not supplied” means leave the argument out; it is not a string to pass.
  `out` normally allocates a new result, although an inplace-marked input can
  supply implicit output storage. An explicit `out` must have the exact size.
* `rng=resolved stream` means explicit `:rng($r)`, then scoped `$*RMATH-RNG`,
  then the module default. Only random functions accept `rng`.
* Scalars, Arrays/Lists and MathVector values are accepted for numerical
  inputs/parameters, with exact recycling. Counts are ordinary scalar integers;
  controls such as `log` and `lower_tail` are scalar Bool or 0/1.
  Thus `:log` means `:log(True)` and `:!lower_tail` means `:lower_tail(False)`.
* All numerical functions return **MathVector**, including length-one results.
  Use `.to_scalar`, `.to_list` or `.to_arrayref` explicitly.

### All numerical functions and their variants

Every supported native specification is listed, plus the three noncentral
random batch compositions. A “ncp supplied” row requires `ncp` **to select that
form**; the function without `ncp` uses its central row instead. Zero is an
allowed explicit `ncp`, but specifying it can select a different random
composition/consumption pattern. The mean-form negative binomial requires
`mu` instead of `prob`; never supply both.

Gamma's `rate` is an alternative to `scale`: supply at most one. Omit both
for scale 1 (equivalently rate 1); do not pass a default `scale` alongside
an explicit `rate`. Exponential functions expose rate, default 1.
`expon_scaled=False` is the public Bessel default; its internal C encoding
is not the value to pass here.

`abs`, `sqrt`, `exp` and `log` below are vector functions. Call them qualified
(for example `Math::Rmath::sqrt($v)`), as methods (`$v.sqrt`), or import them
with `use Math::Rmath :DEFAULT, :math;`. They are not default imports.

<!-- BEGIN GENERATED ARGUMENT TABLE -->

| Function / selected form | Mandatory arguments | Optional arguments and defaults |
| --- | --- | --- |
| `dnorm` | `x` | `mean=0`, `sd=1`, `log=False`, `out=not supplied` |
| `pnorm` | `q` | `mean=0`, `sd=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qnorm` | `p` | `mean=0`, `sd=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rnorm` | `n` | `mean=0`, `sd=1`, `rng=resolved stream`, `out=not supplied` |
| `dunif` | `x` | `min=0`, `max=1`, `log=False`, `out=not supplied` |
| `punif` | `q` | `min=0`, `max=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qunif` | `p` | `min=0`, `max=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `runif` | `n` | `min=0`, `max=1`, `rng=resolved stream`, `out=not supplied` |
| `dgamma` | `x`, `shape` | `scale=1`, `rate=not supplied (alternative to scale)`, `log=False`, `out=not supplied` |
| `pgamma` | `q`, `shape` | `scale=1`, `rate=not supplied (alternative to scale)`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qgamma` | `p`, `shape` | `scale=1`, `rate=not supplied (alternative to scale)`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rgamma` | `n`, `shape` | `scale=1`, `rate=not supplied (alternative to scale)`, `rng=resolved stream`, `out=not supplied` |
| `dbeta` | `x`, `shape1`, `shape2` | `log=False`, `out=not supplied` |
| `pbeta` | `q`, `shape1`, `shape2` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qbeta` | `p`, `shape1`, `shape2` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rbeta` | `n`, `shape1`, `shape2` | `rng=resolved stream`, `out=not supplied` |
| `rbeta` (ncp supplied; batch composition) | `n`, `shape1`, `shape2`, `ncp` | `rng=resolved stream`, `out=not supplied` |
| `dlnorm` | `x` | `meanlog=0`, `sdlog=1`, `log=False`, `out=not supplied` |
| `plnorm` | `q` | `meanlog=0`, `sdlog=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qlnorm` | `p` | `meanlog=0`, `sdlog=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rlnorm` | `n` | `meanlog=0`, `sdlog=1`, `rng=resolved stream`, `out=not supplied` |
| `dchisq` | `x`, `df` | `log=False`, `out=not supplied` |
| `pchisq` | `q`, `df` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qchisq` | `p`, `df` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rchisq` | `n`, `df` | `rng=resolved stream`, `out=not supplied` |
| `df` | `x`, `df1`, `df2` | `log=False`, `out=not supplied` |
| `pf` | `q`, `df1`, `df2` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qf` | `p`, `df1`, `df2` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rf` | `n`, `df1`, `df2` | `rng=resolved stream`, `out=not supplied` |
| `rf` (ncp supplied; batch composition) | `n`, `df1`, `df2`, `ncp` | `rng=resolved stream`, `out=not supplied` |
| `dt` | `x`, `df` | `log=False`, `out=not supplied` |
| `pt` | `q`, `df` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qt` | `p`, `df` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rt` | `n`, `df` | `rng=resolved stream`, `out=not supplied` |
| `rt` (ncp supplied; batch composition) | `n`, `df`, `ncp` | `rng=resolved stream`, `out=not supplied` |
| `dbinom` | `x`, `size`, `prob` | `log=False`, `out=not supplied` |
| `pbinom` | `q`, `size`, `prob` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qbinom` | `p`, `size`, `prob` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rbinom` | `n`, `size`, `prob` | `rng=resolved stream`, `out=not supplied` |
| `dcauchy` | `x` | `location=0`, `scale=1`, `log=False`, `out=not supplied` |
| `pcauchy` | `q` | `location=0`, `scale=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qcauchy` | `p` | `location=0`, `scale=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rcauchy` | `n` | `location=0`, `scale=1`, `rng=resolved stream`, `out=not supplied` |
| `dexp` | `x` | `rate=1`, `log=False`, `out=not supplied` |
| `pexp` | `q` | `rate=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qexp` | `p` | `rate=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rexp` | `n` | `rate=1`, `rng=resolved stream`, `out=not supplied` |
| `dgeom` | `x`, `prob` | `log=False`, `out=not supplied` |
| `pgeom` | `q`, `prob` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qgeom` | `p`, `prob` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rgeom` | `n`, `prob` | `rng=resolved stream`, `out=not supplied` |
| `dhyper` | `x`, `m`, `n`, `k` | `log=False`, `out=not supplied` |
| `phyper` | `q`, `m`, `n`, `k` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qhyper` | `p`, `m`, `n`, `k` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rhyper` | `nn`, `m`, `n`, `k` | `rng=resolved stream`, `out=not supplied` |
| `dnbinom` | `x`, `size`, `prob` | `log=False`, `out=not supplied` |
| `pnbinom` | `q`, `size`, `prob` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qnbinom` | `p`, `size`, `prob` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rnbinom` | `n`, `size`, `prob` | `rng=resolved stream`, `out=not supplied` |
| `dpois` | `x`, `lambda` | `log=False`, `out=not supplied` |
| `ppois` | `q`, `lambda` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qpois` | `p`, `lambda` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rpois` | `n`, `lambda` | `rng=resolved stream`, `out=not supplied` |
| `dweibull` | `x`, `shape` | `scale=1`, `log=False`, `out=not supplied` |
| `pweibull` | `q`, `shape` | `scale=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qweibull` | `p`, `shape` | `scale=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rweibull` | `n`, `shape` | `scale=1`, `rng=resolved stream`, `out=not supplied` |
| `dlogis` | `x` | `location=0`, `scale=1`, `log=False`, `out=not supplied` |
| `plogis` | `q` | `location=0`, `scale=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qlogis` | `p` | `location=0`, `scale=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rlogis` | `n` | `location=0`, `scale=1`, `rng=resolved stream`, `out=not supplied` |
| `dwilcox` | `x`, `m`, `n` | `log=False`, `out=not supplied` |
| `pwilcox` | `q`, `m`, `n` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qwilcox` | `p`, `m`, `n` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rwilcox` | `nn`, `m`, `n` | `rng=resolved stream`, `out=not supplied` |
| `dsignrank` | `x`, `n` | `log=False`, `out=not supplied` |
| `psignrank` | `q`, `n` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qsignrank` | `p`, `n` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rsignrank` | `nn`, `n` | `rng=resolved stream`, `out=not supplied` |
| `dchisq` (ncp supplied) | `x`, `df`, `ncp` | `log=False`, `out=not supplied` |
| `pchisq` (ncp supplied) | `q`, `df`, `ncp` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qchisq` (ncp supplied) | `p`, `df`, `ncp` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rchisq` (ncp supplied) | `n`, `df`, `ncp` | `rng=resolved stream`, `out=not supplied` |
| `dbeta` (ncp supplied) | `x`, `shape1`, `shape2`, `ncp` | `log=False`, `out=not supplied` |
| `pbeta` (ncp supplied) | `q`, `shape1`, `shape2`, `ncp` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qbeta` (ncp supplied) | `p`, `shape1`, `shape2`, `ncp` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `df` (ncp supplied) | `x`, `df1`, `df2`, `ncp` | `log=False`, `out=not supplied` |
| `pf` (ncp supplied) | `q`, `df1`, `df2`, `ncp` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qf` (ncp supplied) | `p`, `df1`, `df2`, `ncp` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `dt` (ncp supplied) | `x`, `df`, `ncp` | `log=False`, `out=not supplied` |
| `pt` (ncp supplied) | `q`, `df`, `ncp` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qt` (ncp supplied) | `p`, `df`, `ncp` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `dnbinom` (mu parameterization) | `x`, `size`, `mu` | `log=False`, `out=not supplied` |
| `pnbinom` (mu parameterization) | `q`, `size`, `mu` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qnbinom` (mu parameterization) | `p`, `size`, `mu` | `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `rnbinom` (mu parameterization) | `n`, `size`, `mu` | `rng=resolved stream`, `out=not supplied` |
| `ptukey` | `q`, `nmeans`, `df` | `nranges=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `qtukey` | `p`, `nmeans`, `df` | `nranges=1`, `lower_tail=True`, `log_p=False`, `out=not supplied` |
| `gamma` | `x` | `out=not supplied` |
| `lgamma` | `x` | `out=not supplied` |
| `digamma` | `x` | `out=not supplied` |
| `trigamma` | `x` | `out=not supplied` |
| `psigamma` | `x` | `deriv=0`, `out=not supplied` |
| `beta` | `a`, `b` | `out=not supplied` |
| `lbeta` | `a`, `b` | `out=not supplied` |
| `choose` | `n`, `k` | `out=not supplied` |
| `lchoose` | `n`, `k` | `out=not supplied` |
| `besselI` | `x`, `nu` | `expon_scaled=False`, `out=not supplied` |
| `besselJ` | `x`, `nu` | `out=not supplied` |
| `besselK` | `x`, `nu` | `expon_scaled=False`, `out=not supplied` |
| `besselY` | `x`, `nu` | `out=not supplied` |
| `round` | `x` | `digits=0`, `out=not supplied` |
| `signif` | `x` | `digits=6`, `out=not supplied` |
| `trunc` | `x` | `out=not supplied` |
| `sign` | `x` | `out=not supplied` |
| `sinpi` | `x` | `out=not supplied` |
| `cospi` | `x` | `out=not supplied` |
| `tanpi` | `x` | `out=not supplied` |
| `log1pmx` | `x` | `out=not supplied` |
| `log1pexp` | `x` | `out=not supplied` |
| `log1mexp` | `x` | `out=not supplied` |
| `lgamma1p` | `x` | `out=not supplied` |
| `logspace_add` | `logx`, `logy` | `out=not supplied` |
| `logspace_sub` | `logx`, `logy` | `out=not supplied` |
| `pow1p` | `x`, `y` | `out=not supplied` |
| `abs` | `x` | `out=not supplied` |
| `sqrt` | `x` | `out=not supplied` |
| `exp` | `x` | `out=not supplied` |
| `log` | `x` | `out=not supplied` |
| `log1p` | `x` | `out=not supplied` |
| `expm1` | `x` | `out=not supplied` |
| `floor` | `x` | `out=not supplied` |
| `ceiling` | `x` | `out=not supplied` |

<!-- END GENERATED ARGUMENT TABLE -->

For nonrandom numerical methods the receiver supplies the first mandatory
input: `$v.dnorm(:mean(2))`, `$v.beta(:b(3))`, `$v.pow1p(:y(2))`.
The remaining arguments/defaults are exactly those in the table. Use free
`r*` functions with an ordinary scalar count rather than a vector receiver.

### Construction, summaries and other free functions

`v` below is the required vector/numeric input; methods in the next table omit
that argument because their receiver supplies it.

| Function | Mandatory arguments | Optional arguments and defaults |
| --- | --- | --- |
| `mv(*@items)` | None | Zero or more numeric, Array, List, Seq, Set, Bag, Mix or MathVector inputs; no inputs gives an empty vector |
| `seq(*@pos,*%o)` | None | R-style sequence: `seq()`, `seq(to)`, `seq(from,to)`, plus named `from`, `to`, `by`, `length`/`length_out`, `along_with` |
| `linspace(start,stop,num?)` | Positional `start`, `stop` | NumPy-style linear grid: `num=50` (positional or `:num`/`:n`), `endpoint=True`, `retstep=False` |
| `lazy-seq(from)` | Positional `from` | `by=1`, `to=not supplied` (infinite lazy Seq if omitted) |
| `sum(v)` | `v` | `na_rm=False` |
| `mean(v)` | `v` | `na_rm=False` |
| `min(v)` | `v` | `na_rm=False` |
| `max(v)` | `v` | `na_rm=False` |
| `median(v)` | `v` | `na_rm=False` |
| `var(v)` | `v` | `na_rm=False`; sample variance, denominator N-1 |
| `sd(v)` | `v` | `na_rm=False`; sample standard deviation |
| `cv(v)` | `v` | `na_rm=False`, `percent=False`; coefficient of variation (`sd / mean`, or `100 * sd / mean` with `:percent`) |
| `fivenum(v)` | `v` | `na_rm=True`; Tukey's five-number summary (min, lower hinge, median, upper hinge, max), matching R's `stats::fivenum` |
| `logspace_sum(v)` | `v` | `na_rm=False` |
| `dot(a,b)` | Positional `a`, `b` | None; exact-recycling inner product (also `$a ⋅ $b`) |
| `cov(x,y)` | Positional `x`, `y` | `na_rm=False`; sample covariance with pairwise removal when `:na_rm` |
| `cor(x,y)` | Positional `x`, `y` | `method='pearson'` (`pearson`, `spearman`, `kendall`, `bicor`/`biweight`), `na_rm=False`, `c=9` (for `bicor`) |
| `pearson_correlation_coef(x,y)` | Positional `x`, `y` | `na_rm=False`; Pearson product-moment correlation |
| `spearman_correlation_coef(x,y)` | Positional `x`, `y` | `na_rm=False`; Spearman rank correlation (average midranks for ties) |
| `kendall_correlation_coef(x,y)` | Positional `x`, `y` | `na_rm=False`; Kendall's tau-b rank correlation (tie-adjusted) |
| `bi_correlation_coef(x,y)` | Positional `x`, `y` | `na_rm=False`, `c=9`; robust biweight midcorrelation (Tukey bisquare weights) |
| `quantile(v,probs?)` | `v` | Positional `probs` or named `:probs`, default `[0,.25,.5,.75,1]`; `na_rm=False`, `type=7` only |
| `quantiles(v,probs?)` | `v` | Alias of `quantile`, same defaults |
| `IQR(v)` | `v` | `na_rm=False`, `type=7`; implemented via probabilities .25 and .75; do not override `probs` |
| `Math::Rmath::sort(v)` | `v` | `descending=False` or alias `decreasing`; `na_rm=False`; `na_last` omitted by default, which removes NA/NaN |
| `argsort(v)` | `v` | Same sorting controls/defaults; returns zero-based positions |
| `order(v)` | `v` | Alias of `argsort`, same defaults |
| `select(v,&predicate)` | Positional `v`, predicate callable | No optional arguments; calls predicate with `(value)` or `(value,index)` |
| `rmultinom(n,:size!,:prob!)` | Positional draw count `n`; named scalar `size`, named probability/weight vector `prob` | `rng=resolved stream`, `out=not supplied`; flattened draw-major output length `n * categories` |
| `dist(family,*%params)` | Positional family name (or existing `ProbabilityDistribution`) | Distribution parameters forwarded to `.d`, `.p`, `.q`, `.r`, `.sample`, `.lazy-sample` |
| `lazy-draw(&fn,*%opts)` | Positional generator callable (e.g. `&rnorm`) | `batch=1024`, `rng=resolved stream`, plus distribution parameters; returns infinite lazy Seq |
| `async-simulate(n,&work)` | Positional task count `n`, worker callable `($rng)` or `($rng,$index)` | `seed` or `rng` (not both; defaults to CMRG), `normal_kind='Inversion'`; returns List of Promises |
| `parallel-simulate(n,&work)` | Positional task count `n`, worker callable `($rng)` or `($rng,$index)` | Same as `async-simulate`; awaits all Promises and returns ordered List of results |
| `parallel-apply(v,&fn)` | Positional `v`, chunk callable `($chunk)` | `chunks=4`; splits into contiguous views, runs via Promises, concatenates MathVector |
| `rmath-supply(batch,&draw)` | Positional `batch` size, draw callable | `count=not supplied` (infinite if omitted), `rng=resolved stream`; returns Raku Supply |
| `rmath-registry()` | None | None; returns List of all 130 native operation metadata hashes |
| `rmath-spec(name)` | Positional function `name` | None; returns matching metadata hashes for `name` |
| `include_dir()` | None | None; returns the directory containing `rmath-raku.h` |

Sorting is deliberately **not imported**: use `$v.sort` or
`Math::Rmath::sort($v)`, never the language's built-in sort for this API.
For sort/order/argsort, omitting `na_last`, or supplying an undefined value,
removes NA/NaN. Explicit `:na_last(True)` keeps them last;
`:na_last(False)` keeps them first. `:na_rm` removes them regardless.
Do not pass both `descending` and `decreasing`.

### MathVector construction and methods

Construct with `mv`, `MathVector.from` or `MathVector.zeros`. The raw
`.new(:storage,:length,:offset)` constructor is internal, not a user allocation
interface.

| Call | Mandatory arguments after receiver | Optional arguments and defaults |
| --- | --- | --- |
| `MathVector.from(*@items)` | None | Same inputs/default as `mv` |
| `MathVector.zeros(n)` | Positional `n` | None |
| `$v.length`, `$v.elems`, `$v.end` | None | None; integer length and last index (`length - 1`) |
| `$v.at(index)`, `$v[index]` | Positional `index` | None; zero-based, supports negative indexes and `WhateverCode` (`*-1`) |
| `$v.slice(**@indices)` | None | Zero or more indexes, `Range`s (`1..3`, `1..^4`, `1..*`), `WhateverCode`, index collections or quoted inclusive slice strings; single contiguous Range/string returns a sharing view |
| `$v.set(:indices!,:values!)` | Named `indices`, `values` | None; exact value recycling; duplicate destination uses last value |
| `$v.copy` | None | None; independent storage, inplace flag reset |
| `$v.to_scalar` | None | None; requires length one |
| `$v.to_list`, `$v.list`, `$v.Seq`, `$v.Slip` | None | None; explicit List/Seq/Slip conversions (`MathVector` does `Positional` and `Iterable`) |
| `$v.to_arrayref` | None | None; returns a Raku Array copy, not a Perl reference |
| `$v.inplace` | None | None; enables implicit output mode, returns self |
| `$v.not_inplace` | None | None; clears implicit output mode, returns self |
| `$v.is-inplace` | None | None; reads the inplace flag, initially False |
| `$v.is_na` | None | None; mask is true for NA or numeric NaN |
| `$v.is_nan` | None | None; mask is true for numeric NaN only |
| `$v.not` | None | None; three-valued logical NOT (also prefix `¬$v`) |
| `$v.where(condition)` | Positional numeric mask | None; mask recycles exactly; unknowns produce NA, not silently discarded elements |
| `$v.select(&predicate)` | Positional callable | None; invoked with `(value)` or `(value,index)` |
| `$v.select_map(&transform)` | Positional callable | None; invoked with `(value)` or `(value,index)` for every element |
| `$v.drop_na` | None | None; removes NA and NaN |
| `$v.fill_na(value)` | Positional scalar `value` | None; replaces NA and NaN with `value` |
| `$v.dot(other)` | Positional vector/scalar | None; exact-recycling inner product (also `$v ⋅ $other`) |
| `$v.norm(p?)` | None | Positional `p=2` (`1`, `2`, `Inf`, or any positive real) |
| `$v.cumsum`, `$v.cumprod` | None | `na_rm=False`; cumulative sum/product |
| `$v.diff` | None | `lag=1`; lagged differences `x[i] - x[i - lag]` |
| `$v.scale`, `$v.zscore` | None | `.scale(:center=True, :scale=True, :na_rm=False)`; `.zscore(:na_rm=False)` standardizes. Unlike R, `:!center` still divides by the standard deviation |
| `$v.cov(other)`, `$v.cor(other)` | Positional `other` | `na_rm=False`; `.cor` also accepts `method='pearson'` and `c=9` |
| `$v.pearson_correlation_coef(other)`, `$v.spearman_correlation_coef(other)`, `$v.kendall_correlation_coef(other)`, `$v.bi_correlation_coef(other)` | Positional `other` | `na_rm=False`; `.bi_correlation_coef` also accepts `c=9` |
| `$v.summary` | None | `na_rm=False`; returns Hash with `n`, `na_count`, `min`, `q1`, `median`, `mean`, `q3`, `max`, `sd` |
| `$v.cv` | None | `na_rm=False`, `percent=False`; coefficient of variation (`sd / mean`) |
| `$v.fivenum` | None | `na_rm=True`; Tukey's five-number summary |
| `$v.approx(other)` | Positional `other` | `tol=1e-9`; elementwise approximate equality Bool (also `$v ≈ $other`) |
| `$v.chunk(size)` | Positional positive `size` | None; returns List of contiguous sharing-view chunks |
| `$v.Set` / `.to-set`, `$v.Bag` / `.to-bag`, `$v.Mix` / `.to-mix`, `$v.value-counts` | None | `na_rm=False`; Raku Set, Bag (frequency counts), or Mix |
| `$v.unique` | None | `na_rm=False`; distinct values in first-seen order as MathVector |
| `$v.sort` | None | `descending=False` or `decreasing`; `na_rm=False`; omitted `na_last` removes missing values |
| `$v.argsort` | None | Same sorting controls/defaults |
| `$v.order` | None | Same as `.argsort` |
| `$v.sum` | None | `na_rm=False` |
| `$v.mean` | None | `na_rm=False` |
| `$v.min` | None | `na_rm=False` |
| `$v.max` | None | `na_rm=False` |
| `$v.median` | None | `na_rm=False` |
| `$v.var` | None | `na_rm=False` |
| `$v.sd` | None | `na_rm=False` |
| `$v.logspace_sum` | None | `na_rm=False` |
| `$v.quantile(probs?)` | None | Positional `probs` or named `:probs`, default `[0,.25,.5,.75,1]`; `na_rm=False`, `type=7` |
| `$v.quantiles(probs?)` | None | Same as `.quantile` |
| `$v.IQR` | None | `na_rm=False`, `type=7`; fixed quartiles, do not pass `probs` |
| `$v.as_native` | None | None; borrowed descriptor retains owner; never free pointers yourself |
| `$v.Numeric` | None | None; numeric coercion requires exactly one element |
| `$v.Bool` | None | None; deliberately throws because whole-vector truth is ambiguous |
| `$v.Str`, `$v.gist` | None | None; bounded display, not full data serialization |

Arithmetic operators `+ - * / ** %`, comparisons `< <= > >= == !=`,
logical masks `+&` / `+|`, unary `-`, dot product `⋅`, approximate equality
`≈`, and three-valued logical NOT `¬` take the usual operand(s), with no
named/default arguments. Elementwise operators use exact recycling.
`MathVector` also does `VectorLike`, `Positional`, and `Iterable`, so Raku's
hyper operators (`»+»`, `».sqrt`, `.hyper`), `for @$v`, `.map`, `.grep`, and
`==>` feed pipelines work natively. See API for missing-value and floor-remainder behavior.

### Roles, distribution objects and metaprogramming

* `VectorLike`, `RandomSource`, `ProbabilityDistribution` — exported roles for
  type checking and user extensions (note: `ProbabilityDistribution` avoids
  shadowing Raku's built-in `Distribution` role).
* `Dist` (created via `dist($family, *%params)`) — does `ProbabilityDistribution`
  and exposes `.d($x)`, `.p($q)`, `.q($p)`, `.r($n)`, `.sample($n)`,
  `.lazy-sample(:$rng, :$batch=1024)`, `.family`, `.params`.
* `is vectorized` trait — wraps any scalar Raku `sub` to accept `MathVector`,
  `Positional`, or scalar inputs with exact recycling and `NA` propagation,
  returning a `MathVector`.

### RNG constructor, free controls and methods

`RNG` is the imported name for `Math::Rmath::RNG`, not a separate RNG class.
These controls return the values described below, not numerical MathVectors.

| Function / constructor | Mandatory arguments | Optional arguments and defaults |
| --- | --- | --- |
| `RNG.new(...)` | None for built-in algorithms | Named `kind='Mersenne-Twister'`, `normal_kind='Inversion'`; `seed` omitted generates a seed from the time, process id and a per-process counter; optional callbacks `uniform`, `normal`, `init` absent |
| `set_seed(seed)` | Positional integer seed | None; reseeds resolved stream and returns its RNG |
| `RNGkind(kind?,normal?)` | None | Omitted kind/normal leaves that selection unchanged; named `normal_kind` aliases positional `normal`, do not supply both; `sample_kind='Rejection'` only; returns uniform kind name |
| `Random_seed(state?)` | None for getter | Positional signed-word Array for setter; omitted reads resolved stream; setter infers/replaces uniform kind and returns state |
| `nextRNGStream(state)` | Positional CMRG integer-state Array | None; returns jumped state without changing input/resolved RNG |
| `nextRNGSubStream(state)` | Positional CMRG integer-state Array | None; returns jumped substream state without changing input/resolved RNG |

| RNG method | Mandatory arguments after receiver | Optional arguments and defaults |
| --- | --- | --- |
| `$r.kind` | None | None; returns canonical uniform name |
| `$r.normal_kind(name?)` | None for getter | Positional `name` selects algorithm; named `normal` callback absent by default; returns normal kind name |
| `$r.set_seed(seed)` | Positional integer seed | None; returns self |
| `$r.state(state?)` | None for getter | Positional signed-word Array restores state; omission reads state; returns Array |
| `$r.copy` | None | None; exact continuation including spare, not an independent statistical stream |
| `$r.supports(feature)` | Positional feature name | None; recognized names `state`, `checkpoint`, `streams`, `substreams`; unknown feature returns False |
| `$r.checkpoint(snapshot?)` | None for getter | Positional snapshot Hash restores; omission returns a Hash with `version`, `state`, `box_muller`; restore returns self |
| `$r.next_stream` | None | None; CMRG only; mutates and returns self |
| `$r.next_substream` | None | None; CMRG only; mutates and returns self |
| `$r.split(n)`, `$r.streams(n)` | Positional count `n` | None; CMRG only; returns List of `n` independent RNG streams |
| `$r.substreams(n)` | Positional count `n` | None; CMRG only; returns List of `n` independent RNG substreams |
| `$r.lazy-uniform` | None | `min=0`, `max=1`, `batch=1024`; returns infinite lazy Seq |
| `$r.lazy-normal` | None | `mean=0`, `sd=1`, `batch=1024`; returns infinite lazy Seq |
| `$r.supply(batch,&draw)` | Positional `batch` size, draw callable | `count=not supplied`; returns Raku Supply of MathVector batches |

Constructor seed may instead be a complete state Array: an omitted `kind` is
then inferred from its header, and its normal selection is restored from that
header. A scalar seed must be in **-2147483647..2147483647**.
Omission is not a reproducible default: give an explicit seed for replay.

`kind='user-supplied'` makes named `uniform` a **mandatory callable**, returning
a finite value strictly between 0 and 1. `normal_kind='user-supplied'` makes
named `normal` a **mandatory callable**, returning a finite standard normal.
Optional `init(seed)` is used when seeding a user-uniform generator.
The `.normal_kind('user-supplied', :normal(&callback))` setter also requires its
explicit callback; a previous stored callback does not remove that requirement.
Callback-owned state cannot be serialized automatically.

Use `RNGkind(Any,'Box-Muller')` or `RNGkind(:normal_kind('Box-Muller'))`
to change only normals. Global `RNGkind` does not install callback normals;
use an explicit RNG object. Its uniform-kind setter consumes an old-stream
uniform to initialize the replacement; it is not an alias for reseeding.
The constructor's `handle` argument and RNG `.protected(&work)` / `.draw(&work)`
methods are internal native-bridge hooks, not supported user extension points.
A callback must not wait on another thread that uses this module (for example `.finish` or `await`): the native lock is held while it runs, so both would wait forever.
`parallel-simulate` and `async-simulate` do not advance a supplied `:rng`, so a second call with the same generator repeats the same streams.
Do not pass raw handles or use them to bypass callback/error/locking safeguards.

## Idiomatic Raku data-science features

### Expressiveness: indexing, slicing, pipes and mathematical operators

```raku
use Math::Rmath;
my $v = mv(10, 20, 30, 40, 50);
say $v[0], ' ', $v[*-1];              # 10 50
say $v.slice(1..3);                   # sharing view (just like '1:3')
say $v.slice(2..*);                   # 30, 40, 50

# Feed pipeline
my $total = (mv(1, 2, 3, 4) ==> dnorm(:mean(2), :sd(1)) ==> sum());
say $total.to_scalar;

# Dot product, approximate equality, logical NOT, standardization & summaries
say mv(1, 2, 3) ⋅ mv(4, 5, 6);       # MathVector(32)
say mv(1.0, 2.0) ≈ mv(1.0 + 1e-12, 2.0); # True
say ¬mv(0, 1, NA);                    # MathVector(1, 0, NA)
say $v.zscore;                        # standardized (mean 0, sd 1)
say $v.summary;                       # Hash: min, q1, median, mean, q3, max, sd, n, na_count
say cov(mv(1, 2, 3, 4), mv(2, 4, 6, 8));
say cor(mv(1, 2, 3, 4), mv(2, 4, 6, 8));
```

### Extensibility: roles, Distribution objects and the `is vectorized` trait

```raku
my $d = dist('norm', :mean(10), :sd(2));
say $d.d(10);                         # density at 10
say $d.q(0.975);                      # 97.5% quantile
say $d.sample(5, :rng(RNG.new(:seed(42))));

# Turn any scalar Raku routine into an NA-propagating, recycling vector function
sub logit($p) is vectorized { ($p / (1 - $p)).log }
say logit(mv(0.2, 0.5, NA, 0.8));

# Runtime introspection of all 130 native specifications
say rmath-spec('dgamma')[0]<params>;  # [x shape scale]
```

### Collection processing: lazy sequences, hyper operators, sets and bags

```raku
my $r = RNG.new(:seed(7));
# Infinite lazy normal stream backed by batched native C draws
my @first-ten = $r.lazy-normal(:mean(0), :sd(1), :batch(256)).grep(* > 1).head(10);

# Hyper operators and Iterable methods
my $x = mv(1, 2, 3, 4);
say ($x »+» 10).List;                 # (11 12 13 14)
say ($x».sqrt).List;                  # (1 1.4142... 1.7320... 2)

# Frequency tables (Bag) and unique sets (Set) on discrete draws
my $counts = rpois(1000, :lambda(3), :rng($r)).Bag(:na_rm);
say $counts{3e0};                     # count of 3s
say mv(bag(1, 1, 2, 5)).sort;         # reconstruct MathVector from Bag
```

### Concurrency: deterministic parallel Monte Carlo and reactive Supplies

```raku
# Deterministic parallel simulation using independent L'Ecuyer-CMRG streams
my @means = parallel-simulate(4, -> $worker-rng, $i {
    rnorm(10_000, :mean($i), :rng($worker-rng)).mean.to_scalar
}, :seed(2026));

# Parallel chunked transformation over contiguous views
my $roots = parallel-apply(seq(1, 10_000, :length(10_000)), *.sqrt, :chunks(4));

# Reactive streaming batches via Supply
react {
    whenever RNG.new(:seed(99)).supply(100, &rnorm, :count(5)) -> $batch {
        say $batch.mean.to_scalar;
    }
}
```

## Understand the r* functions

`rnorm`, `runif`, `rgamma`, etc. **generate observations**. The first argument
is how many observations you want, not the seed and not a distribution parameter.

```raku
use Math::Rmath;
set_seed(123);                         # initialize the resolved stream
say runif(3);                         # about .28757752, .78830514, .40897692
set_seed(123);                         # restart that same stream
say runif(3);                         # same three observations again
say runif(3);                         # NEXT three, not a repeat
```

Do not reseed before every draw in real simulations. Seed once at the beginning.
A seed is a starting state, not a separate source of randomness per function.

```raku
set_seed(2026);
my $a = runif(10);
my $b = rnorm(10);
my $c = rgamma(10, :shape(2));
```

These consume one resolved RNG sequentially. Moving/removing the first call can
change later results. A distribution may consume several uniforms, use normal
generation internally, or use rejection sampling; there is no general
one-output/one-uniform rule.

Changing the uniform algorithm changes the source used by all r* paths.
Changing the normal algorithm directly changes normal draws and can also alter
other distributions that use normals internally. Uniform-only paths do not
directly use the normal algorithm, but their *later* position may differ after
earlier normal-dependent draws.

## Choose a distribution

```raku
my $rng = RNG.new(:seed(42));
say rnorm(6, :mean(10), :sd(2), :$rng);
say runif(6, :min(-1), :max(1), :$rng);
say rgamma(6, :shape(2), :rate(3), :$rng);       # or :scale(1/3), not both
say rbeta(6, :shape1(2), :shape2(5), :$rng);
say rlnorm(6, :meanlog(0), :sdlog(.5), :$rng);
say rchisq(6, :df(5), :$rng);
say rf(6, :df1(5), :df2(10), :$rng);
say rt(6, :df(8), :$rng);
say rbinom(6, :size(20), :prob(.3), :$rng);
say rcauchy(6, :location(0), :scale(1), :$rng);
say rexp(6, :rate(2), :$rng);
say rgeom(6, :prob(.4), :$rng);
say rhyper(6, :m(10), :n(20), :k(5), :$rng);
say rnbinom(6, :size(4), :prob(.6), :$rng);
say rnbinom(6, :size(4), :mu(3), :$rng);         # alternative parameterization
say rpois(6, :lambda(3), :$rng);
say rweibull(6, :shape(2), :scale(3), :$rng);
say rlogis(6, :location(0), :scale(1), :$rng);
say rwilcox(6, :m(4), :n(5), :$rng);
say rsignrank(6, :n(5), :$rng);
```

The distinction in `rhyper(6,:n(20))` matters: 6 is the draw count, 20 is the
population parameter. Fully named equivalents are
`rhyper(:nn(6),:m(10),:n(20),:k(5))`, `rwilcox(:nn(6),:m(4),:n(5))`
and `rsignrank(:nn(6),:n(5))`.

Noncentral generation:

```raku
my $rng = RNG.new(:seed(42));
say rchisq(6, :df(5), :ncp(2), :$rng);          # native R Mathlib kernel
say rbeta(6, :shape1(2), :shape2(3), :ncp(2), :$rng);
say rf(6, :df1(5), :df2(8), :ncp(2), :$rng);
say rt(6, :df(8), :ncp(-1), :$rng);
```

The last three are the same batch compositions as the Perl API. Their component
draw order matters for replay; replacing them with per-observation loops gives
a different seeded stream. An exact seeded match is not a requirement that
different R/per-module high-level compositions use the same algorithm.

## Vectorized parameters and output buffers

```raku
my $r = RNG.new(:seed(7));
say rnorm(6, mean => [0, 10], sd => 1, rng => $r);
# Means are 0,10,0,10,0,10, not two separate length-three batches.

my $buffer = MathVector.zeros(6);
rnorm(6, :rng($r), :out($buffer));
say $buffer;
say $buffer.dnorm;                       # density of each generated observation
```

All parameter lengths must divide a positive draw count. Empty generator
parameters with positive counts fail. A zero count returns an empty vector
only after validating parameters: `runif(0,:min(2),:max(1))` is still an error.
Invalid counts, recycling, bounds and out sizes are checked before drawing.
Validation failure does not advance RNG state.

## Prefer explicit RNG objects for reusable code

```raku
my $left = Math::Rmath::RNG.new(:seed(123));
my $right = Math::Rmath::RNG.new(:seed(123));
say runif(4, :rng($left));              # same first four
say runif(4, :rng($right));             # left did not change right

my $copy = $left.copy;
say rnorm(4, :rng($left));
say rnorm(4, :rng($copy));              # identical replay, including cache
```

Two equal seeds or a copy create identical sequences, **not statistically
independent streams**. For independent parallel streams, use CMRG jumps.
No second `use Math::Rmath::RNG` is needed and no `Rmath::RNG` alias exists.

## Dynamically scoped and default RNGs

Resolution order: explicit `:rng` → dynamically scoped `$*RMATH-RNG` → default.

```raku
my $experiment = RNG.new(:seed(10));
{
    my $*RMATH-RNG = $experiment;
    say runif(3);                     # experiment
    set_seed(11);                     # reseeds experiment, not default
    say rnorm(3);
}
say RNGkind();                        # default's uniform algorithm
RNGkind("L'Ecuyer-CMRG");
RNGkind(:normal_kind('Box-Muller'));
set_seed(123);
```

This is Raku dynamic scope, not Perl `local`. Do not create a lexical ordinary
variable called RNG expecting it to override generation. Use the explicit
argument for library APIs and concurrent simulations.

## Normal algorithms and the Box-Muller spare

```raku
my $normal = RNG.new(:seed(123), :normal_kind('Inversion'));
$normal.normal_kind('Box-Muller');
say rnorm(1, :rng($normal));            # creates a pair, returns one
my $checkpoint = $normal.checkpoint;   # includes the spare
my $next = rnorm(1, :rng($normal));     # can consume spare without uniforms
$normal.checkpoint($checkpoint);
say rnorm(1, :rng($normal));            # same next value
```

Other built-in choices: Ahrens-Dieter, Kinderman-Ramage and Buggy
Kinderman-Ramage. The Buggy variant is historical compatibility only. Inversion
remains the default. Rejection sample mode remains fixed; Rounding is rejected.

Box-Muller produces two normals from a pair of uniforms. Caching the unused
normal is normal behavior in R, not a numerical error we “fixed”.

| Operation | Spare |
| --- | --- |
| Read state/checkpoint | Preserved, no randomness consumed |
| Copy / restore full checkpoint | Preserved/restored |
| Uniform-only draws | Preserved |
| Restore integer state / reseed / select normal kind / stream jump | Cleared |

The integer `.Random.seed` representation does not contain this spare. Merely
restoring integer words is therefore not sufficient for exact Box-Muller
continuation after an odd count. Use checkpoint for full replay.

## Save and restore integer state

```raku
my $stream = RNG.new(:seed(123));
my @saved = $stream.state.List;
my $first = runif(5, :rng($stream));
$stream.state(@saved);                 # returns Array, not the RNG
say runif(5, :rng($stream));            # repeats first
my $restored = RNG.new(seed => @saved);

my @global = Random_seed().List;
Random_seed(@global);                  # replaces the resolved RNG
```

The header selects uniform/normal algorithms and Rejection mode. Words are
signed int32 as in R. Invalid lengths, unsupported headers, all-zero/invalid
component states and incompatible kinds fail. Do not truncate values, store
them as unsigned decimal and expect direct signed-state acceptance, or mix
states from unrelated RNGs. Serialize complete checkpoints with a format that
preserves signed integers and binary64 numeric precision; do not serialize
live pointers or callback closures.

## Parallel streams

```raku
my $base = RNG.new(kind => "L'Ecuyer-CMRG", :seed(123));
my $worker1 = $base.copy;
my $worker2 = $base.copy.next_stream;   # 2^127 transition
my $chunk2 = $worker1.copy.next_substream;  # 2^76 transition
my @a = runif(4, :rng($worker1)).to_list;
my @b = runif(4, :rng($worker2)).to_list;
```

Assign distinct explicit objects to workers before starting tasks. Shared-object
draws are protected, but scheduling determines who receives which observations.
`nextRNGStream(@state)` and `nextRNGSubStream(@state)` return new state Arrays
without changing the original object/global stream. Other uniform kinds reject
stream/substream operations. A jump resets the normal spare.

## User-supplied callbacks

```raku
my Int $word = 1;
my &uniform = sub {
    $word = (1664525 * $word + 1013904223) +& 0xffff_ffff;
    ($word + .5) / 4294967296
};
my $custom = RNG.new(kind => 'user-supplied',
    uniform => &uniform, init => sub ($seed) { $word = $seed +& 0xffff_ffff });
say runif(4, :rng($custom));

my $custom-normal = RNG.new(:seed(1), normal_kind => 'user-supplied',
    normal => sub { 0e0 });            # deterministic demonstration, NOT random
say rnorm(3, :mean(2), :sd(4), :rng($custom-normal));  # 2,2,2
```

The LCG is an API demonstration, not a recommended statistical generator.
Uniform callbacks must return finite values strictly inside (0,1); the explicit
normal callback supplies a finite **standard normal**, before mean/sd scaling.
Do not pass a uniform callback as if it were a normal callback.

Callbacks must not call back into Math::Rmath math/RNG controls, reseed the
active object, block indefinitely or throw across C. The adapter catches errors,
lets the current kernel finish cleanup and rethrows in Raku. Invalid callback
values do not become successful observations. Stream/state/checkpoint capabilities
for callbacks are limited; external closure state is your responsibility.
Copies of callback RNGs still reference the same user closure state.

## Multinomial draws

```raku
my $r = RNG.new(:seed(42));
my $draws = rmultinom(3, :size(20), prob => [2, 3, 5], :rng($r));
say $draws;                           # 3 successive length-three category blocks
say $draws.slice(0,1,2).sum;           # MathVector(20)
```

Weights need not sum to one. They must be finite, nonnegative, nonempty, and
not all zero. Normalization is range-aware even when an ordinary double sum
overflows. Size is an integer 0..INT_MAX; output length is draws × categories.
The native R multinomial kernel generates counts after normalization.

## Densities, tails, special functions

```raku
say dnorm([0,1], :log);
say pnorm(2, :!lower_tail, :log_p);     # log upper-tail probability
say qnorm(-100, :log_p);               # log probability input, not -100 probability
say pgamma(2, :shape(3), :rate(2));
say dchisq(2, :df(4), :ncp(1));
say besselI(1, :nu(2), :expon_scaled);
say psigamma(2, :deriv(1));
say beta(2, :b(3));
say choose(5, :k(2));
say logspace_add(1000, :logy(1001));
say mv(1,2,3).sqrt;
```

### Complete continuous distribution examples

```raku
say dunif(0.5, :min(0), :max(2)), ' ', qunif(0.25, :min(0), :max(2));
say dgamma(2, :shape(3), :rate(2)), ' ', qgamma(0.5, :shape(3), :scale(0.5));
say dbeta(0.4, :shape1(2), :shape2(5)), ' ', pbeta(0.4, :shape1(2), :shape2(5)),
    ' ', qbeta(0.5, :shape1(2), :shape2(5));
say dlnorm(1.5, :meanlog(0), :sdlog(0.5)), ' ', plnorm(1.5, :meanlog(0), :sdlog(0.5)),
    ' ', qlnorm(0.5, :meanlog(0), :sdlog(0.5));
say pchisq(3, :df(4)), ' ', qchisq(0.95, :df(4));
say df(1.5, :df1(5), :df2(10)), ' ', pf(1.5, :df1(5), :df2(10)), ' ', qf(0.95, :df1(5), :df2(10));
say dt(0.5, :df(8)), ' ', pt(0.5, :df(8)), ' ', qt(0.975, :df(8));
say dcauchy(0, :location(0), :scale(1)), ' ', pcauchy(1), ' ', qcauchy(0.75);
say dexp(1, :rate(2)), ' ', pexp(1, :rate(2)), ' ', qexp(0.5, :rate(2));
say dweibull(1.5, :shape(2), :scale(3)), ' ', pweibull(1.5, :shape(2), :scale(3)),
    ' ', qweibull(0.5, :shape(2), :scale(3));
say dlogis(0), ' ', plogis(0), ' ', qlogis(0.5);
say ptukey(3.5, :nmeans(4), :df(10)), ' ', qtukey(0.95, :nmeans(4), :df(10));
```

### Complete discrete distribution examples

```raku
say dbinom(3, :size(10), :prob(0.3)), ' ', pbinom(3, :size(10), :prob(0.3)),
    ' ', qbinom(0.5, :size(10), :prob(0.3));
say dgeom(2, :prob(0.4)), ' ', pgeom(2, :prob(0.4)), ' ', qgeom(0.5, :prob(0.4));
say dhyper(2, :m(10), :n(20), :k(5)), ' ', phyper(2, :m(10), :n(20), :k(5)),
    ' ', qhyper(0.5, :m(10), :n(20), :k(5));
say dnbinom(3, :size(4), :prob(0.6)), ' ', pnbinom(3, :size(4), :prob(0.6)),
    ' ', qnbinom(0.5, :size(4), :prob(0.6));
say dnbinom(3, :size(4), :mu(3)), ' ', pnbinom(3, :size(4), :mu(3)),
    ' ', qnbinom(0.5, :size(4), :mu(3));
say dpois(3, :lambda(2.5)), ' ', ppois(3, :lambda(2.5)), ' ', qpois(0.5, :lambda(2.5));
say dwilcox(4, :m(4), :n(5)), ' ', pwilcox(4, :m(4), :n(5)), ' ', qwilcox(0.5, :m(4), :n(5));
say dsignrank(5, :n(6)), ' ', psignrank(5, :n(6)), ' ', qsignrank(0.5, :n(6));
```

### Complete special, numeric and `:math` function examples

```raku
use Math::Rmath :DEFAULT, :math;
say gamma(5), ' ', lgamma(5), ' ', lgamma1p(0.5);
say digamma(2), ' ', trigamma(2), ' ', lbeta(2, :b(3)), ' ', lchoose(5, :k(2));
say besselJ(1, :nu(0)), ' ', besselK(1, :nu(1), :expon_scaled), ' ', besselY(1, :nu(0));
say round(3.14159, :digits(2)), ' ', signif(123.456, :digits(3)), ' ', trunc(-2.9), ' ', sign(-5);
say sinpi(0.5), ' ', cospi(1), ' ', tanpi(0.25);
say log1pmx(0.1), ' ', log1pexp(2), ' ', log1mexp(1), ' ', logspace_sub(1001, :logy(1000));
say pow1p(1, :y(3)), ' ', log1p(0.5), ' ', expm1(0.5), ' ', floor(-2.1), ' ', ceiling(2.1);
say abs(mv(-2, 3)), ' ', sqrt(mv(4, 9)), ' ', exp(mv(0, 1)), ' ', log(mv(1, e));
```

### Additional helper, correlation, stream and concurrency examples

```raku
# Sequences, summaries, ordering and correlations
say seq(5), ' ', seq(:from(1), :by(2), :length_out(5)), ' ', seq(:along_with(mv(10, 20, 30)));
say linspace(0, 1, 5), ' ', linspace(0, 1, 4, :!endpoint, :retstep)[1];
say lazy-seq(0, :by(0.5), :to(2)).List;
say cv(mv(2, 4, 5, 4, 5, 7)), ' ', fivenum(mv(1, 2, 3, 4, 5, 6));
say logspace_sum(mv(1000, 1001)), ' ', quantiles(mv(1, 2, 3, 4), [0.25, 0.75]);
say order(mv(3, 1, 1, 2)), ' ', dot(mv(1, 2, 3), mv(4, 5, 6));
my ($cx, $cy) = (mv(1, 2, 3, 4, 5, 6), mv(2, 4, 5, 4, 5, 7));
say pearson_correlation_coef($cx, $cy), ' ', spearman_correlation_coef($cx, $cy);
say kendall_correlation_coef($cx, $cy), ' ', bi_correlation_coef($cx, $cy);

# Functional CMRG stream jumps, lazy draws, async Promises, Supply, introspection and C header
my $cmrg = RNG.new(kind => "L'Ecuyer-CMRG", :seed(1));
my @s1 = nextRNGStream($cmrg.state);
my @s2 = nextRNGSubStream(@s1);
say @s2.elems;
say lazy-draw(&runif, :batch(8), :rng($cmrg)).head(4).List;
my @promises = async-simulate(2, -> $w { rnorm(10, :rng($w)).mean.to_scalar }, :seed(7));
say await(@promises);
react { whenever rmath-supply(4, &runif, :count(2), :rng($cmrg)) -> $b { say $b.length } }
say rmath-registry().elems, ' ', include_dir();
```

API's generated catalog contains a call example for every native operation
and variant, including all d/p/q/r families and numeric utilities.

## Missing values, sorting and numerical edges

```raku
my $v = mv(1, NA, NaN, 4);
say $v.is_na;                         # 0,1,1,0
say $v.is_nan;                        # 0,0,1,0
say $v.mean(:na_rm);                  # 2.5
say $v.select(-> $x,$i { !($x === NA) && !$x.isNaN && $x > 2 });
say mv(3,NA,1,NaN).sort(:na_last);
say mv(3,1,1,2).argsort;              # 1,2,3,0 (stable, zero-based)
say Math::Rmath::sort(mv(3,1,2));
say mv(1,2,3,4).quantile;
say mv(1,2,3,4).IQR;

say mv(1e308,1e308,-1e308).sum;        # finite 1e308
say mv(1e308,1e308).mean;              # finite 1e308
say mv(-1e200,1e200).var;              # Inf: variance exceeds double range
say mv(-1e200,1e200).sd;               # finite ~1.414213562373095e200
say mv(0,1e-200).sd;                  # finite even though variance underflows
say mv(1e16,1e16+2,1e16+2).var;        # 4/3, deliberate accuracy policy
say punif(0, min => -1e308, max => 1e308); # .5, despite overflowing b-a
```

NA is a singleton so it remains in Lists; do not substitute Nil and accidentally
drop an entry. Negative scale/sd, invalid probability, nonintegral counts,
incompatible lengths, invalid slice bounds and non-type-7 quantiles throw.
NaN domain results such as `tanpi(.5)` remain numeric NaNs.

Ordinary comparison syntax creates a mask vector. Do not put that vector
directly in `if`; use `.at`, `.to_scalar`, `.where` or an explicit summary.
For object identity use `===`, not `==`.

## Update the module after changing source

Run the following from the **Raku distribution directory**, which contains
`META6.json`, `Build.rakumod` and `USAGE.md`. In this repository that is
`raku/Math-Rmath`; in the standalone download it is the extracted top directory.
Raku and Perl distributions are independent: rebuilding the Perl XS module
does **not** rebuild or reinstall this Raku module.

### 1. Choose the appropriate update path

| What changed | What to do |
| --- | --- |
| Only tutorial prose/examples | Edit the docs outside generated markers; run documented examples and the usage-table check |
| Raku wrappers/vector/RNG logic | Edit `lib/Math/Rmath.rakumod`, add a focused regression, test with `-Ilib`; no C recompilation is needed unless the native interface also changed |
| C bridge or numerical helpers | Edit `native/`, rebuild with GCC/CMake/Ninja, then test; stop processes using the library first |
| Registered functions/parameters/defaults | Update the reference inventory and regenerate Raku metadata, dispatch, wrappers and documentation together; see step 3 |
| NativeCall/C signatures | Update `Native.rakumod`, C declarations/definitions and public header together; review ABI-version checks in DESIGN; rebuild and test |
| Vendored R source version | Follow CONTRIBUTION's upstream procedure, provenance/checksum checks and reference comparisons; do not modify individual vendored files as a wrapper fix |

For development against your checkout:

```sh
raku -Ilib examples/EXAMPLES.raku
raku tools/update-usage.raku --check
```

`-Ilib` selects source-tree modules, not a previously installed release.
Start a **new Raku process** after changes. A running program can retain old
Raku code or a loaded shared library, even after reinstalling; on Windows a
loaded DLL can also prevent replacement.

### 2. Rebuild native code when needed, then test

```sh
raku tools/build.raku
raku tools/test.raku
raku -Ilib examples/EXAMPLES.raku
```

The build helper configures CMake and runs Ninja using GCC by default. Ninja
rebuilds changed dependencies and places the shared library in
`resources/libraries` with the platform's correct filename. It does not install
the updated distribution into zef's repository.

When changing compiler, architecture or instrumentation, use a new build
directory rather than reusing an incompatible CMake cache. For example, with
an unused `build-clean` directory:

```sh
cmake -S . -B build-clean -G Ninja -DCMAKE_C_COMPILER=gcc -DCMAKE_BUILD_TYPE=Release
cmake --build build-clean
```

The table checker is part of the test suite. Ordinary doc-only edits do not
require recompiling C; release preparation should run the complete suite.

### 3. Keep generated argument documentation synchronized

Never hand-edit the numerical table between its generated markers. Its
mandatory arguments/defaults come from the Raku registry; its common flags
and parameterization rules are added by the documentation generator:

```sh
raku tools/update-usage.raku
raku tools/update-usage.raku --check
```

This requires Raku only, not Perl, R or a compiled library. It updates this
USAGE table, not the manually maintained helper/method tables. When changing
a helper/method signature, update the corresponding manual row and example too.

The authoritative cross-language function inventory is the Perl reference
registry. In the complete monorepo, after an intentional API change there:

```sh
perl tools/sync-perl-reference.pl
raku tools/update-usage.raku --check
```

The synchronizer regenerates registry/dispatch/wrappers, the API catalog and
this numerical usage table, and recopies the pinned vendor snapshot. It
requires the sibling Perl source tree; it is **not** an end-user build step.
Do not change one language's operation IDs independently, or edit only a
generated Raku registry/dispatch file.

If mathematical behavior or stream consumption changes, regenerate the
appropriate reference fixtures using the contributor tools and independently
verify them. `tools/reference-cases.pl` needs the built sibling Perl reference;
`tools/r-reference.R` needs the explicitly supported R runtime. Do not replace
expected values with new module output simply to make a failure disappear.
Review API/DESIGN/USAGE descriptions of any intentional behavior change.

### 4. Record changes and prepare the next version

You may edit `Changes` manually. Keep user-visible additions, fixes,
compatibility changes and any RNG replay impact under **Unreleased** while
developing, then move them under the actual version/date for release.
For example, the next decimal release after 0.80 could be **0.81**.

| Location | Release update |
| --- | --- |
| `META6.json` | Change the distribution's string `version` |
| `lib/Math/Rmath.rakumod` | Change the public `VERSION` constant to match |
| `CMakeLists.txt` | Change the binding's `project(... VERSION ...)` |
| `README.md`, `API.md` and other versioned release headers | Keep release labels accurate |
| `Changes` | Record version/date and the changes shipped |

These are the **binding's** versions, not R's version. A wrapper bug fix must
not change `vendor/R/VERSION` or pretend a different upstream R was vendored.
The native ABI version is also separate: review/bump it only when its
compatibility contract changes, with matching C and Raku checks.

### 5. Install the updated release and restart consumers

After changing versions consistently and passing tests:

```sh
zef install .
```

Zef's normal installation builds and tests the source before installation.
Do not use `--/test` or flags that ignore build/test errors for a release.
A same-version install may be skipped as already installed: use `-Ilib` for
same-version development, and give a new distributable release a new version.
Editing a checkout alone does not update an installed module.

Restart programs using the old module. After actually creating/installing
version 0.81, confirm that exact version rather than accidentally testing 0.80:

```sh
raku -e 'use Math::Rmath:ver<0.81>; say Math::Rmath::VERSION'
```

For installation checks without touching your normal repository, choose a
fresh local prefix (this example is temporary output under ignored `build`):

```sh
zef --install-to='inst#./build/install-check' install .
raku -Iinst#./build/install-check -e 'use Math::Rmath; say Math::Rmath::VERSION'
```

Before distributing, include metadata, generated sources, vendor notices,
headers, docs, fixtures and hidden workflow files. Exclude build/precompile
caches. Rebuild platform libraries on the target OS; a Linux `.so` is not a
Windows `.dll` or macOS `.dylib`. Run the supplied three-platform CI and
report only checks that actually passed. See CONTRIBUTION for release and
upstream-vendoring details; Raku releases are not Perl CPAN uploads.

## Verification and limits

The tests cover all registered specs against the Perl module, every built-in
uniform/normal combination against R 4.6.2 fixtures (including complete state),
cache/checkpoint replay, callbacks, views/bitmap boundaries, exact recycling,
zero-draw validation, special-function poles, wide uniforms and extreme summaries.

Fixtures are not an exhaustive proof. No promise is made of identical bits for
every host libm result, exact arbitrary-precision arithmetic, secure cryptographic
randomness, working native pointers after their owner dies, or interoperability
with mismatched OS/CPU/C runtimes. See DESIGN for memory/error boundaries.
