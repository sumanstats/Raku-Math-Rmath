# Math::Rmath Raku — API

**Author:** Dr Suman Khanal · **Version:** 0.84

## Calling conventions

```raku
use Math::Rmath;
my $v = mv(0, 1, 2);
say dnorm($v, :mean(0), :sd(1));
say pnorm(q => $v, lower_tail => False, log_p => True);
say $v.pnorm(:!lower_tail, :log_p);
```

Only the observation/count may be positional; all remaining parameters are
named. Fully named calls are supported. R dot names become underscores.
Inputs are numeric scalars/numeric strings, Arrays/Lists, MathVector, and NA.
An undefined type object such as Any imports as NA. Invalid strings fail.

Every numerical function returns MathVector; use `.to_scalar`, `.to_list` or
`.to_arrayref` explicitly. Methods forward registered calls to the same invoker.
Raku Rat/Int inputs are converted to C double. Counts and indexes are checked.

Default imports provide distributions, special functions except scalar-conflict
`abs/sqrt/exp/log`, constructors, summaries, RNG helpers, NA, true and false.
Use `$v.sqrt`, `$v.log`, `$v.abs`, `$v.exp` or qualified
`Math::Rmath::sqrt($v)` for vector results; `:math` additionally imports these
four names (`use Math::Rmath :DEFAULT, :math;` imports both groups).
`Inf`, `-Inf` and `NaN` are already Raku constants.
Imports are selected with Raku export tags.

Sorting is **not** exported: use `$v.sort` or `Math::Rmath::sort($v)`.

## Common distribution options

| Prefix | Input | Additional controls |
| --- | --- | --- |
| d | `x` | `:log`, `:out($buffer)` |
| p | `q` | `:lower_tail`, `:log_p`, `:out($buffer)` |
| q | `p` | `:lower_tail`, `:log_p`, `:out($buffer)` |
| r | `n` (or `nn` below) | `:rng($rng)`, `:out($buffer)` |

Lower tail defaults True; log/log_p default False. Flags accept Bool or 0/1,
not vectors. Quantile probabilities must be [0,1], or [-Inf,0] with log_p.
Gamma accepts rate as reciprocal scale, but not both. Exponential exposes rate
even though the C routines take scale. Negative/nonintegral count/domain errors
are rejected before drawing. NA/NaN parameters propagate.

Noncentral `d/p/q` variants select by `ncp` for chisq/beta/f/t.
`rnbinom(:mu(...))` selects the mean-parameterized form; do not also pass prob.
`rbeta`, `rf`, `rt` with ncp use batch compositions, not
new upstream standalone functions. `rchisq` uses R's noncentral native kernel.
`ptukey/qtukey` expose nmeans, df and nranges (default 1).

For `rhyper`, `rwilcox`, `rsignrank`, the distribution already has a parameter
named n: pass the draw count positionally or as **nn** and the distribution
parameter separately as n.

[Complete public interface](#complete-public-interface), at the end of this
document, lists every public name and signature.

The generated catalog below lists **all 130 native specifications**, including
variants. `required` has no default; mode s is a special/numeric function.

<!-- BEGIN GENERATED CATALOG -->

| Function / variant | Mode | Parameters (default) | Example |
| --- | --- | --- | --- |
| `dnorm` | d | x=required, mean=0, sd=1 | `dnorm(x => 1, mean => 0, sd => 1)` |
| `pnorm` | p | q=required, mean=0, sd=1 | `pnorm(q => 1, mean => 0, sd => 1)` |
| `qnorm` | q | p=required, mean=0, sd=1 | `qnorm(p => 0.37, mean => 0, sd => 1)` |
| `rnorm` | r | mean=0, sd=1 | `rnorm(n => 3, mean => 0, sd => 1)` |
| `dunif` | d | x=required, min=0, max=1 | `dunif(x => 1, min => 0, max => 1)` |
| `punif` | p | q=required, min=0, max=1 | `punif(q => 1, min => 0, max => 1)` |
| `qunif` | q | p=required, min=0, max=1 | `qunif(p => 0.37, min => 0, max => 1)` |
| `runif` | r | min=0, max=1 | `runif(n => 3, min => 0, max => 1)` |
| `dgamma` | d | x=required, shape=required, scale=1 | `dgamma(x => 1, shape => 2, scale => 1)` |
| `pgamma` | p | q=required, shape=required, scale=1 | `pgamma(q => 1, shape => 2, scale => 1)` |
| `qgamma` | q | p=required, shape=required, scale=1 | `qgamma(p => 0.37, shape => 2, scale => 1)` |
| `rgamma` | r | shape=required, scale=1 | `rgamma(n => 3, shape => 2, scale => 1)` |
| `dbeta` | d | x=required, shape1=required, shape2=required | `dbeta(x => 1, shape1 => 2, shape2 => 3)` |
| `pbeta` | p | q=required, shape1=required, shape2=required | `pbeta(q => 1, shape1 => 2, shape2 => 3)` |
| `qbeta` | q | p=required, shape1=required, shape2=required | `qbeta(p => 0.37, shape1 => 2, shape2 => 3)` |
| `rbeta` | r | shape1=required, shape2=required | `rbeta(n => 3, shape1 => 2, shape2 => 3)` |
| `dlnorm` | d | x=required, meanlog=0, sdlog=1 | `dlnorm(x => 1, meanlog => 0, sdlog => 1)` |
| `plnorm` | p | q=required, meanlog=0, sdlog=1 | `plnorm(q => 1, meanlog => 0, sdlog => 1)` |
| `qlnorm` | q | p=required, meanlog=0, sdlog=1 | `qlnorm(p => 0.37, meanlog => 0, sdlog => 1)` |
| `rlnorm` | r | meanlog=0, sdlog=1 | `rlnorm(n => 3, meanlog => 0, sdlog => 1)` |
| `dchisq` | d | x=required, df=required | `dchisq(x => 1, df => 7)` |
| `pchisq` | p | q=required, df=required | `pchisq(q => 1, df => 7)` |
| `qchisq` | q | p=required, df=required | `qchisq(p => 0.37, df => 7)` |
| `rchisq` | r | df=required | `rchisq(n => 3, df => 7)` |
| `df` | d | x=required, df1=required, df2=required | `df(x => 1, df1 => 5, df2 => 8)` |
| `pf` | p | q=required, df1=required, df2=required | `pf(q => 1, df1 => 5, df2 => 8)` |
| `qf` | q | p=required, df1=required, df2=required | `qf(p => 0.37, df1 => 5, df2 => 8)` |
| `rf` | r | df1=required, df2=required | `rf(n => 3, df1 => 5, df2 => 8)` |
| `dt` | d | x=required, df=required | `dt(x => 1, df => 7)` |
| `pt` | p | q=required, df=required | `pt(q => 1, df => 7)` |
| `qt` | q | p=required, df=required | `qt(p => 0.37, df => 7)` |
| `rt` | r | df=required | `rt(n => 3, df => 7)` |
| `dbinom` | d | x=required, size=required, prob=required | `dbinom(x => 1, size => 6, prob => 0.3)` |
| `pbinom` | p | q=required, size=required, prob=required | `pbinom(q => 1, size => 6, prob => 0.3)` |
| `qbinom` | q | p=required, size=required, prob=required | `qbinom(p => 0.37, size => 6, prob => 0.3)` |
| `rbinom` | r | size=required, prob=required | `rbinom(n => 3, size => 6, prob => 0.3)` |
| `dcauchy` | d | x=required, location=0, scale=1 | `dcauchy(x => 1, location => 0, scale => 1)` |
| `pcauchy` | p | q=required, location=0, scale=1 | `pcauchy(q => 1, location => 0, scale => 1)` |
| `qcauchy` | q | p=required, location=0, scale=1 | `qcauchy(p => 0.37, location => 0, scale => 1)` |
| `rcauchy` | r | location=0, scale=1 | `rcauchy(n => 3, location => 0, scale => 1)` |
| `dexp` | d | x=required, rate=1 | `dexp(x => 1, rate => 1)` |
| `pexp` | p | q=required, rate=1 | `pexp(q => 1, rate => 1)` |
| `qexp` | q | p=required, rate=1 | `qexp(p => 0.37, rate => 1)` |
| `rexp` | r | rate=1 | `rexp(n => 3, rate => 1)` |
| `dgeom` | d | x=required, prob=required | `dgeom(x => 1, prob => 0.3)` |
| `pgeom` | p | q=required, prob=required | `pgeom(q => 1, prob => 0.3)` |
| `qgeom` | q | p=required, prob=required | `qgeom(p => 0.37, prob => 0.3)` |
| `rgeom` | r | prob=required | `rgeom(n => 3, prob => 0.3)` |
| `dhyper` | d | x=required, m=required, n=required, k=required | `dhyper(x => 1, m => 4, n => 5, k => 3)` |
| `phyper` | p | q=required, m=required, n=required, k=required | `phyper(q => 1, m => 4, n => 5, k => 3)` |
| `qhyper` | q | p=required, m=required, n=required, k=required | `qhyper(p => 0.37, m => 4, n => 5, k => 3)` |
| `rhyper` | r | m=required, n=required, k=required | `rhyper(nn => 3, m => 4, n => 5, k => 3)` |
| `dnbinom` | d | x=required, size=required, prob=required | `dnbinom(x => 1, size => 6, prob => 0.3)` |
| `pnbinom` | p | q=required, size=required, prob=required | `pnbinom(q => 1, size => 6, prob => 0.3)` |
| `qnbinom` | q | p=required, size=required, prob=required | `qnbinom(p => 0.37, size => 6, prob => 0.3)` |
| `rnbinom` | r | size=required, prob=required | `rnbinom(n => 3, size => 6, prob => 0.3)` |
| `dpois` | d | x=required, lambda=required | `dpois(x => 1, lambda => 2)` |
| `ppois` | p | q=required, lambda=required | `ppois(q => 1, lambda => 2)` |
| `qpois` | q | p=required, lambda=required | `qpois(p => 0.37, lambda => 2)` |
| `rpois` | r | lambda=required | `rpois(n => 3, lambda => 2)` |
| `dweibull` | d | x=required, shape=required, scale=1 | `dweibull(x => 1, shape => 2, scale => 1)` |
| `pweibull` | p | q=required, shape=required, scale=1 | `pweibull(q => 1, shape => 2, scale => 1)` |
| `qweibull` | q | p=required, shape=required, scale=1 | `qweibull(p => 0.37, shape => 2, scale => 1)` |
| `rweibull` | r | shape=required, scale=1 | `rweibull(n => 3, shape => 2, scale => 1)` |
| `dlogis` | d | x=required, location=0, scale=1 | `dlogis(x => 1, location => 0, scale => 1)` |
| `plogis` | p | q=required, location=0, scale=1 | `plogis(q => 1, location => 0, scale => 1)` |
| `qlogis` | q | p=required, location=0, scale=1 | `qlogis(p => 0.37, location => 0, scale => 1)` |
| `rlogis` | r | location=0, scale=1 | `rlogis(n => 3, location => 0, scale => 1)` |
| `dwilcox` | d | x=required, m=required, n=required | `dwilcox(x => 1, m => 4, n => 5)` |
| `pwilcox` | p | q=required, m=required, n=required | `pwilcox(q => 1, m => 4, n => 5)` |
| `qwilcox` | q | p=required, m=required, n=required | `qwilcox(p => 0.37, m => 4, n => 5)` |
| `rwilcox` | r | m=required, n=required | `rwilcox(nn => 3, m => 4, n => 5)` |
| `dsignrank` | d | x=required, n=required | `dsignrank(x => 1, n => 5)` |
| `psignrank` | p | q=required, n=required | `psignrank(q => 1, n => 5)` |
| `qsignrank` | q | p=required, n=required | `qsignrank(p => 0.37, n => 5)` |
| `rsignrank` | r | n=required | `rsignrank(nn => 3, n => 5)` |
| `dchisq` (nchisq) | d | x=required, df=required, ncp=0 | `dchisq(x => 1, df => 7, ncp => 0.7)` |
| `pchisq` (nchisq) | p | q=required, df=required, ncp=0 | `pchisq(q => 1, df => 7, ncp => 0.7)` |
| `qchisq` (nchisq) | q | p=required, df=required, ncp=0 | `qchisq(p => 0.37, df => 7, ncp => 0.7)` |
| `rchisq` (nchisq) | r | df=required, ncp=0 | `rchisq(n => 3, df => 7, ncp => 0.7)` |
| `dbeta` (nbeta) | d | x=required, shape1=required, shape2=required, ncp=0 | `dbeta(x => 1, shape1 => 2, shape2 => 3, ncp => 0.7)` |
| `pbeta` (nbeta) | p | q=required, shape1=required, shape2=required, ncp=0 | `pbeta(q => 1, shape1 => 2, shape2 => 3, ncp => 0.7)` |
| `qbeta` (nbeta) | q | p=required, shape1=required, shape2=required, ncp=0 | `qbeta(p => 0.37, shape1 => 2, shape2 => 3, ncp => 0.7)` |
| `df` (nf) | d | x=required, df1=required, df2=required, ncp=0 | `df(x => 1, df1 => 5, df2 => 8, ncp => 0.7)` |
| `pf` (nf) | p | q=required, df1=required, df2=required, ncp=0 | `pf(q => 1, df1 => 5, df2 => 8, ncp => 0.7)` |
| `qf` (nf) | q | p=required, df1=required, df2=required, ncp=0 | `qf(p => 0.37, df1 => 5, df2 => 8, ncp => 0.7)` |
| `dt` (nt) | d | x=required, df=required, ncp=0 | `dt(x => 1, df => 7, ncp => 0.7)` |
| `pt` (nt) | p | q=required, df=required, ncp=0 | `pt(q => 1, df => 7, ncp => 0.7)` |
| `qt` (nt) | q | p=required, df=required, ncp=0 | `qt(p => 0.37, df => 7, ncp => 0.7)` |
| `dnbinom` (nbinom_mu) | d | x=required, size=required, mu=required | `dnbinom(x => 1, size => 6, mu => 2)` |
| `pnbinom` (nbinom_mu) | p | q=required, size=required, mu=required | `pnbinom(q => 1, size => 6, mu => 2)` |
| `qnbinom` (nbinom_mu) | q | p=required, size=required, mu=required | `qnbinom(p => 0.37, size => 6, mu => 2)` |
| `rnbinom` (nbinom_mu) | r | size=required, mu=required | `rnbinom(n => 3, size => 6, mu => 2)` |
| `ptukey` (tukey) | p | q=required, nranges=1, nmeans=required, df=required | `ptukey(q => 1, nranges => 1, nmeans => 3, df => 7)` |
| `qtukey` (tukey) | q | p=required, nranges=1, nmeans=required, df=required | `qtukey(p => 0.37, nranges => 1, nmeans => 3, df => 7)` |
| `gamma` | s | x=required | `gamma(x => 1)` |
| `lgamma` | s | x=required | `lgamma(x => 1)` |
| `digamma` | s | x=required | `digamma(x => 1)` |
| `trigamma` | s | x=required | `trigamma(x => 1)` |
| `psigamma` | s | x=required, deriv=0 | `psigamma(x => 1, deriv => 0)` |
| `beta` | s | a=required, b=required | `beta(a => 2, b => 3)` |
| `lbeta` | s | a=required, b=required | `lbeta(a => 2, b => 3)` |
| `choose` | s | n=required, k=required | `choose(n => 5, k => 3)` |
| `lchoose` | s | n=required, k=required | `lchoose(n => 5, k => 3)` |
| `besselI` | s | x=required, nu=required, expon_scaled=0 | `besselI(x => 1, nu => 1, expon_scaled => 0)` |
| `besselJ` | s | x=required, nu=required | `besselJ(x => 1, nu => 1)` |
| `besselK` | s | x=required, nu=required, expon_scaled=0 | `besselK(x => 1, nu => 1, expon_scaled => 0)` |
| `besselY` | s | x=required, nu=required | `besselY(x => 1, nu => 1)` |
| `round` | s | x=required, digits=0 | `round(x => 1, digits => 2)` |
| `signif` | s | x=required, digits=6 | `signif(x => 1, digits => 2)` |
| `trunc` | s | x=required | `trunc(x => 1)` |
| `sign` | s | x=required | `sign(x => 1)` |
| `sinpi` | s | x=required | `sinpi(x => 1)` |
| `cospi` | s | x=required | `cospi(x => 1)` |
| `tanpi` | s | x=required | `tanpi(x => 1)` |
| `log1pmx` | s | x=required | `log1pmx(x => 1)` |
| `log1pexp` | s | x=required | `log1pexp(x => 1)` |
| `log1mexp` | s | x=required | `log1mexp(x => -1)` |
| `lgamma1p` | s | x=required | `lgamma1p(x => 1)` |
| `logspace_add` | s | logx=required, logy=required | `logspace_add(logx => 2, logy => 1)` |
| `logspace_sub` | s | logx=required, logy=required | `logspace_sub(logx => 2, logy => 1)` |
| `pow1p` | s | x=required, y=required | `pow1p(x => 1, y => 2)` |
| `abs` | s | x=required | `abs(x => 1)` |
| `sqrt` | s | x=required | `sqrt(x => 1)` |
| `exp` | s | x=required | `exp(x => 1)` |
| `log` | s | x=required | `log(x => 1)` |
| `log1p` | s | x=required | `log1p(x => 1)` |
| `expm1` | s | x=required | `expm1(x => 1)` |
| `floor` | s | x=required | `floor(x => 1)` |
| `ceiling` | s | x=required | `ceiling(x => 1)` |

<!-- END GENERATED CATALOG -->

## Construction, storage and arithmetic

| Call | Result/contract |
| --- | --- |
| `mv(*@items)`, `MathVector.from(...)` | Concatenate/copy numeric inputs |
| `MathVector.zeros(n)` | Valid numeric zeroes |
| `seq(from,to,:length(n))` | Include endpoints; `length_out` aliases length |
| `seq(from,to)`, `seq(to)` | Unit steps from `from` (default 1); may stop before `to`, as in R |
| `seq(:from(x))` | 1 to x, as in R |
| `seq(:by(step),:length(n))` | n values starting at 1 |
| `seq(from,to,:by(step))` | Finite nonzero directional step; mutually exclusive with length |
| `$v.length`, `$v.at(i)` | Integer length, ordinary scalar/NA |
| `$v.to_scalar` | Exactly one element, otherwise error |
| `$v.to_list`, `$v.to_arrayref` | Explicit List / Array copies |
| `$v.copy` | Independent allocation, inplace flag cleared |
| `$v.slice('1:3')` | Inclusive contiguous view |
| `$v.slice('0:-1:2')` | Inclusive stepped gather |
| `$v.slice('-1:0')`, `$v.slice(0,2)` | Independent reversed/index gather |
| `$v.set(:indices(...),:values(...))` | Checked mutation; exact recycling; returns self |
| `$v.inplace`, `$v.not_inplace` | Set/clear implicit output mode; returns self |
| `$v.as_native` | Borrowed pointers, owner, bit offset, length, dtype and ABI version |
| `include_dir()` | Installed public C header directory |

Negative indexes count from the end; bounds and nonzero integral steps are
checked. Contiguous views retain their Storage after the original variable
goes out of scope. Gather/copy operations are independent. All assignment
indexes are validated before any write; duplicate destinations use the last
value. `out` must be a MathVector of exact result length.
Inputs are copied before the native call, so shared-view outputs are accepted
safely. See DESIGN.
For installed packages whose resource filenames are hashed, `include_dir`
materializes the canonical header name under XDG_CACHE_HOME (or ~/.cache);
the returned directory can be passed to a C compiler's include search path.

Arithmetic `+ - * / ** %` is elementwise with exact recycling and reverse
operands. `%` uses R-style floor-remainder semantics,
including its signed-infinity/large-divisor handling. Fractional powers of negative real values yield NaN, not
Raku Complex. Comparisons `< <= > >= == !=` return numeric mask vectors.
Use `.to_scalar` for an ordinary Boolean comparison on a one-element result.
The Raku bit-operator spellings **+& and +|** implement
three-valued vector logical operations; they do not manipulate double bits.
Unary minus returns a vector. Whole-vector Bool coercion throws; numeric
coercion requires exactly one value. Interpolation shows at most 12 elements.

## Idiomatic Raku data-science extensions

* **Positional & Iterable `MathVector`:** implements `VectorLike`, `Positional`,
  and `Iterable` (`elems`, `end`, `AT-POS`, `EXISTS-POS`, `iterator`, `list`,
  `Seq`, `Slip`), supporting `$v[*-1]`, `Range` sharing views (`$v.slice(1..3)`,
  `$v.slice(2..*)`), `for @$v`, `.map`, `.grep`, hyper operators (`»+»`,
  `».sqrt`, `.hyper`), and `==>` feed pipelines.
* **Custom operators:** `⋅` (dot product, also `dot($a,$b)` and `$v.dot`),
  `≈` (approximate equality within `1e-9`, also `$v.approx($other, :$tol)`),
  and prefix `¬` (three-valued logical NOT, also `$v.not`).
* **Vector summaries & cleaning:** `.norm($p=2)`, `.cumsum(:$na_rm)`,
  `.cumprod(:$na_rm)`, `.diff(:$lag=1)`, `.scale(:$center, :$scale, :$na_rm)`,
  `.zscore(:$na_rm)`, `.cv`/`cv` (`:$na_rm`, `:$percent`),
  `.fivenum`/`fivenum` (`:$na_rm = True`, Tukey hinges matching R's `stats::fivenum`),
  `linspace($start, $stop, $num = 50, :$endpoint = True, :$retstep = False)` (NumPy-compatible),
  R-style `seq` (`seq()`, `seq($to)`, `seq($from, $to)`, `:from`, `:to`, `:by`, `:length_out`, `:along_with`),
  `.cov`/`cov`, `.cor`/`cor` (`:method<pearson|spearman|kendall|bicor>`, `:c(9)`),
  `pearson_correlation_coef`, `spearman_correlation_coef`, `kendall_correlation_coef`,
  `bi_correlation_coef` (both free functions and `MathVector` methods),
  `.summary(:$na_rm)`, `.drop_na`, `.fill_na($value)`, `.chunk($size)`.
* **Sets, Bags & Mixes:** `.Set`/`.to-set`, `.Bag`/`.to-bag`/`.value-counts`,
  `.Mix`/`.to-mix`, `.unique` (all accept `:na_rm`), and `mv(...)` accepts
  `Seq`, `Set`, `Bag`, and `Mix` inputs.
* **Roles & Distribution objects:** exported roles `VectorLike`, `RandomSource`,
  and `ProbabilityDistribution` (named to avoid shadowing core `Distribution`).
  `dist($family, *%params)` returns a `Dist` object with `.d`, `.p`, `.q`, `.r`,
  `.sample`, and `.lazy-sample(:$rng, :$batch)`.
* **Metaprogramming & introspection:** `is vectorized` trait wraps scalar Raku
  routines into recycling, `NA`-propagating `MathVector` functions;
  `rmath-registry()` and `rmath-spec($name)` expose all 130 native specs.
* **Lazy sequences:** `lazy-seq($from, :$by=1, :$to)`, `lazy-draw(&fn, :$batch=1024, :$rng, *%opts)`,
  `$rng.lazy-uniform`, and `$rng.lazy-normal`.
* **Concurrency:** `$rng.split($n)`/`streams($n)`/`substreams($n)` (CMRG),
  `async-simulate`, `parallel-simulate`, `parallel-apply`, and `rmath-supply` /
  `$rng.supply` for `react`/`whenever` streaming.

```raku
use Math::Rmath :DEFAULT, :math;
my $x = mv(1, 2, 3, 4);
say $x ⋅ mv(4, 3, 2, 1), ' ', ($x ≈ mv(1, 2, 3, 4)), ' ', ¬mv(0, 1, NA);
say pearson_correlation_coef($x, mv(2, 4, 6, 8)), ' ', bi_correlation_coef($x, mv(2, 4, 6, 8));
say dist('norm', :mean(10), :sd(2)).q(0.975);
sub square-plus-one($v) is vectorized { $v * $v + 1 }
say square-plus-one(mv(1, 2, NA, 3));
say rmath-registry().elems, ' ', rmath-spec('dnorm')[0]<params>;
say parallel-simulate(2, -> $r, $i { rnorm(10, :mean($i), :rng($r)).mean.to_scalar }, :seed(42));
```

## NA, predicates and callbacks

NA is an exported singleton, **not Nil** (Nil can disappear in Raku lists).
NaN is a valid double with an IEEE NaN payload. NA has a cleared validity bit.

| Method | Behavior |
| --- | --- |
| `is_na` | 1 for NA or NaN, 0 otherwise |
| `is_nan` | 1 only for numeric NaN |
| `where(mask)` | Exact recycling; false drops, true keeps, unknown emits NA |
| `select(&predicate)` | Keep original value if `(value,index)` predicate is true |
| `select_map(&transform)` | Import each `(value,index)` mapped result |

`select($v,&predicate)` is also a free function. These Raku callbacks are not
zero-copy operations. Exceptions propagate. See USAGE for NA-aware predicates.

## Summaries, quantiles and sorting

Free functions and methods: sum, mean, min, max, median, var, sd, logspace_sum,
quantile, quantiles, IQR, argsort, order. Qualified sort is available.

All summaries accept `:na_rm` (default False); without removal NA dominates
NaN. var/sd use n−1 and return NA below two observations. Empty identities:
sum=0, mean=NaN, min=Inf, max=−Inf, median/var/sd=NA, logspace_sum=−Inf.
Range-safe sum/mean/variance/SD behavior is explained in DESIGN.

Wilcoxon dimensions and their sum must fit INT_MAX, and d/p/q additionally
require m*n <= INT_MAX. Signrank d/p/q require n <= 46340; random n must fit
INT_MAX. These prevent upstream integer overflow, not arbitrarily expensive
CPU/memory use for every otherwise valid rank problem.

`quantile(:probs([0,.25,.5,.75,1]), :type(7), :na_rm)` returns one value
per probability; positional probs are supported. quantiles aliases quantile.
Only type 7 is supported; missing/NaN/out-of-range probabilities are errors.
IQR fixes probs at .25 and .75; do not supply probs yourself.

sort returns values; order and argsort return identical **zero-based original
positions**. Stable ties retain original index. `:descending` and `:decreasing`
are aliases, not simultaneous options. Missing values are dropped unless
`:na_last(True)` or `:na_last(False)` is supplied; NA precedes NaN in either
missing-value group. `:na_rm` overrides placement. Descending reverses numeric
order, not the missing ranks.

## Random-number generation

`use Math::Rmath` already loads `Math::Rmath::RNG`; no second use is required.

```raku
my $rng = Math::Rmath::RNG.new(
    kind => 'Mersenne-Twister', seed => 123, normal_kind => 'Inversion');
say rnorm(5, :$rng);
```

Uniform kinds: Wichmann-Hill, Marsaglia-Multicarry, Super-Duper,
Mersenne-Twister (default), Knuth-TAOCP, Knuth-TAOCP-2002, L'Ecuyer-CMRG,
and user-supplied (:uniform callback). Integer state lengths including header:
4, 3, 3, 626, 102, 102, 7; user-supplied uniform state is callback-managed.

Normal kinds: Inversion (default), Box-Muller, Ahrens-Dieter,
Kinderman-Ramage, Buggy Kinderman-Ramage, user-supplied (:normal callback).
Buggy Kinderman-Ramage is retained for historical compatibility, not recommended.
Only sample_kind Rejection is supported.

| RNG method | Return/contract |
| --- | --- |
| `.kind` | Canonical uniform name |
| `.normal_kind`, `.normal_kind(name,:normal(&cb))` | Read/set normal algorithm; setter clears spare |
| `.set_seed(integer)` | Mutates/reinitializes; -2147483647..2147483647, excluding R's NA sentinel |
| `.state`, `.state(@words)` | Read/validate/restore signed int32 Array; restore returns Array |
| `.copy` | Independent context, identical sequence and spare, not an independent statistical stream |
| `.checkpoint`, `.checkpoint(%snapshot)` | Complete version-1 state + box_muller spare; restore returns self |
| `.supports('state'/'checkpoint'/'streams'/'substreams')` | Capability Bool |
| `.next_stream`, `.next_substream` | CMRG-only jump, clears spare, returns self |

`.new(:seed(@state))` infers kind from the header. Scalar omitted seed is
time/process-derived, not a promise to match a separately started R process.
Checkpoint keys: version=1, state=integer Array, box_muller=finite cache.
Built-in checkpoints exclude callbacks and validate state on a trial object.
Integer state restore clears the Box-Muller spare; full checkpoints restore it.

| Free function | Contract |
| --- | --- |
| `set_seed(seed)` | Seed resolved RNG, return it |
| `RNGkind()` | Query uniform kind |
| `RNGkind(name,:normal_kind(...),:sample_kind('Rejection'))` | Replace resolved RNG using old-uniform-to-seed transition |
| `Random_seed()`, `Random_seed(@state)` | Get/replace resolved integer state; always Array (regardless of calling context) |
| `nextRNGStream(@state)` | New CMRG state after 2^127 jump, preserving source |
| `nextRNGSubStream(@state)` | New CMRG state after 2^76 jump, preserving source |
| `rmultinom(n,:size(trials),:prob(@weights),:rng($r),:out($v))` | Flattened draw-major counts; length n × categories |

Resolution: explicit :rng first, dynamically scoped `$*RMATH-RNG` second,
module default last. **No Rmath::RNG alias exists.** r* routines consume shared
uniform state, sometimes using normals as part of composite algorithms; counts
of consumed uniforms are not generally one-per-output. All state-mutating calls
on the same object serialize. Use independent CMRG streams for parallel work.

See USAGE for complete RNG recipes, caches, callbacks and reproducibility.

## Errors and limits

InvalidArgument covers malformed names/counts/indexes/recycling/out/state;
Domain covers distribution constraints; Unsupported covers unsupported kinds,
stream/checkpoint capabilities and quantile type. Raku's own signature/type
checks can also reject malformed calls before the wrapper runs.

Raku reaches the native code only through this NativeCall ABI.
The installed C header documents allocation ownership. Raw native calls cannot
validate arbitrary pointers. The wrapper does not claim PDL integration.

<!-- BEGIN GENERATED INTERFACE -->
## Complete public interface

Everything listed here is public. `Math::Rmath::name` reaches each function by
its full name. Names starting with `!` and the classes `Storage`,
`OwnedRNGHandle` and `MathVectorIterator` are internal. `$name!` marks a
required named argument. This section is generated by
`raku tools/update-api.raku`; the tests fail if it is out of date.

### Constants and variables

- `NA` — missing value (its type is `Math::Rmath::Missing`; `.Str` and `.gist` give `NA`)
- `true`, `false` — aliases of `True` and `False`
- `$*RMATH-RNG` — dynamically scoped default generator
- `Math::Rmath::VERSION` — distribution version (not exported)

### Exceptions

- `X::Rmath::InvalidArgument` (`.message`) — base class of the module's errors
- `X::Rmath::Domain is X::Rmath::InvalidArgument` — outside the mathematical domain.
  Invalid parameters and probabilities raise this where R returns `NaN` or a
  boundary value.
- `X::Rmath::Unsupported is X::Rmath::InvalidArgument` — not offered

### Distribution and special functions

The first argument may be positional or named. All others are named.

- `dnorm($x, :$mean = 0, :$sd = 1, :$log = False, :$out)`
- `pnorm($q, :$mean = 0, :$sd = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `qnorm($p, :$mean = 0, :$sd = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `rnorm($n, :$mean = 0, :$sd = 1, :$rng, :$out)`
- `dunif($x, :$min = 0, :$max = 1, :$log = False, :$out)`
- `punif($q, :$min = 0, :$max = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `qunif($p, :$min = 0, :$max = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `runif($n, :$min = 0, :$max = 1, :$rng, :$out)`
- `dgamma($x, :$shape!, :$scale = 1, :$rate, :$log = False, :$out)`
- `pgamma($q, :$shape!, :$scale = 1, :$rate, :$lower_tail = True, :$log_p = False, :$out)`
- `qgamma($p, :$shape!, :$scale = 1, :$rate, :$lower_tail = True, :$log_p = False, :$out)`
- `rgamma($n, :$shape!, :$scale = 1, :$rate, :$rng, :$out)`
- `dbeta($x, :$shape1!, :$shape2!, :$log = False, :$out)`
- `pbeta($q, :$shape1!, :$shape2!, :$lower_tail = True, :$log_p = False, :$out)`
- `qbeta($p, :$shape1!, :$shape2!, :$lower_tail = True, :$log_p = False, :$out)`
- `rbeta($n, :$shape1!, :$shape2!, :$rng, :$out)`
- `dlnorm($x, :$meanlog = 0, :$sdlog = 1, :$log = False, :$out)`
- `plnorm($q, :$meanlog = 0, :$sdlog = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `qlnorm($p, :$meanlog = 0, :$sdlog = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `rlnorm($n, :$meanlog = 0, :$sdlog = 1, :$rng, :$out)`
- `dchisq($x, :$df!, :$log = False, :$out)`
- `pchisq($q, :$df!, :$lower_tail = True, :$log_p = False, :$out)`
- `qchisq($p, :$df!, :$lower_tail = True, :$log_p = False, :$out)`
- `rchisq($n, :$df!, :$rng, :$out)`
- `df($x, :$df1!, :$df2!, :$log = False, :$out)`
- `pf($q, :$df1!, :$df2!, :$lower_tail = True, :$log_p = False, :$out)`
- `qf($p, :$df1!, :$df2!, :$lower_tail = True, :$log_p = False, :$out)`
- `rf($n, :$df1!, :$df2!, :$rng, :$out)`
- `dt($x, :$df!, :$log = False, :$out)`
- `pt($q, :$df!, :$lower_tail = True, :$log_p = False, :$out)`
- `qt($p, :$df!, :$lower_tail = True, :$log_p = False, :$out)`
- `rt($n, :$df!, :$rng, :$out)`
- `dbinom($x, :$size!, :$prob!, :$log = False, :$out)`
- `pbinom($q, :$size!, :$prob!, :$lower_tail = True, :$log_p = False, :$out)`
- `qbinom($p, :$size!, :$prob!, :$lower_tail = True, :$log_p = False, :$out)`
- `rbinom($n, :$size!, :$prob!, :$rng, :$out)`
- `dcauchy($x, :$location = 0, :$scale = 1, :$log = False, :$out)`
- `pcauchy($q, :$location = 0, :$scale = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `qcauchy($p, :$location = 0, :$scale = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `rcauchy($n, :$location = 0, :$scale = 1, :$rng, :$out)`
- `dexp($x, :$rate = 1, :$log = False, :$out)`
- `pexp($q, :$rate = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `qexp($p, :$rate = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `rexp($n, :$rate = 1, :$rng, :$out)`
- `dgeom($x, :$prob!, :$log = False, :$out)`
- `pgeom($q, :$prob!, :$lower_tail = True, :$log_p = False, :$out)`
- `qgeom($p, :$prob!, :$lower_tail = True, :$log_p = False, :$out)`
- `rgeom($n, :$prob!, :$rng, :$out)`
- `dhyper($x, :$m!, :$n!, :$k!, :$log = False, :$out)`
- `phyper($q, :$m!, :$n!, :$k!, :$lower_tail = True, :$log_p = False, :$out)`
- `qhyper($p, :$m!, :$n!, :$k!, :$lower_tail = True, :$log_p = False, :$out)`
- `rhyper($nn, :$m!, :$n!, :$k!, :$rng, :$out)`
- `dnbinom($x, :$size!, :$prob!, :$log = False, :$out)`
- `pnbinom($q, :$size!, :$prob!, :$lower_tail = True, :$log_p = False, :$out)`
- `qnbinom($p, :$size!, :$prob!, :$lower_tail = True, :$log_p = False, :$out)`
- `rnbinom($n, :$size!, :$prob!, :$rng, :$out)`
- `dpois($x, :$lambda!, :$log = False, :$out)`
- `ppois($q, :$lambda!, :$lower_tail = True, :$log_p = False, :$out)`
- `qpois($p, :$lambda!, :$lower_tail = True, :$log_p = False, :$out)`
- `rpois($n, :$lambda!, :$rng, :$out)`
- `dweibull($x, :$shape!, :$scale = 1, :$log = False, :$out)`
- `pweibull($q, :$shape!, :$scale = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `qweibull($p, :$shape!, :$scale = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `rweibull($n, :$shape!, :$scale = 1, :$rng, :$out)`
- `dlogis($x, :$location = 0, :$scale = 1, :$log = False, :$out)`
- `plogis($q, :$location = 0, :$scale = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `qlogis($p, :$location = 0, :$scale = 1, :$lower_tail = True, :$log_p = False, :$out)`
- `rlogis($n, :$location = 0, :$scale = 1, :$rng, :$out)`
- `dwilcox($x, :$m!, :$n!, :$log = False, :$out)`
- `pwilcox($q, :$m!, :$n!, :$lower_tail = True, :$log_p = False, :$out)`
- `qwilcox($p, :$m!, :$n!, :$lower_tail = True, :$log_p = False, :$out)`
- `rwilcox($nn, :$m!, :$n!, :$rng, :$out)`
- `dsignrank($x, :$n!, :$log = False, :$out)`
- `psignrank($q, :$n!, :$lower_tail = True, :$log_p = False, :$out)`
- `qsignrank($p, :$n!, :$lower_tail = True, :$log_p = False, :$out)`
- `rsignrank($nn, :$n!, :$rng, :$out)`
- `dchisq($x, :$df!, :$ncp = 0, :$log = False, :$out)` (with `:ncp`)
- `pchisq($q, :$df!, :$ncp = 0, :$lower_tail = True, :$log_p = False, :$out)` (with `:ncp`)
- `qchisq($p, :$df!, :$ncp = 0, :$lower_tail = True, :$log_p = False, :$out)` (with `:ncp`)
- `rchisq($n, :$df!, :$ncp = 0, :$rng, :$out)` (with `:ncp`)
- `dbeta($x, :$shape1!, :$shape2!, :$ncp = 0, :$log = False, :$out)` (with `:ncp`)
- `pbeta($q, :$shape1!, :$shape2!, :$ncp = 0, :$lower_tail = True, :$log_p = False, :$out)` (with `:ncp`)
- `qbeta($p, :$shape1!, :$shape2!, :$ncp = 0, :$lower_tail = True, :$log_p = False, :$out)` (with `:ncp`)
- `df($x, :$df1!, :$df2!, :$ncp = 0, :$log = False, :$out)` (with `:ncp`)
- `pf($q, :$df1!, :$df2!, :$ncp = 0, :$lower_tail = True, :$log_p = False, :$out)` (with `:ncp`)
- `qf($p, :$df1!, :$df2!, :$ncp = 0, :$lower_tail = True, :$log_p = False, :$out)` (with `:ncp`)
- `dt($x, :$df!, :$ncp = 0, :$log = False, :$out)` (with `:ncp`)
- `pt($q, :$df!, :$ncp = 0, :$lower_tail = True, :$log_p = False, :$out)` (with `:ncp`)
- `qt($p, :$df!, :$ncp = 0, :$lower_tail = True, :$log_p = False, :$out)` (with `:ncp`)
- `dnbinom($x, :$size!, :$mu!, :$log = False, :$out)` (with `:mu`)
- `pnbinom($q, :$size!, :$mu!, :$lower_tail = True, :$log_p = False, :$out)` (with `:mu`)
- `qnbinom($p, :$size!, :$mu!, :$lower_tail = True, :$log_p = False, :$out)` (with `:mu`)
- `rnbinom($n, :$size!, :$mu!, :$rng, :$out)` (with `:mu`)
- `ptukey($q, :$nranges = 1, :$nmeans!, :$df!, :$lower_tail = True, :$log_p = False, :$out)`
- `qtukey($p, :$nranges = 1, :$nmeans!, :$df!, :$lower_tail = True, :$log_p = False, :$out)`
- `gamma($x, :$out)`
- `lgamma($x, :$out)`
- `digamma($x, :$out)`
- `trigamma($x, :$out)`
- `psigamma($x, :$deriv = 0, :$out)`
- `beta($a, :$b!, :$out)`
- `lbeta($a, :$b!, :$out)`
- `choose($n, :$k!, :$out)`
- `lchoose($n, :$k!, :$out)`
- `besselI($x, :$nu!, :$expon_scaled = 0, :$out)`
- `besselJ($x, :$nu!, :$out)`
- `besselK($x, :$nu!, :$expon_scaled = 0, :$out)`
- `besselY($x, :$nu!, :$out)`
- `round($x, :$digits = 0, :$out)`
- `signif($x, :$digits = 6, :$out)`
- `trunc($x, :$out)`
- `sign($x, :$out)`
- `sinpi($x, :$out)`
- `cospi($x, :$out)`
- `tanpi($x, :$out)`
- `log1pmx($x, :$out)`
- `log1pexp($x, :$out)`
- `log1mexp($x, :$out)`
- `lgamma1p($x, :$out)`
- `logspace_add($logx, :$logy!, :$out)`
- `logspace_sub($logx, :$logy!, :$out)`
- `pow1p($x, :$y!, :$out)`
- `abs($x, :$out)` (export tag `:math`)
- `sqrt($x, :$out)` (export tag `:math`)
- `exp($x, :$out)` (export tag `:math`)
- `log($x, :$out)` (export tag `:math`)
- `log1p($x, :$out)`
- `expm1($x, :$out)`
- `floor($x, :$out)`
- `ceiling($x, :$out)`
- `rbeta($n, :$shape1!, :$shape2!, :$ncp!, :$rng, :$out)` (with `:ncp`)
- `rf($n, :$df1!, :$df2!, :$ncp!, :$rng, :$out)` (with `:ncp`)
- `rt($n, :$df!, :$ncp!, :$rng, :$out)` (with `:ncp`)

### Other functions

- `mv(*@items)` — Make a MathVector from numbers, numeric strings, NA, nested collections, Sets, Bags, Mixes and other vectors. Values are flattened and copied.
- `seq(*@pos, *%o)` — R-style sequence. seq() is 1; seq($to) counts from 1; seq($from, $to) counts in unit steps and stops at or before $to. :from on its own is the far end, as in R: seq(:from(5)) is 1..5. :by sets the step; :length or :length_out sets the size; :along_with copies another vector's size. Note that one positional argument always means to.
- `linspace($start, $stop, $num?, :num(:$n), :$endpoint = True, :$retstep = False)` — $num (default 50) evenly spaced values from $start to $stop, as in NumPy. :!endpoint excludes $stop; :retstep also returns the step.
- `lazy-seq($from, :$by = 1, :$to)` — Lazy arithmetic progression from $from with step :by. Infinite unless :to is given.
- `set_seed($seed)` — Seed the current default stream, like R's set.seed.
- `RNGkind($kind?, $normal?, :$normal_kind, :$sample_kind='Rejection')` — Get or change the uniform and normal algorithms of the current default stream, like R's RNGkind. Returns the uniform kind.
- `Random_seed($state?)` — Get the state of the current default stream, or replace the default stream with one built from a given state.
- `nextRNGStream($state)` — State of the stream after $state (L'Ecuyer-CMRG), like parallel::nextRNGStream.
- `nextRNGSubStream($state)` — State of the substream after $state.
- `rmultinom($n,:$size!,:$prob!,:$rng,:$out)` — $n multinomial draws of :size trials with relative weights :prob. The result is flat: the counts of draw 0, then draw 1, and so on.
- `sum($v,*%o)` — Sum of $v.
- `mean($v,*%o)` — Mean of $v.
- `min($v,*%o)` — Minimum of $v (one vector argument, unlike core min).
- `max($v,*%o)` — Maximum of $v (one vector argument, unlike core max).
- `median($v,*%o)` — Median of $v.
- `var($v,*%o)` — Sample variance of $v.
- `sd($v,*%o)` — Sample standard deviation of $v.
- `logspace_sum($v,*%o)` — log(sum(exp($v))).
- `quantile($v,$probs?,*%o)` — Type 7 quantiles of $v.
- `quantiles($v,$probs?,*%o)` — Alias of quantile.
- `IQR($v,*%o)` — Interquartile range of $v.
- `sort($v,*%o)` (not exported) — Sorted copy of $v. Not exported, to avoid replacing core sort.
- `argsort($v,*%o)` — Zero-based sorting positions.
- `order($v,*%o)` — Alias of argsort.
- `select($v,&predicate)` — Elements of $v satisfying &predicate.
- `dot($a, $b)` — Inner product of two vectors with exact recycling.
- `cv($v, :$na_rm = False, :$percent = False)` — Coefficient of variation sd / mean; :percent multiplies by 100.
- `fivenum($v, :$na_rm = True)` — Tukey five-number summary, as R's fivenum.
- `cov($x, $y, :$na_rm = False)` — Sample covariance. :na_rm drops incomplete pairs.
- `cor($x, $y, :$method = 'pearson', :$na_rm = False, :$c = 9)` — Correlation by :method: pearson (default), spearman, kendall, bicor or biweight.
- `pearson_correlation_coef($x, $y, :$na_rm = False)` — Pearson product-moment correlation.
- `spearman_correlation_coef($x, $y, :$na_rm = False)` — Spearman rank correlation.
- `kendall_correlation_coef($x, $y, :$na_rm = False)` — Kendall tau-b rank correlation.
- `bi_correlation_coef($x, $y, :$na_rm = False, :$c = 9)` — Robust biweight midcorrelation.
- `dist(ProbabilityDistribution:D $d)`
- `dist(Str:D $family, *%params)`
- `rmath-registry()` — Metadata (name, C symbol, family, mode, variant, parameters, defaults) for every native operation.
- `rmath-spec(Str:D $name)` — Registry entries for one function name, including its variants.
- `lazy-draw(&fn, :$batch = 1024, :$rng, *%opts)` — Infinite lazy Seq of values from a generator function such as &rnorm, drawn $batch at a time.
- `async-simulate($n-tasks, &work, :$seed, :$rng, :$normal_kind = 'Inversion')` — Start $n-tasks Promises, each with its own L'Ecuyer-CMRG stream, and return them. A two-argument worker also receives the task index. A supplied :rng is not advanced, so calling again repeats the same streams.
- `parallel-simulate($n-tasks, &work, :$seed, :$rng, :$normal_kind = 'Inversion')` — async-simulate, then await and return the results in task order.
- `parallel-apply($input, &fn, :$chunks = 4)` — Split a vector into :chunks contiguous views, apply &fn to each concurrently and concatenate the results.
- `rmath-supply($batch-size, &draw, :$count, :$rng)` — A Supply emitting batches of draws; infinite unless :count is given.
- `include_dir()` — Directory containing the C header rmath-raku.h, for C code that links against the bridge.

### Trait

- `sub ... is vectorized` — apply a scalar routine over recycled vectors

### Operators

- Element-wise, with at least one `MathVector`: `+` `-` `*` `/` `**` `%` `<` `<=` `>` `>=` `==` `!=` `+&` `+|`
- Prefix: `-` (negation), `¬` (logical not)
- `⋅` (inner product), `≈` (approximately equal)

### `VectorLike`

- `.length(--> Int)` — Number of elements.
- `.at($index)` — Element at a zero-based index.
- `.to_list()` — All elements as a List.
- `.sum(*%o)` — Sum.
- `.mean(*%o)` — Arithmetic mean.
- `.var(*%o)` — Sample variance.
- `.sd(*%o)` — Sample standard deviation.
- `.quantile($probs?, *%o)` — Sample quantiles.
- `.as_native()` — Borrowed native buffer description.

### `RandomSource`

- `.kind()` — Name of the uniform generator.
- `.normal_kind($name?, :&normal)` — Get or set the normal-variate algorithm.
- `.set_seed($seed)` — Reseed the stream.
- `.state($state?)` — Get or set the integer state.
- `.copy()` — Independent copy of the stream.
- `.supports($feature)` — Whether a feature is available.
- `.checkpoint($checkpoint?)` — Save or restore the full stream position.
- `.draw(&work)` — Run native work against this stream under its lock.

### `ProbabilityDistribution`

- `.family()` — Family name such as norm.
- `.params()` — Parameters fixed at construction.
- `.d($x, *%o)` — Density or probability mass at $x. Accepts :log.
- `.p($q, *%o)` — Cumulative probability at $q. Accepts :lower_tail and :log_p.
- `.q($p, *%o)` — Quantile for probability $p. Accepts :lower_tail and :log_p.
- `.r($n, *%o)` — $n random draws. Accepts :rng.
- `.sample($n = 1, *%o)` — $n random draws (one by default). Same as r.
- `.lazy-sample(:$rng, :$batch = 1024)` — Infinite lazy Seq of draws, fetched $batch at a time from $rng (or the resolved default stream).

### `MathVector`

Does `VectorLike`, `Positional` and `Iterable`. Create it with `mv`,
`MathVector.from` or `MathVector.zeros`. Any registered function can also be
called as a method, with the vector as first argument (`$v.pnorm`).

- `.elems(--> Int)` — Number of elements (Raku protocol; same as length).
- `.end(--> Int)` — Last index, length - 1.
- `.AT-POS(Int $index)` — Implements $v[$i].
- `.EXISTS-POS(Int $index)` — Implements $v[$i]:exists for nonnegative indexes.
- `.iterator()` — Implements the Iterable role.
- `.list()` — Elements as a List.
- `.Seq()` — Elements as a lazy Seq.
- `.Slip()` — Elements flattened into the surrounding list.
- `.from(*@items)` — Build a vector from any mix of values and collections; same as mv.
- `.zeros($n)` — Vector of $n zeros.
- `.copy()` — Independent copy with its own storage and the in-place flag cleared.
- `.at($index)` — Element at a zero-based index. Negative numbers and *-1 count from the end. Returns NA for missing values and throws when out of range.
- `.to_list()` — All elements as a List of Num and NA.
- `.to_arrayref()` — All elements as a new Array.
- `.to_scalar()` — The single element of a length-one vector; throws otherwise.
- `.Numeric()` — Numeric coercion of a length-one vector; NA becomes NaN.
- `.Bool()` — Always throws: the truth of a whole vector is ambiguous.
- `.gist()` — Short form showing at most twelve elements.
- `.Str()` — Same as gist.
- `.inplace()` — Mark the vector so that element-wise operations and d/p/q functions applied to it overwrite it. Returns self.
- `.not_inplace()` — Clear the in-place mark. Returns self.
- `.is-inplace()` — Whether the vector is marked in-place.
- `.as_native()` — Hash describing the underlying buffers (pointers, length, bit offset). The pointers are borrowed: they stay valid only while the returned owner is alive.
- `.slice(**@indices)` — Select elements. A single contiguous Range or string returns a view that shares storage with the original; anything else returns a copy.
- `.set(:$indices!, :$values!)` — Assign $values, recycled exactly, at $indices. Writes are visible through shared views. Returns self.
- `.is_na()` — Mask with 1 where an element is NA or NaN.
- `.is_nan()` — Mask with 1 where an element is NaN (NA excluded).
- `.not()` — Logical negation: 1 for zero, 0 for nonzero, NA for NA or NaN.
- `.where($condition)` — Keep the elements whose mask entry is true. The mask is recycled; an NA or NaN entry yields NA.
- `.select(&predicate)` — Keep the elements for which &predicate returns true. A two-argument predicate also receives the index.
- `.select_map(&transform)` — Apply &transform to each element (optionally with its index) and collect the results.
- `.drop_na()` — Remove NA and NaN.
- `.fill_na($value)` — Replace NA and NaN with $value.
- `.dot($other)` — Correctly rounded inner product with $other. Never modifies the receiver, even when it is marked in-place.
- `.norm($p = 2)` — p-norm (default 2; Inf gives the maximum absolute value), scaled to avoid overflow.
- `.cumsum(:$na_rm = False)` — Cumulative sum, each entry correctly rounded. NA/NaN poison later entries unless :na_rm, which repeats the running total.
- `.cumprod(:$na_rm = False)` — Cumulative product, with the same missing-value rules as cumsum. Intermediate products cannot overflow or underflow.
- `.diff(:$lag = 1)` — Lagged differences x[i] - x[i - lag].
- `.scale(:$center = True, :$scale = True, :$na_rm = False)` — Subtract the mean (:center) and divide by the sample standard deviation (:scale). Note: unlike R, :!center still divides by the standard deviation, not the root mean square. A constant vector gives NaN.
- `.zscore(:$na_rm = False)` — Standard scores: scale with both centering and scaling.
- `.cov($other, :$na_rm = False)` — Sample covariance with $other.
- `.cor($other, :$method = 'pearson', :$na_rm = False, :$c = 9)` — Correlation with $other; see the cor function.
- `.pearson_correlation_coef($other, :$na_rm = False)` — Pearson correlation with $other.
- `.spearman_correlation_coef($other, :$na_rm = False)` — Spearman rank correlation with $other.
- `.kendall_correlation_coef($other, :$na_rm = False)` — Kendall tau-b with $other.
- `.bi_correlation_coef($other, :$na_rm = False, :$c = 9)` — Biweight midcorrelation with $other.
- `.summary(:$na_rm = False)` — Hash of n, na_count, min, q1, median, mean, q3, max and sd.
- `.cv(:$na_rm = False, :$percent = False)` — Coefficient of variation, sd / mean; :percent multiplies by 100.
- `.fivenum(:$na_rm = True)` — Tukey five-number summary (minimum, lower hinge, median, upper hinge, maximum).
- `.approx($other, :$tol = 1e-9 --> Bool)` — True when lengths match and every pair differs by at most $tol. Any NA or NaN gives False.
- `.chunk($size)` — Split into consecutive views of at most $size elements.
- `.to-set(:$na_rm = False)` — Elements as a Set.
- `.Set(MathVector:D: :$na_rm = False)` — Coercion to Set.
- `.to-bag(:$na_rm = False)` — Elements as a Bag (value counts).
- `.Bag(MathVector:D: :$na_rm = False)` — Coercion to Bag.
- `.to-mix(:$na_rm = False)` — Elements as a Mix.
- `.Mix(MathVector:D: :$na_rm = False)` — Coercion to Mix.
- `.value-counts(:$na_rm = False)` — Alias of to-bag.
- `.unique(:$na_rm = False)` — Distinct values in order of first appearance; NA and NaN are each kept once unless :na_rm.
- `.sort(*%o)` — Sorted copy. Options: :descending (or :decreasing), :na_rm, :na_last. NA/NaN are removed unless :na_last is given.
- `.argsort(*%o)` — Zero-based positions that would sort the vector; options as for sort.
- `.order(*%o)` — Alias of argsort.
- `.sum(*%o)` — Sum, accumulated exactly before rounding. Option :na_rm.
- `.mean(*%o)` — Mean, computed from the exact sum. Option :na_rm.
- `.min(*%o)` — Minimum (Inf if empty). Option :na_rm.
- `.max(*%o)` — Maximum (-Inf if empty). Option :na_rm.
- `.median(*%o)` — Median. Option :na_rm.
- `.var(*%o)` — Sample variance (denominator n-1). Option :na_rm.
- `.sd(*%o)` — Sample standard deviation. Option :na_rm.
- `.logspace_sum(*%o)` — log(sum(exp(x))) without overflow. Option :na_rm.
- `.quantile($probs?, *%o)` — Type 7 sample quantiles. Options :probs, :na_rm, :type(7).
- `.quantiles($probs?, *%o)` — Alias of quantile.
- `.IQR(*%o)` — Interquartile range.
- `.FALLBACK($name, |c)` — Turns $v.pnorm(...), $v.sqrt and other registered operations into the matching function with this vector as first argument.

### `RNG`

Does `RandomSource`. Constructor:

- `RNG.new(:$kind, :$seed, :$normal_kind = 'Inversion', :&uniform, :&normal, :&init)`
- `.protected(&work)` — Run &work with the native handle while holding this stream's lock (and, for callback generators, the shared callback lock).
- `.draw(&work)` — Like protected, but also forbids re-entry and rethrows any exception raised inside a callback.
- `.kind()` — Name of the uniform generator.
- `.normal_kind($name?, :&normal)` — Without arguments, the normal-variate algorithm name. With a name, switch algorithm; user-supplied needs :normal(&callback).
- `.set_seed($seed)` — Reseed, using R's scrambling of the integer seed. Returns self.
- `.state($state?)` — Without argument, the state as an Array in R's .Random.seed layout. With one, validate and install it.
- `.copy()` — New generator at the same position that then advances independently. It produces the same numbers as the original: it is not a new independent stream.
- `.supports($feature)` — True if streams, substreams, state or checkpoint is available.
- `.checkpoint($checkpoint?)` — Without argument, snapshot the state including the spare Box-Muller normal. With a snapshot, validate it and restore. Returns self on restore.
- `.next_stream()` — Jump ahead to the next L'Ecuyer-CMRG stream (2**127 steps).
- `.next_substream()` — Jump ahead to the next substream (2**76 steps).
- `.split($n)` — Alias of streams.
- `.streams($n)` — List of $n generators on consecutive independent streams, starting at the current position. The receiver is not advanced.
- `.substreams($n)` — List of $n generators on consecutive substreams. The receiver is not advanced.
- `.lazy-uniform(:$min = 0, :$max = 1, :$batch = 1024)` — Infinite lazy Seq of uniform draws from this stream.
- `.lazy-normal(:$mean = 0, :$sd = 1, :$batch = 1024)` — Infinite lazy Seq of normal draws from this stream.
- `.supply($batch-size, &draw, :$count)` — rmath-supply bound to this stream.

### `Dist`

Does `ProbabilityDistribution`. Create it with `dist`.

- `.d($x, *%o)` — Density or mass at $x.
- `.p($q, *%o)` — Cumulative probability at $q.
- `.q($p, *%o)` — Quantile at $p.
- `.r($n, *%o)` — $n random draws.

### C interface

ABI version 1, declared in `rmath-raku.h` (see `include_dir`):

```c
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
```
<!-- END GENERATED INTERFACE -->
