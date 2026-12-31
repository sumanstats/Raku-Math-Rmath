# Math::Rmath for Raku

[![Linux](https://github.com/sumanstats/Raku-Math-Rmath/actions/workflows/linux.yml/badge.svg)](https://github.com/sumanstats/Raku-Math-Rmath/actions/workflows/linux.yml)
[![macOS](https://github.com/sumanstats/Raku-Math-Rmath/actions/workflows/macos.yml/badge.svg)](https://github.com/sumanstats/Raku-Math-Rmath/actions/workflows/macos.yml)
[![Windows](https://github.com/sumanstats/Raku-Math-Rmath/actions/workflows/windows.yml/badge.svg)](https://github.com/sumanstats/Raku-Math-Rmath/actions/workflows/windows.yml)

**Author:** Dr Suman Khanal · **Version:** 0.84 · **Auth:** `zef:sumankhanal` · **Mathlib:** R 4.6.2 · **Binding:** NativeCall · **Repository:** <https://github.com/sumanstats/Raku-Math-Rmath>

`Math::Rmath` brings R 4.6.2's standalone C Mathlib, native binary64 vectors,
R-compatible random number streams, statistical summaries, correlations, and
idiomatic Raku data-science tools (`Positional`/`Iterable` vectors, `dist(...)`
objects, `is vectorized`, Sets/Bags/Mixes, lazy sequences, and CMRG-backed
parallelism) to Raku via `NativeCall` — with **no R runtime required**.

## Synopsis

### 1. Quick start: random draws, densities, and ordering

```raku
use Math::Rmath;

set_seed(123);
my $x = rnorm(1_000, :mean(2), :sd(0.5));
say $x.mean.to_scalar;                  # sample mean
say $x.sd.to_scalar;                    # sample SD (n - 1)
say $x.dnorm(:mean(2), :sd(0.5));       # vectorized density
say mv(3, 1, 2).order;                  # zero-based positions: 1, 2, 0
```

### 2. Vectors, slicing, views, arithmetic, and missing values (`NA` / `NaN`)

```raku
use Math::Rmath :DEFAULT, :math;

my $v = mv(10, 20, NA, 40, NaN, 60);
say $v[0], ' ', $v[*-1];                # 10 and 60 (zero-based, Positional)
say $v.slice(1..3);                     # zero-copy sharing view: 20, NA, 40
say $v.is_na;                           # 0, 0, 1, 0, 1, 0
say $v.drop_na;                         # 10, 20, 40, 60
say $v.fill_na(0);                      # 10, 20, 0, 40, 0, 60

my $a = mv(1, 2, 3, 4);
say ($a * 2 + 1).sqrt;                  # vectorized arithmetic + method chain
say abs(mv(-2, 3)), ' ', log(mv(1, e)); # :math vector functions
say $a.where($a > 2);                   # filtering with a mask vector: 3, 4
```

### 3. Sequences and grids: R-style `seq`, NumPy-style `linspace`, and `lazy-seq`

```raku
use Math::Rmath;

# R-style seq
say seq(5);                                       # 1, 2, 3, 4, 5
say seq(:from(1), :to(10), :by(2));               # 1, 3, 5, 7, 9
say seq(:from(1), :by(2), :length_out(5));        # 1, 3, 5, 7, 9
say seq(:along_with(mv(10, 20, 30)));             # 1, 2, 3

# NumPy-style linspace
say linspace(0, 1, 5);                            # 0, 0.25, 0.5, 0.75, 1
my ($grid, $step) = linspace(0, 1, 4, :!endpoint, :retstep);
say $grid, ' step=', $step;                       # 0, 0.25, 0.5, 0.75 step=0.25

# Lazy sequence (supports infinite streams)
say lazy-seq(0, :by(0.5)).head(5).List;           # (0 0.5 1 1.5 2)
```

### 4. Summaries, `cv`, `fivenum`, quantiles, and correlations

```raku
use Math::Rmath;

my $y = mv(2, 4, 5, 4, 5, 7);
say $y.mean, ' ', $y.sd, ' ', $y.IQR;             # mean, SD, interquartile range
say cv($y), ' ', $y.cv(:percent);                 # coefficient of variation
say fivenum(mv(1, 2, 3, 4, 5, 6, 7, 8));          # Tukey hinges: 1, 2.5, 4.5, 6.5, 8
say $y.quantile([0.25, 0.5, 0.75]);               # type-7 quantiles
say $y.summary;                                   # Hash: n, na_count, min..max, sd

my $x = mv(1, 2, 3, 4, 5, 6);
say pearson_correlation_coef($x, $y);             # Pearson r
say spearman_correlation_coef($x, $y);            # Spearman rho
say kendall_correlation_coef($x, $y);             # Kendall tau-b (tie-adjusted)
say bi_correlation_coef($x, $y);                  # Robust biweight midcorrelation
say cor($x, $y, :method<spearman>);               # Unified cor() dispatch
```

### 5. Distributions, `dist(...)` objects, and special functions

```raku
use Math::Rmath;

# Direct d/p/q/r calls (20 distribution families + noncentral + Tukey)
say pnorm(1.96), ' ', qnorm(0.975);
say dgamma(2, :shape(3), :rate(2));
say dbinom(3, :size(10), :prob(0.3));
say ptukey(3.5, :nmeans(4), :df(10));

# Distribution object interface
my $normal = dist('norm', :mean(10), :sd(2));
say $normal.d(10), ' ', $normal.p(12), ' ', $normal.q(0.975);
say $normal.sample(5, :rng(RNG.new(:seed(42))));

# Special functions
say gamma(5), ' ', lgamma(5), ' ', beta(2, :b(3)), ' ', choose(6, :k(2));
say besselI(1, :nu(2), :expon_scaled), ' ', sinpi(0.5), ' ', logspace_add(1000, :logy(1001));
```

### 6. Idiomatic Raku: `is vectorized`, operators, Sets/Bags/Mixes, and pipelines

```raku
use Math::Rmath;

# Vectorize any scalar Raku routine with NA propagation and exact recycling
sub logit($p) is vectorized { ($p / (1 - $p)).log }
say logit(mv(0.2, 0.5, NA, 0.8));

# Operators: dot product (⋅), approximate equality (≈), three-valued NOT (¬)
say mv(1, 2, 3) ⋅ mv(4, 5, 6);                    # 32
say mv(1, 2, 3) ≈ mv(1, 2, 3 + 1e-12);            # True
say ¬mv(0, 1, NA);                                # 1, 0, NA

# Collection interop and feed pipelines
my $counts = mv(1, 2, 2, 3, NA).Bag(:na_rm);
say $counts;
mv(1, 2, 3, 4) ==> map(* * 2) ==> mv() ==> say();
```

### 7. Owned RNGs, checkpoints, parallel CMRG streams, and reactive `Supply`

```raku
use Math::Rmath;

# Isolated reproducible RNG with checkpoint/restore
my $rng = RNG.new(:seed(42), :normal_kind<Box-Muller>);
my %snap = $rng.checkpoint;
my $first = rnorm(4, :$rng);
$rng.checkpoint(%snap);
say ($first ≈ rnorm(4, :$rng));                   # True (exact replay)

# Deterministic parallel Monte Carlo using independent L'Ecuyer-CMRG streams
my @means = parallel-simulate(4, -> $w, $i {
    rnorm(500, :mean($i), :rng($w)).mean.to_scalar
}, :seed(2026));
say @means;

# Parallel chunked transform and reactive Supply streaming
say parallel-apply(seq(1, 100), *.sqrt, :chunks(4)).length;
react {
    whenever RNG.new(:seed(99)).supply(20, &rnorm, :count(3)) -> $batch {
        say $batch.mean.to_scalar;
    }
}
```

### 8. Hypothesis tests and confidence intervals

```raku
use Math::Rmath;

# One-sample t test of H0: mean == 5
my $x = mv(5.1, 4.9, 6.2, 5.8, 5.5, 5.0, 5.7);
my $n = $x.length;
my $se = $x.sd.to_scalar / $n.sqrt;
my $t = ($x.mean.to_scalar - 5) / $se;
say 't = ', $t, ', p = ', 2 * pt(-$t.abs, :df($n - 1)).to_scalar;

# 95% confidence interval for the mean
say $x.mean + qt([0.025, 0.975], :df($n - 1)) * $se;

# Chi-squared goodness of fit
my $observed = mv(18, 22, 30, 30);
my $expected = mv(25, 25, 25, 25);
my $statistic = (($observed - $expected) ** 2 / $expected).sum;
say pchisq($statistic, :df(3), :!lower_tail);
```

### 9. Sample size and discrete probabilities

```raku
use Math::Rmath;

# Per-group n for a two-sample comparison: effect 0.5 SD, 80% power
my $z = qnorm(0.975).to_scalar + qnorm(0.80).to_scalar;
say ceiling(2 * ($z / 0.5) ** 2);                  # 63

# P(at most 2 defects in 50) and the 99th percentile of arrivals
say pbinom(2, :size(50), :prob(0.02));
say qpois(0.99, :lambda(4));

# Probability of exactly k aces in a five-card hand
say dhyper(mv(0, 1, 2, 3, 4), :m(4), :n(48), :k(5));
```

### 10. Bootstrap a confidence interval

```raku
use Math::Rmath;

set_seed(2026);
my $data = mv(12, 15, 9, 21, 14, 18, 11, 16, 13, 17);
my @means = (^200).map({
    my $index = floor(runif($data.length, :max($data.length)));
    $data.slice($index).mean.to_scalar
});
say quantile(@means, [0.025, 0.975]);
```

### 11. Missing values, division and sequences

```raku
use Math::Rmath;

say mv(1, -1, 0) / 0;                 # Inf, -Inf, NaN (IEEE rules, as in R)
say mv(1, NA, 3) / 0;                 # Inf, NA, Inf
say mv(1, NA, 3).mean;                # NA
say mv(1, NA, 3).mean(:na_rm);        # 2
say seq(1.5, 4);                      # 1.5, 2.5, 3.5
say seq(:from(2), :by(3), :length_out(4));   # 2, 5, 8, 11
```

### 12. Exploring a sample

```raku
use Math::Rmath;

set_seed(7);
my $sample = rlnorm(500, :meanlog(0), :sdlog(0.5));
say $sample.summary;
say $sample.fivenum;
say cv($sample, :percent);
say $sample.zscore.where($sample.zscore > 3).length, ' outliers';
```

## Build and install

Install Rakudo on MoarVM, GCC, CMake 3.20+, and Ninja, with all four on `PATH`.
`zef` is used for installation; `NativeCall` and `Test` ship with Rakudo.

```sh
zef install Math::Rmath
```

Or build and test directly from a source checkout:

```sh
raku tools/build.raku
raku tools/test.raku
raku -Ilib examples/EXAMPLES.raku
zef install .
```

Explicit CMake/Ninja equivalent:

```sh
cmake -S . -B build -G Ninja -DCMAKE_C_COMPILER=gcc -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

The host shared library is written to `resources/libraries/`:

* Linux: `librmath-raku.so`
* macOS: `librmath-raku.dylib`
* Windows (MinGW-w64): `rmath-raku.dll`

These are platform-specific binaries — never copy a Linux `.so` onto macOS or
Windows. On macOS, point `CC` to Homebrew GCC (for example
`CC=gcc-15 raku tools/build.raku`) rather than `/usr/bin/gcc` (Apple Clang). On
Windows, put a MinGW-w64 GCC, CMake, Ninja and Rakudo on `PATH`.

### Installing from Git Bash on Windows

`zef install` can stop with `something went wrong extracting` in Git Bash. Its
GNU `tar` reads the backslashes in zef's folder names as escape sequences.
Install from PowerShell or `cmd`, or turn that off for one command:

```sh
TAR_OPTIONS=--no-unquote zef install Math::Rmath
```

Neither R nor a system `libRmath` is required to build, install, or
use this module.

## Documentation

This page is generated from [README.rakudoc](README.rakudoc).

Every module, class, method and function carries RakuDoc. Read it with
`raku -Ilib --doc lib/Math/Rmath.rakumod` (after building), or from code with
`&dnorm.WHY`.

* [USAGE.md](USAGE.md): complete end-user tutorial and argument/default tables for all 156 public functions.
* [API.md](API.md): formal API contracts, classes, roles, operators, and generated Mathlib catalog.
* [DESIGN.md](DESIGN.md): architecture, memory ownership, NativeCall ABI, RNG safety, and numerical policy.
* [CONTRIBUTION.md](CONTRIBUTION.md): module layout, how to contribute, and the step-by-step pre-release checklist.
* [VERIFICATION.md](VERIFICATION.md): verification methodology and R 4.6.2 reference checks.
* [LICENSE](LICENSE): GPL-2.0-or-later; vendored R Mathlib files and Arm's pow code (MIT) retain their upstream notices.
