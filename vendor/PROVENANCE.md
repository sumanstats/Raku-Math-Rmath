# Third-party sources

## Arm Optimized Routines

`native/pow-tables.h` holds the constants and tables of `pow` from
[Arm Optimized Routines](https://github.com/ARM-software/optimized-routines)
v24.01, and the fast step in `native/accurate-pow.c` follows its `math/pow.c`.
They are used under the MIT licence; see `arm/LICENSE`.

## Vendored R sources

* R release: **4.6.2**, SVN revision **90784**, 2026-10-29.
* Official release archive:
  https://cloud.r-project.org/src/base/R-4/R-4.6.2.tar.gz
* Archive SHA256:
  `c297040f6392b1dac6e5c0eb398422cfdaedf540ae2205edb9ad0d10cb10ee00`

Selected unmodified files from `src/nmath`, public `R_ext` headers,
`Rmath.h0.in`, `src/main/RNG.c`, `src/library/base/R/TAOCP.R` and
`src/library/parallel/src/rngstream.c` are retained under `R/`.

`CMakeLists.txt` compiles the Mathlib C files listed by the upstream standalone
Makefile; `snorm.c` is included by `native/bridge.c` to give each generator
its own Box-Muller cache. The uniform RNG kernels, Knuth-TAOCP setup and jump
matrices are extracted by hand into `native/*.inc`.

No download, R installation, external R headers or preinstalled libRmath is
needed to build this distribution. R source notices are preserved; individual
headers and the embedded Knuth and Mersenne-Twister code retain their own
notices. See LICENSE (GPL-2-or-later).
