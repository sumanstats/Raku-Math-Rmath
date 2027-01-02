# AGENTS.md

Math::Rmath: R's Mathlib for Raku. Raku calls a C library (`native/`) built
from vendored R 4.6.2 sources (`vendor/R`) through NativeCall.

## Commands

```sh
raku tools/build.raku                 # build the C library (CMake + Ninja + gcc)
raku tools/test.raku                  # all tests in t/
raku -Ilib t/19-extreme.rakutest      # one test file
raku -Ilib examples/EXAMPLES.raku
raku tools/update-api.raku --check    # also update-usage.raku and update-readme.raku
```

Remove `build/` and rebuild after changing C headers or CMake options.

## Rules

1. **Do not change the public API.** No name, signature or default may be added,
   removed or altered unless the owner asks for it.
2. **Document every public function** (`#|` comment, `USAGE.md`, `API.md`).
   Tests 06 and 08 fail otherwise.
3. **Test first.** Write the failing test, see it fail, then fix the module.
4. **Never edit `vendor/R`.** It must stay replaceable by a new R release. Put
   corrections in `native/` and route to them from `native/dispatch.inc`.
5. **Do not compromise on accuracy.** R is not the final reference. Check with
   GNU MPFR, mpmath or SciPy, and with a second method where possible: a single
   numerical integration can be wrong in a far tail, and SciPy can be too.
6. **Make it fast**, without losing accuracy. Time new code with extreme and
   absurd arguments, not only ordinary ones, and check it cannot loop for ever.
7. **Avoid copying data between Raku and C.** Pass existing `CArray` storage
   where the layout allows.
8. **Expected values go in `t/*.tsv`.** No R or Python script is needed to run
   the tests. Never replace a value with module output to make a test pass.

## What to test

Every numerical change needs cases for:

* large arguments and parameters, and numerical stability
* scaled variants (`:expon_scaled`, `:log`, `:log_p`, `:!lower_tail`)
* near zero and extreme tails
* boundary and extreme arguments, floating-point boundaries (smallest
  subnormal, largest double, each side of a change of method)
* signed zero, infinities, NaN
* overflow and underflow
* invalid inputs (`X::Rmath::Domain`, `X::Rmath::InvalidArgument`)

## What to expect from the module

* Results are `MathVector`s. Arguments recycle only when lengths divide exactly.
  `NA` and `NaN` differ.
* Results match R where R is accurate. Where R is not, the module follows the
  true value instead, so a difference from R is not automatically a bug.
  `VERIFICATION.md` lists what is checked and the known limits.
* `**` is correctly rounded and does not use the system `pow`.
* Accuracy checks are samples, not proofs.
* Data is **not** yet zero-copy everywhere: distribution calls copy arguments
  into a temporary `CArray` and copy the results into a new vector. Do not add
  more copies. Sorting and reductions are in the same module if you need to see
  how storage is passed.
* The module computes many arguments for which R returns NaN or hangs
  (`t/21-beyond-r.rakutest`). Keep them working and quick.
* Slower calls: `qtukey` usually up to about 0.25 s; a few contrived
  combinations of enormous arguments take several seconds, and noncentral
  `qbeta` with a subnormal shape about 30 s.
* Noncentral `qt`, `qchisq`, `qbeta` and `qf` search for the root, so they cost
  many probability evaluations.

## Map of `native/`

| File | Holds |
| --- | --- |
| `bridge.c`, `dispatch.inc` | C ABI and the table from operation to function |
| `special.h`, `dd.h` | special functions, double-double arithmetic |
| `distributions.h`, `closed.h` | densities, tails, central quantiles |
| `tails.h` | noncentral series, `qf`, `qhyper`, `qnbinom` |
| `noncentral.h` | noncentral integrals for extreme parameters |
| `tukey.h` | studentized range |
| `large-order.h` | Bessel J and Y of enormous order |
| `exact.h`, `mp.h` | 1280-bit paths: enormous orders, zeros, huge `choose` |
| `accurate-pow.c` | correctly rounded power |

See also `CONTRIBUTION.md` (layout, release checklist) and `DESIGN.md`.
