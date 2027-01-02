# Contributing to Math::Rmath for Raku

**Author:** Dr Suman Khanal · **Repository:** <https://github.com/sumanstats/Raku-Math-Rmath> · **Ecosystem Auth:** `zef:sumankhanal`

## 1. How the module is organized

`Math::Rmath` is a self-contained Raku `NativeCall` distribution with vendored
R 4.6.2 Mathlib C sources and a thin language-neutral C ABI bridge.

```text
.
├── META6.json                    # Raku package metadata (version, auth, provides, resources)
├── Build.rakumod                 # zef local build hook (invokes CMake + Ninja)
├── CMakeLists.txt                # C11 build for librmath-raku (.so / .dylib / .dll)
├── LICENSE                       # GPL-2.0-or-later
├── Changes                       # Release history
├── README.rakudoc                # README source (RakuDoc)
├── README.md                     # Generated from README.rakudoc for GitHub
├── USAGE.md                      # End-user guide & complete argument/default tables
├── API.md                        # Formal contracts & generated Mathlib operation catalog
├── DESIGN.md                     # Architecture, memory ownership, ABI & numerical policy
├── CONTRIBUTION.md               # This file: layout, contribution workflow & release checklist
├── VERIFICATION.md               # Verification notes and R 4.6.2 conformance details
├── .github/workflows/raku.yml    # Shared build-and-test steps
├── .github/workflows/{linux,macos,windows}.yml  # Per-platform CI entry points (badges)
├── lib/Math/
│   ├── Rmath.rakumod             # Public Raku API: MathVector, RNG, Dist, roles, operators,
│   │                             #   distributions, special functions, summaries, correlations,
│   │                             #   cv, fivenum, linspace, seq, lazy & concurrency helpers
│   └── Rmath/
│       ├── Native.rakumod        # NativeCall C ABI declarations & resource library loader
│       └── Registry.rakumod      # Generated metadata for all 130 native Mathlib operations
├── native/
│   ├── bridge.c                  # Standalone C ABI (OS mutex, NULL/error guards, RNG contexts,
│   │                             #   dispatch entry, multinom, exact reductions, native order)
│   ├── accurate-pow.c, .h        # Correctly rounded power, used by ** and Mathlib
│   ├── pow-tables.h              # Arm's pow tables, licence in vendor/arm/
│   ├── kernel-bridge.h           # Redirects Mathlib exit() and pow()
│   ├── special.h, dd.h           # Accurate special functions, double-double arithmetic
│   ├── distributions.h, closed.h # Accurate densities, tails and quantiles
│   ├── noncentral.h              # Noncentral integrals for extreme parameters
│   ├── large-order.h             # Bessel J and Y of order 1e7 and more
│   ├── exact.h, mp.h             # Paths that need 1280-bit arithmetic
│   ├── tukey.h                   # Studentized range
│   ├── tails.h                   # Accurate tails replacing some Mathlib functions
│   ├── dispatch.inc              # Generated native operation switch table & arity/random tables
│   ├── rng-kernels.inc           # Extracted R uniform RNG kernels
│   ├── knuth.inc                 # Extracted Knuth-TAOCP helpers
│   ├── jump-matrices.inc         # L'Ecuyer-CMRG stream/substream jump matrices
│   ├── reductions.h              # Exact binary64 accumulator & power-of-two scaled variance
│   └── uniform.h                 # Overflow-safe uniform CDF/quantile helpers
├── resources/
│   ├── include/rmath-raku.h      # Public C ABI header (installed via %?RESOURCES)
│   └── libraries/                # Build destination for librmath-raku.{so,dylib,dll}
│                                 #   (keep prebuilt binaries out of Git and source uploads)
├── vendor/R/                     # Unmodified vendored R 4.6.2 standalone Mathlib C sources
├── examples/
│   └── EXAMPLES.raku             # Runnable end-to-end walkthrough
├── tools/
│   ├── build.raku                # Local CMake/Ninja build helper
│   ├── test.raku                 # Runs all t/*.rakutest files in order
│   ├── update-usage.raku         # Regenerates or checks (--check) USAGE.md argument tables
│   ├── update-readme.raku        # Regenerates or checks README.md from README.rakudoc
│   └── update-api.raku           # Regenerates or checks the interface list in API.md
└── t/
    ├── 01-api.rakutest           # Exports, calling conventions, reference fixtures
    ├── 02-vectors.rakutest       # MathVector arithmetic, views, NA/NaN, summaries, sorting
    ├── 03-rng.rakutest           # RNG kinds, normal kinds, states, callbacks, checkpoints, CMRG
    ├── 04-r-reference.rakutest   # All 35 (uniform, normal) RNG pairs vs R 4.6.2 states/draws
    ├── 05-edges.rakutest         # Boundary values, overflow/underflow, domain & error checks
    ├── 06-usage-docs.rakutest    # USAGE.md drift & public-function documentation coverage
    ├── 07-raku-features.rakutest # Roles, Dist, operators, correlations, cv, fivenum, linspace,
    │                             #   R-style seq, C-boundary NULL safety, 10k stack safety
    ├── 08-public-api-examples.rakutest # Executes every ```raku block in README/USAGE/API &
    │                             #   verifies 100% public-function example coverage
    ├── 09-r-4.6.2-conformance.rakutest # 86+ exact R 4.6.2 reference checks + no R needed to run
    ├── 10-adversarial-invariants.rakutest # Numerical invariants, state and C ABI abuse
    ├── 11-regressions.rakutest   # One test per fixed defect
    ├── 12-arithmetic.rakutest    # Operators and summaries on edge values vs R
    ├── 13-accuracy.rakutest      # Extreme cases vs high-precision references
    ├── 14-power.rakutest         # Correctly rounded **, no tolerance
    ├── 15-edge-cases.rakutest    # d/p/q functions at boundaries and invalid input
    ├── 16-tails.rakutest         # Tails and extremes against tails-reference.tsv
    ├── 17-limits.rakutest        # Boundaries, identities, NaN and extreme parameters
    ├── 18-special.rakutest       # Special functions against mpmath
    ├── 19-extreme.rakutest       # Distributions at extreme arguments
    ├── 20-noncentral-edges.rakutest  # Noncentral boundaries and invalid input
    └── 21-beyond-r.rakutest      # Arguments beyond R's algorithms

    Expected values live in t/*.tsv. No R or Python is needed; do not replace
    a value with module output just to make a test pass.
```

## 2. How to contribute

### Prerequisites

Install **Rakudo (MoarVM)**, **GCC** (Homebrew GCC on macOS, MinGW-w64 on
Windows), **CMake 3.20+**, **Ninja**, and **zef**, with all tools on `PATH`.

### Local development loop

```sh
git clone https://github.com/sumanstats/Raku-Math-Rmath.git
cd Raku-Math-Rmath
raku tools/build.raku
raku tools/test.raku
raku tools/update-usage.raku --check
raku tools/update-readme.raku --check
raku -Ilib examples/EXAMPLES.raku
```

Delete `build/` and rerun `raku tools/build.raku` whenever you change CMake
options, compiler flags, or C headers. Never enable `-ffast-math` or globally
suppress compiler warnings.

### Source documentation

Every declaration has a RakuDoc `#|` comment, and each `.rakumod` file has a
`=begin pod` overview. Keep them current.

Edit `README.rakudoc`, never `README.md`, then run `raku tools/update-readme.raku`.

### Contribution guidelines by area

1. **Adding a Raku vector, summary, or data-science helper (e.g., `cv`, `fivenum`, `linspace`):**
   - Implement both the exported free function and, where natural, a `MathVector` method in `lib/Math/Rmath.rakumod`.
   - Follow the module's NA/NaN precedence (`NA` dominates `NaN` when `:na_rm` is False; explicit `:na_rm` removes both) and typed exception hierarchy (`X::Rmath::InvalidArgument`, `X::Rmath::Domain`, `X::Rmath::Unsupported`).
   - **Never slip large lists into `mv(|...)`** — always pass a single `List`/`Array`/`Seq` as `mv($list)` so Windows' 1 MB thread stack never overflows on large vectors.
   - Document the new function in `USAGE.md` (both the argument table and an executable ` ```raku ` block), `API.md`, `README.rakudoc` (if headline-worthy), `examples/EXAMPLES.raku`, and `Changes`.
   - Add unit tests in `t/07-raku-features.rakutest` and R 4.6.2 reference assertions in `t/09-r-4.6.2-conformance.rakutest`.

2. **Adding or changing a native Mathlib function:**
   - Verify the exact R 4.6.2 C prototype, parameterization (e.g., `rate` vs `scale`, `prob` vs `mu`), and domain checks before touching code.
   - Keep `lib/Math/Rmath/Registry.rakumod`, `native/dispatch.inc`, `lib/Math/Rmath.rakumod`, `USAGE.md`, and `API.md` synchronized by hand.
   - Run `raku tools/update-usage.raku` to refresh the generated tables and verify `raku tools/update-usage.raku --check`.

3. **Editing the C bridge (`native/bridge.c` or `resources/include/rmath-raku.h`):**
   - Keep all `NativeCall` signatures in `lib/Math/Rmath/Native.rakumod` matching exact C widths and signedness.
   - Guard every exported `RK_API` function against `NULL` handles/buffers and populate `rkm_error` on every failure path so `rkm_last_error()` never returns a stale error.
   - Keep the OS mutex (`pthread_mutex_t` / `SRWLOCK`) around shared R Mathlib state, never let a Raku exception unwind through a C frame, and hold Raku callback closures for the full lifetime of any `RNG` handle.
   - Only C frees `malloc`-allocated RNG handles; C must never free Raku `CArray` storage. Clear `$!handle` in `RNG.DESTROY` before calling `rkm_rng_free`.
   - Optional AddressSanitizer/UBSan check on Linux:
     ```sh
     cmake -S . -B build-asan -G Ninja -DCMAKE_C_COMPILER=gcc \
       -DCMAKE_C_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
       -DCMAKE_SHARED_LINKER_FLAGS="-fsanitize=address,undefined"
     cmake --build build-asan
     ```
     Rebuild the normal release build (`raku tools/build.raku`) afterwards.

4. **Submitting a pull request:**
   - Fork the repo, create a focused branch, include tests and doc updates, ensure `raku tools/test.raku`, `raku tools/update-usage.raku --check`, and `git diff --check` all pass, and verify the GitHub Actions matrix (Linux, macOS, Windows) is green on your PR.

## 3. Stepwise pre-release checklist

Follow these steps in order before publishing a new release to the Raku
ecosystem (`zef:sumankhanal` via `fez`):

1. **Bump the version consistently across all files** (versions must increase as Raku compares them, part by part: after `0.84` use `0.85` or `0.90`, since `0.9` sorts lower than `0.84`):
   - `META6.json` (`"version"`, confirm `"auth": "zef:sumankhanal"`, `"authors": ["Dr Suman Khanal"]`, and `"source-url": "https://github.com/sumanstats/Raku-Math-Rmath"`)
   - `lib/Math/Rmath.rakumod` (`our constant VERSION = '...';`)
   - `CMakeLists.txt` (`project(MathRmathRaku VERSION ... LANGUAGES C)`)
   - `README.rakudoc` (then run `raku tools/update-readme.raku`), `API.md`, `DESIGN.md` header version lines
   - `Changes` — move release notes out of `Unreleased` under the new version and ISO date (`YYYY-MM-DD`).

2. **Refresh and verify generated documentation tables:**
   ```sh
   raku tools/update-usage.raku --check
   ```
   If it reports drift, run `raku tools/update-usage.raku` and review `git diff USAGE.md`.

3. **Clean-rebuild the native library and run all test suites:**
   ```sh
   rm -rf build
   raku tools/build.raku
   raku tools/update-api.raku   # after any change to a public declaration
   raku tools/test.raku
   raku -Ilib examples/EXAMPLES.raku
   ```
   Confirm every test file (`01` through `21`, including all `README.md`, `USAGE.md`, and `API.md` example blocks and 100% public-function coverage) passes with zero failures.

4. **Check formatting, hygiene, and Git status:**
   ```sh
   git diff --check
   git status
   ```
   Ensure no temporary files, `build/`, `.precomp/`, or compiled binaries (`resources/libraries/*.so`, `*.dylib`, `*.dll`) are tracked in Git.

5. **Push to GitHub and verify all 3 OSes in GitHub Actions:**
   - Push your branch/commit to `https://github.com/sumanstats/Raku-Math-Rmath`.
   - Wait for the Linux, macOS and Windows workflows to pass on **ubuntu-latest**, **macos-latest**, and **windows-latest** (each job builds from source, runs all test suites, checks `USAGE.md`, runs `EXAMPLES.raku`, and runs an isolated `zef install .`).

6. **Test an isolated `zef` install from a clean source copy (without prebuilt binaries):**
   ```sh
   rm -rf build .precomp resources/libraries/librmath-raku.* resources/libraries/rmath-raku.*
   zef --install-to="inst#$PWD/build/release-check" install .
   raku -I"inst#$PWD/build/release-check" -e 'use Math::Rmath:ver<0.84>:auth<zef:sumankhanal>; say Math::Rmath::VERSION'
   rm -rf build .precomp resources/libraries/librmath-raku.* resources/libraries/rmath-raku.*
   ```

7. **Validate and upload with `fez`:**
   ```sh
   fez review
   fez upload
   ```
   Run both from the top folder (the one with `META6.json`). `fez review`
   checks the distribution and lists the files to be packaged. `fez` takes
   files from the folder, not from Git, and leaves out what `.gitignore` lists,
   so read that list before uploading.
   (Run `fez login` once if you are not already authenticated as `sumankhanal`.)

   **Known `fez` limitations** (seen with `fez` 100.0.2):

   - On Windows, bundling can fail with `Cannot locate native library
     '...\.zef...\resources\<hash>.dll': error 0x7e`. `fez` is looking for its
     own compression library in a temporary install folder. Build the archive
     with Git instead and upload that file (replace `<version>`; the
     `dist/` prefix is the one `fez` itself uses):
     ```sh
     git archive --format=tar.gz --prefix=dist/ -o ../Math-Rmath-<version>.tar.gz HEAD . ":(exclude).agents" ":(exclude).github"
     tar -tzf ../Math-Rmath-<version>.tar.gz
     fez upload --file=../Math-Rmath-<version>.tar.gz
     ```
     Only committed files are archived. `--file` uploads at once and skips
     `fez review`.
   - `fez review` reports `libraries/rmath-raku` as "in meta but unexpected"
     because the library is built during installation. On Windows it also
     reports `include\rmath-raku.h` and `include/rmath-raku.h` as different
     files. Both reports are expected.
   - Do not run `fez refresh`: it rewrites `META6.json` from the files on disk
     and would break the `resources` entries.

8. **Tag the release in Git:**
   ```sh
   git tag -a v0.84 -m "Release Math::Rmath 0.84"
   git push origin v0.84
   ```
   After a few minutes, verify the live ecosystem install in a fresh directory with `zef install Math::Rmath`.
