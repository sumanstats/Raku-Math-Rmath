# Contributing to Math::Rmath for Raku

**Author:** Dr Suman Khanal

## Read first

Read DESIGN for architecture/ownership, API for contracts, and USAGE for the
end-user mental model. This is a Raku package alongside, not inside or linked
to, the Perl XS package. Do not change the Perl distribution merely to make
the Raku build work. New shared features should have compatible specifications
and independent tests in both languages.

## Development loop

```sh
cd raku/Math-Rmath
raku tools/build.raku
raku tools/test.raku
raku -Ilib examples/EXAMPLES.raku
zef install .
```

Use GCC, CMake 3.20+, Ninja and Rakudo/MoarVM. Delete `build` and rebuild after
changing compiler/architecture/ABI or compiler-policy flags; CMake caches toolchain
information. Do not suppress warnings globally or enable fast-math.

Tests use Rakudo's built-in Test, not Perl's Test::More. NativeCall signatures
must match exact widths/signedness. Always keep the C ABI version check.
Local `Build.rakumod` is discovered by zef without a META6 `builder` key.
That key names an external installed builder module, not this local file.

## Add a distribution or special function

1. Confirm the pinned upstream C prototype and R parameterization; rate/scale,
   integer flags, noncentral forms and argument order are common traps.
2. In this monorepo, the Perl `Registry.pm` is the reference inventory. Extend
   that inventory as a separately justified shared API change, then run
   `perl raku/Math-Rmath/tools/sync-perl-reference.pl` from repository root.
   It regenerates Raku metadata, named wrappers, dispatch/arity/random tables,
   extraction files and the generated API catalog. Review the diff.
3. Runtime/building the resulting Raku distribution does **not** need Perl.
   A standalone contributor without the reference checkout should submit the
   proposed registry change for synchronization rather than hand-renumber IDs.
4. Add high-level validation in the Raku invoker only where the domain contract
   requires it. Reject malformed options and validate all parameters/output
   lengths before a generator can consume randomness.
5. Add normal, boundary, NA/NaN, empty/zero count, recycling, invalid input, view
   and output-alias cases. For random functions test final state, not just values.
6. Regenerate the Perl fixture from a built Perl module with
   `perl raku/Math-Rmath/tools/reference-cases.pl`. It deliberately uses stable
   registry order, not Perl's built-in sort.
7. Extend USAGE and runnable EXAMPLES, regenerate the API catalog and run tests.

The reference inventory owns native operation IDs. Generated files are committed
so users need neither the Perl checkout nor a generator at installation time.
Do not manually edit generated wrapper/dispatch regions and then overwrite
those changes during the next synchronization.

## Add a vector algorithm

Keep Raku object/layout checks above the C boundary. Stage inputs and validate
destinations before mutation. Existing contiguous slices are views, not copies.
Do not lose the missing-value bit offset or use a numeric NaN as the NA marker.

Use the existing exact-accumulator/scaled-moment helpers where appropriate.
Specify empty identities and NA/NaN precedence explicitly. Sorting must stay
stable, native and zero-based; never replace it with sorting string previews.

## RNG and callback work

Never replace R's seed scrambling with a custom “close enough” sequence.
Keep uniform state, normal kind and Box-Muller spare context-owned.
Maintain R's signed int32 state header conventions and Rejection-only policy.

No Raku exception may cross a C frame. Hold callback closures for as long as
C can call them, defer failures until native cleanup completes, reject reentry,
and release every acquired lock/scratch allocation on each exit path.
Do not call arbitrary Raku callbacks while holding an unguarded nonrecursive
object lock. State/cache snapshots must be atomic with respect to draws.

To refresh independent R fixtures:

```sh
Rscript tools/r-reference.R > t/r-reference.tsv
```

The script refuses any runtime other than R 4.6.2. Fixture comparisons tolerate
small libm differences in values but require exact final integer state.
Reproducibility tests for copies on the same host remain exact.

## Upstream updates

The vendor tree is copied byte-for-byte from the checksum-pinned Perl reference,
with notices and standalone `test.c`/`sunif.c` retained. Do not patch it in place.
Review/verify a new official R archive using the existing Perl vendoring workflow,
then synchronize the reviewed snapshot to Raku.

Review C prototypes, standalone source inventory, extracted RNG markers,
normal cache variables, stream matrices, exported headers and portability macros.
Update the intentional CMake version guard and the independent R runtime
fixture guard together only after review. Regenerate all files and test all
three OS targets before claiming cross-platform support for the update.

## Memory and native checks

Only the C library frees its malloc-allocated contexts/scratch. CArray storage
is managed by Raku and must not be freed by C. Borrowed descriptors retain owners.
Do not call raw ABI functions with forged/stale pointers or race mutable handles.

For additional C instrumentation use a fresh build:

```sh
cmake -S . -B build-asan -G Ninja -DCMAKE_C_COMPILER=gcc \
  -DCMAKE_C_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
  -DCMAKE_SHARED_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build-asan
```

That writes an instrumented library into the resource directory; rebuild the
ordinary configuration before packaging. A Raku host loading an ASan library
may need the matching ASan runtime preloaded. Instrumented VM/toolchain issues
must not be reported as a completed clean sanitizer pass. Functional tests alone
do not establish absence of leaks/use-after-free in all upstream paths.

## Versions, changes and release packaging

USAGE's **Update the module after changing source** section gives the concrete
rebuild, test, reinstall and version-check commands. Its numerical argument
table is generated with `raku tools/update-usage.raku`; use `--check` to catch
drift without writing. The Perl-reference synchronizer also invokes it.
Keep manual helper/method tables current when changing their signatures.

Keep decimal versions such as **0.80**. For a new release update META6.json,
VERSION in the public Raku module, project VERSION in CMakeLists, document release
headers and Changes. Do not change the vendored R version when only the binding
changes. Raku and CPAN/Perl publication versions are independent.

Changes may be edited manually: write concise user-visible notes under
Unreleased, then move them under the actual version/date when releasing.
Do not claim a remote CI/sanitizer result that has not actually run.

Run the full test suite, example, and an isolated zef install. Package source
including dotfiles/metadata, generated native sources, license, vendor files,
headers and docs; exclude build/precompile caches. A source package must rebuild
its library. Keep generated binaries out of Git. If distributing prebuilt
libraries, label OS/CPU/C-runtime compatibility, and publish source/license too.

CI in `.github/workflows/raku.yml` runs on every push/PR/manual invocation,
builds with GCC-compatible tools on three OSes and attaches platform libraries.
The synchronizer mirrors the repository workflow into the Raku distribution;
its module-directory detection supports both this monorepo and a standalone
download placed at the root of a new repository.
Before publishing via the Raku ecosystem set your verified publisher auth and
repository metadata; the author name in this draft is not a claimed Fez account.
