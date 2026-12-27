# Math::Rmath Raku — design

**Author:** Dr Suman Khanal · **Version:** 0.81 · **Upstream:** R 4.6.2

## Contract and scope

Preserve the Perl module's *observable mathematical API*, translated to Raku:
`$v.mean` replaces `$v->mean`, `RNG.new(:seed(123))` replaces the Perl constructor,
and named arguments use `:mean(2)` or `mean => 2`.

All numeric operations return MathVector, even for one result. Indexing and
ordering are zero-based, shorter vectors must recycle exactly, NA differs from
NaN, and independent RNG objects own complete state. Inversion remains the
default normal algorithm. Only Rejection sample mode is supported.

This does not emulate Perl list/scalar context, `undef`, `local`, XS magic,
tied arrays, Perl import lists, the historical `Rmath` function alias, or Perl's
scalar-overload machinery. Raku equivalents are documented in API and USAGE.
NativeCall is not an implementation of the Perl XS ABI. Native descriptors
share the double/validity/owner concepts, not Perl object layouts.

## Organization

| Location | Responsibility |
| --- | --- |
| `META6.json`, `Build.rakumod` | Raku identity, installed resources, checked external build |
| `CMakeLists.txt`, `native/config.h.in` | GCC-compatible C11 target, source selection and feature probes |
| `vendor/R` | Unmodified, pinned upstream source, including retained standalone examples |
| `native/bridge.c` | C ABI, owned RNG contexts, serialized Mathlib calls, native sorting/reductions/multinomial |
| `native/{rng-kernels,knuth,jump-matrices}.inc` | Guarded extraction/adaptation of R's RNG computational code |
| `native/{uniform,reductions}.h` | Shared range-safe arithmetic algorithms from the Perl implementation |
| `native/dispatch.inc` | Generated native operation IDs, arity/random classification and calls |
| `lib/Math/Rmath/Native.rakumod` | NativeCall signatures and installed-resource loading only |
| `lib/Math/Rmath/Registry.rakumod` | Generated language-neutral operation metadata expressed as Raku data |
| `lib/Math/Rmath.rakumod` | Public API; validation, MathVector/storage, RNG ownership and wrappers |
| `resources/include/rmath-raku.h` | Versioned opaque C interface and ownership contract |
| `tools` | Build/test entry points and contributor-only reference synchronization |
| `t` | API oracle, vectors, RNG state, independent R oracle and edge regressions |

The public module is organized in sections: errors/conversion, storage/vector,
RNG, invocation/composites, summaries, and generated wrappers/operators. Keep
NativeCall declarations out of public algorithms, and keep Raku VM details out
of C kernels. If a section grows substantially, extract a cohesive component
behind explicit interfaces rather than adding unrelated code to the invoker.

## Build and installed resources

CMake reads the retained upstream standalone Makefile's source inventory.
It builds the selected Mathlib C files but excludes `snorm.c` from separate
compilation: the bridge includes it to manage its private Box-Muller cache.
Retained `test.c` and `sunif.c` remain upstream reference files, not replacements
for the owned RNG implementation.

The Rmath/configuration headers are generated into `build`, never patched into
the upstream tree. Visibility detection uses a strict baseline, the actual
hidden attribute, recognizable GCC/Clang diagnostic categories and a relaxed
same-source control. Unexpected failures are fatal. Probes compile static
objects; no target executable is run. Unsupported means undefined, not zero.

Supported targets hide non-API symbols; `rkm_*` public functions are explicitly
exported. Windows uses `__declspec(dllexport)`, not ELF visibility. GCC's runtime
support is linked statically on MinGW to reduce extra DLL requirements. This
does not make the OS C runtime interchangeable.

`resources/libraries/librmath-raku.so`, `.dylib` or `rmath-raku.dll` is produced
on the corresponding host. META6 intentionally records the *logical*
`libraries/rmath-raku` resource: Raku/zef adds platform prefixes/extensions.
Listing three literal platform filenames causes incorrect resource rewriting.
Both source-tree and installed loading use Raku's resource repository.
A missing installed resource is an error, never a reason to load a remembered
developer checkout or an unrelated global system Rmath.

## Data ownership and performance

MathVector owns a Storage object holding NativeCall CArray double data and a
bit-packed validity map. Storage stays alive while any view references it.
Contiguous ascending string slices share Storage with a checked offset.
Stepped/reversed/index-list gathers and `.copy` allocate independently.

An as_native descriptor keeps `owner`; a borrowed pointer must never outlive
that owner, and must never be freed by the receiving C/NativeCall code.
Its bitmap offset is explicit. Mutations remain visible through shared views.

Unlike the Perl XS engine, this first Raku dispatcher **marshals recycled
arguments into a contiguous temporary matrix** before each native batch call.
It does not claim zero-copy mathematical dispatch or Perl-level throughput.
This snapshots inputs before callbacks and overlapping output writes. Native
Mathlib performs the computational loop; Raku handles validation and conversion.
Output is committed to `out`/inplace storage only after successful completion.
Consequently Raku can safely commit into shared-view output storage: unlike
the Perl XS engine's shared-output rejection, all inputs have already been
snapshotted. This is intentional broader acceptance, not a zero-copy claim.

RNG contexts are allocated/freed in the same shared library. Their Raku owner
holds callback closures strongly; finalization frees its context. Constructor
failure explicitly releases any acquired context. Copies allocate a distinct
context, including the spare normal, and rebind callbacks to their new owner.
GC timing is not deterministic; native memory is not an unlimited resource.

## RNG algorithms and locking

The original R uniform transitions, seed scrambling/initialization and built-in
normal kernels are retained/extracted, not reimplemented as approximate streams.
Each context holds up to 625 unsigned words, its uniform/normal selections and
Box-Muller spare. Integer interchange uses signed int32 R .Random.seed words;
the header is `10000 + 100 * normal_kind + uniform_kind`.

Seven built-in uniform kinds and five built-in normal kinds are covered by
fixtures generated by a separate R 4.6.2 runtime. User uniform and explicit
standard-normal callbacks are additional supported paths. Rounding is rejected.
CMRG jump matrices implement R's stream/substream transitions.

Mathlib includes process-global scratch/caches. An OS mutex (`pthread_mutex_t`
on POSIX, `SRWLOCK` on Windows) serializes native calls inside this library
without busy-spinning scheduler threads and swaps the selected context in/out.
A per-object Raku lock prevents simultaneous draws/state mutation on the same
RNG. A complete checkpoint reads integer state and spare under one object lock.

`MathVector` composes `VectorLike`, `Positional`, and `Iterable`, while
keeping its own native `sum`/`min`/`max`/`sort` overrides and `multi method`
`Set`/`Bag`/`Mix` conversions. The exported distribution role is named
`ProbabilityDistribution` to avoid shadowing Rakudo's core `Distribution` role
used by `%?RESOURCES`. `parallel-simulate` and `async-simulate` allocate
independent `L'Ecuyer-CMRG` streams per `Promise` so results remain deterministic
regardless of thread scheduling order.

Global RNG selection is convenient, not a scheduling-independent parallel
stream allocator. Use explicit CMRG objects/substreams for parallel work.
Sharing one RNG is serialized but assignment of draws to tasks depends on
scheduling. Other independently loaded libraries have their own locks.

## Callbacks and errors

Never throw a Raku exception across a C frame. Callback adapters capture the
first exception/invalid value. A varying private cleanup-only stream permits
the current Mathlib kernel to release its scratch; the original exception is
raised after returning through NativeCall. A dynamic guard rejects reentrant
math/state/seeding operations before they can deadlock the native lock.

Callbacks must return promptly; uniforms must be finite and strictly inside
(0,1), normals finite standard-normal values. These checks cannot prove that a
user callback produces a genuinely random, sufficiently independent stream.
Pathological callbacks can prevent rejection algorithms from converging.

Kernel termination is redirected through a thread-local error boundary instead
of exiting the Raku host. The wrapper releases its lock and owned scratch on
failure. This is not a proof that an arbitrary upstream allocation failure has
no internal leak: unexpected upstream fatal paths require targeted review.

The raw C ABI is for trusted native callers. It validates operations/arity/counts,
not arbitrary forged pointers. Never pass stale handles, free a handle twice,
or share raw mutable handles without the documented wrapper locking.

## Numerical policies and edge cases

* Sum/mean and even-median midpoint use binary64 integer-limb accumulation.
* Variance uses scaled, origin-shifted Welford moments and sample divisor n−1.
  SD rescales its square root independently, avoiding variance overflow/underflow.
* These are additional algorithms, not Rmath APIs. At `[1e16,1e16+2,1e16+2]`,
  variance is 4/3, deliberately different from R's rounded-centering value 2.
* Uniform adapters preserve finite intervals whose subtraction overflows.
* Calls with changing Wilcoxon dimensions invalidate the upstream cache.
* `tanpi` dispatches to R's explicit `Rtanpi`, preserving NaN half-integer poles.
* Sorting is stable by original index, with separate NA/NaN ranks.
* Zero draws still validate parameters; invalid draws do not advance state.
* Type-7 quantiles only. NA dominates NaN unless both are removed.
* Double precision remains finite precision; long double width varies by host.
  Range-safe reductions do not imply exact variance or bitwise equality for all
  system-libm functions on every platform.

See tests and USAGE for executable examples. Passing functional tests is not
proof of complete memory safety or universal numerical equivalence.
