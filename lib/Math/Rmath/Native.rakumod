use v6.d;
# Author: Dr Suman Khanal
use NativeCall;
unit module Math::Rmath::Native;

=begin pod
=TITLE Math::Rmath::Native
=SUBTITLE NativeCall declarations for the C bridge

Internal to the distribution; application code should use L<Math::Rmath|doc:Math::Rmath>.
The C prototypes are in C<resources/include/rmath-raku.h> and must match these signatures in width and signedness.

=head1 Ownership

=item RNG handles belong to the caller and are released only with C<rkm_rng_free>.
=item C<CArray> buffers belong to Raku. C never keeps or frees them.
=item Error strings are borrowed thread-local storage.
=end pod

#| Locate the compiled bridge among the distribution resources.
sub library() {
    my $filename = $*VM.platform-library-name('rmath-raku'.IO).Str;
    my $path=try %?RESOURCES<libraries/rmath-raku>.platform-library-name.Str.IO;
    return $path.absolute if $path ~~ IO::Path && $path.f;
    die "Math::Rmath native library not found ($filename). Run raku tools/build.raku using GCC, CMake and Ninja.";
}
#| ABI version of the loaded library; the public module requires 1.
sub rkm_abi_version(--> int32) is native(&library) is export { * }
#| Message of the last native failure on this thread. The string stays owned by C.
sub rkm_last_error(--> Str) is native(&library) is export { * }
#| x * 2**n, exact.
sub rkm_scalbn(num64, int32 --> num64) is native(&library) is export { * }
#| Binary exponent of x, as given by C frexp.
sub rkm_exponent(num64 --> int32) is native(&library) is export { * }
#| R's x ^ y (R_pow).
sub rkm_power(num64,num64 --> num64) is native(&library) is export { * }
#| R's floored remainder %%.
sub rkm_remainder(num64,num64 --> num64) is native(&library) is export { * }
#| Allocate a generator of a numeric kind (0-7) and seed it. Returns a null Pointer on failure. The caller owns the handle.
sub rkm_rng_new(int32, uint32 --> Pointer) is native(&library) is export { * }
#| Release a handle from rkm_rng_new or rkm_rng_copy. Null is allowed.
sub rkm_rng_free(Pointer) is native(&library) is export { * }
#| Duplicate a handle, including state and callback pointers. The caller owns the copy.
sub rkm_rng_copy(Pointer --> Pointer) is native(&library) is export { * }
#| Reseed. Returns 0 on failure.
sub rkm_rng_seed(Pointer, uint32 --> int32) is native(&library) is export { * }
#| Seed next from one uniform draw of old, as R does when the kind changes.
sub rkm_rng_switch(Pointer,Pointer --> int32) is native(&library) is export { * }
#| Set the normal algorithm (0-5) and discard the spare normal.
sub rkm_rng_normal(Pointer, int32 --> int32) is native(&library) is export { * }
#| Read, or with write = 1 set, the spare Box-Muller normal.
sub rkm_rng_cache(Pointer, int32, num64 --> num64) is native(&library) is export { * }
#| Copy the state into (write = 0) or from (write = 1) a buffer laid out as R's .Random.seed. Writing validates first.
sub rkm_rng_state(Pointer, CArray[int32], size_t, int32 --> int32) is native(&library) is export { * }
#| L'Ecuyer-CMRG jump: 0 for the next stream, 1 for the next substream.
sub rkm_rng_jump(Pointer, int32 --> int32) is native(&library) is export { * }
#| Install user uniform and normal callbacks (null to clear). Pass only long-lived, shared subs: MoarVM never releases a callback.
sub rkm_rng_callbacks(Pointer, &uniform (--> num64), &normal (--> num64))
    is native(&library) is export { * }
#| Evaluate registry operation op for n rows of arity doubles. Arguments: op, n, arity, args, lower_tail, log_p, rng (null unless random), out. Returns 0 on failure.
sub rkm_eval(int32, size_t, int32, CArray[num64], int32, int32, Pointer, CArray[num64] --> int32)
    is native(&library) is export { * }
#| Exact prefix sums of n non-NaN values into out; 0 on failure.
sub rkm_cumsum(size_t, CArray[num64], CArray[num64] --> int32) is native(&library) is export { * }
#| Exact reduction: 0 sum, 1 mean, 2 min, 3 max, 4 variance, 5 standard deviation.
sub rkm_reduce(int32, size_t, CArray[num64], CArray[uint8] --> num64) is native(&library) is export { * }
#| n multinomial draws; out receives n * categories values.
sub rkm_multinom(size_t,int32,int32,CArray[num64],Pointer,CArray[num64] --> int32)
    is native(&library) is export { * }
#| Stable ordering. Writes zero-based indexes; placement -1 puts missing values first, 1 last.
sub rkm_order(size_t, CArray[num64], CArray[uint8], int32, int32, CArray[int64] --> int32)
    is native(&library) is export { * }
