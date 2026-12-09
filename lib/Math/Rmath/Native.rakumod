use v6.d;
# Author: Dr Suman Khanal
use NativeCall;
unit module Math::Rmath::Native;

sub library() {
    my $filename = $*VM.platform-library-name('rmath-raku'.IO).Str;
    my $path=try %?RESOURCES<libraries/rmath-raku>.platform-library-name.Str.IO;
    return $path.absolute if $path ~~ IO::Path && $path.f;
    die "Math::Rmath native library not found ($filename). Run raku tools/build.raku using GCC, CMake and Ninja.";
}
sub rkm_abi_version(--> int32) is native(&library) is export { * }
sub rkm_last_error(--> Str) is native(&library) is export { * }
sub rkm_scalbn(num64, int32 --> num64) is native(&library) is export { * }
sub rkm_exponent(num64 --> int32) is native(&library) is export { * }
sub rkm_power(num64,num64 --> num64) is native(&library) is export { * }
sub rkm_remainder(num64,num64 --> num64) is native(&library) is export { * }
sub rkm_rng_new(int32, uint32 --> Pointer) is native(&library) is export { * }
sub rkm_rng_free(Pointer) is native(&library) is export { * }
sub rkm_rng_copy(Pointer --> Pointer) is native(&library) is export { * }
sub rkm_rng_seed(Pointer, uint32 --> int32) is native(&library) is export { * }
sub rkm_rng_switch(Pointer,Pointer --> int32) is native(&library) is export { * }
sub rkm_rng_normal(Pointer, int32 --> int32) is native(&library) is export { * }
sub rkm_rng_cache(Pointer, int32, num64 --> num64) is native(&library) is export { * }
sub rkm_rng_state(Pointer, CArray[int32], size_t, int32 --> int32) is native(&library) is export { * }
sub rkm_rng_jump(Pointer, int32 --> int32) is native(&library) is export { * }
sub rkm_rng_callbacks(Pointer, &uniform (--> num64), &normal (--> num64))
    is native(&library) is export { * }
sub rkm_eval(int32, size_t, int32, CArray[num64], int32, int32, Pointer, CArray[num64] --> int32)
    is native(&library) is export { * }
sub rkm_reduce(int32, size_t, CArray[num64], CArray[uint8] --> num64) is native(&library) is export { * }
sub rkm_multinom(size_t,int32,int32,CArray[num64],Pointer,CArray[num64] --> int32)
    is native(&library) is export { * }
sub rkm_order(size_t, CArray[num64], CArray[uint8], int32, int32, CArray[int64] --> int32)
    is native(&library) is export { * }
