use v6.d;
# Author: Dr Suman Khanal
=begin pod
=TITLE Build
=SUBTITLE zef build hook

Compiles the C bridge and the vendored R sources into C<resources/libraries/> with CMake and Ninja.
Set the C<CC> environment variable to choose a compiler (default C<gcc>).
=end pod

#| Build hook used by zef and by C<tools/build.raku>.
unit class Build;

#| Configure and compile the native library under C<$workdir>. Dies if a command fails.
method build($workdir) {
    my $root = $workdir.IO.absolute.IO;
    my $compiler = %*ENV<CC> // 'gcc';
    for ['cmake', '-S', $root.Str, '-B', $root.add('build').Str,
            '-G', 'Ninja', "-DCMAKE_C_COMPILER=$compiler", '-DCMAKE_BUILD_TYPE=Release'],
        ['cmake', '--build', $root.add('build').Str] -> @command {
        my $result = run |@command;
        die "Native build failed: {@command.join(' ')}" if $result.exitcode;
    }
    True
}
