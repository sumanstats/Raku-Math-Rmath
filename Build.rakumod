use v6.d;
# Author: Dr Suman Khanal
unit class Build;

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
