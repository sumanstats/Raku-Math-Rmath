#!/usr/bin/env raku
# Author: Dr Suman Khanal
use v6.d;
my $root=$?FILE.IO.parent.parent;
for $root.add('t').dir.grep(*.extension eq 'rakutest').sort(*.basename) -> $test {
    say "Testing {$test.basename}";
    my $process=run $*EXECUTABLE.Str,"-I{$root.add('lib')}",$test.Str;
    exit $process.exitcode if $process.exitcode;
}
