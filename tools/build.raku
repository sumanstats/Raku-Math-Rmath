#!/usr/bin/env raku
# Author: Dr Suman Khanal
use v6.d;
EVALFILE $?FILE.IO.parent.parent.add('Build.rakumod').Str;
::('Build').new.build($?FILE.IO.parent.parent);
