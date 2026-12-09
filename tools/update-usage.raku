#!/usr/bin/env raku
use v6.d;
use lib $?FILE.IO.parent.parent.add('lib').Str;
use Math::Rmath::Registry;

# Generate end-user argument tables without loading the native library.
# Author: Dr Suman Khanal
sub MAIN(Bool :$check=False) {
    my @specs=specs();
    my @rows;
    sub row(%s, Bool :$composite=False) {
        my $mode=%s<mode>;
        my $variant=%s<variant> // '';
        my @required;
        my @optional;
        if $mode eq 'r' {
            @required.push(%s<params>.grep(* eq 'n').elems ?? 'nn' !! 'n');
        }
        for %s<params>.kv -> $i,$name {
            my $default=%s<defaults>[$i];
            # ncp is necessary to SELECT this row; omission selects central.
            if !$default.defined || ($name eq 'ncp' && $variant ne '') {
                @required.push($name);
            } else {
                @optional.push("$name=" ~ ($name eq 'expon_scaled' ?? 'False' !! $default.Str));
            }
        }
        @required.push('ncp') if $composite;
        @optional.push('rate=not supplied (alternative to scale)') if %s<family> eq 'gamma';
        given $mode {
            when 'd' { @optional.push('log=False') }
            when 'p'|'q' { @optional.append('lower_tail=True','log_p=False') }
            when 'r' { @optional.push('rng=resolved stream') }
        }
        @optional.push('out=not supplied');
        my $label=$composite ?? 'ncp supplied; batch composition' !!
            $variant eq 'nbinom_mu' ?? 'mu parameterization' !!
            (%s<params>.grep(* eq 'ncp').elems ?? 'ncp supplied' !!
             ($variant eq 'tukey' ?? '' !! $variant));
        @rows.push('| `' ~ %s<name> ~ '`' ~ ($label.chars ?? " ($label)" !! '') ~
            ' | ' ~ @required.map({'`' ~ $_ ~ '`'}).join(', ') ~
            ' | ' ~ @optional.map({'`' ~ $_ ~ '`'}).join(', ') ~ ' |');
    }
    for @specs -> %s {
        row(%s);
        row(%s,:composite) if %s<mode> eq 'r' && %s<name> eq any(<rbeta rf rt>) && !%s<variant>;
    }
    my $table="| Function / selected form | Mandatory arguments | Optional arguments and defaults |\n" ~
        "| --- | --- | --- |\n" ~ @rows.join("\n") ~ "\n";
    my $path=$?FILE.IO.parent.parent.add('USAGE.md');
    my $old=$path.slurp;
    my $begin='<!-- BEGIN GENERATED ARGUMENT TABLE -->';
    my $end='<!-- END GENERATED ARGUMENT TABLE -->';
    my @pieces=$old.split($begin);
    die 'Expected exactly one argument-table start marker' unless @pieces.elems==2;
    my @tail=@pieces[1].split($end);
    die 'Expected exactly one argument-table end marker' unless @tail.elems==2;
    my $new=@pieces[0] ~ $begin ~ "\n\n" ~ $table ~ "\n" ~ $end ~ @tail[1];
    if $check {
        die 'USAGE argument table is stale; run raku tools/update-usage.raku' unless $new eq $old;
        say "USAGE argument table is current ({@specs.elems} native specifications and 3 composite forms)";
    } else {
        $path.spurt($new) unless $new eq $old;
        say "Updated USAGE argument table ({@rows.elems} rows)";
    }
}
