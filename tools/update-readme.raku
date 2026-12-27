#!/usr/bin/env raku
# Author: Dr Suman Khanal
use v6.d;

=begin pod
=TITLE update-readme.raku
=SUBTITLE Generate README.md from README.rakudoc

Handles only the RakuDoc constructs the README uses: C<=TITLE>, C<=headN>,
C<=item>, C<=begin code>, paragraphs, the badge comment, and the formatting
codes C<B>, C<C> and C<L>. Anything else stops the run. With C<--check>, fails
if C<README.md> is out of date.
=end pod

my $repository = 'https://github.com/sumanstats/Raku-Math-Rmath';

#| Convert the formatting codes of one line to Markdown.
sub inline(Str $line --> Str) {
    # Code spans first, so that nothing inside them is treated as markup.
    my @code;
    my $text = $line.subst(/ 'C<<< ' (.*?) ' >>>' | 'C<' (<-[<>]>*) '>' /,
        { @code.push(~$0); "\x[1]{@code.end}\x[1]" }, :g);
    $text .= subst(/ 'B<' (<-[<>]>*) '>' /, { "**$0**" }, :g);
    $text .= subst(/ 'L<' (<-[<>|]>*) '|' (<-[<>]>*) '>' /, { "[$0]($1)" }, :g);
    $text .= subst(/ 'L<' (<-[<>]>*) '>' /, { "<$0>" }, :g);
    $text.subst(/ "\x[1]" (\d+) "\x[1]" /, { '`' ~ @code[+$0] ~ '`' }, :g)
}

#| Regenerate README.md, or only verify it with C<--check>.
sub MAIN(Bool :$check = False) {
    my $root = $?FILE.IO.parent.parent;
    my @out;
    my $in-code = False;
    my $badges = False;
    for $root.add('README.rakudoc').lines -> $line {
        if $in-code {
            if $line eq '=end code' { @out.push('```'); $in-code = False }
            else { @out.push($line) }
        }
        elsif $badges {
            for $line.words -> $badge {
                my ($file, $label) = $badge.split(':');
                my $url = "$repository/actions/workflows/$file.yml";
                @out.push("[![$label]($url/badge.svg)]($url)");
            }
            $badges = False;
        }
        elsif $line eq '=begin pod' | '=end pod' { }
        elsif $line eq '=for comment :badges' { $badges = True }
        elsif $line ~~ /^ '=begin code :lang<' (\w*) '>' $/ { @out.push("```$0"); $in-code = True }
        elsif $line ~~ /^ '=TITLE ' (.*) $/ { @out.push("# {inline ~$0}") }
        elsif $line ~~ /^ '=head' (\d) ' ' (.*) $/ { @out.push('#' x ($0 + 1) ~ " {inline ~$1}") }
        elsif $line ~~ /^ '=item ' (.*) $/ { @out.push("* {inline ~$0}") }
        elsif $line.starts-with('=') { die "Unsupported RakuDoc directive: $line" }
        else { @out.push(inline $line) }
    }
    my $new = @out.join("\n") ~ "\n";
    my $target = $root.add('README.md');
    if $check {
        die 'README.md is stale; run raku tools/update-readme.raku' unless $target.slurp eq $new;
        say 'README.md is current';
    } else {
        $target.spurt($new);
        say 'Updated README.md';
    }
}
