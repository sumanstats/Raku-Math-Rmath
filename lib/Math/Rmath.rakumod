use v6.d;
# Author: Dr Suman Khanal
use NativeCall;
use Math::Rmath::Native;
use Math::Rmath::Registry;
unit module Math::Rmath;

our constant VERSION = '0.8';
our class X::Rmath::InvalidArgument is Exception is export {
    has Str $.message;
}
our class X::Rmath::Domain is X::Rmath::InvalidArgument is export { }
our class X::Rmath::Unsupported is X::Rmath::InvalidArgument is export { }
sub invalid(Str $message) { X::Rmath::InvalidArgument.new(:$message).throw }
sub domain(Str $message) { X::Rmath::Domain.new(:$message).throw }
sub unsupported(Str $message) { X::Rmath::Unsupported.new(:$message).throw }
INIT { invalid('Incompatible Math::Rmath native ABI; rebuild the resource library')
    unless rkm_abi_version()==1 }
class Missing { method Str { 'NA' }; method gist { 'NA' } }
our constant NA is export = Missing.new;
our constant true is export = True;
our constant false is export = False;
our $*RMATH-RNG is export;
my $*IN-RMATH = False;
sub guard() { invalid('Reentrant math/RNG operations inside RNG callbacks are unsupported') if $*IN-RMATH }
sub number($x) {
    return NA if !$x.defined || $x ~~ Missing;
    my $n = $x ~~ Str ?? val($x) !! $x;
    invalid("Expected a numeric value, got {$x.^name}") unless $n ~~ Real;
    $n.Num
}
sub count($x) {
    my $n = number($x);
    invalid('Count must be a finite nonnegative integer') if $n ~~ Missing ||
        $n.isNaN || $n.abs == Inf || $n < 0 || $n > 9007199254740991 || $n != $n.Int;
    $n.Int
}
sub flag($x,$name) {
    invalid("$name must be True/False or 0/1") unless $x ~~ Real && ($x == 0 || $x == 1);
    $x.Bool
}
sub allowed(%o,$names) {
    my @names=$names ~~ Positional ?? $names.List !! ($names,);
    for %o.keys -> $key { invalid("Unknown option '$key'") unless $key eq any(@names) }
}
sub allocated(::T,$n) {
    my $array=CArray[T].new;
    $array[($n max 1)-1]=0;
    $array
}

class Storage {
    has CArray[num64] $.data;
    has CArray[uint8] $.validity;
}
class OwnedRNGHandle {
    has Pointer $!pointer;
    submethod BUILD(:$!pointer!) { }
    method take(--> Pointer) {
        my $p = $!pointer;
        $!pointer = Pointer;
        $p
    }
    submethod DESTROY() {
        if $!pointer.defined && $!pointer {
            my $p = $!pointer;
            $!pointer = Pointer;
            rkm_rng_free($p);
        }
    }
}
our role VectorLike is export {
    method length(--> Int) { ... }
    method at($index) { ... }
    method to_list() { ... }
    method sum(*%o) { ... }
    method mean(*%o) { ... }
    method var(*%o) { ... }
    method sd(*%o) { ... }
    method quantile($probs?, *%o) { ... }
    method as_native() { ... }
}
our role RandomSource is export {
    method kind() { ... }
    method normal_kind($name?, :&normal) { ... }
    method set_seed($seed) { ... }
    method state($state?) { ... }
    method copy() { ... }
    method supports($feature) { ... }
    method checkpoint($checkpoint?) { ... }
    method draw(&work) { ... }
}
our role ProbabilityDistribution is export {
    method family() { ... }
    method params() { ... }
    method d($x, *%o) { ... }
    method p($q, *%o) { ... }
    method q($p, *%o) { ... }
    method r($n, *%o) { ... }
    method sample($n = 1, *%o) { self.r($n, |%o) }
    method lazy-sample(:$rng, :$batch = 1024) {
        my $b = count($batch);
        invalid('Lazy batch size must be positive') unless $b > 0;
        my $resolved = resolved-rng($rng);
        gather loop {
            my $chunk = self.r($b, :rng($resolved));
            for ^$chunk.length -> $i { take $chunk.at($i) }
        }
    }
}
my class MathVectorIterator does Iterator {
    has $!vec;
    has Int $!pos = 0;
    submethod BUILD(:$!vec!) { }
    method pull-one() {
        return IterationEnd if $!pos >= $!vec.length;
        $!vec.at($!pos++)
    }
}
our class MathVector does VectorLike does Positional does Iterable is export {
    has Storage $!storage;
    has Int $!offset=0;
    has Int $.length;
    has Bool $!inplace=False;
    submethod BUILD(:$storage!, :$!length!, :$offset=0) { $!storage=$storage; $!offset=$offset }
    method elems(--> Int) { $!length }
    method end(--> Int) { $!length - 1 }
    method AT-POS(Int $index) { self.at($index) }
    method EXISTS-POS(Int $index) { 0 <= $index < $!length }
    method iterator() { MathVectorIterator.new(vec => self) }
    method list() { self.to_list }
    method Seq() { Seq.new(self.iterator) }
    method Slip() { self.to_list.Slip }
    method from(*@items) { mv(@items) }
    method zeros($n) { mv((0 xx count($n))) }
    method copy() { mv(self.to_list) }
    method at($index) {
        my $i=self!index($index)+$!offset;
        ($!storage.validity[$i div 8] +& (1 +< ($i % 8))) ?? $!storage.data[$i] !! NA
    }
    method !index($index) {
        my $resolved = $index ~~ WhateverCode ?? $index($!length) !! $index;
        my $x=number($resolved);
        invalid('Index must be a finite integer') if $x ~~ Missing || $x.isNaN || $x.abs==Inf || $x!=$x.Int;
        my $i=$x.Int; $i+=$!length if $i < 0;
        invalid("Index $index out of bounds for length $!length") if $i < 0 || $i >= $!length;
        $i
    }
    method !write(Int $index,$value) {
        my $i=$!offset+$index;
        my $mask=1 +< ($i % 8);
        my $byte=$!storage.validity[$i div 8];
        $!storage.validity[$i div 8]=$value ~~ Missing ?? ($byte +& (255 +^ $mask)) !! ($byte +| $mask);
        $!storage.data[$i]=$value ~~ Missing ?? 0e0 !! $value.Num;
    }
    method to_list() { (^$!length).map({self.at($_)}).List }
    method to_arrayref() { self.to_list.Array }
    method to_scalar() {
        invalid('to_scalar requires exactly one element') unless $!length==1;
        self.at(0)
    }
    method Numeric() {
        my $v=self.to_scalar;
        $v ~~ Missing ?? NaN !! $v
    }
    method Bool() { invalid('Whole-vector truth is ambiguous; use an explicit reduction or at()') }
    method gist() {
        'MathVector(' ~ (^($!length min 12)).map({self.at($_).Str}).join(', ') ~
            ($!length > 12 ?? ', ...' !! '') ~ ')'
    }
    method Str() { self.gist }
    method inplace() { $!inplace=True; self }
    method not_inplace() { $!inplace=False; self }
    method is-inplace() { $!inplace }
    method as_native() {
        {
            abi_version=>1,dtype=>'double',length=>$!length,
            data_ptr=>Pointer.new(nativecast(Pointer,$!storage.data).Int+8*$!offset),
            validity_ptr=>Pointer.new(nativecast(Pointer,$!storage.validity).Int+$!offset div 8),
            validity_bit_offset=>$!offset%8,owner=>self
        }
    }
    method !indices(@indices) {
        my @result;
        for @indices -> $entry {
            if $entry ~~ Str && $entry.contains(':') {
                my @parts=$entry.split(':');
                invalid('Slice range must be start:end[:step]') unless @parts.elems==2||@parts.elems==3;
                my ($first,$last)=@parts[^2].map({self!index($_)});
                my $step=@parts.elems==3 ?? number(@parts[2]) !! ($first <= $last ?? 1 !! -1);
                invalid('Slice step must be a nonzero integer') if $step ~~ Missing ||
                    $step.isNaN||$step.abs==Inf||!$step||$step!=$step.Int;
                my $i=$first;
                while $step > 0 ?? $i <= $last !! $i >= $last { @result.push($i); $i+=$step.Int }
            } elsif $entry ~~ Range {
                my $open-start = $entry.min ~~ Whatever || $entry.min == -Inf;
                my $open-end = $entry.max ~~ Whatever || $entry.max == Inf;
                my $raw-start = $open-start ?? 0 !! ($entry.min + ($entry.excludes-min ?? 1 !! 0));
                my $raw-end = $open-end ?? ($!length - 1) !! ($entry.max - ($entry.excludes-max ?? 1 !! 0));
                if ($open-end && $!length == 0 && $raw-start == 0) ||
                   (!$open-start && !$open-end && $entry.min >= 0 && $entry.max >= 0 && $raw-start > $raw-end) {
                    next;
                }
                my $first = self!index($raw-start);
                my $last = self!index($raw-end);
                @result.append($first .. $last) if $first <= $last;
            } elsif $entry ~~ MathVector {
                @result.append($entry.to_list.map({self!index($_)}));
            } elsif $entry ~~ Positional {
                @result.append($entry.List.map({self!index($_)}));
            } else { @result.push(self!index($entry)) }
        }
        @result
    }
    method slice(**@indices) {
        my @i=self!indices(@indices);
        if @indices.elems==1 && (@indices[0] ~~ Str || @indices[0] ~~ Range) && @i.elems &&
            (@i.elems==1 || [&&] (^(@i.elems-1)).map({@i[$_+1]==@i[$_]+1})) {
            return MathVector.new(storage=>$!storage,length=>@i.elems,offset=>$!offset+@i[0]);
        }
        mv(@i.map({self.at($_)}))
    }
    method set(:$indices!, :$values!) {
        my @index=self!indices([$indices]);
        my @value=vector($values).to_list;
        invalid('Assignment values must recycle exactly') if @index && (!@value || @index.elems % @value.elems);
        for @index.kv -> $j,$i { self!write($i,@value[$j % @value.elems]) }
        self
    }
    method is_na() { mv(self.to_list.map({$_ ~~ Missing || $_.isNaN ?? 1 !! 0})) }
    method is_nan() { mv(self.to_list.map({$_ !~~ Missing && $_.isNaN ?? 1 !! 0})) }
    method not() {
        mv(self.to_list.map(-> $x { $x ~~ Missing || $x.isNaN ?? NA !! ($x ?? 0 !! 1) }))
    }
    method where($condition) {
        my $mask=vector($condition);
        invalid('Mask must recycle exactly') if $!length && (!$mask.length || $!length % $mask.length);
        my @out;
        for ^$!length -> $i {
            my $c=$mask.at($i % $mask.length);
            if $c ~~ Missing || $c.isNaN { @out.push(NA) }
            elsif $c { @out.push(self.at($i)) }
        }
        mv(@out)
    }
    method select(&predicate) {
        my $two = &predicate.count >= 2;
        mv(self.to_list.kv.map(-> $i,$x { ($two ?? predicate($x,$i) !! predicate($x)) ?? $x !! Slip.new }))
    }
    method select_map(&transform) {
        my $two = &transform.count >= 2;
        mv(self.to_list.kv.map(-> $i,$x { $two ?? transform($x,$i) !! transform($x) }))
    }
    method drop_na() {
        mv(self.to_list.grep({$_ !~~ Missing && !$_.isNaN}))
    }
    method fill_na($value) {
        my $fill = vector($value).to_scalar;
        mv(self.to_list.map({$_ ~~ Missing || $_.isNaN ?? $fill !! $_}))
    }
    method dot($other) {
        (self * $other).sum
    }
    method norm($p = 2) {
        my $pv = number($p);
        domain('Norm order p must be positive') if $pv ~~ Missing || $pv.isNaN || $pv <= 0;
        my @x = self.to_list;
        return mv(0) unless @x;
        return mv(NA) if @x.first(* ~~ Missing).defined;
        return mv(NaN) if @x.first(*.isNaN).defined;
        my @abs = @x.map(*.abs);
        my $max = @abs.max;
        return mv($max) if $pv == Inf || $max == 0 || $max == Inf;
        return mv(@abs).sum if $pv == 1;
        my $scaled = mv(@abs.map({ ($_ / $max) ** $pv })).sum.to_scalar;
        mv($max * ($scaled ** (1 / $pv)))
    }
    method cumsum(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @out;
        my $acc = 0e0;
        my $poison = Any;
        for self.to_list -> $x {
            if $x ~~ Missing || $x.isNaN {
                if $remove { @out.push($acc); next }
                $poison = $x unless $poison.defined && $poison ~~ Missing;
                @out.push($poison);
            } elsif $poison.defined {
                @out.push($poison);
            } else {
                $acc += $x;
                @out.push($acc);
            }
        }
        mv(@out)
    }
    method cumprod(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @out;
        my $acc = 1e0;
        my $poison = Any;
        for self.to_list -> $x {
            if $x ~~ Missing || $x.isNaN {
                if $remove { @out.push($acc); next }
                $poison = $x unless $poison.defined && $poison ~~ Missing;
                @out.push($poison);
            } elsif $poison.defined {
                @out.push($poison);
            } else {
                $acc *= $x;
                @out.push($acc);
            }
        }
        mv(@out)
    }
    method diff(:$lag = 1) {
        my $k = count($lag);
        invalid('Lag must be a positive integer') unless $k > 0;
        return mv() if $k >= $!length;
        mv(($k ..^ $!length).map(-> $i {
            my ($a, $b) = (self.at($i), self.at($i - $k));
            $a ~~ Missing || $b ~~ Missing ?? NA !! ($a - $b)
        }))
    }
    method scale(:$center = True, :$scale = True, :$na_rm = False) {
        my $c = flag($center, 'center');
        my $s = flag($scale, 'scale');
        my $r = flag($na_rm, 'na_rm');
        my $v = self;
        $v = $v - $v.mean(:na_rm($r)) if $c;
        if $s {
            my $sd = self.sd(:na_rm($r));
            $v = $v / $sd;
        }
        $v
    }
    method zscore(:$na_rm = False) { self.scale(:center, :scale, :$na_rm) }
    method cov($other, :$na_rm = False) { covariance(self, $other, :$na_rm) }
    method cor($other, :$method = 'pearson', :$na_rm = False, :$c = 9) {
        correlation(self, $other, :$method, :$na_rm, :$c)
    }
    method pearson_correlation_coef($other, :$na_rm = False) {
        correlation(self, $other, :method('pearson'), :$na_rm)
    }
    method spearman_correlation_coef($other, :$na_rm = False) {
        correlation(self, $other, :method('spearman'), :$na_rm)
    }
    method kendall_correlation_coef($other, :$na_rm = False) {
        correlation(self, $other, :method('kendall'), :$na_rm)
    }
    method bi_correlation_coef($other, :$na_rm = False, :$c = 9) {
        correlation(self, $other, :method('bicor'), :$na_rm, :$c)
    }
    method summary(:$na_rm = False) {
        my $r = flag($na_rm, 'na_rm');
        my @all = self.to_list;
        my $na-count = @all.grep({$_ ~~ Missing || $_.isNaN}).elems;
        my $q = self.quantile([0, .25, .5, .75, 1], :na_rm($r));
        {
            n        => $!length,
            na_count => $na-count,
            min      => $q.at(0),
            q1       => $q.at(1),
            median   => $q.at(2),
            mean     => self.mean(:na_rm($r)).to_scalar,
            q3       => $q.at(3),
            max      => $q.at(4),
            sd       => self.sd(:na_rm($r)).to_scalar,
        }
    }
    method cv(:$na_rm = False, :$percent = False) { coefficient-of-variation(self, :$na_rm, :$percent) }
    method fivenum(:$na_rm = True) { fivenum-vector(self, :$na_rm) }
    method approx($other, :$tol = 1e-9 --> Bool) {
        my $t = number($tol);
        domain('Tolerance must be a finite nonnegative number') if $t ~~ Missing || $t.isNaN || $t.abs == Inf || $t < 0;
        my $y = vector($other);
        return False unless $!length == $y.length;
        for ^$!length -> $i {
            my ($u, $v) = (self.at($i), $y.at($i));
            return False if $u ~~ Missing || $v ~~ Missing || $u.isNaN || $v.isNaN;
            if $u.abs == Inf || $v.abs == Inf {
                return False unless $u == $v;
            } else {
                return False unless ($u - $v).abs <= $t;
            }
        }
        True
    }
    method chunk($size) {
        my $sz = count($size);
        invalid('Chunk size must be a positive integer') unless $sz > 0;
        return () unless $!length;
        my @chunks;
        my $i = 0;
        while $i < $!length {
            my $len = ($!length - $i) min $sz;
            @chunks.push(MathVector.new(storage => $!storage, length => $len, offset => $!offset + $i));
            $i += $len;
        }
        @chunks.List
    }
    method to-set(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @vals = $remove ?? self.to_list.grep({$_ !~~ Missing && !$_.isNaN}) !! self.to_list;
        @vals.Set
    }
    multi method Set(MathVector:D: :$na_rm = False) { self.to-set(:$na_rm) }
    method to-bag(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @vals = $remove ?? self.to_list.grep({$_ !~~ Missing && !$_.isNaN}) !! self.to_list;
        @vals.Bag
    }
    multi method Bag(MathVector:D: :$na_rm = False) { self.to-bag(:$na_rm) }
    method to-mix(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @vals = $remove ?? self.to_list.grep({$_ !~~ Missing && !$_.isNaN}) !! self.to_list;
        @vals.Mix
    }
    multi method Mix(MathVector:D: :$na_rm = False) { self.to-mix(:$na_rm) }
    method value-counts(:$na_rm = False) { self.to-bag(:$na_rm) }
    method unique(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my %seen;
        my $seen-na = False;
        my $seen-nan = False;
        my @out;
        for self.to_list -> $x {
            if $x ~~ Missing {
                next if $remove || $seen-na;
                $seen-na = True;
                @out.push(NA);
            } elsif $x.isNaN {
                next if $remove || $seen-nan;
                $seen-nan = True;
                @out.push(NaN);
            } else {
                my $key = $x == 0 ?? '0' !! $x.Str;
                next if %seen{$key}:exists;
                %seen{$key} = True;
                @out.push($x);
            }
        }
        mv(@out)
    }
    method sort(*%o) { self!ordered(False,%o) }
    method argsort(*%o) { self!ordered(True,%o) }
    method order(*%o) { self!ordered(True,%o) }
    method !ordered($indices,%o) {
        allowed(%o,<descending decreasing na_last na_rm>);
        invalid('Choose descending or decreasing') if (%o<descending>:exists) && (%o<decreasing>:exists);
        my $descending=flag(%o<descending> // %o<decreasing> // False,'descending');
        my $remove=flag(%o<na_rm> // False,'na_rm') || !(%o<na_last>:exists) || !%o<na_last>.defined;
        my @keep=(^$!length).grep({my $v=self.at($_); !$remove || ($v !~~ Missing && !$v.isNaN)});
        my $kept=mv(@keep.map({self.at($_)}));
        my ($data,$valid)=native-arrays($kept);
        my $out=allocated(int64,@keep.elems);
        invalid('Native sorting allocation failed') unless rkm_order(@keep.elems,$data,$valid,
            ((%o<na_last>:exists) && %o<na_last>.defined && !flag(%o<na_last>,'na_last') ?? -1 !! 1),
            $descending.Int,$out);
        mv((^@keep.elems).map({$indices ?? @keep[$out[$_]] !! $kept.at($out[$_])}))
    }
    method sum(*%o) { reduction(self,'sum',%o) }
    method mean(*%o) { reduction(self,'mean',%o) }
    method min(*%o) { reduction(self,'min',%o) }
    method max(*%o) { reduction(self,'max',%o) }
    method median(*%o) { reduction(self,'median',%o) }
    method var(*%o) { reduction(self,'var',%o) }
    method sd(*%o) { reduction(self,'sd',%o) }
    method logspace_sum(*%o) { reduction(self,'logspace_sum',%o) }
    method quantile($probs?, *%o) { quantile-vector(self,$probs,%o) }
    method quantiles($probs?, *%o) { quantile-vector(self,$probs,%o) }
    method IQR(*%o) { my $q=quantile-vector(self,[.25,.75],%o); $q.slice(1)-$q.slice(0) }
    method FALLBACK($name, |c) {
        my $id=find-operation($name,c.hash);
        invalid("Unknown MathVector method '$name'") unless $id.defined;
        invoke($id,self,|c)
    }
}
our sub mv(*@items) is export {
    my @values;
    sub append($item) {
        if $item ~~ MathVector { @values.append($item.to_list) }
        elsif $item ~~ Baggy { for $item.kxxv -> $nested { append($nested) } }
        elsif $item ~~ Setty { for $item.keys -> $nested { append($nested) } }
        elsif $item ~~ Mixy {
            for $item.pairs -> $p {
                invalid('Mix weights must be nonnegative integers to convert to MathVector')
                    unless $p.value >= 0 && $p.value == $p.value.Int;
                append($p.key) for ^$p.value.Int;
            }
        }
        elsif $item ~~ Positional || $item ~~ Iterable { for $item.List -> $nested { append($nested) } }
        else { @values.push(number($item)) }
    }
    append($_) for @items;
    my $n=@values.elems;
    my $data=allocated(num64,$n);
    my $valid=allocated(uint8,($n+7) div 8);
    for @values.kv -> $i,$value {
        $data[$i]=$value ~~ Missing ?? 0e0 !! $value.Num;
        $valid[$i div 8]+|=1 +< ($i%8) unless $value ~~ Missing;
    }
    MathVector.new(storage=>Storage.new(:$data,validity=>$valid),length=>$n)
}
sub vector($x) { $x ~~ MathVector ?? $x !! mv($x) }
sub native-arrays(MathVector $v) {
    my $data=allocated(num64,$v.length); my $valid=allocated(uint8,$v.length);
    for ^$v.length -> $i {
        my $x=$v.at($i); $valid[$i]=$x ~~ Missing ?? 0 !! 1;
        $data[$i]=$x ~~ Missing ?? 0e0 !! $x.Num;
    }
    ($data,$valid)
}
our sub seq(*@pos, *%o) is export {
    allowed(%o, <from to length length_out by along_with>);
    invalid('seq accepts at most two positional arguments (from, to)') if @pos.elems > 2;
    invalid('from supplied twice') if @pos.elems >= 2 && (%o<from>:exists);
    invalid('to supplied twice') if (@pos.elems == 1 || @pos.elems == 2) && (%o<to>:exists);
    my $len-spec-count = (%o<length>:exists ?? 1 !! 0) + (%o<length_out>:exists ?? 1 !! 0) + (%o<along_with>:exists ?? 1 !! 0);
    invalid('Choose only one of length, length_out or along_with') if $len-spec-count > 1;
    my $has-len = $len-spec-count == 1;
    my $has-by = %o<by>:exists;
    my $has-from = @pos.elems == 2 || (%o<from>:exists);
    my $has-to = @pos.elems >= 1 || (%o<to>:exists);
    invalid('Choose only length, length_out or by') if $has-from && $has-to && $has-len && $has-by;

    my $n-opt = (%o<length>:exists) ?? count(%o<length>)
        !! (%o<length_out>:exists) ?? count(%o<length_out>)
        !! (%o<along_with>:exists) ?? vector(%o<along_with>).length
        !! Any;

    # Pure seq() or seq(:along_with($x)) / seq(:length_out($n)) without from/to/by
    if !$has-from && !$has-to && !$has-by {
        return mv(1) unless $has-len;
        return mv() if $n-opt == 0;
        return mv((1 .. $n-opt).List);
    }

    my $raw-from = @pos.elems == 2 ?? @pos[0] !! (%o<from>:exists ?? %o<from> !! Any);
    my $raw-to   = @pos.elems == 2 ?? @pos[1] !! (@pos.elems == 1 ?? @pos[0] !! (%o<to>:exists ?? %o<to> !! Any));

    # Case: only from or only to with length_out/length/along_with (and optional by)
    if $has-len && ($has-from ^^ $has-to) {
        my $step = $has-by ?? number(%o<by>) !! 1e0;
        invalid('Invalid sequence step') if $step ~~ Missing || !$step || $step.isNaN || $step.abs == Inf;
        return mv() if $n-opt == 0;
        if $has-from {
            my $a = vector($raw-from).to_scalar;
            invalid('Sequence endpoints must be finite') if $a ~~ Missing || $a.isNaN || $a.abs == Inf;
            return mv((^$n-opt).map({ $a + $_ * $step }));
        } else {
            my $b = vector($raw-to).to_scalar;
            invalid('Sequence endpoints must be finite') if $b ~~ Missing || $b.isNaN || $b.abs == Inf;
            return mv((^$n-opt).map({ $b - ($n-opt - 1 - $_) * $step }));
        }
    }

    # Default omitted from/to to 1 (matching R's seq(5) => 1..5, seq(0) => 1,0)
    my $a = $has-from ?? vector($raw-from).to_scalar !! 1e0;
    my $b = $has-to   ?? vector($raw-to).to_scalar   !! 1e0;
    invalid('Sequence endpoints must be finite') if ($a, $b).first({$_ ~~ Missing || $_.isNaN || $_.abs == Inf}).defined;

    if $has-by {
        my $step = number(%o<by>);
        invalid('Invalid sequence step') if $step ~~ Missing || !$step || $step.isNaN ||
            $step.abs == Inf || ($b > $a && $step < 0) || ($b < $a && $step > 0);
        my $span = ($b - $a).abs == Inf ?? $b / $step - $a / $step !! ($b - $a) / $step;
        my $n = count(($span + 1e-12).floor + 1);
        return mv((^$n).map({my $x = $a + $_ * $step; $x.abs == Inf ?? (1 - $_ / $span) * $a + ($_ / $span) * $b !! $x}));
    }
    my $default-len = ($b - $a).abs;
    invalid('Sequence span overflows; specify :length or :by explicitly')
        if !$has-len && $default-len == Inf;
    my $n = $has-len ?? $n-opt !! count($default-len.Int + 1);
    return mv() if $n == 0;
    mv((^$n).map({$n == 1 ?? $a !! $_ == 0 ?? $a !! $_ == $n - 1 ?? $b !! (1 - $_ / ($n - 1)) * $a + ($_ / ($n - 1)) * $b}))
}
our sub linspace($start, $stop, $num?, :num(:$n), :$endpoint = True, :$retstep = False) is export {
    guard();
    invalid('num supplied twice') if $num.defined && $n.defined;
    my ($a, $b) = (vector($start).to_scalar, vector($stop).to_scalar);
    invalid('linspace endpoints must be finite') if ($a, $b).first({$_ ~~ Missing || $_.isNaN || $_.abs == Inf}).defined;
    my $count = count($num // $n // 50);
    my $ep = flag($endpoint, 'endpoint');
    my $rs = flag($retstep, 'retstep');
    my $div = $ep ?? ($count - 1) !! $count;
    my $step = $div > 0 ?? (($b - $a).abs == Inf ?? ($b / $div - $a / $div) !! ($b - $a) / $div) !! NaN;
    my $vec = $count == 0 ?? mv()
        !! $count == 1 ?? mv($a)
        !! mv((^$count).map(-> $i {
            $i == 0 ?? $a
            !! ($ep && $i == $count - 1) ?? $b
            !! (($b - $a).abs == Inf ?? (1 - $i / $div) * $a + ($i / $div) * $b !! $a + $i * $step)
        }));
    $rs ?? ($vec, $step) !! $vec
}
our sub lazy-seq($from, :$by = 1, :$to) is export {
    my $start = vector($from).to_scalar;
    my $step = number($by);
    invalid('Lazy sequence start must be finite') if $start ~~ Missing || $start.isNaN || $start.abs == Inf;
    invalid('Lazy sequence step must be finite and nonzero') if $step ~~ Missing || !$step || $step.isNaN || $step.abs == Inf;
    if $to.defined {
        my $end = vector($to).to_scalar;
        invalid('Lazy sequence end must be finite') if $end ~~ Missing || $end.isNaN || $end.abs == Inf;
        invalid('Lazy sequence step direction opposes target') if ($end > $start && $step < 0) || ($end < $start && $step > 0);
        return gather {
            my $i = 0;
            loop {
                my $v = $start + $i * $step;
                last if ($step > 0 ?? $v > $end + 1e-12 * $step.abs !! $v < $end - 1e-12 * $step.abs);
                take $v;
                $i++;
            }
        }
    }
    gather {
        my $i = 0;
        loop { take $start + ($i++) * $step }
    }
}

my @kinds = 'Wichmann-Hill','Marsaglia-Multicarry','Super-Duper','Mersenne-Twister',
    'Knuth-TAOCP','user-supplied','Knuth-TAOCP-2002',"L'Ecuyer-CMRG";
my @normals = 'Buggy Kinderman-Ramage','Ahrens-Dieter','Box-Muller','user-supplied','Inversion','Kinderman-Ramage';
my @lengths=4,3,3,626,102,0,102,7;
sub kind-index($name,@choices) {
    my $i=@choices.first(* eq $name,:k);
    invalid("Unknown algorithm '$name'") unless $i.defined;
    $i
}
our class RNG does RandomSource is export {
    has Pointer $!handle;
    has Int $!kind;
    has Int $!normal-kind=4;
    has Lock $!lock .= new;
    has &!uniform-user;
    has &!normal-user;
    has &!init-user;
    has &!uniform-bridge;
    has &!normal-bridge;
    has $!callback-error;
    has Int $!cleanup=1;
    submethod BUILD(:$kind, :$seed, :$normal_kind='Inversion', :&uniform, :&normal, :&init, :$handle, *%extra) {
        guard();
        allowed(%extra,[]);
        $!lock=Lock.new;
        CATCH {
            default {
                rkm_rng_free($!handle) if $!handle.defined && $!handle;
                $!handle=Pointer;
                .rethrow
            }
        }
        invalid('Raw RNG handles cannot be supplied to the public constructor')
            if $handle.defined && $handle !~~ OwnedRNGHandle;
        my $state = ($seed ~~ Positional || $seed ~~ Iterable) && $seed !~~ MathVector ?? $seed.List !! Any;
        if $state.defined {
            invalid('State must contain a header') unless $state.elems;
            my $header=number($state[0]);
            invalid('Invalid state header') if $header ~~ Missing || $header.isNaN ||
                $header.abs==Inf || $header!=$header.Int || $header < 10000 ||
                $header > 10507 || $header.Int % 100 > 7;
        }
        $!kind=kind-index($kind // ($state.defined ?? @kinds[$state[0] % 100] !! 'Mersenne-Twister'),@kinds);
        $!normal-kind=kind-index($normal_kind,@normals);
        &!uniform-user=&uniform if &uniform.defined;
        &!normal-user=&normal if &normal.defined;
        &!init-user=&init if &init.defined;
        invalid('user-supplied uniform kind requires :uniform(&callback)') if $!kind==5 && !&!uniform-user.defined;
        invalid('user-supplied normal kind requires :normal(&callback)') if $!normal-kind==3 && !&!normal-user.defined;
        $!handle=$handle.defined ?? $handle.take !! rkm_rng_new($!kind,0);
        invalid(rkm_last_error()) unless $!handle;
        # Register NativeCall callback trampolines only when user callbacks are supplied.
        &!uniform-bridge=sub (--> num64) { self!callback(False).Num } if &!uniform-user.defined;
        &!normal-bridge=sub (--> num64) { self!callback(True).Num } if &!normal-user.defined;
        rkm_rng_callbacks($!handle,
            &!uniform-bridge.defined ?? &!uniform-bridge !! Callable,
            &!normal-bridge.defined ?? &!normal-bridge !! Callable);
        unless $handle.defined {
            self.set_seed($state.defined ?? 0 !! ($seed // ((now.Int + $*PID) +& 0x7fff_ffff)));
            if $state.defined { self.state($state) }
            else { rkm_rng_normal($!handle,$!normal-kind) }
        }
    }
    submethod DESTROY() {
        if $!handle.defined && $!handle {
            my $p = $!handle;
            $!handle = Pointer;
            rkm_rng_free($p);
        }
    }
    method !callback($normal) {
        unless $!callback-error.defined {
            try {
                my $value=number($normal ?? &!normal-user() !! &!uniform-user());
                invalid($normal ?? 'Normal callback must return a finite number' !!
                    'Uniform callback must return a finite value strictly between zero and one')
                    if $value ~~ Missing || $value.isNaN || $value.abs==Inf ||
                        (!$normal && ($value <= 0 || $value >= 1));
                return $value.Num;
                CATCH { default { $!callback-error=$_ } }
            }
        }
        return 0e0 if $normal;
        $!cleanup=($!cleanup*1664525+1013904223) +& 0xffff_ffff;
        ($!cleanup+.5)/4294967296
    }
    method protected(&work) { guard(); $!lock.protect({work($!handle)}) }
    method draw(&work) {
        self.protected(-> $handle {
            my $*IN-RMATH=True;
            $!callback-error=Any;
            LEAVE $!callback-error=Any;
            my $result=work($handle);
            $!callback-error.throw if $!callback-error.defined;
            $result
        })
    }
    method kind() { @kinds[$!kind] }
    method normal_kind($name?, :&normal) {
        return @normals[$!normal-kind] unless $name.defined;
        my $code=kind-index($name,@normals);
        invalid('user-supplied normals require :normal(&callback)') if $code==3 && !&normal.defined;
        self.protected(-> $p {
            if &normal.defined {
                &!normal-user=&normal;
                &!normal-bridge //= sub (--> num64) { self!callback(True).Num };
                rkm_rng_callbacks($p,
                    &!uniform-bridge.defined ?? &!uniform-bridge !! Callable,
                    &!normal-bridge);
            }
            rkm_rng_normal($p,$code); $!normal-kind=$code;
        });
        @normals[$code]
    }
    method set_seed($seed) {
        my $s=number($seed);
        invalid('Seed must be an integer in -2147483647..2147483647') if $s ~~ Missing || $s.isNaN || $s.abs==Inf ||
            $s!=$s.Int || $s <= -2147483648 || $s > 2147483647;
        self.protected(-> $p {
            my $*IN-RMATH=True;
            &!init-user($s.Int) if $!kind==5 && &!init-user.defined;
            invalid(rkm_last_error()) unless rkm_rng_seed($p,$s.Int +& 0xffff_ffff);
        });
        self
    }
    method state($state?) {
        unsupported('User-supplied uniform state is callback-managed') if $!kind==5;
        my $n=@lengths[$!kind]; my $words=allocated(int32,$n);
        if $state.defined {
            invalid('State must be a positional sequence of integers')
                unless ($state ~~ Positional || $state ~~ Iterable) && $state !~~ MathVector;
            my @input = $state.List;
            invalid("Expected $n state words") unless @input.elems==$n;
            for @input.kv -> $i,$v {
                my $x=number($v);
                invalid('State words must be signed 32-bit integers') if $x ~~ Missing || $x.isNaN ||
                    $x.abs==Inf || $x!=$x.Int || $x < -2147483648 || $x > 2147483647;
                $words[$i]=$x.Int;
            }
            invalid('State selects user normals without a normal callback')
                if ($words[0]%10000) div 100 == 3 && !&!normal-user.defined;
        }
        self.protected(-> $p {
            invalid('Invalid RNG state or incompatible header') unless rkm_rng_state($p,$words,$n,$state.defined.Int);
            rkm_rng_state($p,$words,$n,0);
            $!normal-kind=($words[0]%10000) div 100;
        });
        (^$n).map({$words[$_]}).Array
    }
    method copy() {
        self.protected(-> $p {
            my $copy=rkm_rng_copy($p); invalid(rkm_last_error()) unless $copy;
            RNG.new(kind=>self.kind,normal_kind=>self.normal_kind,
                uniform=>&!uniform-user,normal=>&!normal-user,init=>&!init-user,
                handle=>OwnedRNGHandle.new(pointer=>$copy))
        })
    }
    method supports($feature) {
        given $feature {
            when 'streams'|'substreams' { $!kind==7 }
            when 'state' { $!kind!=5 }
            when 'checkpoint' { $!kind!=5 && $!normal-kind!=3 }
            default { False }
        }
    }
    method checkpoint($checkpoint?) {
        unsupported('Callbacks cannot be checkpointed') unless self.supports('checkpoint');
        if $checkpoint.defined {
            invalid('Invalid checkpoint fields') unless $checkpoint ~~ Associative &&
                $checkpoint<version> == 1 && ($checkpoint<state>:exists) && ($checkpoint<box_muller>:exists);
            my $cache=number($checkpoint<box_muller>);
            invalid('Checkpoint cache must be finite') if $cache ~~ Missing || $cache.isNaN || $cache.abs==Inf;
            # Validate on an independent object before changing this one.
            my $trial=self.copy; $trial.state($checkpoint<state>);
            invalid('Checkpoint cannot select callback normals') unless $trial.supports('checkpoint');
            invalid('A spare normal requires Box-Muller') if $cache!=0 && $trial.normal_kind ne 'Box-Muller';
            my $words=allocated(int32,@lengths[$!kind]);
            for $checkpoint<state>.List.kv -> $i,$word { $words[$i]=$word.Int }
            self.protected(-> $p {
                invalid('Invalid checkpoint state') unless rkm_rng_state($p,$words,@lengths[$!kind],1);
                $!normal-kind=($words[0]%10000) div 100;
                rkm_rng_cache($p,1,$cache.Num);
            });
            return self;
        }
        self.protected(-> $p {
            my $n=@lengths[$!kind]; my $words=allocated(int32,$n);
            invalid('Cannot read RNG state') unless rkm_rng_state($p,$words,$n,0);
            {version=>1,state=>(^$n).map({$words[$_]}).Array,box_muller=>rkm_rng_cache($p,0,0e0)}
        })
    }
    method next_stream() { self!jump(False) }
    method next_substream() { self!jump(True) }
    method split($n) { self.streams($n) }
    method streams($n) {
        unsupported("Use L'Ecuyer-CMRG for streams") unless $!kind==7;
        my $k = count($n);
        my @out;
        my $cursor = self.copy;
        for ^$k {
            @out.push($cursor.copy);
            $cursor.next_stream;
        }
        @out.List
    }
    method substreams($n) {
        unsupported("Use L'Ecuyer-CMRG for substreams") unless $!kind==7;
        my $k = count($n);
        my @out;
        my $cursor = self.copy;
        for ^$k {
            @out.push($cursor.copy);
            $cursor.next_substream;
        }
        @out.List
    }
    method lazy-uniform(:$min = 0, :$max = 1, :$batch = 1024) {
        lazy-draw(&runif, :$batch, :rng(self), :$min, :$max)
    }
    method lazy-normal(:$mean = 0, :$sd = 1, :$batch = 1024) {
        lazy-draw(&rnorm, :$batch, :rng(self), :$mean, :$sd)
    }
    method supply($batch-size, &draw, :$count) {
        rmath-supply($batch-size, &draw, :$count, :rng(self))
    }
    method !jump($sub) {
        unsupported("Use L'Ecuyer-CMRG for streams") unless $!kind==7;
        self.protected(-> $p {rkm_rng_jump($p,$sub.Int)}); self
    }
}
my $default-rng;
my Lock $default-lock .= new;
sub resolved-rng($explicit=Any) {
    invalid('rng must be a Math::Rmath::RNG') if $explicit.defined && $explicit !~~ RNG;
    return $explicit if $explicit.defined;
    if $*RMATH-RNG.defined {
        invalid('$*RMATH-RNG must be a Math::Rmath::RNG') unless $*RMATH-RNG ~~ RNG;
        return $*RMATH-RNG;
    }
    $default-lock.protect({ $default-rng //= RNG.new })
}
our sub set_seed($seed) is export { guard(); resolved-rng().set_seed($seed) }
our sub RNGkind($kind?, $normal?, :$normal_kind, :$sample_kind='Rejection') is export {
    guard();
    unsupported('Only Rejection sample.kind is supported') unless $sample_kind eq 'Rejection';
    invalid('Normal algorithm supplied twice') if $normal.defined && $normal_kind.defined;
    my $chosen=$normal_kind // $normal;
    if $chosen.defined {
        kind-index($chosen,@normals);
        invalid('Install user-supplied normals explicitly on an RNG object') if $chosen eq 'user-supplied';
    }
    my $old=resolved-rng();
    if $kind.defined {
        invalid('Switch away from callback normals before changing uniform kind')
            if $old.normal_kind eq 'user-supplied';
        my $next=RNG.new(:$kind,:seed(1),normal_kind=>($chosen // $old.normal_kind));
        my $pointer=$next.protected(-> $p {$p});
        my $status=$old.draw(-> $p {rkm_rng_switch($p,$pointer)});
        invalid(rkm_last_error()) unless $status;
        if $*RMATH-RNG.defined { $*RMATH-RNG=$next } else { $default-lock.protect({$default-rng=$next}) }
    } elsif $chosen.defined { $old.normal_kind($chosen) }
    resolved-rng().kind
}
our sub Random_seed($state?) is export {
    guard();
    return resolved-rng().state unless $state.defined;
    invalid('State must be an array') unless ($state ~~ Positional || $state ~~ Iterable) && $state !~~ MathVector;
    my @words = $state.List;
    invalid('State must be an array') unless @words.elems;
    my $next=RNG.new(seed=>@words);
    if $*RMATH-RNG.defined { $*RMATH-RNG=$next } else { $default-lock.protect({$default-rng=$next}) }
    $next.state
}
our sub nextRNGStream($state) is export { RNG.new(seed=>$state).next_stream.state }
our sub nextRNGSubStream($state) is export { RNG.new(seed=>$state).next_substream.state }

my @operations=specs();
sub find-operation($name,%options) {
    my $variant=%options<ncp>:exists ??
        ({chisq=>'nchisq',beta=>'nbeta',f=>'nf',t=>'nt'}{$name.substr(1)} // '') !!
        ((%options<mu>:exists) && $name.ends-with('nbinom') ?? 'nbinom_mu' !! '');
    @operations.first({ .<name> eq $name && .<variant> eq $variant },:k) //
        @operations.first({.<name> eq $name},:k)
}
sub parameter($family,$name,MathVector $v) {
    for $v.to_list -> $x {
        next if $x ~~ Missing || $x.isNaN;
        my $ok=True;
        given $name {
            when 'sd'|'sdlog'|'lambda'|'shape'|'shape1'|'shape2'|'mu' { $ok=$x >= 0 }
            when 'scale'|'rate'|'df1'|'df2' { $ok=$x > 0 }
            when 'df' { $ok=$family eq 'chisq' ?? $x >= 0 !! $x > 0 }
            when 'prob' { $ok=$x >= 0 && $x <= 1 && ($family ne 'geom'||$x > 0) }
            when 'ncp' { $ok=$family eq 't' || $x >= 0 }
            when 'size' { $ok=$x >= 0 && ($family ne 'binom'||($x.abs!=Inf && $x==$x.Int)) }
            when 'deriv' { $ok=$x.abs!=Inf && $x >= 0 && $x < 2147483648 && $x==$x.Int }
            when 'nmeans' { $ok=$x.abs!=Inf && $x >= 2 }
            when 'nranges' { $ok=$x.abs!=Inf && $x >= 1 }
        }
        if $family eq any(<hyper wilcox signrank>) && $name eq any(<m n k>) {
            $ok=$x >= 0 && $x.abs!=Inf && $x==$x.Int &&
                ($family eq 'hyper' || $x <= 2147483647);
        }
        domain("Invalid $family parameter '$name': $x") unless $ok;
    }
}
sub invoke($requested, **@args, *%options) {
    guard();
    invalid('At most one positional input is accepted') if @args.elems > 1;
    my %o=%options;
    my $name=@operations[$requested]<name>;
    my $id=find-operation($name,%o);
    my %s=@operations[$id];
    if %s<mode> eq 'r' && (%o<ncp>:exists) && $name eq any(<rbeta rf rt>) {
        return composite($name,@args,%o);
    }
    if %s<family> eq 'gamma' && (%o<rate>:exists) {
        invalid('Specify rate or scale, not both') if %o<scale>:exists;
        my $rate=vector(%o<rate>); parameter('gamma','rate',$rate);
        %o<scale>=1/$rate; %o<rate>:delete;
    }
    my $first=%s<mode> eq 'r' ?? (%s<params>.grep(* eq 'n').elems ?? 'nn' !! 'n') !! %s<params>[0];
    invalid("$first supplied twice") if @args && (%o{$first}:exists);
    %o{$first}=@args[0] if @args;
    my @controls=%s<mode> eq 'r' ?? <rng out> !! %s<mode> eq 'd' ?? <log out> !!
        %s<mode> eq any(<p q>) ?? <lower_tail log_p out> !! ('out',);
    allowed(%o,[|%s<params>, $first, |@controls]);
    my $n=%s<mode> eq 'r' ?? count(%o{$first} // invalid("Missing '$first'")) !! 0;
    %o{$first}:delete if %s<mode> eq 'r';
    my @vectors;
    for %s<params>.kv -> $j,$key {
        my $value=%o{$key}:exists ?? %o{$key} !! %s<defaults>[$j];
        invalid("Missing '$key' for $name") unless (%o{$key}:exists) || $value.defined;
        my $v=vector($value); parameter(%s<family>,$key,$v);
        if %s<family> eq 'exp' && $key eq 'rate' { $v=1/$v }
        if $key eq 'expon_scaled' { $v=mv($v.to_list.map({flag($_,'expon_scaled') ?? 2 !! 1})) }
        if %s<mode> eq 'q' && $j==0 {
            my $log=flag(%o<log_p> // False,'log_p');
            for $v.to_list -> $p {
                next if $p ~~ Missing || $p.isNaN;
                domain('Invalid quantile probability') if $p > ($log ?? 0 !! 1) || (!$log && $p < 0);
            }
        }
        @vectors.push($v);
    }
    my $empty=@vectors.first(*.length==0).defined;
    invalid('Generator parameter vectors must not be empty for positive draw counts')
        if %s<mode> eq 'r' && $n && $empty;
    $n=(@vectors.map(*.length).max // 0) if %s<mode> ne 'r';
    $n=0 if $empty;
    for @vectors -> $v { invalid('Lengths must recycle exactly') if $n && $n % $v.length }
    my @parameters=%s<mode> eq 'r' ?? @vectors.List !! @vectors.skip(1).List;
    my $parameter-empty=@parameters.first(*.length==0).defined;
    my $cross=$n || ($parameter-empty ?? 0 !! (@parameters.map(*.length).max // 0));
    for @parameters -> $v { invalid('Parameter lengths must recycle exactly') if $cross && $cross % $v.length }
    my $arity=@vectors.elems;
    # Validate cross-parameter constraints before drawing, including zero draws.
    my %index=%s<params>.kv.map(-> $i,$k { $k=>$i }).Hash;
    for ^$cross -> $i {
        if %s<family> eq 'unif' {
            my ($a,$b)=@vectors[%index<min>].at($i % @vectors[%index<min>].length),
                @vectors[%index<max>].at($i % @vectors[%index<max>].length);
            domain('Uniform bounds must be finite with min <= max') if
                $a !~~ Missing && $b !~~ Missing && !$a.isNaN && !$b.isNaN &&
                ($a.abs==Inf || $b.abs==Inf || $a > $b);
        }
        if %s<family> eq 'hyper' {
            my @p=<m n k>.map({my $v=@vectors[%index{$_}]; $v.at($i % $v.length)});
            domain('Hypergeometric k exceeds m+n') if !@p.first(* ~~ Missing).defined && @p[2] > @p[0]+@p[1];
        }
        if %s<family> eq any(<wilcox signrank>) {
            my $v=@vectors[%index<n>]; my $a=$v.at($i % $v.length);
            unless $a ~~ Missing || $a.isNaN {
                if %s<family> eq 'signrank' {
                    domain('Signrank cache n exceeds native integer safety bound')
                        if %s<mode> ne 'r' && $a > 46340;
                } else {
                    my $w=@vectors[%index<m>]; my $b=$w.at($i % $w.length);
                    unless $b ~~ Missing || $b.isNaN {
                        domain('Wilcoxon dimensions exceed native integer safety bounds')
                            if $a+$b > 2147483647 || (%s<mode> ne 'r' && $a*$b > 2147483647);
                    }
                }
            }
        }
    }
    my $out=%o<out> // (%s<mode> ne 'r' && @vectors[0].is-inplace ?? @vectors[0] !! Any);
    invalid('out must be a MathVector of the exact result length') if $out.defined &&
        ($out !~~ MathVector || $out.length!=$n);
    my $args=allocated(num64,$n*$arity);
    my @missing=False xx $n;
    for ^$n -> $i {
        for @vectors.kv -> $j,$v {
            my $x=$v.at($i % $v.length);
            @missing[$i]=True if $x ~~ Missing;
            $args[$i*$arity+$j]=$x ~~ Missing ?? NaN !! $x.Num;
        }
    }
    my $result=allocated(num64,$n);
    my $lt=flag(%o<lower_tail> // True,'lower_tail').Int;
    my $lp=flag(%o<log_p> // %o<log> // False,'log/log_p').Int;
    my $status;
    if %s<mode> eq 'r' {
        $status=resolved-rng(%o<rng>).draw(-> $p {rkm_eval($id,$n,$arity,$args,$lt,$lp,$p,$result)});
    } else {
        my $*IN-RMATH=True;
        $status=rkm_eval($id,$n,$arity,$args,$lt,$lp,Pointer,$result);
    }
    invalid(rkm_last_error() || 'Native call failed') unless $status;
    my $value=mv((^$n).map({@missing[$_] ?? NA !! $result[$_]}));
    if $out.defined { $out.set(indices=>[^$n],values=>$value); return $out }
    $value
}
sub composite($name,@args,%o) {
    my %opts=%o;
    invalid('n supplied twice') if @args && (%opts<n>:exists);
    my $n=count(@args.elems ?? @args[0] !! %opts<n>);
    my @keys=$name eq 'rt' ?? <df ncp> !! $name eq 'rf' ?? <df1 df2 ncp> !! <shape1 shape2 ncp>;
    allowed(%opts,[|@keys,'n','out','rng']);
    for @keys -> $key {
        invalid("Missing required parameter '$key'") unless %opts{$key}:exists;
        my $v=vector(%opts{$key});
        parameter($name.substr(1),$key,$v);
        invalid('Parameters must recycle exactly') if $n && (!$v.length || $n % $v.length);
        %opts{$key}=$v.copy;
    }
    my @pvecs = @keys.map({ %opts{$_} });
    my $pempty = @pvecs.first(*.length == 0).defined;
    my $cross = $n || ($pempty ?? 0 !! (@pvecs.map(*.length).max // 0));
    for @pvecs -> $v { invalid('Parameter lengths must recycle exactly') if $cross && $cross % $v.length }
    my $out=%opts<out>;
    invalid('out must match result length') if $out.defined && ($out !~~ MathVector || $out.length!=$n);
    my $rng=resolved-rng(%opts<rng>);
    my $result;
    if $name eq 'rt' {
        $result=rnorm($n,mean=>%opts<ncp>,:$rng) /
            (rchisq($n,df=>%opts<df>,:$rng)/%opts<df>).sqrt;
    } elsif $name eq 'rf' {
        my $a=rchisq($n,df=>%opts<df1>,ncp=>%opts<ncp>,:$rng)/%opts<df1>;
        $result=$a/(rchisq($n,df=>%opts<df2>,:$rng)/%opts<df2>);
    } else {
        my $a=rchisq($n,df=>2*%opts<shape1>,ncp=>%opts<ncp>,:$rng);
        $result=$a/($a+rchisq($n,df=>2*%opts<shape2>,:$rng));
    }
    $out.defined ?? $out.set(indices=>[^$n],values=>$result) !! $result
}
our sub rmultinom($n,:$size!,:$prob!,:$rng,:$out) is export {
    guard(); my $draws=count($n); my $trials=count($size);
    domain('Multinomial size exceeds the supported integer range') if $trials > 2147483647;
    my $p=vector($prob); domain('Multinomial prob must not be empty') unless $p.length;
    my @p=$p.to_list;
    domain('Multinomial probabilities must be finite and nonnegative') if @p.first({$_ ~~ Missing || $_.isNaN || $_.abs==Inf || $_ < 0}).defined;
    my $max=@p.max; domain('At least one probability must be positive') unless $max > 0;
    domain('Too many multinomial categories') if @p.elems > 2147483647;
    my $resolved=resolved-rng($rng);
    invalid('out length must equal n * categories') if $out.defined &&
        ($out !~~ MathVector || $out.length != $draws*@p.elems);
    my $probabilities=allocated(num64,@p.elems);
    $probabilities[$_]=@p[$_].Num for ^@p.elems;
    my $buffer=allocated(num64,$draws*@p.elems);
    my $status=$resolved.draw(-> $handle {
        rkm_multinom($draws,$trials,@p.elems,$probabilities,$handle,$buffer)
    });
    invalid(rkm_last_error() || 'Multinomial allocation or validation failed') unless $status;
    my $result=mv((^($draws*@p.elems)).map({$buffer[$_]}));
    $out.defined ?? $out.set(indices=>[^$result.length],values=>$result) !! $result
}
sub reduction($input,$name,%o) {
    guard(); allowed(%o,<na_rm>);
    my $v=vector($input); my @x=$v.to_list;
    my $remove=flag(%o<na_rm> // False,'na_rm');
    return mv(NA) if !$remove && @x.first(* ~~ Missing).defined;
    return mv(NaN) if !$remove && @x.first({$_ !~~ Missing && $_.isNaN}).defined;
    @x=@x.grep({$_ !~~ Missing && !$_.isNaN});
    if $name eq 'median' { return mv(NA) unless @x; return quantile-vector(mv(@x),[.5],{}) }
    if $name eq 'logspace_sum' {
        return mv(-Inf) unless @x;
        my $max=@x.max;
        return mv($max) if $max.abs==Inf;
        return mv($max+@x.map({($_-$max).exp}).sum.log);
    }
    my %op=sum=>0,mean=>1,min=>2,max=>3,var=>4,sd=>5;
    return mv(NA) if ($name eq 'var'||$name eq 'sd') && @x.elems < 2;
    my ($data,$valid)=native-arrays(mv(@x));
    mv(rkm_reduce(%op{$name},@x.elems,$data,$valid))
}
sub quantile-vector($input,$positional,%options) {
    guard(); my %o=%options; allowed(%o,<probs na_rm type>);
    invalid('probs supplied twice') if $positional.defined && (%o<probs>:exists);
    my $qtype = number(%o<type> // 7);
    unsupported('Only quantile type 7 is supported') if $qtype ~~ Missing || $qtype.isNaN || $qtype != 7;
    my @p=vector($positional // %o<probs> // [0,.25,.5,.75,1]).to_list;
    domain('Probabilities must be finite numbers in [0,1]') if @p.first({$_ ~~ Missing||$_.isNaN||$_ < 0||$_ > 1}).defined;
    my $v=vector($input);
    my @values=$v.to_list;
    my $remove=flag(%o<na_rm> // False,'na_rm');
    return mv((NA xx @p.elems)) if !$remove && @values.first(* ~~ Missing).defined;
    return mv((NaN xx @p.elems)) if !$remove && @values.first({$_ !~~ Missing && $_.isNaN}).defined;
    my $sorted=$v.sort(:na_rm);
    return mv((NA xx @p.elems)) unless $sorted.length;
    mv(@p.map(-> $p {
        my $position=($sorted.length-1)*$p;
        my $lo=$position.floor.Int; my $hi=$position.ceiling.Int;
        my ($a,$b)=($sorted.at($lo),$sorted.at($hi));
        if $lo==$hi || $a==$b { $a }
        else {
            my $fraction=$position-$lo;
            # Exact mean avoids overflow/cancellation at the median midpoint.
            $fraction==.5 ?? mv($a,$b).mean.to_scalar !! (1-$fraction)*$a+$fraction*$b
        }
    }))
}
our sub sum($v,*%o) is export { vector($v).sum(|%o) }
our sub mean($v,*%o) is export { vector($v).mean(|%o) }
our sub min($v,*%o) is export { vector($v).min(|%o) }
our sub max($v,*%o) is export { vector($v).max(|%o) }
our sub median($v,*%o) is export { vector($v).median(|%o) }
our sub var($v,*%o) is export { vector($v).var(|%o) }
our sub sd($v,*%o) is export { vector($v).sd(|%o) }
our sub logspace_sum($v,*%o) is export { vector($v).logspace_sum(|%o) }
our sub quantile($v,$probs?,*%o) is export { vector($v).quantile($probs,|%o) }
our sub quantiles($v,$probs?,*%o) is export { vector($v).quantile($probs,|%o) }
our sub IQR($v,*%o) is export { vector($v).IQR(|%o) }
our sub sort($v,*%o) { vector($v).sort(|%o) }
our sub argsort($v,*%o) is export { vector($v).argsort(|%o) }
our sub order($v,*%o) is export { vector($v).order(|%o) }
our sub select($v,&predicate) is export { vector($v).select(&predicate) }
sub pairwise-extract($a, $b, Bool $remove) {
    my ($x, $y) = (vector($a), vector($b));
    my $n = $x.length && $y.length ?? ($x.length max $y.length) !! 0;
    invalid('Lengths must recycle exactly') if $n && ($n % $x.length || $n % $y.length);
    my (@px, @py);
    my $saw-nan = False;
    for ^$n -> $i {
        my ($u, $v) = ($x.at($i % $x.length), $y.at($i % $y.length));
        if $u ~~ Missing || $v ~~ Missing {
            return ('NA', (), ()) unless $remove;
            next;
        }
        if $u.isNaN || $v.isNaN {
            $saw-nan = True unless $remove;
            next;
        }
        @px.push($u);
        @py.push($v);
    }
    return ('NaN', [], []) if $saw-nan;
    ('ok', @px.Array, @py.Array)
}
sub average-ranks(@vals) {
    my $n = @vals.elems;
    my @idx = (^$n).sort({ @vals[$^a] <=> @vals[$^b] });
    my @ranks = 0e0 xx $n;
    my $i = 0;
    while $i < $n {
        my $j = $i;
        $j++ while $j + 1 < $n && @vals[@idx[$j + 1]] == @vals[@idx[$i]];
        my $avg = ($i + $j) / 2e0 + 1e0;
        for $i .. $j -> $k { @ranks[@idx[$k]] = $avg }
        $i = $j + 1;
    }
    @ranks
}
sub pearson-from-pairs(@px, @py) {
    return mv(NA) if @px.elems < 2;
    return mv(NaN) if @px.first(*.abs == Inf).defined || @py.first(*.abs == Inf).defined;
    my $mag-x = @px.map(*.abs).max;
    my $mag-y = @py.map(*.abs).max;
    return mv(NaN) if $mag-x == 0 || $mag-y == 0;
    my $ex = rkm_exponent($mag-x.Num);
    my $ey = rkm_exponent($mag-y.Num);
    my @sx = @px.map({ rkm_scalbn($_.Num, -$ex) });
    my @sy = @py.map({ rkm_scalbn($_.Num, -$ey) });
    my $mx = mv(@sx).mean.to_scalar;
    my $my = mv(@sy).mean.to_scalar;
    my @dx = @sx.map(* - $mx);
    my @dy = @sy.map(* - $my);
    my $sx = @dx.map(*.abs).max;
    my $sy = @dy.map(*.abs).max;
    return mv(NaN) if $sx == 0 || $sy == 0;
    my @nx = @dx.map(* / $sx);
    my @ny = @dy.map(* / $sy);
    my $num = mv((^@px.elems).map({ @nx[$_] * @ny[$_] })).sum.to_scalar;
    my $den = (mv(@nx.map({ $_ * $_ })).sum.to_scalar * mv(@ny.map({ $_ * $_ })).sum.to_scalar).sqrt;
    return mv(NaN) if $den == 0 || $den.isNaN;
    my $r = $num / $den;
    $r = 1e0 if $r > 1e0;
    $r = -1e0 if $r < -1e0;
    mv($r)
}
sub kendall-from-pairs(@px, @py) {
    my $n = @px.elems;
    return mv(NA) if $n < 2;
    # Sort indices by x ascending, then y ascending for tie-aware Kendall tau-b
    my @ord = (^$n).sort({ @px[$^a] <=> @px[$^b] || @py[$^a] <=> @py[$^b] });
    my Int $n0 = ($n * ($n - 1)) div 2;
    my Int $tx = 0;
    my Int $txy = 0;
    my $i = 0;
    while $i < $n {
        my $j = $i;
        $j++ while $j + 1 < $n && @px[@ord[$j + 1]] == @px[@ord[$i]];
        my Int $m = $j - $i + 1;
        $tx += ($m * ($m - 1)) div 2 if $m > 1;
        my $p = $i;
        while $p <= $j {
            my $q = $p;
            $q++ while $q + 1 <= $j && @py[@ord[$q + 1]] == @py[@ord[$p]];
            my Int $k = $q - $p + 1;
            $txy += ($k * ($k - 1)) div 2 if $k > 1;
            $p = $q + 1;
        }
        $i = $j + 1;
    }
    # Count inversions in y (discordant pairs) via O(n log n) merge sort
    my @ys = @ord.map({ @py[$_] });
    my Int $discordant = 0;
    sub mergesort(@a) {
        my $len = @a.elems;
        return @a if $len <= 1;
        my $mid = $len div 2;
        my @left = mergesort(@a[^$mid]);
        my @right = mergesort(@a[$mid ..^ $len]);
        my @merged;
        my ($li, $ri) = (0, 0);
        my ($ll, $rl) = (@left.elems, @right.elems);
        while $li < $ll && $ri < $rl {
            if @left[$li] <= @right[$ri] {
                @merged.push(@left[$li++]);
            } else {
                $discordant += $ll - $li;
                @merged.push(@right[$ri++]);
            }
        }
        @merged.append(@left[$li ..^ $ll]) if $li < $ll;
        @merged.append(@right[$ri ..^ $rl]) if $ri < $rl;
        @merged
    }
    my @ys-sorted = mergesort(@ys);
    my Int $ty = 0;
    $i = 0;
    while $i < $n {
        my $j = $i;
        $j++ while $j + 1 < $n && @ys-sorted[$j + 1] == @ys-sorted[$i];
        my Int $m = $j - $i + 1;
        $ty += ($m * ($m - 1)) div 2 if $m > 1;
        $i = $j + 1;
    }
    my Int $den-x = $n0 - $tx;
    my Int $den-y = $n0 - $ty;
    return mv(NaN) if $den-x == 0 || $den-y == 0;
    my Int $concordant = $n0 - $tx - $ty + $txy - $discordant;
    my $tau = ($concordant - $discordant).Num / ($den-x.Num * $den-y.Num).sqrt;
    $tau = 1e0 if $tau > 1e0;
    $tau = -1e0 if $tau < -1e0;
    mv($tau)
}
sub bicor-from-pairs(@px, @py, $c-raw) {
    my $c = number($c-raw);
    domain('Biweight tuning constant c must be finite and positive')
        if $c ~~ Missing || $c.isNaN || $c.abs == Inf || $c <= 0;
    return mv(NA) if @px.elems < 2;
    return mv(NaN) if @px.first(*.abs == Inf).defined || @py.first(*.abs == Inf).defined;
    sub bicor-norm(@vals) {
        my $med = mv(@vals).median.to_scalar;
        my @dev = @vals.map(* - $med);
        my $mad = mv(@dev.map(*.abs)).median.to_scalar;
        return (False, ()) if $mad == 0 || $mad.isNaN || $mad.abs == Inf;
        my $denom = $c * $mad;
        my @wdev = @dev.map(-> $d {
            my $u = $d / $denom;
            $u.abs < 1e0 ?? ($d * (1e0 - $u * $u) ** 2) !! 0e0
        });
        my $scale = @wdev.map(*.abs).max;
        return (False, ()) if $scale == 0 || $scale.isNaN;
        my @scaled = @wdev.map(* / $scale);
        my $norm = mv(@scaled.map({ $_ * $_ })).sum.to_scalar.sqrt;
        return (False, ()) if $norm == 0 || $norm.isNaN;
        return (True, @scaled.map(* / $norm).Array)
    }
    my ($okx, $wx) = bicor-norm(@px);
    my ($oky, $wy) = bicor-norm(@py);
    return mv(NaN) unless $okx && $oky;
    my $r = mv((^@px.elems).map({ $wx[$_] * $wy[$_] })).sum.to_scalar;
    $r = 1e0 if $r > 1e0;
    $r = -1e0 if $r < -1e0;
    mv($r)
}
sub covariance($a, $b, :$na_rm = False) {
    guard();
    my $remove = flag($na_rm, 'na_rm');
    my ($status, $px, $py) = pairwise-extract($a, $b, $remove);
    return mv(NA) if $status eq 'NA';
    return mv(NaN) if $status eq 'NaN';
    my $n = $px.elems;
    return mv(NA) if $n < 2;
    return mv(NaN) if $px.first(*.abs == Inf).defined || $py.first(*.abs == Inf).defined;
    my $mag-x = $px.map(*.abs).max;
    my $mag-y = $py.map(*.abs).max;
    return mv(0e0) if $mag-x == 0 || $mag-y == 0;
    my $ex = rkm_exponent($mag-x.Num);
    my $ey = rkm_exponent($mag-y.Num);
    my @sx = $px.map({ rkm_scalbn($_.Num, -$ex) });
    my @sy = $py.map({ rkm_scalbn($_.Num, -$ey) });
    my $mx = mv(@sx).mean.to_scalar;
    my $my = mv(@sy).mean.to_scalar;
    my $sp = mv((^$n).map({ (@sx[$_] - $mx) * (@sy[$_] - $my) })).sum.to_scalar;
    mv(rkm_scalbn($sp / ($n - 1), $ex + $ey))
}
sub correlation($a, $b, :$method = 'pearson', :$na_rm = False, :$c = 9) {
    guard();
    my $remove = flag($na_rm, 'na_rm');
    my $m = $method.Str.lc;
    invalid("Unknown correlation method '$method'; choose pearson, spearman, kendall, or bicor")
        unless $m eq any(<pearson spearman kendall bicor biweight>);
    my ($status, $px, $py) = pairwise-extract($a, $b, $remove);
    return mv(NA) if $status eq 'NA';
    return mv(NaN) if $status eq 'NaN';
    given $m {
        when 'pearson'  { pearson-from-pairs($px.Array, $py.Array) }
        when 'spearman' { $px.elems < 2 ?? mv(NA) !! pearson-from-pairs(average-ranks($px.Array), average-ranks($py.Array)) }
        when 'kendall'  { kendall-from-pairs($px.Array, $py.Array) }
        when 'bicor'|'biweight' { bicor-from-pairs($px.Array, $py.Array, $c) }
    }
}
our sub dot($a, $b) is export { vector($a).dot($b) }
sub coefficient-of-variation($input, :$na_rm = False, :$percent = False) {
    guard();
    my $remove = flag($na_rm, 'na_rm');
    my $pct = flag($percent, 'percent');
    my $v = vector($input);
    my $s = $v.sd(:na_rm($remove)).to_scalar;
    return mv(NA) if $s ~~ Missing;
    return mv(NaN) if $s.isNaN;
    my $m = $v.mean(:na_rm($remove)).to_scalar;
    return mv(NA) if $m ~~ Missing;
    return mv(NaN) if $m.isNaN;
    my $val = $m == 0 ?? ($s == 0 ?? NaN !! ($s > 0 ?? Inf !! -Inf)) !! ($s / $m);
    mv($pct ?? $val * 100e0 !! $val)
}
sub fivenum-vector($input, :$na_rm = True) {
    guard();
    my $remove = flag($na_rm, 'na_rm');
    my $v = vector($input);
    my @vals = $v.to_list;
    if !$remove && @vals.first({ $_ ~~ Missing || $_.isNaN }).defined {
        return mv(NA, NA, NA, NA, NA);
    }
    my $sorted = $v.sort(:na_rm);
    my $n = $sorted.length;
    return mv(NA, NA, NA, NA, NA) unless $n;
    my $n4 = (($n + 3) div 2) / 2;
    my @d = (1e0, $n4, ($n + 1) / 2, $n + 1 - $n4, $n.Num);
    mv(@d.map(-> $di {
        my ($lo, $hi) = ($di.floor.Int - 1, $di.ceiling.Int - 1);
        my ($a, $b) = ($sorted.at($lo), $sorted.at($hi));
        $lo == $hi || $a == $b ?? $a !! mv($a, $b).mean.to_scalar
    }))
}
our sub cv($v, :$na_rm = False, :$percent = False) is export {
    coefficient-of-variation($v, :$na_rm, :$percent)
}
our sub fivenum($v, :$na_rm = True) is export {
    fivenum-vector($v, :$na_rm)
}
our sub cov($x, $y, :$na_rm = False) is export { covariance($x, $y, :$na_rm) }
our sub cor($x, $y, :$method = 'pearson', :$na_rm = False, :$c = 9) is export {
    correlation($x, $y, :$method, :$na_rm, :$c)
}
our sub pearson_correlation_coef($x, $y, :$na_rm = False) is export {
    correlation($x, $y, :method('pearson'), :$na_rm)
}
our sub spearman_correlation_coef($x, $y, :$na_rm = False) is export {
    correlation($x, $y, :method('spearman'), :$na_rm)
}
our sub kendall_correlation_coef($x, $y, :$na_rm = False) is export {
    correlation($x, $y, :method('kendall'), :$na_rm)
}
our sub bi_correlation_coef($x, $y, :$na_rm = False, :$c = 9) is export {
    correlation($x, $y, :method('bicor'), :$na_rm, :$c)
}

our class Dist does ProbabilityDistribution is export {
    has Str $.family;
    has %.params;
    submethod BUILD(:$!family!, :%!params) { }
    method !dispatch(Str $prefix, $arg, %extra) {
        my $fn = $prefix ~ $!family;
        if $fn eq 'rmultinom' {
            my %merged = |%!params, |%extra;
            return rmultinom($arg, |%merged);
        }
        my %merged = |%!params, |%extra;
        my $id = find-operation($fn, %merged);
        unsupported("Distribution '$!family' does not support '$prefix' mode") unless $id.defined;
        invoke($id, $arg, |%merged)
    }
    method d($x, *%o) { self!dispatch('d', $x, %o) }
    method p($q, *%o) { self!dispatch('p', $q, %o) }
    method q($p, *%o) { self!dispatch('q', $p, %o) }
    method r($n, *%o) { self!dispatch('r', $n, %o) }
}
my %known-families = (|@operations.grep({ .<mode> ne 's' }).map(*.<family>), 'multinom').Set;
our proto sub dist(|) is export { * }
multi sub dist(ProbabilityDistribution:D $d) { $d }
multi sub dist(Str:D $family, *%params) {
    invalid("Unknown distribution family '$family'") unless %known-families{$family}:exists;
    Dist.new(:$family, :%params)
}

our sub rmath-registry() is export {
    @operations.map({ %(
        name     => .<name>,
        c        => .<c>,
        family   => .<family>,
        mode     => .<mode>,
        variant  => .<variant>,
        params   => .<params>.Array,
        defaults => .<defaults>.Array,
    ) }).List
}
our sub rmath-spec(Str:D $name) is export {
    rmath-registry().grep({ .<name> eq $name }).List
}

multi sub trait_mod:<is>(Routine $r, :$vectorized!) is export {
    $r.wrap(sub (**@args, *%named) {
        guard();
        my &orig = nextcallee;
        invalid('Vectorized routines require at least one positional argument') unless @args.elems;
        my @vecs = @args.map({ vector($_) });
        return mv() if @vecs.first(*.length == 0).defined;
        my $n = @vecs.map(*.length).max;
        for @vecs -> $v { invalid('Lengths must recycle exactly') if $n % $v.length }
        mv((^$n).map(-> $i {
            my @vals = @vecs.map(-> $v { $v.at($i % $v.length) });
            @vals.first(* ~~ Missing).defined ?? NA !! orig(|@vals, |%named)
        }))
    });
}

our sub lazy-draw(&fn, :$batch = 1024, :$rng, *%opts) is export {
    my $b = count($batch);
    invalid('Lazy batch size must be positive') unless $b > 0;
    my $resolved = resolved-rng($rng);
    gather loop {
        my $chunk = &fn($b, :rng($resolved), |%opts);
        my $v = vector($chunk);
        for ^$v.length -> $i { take $v.at($i) }
    }
}

our sub async-simulate($n-tasks, &work, :$seed, :$rng, :$normal_kind = 'Inversion') is export {
    guard();
    my $tasks = count($n-tasks);
    invalid('Specify either :rng or :seed, not both') if $rng.defined && $seed.defined;
    my $base = $rng.defined
        ?? $rng
        !! RNG.new(kind => "L'Ecuyer-CMRG", :$normal_kind, |($seed.defined ?? %(seed => $seed) !! %()));
    unsupported("Parallel simulation requires an L'Ecuyer-CMRG RNG") unless $base.kind eq "L'Ecuyer-CMRG";
    my @streams = $base.streams($tasks);
    my $two = &work.count >= 2;
    (^$tasks).map(-> $i {
        my $worker-rng = @streams[$i];
        start { $two ?? &work($worker-rng, $i) !! &work($worker-rng) }
    }).List
}
our sub parallel-simulate($n-tasks, &work, :$seed, :$rng, :$normal_kind = 'Inversion') is export {
    await(async-simulate($n-tasks, &work, :$seed, :$rng, :$normal_kind)).List
}
our sub parallel-apply($input, &fn, :$chunks = 4) is export {
    guard();
    my $v = vector($input);
    return mv() unless $v.length;
    my $k = count($chunks);
    invalid('Chunk count must be positive') unless $k > 0;
    my $chunk-size = (($v.length + $k - 1) div $k) max 1;
    my @parts = $v.chunk($chunk-size);
    my @promises = @parts.map(-> $part { start { vector(&fn($part)) } });
    mv(await(@promises))
}
our sub rmath-supply($batch-size, &draw, :$count, :$rng) is export {
    my $b = count($batch-size);
    invalid('Supply batch size must be positive') unless $b > 0;
    my $limit = $count.defined ?? count($count) !! Any;
    my $resolved = resolved-rng($rng);
    my $two = &draw.arity == 2;
    supply {
        my $i = 0;
        loop {
            last if $limit.defined && $i >= $limit;
            emit($two ?? &draw($b, $resolved) !! &draw($b, :rng($resolved)));
            $i++;
        }
        done;
    }
}

our sub include_dir() is export {
    my $installed=try %?RESOURCES<include/rmath-raku.h>.IO;
    invalid('Installed native header is missing') unless $installed ~~ IO::Path && $installed.f;
    return $installed.parent.absolute if $installed.basename eq 'rmath-raku.h';
    # Installed resources may have hashed filenames. Materialize the canonical
    # include name rather than returning an unusable directory of hashes.
    state Lock $header-lock .= new;
    $header-lock.protect({
        my $cache=(%*ENV<XDG_CACHE_HOME> // $*HOME.add('.cache').Str).IO
            .add('math-rmath').add('abi-1');
        $cache.mkdir;
        my $target=$cache.add('rmath-raku.h');
        my $contents=$installed.slurp;
        unless $target.f && $target.slurp eq $contents {
            my $temporary=$cache.add("rmath-raku-{$*PID}.tmp");
            $temporary.spurt($contents);
            $temporary.rename($target);
        }
        $cache.absolute
    })
}

sub binary($a,$b,$operator) {
    guard();
    my ($x,$y)=(vector($a),vector($b));
    my $n=$x.length && $y.length ?? ($x.length max $y.length) !! 0;
    invalid('Lengths must recycle exactly') if $n && ($n%$x.length || $n%$y.length);
    my $result=mv((^$n).map(-> $i {
        my ($u,$v)=($x.at($i%$x.length),$y.at($i%$y.length));
        my $unknown=($u ~~ Missing||$v ~~ Missing);
        if $operator eq '&' || $operator eq '|' {
            my $uu=$u ~~ Missing || $u.isNaN; my $vv=$v ~~ Missing || $v.isNaN;
            if $operator eq '&' { (!$uu && !$u)||(!$vv && !$v) ?? 0 !! $uu||$vv ?? NA !! 1 }
            else { (!$uu && $u)||(!$vv && $v) ?? 1 !! $uu||$vv ?? NA !! 0 }
        } elsif $unknown { NA }
        elsif $operator eq any(<lt le gt ge eq ne>) && ($u.isNaN||$v.isNaN) { NA }
        else {
            given $operator {
                when '+' {$u+$v}; when '-' {$u-$v}; when '*' {$u*$v};
                when '/' {$u/$v}; when '**' {rkm_power($u.Num,$v.Num)};
                when '%' {rkm_remainder($u.Num,$v.Num)};
                when 'lt' {($u < $v).Int}; when 'le' {($u <= $v).Int};
                when 'gt' {($u > $v).Int}; when 'ge' {($u >= $v).Int};
                when 'eq' {($u==$v).Int}; when 'ne' {($u!=$v).Int};
            }
        }
    }));
    if $x.is-inplace {
        invalid('Inplace target length must equal the result length') unless $x.length == $n;
        return $x.set(indices=>[^$n],values=>$result);
    }
    $result
}
# BEGIN GENERATED OPERATORS
multi sub infix:«+»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'+') }
multi sub infix:«+»(MathVector:D $a, Any $b) is export { binary($a,$b,'+') }
multi sub infix:«+»(Any $a, MathVector:D $b) is export { binary($a,$b,'+') }
multi sub infix:«-»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'-') }
multi sub infix:«-»(MathVector:D $a, Any $b) is export { binary($a,$b,'-') }
multi sub infix:«-»(Any $a, MathVector:D $b) is export { binary($a,$b,'-') }
multi sub infix:«*»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'*') }
multi sub infix:«*»(MathVector:D $a, Any $b) is export { binary($a,$b,'*') }
multi sub infix:«*»(Any $a, MathVector:D $b) is export { binary($a,$b,'*') }
multi sub infix:«/»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'/') }
multi sub infix:«/»(MathVector:D $a, Any $b) is export { binary($a,$b,'/') }
multi sub infix:«/»(Any $a, MathVector:D $b) is export { binary($a,$b,'/') }
multi sub infix:«**»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'**') }
multi sub infix:«**»(MathVector:D $a, Any $b) is export { binary($a,$b,'**') }
multi sub infix:«**»(Any $a, MathVector:D $b) is export { binary($a,$b,'**') }
multi sub infix:«%»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'%') }
multi sub infix:«%»(MathVector:D $a, Any $b) is export { binary($a,$b,'%') }
multi sub infix:«%»(Any $a, MathVector:D $b) is export { binary($a,$b,'%') }
multi sub infix:«<»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'lt') }
multi sub infix:«<»(MathVector:D $a, Any $b) is export { binary($a,$b,'lt') }
multi sub infix:«<»(Any $a, MathVector:D $b) is export { binary($a,$b,'lt') }
multi sub infix:«<=»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'le') }
multi sub infix:«<=»(MathVector:D $a, Any $b) is export { binary($a,$b,'le') }
multi sub infix:«<=»(Any $a, MathVector:D $b) is export { binary($a,$b,'le') }
multi sub infix:«>»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'gt') }
multi sub infix:«>»(MathVector:D $a, Any $b) is export { binary($a,$b,'gt') }
multi sub infix:«>»(Any $a, MathVector:D $b) is export { binary($a,$b,'gt') }
multi sub infix:«>=»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'ge') }
multi sub infix:«>=»(MathVector:D $a, Any $b) is export { binary($a,$b,'ge') }
multi sub infix:«>=»(Any $a, MathVector:D $b) is export { binary($a,$b,'ge') }
multi sub infix:«==»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'eq') }
multi sub infix:«==»(MathVector:D $a, Any $b) is export { binary($a,$b,'eq') }
multi sub infix:«==»(Any $a, MathVector:D $b) is export { binary($a,$b,'eq') }
multi sub infix:«!=»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'ne') }
multi sub infix:«!=»(MathVector:D $a, Any $b) is export { binary($a,$b,'ne') }
multi sub infix:«!=»(Any $a, MathVector:D $b) is export { binary($a,$b,'ne') }
multi sub infix:«+&»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'&') }
multi sub infix:«+&»(MathVector:D $a, Any $b) is export { binary($a,$b,'&') }
multi sub infix:«+&»(Any $a, MathVector:D $b) is export { binary($a,$b,'&') }
multi sub infix:«+|»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'|') }
multi sub infix:«+|»(MathVector:D $a, Any $b) is export { binary($a,$b,'|') }
multi sub infix:«+|»(Any $a, MathVector:D $b) is export { binary($a,$b,'|') }
multi sub prefix:<->(MathVector:D $v) is export { binary($v,-1,'*') }
# END GENERATED OPERATORS
multi sub infix:<⋅>(MathVector:D $a, MathVector:D $b) is export { $a.dot($b) }
multi sub infix:<⋅>(MathVector:D $a, Any $b) is export { $a.dot($b) }
multi sub infix:<⋅>(Any $a, MathVector:D $b) is export { vector($a).dot($b) }
multi sub infix:<≈>(MathVector:D $a, MathVector:D $b) is export { $a.approx($b) }
multi sub infix:<≈>(MathVector:D $a, Any $b) is export { $a.approx($b) }
multi sub infix:<≈>(Any $a, MathVector:D $b) is export { vector($a).approx($b) }
multi sub prefix:<¬>(MathVector:D $v) is export { $v.not }
# BEGIN GENERATED FUNCTIONS
our sub dnorm(|c) is export { invoke(0, |c) }
our sub pnorm(|c) is export { invoke(1, |c) }
our sub qnorm(|c) is export { invoke(2, |c) }
our sub rnorm(|c) is export { invoke(3, |c) }
our sub dunif(|c) is export { invoke(4, |c) }
our sub punif(|c) is export { invoke(5, |c) }
our sub qunif(|c) is export { invoke(6, |c) }
our sub runif(|c) is export { invoke(7, |c) }
our sub dgamma(|c) is export { invoke(8, |c) }
our sub pgamma(|c) is export { invoke(9, |c) }
our sub qgamma(|c) is export { invoke(10, |c) }
our sub rgamma(|c) is export { invoke(11, |c) }
our sub dbeta(|c) is export { invoke(12, |c) }
our sub pbeta(|c) is export { invoke(13, |c) }
our sub qbeta(|c) is export { invoke(14, |c) }
our sub rbeta(|c) is export { invoke(15, |c) }
our sub dlnorm(|c) is export { invoke(16, |c) }
our sub plnorm(|c) is export { invoke(17, |c) }
our sub qlnorm(|c) is export { invoke(18, |c) }
our sub rlnorm(|c) is export { invoke(19, |c) }
our sub dchisq(|c) is export { invoke(20, |c) }
our sub pchisq(|c) is export { invoke(21, |c) }
our sub qchisq(|c) is export { invoke(22, |c) }
our sub rchisq(|c) is export { invoke(23, |c) }
our sub df(|c) is export { invoke(24, |c) }
our sub pf(|c) is export { invoke(25, |c) }
our sub qf(|c) is export { invoke(26, |c) }
our sub rf(|c) is export { invoke(27, |c) }
our sub dt(|c) is export { invoke(28, |c) }
our sub pt(|c) is export { invoke(29, |c) }
our sub qt(|c) is export { invoke(30, |c) }
our sub rt(|c) is export { invoke(31, |c) }
our sub dbinom(|c) is export { invoke(32, |c) }
our sub pbinom(|c) is export { invoke(33, |c) }
our sub qbinom(|c) is export { invoke(34, |c) }
our sub rbinom(|c) is export { invoke(35, |c) }
our sub dcauchy(|c) is export { invoke(36, |c) }
our sub pcauchy(|c) is export { invoke(37, |c) }
our sub qcauchy(|c) is export { invoke(38, |c) }
our sub rcauchy(|c) is export { invoke(39, |c) }
our sub dexp(|c) is export { invoke(40, |c) }
our sub pexp(|c) is export { invoke(41, |c) }
our sub qexp(|c) is export { invoke(42, |c) }
our sub rexp(|c) is export { invoke(43, |c) }
our sub dgeom(|c) is export { invoke(44, |c) }
our sub pgeom(|c) is export { invoke(45, |c) }
our sub qgeom(|c) is export { invoke(46, |c) }
our sub rgeom(|c) is export { invoke(47, |c) }
our sub dhyper(|c) is export { invoke(48, |c) }
our sub phyper(|c) is export { invoke(49, |c) }
our sub qhyper(|c) is export { invoke(50, |c) }
our sub rhyper(|c) is export { invoke(51, |c) }
our sub dnbinom(|c) is export { invoke(52, |c) }
our sub pnbinom(|c) is export { invoke(53, |c) }
our sub qnbinom(|c) is export { invoke(54, |c) }
our sub rnbinom(|c) is export { invoke(55, |c) }
our sub dpois(|c) is export { invoke(56, |c) }
our sub ppois(|c) is export { invoke(57, |c) }
our sub qpois(|c) is export { invoke(58, |c) }
our sub rpois(|c) is export { invoke(59, |c) }
our sub dweibull(|c) is export { invoke(60, |c) }
our sub pweibull(|c) is export { invoke(61, |c) }
our sub qweibull(|c) is export { invoke(62, |c) }
our sub rweibull(|c) is export { invoke(63, |c) }
our sub dlogis(|c) is export { invoke(64, |c) }
our sub plogis(|c) is export { invoke(65, |c) }
our sub qlogis(|c) is export { invoke(66, |c) }
our sub rlogis(|c) is export { invoke(67, |c) }
our sub dwilcox(|c) is export { invoke(68, |c) }
our sub pwilcox(|c) is export { invoke(69, |c) }
our sub qwilcox(|c) is export { invoke(70, |c) }
our sub rwilcox(|c) is export { invoke(71, |c) }
our sub dsignrank(|c) is export { invoke(72, |c) }
our sub psignrank(|c) is export { invoke(73, |c) }
our sub qsignrank(|c) is export { invoke(74, |c) }
our sub rsignrank(|c) is export { invoke(75, |c) }
our sub ptukey(|c) is export { invoke(93, |c) }
our sub qtukey(|c) is export { invoke(94, |c) }
our sub gamma(|c) is export { invoke(95, |c) }
our sub lgamma(|c) is export { invoke(96, |c) }
our sub digamma(|c) is export { invoke(97, |c) }
our sub trigamma(|c) is export { invoke(98, |c) }
our sub psigamma(|c) is export { invoke(99, |c) }
our sub beta(|c) is export { invoke(100, |c) }
our sub lbeta(|c) is export { invoke(101, |c) }
our sub choose(|c) is export { invoke(102, |c) }
our sub lchoose(|c) is export { invoke(103, |c) }
our sub besselI(|c) is export { invoke(104, |c) }
our sub besselJ(|c) is export { invoke(105, |c) }
our sub besselK(|c) is export { invoke(106, |c) }
our sub besselY(|c) is export { invoke(107, |c) }
our sub round(|c) is export { invoke(108, |c) }
our sub signif(|c) is export { invoke(109, |c) }
our sub trunc(|c) is export { invoke(110, |c) }
our sub sign(|c) is export { invoke(111, |c) }
our sub sinpi(|c) is export { invoke(112, |c) }
our sub cospi(|c) is export { invoke(113, |c) }
our sub tanpi(|c) is export { invoke(114, |c) }
our sub log1pmx(|c) is export { invoke(115, |c) }
our sub log1pexp(|c) is export { invoke(116, |c) }
our sub log1mexp(|c) is export { invoke(117, |c) }
our sub lgamma1p(|c) is export { invoke(118, |c) }
our sub logspace_add(|c) is export { invoke(119, |c) }
our sub logspace_sub(|c) is export { invoke(120, |c) }
our sub pow1p(|c) is export { invoke(121, |c) }
our sub abs(|c) is export(:math) { invoke(122, |c) }
our sub sqrt(|c) is export(:math) { invoke(123, |c) }
our sub exp(|c) is export(:math) { invoke(124, |c) }
our sub log(|c) is export(:math) { invoke(125, |c) }
our sub log1p(|c) is export { invoke(126, |c) }
our sub expm1(|c) is export { invoke(127, |c) }
our sub floor(|c) is export { invoke(128, |c) }
our sub ceiling(|c) is export { invoke(129, |c) }
# END GENERATED FUNCTIONS
