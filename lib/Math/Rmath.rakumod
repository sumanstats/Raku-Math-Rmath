use v6.d;
# Author: Dr Suman Khanal
use NativeCall;
use nqp;
use Math::Rmath::Native;
use Math::Rmath::Registry;
unit module Math::Rmath;

=begin pod
=TITLE Math::Rmath
=SUBTITLE R's standalone Mathlib for Raku, through NativeCall

=begin SYNOPSIS
=begin code :lang<raku>
use Math::Rmath;

set_seed(123);
my $x = rnorm(5, :mean(2), :sd(0.5));   # same numbers as R
say $x.mean;                            # reductions return vectors
say $x.pnorm(:mean(2), :sd(0.5));       # methods call the same functions
say qbinom(0.5, :size(10), :prob(0.3));
=end code
=end SYNOPSIS

=head1 Constants

=item C<NA>: R's missing value. Undefined Raku values also import as NA.
=item C<true>, C<false>: R-style aliases of C<True> and C<False>.
=item C<Math::Rmath::VERSION>: the distribution version; keep it equal to META6.json and CMakeLists.txt.

=head1 Concepts

=defn MathVector
The vector type returned by every numerical function. It stores doubles and a validity bitmap, so that NA and NaN stay distinct.

=defn Recycling
Shorter inputs repeat to the length of the longest; the longer length must be an exact multiple of the shorter.

=defn Distribution prefixes
d density, p cumulative probability, q quantile, r random draws.

=defn RNG
An owned random stream. Functions use :rng, else $*RMATH-RNG, else a process default.

=head1 Contributor guide

=head2 Layers

=item C<lib/Math/Rmath.rakumod>: the public API (this file)
=item C<lib/Math/Rmath/Native.rakumod>: C signatures of the bridge
=item C<lib/Math/Rmath/Registry.rakumod>: one metadata record per native operation
=item C<native/bridge.c>: locking, RNG state, vector loops, reductions, ordering
=item C<vendor/R>: unmodified R sources

=head2 The path of a call

=item1 A generated wrapper such as C<dnorm> passes its registry index to C<invoke>.
=item1 C<invoke> validates and recycles the inputs into a flat argument matrix.
=item1 C<rkm_eval> takes the native lock and calls the R kernel once per row.
=item1 The results are copied into a new MathVector (or the C<:out> target).

=head2 Rules that keep the module safe

=item Never let a Raku exception unwind through C. Store it and rethrow afterwards.
=item Never pass a new closure to C as a callback: MoarVM keeps it forever.
=item Only C<rkm_rng_free> frees an RNG handle, and only its owner calls it.
=item Never divide two Nums with C</> where zero is a legal divisor: Raku returns a Failure that would silently become NA.
=item Pass large lists to C<mv> as one argument, never slipped, to keep the call stack small.

=head2 Adding a function

Keep the order of records in C<Registry.rakumod>, the opcodes in C<native/dispatch.inc> and the indexes passed to C<invoke> identical.
A new native operation needs a registry record, a dispatch case, a wrapper with a C<#|> comment, and entries in C<USAGE.md> and C<API.md>.
Then run C<raku tools/build.raku> and C<raku tools/test.raku>. See C<CONTRIBUTION.md> for the full checklist.

=end pod

# Distribution version. Keep equal to META6.json and CMakeLists.txt.
our constant VERSION = '0.83';
#| Base exception for every error this module raises deliberately: bad arguments, bad lengths, unknown names and native failures. Read .message.
our class X::Rmath::InvalidArgument is Exception is export {
    has Str $.message;
}
#| A numeric argument lies outside the mathematical domain, for example a negative standard deviation or a probability above one.
our class X::Rmath::Domain is X::Rmath::InvalidArgument is export { }
#| The request is well formed but not offered, for example stream jumps on a non-CMRG generator.
our class X::Rmath::Unsupported is X::Rmath::InvalidArgument is export { }
#| Throw X::Rmath::InvalidArgument with $message.
sub invalid(Str $message) { X::Rmath::InvalidArgument.new(:$message).throw }
#| Throw X::Rmath::Domain with $message.
sub domain(Str $message) { X::Rmath::Domain.new(:$message).throw }
#| Throw X::Rmath::Unsupported with $message.
sub unsupported(Str $message) { X::Rmath::Unsupported.new(:$message).throw }
INIT { invalid('Incompatible Math::Rmath native ABI; rebuild the resource library')
    unless rkm_abi_version()==1 }
#| The type of R's missing value. Its single instance is NA. NA differs from NaN: NA means "not observed" and is stored in a validity bitmap, while NaN is an ordinary double.
class Missing { method Str { 'NA' }; method gist { 'NA' } }
# R's missing value. Undefined Raku values also import as NA.
our constant NA is export = Missing.new;
# R-style alias of True.
our constant true is export = True;
# R-style alias of False.
our constant false is export = False;
our $*RMATH-RNG is export;
my $*IN-RMATH = False;
#| Refuse to re-enter Mathlib from inside an RNG callback. The native lock is not reentrant, so re-entry would corrupt shared state.
sub guard() { invalid('Reentrant math/RNG operations inside RNG callbacks are unsupported') if $*IN-RMATH }
#| Coerce one input to a Num or NA. Undefined values become NA; numeric strings are parsed; anything else is rejected.
sub number($x) {
    return NA if !$x.defined || $x ~~ Missing;
    my $n = $x ~~ Str ?? val($x) !! $x;
    invalid("Expected a numeric value, got {$x.^name}") unless $n ~~ Real;
    $n.Num
}
#| Validate a length or draw count: a finite, nonnegative integer no larger than 2**53-1.
sub count($x) {
    my $n = number($x);
    invalid('Count must be a finite nonnegative integer') if $n ~~ Missing ||
        $n.isNaN || $n.abs == Inf || $n < 0 || $n > 9007199254740991 || $n != $n.Int;
    $n.Int
}
#| Validate a logical option (True, False, 0 or 1) and return it as Bool. $name appears in the error.
sub flag($x,$name) {
    invalid("$name must be True/False or 0/1") unless $x ~~ Real && ($x == 0 || $x == 1);
    $x.Bool
}
#| Reject any named option that is not listed in $names, so that typing errors never pass silently.
sub allowed(%o,$names) {
    my @names=$names ~~ Positional ?? $names.List !! ($names,);
    for %o.keys -> $key { invalid("Unknown option '$key'") unless $key eq any(@names) }
}
#| Return a zero-filled CArray of type T holding at least one element (native code must never receive an unallocated array). MoarVM owns and frees the memory.
sub allocated(::T,$n) {
    my $array=CArray[T].new;
    $array[($n max 1)-1]=0;
    $array
}

#| Shared backing memory of a vector: binary64 data plus a validity bitmap (bit set means "not NA"). Views returned by slice and chunk point at the same Storage.
class Storage {
    has CArray[num64] $.data;
    has CArray[uint8] $.validity;
}
#| Transfers ownership of a native RNG handle into the RNG constructor. Whoever holds the pointer last frees it, exactly once.
class OwnedRNGHandle {
    has Pointer $!pointer;
    #| Store the pointer to be owned.
    submethod BUILD(:$!pointer!) { }
    #| Give up ownership: return the pointer and forget it.
    method take(--> Pointer) {
        my $p = $!pointer;
        $!pointer = Pointer;
        $p
    }
    #| Free the native handle if ownership was never taken.
    submethod DESTROY() {
        if $!pointer.defined && $!pointer {
            my $p = $!pointer;
            $!pointer = Pointer;
            rkm_rng_free($p);
        }
    }
}
#| Interface of a numeric vector with missing values. Implemented by MathVector.
our role VectorLike is export {
    #| Number of elements.
    method length(--> Int) { ... }
    #| Element at a zero-based index.
    method at($index) { ... }
    #| All elements as a List.
    method to_list() { ... }
    #| Sum.
    method sum(*%o) { ... }
    #| Arithmetic mean.
    method mean(*%o) { ... }
    #| Sample variance.
    method var(*%o) { ... }
    #| Sample standard deviation.
    method sd(*%o) { ... }
    #| Sample quantiles.
    method quantile($probs?, *%o) { ... }
    #| Borrowed native buffer description.
    method as_native() { ... }
}
#| Interface of a random number stream. Implemented by RNG.
our role RandomSource is export {
    #| Name of the uniform generator.
    method kind() { ... }
    #| Get or set the normal-variate algorithm.
    method normal_kind($name?, :&normal) { ... }
    #| Reseed the stream.
    method set_seed($seed) { ... }
    #| Get or set the integer state.
    method state($state?) { ... }
    #| Independent copy of the stream.
    method copy() { ... }
    #| Whether a feature is available.
    method supports($feature) { ... }
    #| Save or restore the full stream position.
    method checkpoint($checkpoint?) { ... }
    #| Run native work against this stream under its lock.
    method draw(&work) { ... }
}
#| Interface of a distribution with fixed parameters: density, probability, quantile and random draws.
our role ProbabilityDistribution is export {
    #| Family name such as norm.
    method family() { ... }
    #| Parameters fixed at construction.
    method params() { ... }
    #| Density or probability mass at $x. Accepts :log.
    method d($x, *%o) { ... }
    #| Cumulative probability at $q. Accepts :lower_tail and :log_p.
    method p($q, *%o) { ... }
    #| Quantile for probability $p. Accepts :lower_tail and :log_p.
    method q($p, *%o) { ... }
    #| $n random draws. Accepts :rng.
    method r($n, *%o) { ... }
    #| $n random draws (one by default). Same as r.
    method sample($n = 1, *%o) { self.r($n, |%o) }
    #| Infinite lazy Seq of draws, fetched $batch at a time from $rng (or the resolved default stream).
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
#| Iterator that lets a MathVector work in for loops and other iterable contexts.
my class MathVectorIterator does Iterator {
    has $!vec;
    has Int $!pos = 0;
    #| Remember the vector being iterated.
    submethod BUILD(:$!vec!) { }
    #| Next element, or IterationEnd.
    method pull-one() {
        return IterationEnd if $!pos >= $!vec.length;
        $!vec.at($!pos++)
    }
}
#|{
The numeric vector every function returns: binary64 values with R-style NA, zero-based indexing and element-wise arithmetic with exact recycling (the longer length must be a multiple of the shorter).
It does Positional and Iterable. Its truth value is deliberately an error.
Contributor note: build vectors with mv; the raw constructor is internal.
}
our class MathVector does VectorLike does Positional does Iterable is export {
    has Storage $!storage;
    has Int $!offset=0;
    has Int $.length;
    has Bool $!inplace=False;
    #| Internal constructor over existing storage; $offset makes a view.
    submethod BUILD(:$storage!, :$!length!, :$offset=0) { $!storage=$storage; $!offset=$offset }
    #| Number of elements (Raku protocol; same as length).
    method elems(--> Int) { $!length }
    #| Last index, length - 1.
    method end(--> Int) { $!length - 1 }
    #| Implements $v[$i].
    method AT-POS(Int $index) { self.at($index) }
    #| Implements $v[$i]:exists for nonnegative indexes.
    method EXISTS-POS(Int $index) { 0 <= $index < $!length }
    #| Implements the Iterable role.
    method iterator() { MathVectorIterator.new(vec => self) }
    #| Elements as a List.
    method list() { self.to_list }
    #| Elements as a lazy Seq.
    method Seq() { Seq.new(self.iterator) }
    #| Elements flattened into the surrounding list.
    method Slip() { self.to_list.Slip }
    #| Build a vector from any mix of values and collections; same as mv.
    method from(*@items) { mv(@items) }
    #| Vector of $n zeros.
    method zeros($n) { mv((0 xx count($n))) }
    #| Independent copy with its own storage and the in-place flag cleared.
    method copy() { mv(self.to_list) }
    #| Element at a zero-based index. Negative numbers and *-1 count from the end. Returns NA for missing values and throws when out of range.
    method at($index) {
        my $i=self!index($index)+$!offset;
        ($!storage.validity[$i div 8] +& (1 +< ($i % 8))) ?? $!storage.data[$i] !! NA
    }
    #| Resolve and bounds-check one index.
    method !index($index) {
        my $resolved = $index ~~ WhateverCode ?? $index($!length) !! $index;
        my $x=number($resolved);
        invalid('Index must be a finite integer') if $x ~~ Missing || $x.isNaN || $x.abs==Inf || $x!=$x.Int;
        my $i=$x.Int; $i+=$!length if $i < 0;
        invalid("Index $index out of bounds for length $!length") if $i < 0 || $i >= $!length;
        $i
    }
    #| Write one element and its validity bit, honouring the view offset.
    method !write(Int $index,$value) {
        my $i=$!offset+$index;
        my $mask=1 +< ($i % 8);
        my $byte=$!storage.validity[$i div 8];
        $!storage.validity[$i div 8]=$value ~~ Missing ?? ($byte +& (255 +^ $mask)) !! ($byte +| $mask);
        $!storage.data[$i]=$value ~~ Missing ?? 0e0 !! $value.Num;
    }
    #| All elements as a List of Num and NA.
    method to_list() { (^$!length).map({self.at($_)}).List }
    #| All elements as a new Array.
    method to_arrayref() { self.to_list.Array }
    #| The single element of a length-one vector; throws otherwise.
    method to_scalar() {
        invalid('to_scalar requires exactly one element') unless $!length==1;
        self.at(0)
    }
    #| Numeric coercion of a length-one vector; NA becomes NaN.
    method Numeric() {
        my $v=self.to_scalar;
        $v ~~ Missing ?? NaN !! $v
    }
    #| Always throws: the truth of a whole vector is ambiguous.
    method Bool() { invalid('Whole-vector truth is ambiguous; use an explicit reduction or at()') }
    #| Short form showing at most twelve elements.
    method gist() {
        'MathVector(' ~ (^($!length min 12)).map({self.at($_).Str}).join(', ') ~
            ($!length > 12 ?? ', ...' !! '') ~ ')'
    }
    #| Same as gist.
    method Str() { self.gist }
    #| Mark the vector so that element-wise operations and d/p/q functions applied to it overwrite it. Returns self.
    method inplace() { $!inplace=True; self }
    #| Clear the in-place mark. Returns self.
    method not_inplace() { $!inplace=False; self }
    #| Whether the vector is marked in-place.
    method is-inplace() { $!inplace }
    #| Hash describing the underlying buffers (pointers, length, bit offset). The pointers are borrowed: they stay valid only while the returned owner is alive.
    method as_native() {
        {
            abi_version=>1,dtype=>'double',length=>$!length,
            data_ptr=>Pointer.new(nativecast(Pointer,$!storage.data).Int+8*$!offset),
            validity_ptr=>Pointer.new(nativecast(Pointer,$!storage.validity).Int+$!offset div 8),
            validity_bit_offset=>$!offset%8,owner=>self
        }
    }
    #| Expand index specifications (numbers, Ranges, "start:end:step" strings, collections) into a flat list of positions.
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
    #| Select elements. A single contiguous Range or string returns a view that shares storage with the original; anything else returns a copy.
    method slice(**@indices) {
        my @i=self!indices(@indices);
        if @indices.elems==1 && (@indices[0] ~~ Str || @indices[0] ~~ Range) && @i.elems &&
            (@i.elems==1 || [&&] (^(@i.elems-1)).map({@i[$_+1]==@i[$_]+1})) {
            return MathVector.new(storage=>$!storage,length=>@i.elems,offset=>$!offset+@i[0]);
        }
        mv(@i.map({self.at($_)}))
    }
    #| Assign $values, recycled exactly, at $indices. Writes are visible through shared views. Returns self.
    method set(:$indices!, :$values!) {
        my @index=self!indices([$indices]);
        my @value=vector($values).to_list;
        invalid('Assignment values must recycle exactly') if @index && (!@value || @index.elems % @value.elems);
        for @index.kv -> $j,$i { self!write($i,@value[$j % @value.elems]) }
        self
    }
    #| Mask with 1 where an element is NA or NaN.
    method is_na() { mv(self.to_list.map({$_ ~~ Missing || $_.isNaN ?? 1 !! 0})) }
    #| Mask with 1 where an element is NaN (NA excluded).
    method is_nan() { mv(self.to_list.map({$_ !~~ Missing && $_.isNaN ?? 1 !! 0})) }
    #| Logical negation: 1 for zero, 0 for nonzero, NA for NA or NaN.
    method not() {
        mv(self.to_list.map(-> $x { $x ~~ Missing || $x.isNaN ?? NA !! ($x ?? 0 !! 1) }))
    }
    #| Keep the elements whose mask entry is true. The mask is recycled; an NA or NaN entry yields NA.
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
    #| Keep the elements for which &predicate returns true. A two-argument predicate also receives the index.
    method select(&predicate) {
        my $two = &predicate.count >= 2;
        mv(self.to_list.kv.map(-> $i,$x { ($two ?? predicate($x,$i) !! predicate($x)) ?? $x !! Slip.new }))
    }
    #| Apply &transform to each element (optionally with its index) and collect the results.
    method select_map(&transform) {
        my $two = &transform.count >= 2;
        mv(self.to_list.kv.map(-> $i,$x { $two ?? transform($x,$i) !! transform($x) }))
    }
    #| Remove NA and NaN.
    method drop_na() {
        mv(self.to_list.grep({$_ !~~ Missing && !$_.isNaN}))
    }
    #| Replace NA and NaN with $value.
    method fill_na($value) {
        my $fill = vector($value).to_scalar;
        mv(self.to_list.map({$_ ~~ Missing || $_.isNaN ?? $fill !! $_}))
    }
    #| Correctly rounded inner product with $other. Never modifies the receiver, even when it is marked in-place.
    method dot($other) {
        my $y = vector($other);
        # Copy first: a reduction must never write into an in-place receiver.
        # Multiplying also validates recycling and applies the missing-value rules.
        my $products = self.copy * $y;
        my @x = self.to_list;
        my @y = $y.to_list;
        return $products.sum unless $products.length &&
            all-finite(@x) && all-finite(@y);
        mv(exact-dot(@x, @y))
    }
    #| p-norm (default 2; Inf gives the maximum absolute value), scaled to avoid overflow.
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
        # rkm_power, because Raku's ** throws on underflow.
        my $scaled-terms = @abs.map({ rkm_power(($_ / $max).Num, $pv) });
        my $scaled = mv($scaled-terms.List).sum.to_scalar;
        mv($max * ($scaled ** (1 / $pv)))
    }
    #| Cumulative sum, each entry correctly rounded. NA/NaN poison later entries unless :na_rm, which repeats the running total.
    method cumsum(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @x = self.to_list;
        my @values;
        for @x -> $x {
            if $x !~~ Missing && !$x.isNaN { @values.push($x) }
            elsif !$remove { last }
        }
        my @totals = exact-cumsum(@values);
        my @out;
        my $used = 0;
        my $total = 0e0;
        my $poison = Any;
        for @x -> $x {
            if $x ~~ Missing || $x.isNaN {
                if $remove { @out.push($total); next }
                $poison = $x unless $poison.defined && $poison ~~ Missing;
                @out.push($poison);
            } elsif $poison.defined {
                @out.push($poison);
            } else {
                $total = @totals[$used++];
                @out.push($total);
            }
        }
        mv(@out)
    }
    #| Cumulative product, with the same missing-value rules as cumsum. Intermediate products cannot overflow or underflow.
    method cumprod(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @out;
        # The product so far is $mantissa * 2 ** $exponent.
        my $mantissa = 1e0;
        my Int $exponent = 0;
        my $total = 1e0;
        my $poison = Any;
        for self.to_list -> $x {
            if $x ~~ Missing || $x.isNaN {
                if $remove { @out.push($total); next }
                $poison = $x unless $poison.defined && $poison ~~ Missing;
                @out.push($poison);
            } elsif $poison.defined {
                @out.push($poison);
            } else {
                # Zero and Inf have no exponent; IEEE multiplication handles them.
                my $shift = $x == 0 || $x.abs == Inf ?? 0 !! rkm_exponent($x);
                $mantissa *= rkm_scalbn($x, -$shift);
                $exponent += $shift;
                if $mantissa != 0 && $mantissa.abs != Inf && !$mantissa.isNaN {
                    my $carry = rkm_exponent($mantissa);
                    $mantissa = rkm_scalbn($mantissa, -$carry);
                    $exponent += $carry;
                }
                # Past +-5000 the result is Inf or 0 either way; clamp to int32.
                $total = rkm_scalbn($mantissa, ($exponent min 5000) max -5000);
                @out.push($total);
            }
        }
        mv(@out)
    }
    #| Lagged differences x[i] - x[i - lag].
    method diff(:$lag = 1) {
        my $k = count($lag);
        invalid('Lag must be a positive integer') unless $k > 0;
        return mv() if $k >= $!length;
        mv(($k ..^ $!length).map(-> $i {
            my ($a, $b) = (self.at($i), self.at($i - $k));
            $a ~~ Missing || $b ~~ Missing ?? NA !! ($a - $b)
        }))
    }
    #| Subtract the mean (:center) and divide by the sample standard deviation (:scale). Note: unlike R, :!center still divides by the standard deviation, not the root mean square. A constant vector gives NaN.
    method scale(:$center = True, :$scale = True, :$na_rm = False) {
        my $c = flag($center, 'center');
        my $s = flag($scale, 'scale');
        my $r = flag($na_rm, 'na_rm');
        my $v = self;
        # Before centring, which overwrites an in-place vector.
        my $sd = $s ?? self.sd(:na_rm($r)) !! Any;
        if $c {
            my @x = self.to_list;
            my @known = @x.grep({ $_ !~~ Missing && !$_.isNaN });
            if @known && ($r || @known.elems == @x.elems) && all-finite(@known) {
                my @deviations = exact-deviations(@known);
                my $next = 0;
                my @centred = @x.map({ $_ ~~ Missing || $_.isNaN ?? $_ !! @deviations[$next++] });
                $v = self.is-inplace ?? self.set(indices => [^@x.elems], values => mv(@centred.List))
                    !! mv(@centred.List);
            } else {
                $v = $v - $v.mean(:na_rm($r));
            }
        }
        $v = $v / $sd if $s;
        $v
    }
    #| Standard scores: scale with both centering and scaling.
    method zscore(:$na_rm = False) { self.scale(:center, :scale, :$na_rm) }
    #| Sample covariance with $other.
    method cov($other, :$na_rm = False) { covariance(self, $other, :$na_rm) }
    #| Correlation with $other; see the cor function.
    method cor($other, :$method = 'pearson', :$na_rm = False, :$c = 9) {
        correlation(self, $other, :$method, :$na_rm, :$c)
    }
    #| Pearson correlation with $other.
    method pearson_correlation_coef($other, :$na_rm = False) {
        correlation(self, $other, :method('pearson'), :$na_rm)
    }
    #| Spearman rank correlation with $other.
    method spearman_correlation_coef($other, :$na_rm = False) {
        correlation(self, $other, :method('spearman'), :$na_rm)
    }
    #| Kendall tau-b with $other.
    method kendall_correlation_coef($other, :$na_rm = False) {
        correlation(self, $other, :method('kendall'), :$na_rm)
    }
    #| Biweight midcorrelation with $other.
    method bi_correlation_coef($other, :$na_rm = False, :$c = 9) {
        correlation(self, $other, :method('bicor'), :$na_rm, :$c)
    }
    #| Hash of n, na_count, min, q1, median, mean, q3, max and sd.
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
    #| Coefficient of variation, sd / mean; :percent multiplies by 100.
    method cv(:$na_rm = False, :$percent = False) { coefficient-of-variation(self, :$na_rm, :$percent) }
    #| Tukey five-number summary (minimum, lower hinge, median, upper hinge, maximum).
    method fivenum(:$na_rm = True) { fivenum-vector(self, :$na_rm) }
    #| True when lengths match and every pair differs by at most $tol. Any NA or NaN gives False.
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
    #| Split into consecutive views of at most $size elements.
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
    #| Elements as a Set.
    method to-set(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @vals = $remove ?? self.to_list.grep({$_ !~~ Missing && !$_.isNaN}) !! self.to_list;
        @vals.Set
    }
    #| Coercion to Set.
    multi method Set(MathVector:D: :$na_rm = False) { self.to-set(:$na_rm) }
    #| Elements as a Bag (value counts).
    method to-bag(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @vals = $remove ?? self.to_list.grep({$_ !~~ Missing && !$_.isNaN}) !! self.to_list;
        @vals.Bag
    }
    #| Coercion to Bag.
    multi method Bag(MathVector:D: :$na_rm = False) { self.to-bag(:$na_rm) }
    #| Elements as a Mix.
    method to-mix(:$na_rm = False) {
        my $remove = flag($na_rm, 'na_rm');
        my @vals = $remove ?? self.to_list.grep({$_ !~~ Missing && !$_.isNaN}) !! self.to_list;
        @vals.Mix
    }
    #| Coercion to Mix.
    multi method Mix(MathVector:D: :$na_rm = False) { self.to-mix(:$na_rm) }
    #| Alias of to-bag.
    method value-counts(:$na_rm = False) { self.to-bag(:$na_rm) }
    #| Distinct values in order of first appearance; NA and NaN are each kept once unless :na_rm.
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
    #| Sorted copy. Options: :descending (or :decreasing), :na_rm, :na_last. NA/NaN are removed unless :na_last is given.
    method sort(*%o) { self!ordered(False,%o) }
    #| Zero-based positions that would sort the vector; options as for sort.
    method argsort(*%o) { self!ordered(True,%o) }
    #| Alias of argsort.
    method order(*%o) { self!ordered(True,%o) }
    #| Shared implementation of sort and argsort on top of the native stable ordering.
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
    #| Sum, accumulated exactly before rounding. Option :na_rm.
    method sum(*%o) { reduction(self,'sum',%o) }
    #| Mean, computed from the exact sum. Option :na_rm.
    method mean(*%o) { reduction(self,'mean',%o) }
    #| Minimum (Inf if empty). Option :na_rm.
    method min(*%o) { reduction(self,'min',%o) }
    #| Maximum (-Inf if empty). Option :na_rm.
    method max(*%o) { reduction(self,'max',%o) }
    #| Median. Option :na_rm.
    method median(*%o) { reduction(self,'median',%o) }
    #| Sample variance (denominator n-1). Option :na_rm.
    method var(*%o) { reduction(self,'var',%o) }
    #| Sample standard deviation. Option :na_rm.
    method sd(*%o) { reduction(self,'sd',%o) }
    #| log(sum(exp(x))) without overflow. Option :na_rm.
    method logspace_sum(*%o) { reduction(self,'logspace_sum',%o) }
    #| Type 7 sample quantiles. Options :probs, :na_rm, :type(7).
    method quantile($probs?, *%o) { quantile-vector(self,$probs,%o) }
    #| Alias of quantile.
    method quantiles($probs?, *%o) { quantile-vector(self,$probs,%o) }
    #| Interquartile range.
    method IQR(*%o) { my $q=quantile-vector(self,[.25,.75],%o); $q.slice(1)-$q.slice(0) }
    #| Turns $v.pnorm(...), $v.sqrt and other registered operations into the matching function with this vector as first argument.
    method FALLBACK($name, |c) {
        my $id=find-operation($name,c.hash);
        invalid("Unknown MathVector method '$name'") unless $id.defined;
        invoke($id,self,|c)
    }
}
#| Make a MathVector from numbers, numeric strings, NA, nested collections, Sets, Bags, Mixes and other vectors. Values are flattened and copied.
our sub mv(*@items) is export {
    my @values;
    #| Flatten one item into the value list.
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
#| Return $x itself if it is already a MathVector, otherwise convert it.
sub vector($x) { $x ~~ MathVector ?? $x !! mv($x) }
#| Copy a vector into the (data, validity bytes) arrays expected by the native reductions and ordering.
sub native-arrays(MathVector $v) {
    my $data=allocated(num64,$v.length); my $valid=allocated(uint8,$v.length);
    for ^$v.length -> $i {
        my $x=$v.at($i); $valid[$i]=$x ~~ Missing ?? 0 !! 1;
        $data[$i]=$x ~~ Missing ?? 0e0 !! $x.Num;
    }
    ($data,$valid)
}
#|{
R-style sequence.
seq() is 1; seq($to) counts from 1; seq($from, $to) counts in unit steps and stops at or before $to.
:from on its own is the far end, as in R: seq(:from(5)) is 1..5.
:by sets the step; :length or :length_out sets the size; :along_with copies another vector's size.
Note that one positional argument always means to.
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

    # Only :by and a length: R starts at 1.
    if $has-len && $has-by && !$has-from && !$has-to {
        my $step = number(%o<by>);
        invalid('Invalid sequence step') if $step ~~ Missing || !$step || $step.isNaN || $step.abs == Inf;
        return mv((^$n-opt).map({ 1e0 + $_ * $step }));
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

    # Default omitted from/to to 1 (matching R's seq(5) => 1..5, seq(0) => 1,0).
    # A lone :from is the far endpoint, as in R: seq(:from(5)) is 1..5.
    my $lone-from = $has-from && !$has-to && !$has-by && !$has-len;
    my $a = $has-from && !$lone-from ?? vector($raw-from).to_scalar !! 1e0;
    my $b = $has-to ?? vector($raw-to).to_scalar
        !! $lone-from ?? vector($raw-from).to_scalar !! 1e0;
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
    unless $has-len {
        # R's from:to counts in unit steps and need not land on `to`.
        my $unit = $b >= $a ?? 1e0 !! -1e0;
        my $steps = count(($default-len + 1e-10).floor);
        return mv((0 .. $steps).map({ $a + $_ * $unit }));
    }
    my $n = $n-opt;
    return mv() if $n == 0;
    mv((^$n).map({$n == 1 ?? $a !! $_ == 0 ?? $a !! $_ == $n - 1 ?? $b !! (1 - $_ / ($n - 1)) * $a + ($_ / ($n - 1)) * $b}))
}
#| $num (default 50) evenly spaced values from $start to $stop, as in NumPy. :!endpoint excludes $stop; :retstep also returns the step.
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
#| Lazy arithmetic progression from $from with step :by. Infinite unless :to is given.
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
#| Position of an algorithm name in a list of choices (the position is R's numeric code).
sub kind-index($name,@choices) {
    my $i=@choices.first(* eq $name,:k);
    invalid("Unknown algorithm '$name'") unless $i.defined;
    $i
}
# Seed for RNGs created without one. Microsecond time and the process id
# separate runs; the counter (times an odd constant, so distinct modulo 2**31)
# separates RNGs created within the same clock tick.
my atomicint $seed-counter = 0;
#| Seed for a generator created without one; differs between processes and between generators created within the same instant. Not cryptographic.
sub fresh-seed() {
    my $serial = atomic-fetch-inc($seed-counter);
    ((now * 1_000_000).Int +^ ($*PID +< 16) +^ ($serial * 0x9E3779B1)) +& 0x7fff_ffff
}

# MoarVM never releases a NativeCall callback once it has been passed to C.
# One closure per RNG would therefore keep every callback RNG (and its native
# handle) alive forever. All RNGs share the two trampolines declared in the
# class, which find the RNG that is currently drawing through this variable.
my $callback-rng;
my Lock $callback-lock .= new;

#|{
An owned R-compatible random number stream with its own state and lock.
Kinds and normal kinds use R's names; the default is Mersenne-Twister with Inversion, and set_seed reproduces R's set.seed sequences.
Contributor notes: the native handle is freed only by this object. Native callbacks are never released by MoarVM, so only the two shared trampolines may be passed to C.
A user callback must not wait on another thread that uses this module: the native lock is held while it runs.
}
our class RNG does RandomSource is export {
    has Pointer $!handle;
    has Int $!kind;
    has Int $!normal-kind=4;
    has Lock $!lock .= new;
    has &!uniform-user;
    has &!normal-user;
    has &!init-user;
    has $!callback-error;
    has Int $!cleanup=1;
    #| The only C-callable uniform trampoline; forwards to the RNG that is drawing.
    my sub uniform-bridge(--> num64) { $callback-rng!callback(False).Num }
    #| The only C-callable normal trampoline; forwards to the RNG that is drawing.
    my sub normal-bridge(--> num64) { $callback-rng!callback(True).Num }
    #| RNG.new(:kind, :seed, :normal_kind, :uniform, :normal, :init). :seed is an integer, or an R state vector (.Random.seed layout). :uniform and :normal supply user generators.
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
        self!register-callbacks($!handle);
        unless $handle.defined {
            self.set_seed($state.defined ?? 0 !! ($seed // fresh-seed()));
            if $state.defined { self.state($state) }
            else { rkm_rng_normal($!handle,$!normal-kind) }
        }
    }
    #| Free the native handle exactly once.
    submethod DESTROY() {
        if $!handle.defined && $!handle {
            my $p = $!handle;
            $!handle = Pointer;
            rkm_rng_free($p);
        }
    }
    #| Call the user generator and validate the result. Exceptions are stored and rethrown after control returns from C, because they must not unwind through C frames.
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
    #| Point the native handle at the shared trampolines for whichever user callbacks exist.
    method !register-callbacks($handle) {
        rkm_rng_callbacks($handle,
            &!uniform-user.defined ?? &uniform-bridge !! Callable,
            &!normal-user.defined ?? &normal-bridge !! Callable);
    }
    #| Run &work with the native handle while holding this stream's lock (and, for callback generators, the shared callback lock).
    method protected(&work) {
        guard();
        $!lock.protect({
            if &!uniform-user.defined || &!normal-user.defined {
                $callback-lock.protect({
                    my $previous = $callback-rng;
                    $callback-rng = self;
                    LEAVE $callback-rng = $previous;
                    work($!handle)
                })
            } else {
                work($!handle)
            }
        })
    }
    #| Like protected, but also forbids re-entry and rethrows any exception raised inside a callback.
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
    #| Name of the uniform generator.
    method kind() { @kinds[$!kind] }
    #| Without arguments, the normal-variate algorithm name. With a name, switch algorithm; user-supplied needs :normal(&callback).
    method normal_kind($name?, :&normal) {
        return @normals[$!normal-kind] unless $name.defined;
        my $code=kind-index($name,@normals);
        invalid('user-supplied normals require :normal(&callback)') if $code==3 && !&normal.defined;
        &!normal-user=&normal if &normal.defined;
        self.protected(-> $p {
            self!register-callbacks($p) if &normal.defined;
            rkm_rng_normal($p,$code); $!normal-kind=$code;
        });
        @normals[$code]
    }
    #| Reseed, using R's scrambling of the integer seed. Returns self.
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
    #| Without argument, the state as an Array in R's .Random.seed layout. With one, validate and install it.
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
    #| New generator at the same position that then advances independently. It produces the same numbers as the original: it is not a new independent stream.
    method copy() {
        self.protected(-> $p {
            my $copy=rkm_rng_copy($p); invalid(rkm_last_error()) unless $copy;
            RNG.new(kind=>self.kind,normal_kind=>self.normal_kind,
                uniform=>&!uniform-user,normal=>&!normal-user,init=>&!init-user,
                handle=>OwnedRNGHandle.new(pointer=>$copy))
        })
    }
    #| True if streams, substreams, state or checkpoint is available.
    method supports($feature) {
        given $feature {
            when 'streams'|'substreams' { $!kind==7 }
            when 'state' { $!kind!=5 }
            when 'checkpoint' { $!kind!=5 && $!normal-kind!=3 }
            default { False }
        }
    }
    #| Without argument, snapshot the state including the spare Box-Muller normal. With a snapshot, validate it and restore. Returns self on restore.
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
    #| Jump ahead to the next L'Ecuyer-CMRG stream (2**127 steps).
    method next_stream() { self!jump(False) }
    #| Jump ahead to the next substream (2**76 steps).
    method next_substream() { self!jump(True) }
    #| Alias of streams.
    method split($n) { self.streams($n) }
    #| List of $n generators on consecutive independent streams, starting at the current position. The receiver is not advanced.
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
    #| List of $n generators on consecutive substreams. The receiver is not advanced.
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
    #| Infinite lazy Seq of uniform draws from this stream.
    method lazy-uniform(:$min = 0, :$max = 1, :$batch = 1024) {
        lazy-draw(&runif, :$batch, :rng(self), :$min, :$max)
    }
    #| Infinite lazy Seq of normal draws from this stream.
    method lazy-normal(:$mean = 0, :$sd = 1, :$batch = 1024) {
        lazy-draw(&rnorm, :$batch, :rng(self), :$mean, :$sd)
    }
    #| rmath-supply bound to this stream.
    method supply($batch-size, &draw, :$count) {
        rmath-supply($batch-size, &draw, :$count, :rng(self))
    }
    #| Apply the CMRG jump matrix for a stream or substream.
    method !jump($sub) {
        unsupported("Use L'Ecuyer-CMRG for streams") unless $!kind==7;
        self.protected(-> $p {rkm_rng_jump($p,$sub.Int)}); self
    }
}
my $default-rng;
my Lock $default-lock .= new;
#| Choose the stream for a call: an explicit :rng, else $*RMATH-RNG, else a lazily created process-wide default.
sub resolved-rng($explicit=Any) {
    invalid('rng must be a Math::Rmath::RNG') if $explicit.defined && $explicit !~~ RNG;
    return $explicit if $explicit.defined;
    if $*RMATH-RNG.defined {
        invalid('$*RMATH-RNG must be a Math::Rmath::RNG') unless $*RMATH-RNG ~~ RNG;
        return $*RMATH-RNG;
    }
    $default-lock.protect({ $default-rng //= RNG.new })
}
#| Seed the current default stream, like R's set.seed.
our sub set_seed($seed) is export { guard(); resolved-rng().set_seed($seed) }
#| Get or change the uniform and normal algorithms of the current default stream, like R's RNGkind. Returns the uniform kind.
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
#| Get the state of the current default stream, or replace the default stream with one built from a given state.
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
#| State of the stream after $state (L'Ecuyer-CMRG), like parallel::nextRNGStream.
our sub nextRNGStream($state) is export { RNG.new(seed=>$state).next_stream.state }
#| State of the substream after $state.
our sub nextRNGSubStream($state) is export { RNG.new(seed=>$state).next_substream.state }

my @operations=specs();
#| Registry index of a function name, choosing the noncentral (ncp) or mean (mu) variant from the options supplied.
sub find-operation($name,%options) {
    my $variant=%options<ncp>:exists ??
        ({chisq=>'nchisq',beta=>'nbeta',f=>'nf',t=>'nt'}{$name.substr(1)} // '') !!
        ((%options<mu>:exists) && $name.ends-with('nbinom') ?? 'nbinom_mu' !! '');
    @operations.first({ .<name> eq $name && .<variant> eq $variant },:k) //
        @operations.first({.<name> eq $name},:k)
}
#| Check every value of one distribution parameter against its domain. NA and NaN pass through.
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
#|{
The single dispatcher behind every registered function.
It binds the positional argument, fills defaults, validates, recycles all inputs into one row-major argument matrix, runs the native kernel once for the whole vector and restores NA positions.
$requested is an index into the registry.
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
#| Noncentral rbeta, rf and rt draws, composed from chi-squared and normal draws as R does.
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
#| $n multinomial draws of :size trials with relative weights :prob. The result is flat: the counts of draw 0, then draw 1, and so on.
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
#| Shared implementation of sum, mean, min, max, median, var, sd and logspace_sum, including missing-value rules.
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
        # Leave one maximum out, so that log1p keeps terms far below 1.
        my @rest=@x.clone; @rest.splice(@rest.first(* == $max, :k),1);
        my $rest=mv(@rest.map({($_-$max).exp}).List).sum.to_scalar;
        return mv($max+log1pexp($rest.log).to_scalar);
    }
    my %op=sum=>0,mean=>1,min=>2,max=>3,var=>4,sd=>5;
    return mv(NA) if ($name eq 'var'||$name eq 'sd') && @x.elems < 2;
    my ($data,$valid)=native-arrays(mv(@x));
    mv(rkm_reduce(%op{$name},@x.elems,$data,$valid))
}
#| Shared implementation of quantile and IQR (type 7 only).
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
#| Sum of $v.
our sub sum($v,*%o) is export { vector($v).sum(|%o) }
#| Mean of $v.
our sub mean($v,*%o) is export { vector($v).mean(|%o) }
#| Minimum of $v (one vector argument, unlike core min).
our sub min($v,*%o) is export { vector($v).min(|%o) }
#| Maximum of $v (one vector argument, unlike core max).
our sub max($v,*%o) is export { vector($v).max(|%o) }
#| Median of $v.
our sub median($v,*%o) is export { vector($v).median(|%o) }
#| Sample variance of $v.
our sub var($v,*%o) is export { vector($v).var(|%o) }
#| Sample standard deviation of $v.
our sub sd($v,*%o) is export { vector($v).sd(|%o) }
#| log(sum(exp($v))).
our sub logspace_sum($v,*%o) is export { vector($v).logspace_sum(|%o) }
#| Type 7 quantiles of $v.
our sub quantile($v,$probs?,*%o) is export { vector($v).quantile($probs,|%o) }
#| Alias of quantile.
our sub quantiles($v,$probs?,*%o) is export { vector($v).quantile($probs,|%o) }
#| Interquartile range of $v.
our sub IQR($v,*%o) is export { vector($v).IQR(|%o) }
#| Sorted copy of $v. Not exported, to avoid replacing core sort.
our sub sort($v,*%o) { vector($v).sort(|%o) }
#| Zero-based sorting positions.
our sub argsort($v,*%o) is export { vector($v).argsort(|%o) }
#| Alias of argsort.
our sub order($v,*%o) is export { vector($v).order(|%o) }
#| Elements of $v satisfying &predicate.
our sub select($v,&predicate) is export { vector($v).select(&predicate) }
#| Recycle two inputs to a common length and keep complete pairs. Returns (status, x, y), where status is ok, NA or NaN.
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
#| One-based ranks, ties receiving their average rank.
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
#| Pearson correlation of complete pairs, scaled by powers of two so large or tiny values do not overflow or underflow.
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
    my @dx = exact-deviations(@sx);
    my @dy = exact-deviations(@sy);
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
#| Kendall tau-b in O(n log n) using Knight's merge-sort method.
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
    #| Sort while counting inversions (discordant pairs).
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
#| Biweight midcorrelation with tuning constant $c (values farther than c median absolute deviations get zero weight). NaN when a median absolute deviation is zero.
sub bicor-from-pairs(@px, @py, $c-raw) {
    my $c = number($c-raw);
    domain('Biweight tuning constant c must be finite and positive')
        if $c ~~ Missing || $c.isNaN || $c.abs == Inf || $c <= 0;
    return mv(NA) if @px.elems < 2;
    return mv(NaN) if @px.first(*.abs == Inf).defined || @py.first(*.abs == Inf).defined;
    #| Weighted, centred and unit-length version of one variable.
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
#| Sample covariance of complete pairs.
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
    my @dx = exact-deviations(@sx);
    my @dy = exact-deviations(@sy);
    my $sp = mv((^$n).map({ @dx[$_] * @dy[$_] })).sum.to_scalar;
    mv(rkm_scalbn($sp / ($n - 1), $ex + $ey))
}
#| Validate options and dispatch to the chosen correlation method.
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
#| Inner product of two vectors with exact recycling.
our sub dot($a, $b) is export { vector($a).dot($b) }
#| Shared implementation of cv.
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
#| Shared implementation of fivenum, using R's hinge positions.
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
#| Coefficient of variation sd / mean; :percent multiplies by 100.
our sub cv($v, :$na_rm = False, :$percent = False) is export {
    coefficient-of-variation($v, :$na_rm, :$percent)
}
#| Tukey five-number summary, as R's fivenum.
our sub fivenum($v, :$na_rm = True) is export {
    fivenum-vector($v, :$na_rm)
}
#| Sample covariance. :na_rm drops incomplete pairs.
our sub cov($x, $y, :$na_rm = False) is export { covariance($x, $y, :$na_rm) }
#| Correlation by :method: pearson (default), spearman, kendall, bicor or biweight.
our sub cor($x, $y, :$method = 'pearson', :$na_rm = False, :$c = 9) is export {
    correlation($x, $y, :$method, :$na_rm, :$c)
}
#| Pearson product-moment correlation.
our sub pearson_correlation_coef($x, $y, :$na_rm = False) is export {
    correlation($x, $y, :method('pearson'), :$na_rm)
}
#| Spearman rank correlation.
our sub spearman_correlation_coef($x, $y, :$na_rm = False) is export {
    correlation($x, $y, :method('spearman'), :$na_rm)
}
#| Kendall tau-b rank correlation.
our sub kendall_correlation_coef($x, $y, :$na_rm = False) is export {
    correlation($x, $y, :method('kendall'), :$na_rm)
}
#| Robust biweight midcorrelation.
our sub bi_correlation_coef($x, $y, :$na_rm = False, :$c = 9) is export {
    correlation($x, $y, :method('bicor'), :$na_rm, :$c)
}

#| A distribution family with fixed parameters, created by dist.
our class Dist does ProbabilityDistribution is export {
    has Str $.family;
    has %.params;
    #| Internal constructor.
    submethod BUILD(:$!family!, :%!params) { }
    #| Merge stored and per-call parameters and invoke the matching d/p/q/r operation.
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
    #| Density or mass at $x.
    method d($x, *%o) { self!dispatch('d', $x, %o) }
    #| Cumulative probability at $q.
    method p($q, *%o) { self!dispatch('p', $q, %o) }
    #| Quantile at $p.
    method q($p, *%o) { self!dispatch('q', $p, %o) }
    #| $n random draws.
    method r($n, *%o) { self!dispatch('r', $n, %o) }
}
my %known-families = (|@operations.grep({ .<mode> ne 's' }).map(*.<family>), 'multinom').Set;
#| Create a distribution object, e.g. dist('norm', :mean(10), :sd(2)); an existing distribution is returned unchanged.
our proto sub dist(|) is export { * }
multi sub dist(ProbabilityDistribution:D $d) { $d }
multi sub dist(Str:D $family, *%params) {
    invalid("Unknown distribution family '$family'") unless %known-families{$family}:exists;
    Dist.new(:$family, :%params)
}

#| Metadata (name, C symbol, family, mode, variant, parameters, defaults) for every native operation.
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
#| Registry entries for one function name, including its variants.
our sub rmath-spec(Str:D $name) is export {
    rmath-registry().grep({ .<name> eq $name }).List
}

#| Implements is vectorized: a scalar routine is applied element by element over recycled vector arguments, and NA inputs give NA without calling it. Named arguments are passed through.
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

#| Infinite lazy Seq of values from a generator function such as &rnorm, drawn $batch at a time.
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

#| Start $n-tasks Promises, each with its own L'Ecuyer-CMRG stream, and return them. A two-argument worker also receives the task index. A supplied :rng is not advanced, so calling again repeats the same streams.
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
#| async-simulate, then await and return the results in task order.
our sub parallel-simulate($n-tasks, &work, :$seed, :$rng, :$normal_kind = 'Inversion') is export {
    await(async-simulate($n-tasks, &work, :$seed, :$rng, :$normal_kind)).List
}
#| Split a vector into :chunks contiguous views, apply &fn to each concurrently and concatenate the results.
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
#| A Supply emitting batches of draws; infinite unless :count is given.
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

#| Directory containing the C header rmath-raku.h, for C code that links against the bridge.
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

#| True when there is no NA, NaN or infinity.
sub all-finite(@values) {
    !@values.first({ $_ ~~ Missing || $_.isNaN || $_.abs == Inf }, :k).defined
}

#| Split a finite Num into an Int and a power of two, exactly.
sub binary-parts($x) {
    return (0, 0) if $x == 0;
    my $exponent = rkm_exponent($x.Num) - 53;
    (rkm_scalbn($x.Num, -$exponent).Int, $exponent)
}

#| Round $total * 2 ** $exponent to the nearest Num, ties to even.
sub round-exact(Int $total, Int $exponent) {
    return 0e0 unless $total;
    my Int $size = $total.abs;
    # Keep 53 bits, fewer in the subnormal range.
    my $drop = ($size.base(2).chars - 53) max (-1074 - $exponent) max 0;
    my Int $kept = $size +> $drop;
    if $drop {
        my Int $rest = $size - ($kept +< $drop);
        my Int $half = 1 +< ($drop - 1);
        $kept++ if $rest > $half || ($rest == $half && $kept +& 1);
    }
    my $result = rkm_scalbn($kept.Num, $drop + $exponent);
    $total < 0 ?? -$result !! $result
}

#| Correctly rounded x - mean(x) for a non-empty list of finite Nums.
sub exact-deviations(@x) {
    my @parts = @x.map({ binary-parts($_) });
    my Int $low = 0;
    for @parts -> ($mantissa, $exponent) { $low = $exponent if $mantissa && $exponent < $low }
    my Int @exact = @parts.map(-> ($mantissa, $exponent) {
        $mantissa ?? $mantissa +< ($exponent - $low) !! 0
    });
    my Int $sum = [+] @exact;
    my Int $n = @x.elems;
    @exact.map(-> $value {
        my Int $numerator = $n * $value - $sum;
        # 120 guard bits, with the last one marking an inexact quotient.
        my Int $scaled = $numerator.abs +< 120;
        my Int $quotient = $scaled div $n;
        $quotient = $quotient +| 1 if $scaled % $n;
        round-exact($numerator < 0 ?? -$quotient !! $quotient, $low - 120)
    }).List
}

#| Correctly rounded inner product of finite Nums, recycled to the longer list.
#| Every product and the sum are formed exactly as integers, then rounded once.
sub exact-dot(@x, @y) {
    my @left = @x.map({ binary-parts($_) });
    my @right = @y.map({ binary-parts($_) });
    # $total is in units of 2 ** $low, the smallest exponent seen so far.
    my Int $total = 0;
    my Int $low = 0;
    for ^(@x.elems max @y.elems) -> $i {
        my ($a, $ea) = @left[$i % @left.elems];
        my ($b, $eb) = @right[$i % @right.elems];
        next unless $a && $b;
        my Int $exponent = $ea + $eb;
        if $exponent < $low {
            $total = $total +< ($low - $exponent);
            $low = $exponent;
        }
        $total += ($a * $b) +< ($exponent - $low);
    }
    round-exact($total, $low)
}

#| Correctly rounded running totals of a list of non-NaN Nums.
sub exact-cumsum(@values) {
    return () unless @values;
    my ($data,$out)=(allocated(num64,@values.elems),allocated(num64,@values.elems));
    for @values.kv -> $i,$x { $data[$i]=$x }
    invalid(rkm_last_error()) unless rkm_cumsum(@values.elems,$data,$out);
    (^@values.elems).map({$out[$_]}).List
}

#| Element-wise operator implementation with recycling, NA propagation, three-valued logic and in-place targets. Division follows IEEE rules (1/0 is Inf, 0/0 is NaN).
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
        } elsif $operator eq '**' && (($u !~~ Missing && $u == 1) || ($v !~~ Missing && $v == 0)) {
            # As in R: 1 ** NA and NA ** 0 are 1, whatever the unknown value is.
            1e0
        } elsif $unknown { NA }
        elsif $operator eq any(<lt le gt ge eq ne>) && ($u.isNaN||$v.isNaN) { NA }
        else {
            given $operator {
                when '+' {$u+$v}; when '-' {$u-$v}; when '*' {$u*$v};
                when '/' {nqp::div_n($u.Num,$v.Num)}; when '**' {rkm_power($u.Num,$v.Num)};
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
#| Element-wise addition where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«+»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'+') }
multi sub infix:«+»(MathVector:D $a, Any $b) is export { binary($a,$b,'+') }
multi sub infix:«+»(Any $a, MathVector:D $b) is export { binary($a,$b,'+') }
#| Element-wise subtraction where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«-»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'-') }
multi sub infix:«-»(MathVector:D $a, Any $b) is export { binary($a,$b,'-') }
multi sub infix:«-»(Any $a, MathVector:D $b) is export { binary($a,$b,'-') }
#| Element-wise multiplication where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«*»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'*') }
multi sub infix:«*»(MathVector:D $a, Any $b) is export { binary($a,$b,'*') }
multi sub infix:«*»(Any $a, MathVector:D $b) is export { binary($a,$b,'*') }
#| Element-wise division (IEEE rules) where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«/»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'/') }
multi sub infix:«/»(MathVector:D $a, Any $b) is export { binary($a,$b,'/') }
multi sub infix:«/»(Any $a, MathVector:D $b) is export { binary($a,$b,'/') }
#| Element-wise power where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«**»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'**') }
multi sub infix:«**»(MathVector:D $a, Any $b) is export { binary($a,$b,'**') }
multi sub infix:«**»(Any $a, MathVector:D $b) is export { binary($a,$b,'**') }
#| Element-wise remainder with the sign of the divisor, as R's %% where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«%»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'%') }
multi sub infix:«%»(MathVector:D $a, Any $b) is export { binary($a,$b,'%') }
multi sub infix:«%»(Any $a, MathVector:D $b) is export { binary($a,$b,'%') }
#| Element-wise less-than mask where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«<»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'lt') }
multi sub infix:«<»(MathVector:D $a, Any $b) is export { binary($a,$b,'lt') }
multi sub infix:«<»(Any $a, MathVector:D $b) is export { binary($a,$b,'lt') }
#| Element-wise at-most mask where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«<=»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'le') }
multi sub infix:«<=»(MathVector:D $a, Any $b) is export { binary($a,$b,'le') }
multi sub infix:«<=»(Any $a, MathVector:D $b) is export { binary($a,$b,'le') }
#| Element-wise greater-than mask where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«>»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'gt') }
multi sub infix:«>»(MathVector:D $a, Any $b) is export { binary($a,$b,'gt') }
multi sub infix:«>»(Any $a, MathVector:D $b) is export { binary($a,$b,'gt') }
#| Element-wise at-least mask where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«>=»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'ge') }
multi sub infix:«>=»(MathVector:D $a, Any $b) is export { binary($a,$b,'ge') }
multi sub infix:«>=»(Any $a, MathVector:D $b) is export { binary($a,$b,'ge') }
#| Element-wise equality mask where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«==»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'eq') }
multi sub infix:«==»(MathVector:D $a, Any $b) is export { binary($a,$b,'eq') }
multi sub infix:«==»(Any $a, MathVector:D $b) is export { binary($a,$b,'eq') }
#| Element-wise inequality mask where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«!=»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'ne') }
multi sub infix:«!=»(MathVector:D $a, Any $b) is export { binary($a,$b,'ne') }
multi sub infix:«!=»(Any $a, MathVector:D $b) is export { binary($a,$b,'ne') }
#| Element-wise three-valued logical AND where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«+&»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'&') }
multi sub infix:«+&»(MathVector:D $a, Any $b) is export { binary($a,$b,'&') }
multi sub infix:«+&»(Any $a, MathVector:D $b) is export { binary($a,$b,'&') }
#| Element-wise three-valued logical OR where at least one operand is a MathVector; lengths must recycle exactly.
multi sub infix:«+|»(MathVector:D $a, MathVector:D $b) is export { binary($a,$b,'|') }
multi sub infix:«+|»(MathVector:D $a, Any $b) is export { binary($a,$b,'|') }
multi sub infix:«+|»(Any $a, MathVector:D $b) is export { binary($a,$b,'|') }
#| Element-wise negation.
multi sub prefix:<->(MathVector:D $v) is export { binary($v,-1,'*') }
# END GENERATED OPERATORS
#| a ⋅ b: inner product.
multi sub infix:<⋅>(MathVector:D $a, MathVector:D $b) is export { $a.dot($b) }
multi sub infix:<⋅>(MathVector:D $a, Any $b) is export { $a.dot($b) }
multi sub infix:<⋅>(Any $a, MathVector:D $b) is export { vector($a).dot($b) }
#| a ≈ b: True when two vectors agree within 1e-9.
multi sub infix:<≈>(MathVector:D $a, MathVector:D $b) is export { $a.approx($b) }
multi sub infix:<≈>(MathVector:D $a, Any $b) is export { $a.approx($b) }
multi sub infix:<≈>(Any $a, MathVector:D $b) is export { vector($a).approx($b) }
#| ¬v: three-valued logical NOT.
multi sub prefix:<¬>(MathVector:D $v) is export { $v.not }
# BEGIN GENERATED FUNCTIONS
#| Density or probability mass of the normal distribution. Parameters: mean (0), sd (1). Option :log.
our sub dnorm(|c) is export { invoke(0, |c) }
#| Cumulative distribution function of the normal distribution. Parameters: mean (0), sd (1). Options :lower_tail, :log_p.
our sub pnorm(|c) is export { invoke(1, |c) }
#| Quantile function (inverse CDF) of the normal distribution. Parameters: mean (0), sd (1). Options :lower_tail, :log_p.
our sub qnorm(|c) is export { invoke(2, |c) }
#| Random draws from the normal distribution. The first argument is the number of draws. Parameters: mean (0), sd (1). Option :rng.
our sub rnorm(|c) is export { invoke(3, |c) }
#| Density or probability mass of the uniform distribution. Parameters: min (0), max (1). Option :log.
our sub dunif(|c) is export { invoke(4, |c) }
#| Cumulative distribution function of the uniform distribution. Parameters: min (0), max (1). Options :lower_tail, :log_p.
our sub punif(|c) is export { invoke(5, |c) }
#| Quantile function (inverse CDF) of the uniform distribution. Parameters: min (0), max (1). Options :lower_tail, :log_p.
our sub qunif(|c) is export { invoke(6, |c) }
#| Random draws from the uniform distribution. The first argument is the number of draws. Parameters: min (0), max (1). Option :rng.
our sub runif(|c) is export { invoke(7, |c) }
#| Density or probability mass of the gamma distribution. Parameters: shape, and scale (1) or rate. Option :log.
our sub dgamma(|c) is export { invoke(8, |c) }
#| Cumulative distribution function of the gamma distribution. Parameters: shape, and scale (1) or rate. Options :lower_tail, :log_p.
our sub pgamma(|c) is export { invoke(9, |c) }
#| Quantile function (inverse CDF) of the gamma distribution. Parameters: shape, and scale (1) or rate. Options :lower_tail, :log_p.
our sub qgamma(|c) is export { invoke(10, |c) }
#| Random draws from the gamma distribution. The first argument is the number of draws. Parameters: shape, and scale (1) or rate. Option :rng.
our sub rgamma(|c) is export { invoke(11, |c) }
#| Density or probability mass of the beta distribution. Parameters: shape1, shape2, optional ncp. Option :log.
our sub dbeta(|c) is export { invoke(12, |c) }
#| Cumulative distribution function of the beta distribution. Parameters: shape1, shape2, optional ncp. Options :lower_tail, :log_p.
our sub pbeta(|c) is export { invoke(13, |c) }
#| Quantile function (inverse CDF) of the beta distribution. Parameters: shape1, shape2, optional ncp. Options :lower_tail, :log_p.
our sub qbeta(|c) is export { invoke(14, |c) }
#| Random draws from the beta distribution. The first argument is the number of draws. Parameters: shape1, shape2, optional ncp. Option :rng.
our sub rbeta(|c) is export { invoke(15, |c) }
#| Density or probability mass of the log-normal distribution. Parameters: meanlog (0), sdlog (1). Option :log.
our sub dlnorm(|c) is export { invoke(16, |c) }
#| Cumulative distribution function of the log-normal distribution. Parameters: meanlog (0), sdlog (1). Options :lower_tail, :log_p.
our sub plnorm(|c) is export { invoke(17, |c) }
#| Quantile function (inverse CDF) of the log-normal distribution. Parameters: meanlog (0), sdlog (1). Options :lower_tail, :log_p.
our sub qlnorm(|c) is export { invoke(18, |c) }
#| Random draws from the log-normal distribution. The first argument is the number of draws. Parameters: meanlog (0), sdlog (1). Option :rng.
our sub rlnorm(|c) is export { invoke(19, |c) }
#| Density or probability mass of the chi-squared distribution. Parameters: df, optional ncp. Option :log.
our sub dchisq(|c) is export { invoke(20, |c) }
#| Cumulative distribution function of the chi-squared distribution. Parameters: df, optional ncp. Options :lower_tail, :log_p.
our sub pchisq(|c) is export { invoke(21, |c) }
#| Quantile function (inverse CDF) of the chi-squared distribution. Parameters: df, optional ncp. Options :lower_tail, :log_p.
our sub qchisq(|c) is export { invoke(22, |c) }
#| Random draws from the chi-squared distribution. The first argument is the number of draws. Parameters: df, optional ncp. Option :rng.
our sub rchisq(|c) is export { invoke(23, |c) }
#| Density or probability mass of the F distribution. Parameters: df1, df2, optional ncp. Option :log.
our sub df(|c) is export { invoke(24, |c) }
#| Cumulative distribution function of the F distribution. Parameters: df1, df2, optional ncp. Options :lower_tail, :log_p.
our sub pf(|c) is export { invoke(25, |c) }
#| Quantile function (inverse CDF) of the F distribution. Parameters: df1, df2, optional ncp. Options :lower_tail, :log_p.
our sub qf(|c) is export { invoke(26, |c) }
#| Random draws from the F distribution. The first argument is the number of draws. Parameters: df1, df2, optional ncp. Option :rng.
our sub rf(|c) is export { invoke(27, |c) }
#| Density or probability mass of the Student t distribution. Parameters: df, optional ncp. Option :log.
our sub dt(|c) is export { invoke(28, |c) }
#| Cumulative distribution function of the Student t distribution. Parameters: df, optional ncp. Options :lower_tail, :log_p.
our sub pt(|c) is export { invoke(29, |c) }
#| Quantile function (inverse CDF) of the Student t distribution. Parameters: df, optional ncp. Options :lower_tail, :log_p.
our sub qt(|c) is export { invoke(30, |c) }
#| Random draws from the Student t distribution. The first argument is the number of draws. Parameters: df, optional ncp. Option :rng.
our sub rt(|c) is export { invoke(31, |c) }
#| Density or probability mass of the binomial distribution. Parameters: size, prob. Option :log.
our sub dbinom(|c) is export { invoke(32, |c) }
#| Cumulative distribution function of the binomial distribution. Parameters: size, prob. Options :lower_tail, :log_p.
our sub pbinom(|c) is export { invoke(33, |c) }
#| Quantile function (inverse CDF) of the binomial distribution. Parameters: size, prob. Options :lower_tail, :log_p.
our sub qbinom(|c) is export { invoke(34, |c) }
#| Random draws from the binomial distribution. The first argument is the number of draws. Parameters: size, prob. Option :rng.
our sub rbinom(|c) is export { invoke(35, |c) }
#| Density or probability mass of the Cauchy distribution. Parameters: location (0), scale (1). Option :log.
our sub dcauchy(|c) is export { invoke(36, |c) }
#| Cumulative distribution function of the Cauchy distribution. Parameters: location (0), scale (1). Options :lower_tail, :log_p.
our sub pcauchy(|c) is export { invoke(37, |c) }
#| Quantile function (inverse CDF) of the Cauchy distribution. Parameters: location (0), scale (1). Options :lower_tail, :log_p.
our sub qcauchy(|c) is export { invoke(38, |c) }
#| Random draws from the Cauchy distribution. The first argument is the number of draws. Parameters: location (0), scale (1). Option :rng.
our sub rcauchy(|c) is export { invoke(39, |c) }
#| Density or probability mass of the exponential distribution. Parameters: rate (1). Option :log.
our sub dexp(|c) is export { invoke(40, |c) }
#| Cumulative distribution function of the exponential distribution. Parameters: rate (1). Options :lower_tail, :log_p.
our sub pexp(|c) is export { invoke(41, |c) }
#| Quantile function (inverse CDF) of the exponential distribution. Parameters: rate (1). Options :lower_tail, :log_p.
our sub qexp(|c) is export { invoke(42, |c) }
#| Random draws from the exponential distribution. The first argument is the number of draws. Parameters: rate (1). Option :rng.
our sub rexp(|c) is export { invoke(43, |c) }
#| Density or probability mass of the geometric distribution. Parameters: prob. Option :log.
our sub dgeom(|c) is export { invoke(44, |c) }
#| Cumulative distribution function of the geometric distribution. Parameters: prob. Options :lower_tail, :log_p.
our sub pgeom(|c) is export { invoke(45, |c) }
#| Quantile function (inverse CDF) of the geometric distribution. Parameters: prob. Options :lower_tail, :log_p.
our sub qgeom(|c) is export { invoke(46, |c) }
#| Random draws from the geometric distribution. The first argument is the number of draws. Parameters: prob. Option :rng.
our sub rgeom(|c) is export { invoke(47, |c) }
#| Density or probability mass of the hypergeometric distribution. Parameters: m, n, k; for draws pass the count positionally or as nn. Option :log.
our sub dhyper(|c) is export { invoke(48, |c) }
#| Cumulative distribution function of the hypergeometric distribution. Parameters: m, n, k; for draws pass the count positionally or as nn. Options :lower_tail, :log_p.
our sub phyper(|c) is export { invoke(49, |c) }
#| Quantile function (inverse CDF) of the hypergeometric distribution. Parameters: m, n, k; for draws pass the count positionally or as nn. Options :lower_tail, :log_p.
our sub qhyper(|c) is export { invoke(50, |c) }
#| Random draws from the hypergeometric distribution. The first argument is the number of draws. Parameters: m, n, k; for draws pass the count positionally or as nn. Option :rng.
our sub rhyper(|c) is export { invoke(51, |c) }
#| Density or probability mass of the negative binomial distribution. Parameters: size and either prob or mu. Option :log.
our sub dnbinom(|c) is export { invoke(52, |c) }
#| Cumulative distribution function of the negative binomial distribution. Parameters: size and either prob or mu. Options :lower_tail, :log_p.
our sub pnbinom(|c) is export { invoke(53, |c) }
#| Quantile function (inverse CDF) of the negative binomial distribution. Parameters: size and either prob or mu. Options :lower_tail, :log_p.
our sub qnbinom(|c) is export { invoke(54, |c) }
#| Random draws from the negative binomial distribution. The first argument is the number of draws. Parameters: size and either prob or mu. Option :rng.
our sub rnbinom(|c) is export { invoke(55, |c) }
#| Density or probability mass of the Poisson distribution. Parameters: lambda. Option :log.
our sub dpois(|c) is export { invoke(56, |c) }
#| Cumulative distribution function of the Poisson distribution. Parameters: lambda. Options :lower_tail, :log_p.
our sub ppois(|c) is export { invoke(57, |c) }
#| Quantile function (inverse CDF) of the Poisson distribution. Parameters: lambda. Options :lower_tail, :log_p.
our sub qpois(|c) is export { invoke(58, |c) }
#| Random draws from the Poisson distribution. The first argument is the number of draws. Parameters: lambda. Option :rng.
our sub rpois(|c) is export { invoke(59, |c) }
#| Density or probability mass of the Weibull distribution. Parameters: shape, scale (1). Option :log.
our sub dweibull(|c) is export { invoke(60, |c) }
#| Cumulative distribution function of the Weibull distribution. Parameters: shape, scale (1). Options :lower_tail, :log_p.
our sub pweibull(|c) is export { invoke(61, |c) }
#| Quantile function (inverse CDF) of the Weibull distribution. Parameters: shape, scale (1). Options :lower_tail, :log_p.
our sub qweibull(|c) is export { invoke(62, |c) }
#| Random draws from the Weibull distribution. The first argument is the number of draws. Parameters: shape, scale (1). Option :rng.
our sub rweibull(|c) is export { invoke(63, |c) }
#| Density or probability mass of the logistic distribution. Parameters: location (0), scale (1). Option :log.
our sub dlogis(|c) is export { invoke(64, |c) }
#| Cumulative distribution function of the logistic distribution. Parameters: location (0), scale (1). Options :lower_tail, :log_p.
our sub plogis(|c) is export { invoke(65, |c) }
#| Quantile function (inverse CDF) of the logistic distribution. Parameters: location (0), scale (1). Options :lower_tail, :log_p.
our sub qlogis(|c) is export { invoke(66, |c) }
#| Random draws from the logistic distribution. The first argument is the number of draws. Parameters: location (0), scale (1). Option :rng.
our sub rlogis(|c) is export { invoke(67, |c) }
#| Density or probability mass of the Wilcoxon rank-sum statistic distribution. Parameters: m, n; for draws pass the count positionally or as nn. Option :log.
our sub dwilcox(|c) is export { invoke(68, |c) }
#| Cumulative distribution function of the Wilcoxon rank-sum statistic distribution. Parameters: m, n; for draws pass the count positionally or as nn. Options :lower_tail, :log_p.
our sub pwilcox(|c) is export { invoke(69, |c) }
#| Quantile function (inverse CDF) of the Wilcoxon rank-sum statistic distribution. Parameters: m, n; for draws pass the count positionally or as nn. Options :lower_tail, :log_p.
our sub qwilcox(|c) is export { invoke(70, |c) }
#| Random draws from the Wilcoxon rank-sum statistic distribution. The first argument is the number of draws. Parameters: m, n; for draws pass the count positionally or as nn. Option :rng.
our sub rwilcox(|c) is export { invoke(71, |c) }
#| Density or probability mass of the Wilcoxon signed-rank statistic distribution. Parameters: n; for draws pass the count positionally or as nn. Option :log.
our sub dsignrank(|c) is export { invoke(72, |c) }
#| Cumulative distribution function of the Wilcoxon signed-rank statistic distribution. Parameters: n; for draws pass the count positionally or as nn. Options :lower_tail, :log_p.
our sub psignrank(|c) is export { invoke(73, |c) }
#| Quantile function (inverse CDF) of the Wilcoxon signed-rank statistic distribution. Parameters: n; for draws pass the count positionally or as nn. Options :lower_tail, :log_p.
our sub qsignrank(|c) is export { invoke(74, |c) }
#| Random draws from the Wilcoxon signed-rank statistic distribution. The first argument is the number of draws. Parameters: n; for draws pass the count positionally or as nn. Option :rng.
our sub rsignrank(|c) is export { invoke(75, |c) }
#| CDF of the studentized range. Parameters nmeans, df, nranges (1).
our sub ptukey(|c) is export { invoke(93, |c) }
#| Quantile of the studentized range.
our sub qtukey(|c) is export { invoke(94, |c) }
#| Gamma function.
our sub gamma(|c) is export { invoke(95, |c) }
#| Natural log of the absolute gamma function.
our sub lgamma(|c) is export { invoke(96, |c) }
#| Derivative of lgamma.
our sub digamma(|c) is export { invoke(97, |c) }
#| Second derivative of lgamma.
our sub trigamma(|c) is export { invoke(98, |c) }
#| Polygamma function of order deriv (0 gives digamma).
our sub psigamma(|c) is export { invoke(99, |c) }
#| Beta function B(a, b).
our sub beta(|c) is export { invoke(100, |c) }
#| Log of the beta function.
our sub lbeta(|c) is export { invoke(101, |c) }
#| Binomial coefficient of n and k.
our sub choose(|c) is export { invoke(102, |c) }
#| Log of the absolute binomial coefficient.
our sub lchoose(|c) is export { invoke(103, |c) }
#| Modified Bessel function of the first kind, order nu. :expon_scaled multiplies by exp(-x).
our sub besselI(|c) is export { invoke(104, |c) }
#| Bessel function of the first kind, order nu.
our sub besselJ(|c) is export { invoke(105, |c) }
#| Modified Bessel function of the second kind, order nu. :expon_scaled multiplies by exp(x).
our sub besselK(|c) is export { invoke(106, |c) }
#| Bessel function of the second kind, order nu.
our sub besselY(|c) is export { invoke(107, |c) }
#| Round to digits decimal places, as R.
our sub round(|c) is export { invoke(108, |c) }
#| Round to digits significant digits.
our sub signif(|c) is export { invoke(109, |c) }
#| Truncate toward zero.
our sub trunc(|c) is export { invoke(110, |c) }
#| Sign: -1, 0 or 1.
our sub sign(|c) is export { invoke(111, |c) }
#| sin(pi * x), exact at multiples of one half.
our sub sinpi(|c) is export { invoke(112, |c) }
#| cos(pi * x), exact at multiples of one half.
our sub cospi(|c) is export { invoke(113, |c) }
#| tan(pi * x).
our sub tanpi(|c) is export { invoke(114, |c) }
#| log(1 + x) - x, accurate for small x.
our sub log1pmx(|c) is export { invoke(115, |c) }
#| log(1 + exp(x)) without overflow.
our sub log1pexp(|c) is export { invoke(116, |c) }
#| log(1 - exp(-x)) for positive x.
our sub log1mexp(|c) is export { invoke(117, |c) }
#| log(gamma(1 + x)), accurate for small x.
our sub lgamma1p(|c) is export { invoke(118, |c) }
#| log(exp(logx) + exp(logy)) without overflow.
our sub logspace_add(|c) is export { invoke(119, |c) }
#| log(exp(logx) - exp(logy)) without overflow.
our sub logspace_sub(|c) is export { invoke(120, |c) }
#| (1 + x) ** y, accurately.
our sub pow1p(|c) is export { invoke(121, |c) }
#| Absolute value (export tag :math).
our sub abs(|c) is export(:math) { invoke(122, |c) }
#| Square root (export tag :math).
our sub sqrt(|c) is export(:math) { invoke(123, |c) }
#| Exponential (export tag :math).
our sub exp(|c) is export(:math) { invoke(124, |c) }
#| Natural logarithm (export tag :math).
our sub log(|c) is export(:math) { invoke(125, |c) }
#| log(1 + x), accurate for small x.
our sub log1p(|c) is export { invoke(126, |c) }
#| exp(x) - 1, accurate for small x.
our sub expm1(|c) is export { invoke(127, |c) }
#| Largest integer not above x.
our sub floor(|c) is export { invoke(128, |c) }
#| Smallest integer not below x.
our sub ceiling(|c) is export { invoke(129, |c) }
# END GENERATED FUNCTIONS
