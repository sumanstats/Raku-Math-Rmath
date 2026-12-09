#!/usr/bin/env perl
use v5.36;
use FindBin;
use lib "$FindBin::Bin/../../../perl/Math-Rmath/blib/lib",
    "$FindBin::Bin/../../../perl/Math-Rmath/blib/arch";
use Math::Rmath ();
use Math::Rmath::Registry ();
open my $out,'>',"$FindBin::Bin/../t/perl-reference.tsv" or die $!;
say {$out} "# Generated against the Perl Math::Rmath API, R 4.6.2 vendor; do not edit.";
my %base=(x=>1,q=>1,p=>.37,mean=>0,sd=>1,min=>0,max=>1,shape=>2,shape1=>2,shape2=>3,
    scale=>1,meanlog=>0,sdlog=>1,df=>7,df1=>5,df2=>8,size=>6,prob=>.3,location=>0,
    rate=>1,m=>4,n=>5,k=>3,lambda=>2,ncp=>.7,mu=>2,nranges=>1,nmeans=>3,
    a=>2,b=>3,deriv=>0,nu=>1,expon_scaled=>0,digits=>2,logx=>2,logy=>1,y=>2);
for my $s (Math::Rmath::Registry::specs()) {
    my %p=map {$_=>$base{$_}} @{$s->{params}};
    $p{x}=-1 if $s->{name} eq 'log1mexp';
    my @args;
    my $countkey='';
    my @ordered=@{$s->{params}};
    if($s->{mode} eq 'r') {
        $countkey=grep($_ eq 'n',@{$s->{params}}) ? 'nn' : 'n';
        $p{$countkey}=3;
        unshift @ordered,$countkey;
    }
    @args=map {($_=>$p{$_})} @ordered;
    Math::Rmath::set_seed(42);
    my $fn=Math::Rmath->can($s->{name}) or die $s->{name};
    my $v=$fn->(@args);
    say {$out} join("\t",$s->{name},$s->{variant}//'',
        join(',',map {"$_=$p{$_}"} @ordered),
        join(',',map {defined ? sprintf('%.17g',$_) : 'NA'} $v->to_list));
}
close $out or die $!;
say 'Wrote all 130 Perl reference cases';
