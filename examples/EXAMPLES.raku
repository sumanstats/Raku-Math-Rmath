#!/usr/bin/env raku
# Author: Dr Suman Khanal
use v6.d;
use Math::Rmath;

set_seed(123);
say runif(3);
my $rng=Math::Rmath::RNG.new(:seed(42));
my $x=rnorm(100,:mean(2),:sd(.5),:$rng);
say $x.mean;
say $x.dnorm(:mean(2),:sd(.5));
say pnorm(2,:!lower_tail,:log_p);
say qnorm(-100,:log_p);
say rgamma(6,:shape(2),:rate(3),:$rng);
say rbeta(4,:shape1(2),:shape2(3),:ncp(1),:$rng);
say rf(4,:df1(5),:df2(8),:ncp(1),:$rng);
say rt(4,:df(7),:ncp(-1),:$rng);
say rhyper(:nn(4),:m(10),:n(20),:k(5),:$rng);
say rmultinom(3,:size(20),prob=>[2,3,5],:$rng);

my $v=mv(1,2,3,4);
say $v+mv(10,20);
say $v.where($v>2);
my $view=$v.slice('1:3');
$view.set(indices=>0,values=>99);
die 'View did not share storage' unless $v.at(1)==99;
say $v.slice('0:-1:2');
say mv(3,1,1,2).order;
say Math::Rmath::sort(mv(3,1,2));
say mv(1,NA,NaN,4).mean(:na_rm);
say mv(1,2,3,4).quantile;
say mv(1e308,1e308).mean;
say mv(-1e200,1e200).sd;
say punif(0,min=>-1e308,max=>1e308);

my $bm=RNG.new(:seed(123),normal_kind=>'Box-Muller');
rnorm(1,rng=>$bm);
my $checkpoint=$bm.checkpoint;
my $expected=rnorm(3,rng=>$bm).to_arrayref;
$bm.checkpoint($checkpoint);
die 'Checkpoint replay failed' unless rnorm(3,rng=>$bm).to_arrayref eqv $expected;

my $cmrg=RNG.new(kind=>"L'Ecuyer-CMRG",:seed(123));
my $worker=$cmrg.copy.next_stream;
say runif(3,:rng($worker));
{
    my $*RMATH-RNG=$cmrg;
    say rnorm(3);
}
my $custom=RNG.new(:seed(1),normal_kind=>'user-supplied',normal=>sub {0e0});
say rnorm(3,:mean(2),:sd(4),rng=>$custom);

# Idiomatic Raku data-science features
say mv(1,2,3) ⋅ mv(4,5,6);
say mv(1,2,3,4).zscore;
say dist('norm',:mean(10),:sd(2)).q(0.975);
sub logit($p) is vectorized { ($p / (1 - $p)).log }
say logit(mv(0.2,0.5,NA,0.8));
say rpois(50,:lambda(3),:$rng).Bag(:na_rm);
say parallel-simulate(2,-> $w,$i { rnorm(20,:mean($i),:rng($w)).mean.to_scalar },:seed(2026));
my ($cx, $cy) = (mv(1,2,3,4,5,6,NA), mv(2,4,5,4,5,7,99));
say pearson_correlation_coef($cx,$cy,:na_rm), ' ', spearman_correlation_coef($cx,$cy,:na_rm),
    ' ', kendall_correlation_coef($cx,$cy,:na_rm), ' ', bi_correlation_coef($cx,$cy,:na_rm);
say cv(mv(2,4,5,4,5,7)), ' ', fivenum(mv(1,2,3,4,5,6)), ' ', linspace(0,1,5), ' ', seq(:from(1),:by(2),:length_out(5));
say 'Examples completed';
