use v6.d;
unit module Math::Rmath::Registry;
# Author: Dr Suman Khanal

=begin pod
=TITLE Math::Rmath::Registry
=SUBTITLE Metadata for every native operation

One record per operation. A record's position is the opcode used in C<native/dispatch.inc>, so the two files must stay in the same order.

=head1 Record fields

=defn name
Raku function name.
=defn c
Name of the operation in R's C library.
=defn family
Distribution family or function group.
=defn mode
d, p, q, r or s (special or numeric function).
=defn variant
Empty, or the alternative form (nchisq, nbeta, nf, nt, nbinom_mu, ...).
=defn params
Parameter names in C argument order.
=defn defaults
Default per parameter; Any means required.
=end pod

#| All operation records, in opcode order.
sub specs() is export {
 [
  %(name=>'dnorm', c=>'dnorm', family=>'norm', mode=>'d', variant=>'', params=>['x','mean','sd'], defaults=>[Any,0,1]),
  %(name=>'pnorm', c=>'pnorm', family=>'norm', mode=>'p', variant=>'', params=>['q','mean','sd'], defaults=>[Any,0,1]),
  %(name=>'qnorm', c=>'qnorm', family=>'norm', mode=>'q', variant=>'', params=>['p','mean','sd'], defaults=>[Any,0,1]),
  %(name=>'rnorm', c=>'rnorm', family=>'norm', mode=>'r', variant=>'', params=>['mean','sd'], defaults=>[0,1]),
  %(name=>'dunif', c=>'dunif', family=>'unif', mode=>'d', variant=>'', params=>['x','min','max'], defaults=>[Any,0,1]),
  %(name=>'punif', c=>'punif', family=>'unif', mode=>'p', variant=>'', params=>['q','min','max'], defaults=>[Any,0,1]),
  %(name=>'qunif', c=>'qunif', family=>'unif', mode=>'q', variant=>'', params=>['p','min','max'], defaults=>[Any,0,1]),
  %(name=>'runif', c=>'runif', family=>'unif', mode=>'r', variant=>'', params=>['min','max'], defaults=>[0,1]),
  %(name=>'dgamma', c=>'dgamma', family=>'gamma', mode=>'d', variant=>'', params=>['x','shape','scale'], defaults=>[Any,Any,1]),
  %(name=>'pgamma', c=>'pgamma', family=>'gamma', mode=>'p', variant=>'', params=>['q','shape','scale'], defaults=>[Any,Any,1]),
  %(name=>'qgamma', c=>'qgamma', family=>'gamma', mode=>'q', variant=>'', params=>['p','shape','scale'], defaults=>[Any,Any,1]),
  %(name=>'rgamma', c=>'rgamma', family=>'gamma', mode=>'r', variant=>'', params=>['shape','scale'], defaults=>[Any,1]),
  %(name=>'dbeta', c=>'dbeta', family=>'beta', mode=>'d', variant=>'', params=>['x','shape1','shape2'], defaults=>[Any,Any,Any]),
  %(name=>'pbeta', c=>'pbeta', family=>'beta', mode=>'p', variant=>'', params=>['q','shape1','shape2'], defaults=>[Any,Any,Any]),
  %(name=>'qbeta', c=>'qbeta', family=>'beta', mode=>'q', variant=>'', params=>['p','shape1','shape2'], defaults=>[Any,Any,Any]),
  %(name=>'rbeta', c=>'rbeta', family=>'beta', mode=>'r', variant=>'', params=>['shape1','shape2'], defaults=>[Any,Any]),
  %(name=>'dlnorm', c=>'dlnorm', family=>'lnorm', mode=>'d', variant=>'', params=>['x','meanlog','sdlog'], defaults=>[Any,0,1]),
  %(name=>'plnorm', c=>'plnorm', family=>'lnorm', mode=>'p', variant=>'', params=>['q','meanlog','sdlog'], defaults=>[Any,0,1]),
  %(name=>'qlnorm', c=>'qlnorm', family=>'lnorm', mode=>'q', variant=>'', params=>['p','meanlog','sdlog'], defaults=>[Any,0,1]),
  %(name=>'rlnorm', c=>'rlnorm', family=>'lnorm', mode=>'r', variant=>'', params=>['meanlog','sdlog'], defaults=>[0,1]),
  %(name=>'dchisq', c=>'dchisq', family=>'chisq', mode=>'d', variant=>'', params=>['x','df'], defaults=>[Any,Any]),
  %(name=>'pchisq', c=>'pchisq', family=>'chisq', mode=>'p', variant=>'', params=>['q','df'], defaults=>[Any,Any]),
  %(name=>'qchisq', c=>'qchisq', family=>'chisq', mode=>'q', variant=>'', params=>['p','df'], defaults=>[Any,Any]),
  %(name=>'rchisq', c=>'rchisq', family=>'chisq', mode=>'r', variant=>'', params=>['df'], defaults=>[Any]),
  %(name=>'df', c=>'df', family=>'f', mode=>'d', variant=>'', params=>['x','df1','df2'], defaults=>[Any,Any,Any]),
  %(name=>'pf', c=>'pf', family=>'f', mode=>'p', variant=>'', params=>['q','df1','df2'], defaults=>[Any,Any,Any]),
  %(name=>'qf', c=>'qf', family=>'f', mode=>'q', variant=>'', params=>['p','df1','df2'], defaults=>[Any,Any,Any]),
  %(name=>'rf', c=>'rf', family=>'f', mode=>'r', variant=>'', params=>['df1','df2'], defaults=>[Any,Any]),
  %(name=>'dt', c=>'dt', family=>'t', mode=>'d', variant=>'', params=>['x','df'], defaults=>[Any,Any]),
  %(name=>'pt', c=>'pt', family=>'t', mode=>'p', variant=>'', params=>['q','df'], defaults=>[Any,Any]),
  %(name=>'qt', c=>'qt', family=>'t', mode=>'q', variant=>'', params=>['p','df'], defaults=>[Any,Any]),
  %(name=>'rt', c=>'rt', family=>'t', mode=>'r', variant=>'', params=>['df'], defaults=>[Any]),
  %(name=>'dbinom', c=>'dbinom', family=>'binom', mode=>'d', variant=>'', params=>['x','size','prob'], defaults=>[Any,Any,Any]),
  %(name=>'pbinom', c=>'pbinom', family=>'binom', mode=>'p', variant=>'', params=>['q','size','prob'], defaults=>[Any,Any,Any]),
  %(name=>'qbinom', c=>'qbinom', family=>'binom', mode=>'q', variant=>'', params=>['p','size','prob'], defaults=>[Any,Any,Any]),
  %(name=>'rbinom', c=>'rbinom', family=>'binom', mode=>'r', variant=>'', params=>['size','prob'], defaults=>[Any,Any]),
  %(name=>'dcauchy', c=>'dcauchy', family=>'cauchy', mode=>'d', variant=>'', params=>['x','location','scale'], defaults=>[Any,0,1]),
  %(name=>'pcauchy', c=>'pcauchy', family=>'cauchy', mode=>'p', variant=>'', params=>['q','location','scale'], defaults=>[Any,0,1]),
  %(name=>'qcauchy', c=>'qcauchy', family=>'cauchy', mode=>'q', variant=>'', params=>['p','location','scale'], defaults=>[Any,0,1]),
  %(name=>'rcauchy', c=>'rcauchy', family=>'cauchy', mode=>'r', variant=>'', params=>['location','scale'], defaults=>[0,1]),
  %(name=>'dexp', c=>'dexp', family=>'exp', mode=>'d', variant=>'', params=>['x','rate'], defaults=>[Any,1]),
  %(name=>'pexp', c=>'pexp', family=>'exp', mode=>'p', variant=>'', params=>['q','rate'], defaults=>[Any,1]),
  %(name=>'qexp', c=>'qexp', family=>'exp', mode=>'q', variant=>'', params=>['p','rate'], defaults=>[Any,1]),
  %(name=>'rexp', c=>'rexp', family=>'exp', mode=>'r', variant=>'', params=>['rate'], defaults=>[1]),
  %(name=>'dgeom', c=>'dgeom', family=>'geom', mode=>'d', variant=>'', params=>['x','prob'], defaults=>[Any,Any]),
  %(name=>'pgeom', c=>'pgeom', family=>'geom', mode=>'p', variant=>'', params=>['q','prob'], defaults=>[Any,Any]),
  %(name=>'qgeom', c=>'qgeom', family=>'geom', mode=>'q', variant=>'', params=>['p','prob'], defaults=>[Any,Any]),
  %(name=>'rgeom', c=>'rgeom', family=>'geom', mode=>'r', variant=>'', params=>['prob'], defaults=>[Any]),
  %(name=>'dhyper', c=>'dhyper', family=>'hyper', mode=>'d', variant=>'', params=>['x','m','n','k'], defaults=>[Any,Any,Any,Any]),
  %(name=>'phyper', c=>'phyper', family=>'hyper', mode=>'p', variant=>'', params=>['q','m','n','k'], defaults=>[Any,Any,Any,Any]),
  %(name=>'qhyper', c=>'qhyper', family=>'hyper', mode=>'q', variant=>'', params=>['p','m','n','k'], defaults=>[Any,Any,Any,Any]),
  %(name=>'rhyper', c=>'rhyper', family=>'hyper', mode=>'r', variant=>'', params=>['m','n','k'], defaults=>[Any,Any,Any]),
  %(name=>'dnbinom', c=>'dnbinom', family=>'nbinom', mode=>'d', variant=>'', params=>['x','size','prob'], defaults=>[Any,Any,Any]),
  %(name=>'pnbinom', c=>'pnbinom', family=>'nbinom', mode=>'p', variant=>'', params=>['q','size','prob'], defaults=>[Any,Any,Any]),
  %(name=>'qnbinom', c=>'qnbinom', family=>'nbinom', mode=>'q', variant=>'', params=>['p','size','prob'], defaults=>[Any,Any,Any]),
  %(name=>'rnbinom', c=>'rnbinom', family=>'nbinom', mode=>'r', variant=>'', params=>['size','prob'], defaults=>[Any,Any]),
  %(name=>'dpois', c=>'dpois', family=>'pois', mode=>'d', variant=>'', params=>['x','lambda'], defaults=>[Any,Any]),
  %(name=>'ppois', c=>'ppois', family=>'pois', mode=>'p', variant=>'', params=>['q','lambda'], defaults=>[Any,Any]),
  %(name=>'qpois', c=>'qpois', family=>'pois', mode=>'q', variant=>'', params=>['p','lambda'], defaults=>[Any,Any]),
  %(name=>'rpois', c=>'rpois', family=>'pois', mode=>'r', variant=>'', params=>['lambda'], defaults=>[Any]),
  %(name=>'dweibull', c=>'dweibull', family=>'weibull', mode=>'d', variant=>'', params=>['x','shape','scale'], defaults=>[Any,Any,1]),
  %(name=>'pweibull', c=>'pweibull', family=>'weibull', mode=>'p', variant=>'', params=>['q','shape','scale'], defaults=>[Any,Any,1]),
  %(name=>'qweibull', c=>'qweibull', family=>'weibull', mode=>'q', variant=>'', params=>['p','shape','scale'], defaults=>[Any,Any,1]),
  %(name=>'rweibull', c=>'rweibull', family=>'weibull', mode=>'r', variant=>'', params=>['shape','scale'], defaults=>[Any,1]),
  %(name=>'dlogis', c=>'dlogis', family=>'logis', mode=>'d', variant=>'', params=>['x','location','scale'], defaults=>[Any,0,1]),
  %(name=>'plogis', c=>'plogis', family=>'logis', mode=>'p', variant=>'', params=>['q','location','scale'], defaults=>[Any,0,1]),
  %(name=>'qlogis', c=>'qlogis', family=>'logis', mode=>'q', variant=>'', params=>['p','location','scale'], defaults=>[Any,0,1]),
  %(name=>'rlogis', c=>'rlogis', family=>'logis', mode=>'r', variant=>'', params=>['location','scale'], defaults=>[0,1]),
  %(name=>'dwilcox', c=>'dwilcox', family=>'wilcox', mode=>'d', variant=>'', params=>['x','m','n'], defaults=>[Any,Any,Any]),
  %(name=>'pwilcox', c=>'pwilcox', family=>'wilcox', mode=>'p', variant=>'', params=>['q','m','n'], defaults=>[Any,Any,Any]),
  %(name=>'qwilcox', c=>'qwilcox', family=>'wilcox', mode=>'q', variant=>'', params=>['p','m','n'], defaults=>[Any,Any,Any]),
  %(name=>'rwilcox', c=>'rwilcox', family=>'wilcox', mode=>'r', variant=>'', params=>['m','n'], defaults=>[Any,Any]),
  %(name=>'dsignrank', c=>'dsignrank', family=>'signrank', mode=>'d', variant=>'', params=>['x','n'], defaults=>[Any,Any]),
  %(name=>'psignrank', c=>'psignrank', family=>'signrank', mode=>'p', variant=>'', params=>['q','n'], defaults=>[Any,Any]),
  %(name=>'qsignrank', c=>'qsignrank', family=>'signrank', mode=>'q', variant=>'', params=>['p','n'], defaults=>[Any,Any]),
  %(name=>'rsignrank', c=>'rsignrank', family=>'signrank', mode=>'r', variant=>'', params=>['n'], defaults=>[Any]),
  %(name=>'dchisq', c=>'dnchisq', family=>'chisq', mode=>'d', variant=>'nchisq', params=>['x','df','ncp'], defaults=>[Any,Any,0]),
  %(name=>'pchisq', c=>'pnchisq', family=>'chisq', mode=>'p', variant=>'nchisq', params=>['q','df','ncp'], defaults=>[Any,Any,0]),
  %(name=>'qchisq', c=>'qnchisq', family=>'chisq', mode=>'q', variant=>'nchisq', params=>['p','df','ncp'], defaults=>[Any,Any,0]),
  %(name=>'rchisq', c=>'rnchisq', family=>'chisq', mode=>'r', variant=>'nchisq', params=>['df','ncp'], defaults=>[Any,0]),
  %(name=>'dbeta', c=>'dnbeta', family=>'beta', mode=>'d', variant=>'nbeta', params=>['x','shape1','shape2','ncp'], defaults=>[Any,Any,Any,0]),
  %(name=>'pbeta', c=>'pnbeta', family=>'beta', mode=>'p', variant=>'nbeta', params=>['q','shape1','shape2','ncp'], defaults=>[Any,Any,Any,0]),
  %(name=>'qbeta', c=>'qnbeta', family=>'beta', mode=>'q', variant=>'nbeta', params=>['p','shape1','shape2','ncp'], defaults=>[Any,Any,Any,0]),
  %(name=>'df', c=>'dnf', family=>'f', mode=>'d', variant=>'nf', params=>['x','df1','df2','ncp'], defaults=>[Any,Any,Any,0]),
  %(name=>'pf', c=>'pnf', family=>'f', mode=>'p', variant=>'nf', params=>['q','df1','df2','ncp'], defaults=>[Any,Any,Any,0]),
  %(name=>'qf', c=>'qnf', family=>'f', mode=>'q', variant=>'nf', params=>['p','df1','df2','ncp'], defaults=>[Any,Any,Any,0]),
  %(name=>'dt', c=>'dnt', family=>'t', mode=>'d', variant=>'nt', params=>['x','df','ncp'], defaults=>[Any,Any,0]),
  %(name=>'pt', c=>'pnt', family=>'t', mode=>'p', variant=>'nt', params=>['q','df','ncp'], defaults=>[Any,Any,0]),
  %(name=>'qt', c=>'qnt', family=>'t', mode=>'q', variant=>'nt', params=>['p','df','ncp'], defaults=>[Any,Any,0]),
  %(name=>'dnbinom', c=>'dnbinom_mu', family=>'nbinom', mode=>'d', variant=>'nbinom_mu', params=>['x','size','mu'], defaults=>[Any,Any,Any]),
  %(name=>'pnbinom', c=>'pnbinom_mu', family=>'nbinom', mode=>'p', variant=>'nbinom_mu', params=>['q','size','mu'], defaults=>[Any,Any,Any]),
  %(name=>'qnbinom', c=>'qnbinom_mu', family=>'nbinom', mode=>'q', variant=>'nbinom_mu', params=>['p','size','mu'], defaults=>[Any,Any,Any]),
  %(name=>'rnbinom', c=>'rnbinom_mu', family=>'nbinom', mode=>'r', variant=>'nbinom_mu', params=>['size','mu'], defaults=>[Any,Any]),
  %(name=>'ptukey', c=>'ptukey', family=>'tukey', mode=>'p', variant=>'tukey', params=>['q','nranges','nmeans','df'], defaults=>[Any,1,Any,Any]),
  %(name=>'qtukey', c=>'qtukey', family=>'tukey', mode=>'q', variant=>'tukey', params=>['p','nranges','nmeans','df'], defaults=>[Any,1,Any,Any]),
  %(name=>'gamma', c=>'gammafn', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'lgamma', c=>'lgammafn', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'digamma', c=>'digamma', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'trigamma', c=>'trigamma', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'psigamma', c=>'psigamma', family=>'special', mode=>'s', variant=>'', params=>['x','deriv'], defaults=>[Any,0]),
  %(name=>'beta', c=>'beta', family=>'special', mode=>'s', variant=>'', params=>['a','b'], defaults=>[Any,Any]),
  %(name=>'lbeta', c=>'lbeta', family=>'special', mode=>'s', variant=>'', params=>['a','b'], defaults=>[Any,Any]),
  %(name=>'choose', c=>'choose', family=>'special', mode=>'s', variant=>'', params=>['n','k'], defaults=>[Any,Any]),
  %(name=>'lchoose', c=>'lchoose', family=>'special', mode=>'s', variant=>'', params=>['n','k'], defaults=>[Any,Any]),
  %(name=>'besselI', c=>'bessel_i', family=>'special', mode=>'s', variant=>'', params=>['x','nu','expon_scaled'], defaults=>[Any,Any,0]),
  %(name=>'besselJ', c=>'bessel_j', family=>'special', mode=>'s', variant=>'', params=>['x','nu'], defaults=>[Any,Any]),
  %(name=>'besselK', c=>'bessel_k', family=>'special', mode=>'s', variant=>'', params=>['x','nu','expon_scaled'], defaults=>[Any,Any,0]),
  %(name=>'besselY', c=>'bessel_y', family=>'special', mode=>'s', variant=>'', params=>['x','nu'], defaults=>[Any,Any]),
  %(name=>'round', c=>'fround', family=>'special', mode=>'s', variant=>'', params=>['x','digits'], defaults=>[Any,0]),
  %(name=>'signif', c=>'fprec', family=>'special', mode=>'s', variant=>'', params=>['x','digits'], defaults=>[Any,6]),
  %(name=>'trunc', c=>'ftrunc', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'sign', c=>'sign', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'sinpi', c=>'sinpi', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'cospi', c=>'cospi', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'tanpi', c=>'Rtanpi', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'log1pmx', c=>'log1pmx', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'log1pexp', c=>'log1pexp', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'log1mexp', c=>'log1mexp', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'lgamma1p', c=>'lgamma1p', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'logspace_add', c=>'logspace_add', family=>'special', mode=>'s', variant=>'', params=>['logx','logy'], defaults=>[Any,Any]),
  %(name=>'logspace_sub', c=>'logspace_sub', family=>'special', mode=>'s', variant=>'', params=>['logx','logy'], defaults=>[Any,Any]),
  %(name=>'pow1p', c=>'pow1p', family=>'special', mode=>'s', variant=>'', params=>['x','y'], defaults=>[Any,Any]),
  %(name=>'abs', c=>'fabs', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'sqrt', c=>'sqrt', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'exp', c=>'exp', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'log', c=>'log', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'log1p', c=>'log1p', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'expm1', c=>'expm1', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'floor', c=>'floor', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
  %(name=>'ceiling', c=>'ceil', family=>'special', mode=>'s', variant=>'', params=>['x'], defaults=>[Any]),
 ]
}
