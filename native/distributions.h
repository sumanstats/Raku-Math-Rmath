/* Densities that stay accurate for very large parameters, and quantiles that
 * stay accurate for probabilities close to 1. GPL-2-or-later. Included by
 * bridge.c after special.h. Edge cases and invalid input go to Mathlib. */

/* ---- Densities -------------------------------------------------------- */

/* The terms of a log density reach about 1e17 and cancel, so they are formed in
 * double-double. Parameters beyond 1e15 are left to Mathlib. */
static int usual(double v) { return v>1e-300 && v<1e16; }
static int count(double v) { return v>=0 && v<1e16 && v==floor(v); }
static double from_log(dd l,int logp) {
    if(logp) return l.hi;
    if(l.hi>709.78) return INFINITY;
    return l.hi<-708 ? exp(l.hi)*(1+l.lo) : exp_dd(l).hi;
}
static dd times(double a,dd b) { return mul(dd_of(a),b); }

static double rk_dpois(double x,double lambda,int logp) {
    if(!(count(x) && usual(lambda))) return dpois(x,lambda,logp);
    dd l=sub(times(x,ln_dd(dd_of(lambda))),dd_of(lambda));
    return from_log(sub(l,lgamma_pos(two_sum(x,1))),logp);
}
static double rk_dbinom(double x,double n,double p,int logp) {
    if(!(count(x) && count(n) && x<=n && p>1e-300 && p<1)) return dbinom(x,n,p,logp);
    dd l=sub(lgamma_pos(two_sum(n,1)),add(lgamma_pos(two_sum(x,1)),lgamma_pos(two_sum(n-x,1))));
    l=add(l,times(x,ln_dd(dd_of(p))));
    return from_log(add(l,times(n-x,log1p_dd(dd_of(-p)))),logp);
}
/* The negative binomial with ln p and ln (1 - p) given. */
static double nbinom_density(double x,double size,dd log_p,dd log_q,int logp) {
    dd l=sub(lgamma_pos(two_sum(size,x)),add(lgamma_pos(two_sum(x,1)),lgamma_pos(dd_of(size))));
    return from_log(add(l,add(times(size,log_p),times(x,log_q))),logp);
}
static double rk_dnbinom(double x,double size,double prob,int logp) {
    if(!(count(x) && usual(size) && prob>1e-300 && prob<1)) return dnbinom(x,size,prob,logp);
    return nbinom_density(x,size,ln_dd(dd_of(prob)),log1p_dd(dd_of(-prob)),logp);
}
static double rk_dnbinom_mu(double x,double size,double mu,int logp) {
    if(!(count(x) && usual(size) && usual(mu))) return dnbinom_mu(x,size,mu,logp);
    dd total=two_sum(size,mu);
    return nbinom_density(x,size,neg(log1p_dd(divide(dd_of(mu),dd_of(size)))),
                          sub(ln_dd(dd_of(mu)),ln_dd(total)),logp);
}
static dd gamma_log_density(double x,double shape,double scale) {
    dd ratio=divide(dd_of(x),dd_of(scale));
    dd l=sub(mul(two_sum(shape,-1),ln_dd(ratio)),ratio);
    return sub(l,add(lgamma_pos(dd_of(shape)),ln_dd(dd_of(scale))));
}
static double rk_dgamma(double x,double shape,double scale,int logp) {
    if(!(usual(x) && usual(shape) && usual(scale) && x/scale>1e-290 && x/scale<1e15))
        return dgamma(x,shape,scale,logp);
    return from_log(gamma_log_density(x,shape,scale),logp);
}
static double rk_dchisq(double x,double df_,int logp) {
    if(!(usual(x) && usual(df_))) return dchisq(x,df_,logp);
    return from_log(gamma_log_density(x,df_/2,2),logp);
}
static double rk_dbeta(double x,double a,double b,int logp) {
    if(!(x>1e-300 && x<1 && usual(a) && usual(b))) return dbeta(x,a,b,logp);
    dd norm=lbeta_dd(a,b);
    if(!isfinite(norm.hi)) return dbeta(x,a,b,logp);
    dd l=add(mul(two_sum(a,-1),ln_dd(dd_of(x))),mul(two_sum(b,-1),log1p_dd(dd_of(-x))));
    return from_log(sub(l,norm),logp);
}
static double rk_df(double x,double m,double n,int logp) {
    if(!(usual(x) && usual(m) && usual(n))) return df(x,m,n,logp);
    dd norm=lbeta_dd(m/2,n/2);
    dd ratio=divide(dd_of(m),dd_of(n)), scaled=times(x,ratio);
    if(!(isfinite(norm.hi) && scaled.hi<1e290)) return df(x,m,n,logp);
    dd l=add(times(m/2,ln_dd(ratio)),mul(two_sum(m/2,-1),ln_dd(dd_of(x))));
    l=sub(l,mul(two_sum(m/2,n/2),log1p_dd(scaled)));
    return from_log(sub(l,norm),logp);
}

/* ---- Beta tails ------------------------------------------------------- */

/* ln of a far tail of the beta distribution, by its continued fraction.
 * Mathlib's logarithmic form can be badly wrong there, or -Inf. */
static int log_beta_tail(double x,double a,double b,int lower,double *result) {
    if(!(x>1e-300 && x<1 && usual(a) && usual(b))) return 0;
    double mean=a/(a+b), sd=sqrt(mean*(b/(a+b))/(a+b+1));
    if(!(lower ? x<mean-5*sd : x>mean+5*sd)) return 0;
    double p=lower ? a : b, q=lower ? b : a, y=lower ? x : 1-x;
    if(!(y<(p+1)/(p+q+2))) return 0;
    dd norm=lbeta_dd(a,b);
    if(!isfinite(norm.hi)) return 0;
    /* Lentz's method. */
    double c=1, d=1-(p+q)*y/(p+1), h;
    if(d==0) d=1e-300;
    d=1/d; h=d;
    int done=0;
    for(int m=1;m<200000 && !done;m++) {
        double even=m*(q-m)*y/((p+2*m-1)*(p+2*m));
        double odd=-(p+m)*(p+q+m)*y/((p+2*m)*(p+2*m+1));
        for(int i=0;i<2;i++) {
            double term=i ? odd : even;
            d=1+term*d; if(d==0) d=1e-300; d=1/d;
            c=1+term/c; if(c==0) c=1e-300;
            h*=d*c;
        }
        done=fabs(d*c-1)<2e-16;
    }
    if(!(done && h>0)) return 0;
    dd l=add(times(a,ln_dd(dd_of(x))),times(b,log1p_dd(dd_of(-x))));
    l=sub(l,add(norm,ln_dd(dd_of(p))));
    *result=add(l,ln_dd(dd_of(h))).hi;
    return 1;
}
static dd expm1_dd(dd x);
/* A tail given as the logarithm l of one side, as the caller asks for it. */
static double either_side(dd l,int flip,int logp) {
    if(!flip) return from_log(l,logp);
    if(!logp) return neg(expm1_dd(l)).hi;
    return l.hi>-M_LN2 ? ln_dd(neg(expm1_dd(l))).hi : log1p(-exp(l.hi));
}
/* One shape huge and the other not: Mathlib switches to approximations there
 * that are good to five digits or so. The continued fraction in double-double,
 * on whichever side it converges, with x and y = 1 - x both given. */
static int beta_fraction(dd x,dd y,double a,double b,int lower,int logp,double *result) {
    if(!(usual(a) && usual(b) && x.hi>1e-300 && y.hi>1e-300)) return 0;
    dd norm=lbeta_dd(a,b);
    if(!isfinite(norm.hi)) return 0;
    int swap=x.hi>(a+1)/(a+b+2);
    dd z=swap ? y : x, other=swap ? x : y;
    double p=swap ? b : a, q=swap ? a : b;
    /* Lentz's method. */
    dd one={1,0}, total=two_sum(p,q), tiny={1e-300,0};
    dd c=one, d=sub(one,divide(mul(total,z),two_sum(p,1))), h;
    if(d.hi==0) d=tiny;
    d=divide(one,d); h=d;
    int done=0;
    for(int m=1;m<100000 && !done;m++) {
        dd twice=two_sum(p,2.0*m);
        dd even=divide(mul(mul(dd_of(m),two_sum(q,-m)),z),mul(sub(twice,one),twice));
        dd odd=neg(divide(mul(mul(two_sum(p,m),add(total,dd_of(m))),z),mul(twice,add(twice,one))));
        dd last=one;
        for(int i=0;i<2;i++) {
            dd term=i ? odd : even;
            d=add(one,mul(term,d)); if(d.hi==0) d=tiny;
            d=divide(one,d);
            c=add(one,divide(term,c)); if(c.hi==0) c=tiny;
            last=mul(d,c);
            h=mul(h,last);
        }
        done=fabs(sub(last,one).hi)<1e-26;
    }
    if(!(done && h.hi>0)) return 0;
    dd l=add(times(p,ln_dd(z)),times(q,ln_dd(other)));
    l=add(sub(l,add(norm,ln_dd(dd_of(p)))),ln_dd(h));
    *result=either_side(l,swap==(lower!=0),logp);
    return 1;
}
static int skewed_beta(dd x,dd y,double a,double b,int lower,int logp,double *result) {
    return fmax(a,b)>=1e5 && fmin(a,b)<1e5 && beta_fraction(x,y,a,b,lower,logp,result);
}
/* A log tail by the continued fraction: the far side itself, or the near side
 * as the complement of the far one. */
static int log_beta_either(double x,double a,double b,int lower,double *result) {
    if(log_beta_tail(x,a,b,lower,result)) return 1;
    double other;
    if(!log_beta_tail(x,a,b,!lower,&other)) return 0;
    *result=other>-M_LN2 ? log(-expm1(other)) : log1p(-exp(other));
    return 1;
}
static int huge_beta(double,double,double,int,int,double*);
static double rk_pbeta(double x,double a,double b,int lower,int logp) {
    double r;
    if(huge_beta(x,a,b,lower,logp,&r)) return r;
    if(x>0 && x<1 && skewed_beta(dd_of(x),two_sum(1,-x),a,b,lower,logp,&r)) return r;
    /* With a tiny shape Mathlib loses digits of a logarithm near 0. */
    if(logp && fmin(a,b)<1 && fmax(a,b)<1e5 && x>0 && x<1 &&
       beta_fraction(dd_of(x),two_sum(1,-x),a,b,lower,1,&r)) return r;
    if(logp && log_beta_either(x,a,b,lower,&r)) return r;
    return pbeta(x,a,b,lower,logp);
}

/* ---- Huge shapes ------------------------------------------------------- */

/* With both shapes large, integrate the density from x into the nearer tail by
 * Gauss-Legendre quadrature, over intervals that double. The log density is
 * taken relative to x, with the linear terms cancelled in double-double. */
static int huge_beta(double x,double a,double b,int lower,int logp,double *result) {
    static const double node[]={0.0950125098376374,0.2816035507792589,0.4580167776572274,
        0.6178762444026438,0.7554044083550030,0.8656312023878318,0.9445750230732326,0.9894009349916499};
    static const double weight[]={0.1894506104550685,0.1826034150449236,0.1691565193950025,
        0.1495959888165767,0.1246289712555339,0.0951585116824928,0.0622535239386479,0.0271524594117541};
    if(!(a>=1e5 && b>=1e5 && a<1e16 && b<1e16 && x>0 && x<1)) return 0;
    dd norm=lbeta_dd(a,b);
    if(!isfinite(norm.hi)) return 0;
    dd left=two_sum(a,-1), right=two_sum(b,-1), y=two_sum(1,-x);
    int below=x<a/(a+b);                       /* the tail that x points into */
    double side=below ? -1 : 1;
    double slope=sub(divide(left,dd_of(x)),divide(right,y)).hi*side;
    double width=1/fmax(fabs(slope),sqrt(left.hi/(x*x)+right.hi/(y.hi*y.hi)));
    double limit=below ? x : y.hi, from=0, sum=0;
    for(int k=0;k<80 && from<limit;k++) {
        double to=fmin(limit,from+width*(k<3 ? 1 : ldexp(1,k-3))), part=0;
        for(int i=0;i<8;i++) for(int sign=-1;sign<=1;sign+=2) {
            double t=(from+to)/2+sign*(to-from)/2*node[i];
            double g=left.hi*log1pmx(side*t/x)+right.hi*log1pmx(-side*t/y.hi)+slope*t;
            part+=weight[i]*exp(g);
        }
        part*=(to-from)/2; sum+=part; from=to;
        if(part<sum*1e-18) break;
    }
    dd l=add(mul(left,ln_dd(dd_of(x))),mul(right,log1p_dd(dd_of(-x))));
    l=add(sub(l,norm),ln_dd(dd_of(sum)));
    if(lower==below) *result=from_log(l,logp);
    else if(logp) *result=l.hi>-M_LN2 ? log(-expm1(l.hi)) : log1p(-exp(l.hi));
    else *result=-expm1(l.hi)-exp(l.hi)*l.lo;
    return 1;
}

/* The functions that Mathlib builds on pbeta, for the same far tails. */
static double rk_pbinom(double x,double n,double p,int lower,int logp) {
    double k=floor(x+1e-7), r;
    if(count(n) && count(k) && k<n && huge_beta(p,k+1,n-k,!lower,logp,&r)) return r;
    if(count(n) && count(k) && k<n && p>0 && p<1 &&
       skewed_beta(dd_of(p),two_sum(1,-p),k+1,n-k,!lower,logp,&r)) return r;
    if(logp && count(n) && count(k) && k<n && p>0 && p<1 &&
       log_beta_either(p,k+1,n-k,!lower,&r)) return r;
    return pbinom(x,n,p,lower,logp);
}
static double rk_pnbinom(double x,double size,double prob,int lower,int logp) {
    double k=floor(x+1e-7), r;
    if(count(k) && huge_beta(prob,size,k+1,lower,logp,&r)) return r;
    if(count(k) && prob>0 && prob<1 &&
       skewed_beta(dd_of(prob),two_sum(1,-prob),size,k+1,lower,logp,&r)) return r;
    if(logp && count(k) && prob>0 && prob<1 && fmin(size,k+1)<1 && fmax(size,k+1)<1e5 &&
       beta_fraction(dd_of(prob),two_sum(1,-prob),size,k+1,lower,1,&r)) return r;
    if(logp && count(k) && prob>0 && prob<1 && log_beta_either(prob,size,k+1,lower,&r)) return r;
    return pnbinom(x,size,prob,lower,logp);
}
static double rk_pnbinom_mu(double x,double size,double mu,int lower,int logp) {
    double k=floor(x+1e-7), r;
    if(count(k) && usual(size) && usual(mu)) {
        dd total=two_sum(size,mu);
        /* With p itself derived, only the double-double keeps it exact. */
        if(fmin(size,k+1)<1e5 &&
           beta_fraction(divide(dd_of(size),total),divide(dd_of(mu),total),size,k+1,lower,logp,&r))
            return r;
    }
    if(logp && count(k) && usual(size) && usual(mu) &&
       log_beta_either(size/(size+mu),size,k+1,lower,&r)) return r;
    return pnbinom_mu(x,size,mu,lower,logp);
}
static double rk_pf(double x,double m,double n,int lower,int logp) {
    double r;
    if(usual(x) && usual(m) && usual(n)) {
        dd s=times(x,divide(dd_of(m),dd_of(n)));
        if(s.hi<1e290) {
            dd total=add(dd_of(1),s), X=divide(s,total), Y=divide(dd_of(1),total);
            if(skewed_beta(X,Y,m/2,n/2,lower,logp,&r)) return r;
            if(huge_beta(X.hi,m/2,n/2,lower,logp,&r)) return r;
        }
    }
    if(logp && usual(x) && usual(m) && usual(n)) {
        double scaled=x*(m/n);
        /* I_z(m/2, n/2) with z = s / (1 + s), or its complement in 1 - z,
         * whichever argument is below one half, so that it is exact enough. */
        if(scaled<1 ? log_beta_tail(scaled/(1+scaled),m/2,n/2,lower,&r)
                    : log_beta_tail(1/(1+scaled),n/2,m/2,!lower,&r)) return r;
    }
    return pf(x,m,n,lower,logp);
}

/* ---- Quantiles -------------------------------------------------------- */

/* Mathlib rounds or fuzzes a probability near 1, which loses digits. The same
 * quantile, stated in the other tail, is refined from Mathlib's value by
 * Newton's method on the logarithm of the tail. */
typedef struct { int kind; double a,b; } Quantile;
enum { Q_GAMMA, Q_BETA, Q_F };
static double tail_of(const Quantile *q,double x,int lower) {
    if(q->kind==Q_GAMMA) return pgamma(x,q->a,q->b,lower,1);
    if(q->kind==Q_BETA) return rk_pbeta(x,q->a,q->b,lower,1);
    return rk_pf(x,q->a,q->b,lower,1);
}
static double density_of(const Quantile *q,double x) {
    if(q->kind==Q_GAMMA) return rk_dgamma(x,q->a,q->b,1);
    if(q->kind==Q_BETA) return rk_dbeta(x,q->a,q->b,1);
    return rk_df(x,q->a,q->b,1);
}
static double refine(const Quantile *q,double x,double p,int lower,int logp) {
    double top=q->kind==Q_BETA ? 1 : INFINITY;
    if(!(x>2.3e-308 && x<top && (logp ? p<0 && isfinite(p) : p>0 && p<1))) return x;
    /* The smaller tail, whose logarithm is known to full precision. */
    double target;
    if(logp) {
        if(p>-M_LN2) { target=log(-expm1(p)); lower=!lower; } else target=p;
    } else if(p>0.5) { target=log1p(-p); lower=!lower; } else target=log(p);
    double gap=tail_of(q,x,lower)-target;
    for(int i=0;i<100 && isfinite(gap) && fabs(gap)>2e-16*fmax(1,fabs(target));i++) {
        /* d log(tail) / d log(x), or / d log(1 - x) near a beta's upper end */
        int upper_end=q->kind==Q_BETA && x>0.5;
        double width=upper_end ? 1-x : x;
        double slope=exp(density_of(q,x)+log(width)-(gap+target));
        if(!(slope>0 && isfinite(slope))) break;
        double step=-gap/slope*(lower ? 1 : -1)*(upper_end ? -1 : 1);
        if(step>1) step=1; else if(step<-1) step=-1;
        int better=0;
        for(int half=0;half<6 && !better;half++,step/=2) {
            double next=upper_end ? x-width*expm1(step) : x+width*expm1(step);
            if(!(next>0 && next<top) || next==x) break;
            double other=tail_of(q,next,lower)-target;
            if(fabs(other)<fabs(gap)) { x=next; gap=other; better=1; }
        }
        if(!better) break;
    }
    return x;
}
static double rk_qgamma(double p,double shape,double scale,int lower,int logp) {
    Quantile q={Q_GAMMA,shape,scale};
    return refine(&q,qgamma(p,shape,scale,lower,logp),p,lower,logp);
}
static double rk_qchisq(double p,double df_,int lower,int logp) {
    Quantile q={Q_GAMMA,df_/2,2};
    return refine(&q,qchisq(p,df_,lower,logp),p,lower,logp);
}
static double rk_qbeta(double p,double a,double b,int lower,int logp) {
    Quantile q={Q_BETA,a,b};
    return refine(&q,qbeta(p,a,b,lower,logp),p,lower,logp);
}

/* ---- Hypergeometric --------------------------------------------------- */

/* ln C(n, k) for whole numbers 0 <= k <= n. */
static dd ln_choose(double n,double k) {
    return sub(lgamma_pos(two_sum(n,1)),
               add(lgamma_pos(two_sum(k,1)),lgamma_pos(two_sum(n-k,1))));
}
static int hyper_whole(double r,double b,double n) {
    return count(r) && count(b) && count(n) && r+b<1e15 && n<=r+b;
}
static dd hyper_log_density(double x,double r,double b,double n) {
    return sub(add(ln_choose(r,x),ln_choose(b,n-x)),ln_choose(r+b,n));
}
static double rk_dhyper(double x,double r,double b,double n,int logp) {
    if(!(hyper_whole(r,b,n) && count(x) && x<=r && x<=n && n-x<=b)) return dhyper(x,r,b,n,logp);
    return from_log(hyper_log_density(x,r,b,n),logp);
}
/* Populations of 1e15 and more, where Mathlib can loop for ever. When two of
 * the draws are almost never the same kind of item, X = offset + sign * Y with
 * Y binomial(trials, q), q <= 1/2. */
typedef struct { double offset,trials,q; int sign; } Limit;
static int hyper_binomial(double r,double b,double n,Limit *l) {
    r=nearbyint(r); b=nearbyint(b); n=nearbyint(n);       /* as Mathlib does */
    double total=r+b;
    if(!(r>=0 && b>=0 && n>=0 && total>=1e15 && isfinite(r) && isfinite(b) && n<=total)) return 0;
    /* The sum may overflow; the proportions do not. */
    double half=r/2+b/2, p=r/2/half, q=b/2/half, small=1e-16*fmin(total,DBL_MAX);
    if(n*n<small) {                              /* n draws with replacement */
        *l=r<=b ? (Limit){0,n,p,1} : (Limit){n,n,q,-1};
    } else if(r*r<small) {                       /* the roles of r and n swap */
        double rest=(r-n)+b;
        *l=n<=rest ? (Limit){0,r,n/total,1} : (Limit){r,r,rest/total,-1};
    } else if(b*b<small) {                       /* few of the other kind */
        double rest=(r-n)+b;
        *l=n<=rest ? (Limit){n,b,n/total,-1} : (Limit){n-b,b,rest/total,1};
    } else return 0;
    return 1;
}
/* Otherwise, with a standard deviation of 1e8 and more, X is normal once the
 * skewness is removed, and Mathlib would take for ever. */
typedef struct { dd mean; double sd,skew; } Normal;
static int hyper_normal(double r,double b,double n,Normal *g) {
    double total=r+b;
    if(!(r>=0 && b>=0 && n>=0 && total>=1e15 && isfinite(total) && n<=total &&
         r==floor(r) && b==floor(b) && n==floor(n))) return 0;
    double p=r/total, q=b/total, f=n/total;
    double variance=n*p*q*fmax(0,(total-n)/total);
    if(!(variance>=1e16 && isfinite(variance))) return 0;
    g->mean=mul(dd_of(n),divide(dd_of(r),two_sum(r,b)));
    g->sd=sqrt(variance);
    g->skew=(q-p)*(1-2*f)/g->sd;
    return 1;
}
/* The tail on the far side of the mean, summed from its largest term. */
static double rk_phyper(double x,double r,double b,double n,int lower,int logp) {
    double at=floor(x+1e-7);
    Limit l;
    /* The ends of the support, which Mathlib may only reach after a loop. */
    if(!hyper_whole(r,b,n) && isfinite(r) && isfinite(b) && isfinite(n)) {
        r=nearbyint(r); b=nearbyint(b); n=nearbyint(n);
    }
    if(r>=0 && b>=0 && n>=0 && isfinite(r) && isfinite(b) && isfinite(n) && n<=r+b &&
       r==floor(r) && b==floor(b) && n==floor(n) && (r+b>=1e15) && (at>=fmin(n,r) || at<fmax(0,n-b))) {
        int all=at>=fmin(n,r);
        return all==(lower!=0) ? (logp ? 0 : 1) : (logp ? -INFINITY : 0);
    }
    if(!hyper_whole(r,b,n) && isfinite(x) && hyper_binomial(r,b,n,&l)) {
        if(l.sign>0) return rk_pbinom(at-l.offset,l.trials,l.q,lower,logp);
        return rk_pbinom(l.offset-at-1,l.trials,l.q,!lower,logp);
    }
    Normal g;
    if(!hyper_whole(r,b,n) && isfinite(x) && hyper_normal(r,b,n,&g)) {
        double z=sub(two_sum(at,0.5),g.mean).hi/g.sd;
        if(fabs(z)<1e3) z-=g.skew/6*(z*z-1);
        return pnorm(z,0,1,lower,logp);
    }
    if(!(hyper_whole(r,b,n) && at>=fmax(0,n-b) && at<fmin(n,r))) return phyper(x,r,b,n,lower,logp);
    /* Sum the side that holds less than about half, to avoid cancellation. */
    int upward=at+0.5>=n*(r/(r+b));
    double j=upward ? at+1 : at, term=1, sum=0, carry=0;
    double first=j;
    for(long count_=0;;count_++) {
        if(count_>4000000) return phyper(x,r,b,n,lower,logp);
        double y=term-carry, next=sum+y; carry=(next-sum)-y; sum=next;
        double ratio=upward ? (r-j)/(j+1)*((n-j)/(b-n+j+1)) : j/(r-j+1)*((b-n+j)/(n-j+1));
        term*=ratio;
        if(!(term>sum*1e-18)) break;
        j+=upward ? 1 : -1;
    }
    dd tail=add(hyper_log_density(first,r,b,n),ln_dd(dd_of(sum)));
    if(lower!=upward) return from_log(tail,logp);
    if(logp) return tail.hi>-M_LN2 ? log(-expm1(tail.hi)) : log1p(-exp(tail.hi));
    return -expm1(tail.hi)-exp(tail.hi)*tail.lo;
}

/* ---- Rank statistics -------------------------------------------------- */

/* Mathlib subtracts a fixed 10 eps from p, which swallows tiny probabilities;
 * the tolerance here is relative. The distribution is found by bisection. */
typedef struct { int two_samples; double m,n; } Rank;
static double rank_cdf(const Rank *d,double q,int lower) {
    return d->two_samples ? pwilcox(q,d->m,d->n,lower,0) : psignrank(q,d->n,lower,0);
}
static double rank_quantile(const Rank *d,double top,double p,int lower) {
    double target=p*(lower ? 1-64*DBL_EPSILON : 1+64*DBL_EPSILON), low=-1, high=top;
    while(high-low>1) {
        double middle=floor(low+(high-low)/2), v=rank_cdf(d,middle,lower);
        if(lower ? v>=target : v<=target) high=middle; else low=middle;
    }
    return high;
}
static double rk_qsignrank(double p,double n,int lower,int logp) {
    double whole=nearbyint(n), v=logp ? exp(p) : p;
    if(!(whole>=1 && whole<1000 && v>0 && v<1)) return qsignrank(p,n,lower,logp);
    Rank d={0,0,whole};
    return rank_quantile(&d,whole*(whole+1)/2,v,lower);
}
static double rk_qwilcox(double p,double m,double n,int lower,int logp) {
    double a=nearbyint(m), b=nearbyint(n), v=logp ? exp(p) : p;
    if(!(a>=1 && b>=1 && a*b<1e6 && v>0 && v<1)) return qwilcox(p,m,n,lower,logp);
    Rank d={1,a,b};
    return rank_quantile(&d,a*b,v,lower);
}
