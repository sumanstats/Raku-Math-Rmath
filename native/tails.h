#include <float.h>
/* Accurate versions of functions whose Mathlib algorithms lose the tails.
 * GPL-2-or-later. Included by bridge.c; the vendored sources stay unchanged.
 * Each function falls back to Mathlib for arguments it does not cover. */

/* Central Student t quantile: the median is exactly 0, and for fewer than one
 * degree of freedom the far tail uses the leading term of the tail
 * probability, where Mathlib's search overflows to infinity. */
static double rk_qt(double p,double df,int lower,int logp) {
    if(!(df>0) || !(logp ? p<0 : p>0 && p<1)) return qt(p,df,lower,logp);
    if(p==(logp ? -M_LN2 : 0.5)) return isnan(qt(p,df,lower,logp)) ? NAN : 0;
    /* Near the median, p - 1/2 is exact and two terms of the inverse series
     * are enough: t = u + (df + 1) u^3 / (6 df), u = (p - 1/2) / density(0). */
    if(!logp && fabs(p-0.5)<1e-4 && df>0.1) {
        double u=(lower ? p-0.5 : 0.5-p)/dt(0,df,0);
        return u*(1+(1+1/df)*u*u/6);
    }
    if(df<1) {
        double direct=logp ? p : log(p);                 /* the tail given */
        double other=logp ? log1mexp(-p) : log1p(-p);    /* and its complement */
        int small_is_given=direct<other;
        double tail=small_is_given ? direct : other;
        int upper=small_is_given ? !lower : lower;
        /* P(T > t) = I_z(df/2, 1/2) / 2 with z = df / (df + t^2). */
        double a=df/2, logz=(tail+M_LN2+log(a)+lbeta(a,0.5))/a;
        if(logz<-40) {
            double t=exp((log(df)-logz)/2);
            return upper ? t : -t;
        }
    }
    double t=qt(p,df,lower,logp);
    if(isnan(t)) return t;
    if(df<1 && t!=0 && isfinite(t)) {
        /* Mathlib stops early here: two Newton steps on the smaller tail. */
        int upper=t>0;
        double direct=logp ? p : log(p), other=logp ? log1mexp(-p) : log1p(-p);
        double target=(upper==!lower) ? direct : other;
        for(int i=0;i<2;i++) {
            double tail=pt(t,df,!upper,1), density=dt(t,df,1);
            double step=(tail-target)*exp(tail-density);
            double next=upper ? t+step : t-step;
            if(isfinite(next) && fabs(step)<1e-3*fabs(t)) t=next;
        }
    }
    return t;
}

/* Arguments that C would convert to an integer out of range, which gives a
 * different answer on each processor. */
static double rk_signif(double x,double digits) {
    return digits>22 && isfinite(digits) && !isnan(x) ? x : fprec(x,digits);
}

/* R searches for a large negative binomial quantile in steps, which does not
 * end where the distribution function is flat to rounding. Bisection always
 * ends. It applies to quantiles above 1e5, with R's definition and fuzz. */
static int nbinom_bisect(double p,double size,double second,int by_mu,int lower,int logp,double *y) {
    if(!(size>0 && isfinite(size) && second>0 && (by_mu ? isfinite(second) : second<1))) return 0;
    if(logp ? !(p<0 && p>-INFINITY) : !(p>0 && p<1)) return 0;
    double e=DBL_EPSILON;
    /* Near 1 the distribution function is flat to rounding; the other tail,
     * with 1 - p exact, still tells the quantiles apart. */
    if(!logp && p>0.5) { p=1-p; lower=!lower; }
    if(logp) p*=lower && p>-DBL_MAX ? 1+2*e : 1-2*e;
    else if(lower) p*=1-8*e;
    else if(1-p>32*e) p*=1+8*e;
    double low=1e5, high=2e5;
#define REACHED(at) (by_mu ? (lower ? pnbinom_mu(at,size,second,lower,logp)>=p : pnbinom_mu(at,size,second,lower,logp)<p) \
                          : (lower ? pnbinom(at,size,second,lower,logp)>=p : pnbinom(at,size,second,lower,logp)<p))
    if(REACHED(low)) return 0;
    while(!REACHED(high)) {
        low=high;
        high*=16;
        if(!(high<1e300)) return 0;
    }
    while(high-low>fmax(1,high*1e-15)) {
        double middle=floor(high>4*low ? sqrt(low)*sqrt(high) : low+(high-low)/2);
        if(!(middle>low && middle<high)) break;
        if(REACHED(middle)) high=middle; else low=middle;
    }
#undef REACHED
    *y=high;
    return 1;
}
/* For a vanishing prob, X * prob / (1 - prob) is a gamma variable to double
 * precision. */
/* A distribution narrower than the spacing of doubles around its mean has
 * every quantile there; R's search need not end for it. */
static int inside(double p,int logp) { return logp ? p<0 && isfinite(p) : p>0 && p<1; }
static double rk_qnbinom(double p,double size,double prob,int lower,int logp) {
    if(prob>0 && prob<1 && isfinite(size) && size*(1-prob)>1e40 && inside(p,logp))
        return size*((1-prob)/prob);
    if(prob>0 && prob<1e-17 && size>0 && isfinite(size)) {
        double y=qgamma(p,size,1,lower,logp)/prob;
        if(y>1e20) return y;
    }
    double y;
    if(nbinom_bisect(p,size,prob,0,lower,logp,&y)) return y;
    return qnbinom(p,size,prob,lower,logp);
}
static double rk_qnbinom_mu(double p,double size,double mu,int lower,int logp) {
    if(size>1e40 && mu>1e40 && isfinite(size) && isfinite(mu) && inside(p,logp)) return mu;
    if(size>0 && isfinite(size) && isfinite(mu) && size/(size+mu)<1e-17) {
        double y=qgamma(p,size,1,lower,logp)*(mu/size);
        if(y>1e20) return y;
    }
    double y;
    if(nbinom_bisect(p,size,mu,1,lower,logp,&y)) return y;
    return qnbinom_mu(p,size,mu,lower,logp);
}

/* log of a sum of positive terms given as logarithms. */
typedef struct { double top,sum; } LogSum;
static void log_add(LogSum *s,double x) {
    if(x==-INFINITY) return;
    if(x>s->top) { s->sum=s->sum*exp(s->top-x)+1; s->top=x; }
    else s->sum+=exp(x-s->top);
}
static double log_total(const LogSum *s) { return s->top+log(s->sum); }

/* ---- Noncentral chi-squared and beta: Poisson mixtures --------------- */

/* So far beyond both parameters that ln of the density and of the upper tail
 * is -x / 2 to double precision. */
static int chi_far(double x,double df,double ncp) {
    return x>1e100 && isfinite(x) && df>=0 && ncp>0 && x>1e40*(df+ncp);
}

#define NCP_LIMIT 1e6
typedef struct { double half,x,y,a,b,df; int kind,lower; } Mixture;
static double mixture_term(const Mixture *m,double j) {
    double weight=dpois(j,m->half,1);
    if(m->kind==0) return weight+dchisq(m->x,m->df+2*j,1);
    if(m->kind==2) return weight+pchisq(m->x,m->df+2*j,m->lower,1);
    /* pbeta at y, or from the complement w = 1 - y when y is near 1. */
    return weight+(m->x<=0.5 ? rk_pbeta(m->x,m->a+j,m->b,m->lower,1)
                             : rk_pbeta(m->y,m->b,m->a+j,!m->lower,1));
}
/* Sum from the centre of the Poisson weights outwards until the terms are
 * falling and negligible. Returns the logarithm. */
static double mixture_sum(const Mixture *m) {
    /* With a huge ncp only a tiny x is left to the mixture; its terms peak far
     * below the Poisson weights. */
    double centre=floor(m->half);
    if(m->half>NCP_INTEGRAL/2)
        centre=floor(fmax(0,chi_root(m->x,m->df,2*m->half)-(m->df/2-1))/2);
    LogSum s={-INFINITY,0};
    log_add(&s,mixture_term(m,centre));
    for(int step=1;step>=-1;step-=2) {
        double previous=mixture_term(m,centre);
        for(double j=centre+step;j>=0 && fabs(j-centre)<2e6;j+=step) {
            double term=mixture_term(m,j);
            log_add(&s,term);
            if(isnan(term)) return term;
            if(term<=previous && (term<s.top-42 || term==-INFINITY)) break;
            previous=term;
        }
    }
    return s.sum>0 ? log_total(&s) : -INFINITY;
}

static double rk_dnchisq(double x,double df,double ncp,int logp) {
    if(chi_far(x,df,ncp)) return logp ? -x/2 : 0;
    if(chi_point(df,ncp) && !isnan(x)) {
        double r=x==df+ncp ? 1/sqrt(4*M_PI*(df/2+ncp)) : 0;
        return logp ? log(r) : r;
    }
    if(chi_huge(x,df,ncp)) {
        Chi c={df,ncp};
        return from_log(chi_log_density(dd_of(x),&c),logp);
    }
    if(!(x>0 && isfinite(x) && df>=0 && df<NCP_MAX && ncp>0 && ncp<NCP_MAX))
        return dnchisq(x,df,ncp,logp);
    Mixture m={ncp/2,x,0,0,0,df,0,1};
    double r=mixture_sum(&m);
    return logp ? r : exp(r);
}

static double nchisq_log(double x,double df,double ncp,int lower) {
    if(chi_huge(x,df,ncp)) return fmin(0,chi_huge_log(x,df,ncp,lower));
    Mixture m={ncp/2,x,0,0,0,df,2,lower};
    double r=mixture_sum(&m);
    return r>0 ? 0 : r;
}
static int nchisq_covers(double df,double ncp) {
    return df>=0 && df<NCP_MAX && ncp>0 && ncp<NCP_MAX;
}
static double rk_pnchisq(double x,double df,double ncp,int lower,int logp) {
    if(chi_far(x,df,ncp)) return lower ? (logp ? 0 : 1) : (logp ? -x/2 : 0);
    if(chi_point(df,ncp) && !isnan(x)) {
        double mean=df+ncp, r=x<mean ? 0 : x>mean ? 1 : 0.5;
        if(!lower) r=1-r;
        return logp ? log(r) : r;
    }
    if(!(nchisq_covers(df,ncp) && x>0 && isfinite(x))) return pnchisq(x,df,ncp,lower,logp);
    double r=nchisq_log(x,df,ncp,lower);
    if(r>-M_LN2) {  /* near 1: take the complement of the small tail */
        double other=nchisq_log(x,df,ncp,!lower);
        return logp ? log1p(-exp(other)) : -expm1(other);
    }
    return logp ? r : exp(r);
}
static double rk_qnchisq(double p,double df,double ncp,int lower,int logp) {
    if(chi_point(df,ncp) && (logp ? p<0 && isfinite(p) : p>0 && p<1)) return df+ncp;
    if(!(nchisq_covers(df,ncp) && df>0 && (logp ? p<0 && isfinite(p) : p>0 && p<1)))
        return qnchisq(p,df,ncp,lower,logp);
    double direct=logp ? p : log(p), other=logp ? log1mexp(-p) : log1p(-p);
    if(other<direct) { lower=!lower; direct=other; }
    /* Solve for u = log x; f increases with u for either tail. */
#define F(u) ((lower ? 1 : -1)*(nchisq_log(exp(u),df,ncp,lower)-direct))
    /* A lower tail below that of the smallest double gives zero. */
    /* (measured at 1e-300, where x / 2 is still exact: near 0, P ~ x^(df/2)). */
    if(lower && direct<nchisq_log(1e-300,df,ncp,1)+df/2*(log(DBL_TRUE_MIN)-log(1e-300)))
        return 0;
    double mean=df+ncp, sd=sqrt(2*(df+2*ncp));
    if(mean>1e8) {
        /* ln x cannot resolve so narrow a distribution: search in sd. */
#define G(z) ((lower ? 1 : -1)*(nchisq_log(fmax(mean+(z)*sd,DBL_TRUE_MIN),df,ncp,lower)-direct))
        double a=-2,b=2,fa=G(a),fb=G(b);
        while(fa>0 && mean+a*sd>0) { b=a; fb=fa; a*=2; fa=G(a); }
        while(fb<0 && b<1e300) { a=b; fa=fb; b*=2; fb=G(b); }
        int side=0;
        for(int i=0;i<200 && b-a>4*DBL_EPSILON*fmax(fmax(fabs(a),fabs(b)),mean/sd);i++) {
            double z=isfinite(fa) && isfinite(fb) && fb!=fa ? b-fb*(b-a)/(fb-fa) : (a+b)/2;
            if(!(z>a && z<b) || i%20==19) z=(a+b)/2;
            double f=G(z);
            if(f==0) return mean+z*sd;
            if(f<0) { a=z; fa=f; if(side<0) fb/=2; side=-1; }
            else { b=z; fb=f; if(side>0) fa/=2; side=1; }
        }
#undef G
        return fmax(0,mean+(a+b)/2*sd);
    }
    double step=fmin(1,4*sqrt(2*(df+2*ncp))/(df+ncp));
    double lo=log(df+ncp)-step, hi=log(df+ncp)+step, flo=F(lo), fhi=F(hi);
    while(flo>0 && lo>-750) { hi=lo; fhi=flo; step*=2; lo-=step; flo=F(lo); }
    while(fhi<0 && hi<700) { lo=hi; flo=fhi; step*=2; hi+=step; fhi=F(hi); }
    if(flo>0) return 0;
    if(fhi<0) return INFINITY;
    int side=0;
    for(int i=0;i<200;i++) {
        double u=hi-fhi*(hi-lo)/(fhi-flo);
        if(!(u>lo && u<hi) || i%20==19) u=(lo+hi)/2;
        double f=F(u);
        if(f==0) return exp(u);
        if(f<0) { lo=u; flo=f; if(side<0) fhi/=2; side=-1; }
        else { hi=u; fhi=f; if(side>0) flo/=2; side=1; }
        if(hi-lo<=2*DBL_EPSILON*fmax(1,fabs(u))) break;
    }
#undef F
    return exp((lo+hi)/2);
}

static int nbeta_covers(double a,double b,double ncp) {
    return a>0 && b>0 && isfinite(a) && isfinite(b) && ncp>0 && isfinite(ncp) &&
           (fmax(fmax(a,b),ncp)<NCP_MAX || a>=1e40 || b>=1e40);
}
/* log of the cumulative probability at y, with w = 1 - y given separately. */
/* The mixture handles shapes above 1e6 only near the mean: far outside, its
 * terms rise for millions of steps. */
static int nbeta_near(double y,double a,double b,double ncp) {
    if(a<=1e6 && b<=1e6) return 1;
    double first=a+ncp/2, mean=first/(first+b);
    double sd=sqrt(mean*(b/(first+b))/(first+b+1)+ncp/2*(b/(first+b))*(b/(first+b))/((first+b)*(first+b)));
    return fabs(y-mean)<=100*sd;
}
/* When one side of B = X / (X + Y) outweighs the other beyond measure, it is a
 * constant, and a single chi-squared or gamma tail remains. */
static int beta_lopsided(double y,double w,double a,double b,double ncp,int kind,double *result) {
    double A=a+ncp/2;
    if(!(ncp>0 && isfinite(A) && isfinite(b) && (A>=1e40 || b>=1e40) && y>0 && w>0)) return 0;
    if(b>1e10*A) {                          /* Y is 2b: X <= 2b y / w */
        double x=2*(b*(y/w));
        *result=kind<0 ? rk_dnchisq(x,2*a,ncp,1)+log(2*b)-2*log(w)
                       : rk_pnchisq(x,2*a,ncp,kind,1);
    } else if(A>1e10*b) {                   /* X is 2A: Y >= 2A w / y */
        double x=A*(w/y);
        *result=kind<0 ? dgamma(x,b,1,1)+log(A)-2*log(y) : pgamma(x,b,1,!kind,1);
    } else {                                /* both: narrower than doubles */
        double p=A/(A+b), sd=sqrt(p*(b/(A+b))/(A+b));
        double z=(y-p)/sd;
        *result=kind<0 ? dnorm(z,0,1,1)-log(sd) : pnorm(z,0,1,kind,1);
    }
    return 1;
}
/* With b huge, Y = 2 b G with G within 1 / sqrt(b) of 1, so B <= y is
 * X <= x G for x = 2 b y / w: a noncentral chi-squared tail and the term of the
 * variance of G. The integral over X would meet its singularity at 0. */
static int beta_steady(double y,double w,double a,double b,double ncp,int lower,double *result) {
    if(!(b>=1e14 && ncp<=NCP_INTEGRAL && y>0 && w>0)) return 0;
    double x=2*(b*(y/w)), A=a+ncp/2;
    if(!(x>1e-290 && x*x<1e-7*b && A*A<1e-7*b)) return 0;
    double tail=rk_pnchisq(x,2*a,ncp,lower,1), h=1e-5;
    if(isfinite(tail)) {
        double density=rk_dnchisq(x,2*a,ncp,1);
        double slope=(rk_dnchisq(x*(1+h),2*a,ncp,1)-rk_dnchisq(x*(1-h),2*a,ncp,1))/(2*h*x);
        double term=(x*x/(2*b))*slope*exp(density-tail);
        if(isfinite(term)) tail+=log1p(lower ? term : -term);
    }
    *result=fmin(0,tail);
    return 1;
}
/* For y so small that only the first term of the series in y is left:
 * ln P(B <= y) = -ncp / 2 + a ln y - ln(a B(a, b)). */
static int beta_first_term(double y,double a,double b,double ncp,int lower,double *result) {
    if(!(y>0 && y*(a+b)*(ncp+1)<1e-17)) return 0;
    dd norm=lbeta_dd(a,b);
    double l=-INFINITY;
    if(isfinite(norm.hi)) {
        dd sum=sub(sub(mul(dd_of(a),ln_dd(dd_of(y))),ln_dd(dd_of(a))),norm);
        l=sub(sum,dd_of(ncp/2)).hi;
    } else if(!(a*log(y)<-1e18)) return 0;
    *result=lower ? l : log1p(-exp(l));
    return 1;
}
static double nbeta_log(double y,double w,double a,double b,double ncp,int lower) {
    /* The ends, which the search reaches when no quantile is representable. */
    if(!(w>0)) return lower ? 0 : -INFINITY;
    if(!(y>0)) return lower ? -INFINITY : 0;
    double limit;
    if(beta_lopsided(y,w,a,b,ncp,lower,&limit)) return fmin(0,limit);
    if(beta_steady(y,w,a,b,ncp,lower,&limit)) return limit;
    if(beta_first_term(y,a,b,ncp,lower,&limit)) return limit;
    if(beta_huge(a,b,w/y,ncp)) return fmin(0,beta_huge_log(a,b,w/y,ncp,lower));
    if(!nbeta_near(y,a,b,ncp)) return fmin(0,beta_huge_log(a,b,w/y,ncp,lower));
    Mixture m={ncp/2,y,w,a,b,0,1,lower};
    double r=mixture_sum(&m);
    return r>0 ? 0 : r;
}
static double nbeta_cdf(double y,double w,double a,double b,double ncp,int lower,int logp) {
    double r=nbeta_log(y,w,a,b,ncp,lower);
    if(r>-M_LN2) {  /* near 1: take the complement of the small tail */
        double other=nbeta_log(y,w,a,b,ncp,!lower);
        return logp ? log1p(-exp(other)) : -expm1(other);
    }
    return logp ? r : exp(r);
}

/* 1 / (1 + exp(-u)), reaching subnormals and zero for very negative u. */
static double logistic(double u) { return u<0 ? exp(u)/(1+exp(u)) : 1/(1+exp(-u)); }

/* Solve cdf(u) = p for u = log(y / (1 - y)). The smaller tail is matched on
 * the log scale, so tiny probabilities keep full relative accuracy. */
static double nbeta_logit_quantile(double p,double a,double b,double ncp,int lower,int logp) {
    double direct=logp ? p : log(p), other=logp ? log1mexp(-p) : log1p(-p);
    if(other<direct) { lower=!lower; direct=other; }
    double lo=-1,hi=1;
    if(a>=1e14 || b>=1e14) {
        /* Start at the mean: R's qchisq() need not return here. */
        double start=log(a+ncp/2)-log(b);
        lo=start-1; hi=start+1;
    } else if(ncp>NCP_INTEGRAL) {
        /* Start at the numerator's mean over the denominator's quantile, and
         * step by the spread of the numerator. */
        double other_p=logp ? p : log(p);
        /* R's qchisq() takes seconds far out: use the leading term there. */
        double y=other_p>-700 ? qchisq(other_p,2*b,!lower,1)
                 : lower ? -2*other_p : 2*exp((other_p+lgammafn(b+1))/b);
        double mean=2*a+ncp;
        double width=fmax(1e-3,8*sqrt(2*(2*a+2*ncp))/mean);
        if(y>0 && isfinite(y)) { lo=log(mean/y)-width; hi=log(mean/y)+width; }
    }
    /* f increases with u for either tail. */
#define F(u) ((lower ? 1 : -1)*(nbeta_log(logistic(u),logistic(-(u)),a,b,ncp,lower)-direct))
    /* So far out that the quantile is 1 to double precision: do not search. */
    if(direct<-1e4 && !lower && nbeta_log(1-0x1p-53,0x1p-53,a,b,ncp,lower)>direct) return 1500;
    double flo=F(lo),fhi=F(hi);
    double grow=hi-lo;
    /* Beyond these the quantile is not representable: return the end. */
    lo=fmax(lo,-745); hi=fmin(hi,709);
    while(flo>0 && lo>-745) { hi=lo; fhi=flo; grow*=2; lo=fmax(-745,lo-grow); flo=F(lo); }
    while(fhi<0 && hi<709) { lo=hi; flo=fhi; grow*=2; hi=fmin(709,hi+grow); fhi=F(hi); }
    if(flo>0) return -1500;
    if(fhi<0) return 1500;
    int side=0;
    for(int i=0;i<200;i++) {
        /* Illinois: false position, halving the value at a stuck end. */
        double u=hi-fhi*(hi-lo)/(fhi-flo);
        if(!(u>lo && u<hi) || i%20==19) u=(lo+hi)/2;
        double f=F(u);
        if(f==0) return u;
        if(f<0) { lo=u; flo=f; if(side<0) fhi/=2; side=-1; }
        else { hi=u; fhi=f; if(side>0) flo/=2; side=1; }
        if(hi-lo<=2*DBL_EPSILON*fmax(1,fabs(u))) break;
    }
#undef F
    return (lo+hi)/2;
}

/* R computes qf as 1/qbeta(..) - 1, which cancels when the quantile is small
 * (qf(1e-10, 1, 1) gave 0). There the other beta variable is small and can be
 * used directly. */
static double qf_first(double p,double df1,double df2,int lower,int logp) {
    if(df1>0 && df2>0 && df1<=4e5 && df2<=4e5 && (logp ? p<=0 : p>=0 && p<=1)) {
        double z=qbeta(p,df1/2,df2/2,lower,logp);
        if(z>=0 && z<=0.5) return z/(1-z)*(df2/df1);
    }
    return qf(p,df1,df2,lower,logp);
}
static double rk_qf(double p,double df1,double df2,int lower,int logp) {
    Quantile q={Q_F,df1,df2};
    double x=qf_first(p,df1,df2,lower,logp);
    return df1>0 && df2>0 && df1<1e15 && df2<1e15 ? refine(&q,x,p,lower,logp) : x;
}

static double rk_dnbeta(double x,double a,double b,double ncp,int logp) {
    double limit;
    if(x>0 && x<1 && beta_lopsided(x,1-x,a,b,ncp,-1,&limit)) return logp ? limit : exp(limit);
    if(!(x>0 && x<1 && beta_huge(a,b,(1-x)/x,ncp))) return dnbeta(x,a,b,ncp,logp);
    double r=beta_huge_integral(a,b,(1-x)/x,ncp,-1,log(x));
    return logp ? r : exp(r);
}
static double rk_pnbeta(double x,double a,double b,double ncp,int lower,int logp) {
    if(!(nbeta_covers(a,b,ncp) && x>0 && x<1)) return pnbeta(x,a,b,ncp,lower,logp);
    return nbeta_cdf(x,1-x,a,b,ncp,lower,logp);
}
static double rk_qnbeta(double p,double a,double b,double ncp,int lower,int logp) {
    if(!(nbeta_covers(a,b,ncp) && (logp ? p<0 && isfinite(p) : p>0 && p<1)))
        return qnbeta(p,a,b,ncp,lower,logp);
    return logistic(nbeta_logit_quantile(p,a,b,ncp,lower,logp));
}
static double rk_pnf(double x,double df1,double df2,double ncp,int lower,int logp) {
    if(!(nbeta_covers(df1/2,df2/2,ncp) && x>0 && isfinite(x))) return pnf(x,df1,df2,ncp,lower,logp);
    double r=x*(df1/df2);
    return nbeta_cdf(r/(1+r),1/(1+r),df1/2,df2/2,ncp,lower,logp);
}
static double rk_qnf(double p,double df1,double df2,double ncp,int lower,int logp) {
    if(!(nbeta_covers(df1/2,df2/2,ncp) && (logp ? p<0 && isfinite(p) : p>0 && p<1)))
        return qnf(p,df1,df2,ncp,lower,logp);
    return (df2/df1)*exp(nbeta_logit_quantile(p,df1/2,df2/2,ncp,lower,logp));
}

/* ---- Noncentral t: integral over the chi-squared variable ------------ */

/* T = (Z + ncp) / sqrt(W / df). Integrated over u = log W:
 * kind 0 lower tail, 1 upper tail, 2 density. */
typedef struct { double t,df,ncp; int kind; } NcT;
static double nct_log_integrand(const NcT *n,double u) {
    double w=exp(u), s=sqrt(w/n->df), z=n->t*s-n->ncp;
    double weight=dchisq(w,n->df,1)+u;
    if(n->kind==2) return weight+log(s)+dnorm(z,0,1,1);
    return weight+pnorm(z,0,1,n->kind==0,1);
}
/* 20-point Gauss-Legendre nodes and weights on (0, 1), positive half. */
static const double GAUSS_X[10]={0.07652652113349734,0.22778585114164508,0.37370608871541955,
    0.51086700195082710,0.63605368072651503,0.74633190646015080,0.83911697182221882,
    0.91223442825132591,0.96397192727791379,0.99312859918509492};
static const double GAUSS_W[10]={0.15275338713072585,0.14917298647260375,0.14209610931838205,
    0.13168863844917664,0.11819453196151842,0.10193011981724044,0.08327674157670475,
    0.06267204833410906,0.04060142980038694,0.01761400713915212};

/* log of the integral. The integrand has one peak: find it, cut both sides
 * where it has fallen by e^-45, and refine Gauss panels until stable. */
static double nct_log(const NcT *n) {
    double lo=-700, hi=log(n->df+80*sqrt(n->df)+2000);
    for(int i=0;i<120;i++) {
        double a=lo+(hi-lo)/3, b=hi-(hi-lo)/3;
        if(nct_log_integrand(n,a)<nct_log_integrand(n,b)) lo=a; else hi=b;
    }
    double peak=(lo+hi)/2, top=nct_log_integrand(n,peak);
    if(!isfinite(top)) return -INFINITY;
    double end[2];
    for(int side=0;side<2;side++) {
        int sign=side ? 1 : -1; double step=1e-4;
        while(step<2000 && nct_log_integrand(n,peak+sign*step)>top-45) step*=1.5;
        end[side]=peak+sign*step;
    }
    /* For very small df the left tail is extremely long: below w0 the normal
     * factor is constant, so that part is a chi-squared probability. */
    double below=-INFINITY, w0=fmax(1e-280,n->df*1e-36/fmax(1,n->t*n->t));
    if(end[0]<log(w0)) {
        end[0]=log(w0);
        if(n->kind!=2) below=pnorm(-n->ncp,0,1,n->kind==0,1)+pchisq(w0,n->df,1,1);
    }
    double previous=NAN, result=-INFINITY;
    for(int panels=8;panels<=4096;panels*=2) {
        double width=(end[1]-end[0])/panels;
        LogSum s={-INFINITY,0};
        for(int i=0;i<panels;i++) {
            double middle=end[0]+(i+0.5)*width;
            for(int k=0;k<10;k++) for(int sign=-1;sign<=1;sign+=2)
                log_add(&s,nct_log_integrand(n,middle+sign*GAUSS_X[k]*width/2)+log(GAUSS_W[k]*width/2));
        }
        if(below!=-INFINITY) log_add(&s,below);
        result=log_total(&s);
        if(!isfinite(result)) break;
        if(fabs(result-previous)<1e-14*fmax(1,fabs(result))) break;
        previous=result;
    }
    return result;
}
static int nct_covers(double df,double ncp) {
    /* Below a hundredth of a degree of freedom the integral does not settle. */
    return df>=0.01 && df<=1e7 && ncp!=0 && fabs(ncp)<=1e4;
}
/* log probability of the given tail; uses the complement of the other tail
 * when this one is close to 1. */
static double nct_tail(double t,double df,double ncp,int lower) {
    NcT n={t,df,ncp,lower?0:1};
    int extreme=student_extreme(t,df,ncp);
    /* Neither integral applies: use pnt() there. */
    if(!extreme && df<0.01) return pnt(t,df,ncp,lower,1);
    double r=extreme ? student_integral(t,df,ncp,!lower) : nct_log(&n);
    if(r>-M_LN2) {
        n.kind=lower?1:0;
        double other=extreme ? student_integral(t,df,ncp,lower) : nct_log(&n);
        r=log1mexp(-fmin(other,-DBL_MIN));
    }
    return r;
}
static double rk_pnt(double t,double df,double ncp,int lower,int logp) {
    /* Standalone pnt() returns 1 for a NaN argument. */
    if(isnan(t) || isnan(df) || isnan(ncp)) return t+df+ncp;
    if(!(ncp!=0 && (student_extreme(t,df,ncp) || nct_covers(df,ncp))))
        return pnt(t,df,ncp,lower,logp);
    double r=nct_tail(t,df,ncp,lower);
    return logp ? r : exp(r);
}
/* dnf() gives NaN at infinity, where the density is zero. */
static double rk_dnf(double x,double df1,double df2,double ncp,int logp) {
    if(x==INFINITY && df1>0 && df2>0 && ncp>=0 && isfinite(ncp)) return logp ? -INFINITY : 0;
    double scaled=x*(df1/df2);
    if(x>0 && isfinite(x) && beta_huge(df1/2,df2/2,1/scaled,ncp)) {
        double y=scaled/(1+scaled);
        double r=beta_huge_integral(df1/2,df2/2,1/scaled,ncp,-1,log(y));
        r+=log(df1/df2)-2*log1p(scaled);
        return logp ? r : exp(r);
    }
    return dnf(x,df1,df2,ncp,logp);
}
static double rk_dnt(double t,double df,double ncp,int logp) {
    if(ncp!=0 && student_extreme(t,df,ncp)) {
        double r=student_integral(t,df,ncp,2);
        return logp ? r : exp(r);
    }
    if(!(nct_covers(df,ncp) && fabs(t)<1e150)) return dnt(t,df,ncp,logp);
    NcT n={t,df,ncp,2};
    double r=nct_log(&n);
    return logp ? r : exp(r);
}
static double rk_qnt(double p,double df,double ncp,int lower,int logp) {
    /* The bounded search below also covers a vanishing df, where qnt() loops. */
    if(!(ncp!=0 && df>0 && isfinite(df) && isfinite(ncp) && (logp ? p<0 && isfinite(p) : p>0 && p<1)))
        return qnt(p,df,ncp,lower,logp);
    double direct=logp ? p : log(p), other=logp ? log1mexp(-p) : log1p(-p);
    if(other<direct) { lower=!lower; direct=other; }
    /* f increases with t for either tail. */
#define F(t) ((lower ? 1 : -1)*(nct_tail((t),df,ncp,lower)-direct))
    double step=fmax(1,fabs(ncp)/8), lo=ncp-step, hi=ncp+step, flo=F(lo), fhi=F(hi);
    while(flo>0 && lo>-DBL_MAX) { hi=lo; fhi=flo; step*=4; lo=fmax(-DBL_MAX,lo-step); flo=F(lo); }
    while(fhi<0 && hi<DBL_MAX) { lo=hi; flo=fhi; step*=4; hi=fmin(DBL_MAX,hi+step); fhi=F(hi); }
    if(flo>0) return -INFINITY;
    if(fhi<0) return INFINITY;
    int side=0;
    double wide=1e3*fmax(1,fabs(ncp));
    for(int i=0;i<200;i++) {
        double t;
        /* Across many orders of magnitude, halve in asinh(t). */
        if(hi/2-lo/2>wide) t=sinh((asinh(lo)+asinh(hi))/2);
        else {
            t=hi-fhi*(hi-lo)/(fhi-flo);
            if(!(t>lo && t<hi) || i%20==19) t=(lo+hi)/2;
        }
        double f=F(t);
        if(f==0) return t;
        if(f<0) { lo=t; flo=f; if(side<0) fhi/=2; side=-1; }
        else { hi=t; fhi=f; if(side>0) flo/=2; side=1; }
        if(hi-lo<=4*DBL_EPSILON*fmax(1,fabs(t))) break;
    }
#undef F
    return (lo+hi)/2;
}

/* ---- Discrete quantiles ------------------------------------------------ */

/* Mathlib widens p by a fixed factor, which near 0 and 1 is more than the gap
 * between neighbouring quantiles. Its answer is checked against the tail on
 * the smaller side, and moved if need be. */
enum { D_BINOM, D_POIS, D_NBINOM, D_NBINOM_MU, D_GEOM, D_HYPER };
typedef struct { int kind; double a,b,c; } Discrete;
static double discrete_tail(const Discrete *d,double k,int lower) {
    switch(d->kind) {
        case D_BINOM: return rk_pbinom(k,d->a,d->b,lower,1);
        case D_POIS: return rk_ppois(k,d->a,lower,1);
        case D_NBINOM: return rk_pnbinom(k,d->a,d->b,lower,1);
        case D_NBINOM_MU: return rk_pnbinom_mu(k,d->a,d->b,lower,1);
        case D_GEOM: return rk_pgeom(k,d->a,lower,1);
        default: return rk_phyper(k,d->a,d->b,d->c,lower,1);
    }
}
/* The smallest k in [first, last] whose tail has passed p, starting at guess. */
static double checked_quantile(const Discrete *d,double guess,double first,double last,
                               double p,int lower,int logp) {
    if(!((logp ? p<0 && isfinite(p) : p>0 && p<1) && guess>=0 && guess<0x1p50)) return guess;
    double t=logp ? p : log(p);
    if(t>-M_LN2) { t=logp ? log(-expm1(p)) : log1p(-p); lower=!lower; }
    /* Room for a probability that is exactly a step of the distribution. */
    double limit=lower ? t-1e-14*fmax(1,-t) : t+1e-14*fmax(1,-t);
    int unknown=0;
#define REACHED(k) ({ double v_=discrete_tail(d,(k),lower); unknown|=isnan(v_); lower ? v_>=limit : v_<=limit; })
    double k=fmin(fmax(guess,first),last), low, high, step=1;
    if(REACHED(k)) {
        high=k; low=k-1;
        while(low>=first && REACHED(low)) { high=low; step*=2; low=high-step; }
        low=fmax(low,first-1);
    } else {
        low=k; high=k+1;
        while(high<last && !REACHED(high) && high<0x1p51) { low=high; step*=2; high=low+step; }
        high=fmin(high,last);
    }
    while(high-low>1) {
        double middle=floor(low+(high-low)/2);
        if(REACHED(middle)) high=middle; else low=middle;
    }
#undef REACHED
    return unknown || high>=0x1p51 ? guess : high;
}
static int is_inner(double q) { return q>0 && q<1; }
static int is_positive(double v) { return v>0 && isfinite(v); }
static double rk_qbinom(double p,double n,double prob,int lower,int logp) {
    /* So far out Mathlib's search takes seconds, and the check below does not
     * need it: it starts at the mean. */
    int extreme=logp && p<-1e4 && isfinite(p) && is_positive(n) && n<0x1p50 && is_inner(prob);
    double r=extreme ? nearbyint(nearbyint(n)*prob) : qbinom(p,n,prob,lower,logp);
    if(!(is_positive(n) && is_inner(prob))) return r;
    Discrete d={D_BINOM,nearbyint(n),prob,0};
    return checked_quantile(&d,r,0,d.a,p,lower,logp);
}
static double rk_qpois(double p,double lambda,int lower,int logp) {
    double r=qpois(p,lambda,lower,logp);
    if(!is_positive(lambda)) return r;
    Discrete d={D_POIS,lambda,0,0};
    return checked_quantile(&d,r,0,INFINITY,p,lower,logp);
}
static double rk_qgeom(double p,double prob,int lower,int logp) {
    double r=qgeom(p,prob,lower,logp);
    if(!is_inner(prob)) return r;
    Discrete d={D_GEOM,prob,0,0};
    return checked_quantile(&d,r,0,INFINITY,p,lower,logp);
}
static double checked_qnbinom(double p,double size,double prob,int lower,int logp) {
    double r=rk_qnbinom(p,size,prob,lower,logp);
    if(!(is_positive(size) && is_inner(prob))) return r;
    Discrete d={D_NBINOM,size,prob,0};
    return checked_quantile(&d,r,0,INFINITY,p,lower,logp);
}
static double checked_qnbinom_mu(double p,double size,double mu,int lower,int logp) {
    double r=rk_qnbinom_mu(p,size,mu,lower,logp);
    if(!(is_positive(size) && is_positive(mu))) return r;
    Discrete d={D_NBINOM_MU,size,mu,0};
    return checked_quantile(&d,r,0,INFINITY,p,lower,logp);
}
static double checked_qhyper(double p,double red,double black,double n,int lower,int logp) {
    Limit l;
    if(!hyper_whole(nearbyint(red),nearbyint(black),nearbyint(n)) && (logp ? p<=0 : p>=0 && p<=1) &&
       hyper_binomial(nearbyint(red),nearbyint(black),nearbyint(n),&l))
        return l.offset+l.sign*rk_qbinom(p,l.trials,l.q,l.sign>0 ? lower : !lower,logp);
    Normal g;
    if(!hyper_whole(nearbyint(red),nearbyint(black),nearbyint(n)) && (logp ? p<0 && isfinite(p) : p>0 && p<1) &&
       hyper_normal(nearbyint(red),nearbyint(black),nearbyint(n),&g)) {
        double z=qnorm(p,0,1,lower,logp);
        if(fabs(z)<1e3) z+=g.skew/6*(z*z-1);
        return ceil(add(g.mean,dd_of(g.sd*z-0.5)).hi);
    }
    double r=rk_qhyper(p,red,black,n,lower,logp);
    double m=nearbyint(red), b=nearbyint(black), k=nearbyint(n);
    if(!(hyper_whole(m,b,k))) return r;
    Discrete d={D_HYPER,m,b,k};
    return checked_quantile(&d,r,fmax(0,k-b),fmin(k,m),p,lower,logp);
}
