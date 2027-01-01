/* Far tails and extreme parameters of the distributions with closed forms,
 * where Mathlib overflows, underflows or multiplies a rounding error by the
 * size of an exponent. GPL-2-or-later. Included by bridge.c after
 * distributions.h. Ordinary arguments still go to Mathlib. */

static int positive(double v) { return v>0 && isfinite(v); }
/* (x - location) / scale in double-double; zero when it does not apply. */
static int standardise(dd x,double location,double scale,dd *z) {
    if(!(isfinite(x.hi) && isfinite(location) && positive(scale))) return 0;
    if(!(fabs(x.hi)<1e290 && fabs(location)<1e290 && scale<1e290)) return 0;
    *z=divide(sub(x,dd_of(location)),dd_of(scale));
    return fabs(z->hi)<1e150 && isfinite(z->lo);
}
/* A distribution function known at z.hi, moved on by z.lo. */
static double moved(double value,double log_density,double dz,int lower,int logp) {
    double change=exp(logp ? log_density-value : log_density)*dz;
    return isfinite(change) ? value+(lower ? change : -change) : value;
}

/* ---- Normal, log-normal and logistic ---------------------------------- */

static dd neg_square_half(dd z) { return neg(scale2(mul(z,z),-1)); }
static double rk_dnorm(double x,double mean,double sd,int logp) {
    dd z;
    if(!(standardise(dd_of(x),mean,sd,&z) && fabs(z.hi)>5)) return dnorm(x,mean,sd,logp);
    return from_log(sub(neg_square_half(z),add(DD_HALF_LN_2PI,ln_dd(dd_of(sd)))),logp);
}
static double standard_normal(dd z,int lower,int logp) {
    return moved(pnorm(z.hi,0,1,lower,logp),dnorm(z.hi,0,1,1),z.lo,lower,logp);
}
static double rk_pnorm(double x,double mean,double sd,int lower,int logp) {
    dd z;
    if(!(standardise(dd_of(x),mean,sd,&z) && fabs(z.hi)>5)) return pnorm(x,mean,sd,lower,logp);
    return standard_normal(z,lower,logp);
}
/* The upper tail by symmetry, so that 1 - p is never formed. */
static double rk_qnorm(double p,double mean,double sd,int lower,int logp) {
    if(!lower && !logp && p>0 && p<1 && isfinite(mean) && positive(sd))
        return mean-sd*qnorm(p,0,1,1,0);
    return qnorm(p,mean,sd,lower,logp);
}
/* ln x is needed beyond double precision when sdlog is small. */
static int standard_log(double x,double meanlog,double sdlog,dd *z) {
    if(!(positive(x) && x>1e-300)) return 0;
    if(!standardise(ln_dd(dd_of(x)),meanlog,sdlog,z)) return 0;
    return fabs(z->hi)>5 || sdlog<0.01;
}
static double rk_dlnorm(double x,double meanlog,double sdlog,int logp) {
    dd z;
    if(!standard_log(x,meanlog,sdlog,&z)) return dlnorm(x,meanlog,sdlog,logp);
    dd norm=add(DD_HALF_LN_2PI,add(ln_dd(dd_of(sdlog)),ln_dd(dd_of(x))));
    return from_log(sub(neg_square_half(z),norm),logp);
}
static double rk_plnorm(double x,double meanlog,double sdlog,int lower,int logp) {
    dd z;
    if(!standard_log(x,meanlog,sdlog,&z)) return plnorm(x,meanlog,sdlog,lower,logp);
    return standard_normal(z,lower,logp);
}
static double rk_dlogis(double x,double location,double scale,int logp) {
    dd z;
    if(!(standardise(dd_of(x),location,scale,&z) && fabs(z.hi)>5))
        return dlogis(x,location,scale,logp);
    if(z.hi<0) z=neg(z);
    dd l=sub(neg(z),ln_dd(dd_of(scale)));
    return from_log(sub(l,dd_of(2*log1p(exp(-z.hi)))),logp);
}
static double rk_plogis(double x,double location,double scale,int lower,int logp) {
    dd z;
    if(!(standardise(dd_of(x),location,scale,&z) && fabs(z.hi)>5))
        return plogis(x,location,scale,lower,logp);
    return moved(plogis(z.hi,0,1,lower,logp),dlogis(z.hi,0,1,1),z.lo,lower,logp);
}

/* ---- Cauchy ----------------------------------------------------------- */

/* Beyond 1e9 scales, 1 + z^2 is z^2, and z^2 itself may overflow. */
static int far_out(double x,double location,double scale) {
    return !isnan(x) && isfinite(location) && positive(scale) && fabs(x-location)>1e9*scale;
}
static double rk_dcauchy(double x,double location,double scale,int logp) {
    double d=fabs(x-location);
    if(!(far_out(x,location,scale) && isfinite(d))) return dcauchy(x,location,scale,logp);
    dd l=sub(ln_dd(dd_of(scale)),add(ln_dd(DD_PI),scale2(ln_dd(dd_of(d)),1)));
    return from_log(l,logp);
}
static double rk_pcauchy(double x,double location,double scale,int lower,int logp) {
    if(!far_out(x,location,scale)) return pcauchy(x,location,scale,lower,logp);
    double d=x-location;
    int small=lower ? d<0 : d>0;
    /* ln of the small tail, scale / (pi |d|) */
    double t=isfinite(d) ? sub(ln_dd(dd_of(scale)),add(ln_dd(DD_PI),ln_dd(dd_of(fabs(d))))).hi
                         : -INFINITY;
    if(small) return logp ? t : exp(t);
    return logp ? log1p(-exp(t)) : -expm1(t);
}

/* ---- Weibull and exponential ------------------------------------------ */

/* (x / scale)^shape through its logarithm, which is returned in *log_power. */
static int weibull_power(double x,double shape,double scale,dd *log_ratio,dd *log_power) {
    if(!(positive(x) && positive(shape) && positive(scale) && x>1e-300 && scale>1e-300 &&
         shape<1e200)) return 0;
    *log_ratio=sub(ln_dd(dd_of(x)),ln_dd(dd_of(scale)));
    *log_power=mul(dd_of(shape),*log_ratio);
    return 1;
}
static double rk_dweibull(double x,double shape,double scale,int logp) {
    dd ratio,power;
    if(!weibull_power(x,shape,scale,&ratio,&power)) return dweibull(x,shape,scale,logp);
    if(power.hi>709) return logp ? -INFINITY : 0;
    dd l=sub(ln_dd(dd_of(shape)),ln_dd(dd_of(scale)));
    l=add(l,sub(mul(two_sum(shape,-1),ratio),exp_dd(power)));
    return from_log(l,logp);
}
static double rk_pweibull(double x,double shape,double scale,int lower,int logp) {
    dd ratio,power;
    if(!weibull_power(x,shape,scale,&ratio,&power)) return pweibull(x,shape,scale,lower,logp);
    dd h=power.hi>709 ? dd_of(INFINITY) : exp_dd(power);
    if(!lower) {
        if(logp) return -h.hi;
        return isfinite(h.hi) ? from_log(neg(h),0) : 0;
    }
    /* 1 - exp(-h) is h itself when h is tiny. */
    if(logp) {
        if(power.hi<-40) return power.hi;
        return h.hi<M_LN2 ? log(-expm1(-h.hi)) : log1p(-exp(-h.hi));
    }
    if(power.hi<-40) return from_log(power,0);
    return isfinite(h.hi) ? -expm1(-h.hi)+exp(-h.hi)*h.lo : 1;
}
static double rk_dexp(double x,double scale,int logp) {
    if(!(positive(x) && positive(scale) && x>1e-300 && scale>1e-300)) return dexp(x,scale,logp);
    return rk_dweibull(x,1,scale,logp);
}
static double rk_pexp(double x,double scale,int lower,int logp) {
    if(!(positive(x) && positive(scale) && x>1e-300 && scale>1e-300)) return pexp(x,scale,lower,logp);
    return rk_pweibull(x,1,scale,lower,logp);
}
static double rk_qweibull(double p,double shape,double scale,int lower,int logp) {
    if(!(positive(shape) && positive(scale) && (logp ? p<0 && isfinite(p) : p>0 && p<1)))
        return qweibull(p,shape,scale,lower,logp);
    /* ln of -ln(upper tail probability), beyond double precision because a
     * small shape magnifies its error. */
    dd w;
    if(lower && logp && p<-40) w=dd_of(p);
    else {
        dd h;
        if(!lower) h=neg(logp ? dd_of(p) : ln_dd(dd_of(p)));
        else if(!logp) h=neg(log1p_dd(dd_of(-p)));
        else h=neg(p>-M_LN2 ? ln_dd(dd_of(-expm1(p))) : log1p_dd(neg(exp_dd(dd_of(p)))));
        if(!(h.hi>0 && isfinite(h.hi))) return qweibull(p,shape,scale,lower,logp);
        w=ln_dd(h);
    }
    /* A tiny shape sends the quantile out of range. */
    double estimate=log(scale)+w.hi/shape;
    if(estimate>710) return INFINITY;
    if(estimate<-746) return 0;
    if(shape<1e-300) return qweibull(p,shape,scale,lower,logp);
    dd l=add(ln_dd(dd_of(scale)),divide(w,dd_of(shape)));
    return from_log(l,0);
}
static double rk_qexp(double p,double scale,int lower,int logp) {
    if(logp && lower && p<-40 && isfinite(p) && positive(scale))
        return from_log(add(ln_dd(dd_of(scale)),dd_of(p)),0);
    return qexp(p,scale,lower,logp);
}

/* ---- Geometric -------------------------------------------------------- */

static double rk_dgeom(double x,double prob,int logp) {
    if(!(count(x) && prob>1e-300 && prob<1)) return dgeom(x,prob,logp);
    return from_log(add(ln_dd(dd_of(prob)),mul(dd_of(x),log1p_dd(dd_of(-prob)))),logp);
}
static double rk_pgeom(double x,double prob,int lower,int logp) {
    if(!(x>=0 && x<1e15 && prob>1e-300 && prob<1)) return pgeom(x,prob,lower,logp);
    dd t=mul(two_sum(floor(x+1e-7),1),log1p_dd(dd_of(-prob)));
    if(!lower) return logp ? t.hi : from_log(t,0);
    if(logp) return t.hi>-M_LN2 ? log(-expm1(t.hi)) : log1p(-exp(t.hi));
    return -expm1(t.hi)-exp(t.hi)*t.lo;
}
