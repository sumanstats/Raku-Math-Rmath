/* Special functions that stay accurate where Mathlib loses digits: near zeros
 * and poles, for huge or tiny arguments, and through logarithms of large
 * values. GPL-2-or-later. Included by bridge.c; the vendored sources stay
 * unchanged. Arguments that are not covered go to Mathlib. */
#include "dd.h"

static const dd DD_LN2={0.69314718055994530942,2.3190468138462995842e-17};
static const dd DD_PI={3.141592653589793116,1.2246467991473532e-16};
static const dd DD_HALF_LN_2PI={0.91893853320467278,-3.8782941580672716e-17};

static dd dd_of(double x) { return (dd){x,0}; }
static dd neg(dd a) { return (dd){-a.hi,-a.lo}; }
static dd sub(dd a,dd b) { return add(a,neg(b)); }
static dd scale2(dd a,int e) { return (dd){ldexp(a.hi,e),ldexp(a.lo,e)}; }

/* e^a: reduce by ln 2, then by 2^9, sum the series of e^r - 1 and square up. */
static dd exp_dd(dd a) {
    if(isnan(a.hi)) return a;
    if(a.hi>709.79) return dd_of(INFINITY);
    if(a.hi<-746) return dd_of(0);
    double k=nearbyint(a.hi/DD_LN2.hi);
    dd r=scale2(sub(a,mul(DD_LN2,dd_of(k))),-9);
    dd term=r, sum=r;
    for(int i=2;i<=12;i++) { term=divide_by(mul(term,r),i); sum=add(sum,term); }
    for(int i=0;i<9;i++) sum=mul(sum,add(sum,dd_of(2)));
    return scale2(add(sum,dd_of(1)),(int)k);
}
/* ln a for a > 0: one Newton step on the exponential. */
static dd ln_dd(dd a) {
    int e; frexp(a.hi,&e);
    dd m=scale2(a,-e);
    double y=log(m.hi);
    dd c=sub(mul(m,exp_dd(dd_of(-y))),dd_of(1));
    dd r=add(dd_of(y),sub(c,dd_of(c.hi*c.hi/2)));
    return add(r,mul(DD_LN2,dd_of(e)));
}
/* ln(1 + x) for x > -1. */
static dd log1p_dd(dd x) {
    if(fabs(x.hi)>0.01) return ln_dd(add(dd_of(1),x));
    dd power=x, sum=x;
    for(int k=2;k<=18;k++) {
        power=neg(mul(power,x));
        sum=add(sum,divide_by(power,k));
    }
    return sum;
}
/* sin(pi r) for |r| <= 0.5, by its series: relative accuracy near zero too. */
static dd sinpi_dd(dd r) {
    dd t=mul(DD_PI,r), square=mul(t,t), term=t, sum=t;
    for(int k=1;k<=16;k++) {
        term=neg(divide_by(mul(term,square),(double)(2*k)*(2*k+1)));
        sum=add(sum,term);
    }
    return sum;
}

/* ---- Gamma ------------------------------------------------------------ */

/* The series part of Stirling's formula: B_2k / (2k (2k-1) z^(2k-1)). */
static dd stirling_tail(dd z) {
    static const double num[]={1,-1,1,-1,1,-691,1,-3617,43867,-174611};
    static const double den[]={12,360,1260,1680,1188,360360,156,122400,244188,125400};
    dd inverse=divide(dd_of(1),z), square=mul(inverse,inverse), power=inverse, sum={0,0};
    for(int k=0;k<10;k++) {
        sum=add(sum,divide_by(mul(power,dd_of(num[k])),den[k]));
        power=mul(power,square);
    }
    return sum;
}
/* ln Gamma(x) for 0 < x < 1e15. */
static dd lgamma_pos(dd x) {
    if(x.hi<1) return sub(lgamma_pos(add(x,dd_of(1))),ln_dd(x));
    dd z=x, product={1,0};
    while(z.hi<32) { product=mul(product,z); z=add(z,dd_of(1)); }
    dd r=sub(mul(sub(z,dd_of(0.5)),ln_dd(z)),z);
    r=add(add(r,DD_HALF_LN_2PI),stirling_tail(z));
    return sub(r,ln_dd(product));
}
static int is_pole(double x) { return x<=0 && x==floor(x); }
/* ln |Gamma(x)| for finite |x| < 1e15 away from the poles. */
static dd lgamma_dd(double x) {
    if(x>0) return lgamma_pos(dd_of(x));
    double r=x-nearbyint(x);
    dd s=sinpi_dd(dd_of(r));
    if(s.hi<0) s=neg(s);
    return sub(sub(ln_dd(DD_PI),ln_dd(s)),lgamma_pos(two_sum(1,-x)));
}
static int gamma_sign(double x) { return x>0 || fmod(floor(x),2)==0 ? 1 : -1; }

static double rk_gamma(double x) {
    if(!(fabs(x)<=171.7) || is_pole(x) || fabs(x)<1e-300) return gammafn(x);
    dd l=lgamma_dd(x);
    if(l.hi<-708) return gammafn(x);
    return gamma_sign(x)*exp_dd(l).hi;
}
static double rk_lgamma(double x) {
    if(x==1 || x==2) return 0;
    if(!(fabs(x)<1e15) || is_pole(x) || fabs(x)<1e-300) return lgammafn(x);
    return lgamma_dd(x).hi;
}
static double rk_lgamma1p(double x) {
    if(x==1) return 0;
    if(!(x>0.5 && x<1.5)) return lgamma1p(x);
    return lgamma_pos(two_sum(1,x)).hi;
}

/* ---- Beta and binomial coefficients ----------------------------------- */

/* ln B(a, b) for a, b > 0 that are covered; NaN otherwise. */
static dd lbeta_dd(double a,double b) {
    if(a>b) { double t=a; a=b; b=t; }
    if(!(a>0 && isfinite(b))) return dd_of(NAN);
    if(b<32) return sub(add(lgamma_pos(dd_of(a)),lgamma_pos(dd_of(b))),lgamma_pos(two_sum(a,b)));
    if(a<1e-300) return dd_of(NAN);
    /* Beyond the range of the exact sum, b is so much larger than a that
     * Gamma(b) / Gamma(a + b) = b^-a to full precision. */
    if(b>1e20) return a<1e3 ? sub(lgamma_pos(dd_of(a)),mul(dd_of(a),ln_dd(dd_of(b)))) : dd_of(NAN);
    if(a>1e16) return dd_of(NAN);
    /* ln Gamma(b) - ln Gamma(a + b), taking the difference analytically. */
    dd total=two_sum(a,b), ratio=divide(dd_of(a),dd_of(b));
    dd r=neg(mul(two_sum(b,-0.5),log1p_dd(ratio)));
    r=sub(r,mul(dd_of(a),ln_dd(total)));
    r=add(add(r,dd_of(a)),sub(stirling_tail(dd_of(b)),stirling_tail(total)));
    return add(lgamma_pos(dd_of(a)),r);
}
static double rk_lbeta(double a,double b) {
    if((a==1 && b==1)) return 0;
    dd r=lbeta_dd(a,b);
    return isfinite(r.hi) ? r.hi : lbeta(a,b);
}
static double rk_beta(double a,double b) {
    dd r=lbeta_dd(a,b);
    if(!isfinite(r.hi) || r.hi<-708) return beta(a,b);
    return exp_dd(r).hi;
}

/* C(n, k) = mantissa * 2^exponent, for 1 <= k <= 1000, by its product. */
static dd choose_product(double n,double k,int *exponent) {
    dd m={1,0};
    int total=0, e;
    for(int i=1;i<=(int)k;i++) {
        dd factor=two_sum(n,i-k);
        if(factor.hi==0) { *exponent=0; return dd_of(0); }
        frexp(factor.hi,&e); factor=scale2(factor,-e); total+=e;
        m=divide_by(mul(m,factor),i);
        frexp(m.hi,&e); m=scale2(m,-e); total+=e;
    }
    *exponent=total;
    return m;
}
/* log |C(n, k)| and its sign, with R's conventions for k and n. Returns 0 when
 * the arguments are left to Mathlib. */
static int choose_parts(double n,double k,dd *logarithm,double *value,int *sign) {
    if(!isfinite(n) || !isfinite(k)) return 0;
    k=nearbyint(k);
    /* n within 1e-9 of an integer counts as that integer. */
    if(fabs(n-nearbyint(n))<=1e-9) n=nearbyint(n);
    int integer=n==nearbyint(n);
    if(k<0 || (integer && n>=0 && n<k)) { *value=0; *sign=1; *logarithm=dd_of(-INFINITY); return 1; }
    if(integer && n>=0 && n-k<k) k=n-k;
    if(k==0) { *value=1; *sign=1; *logarithm=dd_of(0); return 1; }
    if(n==-1) { *value=1; *sign=fmod(k,2)!=0 ? -1 : 1; *logarithm=dd_of(0); return 1; }
    if(k<=1000 && fabs(n)<1e300) {
        int e;
        dd m=choose_product(n,k,&e);
        *sign=m.hi<0 ? -1 : 1;
        if(m.hi<0) m=neg(m);
        if(m.hi==0) { *value=0; *logarithm=dd_of(-INFINITY); return 1; }
        *value=ldexp(m.hi,e>2000 ? 2000 : e<-2000 ? -2000 : e);
        *logarithm=add(ln_dd(m),mul(DD_LN2,dd_of(e)));
        return 1;
    }
    if(!(fabs(n)<1e15 && k<1e15)) return 0;
    dd lb;
    *sign=1;
    if(n<0) {
        /* C(n, k) = (-1)^k C(k - n - 1, k) */
        lb=lbeta_dd(-n,k+1);
        *logarithm=neg(add(ln_dd(two_sum(k,-n)),lb));
        if(fmod(k,2)!=0) *sign=-1;
    } else if(n-k+1>0) {
        lb=lbeta_dd(n-k+1,k+1);
        *logarithm=neg(add(ln_dd(two_sum(n,1)),lb));
    } else {
        /* By reflection: |C(n, k)| = |sin(pi n)| B(k - n, n + 1) / pi. */
        lb=lbeta_dd(k-n,n+1);
        *logarithm=add(sub(ln_dd(dd_of(fabs(rk_sinpi(n)))),ln_dd(DD_PI)),lb);
        if(fmod(k-floor(n)-1,2)!=0) *sign=-1;
    }
    if(!isfinite(lb.hi)) return 0;
    *value=exp_dd(*logarithm).hi;
    return 1;
}
static void warn_rounded(double k) {
    if(fabs(k-nearbyint(k))>1e-9*fmax(1,fabs(k)))
        printf("'k' (%.2f) must be integer, rounded to %.0f",k,nearbyint(k));
}
static double rk_choose(double n,double k) {
    dd l; double v; int sign;
    if(!choose_parts(n,k,&l,&v,&sign)) return choose(n,k);
    warn_rounded(k);
    /* An integer n has an integer coefficient. */
    if(fabs(n-nearbyint(n))<=1e-9 && v<0x1p62) v=nearbyint(v);
    return sign*v;
}
static double rk_lchoose(double n,double k) {
    dd l; double v; int sign;
    if(!choose_parts(n,k,&l,&v,&sign)) return lchoose(n,k);
    warn_rounded(k);
    return l.hi;
}

/* ---- Polygamma -------------------------------------------------------- */

/* The n-th derivative of digamma at x > 0.5, n <= 100: raise the argument with
 * the recurrence, then use the asymptotic series. */
static dd polygamma_pos(int n,dd x) {
    static const double num[]={1,-1,1,-1,5,-691,7,-3617,43867,-174611};
    static const double den[]={6,30,42,30,66,2730,6,510,798,330};
    double start=2*n+32;
    /* For large x, z^-n underflows before n! brings the result back into range,
     * so the sum is formed times 2^(n e) and scaled at the end. */
    int e=n && x.hi>=2 ? ilogb(x.hi) : 0;
    dd z=x, head={0,0};
    while(z.hi<start) {
        dd inverse=n ? divide(dd_of(1),scale2(z,-e)) : divide(dd_of(1),z), power=inverse;
        for(int i=0;i<n;i++) power=mul(power,inverse);
        head=add(head,scale2(power,-e));
        z=add(z,dd_of(1));
    }
    dd inverse=divide(dd_of(1),z), square=mul(inverse,inverse), power={1,0};
    dd scaled=scale2(inverse,e);
    for(int i=0;i<n;i++) power=mul(power,scaled);           /* (2^e/z)^n */
    if(n==0) {
        dd r=sub(ln_dd(z),scale2(inverse,-1)), p=square;
        for(int k=1;k<=10;k++) {
            r=sub(r,divide_by(divide_by(mul(p,dd_of(num[k-1])),den[k-1]),2*k));
            p=mul(p,square);
        }
        return sub(r,head);
    }
    dd sum=add(divide_by(power,n),scale2(mul(power,inverse),-1));
    dd c=scale2(dd_of(n+1),-1), p=mul(power,square);
    for(int k=1;k<=10;k++) {
        sum=add(sum,divide_by(mul(mul(c,p),dd_of(num[k-1])),den[k-1]));
        c=divide_by(mul(c,dd_of((double)(n+2*k)*(n+2*k+1))),(double)(2*k+1)*(2*k+2));
        p=mul(p,square);
    }
    sum=add(sum,head);
    for(int i=2;i<=n;i++) sum=mul(sum,dd_of(i));
    sum=scale2(sum,-n*e);
    return n%2 ? sum : neg(sum);
}
/* Left of one half, by reflection:
 * psi^(n)(x) = (-1)^n psi^(n)(1 - x) - pi^(n+1) P_n(cot pi x),
 * where P_0(c) = c and P_(n+1) = -(1 + c^2) P_n'. */
static double polygamma(int n,double x) {
    if(x>0.5) return polygamma_pos(n,dd_of(x)).hi;
    double r=x-nearbyint(x);
    /* cos(pi r) = sin(pi (1/2 - |r|)); the sign of the cotangent is in s. */
    dd s=sinpi_dd(dd_of(r)), c=sinpi_dd(two_sum(0.5,-fabs(r)));
    dd cot=divide(c,s);
    /* Scaled down so that the double-double products cannot overflow. */
    dd a[103]={{0,0}};
    a[1]=dd_of(0x1p-600);
    for(int m=0;m<n;m++) {
        dd next[103]={{0,0}};
        for(int j=0;j<=m+2;j++) {
            dd up=j+1<=m+1 ? mul(a[j+1],dd_of(j+1)) : dd_of(0);
            dd down=j>=1 ? mul(a[j-1],dd_of(j-1)) : dd_of(0);
            next[j]=neg(add(up,down));
        }
        for(int j=0;j<=m+2;j++) a[j]=next[j];
    }
    dd value={0,0};
    for(int j=n+1;j>=0;j--) value=add(mul(value,cot),a[j]);
    for(int i=0;i<=n;i++) value=mul(value,DD_PI);
    value=scale2(value,600);
    if(!isfinite(value.hi)) {
        /* Next to a pole: n! / (-r)^(n+1) in size, far beyond the range. */
        return (n%2 || r<0) ? INFINITY : -INFINITY;
    }
    dd mirror=polygamma_pos(n,two_sum(1,-x));
    if(fabs(value.hi)>1e290) return (n%2 ? -mirror.hi : mirror.hi)-value.hi;
    return sub(n%2 ? neg(mirror) : mirror,value).hi;
}
static int polygamma_covers(double x) {
    /* Non-integers reach 2^52 in size on the negative side. */
    return isfinite(x) && !is_pole(x) && x<1e15 && x>-0x1p53 && fabs(x)>1e-150;
}
/* Far out two terms of the asymptotic series are exact. */
static double rk_digamma(double x) {
    if(x>=1e15 && isfinite(x)) return log(x)-0.5/x;
    return polygamma_covers(x) ? polygamma(0,x) : digamma(x);
}
static double rk_trigamma(double x) {
    if(x>=1e15 && isfinite(x)) return (1+0.5/x)/x;
    return polygamma_covers(x) ? polygamma(1,x) : trigamma(x);
}
static double from_high_log(dd l) {
    if(l.hi>709.78) return INFINITY;
    return l.hi<-708 ? exp(l.hi)*(1+l.lo) : exp_dd(l).hi;
}
/* Derivatives above 100, which Mathlib does not compute: n! times the sum of
 * (x + k)^-(n+1), taken relative to its largest term so that neither the
 * factorial nor the powers overflow. */
static double polygamma_high(double order,double x) {
    dd sum={0,0}, top;
    double p=order+1;
    if(x<=0.5) {
        /* So high a power leaves only the terms next to the nearest pole. */
        double near=fmax(0,nearbyint(-x));
        top=ln_dd(dd_of(fabs(x+near)));
        for(double k=fmax(0,near-4);k<=near+4;k++) {
            dd d=two_sum(x,k);
            int negative=d.hi<0;
            if(negative) d=neg(d);
            dd term=exp_dd(mul(dd_of(-p),sub(ln_dd(d),top)));
            sum=add(sum,negative && fmod(p,2)!=0 ? neg(term) : term);
        }
    } else {
        double start=2*order+32, k=0;
        top=ln_dd(dd_of(x));
        dd z=dd_of(x), term={1,0};
        while(z.hi<start && fabs(term.hi)>1e-34) {
            term=exp_dd(mul(dd_of(-p),sub(ln_dd(z),top)));
            sum=add(sum,term);
            z=two_sum(x,++k);
        }
        if(fabs(term.hi)>1e-34) {
            /* The rest of the sum, by the asymptotic series at z. */
            static const double num[]={1,-1,1,-1,5,-691,7,-3617,43867,-174611};
            static const double den[]={6,30,42,30,66,2730,6,510,798,330};
            dd inverse=divide(dd_of(1),z), square=mul(inverse,inverse), power=mul(inverse,square);
            dd rest=add(divide_by(z,order),dd_of(0.5)), c=scale2(dd_of(order+1),-1);
            power=inverse;
            for(int j=1;j<=10;j++) {
                rest=add(rest,divide_by(mul(mul(c,power),dd_of(num[j-1])),den[j-1]));
                c=divide_by(mul(c,dd_of((order+2*j)*(order+2*j+1))),(double)(2*j+1)*(2*j+2));
                power=mul(power,square);
            }
            sum=add(sum,mul(rest,exp_dd(mul(dd_of(-p),sub(ln_dd(z),top)))));
        }
    }
    if(sum.hi==0) return 0;
    int sign=fmod(order,2)!=0 ? 1 : -1;
    if(sum.hi<0) { sum=neg(sum); sign=-sign; }
    dd l=add(lgamma_pos(dd_of(p)),sub(ln_dd(sum),mul(dd_of(p),top)));
    return sign*from_high_log(l);
}
static double rk_psigamma(double x,double deriv) {
    if(isnan(x) || isnan(deriv)) return x+deriv;
    double n=nearbyint(deriv);
    if(n>100 && n<=1e6 && isfinite(x) && !is_pole(x) && x<1e300 && x>-1e15 && fabs(x)>1e-300)
        return polygamma_high(n,x);
    if(!(n>=0 && n<=100 && polygamma_covers(x))) return psigamma(x,deriv);
    return polygamma((int)n,x);
}

/* ---- Powers ----------------------------------------------------------- */

static double rk_pow1p(double x,double y) {
    if(x>-1 && x!=0 && y!=0 && isfinite(x) && fabs(y)<1e200) {
        dd t=mul(dd_of(y),log1p_dd(dd_of(x)));
        if(fabs(t.hi)<708) return exp_dd(t).hi;
    }
    return pow1p(x,y);
}

/* ---- Bessel functions -------------------------------------------------- */

/* For tiny x the first term of the series is the whole value:
 * (x/2)^nu / Gamma(nu+1). Mathlib returns 0 there. */
static int bessel_tiny_covers(double x,double nu) {
    return x>0 && x<1e-9 && fabs(nu)<170 && !(nu<0 && nu==floor(nu) && nu<-170);
}
static double bessel_tiny(double x,double nu,double negative_integer_sign) {
    double sign=1;
    if(nu<0 && nu==floor(nu)) {   /* J_-n = (-1)^n J_n and I_-n = I_n */
        nu=-nu;
        if(fmod(nu,2)!=0) sign=negative_integer_sign;
    }
    /* The next terms of the series, for x below 1; negative_integer_sign is -1
     * for J, whose terms alternate, and 1 for I. */
    double term=1, series=1, quarter=negative_integer_sign*x*x/4;
    for(int k=1;k<20;k++) {
        term*=quarter/(k*(nu+k));
        series+=term;
    }
    sign*=series;
    double g=rk_gamma(nu+1), p=pow(x/2,nu);
    if(isnormal(p) && isfinite(g)) return sign*p/g;
    return sign*gamma_sign(nu+1)*exp_dd(sub(mul(dd_of(nu),ln_dd(dd_of(x/2))),lgamma_dd(nu+1))).hi;
}

/* Hankel's asymptotic expansions, for x large against nu^2. The terms can grow
 * before they shrink, so they are summed in double-double. For J and Y the
 * phase is split so that the C library reduces x exactly. */
static int hankel_covers(double x,double nu) {
    return isfinite(x) && x>=1000 && nu*nu<30*x;
}
/* (4 nu^2 - (2k-1)^2) / (8 x k): the ratio of successive terms. */
static dd hankel_ratio(double x,double nu,int k) {
    /* Far out every correction is negligible, and 8 x would overflow. */
    if(x>1e30) return dd_of(0);
    double odd=2*k-1;
    dd mu=scale2(two_prod(nu,nu),2);
    return divide(divide_by(sub(mu,dd_of(odd*odd)),k),dd_of(8*x));
}
static void hankel(double x,double nu,double *j,double *y) {
    dd term={1,0}, p={1,0}, q={0,0};
    for(int k=1;k<400;k++) {
        term=mul(term,hankel_ratio(x,nu,k));
        if(k%4==1) q=add(q,term); else if(k%4==2) p=sub(p,term);
        else if(k%4==3) q=sub(q,term); else p=add(p,term);
        if(fabs(term.hi)<1e-22) break;
    }
    double shift=fmod(nu,4)/2+0.25;          /* chi = x - shift * pi */
    double cs=rk_cospi(shift), sn=rk_sinpi(shift);
    double cx=cos(x), sx=sin(x);
    double cchi=cx*cs+sx*sn, schi=sx*cs-cx*sn;
    double amplitude=sqrt(2/(M_PI*x));
    *j=amplitude*(p.hi*cchi-q.hi*schi);
    *y=amplitude*(p.hi*schi+q.hi*cchi);
}

/* The uniform (Debye) expansions for large order, DLMF 10.19.3 and 10.41.3-4. */
static dd sqrt_dd(dd a) {
    double r=sqrt(a.hi);
    return two_sum(r,sub(a,two_prod(r,r)).hi/(2*r));
}
/* sum of (sign)^k u_k(t) / nu^k, with the polynomials u_k built as needed:
 * u_(k+1) = t^2 (1 - t^2) u_k' / 2 + integral_0^t (1 - 5 s^2) u_k / 8. */
static double debye_sum(double t,double nu,int sign) {
    double u[48]={1}, sum=1, scale=1;
    for(int k=1;k<=12;k++) {
        double next[48]={0};
        for(int i=0;i<=3*(k-1);i++) {
            next[i+1]+=u[i]*(0.5*i+0.125/(i+1));
            next[i+3]-=u[i]*(0.5*i+0.625/(i+3));
        }
        double value=0;
        for(int i=3*k;i>=0;i--) { u[i]=next[i]; value=value*t+next[i]; }
        scale*=sign/nu;
        sum+=value*scale;
        if(fabs(value*scale)<1e-18) break;
    }
    return sum;
}
enum { DEBYE_I, DEBYE_K, DEBYE_J, DEBYE_Y };
/* I_nu(x), K_nu(x), or J_nu(x) and Y_nu(x) for x < nu; with shift = -x or x added to the
 * exponent for the scaled forms. */
static double debye(int kind,double x,double nu,double shift) {
    dd z=divide(dd_of(x),dd_of(nu)), square=mul(z,z);
    int below=kind==DEBYE_J || kind==DEBYE_Y;
    dd s=sqrt_dd(below ? sub(dd_of(1),square) : add(dd_of(1),square));
    dd eta=add(s,ln_dd(divide(z,add(dd_of(1),s))));
    int growing=kind==DEBYE_K || kind==DEBYE_Y;
    dd l=mul(dd_of(growing ? -nu : nu),eta);
    double sum=debye_sum(1/s.hi,nu,growing ? -1 : 1);
    double factor=kind==DEBYE_K ? sqrt(M_PI/(2*nu*s.hi)) :
                  kind==DEBYE_Y ? sqrt(2/(M_PI*nu*s.hi)) : 1/sqrt(2*M_PI*nu*s.hi);
    l=add(add(l,dd_of(shift)),ln_dd(dd_of(factor*sum)));
    return (kind==DEBYE_Y ? -1 : 1)*exp_dd(l).hi;
}
/* Orders beyond the expansions, with x far below them: J and I are 0, Y and K
 * infinite to any precision. */
static int order_overwhelms(double x,double nu) { return nu>=1e17 && isfinite(nu) && x>0 && x<nu/2; }
static int debye_covers(double x,double nu) {
    return nu>=100 && nu<1e17 && x>1e-290 && x<(nu<1e7 ? 1e15 : 1e17);
}
#include "large-order.h"

/* J and Y of large order by the recurrence in the order,
 * C_(k+1) = 2 k C_k / x - C_(k-1), carried in double-double from the orders
 * mu and mu + 1, 0 <= mu < 1. It is stable upwards for Y, and for J below x.
 * Above x, J is recurred downwards from far beyond nu and then normalised. */
static void bessel_start(double x,double mu,double *j0,double *y0,double *j1,double *y1) {
    if(x>=1000) { hankel(x,mu,j0,y0); hankel(x,mu+1,j1,y1); return; }
    /* Below 1000 only Y is recurred, so J is not needed. */
    *j0=*j1=0;
    *y0=bessel_y(x,mu); *y1=bessel_y(x,mu+1);
}
static double bessel_y_up(double x,double nu) {
    double n=floor(nu), mu=nu-n, j0,y0,j1,y1;
    bessel_start(x,mu,&j0,&y0,&j1,&y1);
    dd step=divide(dd_of(2),dd_of(x)), before=dd_of(y0), now=dd_of(y1);
    if(n==0) return y0;
    int exponent=0;
    for(int k=1;k<(int)n;k++) {
        dd next=sub(mul(mul(step,two_sum(mu,k)),now),before);
        before=now; now=next;
        /* Y grows without bound above x, past the range of the products. */
        if(fabs(now.hi)>0x1p500) { now=scale2(now,-600); before=scale2(before,-600); exponent+=600; }
        if(exponent>1800 || !isfinite(now.hi)) return -INFINITY;
    }
    return ldexp(now.hi,exponent);
}
static double bessel_j_large(double x,double nu) {
    double n=floor(nu), mu=nu-n, j0,y0,j1,y1;
    bessel_start(x,mu,&j0,&y0,&j1,&y1);
    dd step=divide(dd_of(2),dd_of(x));
    if(nu<x) {
        dd before=dd_of(j0), now=dd_of(j1);
        if(n==0) return j0;
        for(int k=1;k<(int)n;k++) {
            dd next=sub(mul(mul(step,two_sum(mu,k)),now),before);
            before=now; now=next;
        }
        return now.hi;
    }
    int top=(int)(n+40*cbrt(nu)+60), exponent=0;
    dd above={0,0}, now={0x1p-500,0}, wanted={0,0};
    for(int k=top;k>0;k--) {
        dd below=sub(mul(mul(step,two_sum(mu,k)),now),above);
        above=now; now=below;                   /* now is at order mu + k - 1 */
        if(k-1==(int)n) wanted=now;
        if(fabs(now.hi)>0x1p300) {
            now=scale2(now,-600); above=scale2(above,-600);
            if(k-1<=(int)n) exponent-=600;      /* wanted was not rescaled */
            if(k-1==(int)n) { wanted=now; exponent+=600; }
        }
    }
    dd scale=fabs(j0)>=fabs(j1) ? divide(dd_of(j0),now) : divide(dd_of(j1),above);
    dd value=mul(wanted,scale);
    return ldexp(value.hi,exponent);
}
/* x from 1000 upwards, where Mathlib loses digits or gives up. Beyond 1e12
 * the asymptotic expansion covers all these orders. */
static int recurrence_covers(double x,double nu) {
    return x>=1000 && x<1e12 && fabs(nu)<1e7;
}
/* J and Y of negative large order by reflection. */
static double large_reflected(double x,double nu,int second) {
    double j,y, c=rk_cospi(nu), s=rk_sinpi(-nu), r=0;
    large_order(x,-nu,&j,&y);
    if(c!=0) r+=c*(second ? y : j);
    if(s!=0) r+=second ? s*j : -s*y;
    return r;
}
static double rk_besselJ(double x,double nu) {
    if(x==INFINITY && fabs(nu)>=1e7 && isfinite(nu)) return 0;
    if(order_overwhelms(x,nu)) return 0;
    if(bessel_tiny_covers(x,nu)) return bessel_tiny(x,nu,-1);
    if(hankel_covers(x,nu)) { double j,y; hankel(x,nu,&j,&y); return j; }
    if(large_order_covers(x,nu)) { double j,y; large_order(x,nu,&j,&y); return j; }
    if(large_order_covers(x,-nu)) return large_reflected(x,nu,0);
    if(debye_covers(x,nu) && x<0.5*nu) return debye(DEBYE_J,x,nu,0);
    if(recurrence_covers(x,nu)) {
        if(nu>=0) return bessel_j_large(x,nu);
        /* J_-v = cos(v pi) J_v - sin(v pi) Y_v */
        double c=rk_cospi(nu), s=rk_sinpi(-nu), r=0;
        if(c!=0) r+=c*bessel_j_large(x,-nu);
        if(s!=0) r-=s*bessel_y_up(x,-nu);
        return r;
    }
    double r=bessel_j(x,nu);
    if(r==0 && x>0 && x<1 && nu>0 && nu<170) return bessel_tiny(x,nu,-1);
    return r;
}
static double rk_besselY(double x,double nu) {
    if(x==INFINITY && fabs(nu)>=1e7 && isfinite(nu)) return 0;
    if(order_overwhelms(x,nu)) return -INFINITY;
    if(hankel_covers(x,nu)) { double j,y; hankel(x,nu,&j,&y); return y; }
    if(large_order_covers(x,nu)) { double j,y; large_order(x,nu,&j,&y); return y; }
    if(large_order_covers(x,-nu)) return large_reflected(x,nu,1);
    if(nu>=0 && (recurrence_covers(x,nu) || (nu>=100 && nu<1e7 && x>=2 && x<1000)))
        return bessel_y_up(x,nu);
    if(nu<0 && recurrence_covers(x,nu)) {
        /* Y_-v = sin(v pi) J_v + cos(v pi) Y_v */
        double c=rk_cospi(nu), s=rk_sinpi(-nu), r=0;
        if(s!=0) r+=s*bessel_j_large(x,-nu);
        if(c!=0) r+=c*bessel_y_up(x,-nu);
        return r;
    }
    return bessel_y(x,nu);
}
/* e^-x I_nu(x); the part that differs for -nu is of order e^-2x. */
static double hankel_i(double x,double nu) {
    dd term={1,0}, sum={1,0};
    for(int k=1;k<400;k++) {
        term=neg(mul(term,hankel_ratio(x,nu,k)));
        sum=add(sum,term);
        if(fabs(term.hi)<1e-19*fabs(sum.hi)) break;
    }
    return sum.hi/sqrt(2*M_PI*x);
}
/* The power series of I has only positive terms for nu >= 0, so summing it in
 * double-double is accurate at any size. Kept as sum * 2^exponent. */
static double bessel_i_series(double x,double nu,int scaled) {
    dd quarter=scale2(two_prod(x,x),-2), term={1,0}, sum={1,0};
    int exponent=0, e;
    for(int k=1;k<1000000;k++) {
        term=divide(mul(term,quarter),mul(dd_of(k),two_sum(nu,k)));
        sum=add(sum,term);
        if(k>x/2 && term.hi<sum.hi*1e-22) break;
        if(sum.hi>0x1p500) { sum=scale2(sum,-500); term=scale2(term,-500); exponent+=500; }
    }
    frexp(sum.hi,&e); sum=scale2(sum,-e); exponent+=e;
    dd l=sub(mul(dd_of(nu),ln_dd(dd_of(x/2))),lgamma_pos(two_sum(nu,1)));
    l=add(l,add(ln_dd(sum),mul(DD_LN2,dd_of(exponent))));
    if(scaled) l=sub(l,dd_of(x));
    return exp_dd(l).hi;
}
static double rk_besselI(double x,double nu,double expo) {
    if(order_overwhelms(x,nu) && (expo==1 || expo==2)) return 0;
    /* I_-n = I_n for integers. Otherwise they differ by a multiple of K_n,
     * which is negligible while nu^2 < x. */
    double order=nu<0 && (nu==floor(nu) || nu*nu<x || (x>=40 && x>=-nu)) ? -nu : nu;
    if(debye_covers(x,order) && (expo==1 || expo==2))
        return debye(DEBYE_I,x,order,expo==2 ? -x : 0);
    /* I_-v = I_v + (2 / pi) sin(v pi) K_v for the other negative orders. */
    if(order<0 && debye_covers(x,-order) && (expo==1 || expo==2)) {
        double shift=expo==2 ? -x : 0;
        return debye(DEBYE_I,x,-order,shift)+
               M_2_PI*rk_sinpi(-order)*debye(DEBYE_K,x,-order,shift);
    }
    if(hankel_covers(x,nu) && (expo==2 || (expo==1 && x<700)))
        return expo==2 ? hankel_i(x,nu) : hankel_i(x,nu)*exp(x);
    if(x>=30 && x<=2e4 && order>=0 && order<1e5 && (expo==1 || expo==2))
        return bessel_i_series(x,order,expo==2);
    if(bessel_tiny_covers(x,nu) && (expo==1 || expo==2))
        return bessel_tiny(x,nu,1)*(expo==2 ? exp(-x) : 1);
    double r=bessel_i(x,nu,expo);
    if(r==0 && x>0 && x<30 && order>0 && order<170 && (expo==1 || expo==2))
        return bessel_i_series(x,order,expo==2);
    return r;
}
static double rk_besselK(double x,double nu,double expo) {
    if(order_overwhelms(x,fabs(nu)) && (expo==1 || expo==2)) return INFINITY;
    if(debye_covers(x,fabs(nu)) && (expo==1 || expo==2))
        return debye(DEBYE_K,x,fabs(nu),expo==2 ? x : 0);
    return bessel_k(x,nu,expo);
}
