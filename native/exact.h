/* The paths that need the extended arithmetic of mp.h: Bessel functions of
 * enormous order or argument, J and Y next to their zeros, and binomial
 * coefficients of enormous arguments. GPL-2-or-later. Included by special.h. */
#include "mp.h"

enum { DEBYE_I, DEBYE_K, DEBYE_J, DEBYE_Y };

/* ---- Enormous orders --------------------------------------------------- */

/* J and Y for x > nu beyond the turning region: Debye's expansion with the
 * phase, sqrt(x^2 - nu^2) - nu acos(nu / x) - pi / 4, in full precision. */
static void debye_oscillating(double cot,double nu,double *p,double *q);
static void oscillating_exact(double x,double nu,double turns,double *j,double *y) {
    mp X=mp_of(x), N=mp_of(nu);
    mp S=mp_sqrt(mp_mul(mp_sub(X,N),mp_add(X,N)));
    mp beta=mp_scale(mp_atan(mp_sqrt(mp_div(mp_sub(X,N),mp_add(X,N)))),1);
    mp phase=mp_sub(mp_sub(S,mp_mul(N,beta)),mp_scale(mp_pi(),-2));
    /* J_-v and Y_-v are the same expansions with v pi added to the phase. */
    if(turns!=0) phase=mp_add(phase,mp_mul(mp_of(fmod(turns,2)),mp_pi()));
    mp sine,cosine;
    mp_sincos(phase,&sine,&cosine);
    double s=mp_double(S), p=1, q=0;
    if(nu>0) debye_oscillating(nu/s,nu,&p,&q);
    double amplitude=sqrt(2/M_PI)/sqrt(s), c=mp_double(cosine), sn=mp_double(sine);
    *j=amplitude*(c*p+sn*q);
    *y=amplitude*(sn*p-c*q);
}
/* I, K, and J and Y below the turning region: Debye's expansion with the
 * exponent in full precision. shift is added to it, for the scaled forms. */
static double debye_sum(double t,double nu,int sign);
static double debye_exact(int kind,double x,double nu,double shift) {
    int below=kind==DEBYE_J || kind==DEBYE_Y, growing=kind==DEBYE_K || kind==DEBYE_Y;
    mp X=mp_of(x), N=mp_of(nu);
    mp S=mp_sqrt(below ? mp_mul(mp_sub(N,X),mp_add(N,X)) : mp_add(mp_mul(N,N),mp_mul(X,X)));
    mp E=mp_sub(S,mp_mul(N,mp_ln(mp_div(mp_add(N,S),X))));
    if(growing) E=mp_neg(E);
    E=mp_add(E,mp_of(shift));
    double exponent=mp_double(E), s=mp_double(S);
    if(exponent>1500) return kind==DEBYE_Y ? -INFINITY : INFINITY;
    if(exponent<-1500) return 0;
    double factor=kind==DEBYE_K ? sqrt(M_PI/2) : kind==DEBYE_Y ? sqrt(2/M_PI) : sqrt(1/(2*M_PI));
    factor*=debye_sum(nu/s,nu,growing ? -1 : 1)/sqrt(s);
    return (kind==DEBYE_Y ? -1 : 1)*exp_dd(add(mp_dd(E),ln_dd(dd_of(factor)))).hi;
}

/* ---- Values next to the zeros of J and Y ------------------------------- */

/* Hankel's expansion with the angle in full precision, so that the result
 * keeps its relative accuracy where the two terms cancel. */
static dd sqrt_dd(dd a);
static dd hankel_ratio(double x,double nu,int k);
static void hankel_exact(double x,double nu,dd *j,dd *y) {
    dd term={1,0}, p={1,0}, q={0,0};
    for(int k=1;k<400;k++) {
        term=mul(term,hankel_ratio(x,nu,k));
        if(k%4==1) q=add(q,term); else if(k%4==2) p=sub(p,term);
        else if(k%4==3) q=sub(q,term); else p=add(p,term);
        if(fabs(term.hi)<1e-34) break;
    }
    mp shift=mp_mul(mp_add(mp_of(nu/2),mp_of(0.25)),mp_pi()), sine, cosine;
    mp_sincos(mp_sub(mp_of(x),shift),&sine,&cosine);
    dd c=mp_dd(cosine), s=mp_dd(sine);
    dd amplitude=sqrt_dd(divide(dd_of(2),mul(DD_PI,dd_of(x))));
    *j=mul(amplitude,sub(mul(p,c),mul(q,s)));
    *y=mul(amplitude,add(mul(p,s),mul(q,c)));
}
/* ln |Gamma(z)| for z away from the poles, by Stirling's series from 1024
 * upwards, good to about 50 digits. */
static mp mp_lgamma(mp z) {
    mp product=mp_of(1), limit=mp_of(1024);
    while(z.sign<=0 || !mp_larger(&z,&limit)) { product=mp_mul(product,z); z=mp_add(z,mp_of(1)); }
    static const double num[]={1,-1,1,-1,1,-691,1,-3617};
    static const uint32_t den[]={12,360,1260,1680,1188,360360,156,122400};
    mp inverse=mp_inverse(z), square=mp_mul(inverse,inverse), power=inverse;
    mp r=mp_sub(mp_mul(mp_sub(z,mp_of(0.5)),mp_ln(z)),z);
    r=mp_add(r,mp_scale(mp_add(mp_ln(mp_pi()),mp_ln2()),-1));
    for(int k=0;k<8;k++) {
        r=mp_add(r,mp_div_small(mp_mul(power,mp_of(num[k])),den[k]));
        power=mp_mul(power,square);
    }
    product.sign=1;
    return mp_sub(r,mp_ln(product));
}
/* The sum of (-x^2/4)^k / (k! (nu+1)_k): J without its prefactor. Its terms
 * reach e^x, well within the precision for x up to 800. */
static mp series_sum(double x,double nu) {
    mp X=mp_of(x), q=mp_neg(mp_scale(mp_mul(X,X),-2)), term=mp_of(1), sum=term;
    int integer=nu==floor(nu) && nu>=0;
    for(int k=1;k<4000;k++) {
        term=mp_mul(term,q);
        term=mp_div_small(term,k);
        term=integer ? mp_div_small(term,(uint32_t)(nu+k)) : mp_div(term,mp_add(mp_of(nu),mp_of(k)));
        if(k>x/2 && mp_negligible(term,sum)) break;
        sum=mp_add(sum,term);
    }
    return sum;
}
/* J of a real order which is not a negative integer: (x/2)^nu / Gamma(nu+1)
 * times the series. */
static mp series_j(double x,double nu) {
    mp order=mp_of(nu);
    mp exponent=mp_sub(mp_mul(order,mp_ln(mp_of(x/2))),mp_lgamma(mp_add(order,mp_of(1))));
    mp r=mp_mul(mp_exp(exponent),series_sum(x,nu));
    /* Gamma(nu+1) is negative between -2 and -1, -4 and -3, and so on. */
    if(nu<-1 && fmod(floor(nu),2)==0) r=mp_neg(r);
    return r;
}
/* Euler's constant, by the method of Brent and McMillan. */
static mp mp_euler(void) {
    static mp value;
    if(value.sign) return value;
    const uint32_t n=256;
    mp term=mp_of(1), sum=mp_of(1), harmonic=mp_zero(), weighted=mp_zero();
    for(uint32_t k=1;k<2000;k++) {
        term=mp_div_small(mp_div_small(mp_mul(term,mp_of((double)n*n)),k),k);
        harmonic=mp_add(harmonic,mp_div_small(mp_of(1),k));
        sum=mp_add(sum,term);
        mp product=mp_mul(term,harmonic);
        if(k>n && mp_negligible(product,weighted)) break;
        weighted=mp_add(weighted,product);
    }
    value=mp_sub(mp_div(weighted,sum),mp_ln(mp_of(n)));
    return value;
}
/* Y of integer order n >= 0, by its logarithmic series. */
static double series_y_integer(double x,int n) {
    mp half=mp_of(x/2), square=mp_mul(half,half), front=mp_of(1), harmonic=mp_zero();
    for(int i=1;i<=n;i++) {
        front=mp_div_small(mp_mul(front,half),i);             /* (x/2)^n / n! */
        harmonic=mp_add(harmonic,mp_div_small(mp_of(1),i));
    }
    mp term=mp_of(1), sum=term, first=mp_zero(), last=harmonic, weighted=harmonic;
    for(int k=1;k<4000;k++) {
        term=mp_neg(mp_div_small(mp_div_small(mp_mul(term,square),k),n+k));
        first=mp_add(first,mp_div_small(mp_of(1),k));
        last=mp_add(last,mp_div_small(mp_of(1),n+k));
        if(k>x/2 && mp_negligible(term,sum)) break;
        sum=mp_add(sum,term);
        weighted=mp_add(weighted,mp_mul(term,mp_add(first,last)));
    }
    mp result=mp_mul(front,mp_sub(mp_scale(mp_mul(mp_add(mp_ln(half),mp_euler()),sum),1),weighted));
    if(n>0) {
        /* (x/2)^-n times the sum of (n-k-1)!/k! (x/2)^(2k) for k below n. */
        mp part=mp_of(1), total=mp_zero();
        for(int i=2;i<n;i++) part=mp_mul(part,mp_of(i));
        for(int k=0;k<n;k++) {
            total=mp_add(total,part);
            if(k+1<n) part=mp_div_small(mp_div_small(mp_mul(part,square),k+1),n-k-1);
        }
        mp power=mp_of(1);
        for(int i=0;i<n;i++) power=mp_mul(power,half);
        result=mp_sub(result,mp_div(total,power));
    }
    return mp_double(mp_div(result,mp_pi()));
}

/* ---- Binomial coefficients of enormous arguments ------------------------ */

/* ln |C(n, k)| and its sign, for finite n and an integer k >= 0 that has
 * already been checked against an integer n. */
static dd choose_exact(double n,double k,int *sign) {
    *sign=1;
    mp N=mp_of(n), K=mp_of(k), one=mp_of(1);
    if(n<0) {                       /* C(n, k) = (-1)^k C(k - n - 1, k) */
        N=mp_sub(mp_sub(K,N),one);
        if(fmod(k,2)!=0) *sign=-1;
    }
    mp rest=mp_add(mp_sub(N,K),one);
    if(rest.sign>0)
        return mp_dd(mp_sub(mp_sub(mp_lgamma(mp_add(N,one)),mp_lgamma(mp_add(K,one))),mp_lgamma(rest)));
    /* By reflection: |C(n, k)| = |sin(pi n)| G(k - n) G(n + 1) / (pi k!). */
    mp sine,cosine;
    mp_sincos(mp_mul(mp_of(fmod(n,2)),mp_pi()),&sine,&cosine);
    if(sine.sign<0) sine=mp_neg(sine);
    mp r=mp_add(mp_lgamma(mp_sub(K,N)),mp_lgamma(mp_add(N,one)));
    r=mp_sub(r,mp_lgamma(mp_add(K,one)));
    r=mp_add(r,mp_sub(mp_ln(sine),mp_ln(mp_pi())));
    if(fmod(k-floor(n)-1,2)!=0) *sign=-1;
    return mp_dd(r);
}
