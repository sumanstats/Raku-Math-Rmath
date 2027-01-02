/* J and Y of order 1e7 and more, where neither Mathlib nor the recurrence in
 * the order applies. Debye's expansions away from x = nu (DLMF 10.19.3 and
 * 10.19.6), and Olver's Airy expansion near it (DLMF 10.20.4).
 * GPL-2-or-later. Included by special.h. */

static const dd DD_AIRY_A={0.3550280538878172,2.05233632436212e-17};   /* Ai(0) */
static const dd DD_AIRY_B={0.2588194037928068,-2.522243111610832e-17}; /* -Ai'(0) */
static const dd DD_SQRT3={1.7320508075688772,1.0035084221806903e-16};

/* Ai, Ai', Bi and Bi' for |a| < 10, by the Maclaurin series in double-double,
 * which leaves 15 digits after the cancellation at the ends. */
static void airy(double a,double *ai,double *aid,double *bi,double *bid) {
    dd cube=mul(two_prod(a,a),dd_of(a));
    dd f={1,0}, g=dd_of(a), fd=scale2(two_prod(a,a),-1), gd={1,0};
    dd ft=f, gt=g, fdt=fd, gdt=gd;
    for(int k=1;k<80;k++) {
        ft=divide_by(mul(ft,cube),(3.0*k-1)*(3.0*k));
        gt=divide_by(mul(gt,cube),(3.0*k)*(3.0*k+1));
        fdt=divide_by(mul(fdt,cube),(3.0*k)*(3.0*k+2));
        gdt=divide_by(mul(gdt,cube),(3.0*k-2)*(3.0*k));
        f=add(f,ft); g=add(g,gt); fd=add(fd,fdt); gd=add(gd,gdt);
        if(k>3 && fabs(ft.hi)+fabs(gt.hi)+fabs(fdt.hi)+fabs(gdt.hi)<1e-30) break;
    }
    *ai=sub(mul(DD_AIRY_A,f),mul(DD_AIRY_B,g)).hi;
    *aid=sub(mul(DD_AIRY_A,fd),mul(DD_AIRY_B,gd)).hi;
    *bi=mul(DD_SQRT3,add(mul(DD_AIRY_A,f),mul(DD_AIRY_B,g))).hi;
    *bid=mul(DD_SQRT3,add(mul(DD_AIRY_A,fd),mul(DD_AIRY_B,gd))).hi;
}
/* sin and cos of any double-double angle. */
static void sincos_dd(dd angle,dd *sine,dd *cosine) {
    dd turns=divide(angle,scale2(DD_PI,1));
    dd r=sub(turns,dd_of(nearbyint(turns.hi)));        /* in [-1/2, 1/2] */
    r=sub(r,dd_of(nearbyint(r.hi)));
    dd half=scale2(r,1);                               /* angle / pi, in [-1, 1] */
    double quarter=nearbyint(2*half.hi);
    dd rest=sub(half,dd_of(quarter/2));                /* in [-1/4, 1/4] */
    dd s=sinpi_dd(rest), c=sinpi_dd(sub(dd_of(0.5),rest.hi<0 ? neg(rest) : rest));
    switch(((int)quarter+4)%4) {
        case 0: *sine=s; *cosine=c; break;
        case 1: *sine=c; *cosine=neg(s); break;
        case 2: *sine=neg(s); *cosine=neg(c); break;
        default: *sine=neg(c); *cosine=s;
    }
}
/* Debye's P and Q: the polynomials u_k of debye_sum() at i cot(beta). */
static void debye_oscillating(double cot,double nu,double *p,double *q) {
    double u[48]={1}, scale=1;
    *p=1; *q=0;
    for(int k=1;k<=12;k++) {
        double next[48]={0}, value=0;
        for(int i=0;i<=3*(k-1);i++) {
            next[i+1]+=u[i]*(0.5*i+0.125/(i+1));
            next[i+3]-=u[i]*(0.5*i+0.625/(i+3));
        }
        for(int i=0;i<=3*k;i++) u[i]=next[i];
        for(int i=3*k;i>=k;i-=2) value=value*(-cot*cot)+u[i];
        /* value is the sum of u[i] (-cot^2)^((i-k)/2); restore cot^k. */
        value*=pow(cot,k);
        scale/=nu;
        double size=value*scale;
        if(cot>1e3) {                        /* cot^(3k) would overflow */
            value=0;
            for(int i=k;i<=3*k;i+=2) value=value/(-cot*cot)+u[i];
            size=value*pow(-cot*cot*cot/nu,k);
        }
        double term=(k/2%2 ? -1 : 1)*size;
        if(k%2) *q+=term; else *p+=term;
        if(fabs(size)<1e-18) break;
    }
}
/* x above nu, outside the transition: the oscillating expansion. The phase is
 * x - (x - r) - nu beta - pi / 4 with r = sqrt(x^2 - nu^2); x itself is left to
 * the C library, which reduces it exactly. */
static void large_order_beyond(double x,double nu,double *j,double *y) {
    dd s=divide(dd_of(nu),dd_of(x));                           /* cos(beta) */
    dd c=sqrt_dd(mul(sub(dd_of(1),s),add(dd_of(1),s)));        /* sin(beta) */
    dd start=dd_of(acos(s.hi)), sine, cosine;
    sincos_dd(start,&sine,&cosine);
    dd beta=add(start,sub(mul(c,cosine),mul(s,sine)));
    dd shift=add(divide(mul(dd_of(nu),s),add(dd_of(1),c)),
                 add(mul(dd_of(nu),beta),scale2(DD_PI,-2)));
    dd sp,cp;
    sincos_dd(shift,&sp,&cp);
    double cx=cos(x), sx=sin(x);
    double phase_cos=cx*cp.hi+sx*sp.hi, phase_sin=sx*cp.hi-cx*sp.hi, p,q;
    debye_oscillating(s.hi/c.hi,nu,&p,&q);
    double amplitude=sqrt(2/(M_PI*c.hi))/sqrt(x);
    *j=amplitude*(phase_cos*p+phase_sin*q);
    *y=amplitude*(phase_sin*p-phase_cos*q);
}
static int large_order_covers(double x,double nu) {
    return (nu>=1e7 && isfinite(nu) && x>=0 && isfinite(x)) || exact_covers(x,nu);
}
static void large_order(double x,double nu,double *j,double *y) {
    if(x<=1e-290) { *j=0; *y=-INFINITY; return; }
    int exact=exact_covers(x,nu);
    double cube=cbrt(nu), a=cbrt(2.0)*((nu-x)/cube);
    if(fabs(a)<9.5) {
        double w=(nu-x)/nu;
        double series=1+w*(0.3+w*(32.0/175+w*(1037.0/7875)));
        double factor=sqrt(sqrt(4*cbrt(2.0)*series/(2-w)));
        double first=factor/cube, second=factor*(cbrt(2.0)/70)/(cube*cube*cube*cube*cube);
        double ai,aid,bi,bid;
        airy(a*series,&ai,&aid,&bi,&bid);
        *j=first*ai+second*aid;
        *y=-(first*bi+second*bid);
    } else if(x>nu) {
        if(exact) oscillating_exact(x,nu,j,y); else large_order_beyond(x,nu,j,y);
    } else if(exact) {
        *j=debye_exact(DEBYE_J,x,nu,0);
        *y=debye_exact(DEBYE_Y,x,nu,0);
    } else {
        *j=debye(DEBYE_J,x,nu,0);
        *y=debye(DEBYE_Y,x,nu,0);
    }
}
