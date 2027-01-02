/* Noncentral distributions with parameters beyond the range where the Poisson
 * mixtures and Mathlib are accurate. Each one is a single integral of a smooth
 * function, done by adaptive Gauss-Legendre quadrature on the log scale.
 * GPL-2-or-later. Included by bridge.c after distributions.h. */

#define MAX_POINTS 160
typedef double (*LogFunction)(double,const void*);
typedef struct { LogFunction f; const void *context; double top,floor,noise; long budget; } Integrand;

static double gauss_panel(Integrand *g,double a,double b) {
    static const double node[]={0.0950125098376374,0.2816035507792589,0.4580167776572274,
        0.6178762444026438,0.7554044083550030,0.8656312023878318,0.9445750230732326,0.9894009349916499};
    static const double weight[]={0.1894506104550685,0.1826034150449236,0.1691565193950025,
        0.1495959888165767,0.1246289712555339,0.0951585116824928,0.0622535239386479,0.0271524594117541};
    double middle=(a+b)/2, half=(b-a)/2, sum=0;
    for(int i=0;i<8;i++)
        for(int sign=-1;sign<=1;sign+=2) {
            double v=g->f(middle+sign*half*node[i],g->context)-g->top;
            if(v>-745) sum+=weight[i]*exp(v);
        }
    g->budget-=16;
    return sum*half;
}
static double adapt(Integrand *g,double a,double b,double whole,int depth,double before) {
    double m=(a+b)/2, left=gauss_panel(g,a,m), right=gauss_panel(g,m,b), both=left+right;
    double change=fabs(both-whole);
    /* Halving shrinks the error of a smooth integrand enormously. A small
     * error that no longer shrinks is rounding noise in the integrand. */
    int noise=depth>3 && change<=1e-6*both && change>before/16;
    if(change<=fmax(g->floor,g->noise*both) || noise || depth>40 || g->budget<0 || !(m>a && m<b))
        return both;
    return adapt(g,a,m,left,depth+1,change)+adapt(g,m,b,right,depth+1,change);
}
static int ascending(const void *a,const void *b) {
    double x=*(const double*)a, y=*(const double*)b;
    return x<y ? -1 : x>y;
}
/* A far tail has its peak between the break points and much narrower than
 * their spacing. Find it by golden section around the best point, and add
 * break points to suit its width. Returns the new number of points. */
static int add_peak(LogFunction f,const void *context,double *point,int n) {
    int best=0;
    double top=-INFINITY;
    for(int i=0;i<n;i++) {
        double v=f(point[i],context);
        if(v>top) { top=v; best=i; }
    }
    double a=point[best>0 ? best-1 : 0], b=point[best<n-1 ? best+1 : n-1];
    for(int i=0;i<100 && b-a>1e-15*fmax(1,fabs(a));i++) {
        double c=b-0.6180339887498949*(b-a), d=a+0.6180339887498949*(b-a);
        if(f(c,context)>f(d,context)) b=d; else a=c;
    }
    double peak=(a+b)/2, height=f(peak,context);
    if(!(height>top+1)) return n;
    double width=fmax(point[n-1]-point[0],0);
    for(int i=0;i<200 && width>0;i++) {
        if(height-fmax(f(peak-width,context),f(peak+width,context))<2) break;
        width/=2;
    }
    static const double step[]={0,1,3,8,20,60};
    double first=point[0], last=point[n-1];
    for(int i=0;i<6;i++) for(int sign=-1;sign<=1 && n<MAX_POINTS;sign+=2)
        point[n++]=fmin(last,fmax(first,peak+sign*step[i]*width));
    return n;
}
/* ln of the integral of exp(f) over the range spanned by the break points. */
static double log_integral(LogFunction f,const void *context,double *point,int n) {
    Integrand g={f,context,-INFINITY,0,0,200000};
    double whole[MAX_POINTS], coarse=0;
    qsort(point,n,sizeof *point,ascending);
    n=add_peak(f,context,point,n);
    qsort(point,n,sizeof *point,ascending);
    for(int i=0;i<n;i++) {
        g.top=fmax(g.top,f(point[i],context));
        if(i) g.top=fmax(g.top,f((point[i-1]+point[i])/2,context));
    }
    if(!isfinite(g.top)) return -INFINITY;
    for(int i=1;i<n;i++) {
        whole[i]=point[i]>point[i-1] ? gauss_panel(&g,point[i-1],point[i]) : 0;
        coarse+=whole[i];
    }
    g.floor=1e-17*coarse;
    /* A large logarithm carries its own rounding error. */
    g.noise=fmax(2e-14,8*DBL_EPSILON*fabs(g.top));
    double sum=0;
    for(int i=1;i<n;i++)
        if(point[i]>point[i-1]) sum+=adapt(&g,point[i-1],point[i],whole[i],0,INFINITY);
    return g.top+log(sum);
}
static const double spread[]={0,1,2,3,4,6,8,11,15,20,28,40};
#define SPREADS 12

/* Above this noncentrality these integrals are used; they are accurate there,
 * and far faster than the Poisson mixtures. */
#define NCP_INTEGRAL 2e5
/* Beyond this a noncentral chi-squared is narrower than the spacing of the
 * doubles around its mean, df + ncp. */
#define NCP_MAX 1e150
static int chi_point(double df,double ncp) {
    return ncp>0 && df>=0 && isfinite(ncp) && isfinite(df) && (ncp>=NCP_MAX || df>=NCP_MAX);
}

/* ---- Noncentral chi-squared ------------------------------------------ */

/* ln of the density by the uniform (Debye) expansion of the Bessel function,
 * for sqrt(nu^2 + ncp x) of 1e5 or more, with nu = df / 2 - 1. */
typedef struct { double df,ncp; } Chi;
static double chi_root(double x,double df,double ncp) { return hypot(df/2-1,sqrt(ncp)*sqrt(x)); }
static dd chi_log_density(dd x,const Chi *c) {
    dd nu=two_sum(c->df/2,-1), product=mul(dd_of(c->ncp),x);
    /* For df far beyond everything else the distribution is normal to double
     * precision, with the skewness removed. */
    if(c->df>=1e20 && c->df>c->ncp) {
        double variance=2*(c->df+2*c->ncp);
        double z=sub(x,two_sum(c->df,c->ncp)).hi/sqrt(variance);
        double skew=8*(c->df+3*c->ncp)/(variance*sqrt(variance));
        return dd_of(-0.5*z*z+skew/6*z*(z*z-3)-0.5*log(2*M_PI*variance));
    }
    dd r=sqrt_dd(add(mul(nu,nu),product));
    double t=nu.hi/r.hi, t2=t*t;
    double series=(3-5*t2)/(24*r.hi)+(81-462*t2+385*t2*t2)/(1152*r.hi*r.hi);
    dd sum=add(nu,r), ratio, main;
    if(nu.hi*nu.hi<product.hi) {
        /* ncp x dominates: write r - (x + ncp) / 2 and x - (nu + r) so that no
         * large terms cancel, whatever the size of x and ncp. */
        dd gap=sub(x,dd_of(c->ncp));
        dd roots=add(sqrt_dd(x),sqrt_dd(dd_of(c->ncp)));
        dd difference=divide(gap,roots);
        main=sub(divide(mul(nu,nu),add(r,sqrt_dd(product))),
                 scale2(mul(difference,difference),-1));
        dd above=divide(sub(mul(x,gap),mul(nu,nu)),add(x,r));     /* x - r */
        ratio=divide(sub(above,nu),sum);
    } else {
        main=sub(r,scale2(add(x,dd_of(c->ncp)),-1));
        ratio=divide(sub(x,sum),sum);
    }
    dd l=add(main,mul(nu,log1p_dd(ratio)));                /* nu ln(x / (nu + r)) */
    return add(l,dd_of(log1p(series)-M_LN2-0.5*log(2*M_PI*r.hi)));
}
static int chi_huge(double x,double df,double ncp) {
    return ncp>0 && ncp<NCP_MAX && df>=0 && df<NCP_MAX && x>0 && x<1e300 && chi_root(x,df,ncp)>=1e5;
}
typedef struct { Chi chi; double x,side; dd base; } ChiTail;
static double chi_tail_term(double t,const void *context) {
    const ChiTail *c=context;
    dd at=two_sum(c->x,c->side*t);
    if(!(at.hi>0)) return -INFINITY;
    return sub(chi_log_density(at,&c->chi),c->base).hi;
}
/* ln of the tail that x points into, away from the mean; which one it is goes
 * to *below. */
static double chi_huge_tail(double x,double df,double ncp,int *below) {
    ChiTail c={{df,ncp},x,0,{0,0}};
    double sd=sqrt(2*(df+2*ncp));
    *below=x<df+ncp;
    c.side=*below ? -1 : 1;
    c.base=chi_log_density(dd_of(x),&c.chi);
    if(x>=1e17 && x>100*(df+ncp)) {
        /* Far beyond every parameter: the density over minus its slope. */
        double r=chi_root(x,df,ncp);
        return c.base.hi-log(0.5-(df/2-1+r)/(2*x));
    }
    double step=fmin(sd,x)/1e4;
    double slope=(chi_tail_term(step,&c))/step;
    double width=1/fmax(fabs(slope),1/sd);
    double point[64]; int n=0;
    point[n++]=0;
    for(int k=0;k<40;k++) {
        double t=width*ldexp(0.5,k);
        if(*below && t>=x) { point[n++]=x; break; }
        point[n++]=t;
        if(chi_tail_term(t,&c)<-50) break;
    }
    return c.base.hi+log_integral(chi_tail_term,&c,point,n)+c.base.lo;
}
static double chi_huge_log(double x,double df,double ncp,int lower) {
    int below;
    double tail=chi_huge_tail(x,df,ncp,&below);
    if(lower==below) return tail;
    return tail>-M_LN2 ? log(-expm1(tail)) : log1p(-exp(tail));
}

/* ---- Noncentral beta and F with a huge ncp ---------------------------- */

/* B <= y exactly when a chi-squared with 2b degrees of freedom is at least
 * c X, where X is the noncentral numerator and c = (1 - y) / y. */
typedef struct { Chi chi; double b,c,mean,sd,logx; int lower; } BetaInt;
static double beta_term(double u,const void *context) {
    const BetaInt *s=context;
    dd at=two_sum(s->mean,u*s->sd);
    if(!(at.hi>0)) return -INFINITY;
    double density=chi_root(at.hi,s->chi.df,s->chi.ncp)>=2e4 ? chi_log_density(at,&s->chi).hi
                   : dnchisq(at.hi,s->chi.df,s->chi.ncp,1);
    double half=s->c*at.hi/2;
    if(s->lower<0)                                  /* the density in y */
        return density+dgamma(half,s->b,1,1)-M_LN2+log(at.hi)-2*s->logx;
    if(s->b>=1e6 && half>0 && isfinite(half))      /* smooth, where R's is not */
        return density+gamma_huge_log(two_prod(s->c/2,at.hi),s->b,!s->lower);
    return density+pgamma(half,s->b,1,!s->lower,1);
}
/* A huge ncp, or shapes beyond what Mathlib can search. */
static int beta_huge(double a,double b,double c,double ncp) {
    return a>0 && b>0 && a<NCP_MAX && b<NCP_MAX && ncp>0 && ncp<NCP_MAX &&
           (ncp>NCP_INTEGRAL || a>=1e14 || b>=1e14) && c>0 && isfinite(c);
}
/* ln P(B <= y) if lower is 1, ln P(B > y) if 0, ln density if -1. */
static double beta_huge_integral(double a,double b,double c,double ncp,int lower,double logx) {
    BetaInt s={{2*a,ncp},b,c,2*a+ncp,sqrt(2*(2*a+2*ncp)),logx,lower};
    double point[MAX_POINTS]; int n=0;
    /* In a far tail the product of the numerator's density and the chi-squared
     * probability peaks many standard deviations from either: at sqrt(X) =
     * root below, where the exponents balance. */
    double side=lower==0 ? 0 : 1, shape=lower==0 ? b : fmax(b-1,0);
    double rise=1+side*c, lambda=sqrt(ncp);
    double root=(lambda+hypot(lambda,sqrt(8*shape)*sqrt(rise)))/(2*rise), peak=root*root;
    double width=2*root/sqrt(rise);
    double first=-s.mean/s.sd, centre=(peak-s.mean)/s.sd;
    for(int i=0;i<SPREADS;i++) for(int sign=-1;sign<=1;sign+=2) {
        point[n++]=fmax(first,sign*spread[i]);
        point[n++]=fmax(first,centre+sign*spread[i]*width/s.sd);
        /* Around the step of the chi-squared probability, c X / 2 = b. */
        double at=(b+sign*spread[i]*sqrt(b))*2/c;
        if(fabs(at-s.mean)<60*s.sd) point[n++]=fmax(first,(at-s.mean)/s.sd);
    }
    int kept=0;
    for(int i=0;i<n;i++) if(isfinite(point[i])) point[kept++]=point[i];
    return log(s.sd)+log_integral(beta_term,&s,point,kept);
}
static double beta_huge_log(double a,double b,double c,double ncp,int lower) {
    double r=beta_huge_integral(a,b,c,ncp,lower,0);
    if(r>-M_LN2) r=log1p(-exp(beta_huge_integral(a,b,c,ncp,!lower,0)));
    return r;
}

/* ---- Noncentral t ------------------------------------------------------ */

/* ln(a^a e^-a / Gamma(a)), through Stirling's remainder so that nothing
 * cancels for a large a. */
static double log_gamma_norm(double a) { return 0.5*log(a/(2*M_PI))-stirlerr(a); }

/* T <= t exactly when Z + ncp <= t s, where df s^2 is chi-squared with df.
 * The integral is over v = ln s - centre. */
typedef struct { double t,df,ncp,centre,centre_low,constant; int transition,kind; } Student;
static double expm1_minus(double y) {
    if(fabs(y)>=0.5) return expm1(y)-y;
    double term=y*y/2, sum=term;
    for(int k=3;k<30;k++) { term*=y/k; sum+=term; }
    return sum;
}
static double student_term(double v,const void *context) {
    const Student *s=context;
    /* u = ln s in two parts: a rounding error in u is multiplied by df. */
    dd sum=two_sum(s->centre,v);
    double u=sum.hi, low=sum.lo+s->centre_low;
    double density=s->constant-s->df/2*expm1_minus(2*u)-s->df*expm1(2*u)*low;
    if(!(density>-1e300)) return -INFINITY;
    /* With the centre at ln(ncp / t), t s - ncp has no cancellation. */
    /* For a huge df the mass is near u = 0, where t expm1(u) + (t - ncp)
     * keeps the difference exact; the origin stays at the mass, so that the
     * narrow density is sampled without rounding. */
    double z=s->transition ? s->ncp*expm1(v) :
             s->df>1e7 ? s->t*expm1(u)+(s->t-s->ncp) :
             s->t<1e100 ? s->t*exp(u)-s->ncp : exp(u+log(s->t))-s->ncp;
    if(s->kind==2) return density+u-z*z/2-M_LN_SQRT_2PI;
    return density+pnorm(z,0,1,s->kind==0,1);
}
/* Beyond this the series in tails.h loses the tail. */
#define STUDENT_FAR 1e7
static int student_extreme(double t,double df,double ncp) {
    return df>0 && isfinite(df) && isfinite(ncp) && isfinite(t) &&
           !(df>=0.01 && df<=1e7 && fabs(ncp)<=1e4 && fabs(t)<STUDENT_FAR);
}
/* When Z is negligible next to ncp, T is ncp / S: a chi-squared tail. */
static double student_shifted(double t,double df,double ncp,int kind) {
    if(ncp<0) { t=-t; ncp=-ncp; if(kind<2) kind=!kind; }
    if(!(t>0)) return kind==1 ? 0 : -INFINITY;
    double s=ncp/t, y=df/2*s*s;                        /* df S^2 / 2 at T = t */
    if(kind==2) {
        double lf=log_gamma_norm(df/2)+M_LN2-df/2*expm1_minus(2*log(s))-log(s);
        return lf+log(s)-log(t);
    }
    return pgamma(y,df/2,1,kind==1,1);                 /* lower T is upper S */
}
/* ln of the lower tail (kind 0), the upper tail (1) or the density (2). */
static double student_integral(double t,double df,double ncp,int kind) {
    if(fabs(ncp)>=1e15 && fabs(ncp)>=1e8*sqrt(fmax(df,1))) return student_shifted(t,df,ncp,kind);
    if(df>=1e20) {
        /* S is 1 to within 1e-10: a normal with its little extra spread. */
        double spread=hypot(1,t/sqrt(2*df)), z=(t-ncp)/spread;
        return kind==2 ? dnorm(z,0,1,1)-log(spread) : pnorm(z,0,1,kind==0,1);
    }
    if(t<0) { t=-t; ncp=-ncp; if(kind<2) kind=!kind; }
    Student s={t,df,ncp,0,0,0,t>0 && ncp>0 && df<=1e7,kind};
    s.constant=log_gamma_norm(df/2)+M_LN2;
    if(s.transition) {
        dd centre=sub(ln_dd(dd_of(ncp)),ln_dd(dd_of(t)));
        s.centre=centre.hi; s.centre_low=centre.lo;
    }
    /* Below u0, t s no longer changes the normal factor. */
    double u0=fmin(-40,log(1e-18)-log(fmax(t,1))-log(fmax(fabs(ncp),1)));
    double umax=fmax(1,0.5*log(2000/df));
    double point[MAX_POINTS]; int n=0;
#define ADD(at) do { double u_=(at); if(n<MAX_POINTS) point[n++]=fmin(umax,fmax(u0,u_))-s.centre; } while(0)
    ADD(u0); ADD(umax);
    if(df>1) {
        double sd=1/sqrt(2*df);
        for(int i=0;i<SPREADS;i++) { ADD(spread[i]*sd); ADD(-spread[i]*sd); }
    } else {
        static const double fixed[]={-60,-30,-15,-8,-4,-2,-1,0,0.5,1,1.5,2,3,4,5,6,8};
        static const double back[]={0.5,1,2,3,4,6};
        for(int i=0;i<17;i++) ADD(fixed[i]);
        for(int i=0;i<6;i++) ADD(umax-back[i]);
        for(int i=1;i<6;i++) ADD(u0/ldexp(1,i));
    }
    if(t>0) {
        static const double z[]={0,1,2,4,8,16,38};
        for(int i=0;i<7;i++) for(int sign=-1;sign<=1;sign+=2) {
            double target=ncp+sign*z[i];
            if(target>0) ADD(s.transition ? s.centre+log1p(sign*z[i]/ncp) : log(target)-log(t));
        }
        /* The peak of the product lies between the two. */
        if(ncp>0) for(int i=1;i<16;i++) ADD((log(ncp)-log(t))*i/16);
    }
#undef ADD
    double result=log_integral(student_term,&s,point,n);
    /* The part below u0, where s^2 is a small gamma variable. */
    double below=2*u0>-600 ? pgamma(df/2*exp(2*u0),df/2,1,1,1)
                           : df/2*(log(df/2)+2*u0)-lgamma1p(df/2);
    below+=kind==2 ? dnorm(-ncp,0,1,1)+u0+log(df/(df+1)) : pnorm(-ncp,0,1,kind==0,1);
    if(below>-INFINITY) {
        double top=fmax(result,below);
        result=top+log(exp(result-top)+exp(below-top));
    }
    return result;
}
