/* The studentized range. Mathlib integrates to about 1e-7 and forms the upper
 * tail as 1 - lower, so small tails are lost. Here each tail is integrated
 * directly, with the trapezoidal rule, which converges geometrically for these
 * smooth integrands. GPL-2-or-later. Included by bridge.c after special.h. */

static double normal_pdf(double z) { return exp(-z*z/2)*0.3989422804014326779; }
static double normal_cdf(double z) { return erfc(-z*M_SQRT1_2)/2; }
/* Phi(z) - Phi(z - w) without cancellation. */
static double normal_mass(double z,double w) {
    if(w<1) {
        static const double node[]={0.1834346424956498,0.5255324099163290,
                                    0.7966664774136267,0.9602898564975363};
        static const double weight[]={0.3626837833783620,0.3137066458778873,
                                      0.2223810344533745,0.1012285362903763};
        double middle=z-w/2, sum=0;
        for(int i=0;i<4;i++)
            sum+=weight[i]*(normal_pdf(middle-w/2*node[i])+normal_pdf(middle+w/2*node[i]));
        return sum*w/2;
    }
    if(z-w>0) return (erfc((z-w)*M_SQRT1_2)-erfc(z*M_SQRT1_2))/2;
    return normal_cdf(z)-normal_cdf(z-w);
}
/* The integrand of range_tail() at z. */
static double range_term(double z,double w,double k,int upper) {
    if(upper) {
        double a=normal_cdf(z), ratio=a>0 ? normal_cdf(z-w)/a : 1;
        /* ln a from its complement near 1, so that k does not multiply
         * a rounding error. */
        double all=exp((k-1)*(a>0.5 ? log1p(-normal_cdf(-z)) : log(a)));
        return normal_pdf(z)*all*(ratio<1 ? -expm1((k-1)*log1p(-ratio)) : 1);
    }
    double mass=normal_mass(z,w);
    double ln=mass>0.5 ? log1p(-(normal_cdf(-z)+normal_cdf(z-w))) : log(mass);
    return mass>0 ? normal_pdf(z)*exp((k-1)*ln) : 0;
}
/* The range of k standard normals: P(range > w) if upper, else P(range <= w). */
static double range_tail(double w,double k,int upper) {
    /* The integrand is about 1 / sqrt(2 ln k) wide. */
    double mode=sqrt(2*log(k)), h=fmin(0.125,0.5/sqrt(fmin(k,upper ? 1000 : 2e4))), from, to, sum=0;
    if(upper) { from=fmin(w/2,0)-9; to=fmax(w/2,mode)+10; }
    else { from=-10; to=fmin(w,2*mode+10)+10; }
    double first=floor(from/h), last=floor(to/h);
    if(last-first>600) {
        /* Most of that is negligible: the integrand has one peak, so a coarse
         * pass finds where it is not, leaving a margin of one coarse step. */
        double low=last, high=first, top=0, value[700];
        double stride=ceil((last-first)/640);
        int n=0;
        for(double i=first;i<=last && n<700;i+=stride,n++) {
            value[n]=range_term(i*h,w,k,upper);
            top=fmax(top,value[n]);
        }
        for(int m=0;m<n;m++) if(value[m]>1e-20*top) {
            low=fmin(low,first+m*stride); high=fmax(high,first+m*stride);
        }
        if(top>0) { first=fmax(first,low-stride); last=fmin(last,high+stride); }
    }
    for(double i=first;i<=last;i++) sum+=range_term(i*h,w,k,upper);
    return k*h*sum;
}
/* The same for the largest of `groups` independent ranges. */
static double ranges_tail(double w,double k,double groups,int upper) {
    if(!(w>0)) return upper;
    /* Certainly 1 to double precision: the range can only exceed so small a
     * w, and cannot exceed so large a one. */
    if(upper && w<1 && (k-1)*log(0.8*w)+log(k)<-40) return 1;
    if(!upper && w*w/4>2*log(k)+log(groups)+40) return 1;
    if(upper) {
        if(w>80) return 0;
        double one=range_tail(w,k,1);
        if(one>0.5) one=1-range_tail(w,k,0);
        return groups==1 ? one : -expm1(groups*log1p(-one));
    }
    if(w>80) return 1;
    double one=range_tail(w,k,0);
    if(one>0.5) return exp(groups*log1p(-range_tail(w,k,1)));
    return groups==1 ? one : pow(one,groups);
}
/* ln of ranges_tail(), also where that is below the range of a double. */
static double ln_ranges(double w,double k,double groups,int upper) {
    /* Far out only one pair of the normals is that far apart. */
    if(upper && w>50 && w*w/12>log(k)+40 && w*w/4>log(k*(k-1))+log(groups)+40)
        return log(groups)+log(k)+log(k-1)+pnorm(w*M_SQRT1_2,0,1,0,1);
    if(upper || !(w>0)) {
        double tail=ranges_tail(w,k,groups,upper);
        return tail>0 ? log(tail) : -INFINITY;
    }
    /* The lower tail: P(range <= w) of one group, to the power groups. */
    if(w*w/4>2*log(k)+log(groups)+40) return 0;
    double one=w>80 ? 1 : range_tail(w,k,0);
    if(one>0.5) return groups*log1p(-range_tail(w,k,1));
    if(one>1e-290) return groups*log(one);
    double constant=M_LN_SQRT_2PI;
    if(w*w*k<1e-16)
        return groups*(0.5*log(k)+(k-1)*(log(w)-constant));
    /* Integrate relative to the largest term, which is at w / 2. */
    double top=(k-1)*log(normal_mass(w/2,w));
    if(!isfinite(top)) return -INFINITY;
    if(groups*top<-1e12) return groups*top;          /* the rest is rounding */
    double h=fmin(0.125,0.5/sqrt(fmin(k,2e4))), sum=0;
    for(int side=-1;side<=1;side+=2)
        for(long i=side<0;i<20000;i++) {
            double z=w/2+side*i*h, mass=normal_mass(z,w);
            double v=mass>0 ? exp((k-1)*log(mass)-top-z*z/2-constant) : 0;
            sum+=v;
            if(!(v>1e-18*sum)) break;
        }
    return groups*(top+log(k*h*sum));
}
/* With very many means each range probability costs thousands of terms, and a
 * quantile search asks for tens of thousands at neighbouring w. ln T is smooth
 * in ln w, so there it is kept as Chebyshev series on short intervals, each
 * checked by the size of its last coefficients. Calls are serialized by the
 * library's lock. */
#define CACHE_SLOTS 512
#define CACHE_NODES 14
typedef struct { double index,k,groups; int upper,state,visits; double c[CACHE_NODES]; } Segment;
static Segment segments[CACHE_SLOTS];
static double log_ranges(double w,double k,double groups,int upper) {
    if(k>1000 && w>0 && w<80) {
        double position=log(w)*32, index=floor(position);
        Segment *g=&segments[((long)index*2+upper)&(CACHE_SLOTS-1)];
        if(!(g->index==index && g->k==k && g->groups==groups && g->upper==upper)) {
            g->index=index; g->k=k; g->groups=groups; g->upper=upper;
            g->state=g->visits=0;
        }
        /* A series is built once an interval has proved to be popular. */
        if(!g->state && ++g->visits>6) {
            double value[CACHE_NODES], top=0;
            int usable=1;
            for(int i=0;i<CACHE_NODES && usable;i++) {
                double at=(index+0.5+0.5*cos(M_PI*(i+0.5)/CACHE_NODES))/32;
                value[i]=ln_ranges(exp(at),k,groups,upper);
                usable=value[i]>-690;
            }
            for(int j=0;j<CACHE_NODES && usable;j++) {
                double sum=0;
                for(int i=0;i<CACHE_NODES;i++) sum+=value[i]*cos(M_PI*j*(i+0.5)/CACHE_NODES);
                g->c[j]=2*sum/CACHE_NODES;
                top=fmax(top,fabs(value[j]));
            }
            if(usable) usable=fabs(g->c[CACHE_NODES-1])+fabs(g->c[CACHE_NODES-2])<=2e-14*fmax(1,top);
            g->state=usable ? 1 : 2;
        }
        if(g->state==1) {
            double x=2*(position-index)-1, b1=0, b2=0;
            for(int j=CACHE_NODES-1;j>0;j--) { double b0=2*x*b1-b2+g->c[j]; b2=b1; b1=b0; }
            return x*b1-b2+g->c[0]/2;
        }
    }
    return ln_ranges(w,k,groups,upper);
}
/* ln of the integrand over t = ln s, where df s^2 is chi-squared with df. */
typedef struct { double q,k,groups,df,constant; int upper; } Range;
static double range_integrand(const Range *r,double t) {
    double density=r->constant+r->df*(t-expm1(2*t)/2);
    if(!(density>-1e300)) return -INFINITY;
    return density+log_ranges(r->q*exp(t),r->k,r->groups,r->upper);
}
/* Below two degrees of freedom the density of s has a long tail towards zero.
 * With x = ln(q s) the range probability T(x) no longer depends on q or df, so
 * it is kept at fixed quadrature points and reused. Calls are serialized by the
 * library's lock. */
#define RANGE_NODES 2720
typedef struct { double k,groups,width; int panels; double value[2][RANGE_NODES]; } RangeTable;
static RangeTable table;
static double range_log(double x,int upper) {
    return ln_ranges(exp(x),table.k,table.groups,upper);
}
typedef struct { double logq,df,constant,start,at_start,power; } Sparse;
static double sparse_density(double u,const Sparse *r) {
    return r->constant-r->df/2*expm1_minus(2*u);
}
/* Below the table T is 1 (upper) or falls as a power of q s (lower). */
static double sparse_left(double u,const void *context) {
    const Sparse *r=context;
    return sparse_density(u,r)+r->at_start+r->power*(u+r->logq-r->start);
}
static double log_sum(double a,double b) {
    double top=fmax(a,b);
    return top>-INFINITY ? top+log(exp(a-top)+exp(b-top)) : top;
}
static double log_sparse(double logq,double groups,double k,double df,int upper) {
    static const double node[]={0.0950125098376374,0.2816035507792589,0.4580167776572274,
        0.6178762444026438,0.7554044083550030,0.8656312023878318,0.9445750230732326,0.9894009349916499};
    static const double weight[]={0.1894506104550685,0.1826034150449236,0.1691565193950025,
        0.1495959888165767,0.1246289712555339,0.0951585116824928,0.0622535239386479,0.0271524594117541};
    /* The table ends where the range is certainly below w = 80. */
    double end=log(80.0);
    if(table.k!=k || table.groups!=groups) {
        table.k=k; table.groups=groups;
        table.width=k*groups>1e4 ? 0.25 : 0.5;
        table.panels=(int)ceil(42.4/table.width);
        for(int side=0;side<2;side++)
            for(int i=0;i<RANGE_NODES;i++) table.value[side][i]=NAN;
    }
    double width=table.width, start=end-table.panels*width;
    Sparse r={logq,df,log_gamma_norm(df/2)+M_LN2,start,0,0};
    double term[RANGE_NODES], top=-INFINITY;
    for(int i=0;i<table.panels*16;i++) {
        int half=i%16, at=half<8 ? half : half-8;
        double x=start+(i/16+0.5)*width+(half<8 ? -1 : 1)*node[at]*width/2;
        double density=sparse_density(x-logq,&r);
        term[i]=-INFINITY;
        if(density>-1e300) {
            double *kept=&table.value[upper][i];
            if(isnan(*kept)) *kept=range_log(x,upper);
            term[i]=density+*kept+log(weight[at]*width/2);
        }
        top=fmax(top,term[i]);
    }
    double result=-INFINITY;
    if(top>-INFINITY) {
        double sum=0;
        for(int i=0;i<table.panels*16;i++) sum+=exp(term[i]-top);
        result=top+log(sum);
    }
    double u=start-logq;
    if(upper) {
        double below=2*u>-600 ? pgamma(df/2*exp(2*u),df/2,1,1,1)
                              : df/2*(log(df/2)+2*u)-lgamma1p(df/2);
        result=log_sum(result,below);
    } else {
        /* Above the table T is 1. */
        double high=end-logq;
        if(2*high<600) result=log_sum(result,pgamma(df/2*exp(2*high),df/2,1,0,1));
        r.at_start=range_log(start,0);
        r.power=(k-1)*groups;
        if(!(r.at_start>-INFINITY))     /* T underflows: use its leading term */
            r.at_start=r.power*(start+log(0.3989422804014327))+groups*log(k);
        static const double back[]={0,0.5,1,2,4,8,16,32,64};
        static const double bulk[]={-8,-4,-2,-1,0,0.5,1,2,3,4,6,8};
        double point[MAX_POINTS]; int n=0;
        double from=u-800/(df+r.power);
        for(int i=0;i<9;i++) point[n++]=fmax(from,u-back[i]);
        for(int i=0;i<12;i++) point[n++]=fmin(u,fmax(from,bulk[i]));
        point[n++]=from;
        result=log_sum(result,log_integral(sparse_left,&r,point,n));
    }
    return fmin(result,0);
}
/* ln P(Q > q) if upper, else ln P(Q <= q). */
static double log_studentized(double q,double groups,double k,double df,int upper) {
    if(isinf(q)) return upper ? -INFINITY : 0;
    if(df>=1e20) return ln_ranges(q,k,groups,upper);
    /* The fixed points of the table resolve only a gentle T: a lower tail
     * that rises as a high power of q s goes the other way. */
    if(df<2 && (upper || (k-1)*groups<=30)) return log_sparse(log(q),groups,k,df,upper);
    Range r={q,k,groups,df,0,upper};
    r.constant=0.5*log(df/(4*M_PI))-stirlerr(df/2)+M_LN2;
    /* Find the peak by scanning, then refine it by golden section. */
    double best=0, top=range_integrand(&r,0), step=0.5;
    for(double t=-1;t>-800;t*=1.25) {
        double v=range_integrand(&r,t);
        if(v>top) { top=v; best=t; }
    }
    for(double t=0.25;t<6;t+=0.25) {
        double v=range_integrand(&r,t);
        if(v>top) { top=v; best=t; }
    }
    if(top==-INFINITY) return -INFINITY;
    step=fmax(0.5,fabs(best)*0.3);
    for(int i=0;i<60 && step>1e-3/sqrt(df);i++) {
        double left=range_integrand(&r,best-step), right=range_integrand(&r,best+step);
        if(left>top && left>=right) { top=left; best-=step; }
        else if(right>top) { top=right; best+=step; }
        else step/=2;
    }
    /* The width, from where the integrand has fallen by a factor e^2. */
    double width=1/sqrt(df);
    for(int i=0;i<80;i++) {
        if(top-fmin(range_integrand(&r,best+width),range_integrand(&r,best-width))<2) width*=1.5;
        else if(top-fmax(range_integrand(&r,best+width),range_integrand(&r,best-width))>4) width/=1.5;
        else break;
    }
    /* Trapezoidal sum, halving the step until it no longer changes. */
    double h=fmin(width/3,0.5), previous=0, sum=1;
    for(int pass=0;pass<7;pass++) {
        for(int direction=-1;direction<=1;direction+=2) {
            int small=0;
            for(long i=1;i<20000 && small<3;i+=pass ? 2 : 1) {
                double v=exp(range_integrand(&r,best+direction*i*h)-top);
                sum+=v;
                if(v<1e-18*sum) small++; else small=0;
            }
        }
        double area=sum*h;
        /* The error falls geometrically as the step is halved, so agreement to
         * 1e-9 leaves the newer sum at rounding level. */
        if(pass && fabs(area-previous)<=1e-9*area) { previous=area; break; }
        previous=area;
        h/=2;
    }
    return top+log(previous);
}
static int tukey_covers(double groups,double k,double df) {
    return groups>=1 && groups<1e300 && k>=2 && k<=1e15 && df>0;
}
static double rk_ptukey(double q,double groups,double k,double df,int lower,int logp) {
    if(!(tukey_covers(groups,k,df) && q>0 && isfinite(q))) return ptukey(q,groups,k,df,lower,logp);
    double v=log_studentized(q,groups,k,df,!lower);
    /* Near 1, the other tail gives the digits. */
    if(v>-M_LN2) v=log1p(-exp(log_studentized(q,groups,k,df,lower)));
    return logp ? v : exp(v);
}
/* Invert the smaller tail in ln q: bracket, then the Illinois method. */
static double rk_qtukey(double p,double groups,double k,double df,int lower,int logp) {
    if(!(tukey_covers(groups,k,df) && (logp ? p<0 && isfinite(p) : p>0 && p<1)))
        return qtukey(p,groups,k,df,lower,logp);
    double target;
    if(logp) {
        if(p>-M_LN2) { target=log(-expm1(p)); lower=!lower; } else target=p;
    } else if(p>0.5) { target=log1p(-p); lower=!lower; } else target=log(p);
    int upper=!lower;
    double sign=upper ? -1 : 1;                  /* so that gap grows with q */
#define GAP(x) (sign*(log_studentized(exp(x),groups,k,df,upper)-target))
    double a=log(4.0), b=a, fa=GAP(a), fb=fa, step=0.5;
    for(int i=0;i<60 && fa>0;i++,step*=2) { b=a; fb=fa; a-=step; fa=GAP(a); }
    for(int i=0;i<60 && fb<0;i++,step*=2) {
        a=b; fa=fb;
        /* Do not search beyond the largest double. */
        b=fmin(b+step,709.78); fb=GAP(b);
        if(b==709.78) break;
    }
    if(!(fa<=0 && fb>=0)) return fa>0 ? 0 : INFINITY;
    int side=0;
    for(int i=0;i<100 && b-a>2e-15*fmax(1,fabs(a));i++) {
        double x=isfinite(fa) && isfinite(fb) && fb!=fa ? b-fb*(b-a)/(fb-fa) : (a+b)/2;
        if(!(x>a && x<b)) x=(a+b)/2;
        double fx=GAP(x);
        if(fabs(fx)<5e-14) return exp(x);
        if(fx<0) { a=x; fa=fx; if(side<0) fb/=2; side=-1; }
        else { b=x; fb=fx; if(side>0) fa/=2; side=1; }
    }
#undef GAP
    return exp((a+b)/2);
}
