/* Standalone NativeCall ABI. Author: Dr Suman Khanal. GPL-2.0-or-later. */
#include <stdint.h>
#include <stddef.h>
#include <string.h>
#include <stdarg.h>
#include <stdio.h>
#include <limits.h>
#include <float.h>
#include <math.h>
#include <setjmp.h>
#if defined(_WIN32)
#include <windows.h>
#else
#include <pthread.h>
#endif
#include "config.h"
#include <Rmath.h>
#include <R_ext/Random.h>
_Static_assert(sizeof(double)==8 && sizeof(Int32)==4,"NativeCall ABI requires binary64 and 32-bit RNG words");
#if defined(_WIN32)
#define RK_API __declspec(dllexport)
#elif defined(HAVE_VISIBILITY_ATTRIBUTE)
#define RK_API __attribute__((visibility("default")))
#else
#define RK_API
#endif

static _Thread_local char rkm_error[512];
static _Thread_local jmp_buf rkm_jump;
static _Thread_local int rkm_inside;
#if defined(_WIN32)
static SRWLOCK rkm_lock=SRWLOCK_INIT;
static void rkm_mutex_lock(void) { AcquireSRWLockExclusive(&rkm_lock); }
static void rkm_mutex_unlock(void) { ReleaseSRWLockExclusive(&rkm_lock); }
#else
static pthread_mutex_t rkm_lock=PTHREAD_MUTEX_INITIALIZER;
static void rkm_mutex_lock(void) { pthread_mutex_lock(&rkm_lock); }
static void rkm_mutex_unlock(void) { pthread_mutex_unlock(&rkm_lock); }
#endif
static void rkm_fail(const char *format,...) {
    va_list ap; va_start(ap,format);
    vsnprintf(rkm_error,sizeof rkm_error,format,ap); va_end(ap);
    if(rkm_inside) longjmp(rkm_jump,1);
}
void rkm_kernel_abort(int status) { rkm_fail("Mathlib kernel aborted (%d)",status); }
RK_API const char *rkm_last_error(void) { return rkm_error; }
RK_API int rkm_abi_version(void) { return 1; }
RK_API double rkm_scalbn(double x,int n) { return scalbn(x,n); }
RK_API int rkm_exponent(double x) { int n=0; frexp(x,&n); return n; }
/* x^n as in R itself (src/main/arithmetic.c): multiply first, invert last, so
 * that for example R_pow_di(10, -3) is the double nearest to 0.001. */
double R_pow_di(double x,int n) {
    double result=1.;
    if(ISNAN(x)) return x;
    if(n!=0) {
        if(!R_FINITE(x)) return R_pow(x,(double)n);
        int negative=n<0;
        if(negative) n=-n;
        for(;;) {
            if(n&1) result*=x;
            if(n>>=1) x*=x; else break;
        }
        if(negative) result=1./result;
    }
    return result;
}
/* R's special cases; its finite powers go through rkm_accurate_pow. */
RK_API double rkm_power(double x,double y) { return R_pow(x,y); }
/* Floored remainder: the result takes the sign of the divisor, as R's %%.
 * fmod is exact and needs no long double, whose width differs by platform. */
RK_API double rkm_remainder(double a,double b) {
    if(b==0) return NAN;
    double remainder=fmod(a,b);
    if(remainder==0) return 0;
    if((remainder<0)!=(b<0)) remainder+=b;
    return remainder;
}

typedef double (*RkmCallback)(void);
typedef struct RkmRng {
    int kind,normal_kind;
    double normal_cache;
    Int32 state[625];
    RkmCallback uniform,normal;
} RkmRng;
static RkmRng *active;
static const int lengths[8]={3,2,2,625,101,0,101,6};
static RNGtype RNG_kind=MERSENNE_TWISTER;
static Sampletype Sample_kind=REJECTION;
static Int32 dummy[628];
typedef struct {int n_seed; Int32 *i_seed;} RNGTAB;
static RNGTAB RNG_Table[8]={{3,dummy},{2,dummy},{2,dummy},{625,dummy},
    {101,dummy},{0,dummy},{101,dummy},{6,dummy}};
#define RNG_DEFAULT MERSENNE_TWISTER
#define I1 (RNG_Table[RNG_kind].i_seed[0])
#define I2 (RNG_Table[RNG_kind].i_seed[1])
#define I3 (RNG_Table[RNG_kind].i_seed[2])
#define d2_32 4294967296.
#define i2_32m1 2.328306437080797e-10
#define KT 9.31322574615479e-10
#define KT_pos (RNG_Table[KNUTH_TAOCP].i_seed[100])
#define error(...) rkm_fail(__VA_ARGS__)
#undef _
#define R_INLINE inline
static double MT_genrand(void);
static Int32 KT_next(void);
static void RNG_Init_R_KT(Int32);
static void RNG_Init_KT2(Int32);
static void Randomize(RNGtype kind) { (void)kind; rkm_fail("Invalid zero RNG state"); }
static double rkm_user_uniform(void) {
    if(!active||!active->uniform) { rkm_fail("Missing uniform callback"); return 0.5; }
    return active->uniform();
}
#define norm_rand rkm_builtin_norm_rand
#define N01_kind mv_normal_kind
#include "../vendor/R/src/nmath/snorm.c"
#undef N01_kind
#undef norm_rand
#undef repeat
#undef C1
#undef C2
#undef g
#undef BIG
double norm_rand(void) {
    if(mv_normal_kind==USER_NORM) {
        if(!active||!active->normal) { rkm_fail("Missing normal callback"); return 0.0; }
        return active->normal();
    }
    return rkm_builtin_norm_rand();
}
#include "rng-kernels.inc"
#undef long
#undef error
#undef I1
#undef I2
#undef I3
#undef m1
#undef m2
#undef a12
#undef a13n
#undef a21
#undef a23n
#undef normc
#undef N
#undef M
#include "knuth.inc"
#include "jump-matrices.inc"

static int enter(RkmRng *r) {
    if(rkm_inside) { snprintf(rkm_error,sizeof rkm_error,"Reentrant native math is unsupported"); return 0; }
    rkm_mutex_lock();
    rkm_inside=1; rkm_error[0]=0; active=r;
    if(r) {
        RNG_kind=(RNGtype)r->kind; mv_normal_kind=(N01type)r->normal_kind;
        BM_norm_keep=r->normal_cache;
        memcpy(dummy,r->state,(size_t)lengths[r->kind]*sizeof(Int32));
    }
    return 1;
}
static void leave(void) {
    if(active) {
        memcpy(active->state,dummy,(size_t)lengths[active->kind]*sizeof(Int32));
        active->normal_cache=BM_norm_keep;
    }
    active=NULL; rkm_inside=0;
    rkm_mutex_unlock();
}
RK_API int rkm_rng_seed(RkmRng *r,uint32_t seed) {
    if(!r) { snprintf(rkm_error,sizeof rkm_error,"Null RNG handle"); return 0; }
    if(!enter(r)) return 0;
    if(setjmp(rkm_jump)) { leave(); return 0; }
    BM_norm_keep=0;
    if(r->kind!=USER_UNIF) RNG_Init((RNGtype)r->kind,seed);
    leave(); return 1;
}
RK_API int rkm_rng_switch(RkmRng *old,RkmRng *next) {
    if(!old||!next) { snprintf(rkm_error,sizeof rkm_error,"Null RNG handle"); return 0; }
    if(!enter(old)) return 0;
    if(setjmp(rkm_jump)) { leave(); return 0; }
    Int32 seed=(Int32)(unif_rand()*UINT_MAX);
    leave();
    return rkm_rng_seed(next,seed);
}
RK_API RkmRng *rkm_rng_new(int kind,uint32_t seed) {
    if(kind<0||kind>7) { snprintf(rkm_error,sizeof rkm_error,"Unknown RNG kind"); return NULL; }
    RkmRng *r=calloc(1,sizeof *r);
    if(!r) { snprintf(rkm_error,sizeof rkm_error,"Cannot allocate RNG"); return NULL; }
    r->kind=kind; r->normal_kind=INVERSION;
    if(!rkm_rng_seed(r,seed)) { free(r); return NULL; }
    return r;
}
RK_API void rkm_rng_free(RkmRng *r) { free(r); }
RK_API RkmRng *rkm_rng_copy(RkmRng *r) {
    if(!r) { snprintf(rkm_error,sizeof rkm_error,"Null RNG handle"); return NULL; }
    RkmRng *next=malloc(sizeof *next);
    if(next) memcpy(next,r,sizeof *r);
    else snprintf(rkm_error,sizeof rkm_error,"Cannot copy RNG");
    return next;
}
RK_API int rkm_rng_normal(RkmRng *r,int kind) {
    if(!r) { snprintf(rkm_error,sizeof rkm_error,"Null RNG handle"); return 0; }
    if(kind<0||kind>5) { snprintf(rkm_error,sizeof rkm_error,"Unknown normal kind"); return 0; }
    r->normal_kind=kind; r->normal_cache=0; return 1;
}
RK_API void rkm_rng_callbacks(RkmRng *r,RkmCallback uniform,RkmCallback normal) {
    if(!r) return;
    r->uniform=uniform; r->normal=normal;
}
RK_API double rkm_rng_cache(RkmRng *r,int write,double cache) {
    if(!r) { snprintf(rkm_error,sizeof rkm_error,"Null RNG handle"); return NAN; }
    if(write) r->normal_cache=cache;
    return r->normal_cache;
}
RK_API int rkm_rng_state(RkmRng *r,int32_t *words,size_t n,int write) {
    if(!r||!words) { snprintf(rkm_error,sizeof rkm_error,"Null RNG handle or state buffer"); return 0; }
    if(r->kind==USER_UNIF||n!=(size_t)lengths[r->kind]+1) {
        snprintf(rkm_error,sizeof rkm_error,"Invalid RNG state length or unsupported kind");
        return 0;
    }
    if(write) {
        int header=words[0], normal=(header%10000)/100;
        if(header<10000||header/10000!=1||header%100!=r->kind||normal<0||normal>5||
           (normal==USER_NORM&&!r->normal)) {
            snprintf(rkm_error,sizeof rkm_error,"Invalid RNG state header");
            return 0;
        }
        const uint32_t *s=(const uint32_t *)(words+1);
        uint32_t a=0,b=0;
        if(r->kind==3) {
            if(s[0]>624) { snprintf(rkm_error,sizeof rkm_error,"Invalid Mersenne-Twister state index"); return 0; }
            for(int i=1;i<625;i++) a|=s[i];
            if(!a) { snprintf(rkm_error,sizeof rkm_error,"All-zero Mersenne-Twister state"); return 0; }
        } else if(r->kind==7) {
            for(int i=0;i<3;i++) {
                if(s[i]>=4294967087u||s[i+3]>=4294944443u) { snprintf(rkm_error,sizeof rkm_error,"Out-of-range L'Ecuyer-CMRG state"); return 0; }
                a|=s[i]; b|=s[i+3];
            }
            if(!a||!b) { snprintf(rkm_error,sizeof rkm_error,"All-zero L'Ecuyer-CMRG state"); return 0; }
        } else if(r->kind==4||r->kind==6) {
            if(s[100]>100) { snprintf(rkm_error,sizeof rkm_error,"Invalid Knuth-TAOCP state index"); return 0; }
            for(int i=0;i<100;i++) { if(s[i]>=1073741824) { snprintf(rkm_error,sizeof rkm_error,"Out-of-range Knuth-TAOCP state"); return 0; } a|=s[i]; }
            if(!a) { snprintf(rkm_error,sizeof rkm_error,"All-zero Knuth-TAOCP state"); return 0; }
        } else if(r->kind==0) {
            if(!s[0]||s[0]>=30269||!s[1]||s[1]>=30307||!s[2]||s[2]>=30323) { snprintf(rkm_error,sizeof rkm_error,"Invalid Wichmann-Hill state"); return 0; }
        } else if(!s[0]||!s[1]||(r->kind==2&&!(s[1]&1))) { snprintf(rkm_error,sizeof rkm_error,"Invalid RNG state words"); return 0; }
        memcpy(r->state,s,(n-1)*sizeof(Int32));
        r->normal_kind=normal; r->normal_cache=0;
    } else {
        words[0]=10000+100*r->normal_kind+r->kind;
        memcpy(words+1,r->state,(n-1)*sizeof(Int32));
    }
    return 1;
}
RK_API int rkm_rng_jump(RkmRng *r,int substream) {
    if(!r) { snprintf(rkm_error,sizeof rkm_error,"Null RNG handle"); return 0; }
    if(r->kind!=LECUYER_CMRG) { snprintf(rkm_error,sizeof rkm_error,"Stream jump requires L'Ecuyer-CMRG"); return 0; }
    Uint64 (*a)[3]=substream?A1p76:A1p127,(*b)[3]=substream?A2p76:A2p127;
    Int32 next[6];
    for(int i=0;i<3;i++) {
        Uint64 x=0,y=0;
        for(int j=0;j<3;j++) {
            x=(x+a[i][j]*r->state[j])%4294967087u;
            y=(y+b[i][j]*r->state[j+3])%4294944443u;
        }
        next[i]=(Int32)x; next[i+3]=(Int32)y;
    }
    memcpy(r->state,next,sizeof next); r->normal_cache=0; return 1;
}
#include "uniform.h"
static double wilcox_m=-1,wilcox_n=-1;
static void rkm_wilcox_prepare(double m,double n) {
    double a=fmin(m,n),b=fmax(m,n);
    if(a!=wilcox_m||b!=wilcox_n) { wilcox_free(); wilcox_m=a; wilcox_n=b; }
}
/* sin, cos and tan of pi * x. Without a system sinpi, R's standalone sources
 * evaluate sin(M_PI * x) for |x| up to 1, which loses relative accuracy near the
 * zeros and poles. Folding the argument to at most 1/4 first is exact. */
static double rk_sinpi(double x) {
    if(isnan(x)) return x;
    if(!isfinite(x)) return NAN;
    double r=fmod(x,2.);
    if(r<=-1) r+=2; else if(r>1) r-=2;
    if(r>0.5) r=1-r; else if(r<-0.5) r=-1-r;
    if(r==0) return 0;
    return fabs(r)<=0.25 ? sin(M_PI*r) : copysign(cos(M_PI*(0.5-fabs(r))),r);
}
static double rk_cospi(double x) {
    if(isnan(x)) return x;
    if(!isfinite(x)) return NAN;
    double r=fmod(fabs(x),2.),sign=1;
    if(r>1) r=2-r;
    if(r>0.5) { r=1-r; sign=-1; }
    if(r==0.5) return 0;
    return sign*(r<=0.25 ? cos(M_PI*r) : sin(M_PI*(0.5-r)));
}
static double rk_tanpi(double x) {
    if(isnan(x)) return x;
    if(!isfinite(x)) return NAN;
    double r=fmod(x,1.);
    if(r<=-0.5) r+=1; else if(r>0.5) r-=1;
    if(r==0) return 0;
    if(r==0.5) return NAN;
    if(fabs(r)==0.25) return copysign(1,r);
    return fabs(r)<0.25 ? tan(M_PI*r) : copysign(1/tan(M_PI*(0.5-fabs(r))),r);
}
/* R computes qf as 1/qbeta(..) - 1, which cancels when the quantile is small
 * (qf(1e-10, 1, 1) gave 0). There the other beta variable is small and can be
 * used directly; R's formula is kept where it is accurate. */
static double rk_qf(double p,double df1,double df2,int lower,int logp) {
    if(df1>0 && df2>0 && df1<=4e5 && df2<=4e5 && (logp ? p<=0 : p>=0 && p<=1)) {
        double z=qbeta(p,df1/2,df2/2,lower,logp);
        if(z>=0 && z<=0.5) return z/(1-z)*(df2/df1);
    }
    return qf(p,df1,df2,lower,logp);
}
/* R turns an upper-tail probability into 1 - p and allows a relative error of
 * 1000 epsilon on it, which loses small tails. When the upper tail is at most
 * one half, add it up from the top of the support instead. */
static double rk_qhyper(double p,double red,double black,double n,int lower,int logp) {
    double m=nearbyint(red), b=nearbyint(black), k=nearbyint(n);
    if(isfinite(m) && isfinite(b) && isfinite(k) && m>=0 && b>=0 && k>=0 && k<=m+b &&
       (logp ? p<0 && isfinite(p) : p>0 && p<1)) {
        double tail;  /* log of the upper tail that is asked for */
        if(!lower) tail=logp ? p : log(p);
        /* 1 - p is only known to within the rounding of p itself. */
        else tail=log((logp ? -expm1(p) : 1-p)+0x1p-53);
        if(tail<=-M_LN2) {
            double first=fmax(0,k-b), x=fmin(k,m);
            double term=dhyper(x,m,b,k,1), sum=-INFINITY;
            double limit=tail+1000*DBL_EPSILON;
            while(x>first) {
                double next=logspace_add(sum,term);
                if(next>limit) break;
                sum=next;
                term+=log(x/(m-x+1)*((b-k+x)/(k-x+1)));
                x--;
            }
            return x;
        }
    }
    return qhyper(p,red,black,n,lower,logp);
}
#include "dispatch.inc"
RK_API int rkm_eval(int op,size_t n,int arity,const double *args,int lt,int lp,RkmRng *r,double *out) {
    if(op<0||(size_t)op>=sizeof rkm_arities/sizeof *rkm_arities||
       arity!=rkm_arities[op]||arity<1||arity>5||
       n>SIZE_MAX/(sizeof(double)*(size_t)arity)||
       (rkm_random[op]&&!r)||(n&&(!args||!out))) {
        snprintf(rkm_error,sizeof rkm_error,"Invalid native operation, arity, count or buffer");
        return 0;
    }
    if(!enter(r)) return 0;
    if(setjmp(rkm_jump)) { leave(); return 0; }
    for(size_t i=0;i<n;i++) out[i]=rkm_dispatch(op,args+i*arity,lt,lp);
    leave(); return 1;
}
RK_API int rkm_multinom(size_t n,int trials,int categories,const double *input,RkmRng *r,double *out) {
    if(trials<0||categories<1||!r||!input||
       (size_t)categories>SIZE_MAX/sizeof(double)||
       n>SIZE_MAX/sizeof(double)/(size_t)categories||(n&&!out)) {
        snprintf(rkm_error,sizeof rkm_error,"Invalid multinomial arguments");
        return 0;
    }
    double *p=malloc((size_t)categories*sizeof *p);
    int *scratch=malloc((size_t)categories*sizeof *scratch);
    if(!p||!scratch) { free(p); free(scratch); snprintf(rkm_error,sizeof rkm_error,"Cannot allocate multinomial scratch"); return 0; }
    long double total=0; double maximum=0;
    for(int i=0;i<categories;i++) {
        if(!isfinite(input[i])||input[i]<0) { free(p); free(scratch); snprintf(rkm_error,sizeof rkm_error,"Invalid multinomial probability"); return 0; }
        total+=(long double)input[i]; maximum=fmax(maximum,input[i]);
    }
    if(maximum==0) { free(p); free(scratch); snprintf(rkm_error,sizeof rkm_error,"All multinomial probabilities are zero"); return 0; }
    if(isfinite(total)) {
        for(int i=0;i<categories;i++) p[i]=(double)((long double)input[i]/total);
    } else {
        total=0;
        for(int i=0;i<categories;i++) total+=(long double)input[i]/maximum;
        for(int i=0;i<categories;i++) p[i]=(double)(((long double)input[i]/maximum)/total);
    }
    if(!enter(r)) { free(p); free(scratch); return 0; }
    if(setjmp(rkm_jump)) { leave(); free(p); free(scratch); return 0; }
    for(size_t i=0;i<n;i++) {
        rmultinom(trials,p,categories,scratch);
        for(int j=0;j<categories;j++) out[i*(size_t)categories+j]=scratch[j];
    }
    leave(); free(p); free(scratch); return 1;
}
typedef struct {size_t length; const double *data; const uint8_t *valid;} MathVector;
static double mv_value(MathVector *v,size_t i) { return v->data[i]; }
static int mv_valid(MathVector *v,size_t i) { return v->valid[i]!=0; }
#include "reductions.h"
/* out[i] is the correctly rounded sum of data[0..i]. A prefix that overflows
 * does not stop later prefixes from returning to the finite range. */
RK_API int rkm_cumsum(size_t n,const double *data,double *out) {
    if(n&&(!data||!out)) {
        snprintf(rkm_error,sizeof rkm_error,"Invalid native cumulative sum arguments");
        return 0;
    }
    MVExactSum sum={0};
    for(size_t i=0;i<n;i++) {
        if(isnan(data[i])) {
            snprintf(rkm_error,sizeof rkm_error,"Cumulative sum input must not contain NaN");
            return 0;
        }
        mv_exact_add(&sum,data[i]);
        out[i]=mv_exact_finish(&sum,1);
    }
    return 1;
}
RK_API double rkm_reduce(int op,size_t n,const double *data,const uint8_t *valid) {
    if(op<0||op>5||(n&&(!data||!valid))) return NAN;
    MVExactSum sum={0}; size_t count=0; double magnitude=0, result=op==2?INFINITY:-INFINITY;
    for(size_t i=0;i<n;i++) if(valid[i]&&!isnan(data[i])) {
        count++; magnitude=fmax(magnitude,fabs(data[i]));
        if(op<=1) mv_exact_add(&sum,data[i]);
        if(op==2) result=fmin(result,data[i]);
        if(op==3) result=fmax(result,data[i]);
    }
    if(op<=1) return count||op==0?mv_exact_finish(&sum,op==0?1:count):NAN;
    if(op<=3) return result;
    if(count<2||isinf(magnitude)) return NAN;
    MathVector v={n,data,valid}; int exponent=0;
    double variance=mv_scaled_variance(&v,magnitude,&exponent);
    return op==4?scalbn(variance,2*exponent):scalbn(sqrt(variance),exponent);
}
typedef struct {double value; size_t index; int rank,descending;} Ordered;
static int compare(const void *a,const void *b) {
    const Ordered *x=a,*y=b;
    if(x->rank!=y->rank) return x->rank-y->rank;
    int cmp=(x->value>y->value)-(x->value<y->value);
    if(cmp) return x->descending?-cmp:cmp;
    return (x->index>y->index)-(x->index<y->index);
}
RK_API int rkm_order(size_t n,const double *data,const uint8_t *valid,int placement,int descending,int64_t *out) {
    if((n&&(!data||!valid||!out))||n>SIZE_MAX/sizeof(Ordered)) {
        snprintf(rkm_error,sizeof rkm_error,"Invalid native order arguments");
        return 0;
    }
    Ordered *values=malloc((n?n:1)*sizeof *values);
    if(!values) { snprintf(rkm_error,sizeof rkm_error,"Cannot allocate order scratch"); return 0; }
    for(size_t i=0;i<n;i++) {
        int rank=!valid[i]?1:isnan(data[i])?2:0;
        if(placement<0) rank=rank?rank-3:0;
        values[i]=(Ordered){data[i],i,rank,descending};
    }
    qsort(values,n,sizeof *values,compare);
    for(size_t i=0;i<n;i++) out[i]=(int64_t)values[i].index;
    free(values); return 1;
}
