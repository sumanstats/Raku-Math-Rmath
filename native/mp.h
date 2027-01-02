/* A small binary floating point of 1280 bits, for the few results where
 * double-double is not enough: phases and exponents of Bessel functions of
 * enormous order, values next to their zeros, and binomial coefficients of
 * enormous arguments. Results are truncated, so the last bits are not exact.
 * GPL-2-or-later. Included by special.h. */
#include <stdint.h>
#include <string.h>

#define MP_LIMBS 40
/* sign * 0.m[0] m[1] ... * 2^exponent, with the top bit of m[0] set. */
typedef struct { int sign; long exponent; uint32_t m[MP_LIMBS]; } mp;

static mp mp_zero(void) { mp r; memset(&r,0,sizeof r); return r; }
/* Normalise a longer mantissa and cut it to size. */
static mp mp_pack(int sign,long exponent,const uint32_t *wide,int n) {
    mp r=mp_zero();
    int first=0;
    while(first<n && !wide[first]) first++;
    if(first==n) return r;
    int shift=__builtin_clz(wide[first]);
    for(int i=0;i<MP_LIMBS && first+i<n;i++) {
        uint64_t pair=(uint64_t)wide[first+i]<<32;
        if(first+i+1<n) pair|=wide[first+i+1];
        r.m[i]=(uint32_t)(pair>>(32-shift));
    }
    r.sign=sign;
    r.exponent=exponent-32L*first-shift;
    return r;
}
static mp mp_of(double x) {
    if(x==0) return mp_zero();
    int e;
    uint64_t bits=(uint64_t)ldexp(frexp(fabs(x),&e),64);
    uint32_t wide[2]={(uint32_t)(bits>>32),(uint32_t)bits};
    return mp_pack(x<0 ? -1 : 1,e,wide,2);
}
static dd mp_dd(mp a) {
    if(!a.sign) return (dd){0,0};
    double high=ldexp((double)a.m[0],-32)+ldexp((double)(a.m[1]&0xfffff800u),-64);
    double low=ldexp((double)(a.m[1]&0x7ffu),-64)+ldexp((double)a.m[2],-96)+ldexp((double)a.m[3],-128);
    int e=a.exponent>100000 ? 100000 : a.exponent<-100000 ? -100000 : (int)a.exponent;
    dd r=two_sum(high,low);
    return (dd){a.sign*ldexp(r.hi,e),a.sign*ldexp(r.lo,e)};
}
static double mp_double(mp a) { return mp_dd(a).hi; }
static mp mp_neg(mp a) { a.sign=-a.sign; return a; }
static mp mp_scale(mp a,long e) { if(a.sign) a.exponent+=e; return a; }
static int mp_larger(const mp *a,const mp *b) {         /* |a| >= |b| */
    if(!b->sign) return 1;
    if(!a->sign) return 0;
    if(a->exponent!=b->exponent) return a->exponent>b->exponent;
    for(int i=0;i<MP_LIMBS;i++) if(a->m[i]!=b->m[i]) return a->m[i]>b->m[i];
    return 1;
}
static mp mp_add(mp a,mp b) {
    if(!mp_larger(&a,&b)) { mp t=a; a=b; b=t; }
    if(!b.sign) return a;
    long gap=a.exponent-b.exponent;
    if(gap>32L*MP_LIMBS) return a;
    /* One limb above for the carry and one below as a guard. */
    uint32_t x[MP_LIMBS+2]={0}, y[MP_LIMBS+2]={0};
    memcpy(x+1,a.m,sizeof a.m);
    int words=(int)(gap/32), bits=(int)(gap%32);
    for(int i=0;i<MP_LIMBS && i+1+words<MP_LIMBS+2;i++) {
        uint64_t pair=(uint64_t)b.m[i]<<(32-bits);
        y[i+1+words]|=(uint32_t)(pair>>32);
        if(i+2+words<MP_LIMBS+2) y[i+2+words]|=(uint32_t)pair;
    }
    int64_t carry=0, direction=a.sign==b.sign ? 1 : -1;
    for(int i=MP_LIMBS+1;i>=0;i--) {
        int64_t v=(int64_t)x[i]+direction*(int64_t)y[i]+carry;
        x[i]=(uint32_t)v;
        carry=v>>32;
    }
    return mp_pack(a.sign,a.exponent+32,x,MP_LIMBS+2);
}
static mp mp_sub(mp a,mp b) { return mp_add(a,mp_neg(b)); }
static mp mp_mul(mp a,mp b) {
    if(!a.sign || !b.sign) return mp_zero();
    uint32_t w[2*MP_LIMBS]={0};
    for(int i=MP_LIMBS-1;i>=0;i--) {
        if(!a.m[i]) continue;
        uint64_t carry=0;
        for(int j=MP_LIMBS-1;j>=0;j--) {
            uint64_t v=(uint64_t)a.m[i]*b.m[j]+w[i+j+1]+carry;
            w[i+j+1]=(uint32_t)v;
            carry=v>>32;
        }
        w[i]=(uint32_t)carry;
    }
    return mp_pack(a.sign*b.sign,a.exponent+b.exponent,w,2*MP_LIMBS);
}
/* a / d for a small positive integer d. */
static mp mp_div_small(mp a,uint32_t d) {
    if(!a.sign) return a;
    uint32_t w[MP_LIMBS+2];
    uint64_t rest=0;
    for(int i=0;i<MP_LIMBS+2;i++) {
        uint64_t v=(rest<<32)|(i<MP_LIMBS ? a.m[i] : 0);
        w[i]=(uint32_t)(v/d);
        rest=v%d;
    }
    return mp_pack(a.sign,a.exponent,w,MP_LIMBS+2);
}
/* Newton's iteration, which doubles the correct digits each time. */
static mp mp_inverse(mp a) {
    mp m=a; m.exponent=0;
    mp y=mp_of(1/mp_double(m));
    for(int i=0;i<5;i++) y=mp_add(y,mp_mul(y,mp_sub(mp_of(1),mp_mul(m,y))));
    return mp_scale(y,-a.exponent);
}
static mp mp_div(mp a,mp b) { return mp_mul(a,mp_inverse(b)); }
static mp mp_sqrt(mp a) {
    if(a.sign<=0) return mp_zero();
    long half=a.exponent>>1;
    mp m=mp_scale(a,-2*half);
    mp y=mp_of(1/sqrt(mp_double(m)));
    for(int i=0;i<5;i++)
        y=mp_add(y,mp_scale(mp_mul(y,mp_sub(mp_of(1),mp_mul(m,mp_mul(y,y)))),-1));
    return mp_scale(mp_mul(m,y),half);
}
static int mp_negligible(mp term,mp sum) {
    return !term.sign || (sum.sign && term.exponent<sum.exponent-32L*MP_LIMBS-4);
}
/* atanh (sign 1) or atan (sign -1) of t, by the series; small |t| only. */
static mp mp_arc_series(mp t,int sign) {
    mp square=mp_mul(t,t), power=t, sum=t;
    if(sign<0) square=mp_neg(square);
    for(uint32_t k=3;k<5000;k+=2) {
        power=mp_mul(power,square);
        mp term=mp_div_small(power,k);
        if(mp_negligible(term,sum)) break;
        sum=mp_add(sum,term);
    }
    return sum;
}
static mp mp_arc_inverse(uint32_t n,int sign) {         /* at 1 / n */
    mp power=mp_div_small(mp_of(1),n), sum=power;
    for(uint32_t k=3;k<5000;k+=2) {
        power=mp_div_small(mp_div_small(power,n),n);
        mp term=mp_div_small(power,k);
        if(mp_negligible(term,sum)) break;
        sum=sign<0 && k%4==3 ? mp_sub(sum,term) : mp_add(sum,term);
    }
    return sum;
}
/* The constants are computed once; calls are serialised by the library's lock. */
static mp mp_pi(void) {
    static mp value;
    if(!value.sign) value=mp_sub(mp_scale(mp_arc_inverse(5,-1),4),mp_scale(mp_arc_inverse(239,-1),2));
    return value;
}
static mp mp_ln2(void) {
    static mp value;
    if(!value.sign) value=mp_scale(mp_arc_inverse(3,1),1);
    return value;
}
static mp mp_ln(mp a) {                                  /* a > 0 */
    mp m=a; m.exponent=0;                               /* in [1/2, 1) */
    mp t=mp_div(mp_sub(m,mp_of(1)),mp_add(m,mp_of(1)));
    return mp_add(mp_scale(mp_arc_series(t,1),1),mp_mul(mp_of((double)a.exponent),mp_ln2()));
}
static mp mp_exp(mp x) {
    if(!x.sign) return mp_of(1);
    double k=nearbyint(mp_double(x)/M_LN2);
    mp r=mp_scale(mp_sub(x,mp_mul(mp_of(k),mp_ln2())),-20), term=r, sum=r;
    for(uint32_t i=2;i<200;i++) {
        term=mp_div_small(mp_mul(term,r),i);
        if(mp_negligible(term,sum)) break;
        sum=mp_add(sum,term);
    }
    /* e^(2r) - 1 = s (s + 2), with s = e^r - 1 */
    for(int i=0;i<20;i++) sum=mp_mul(sum,mp_add(sum,mp_of(2)));
    return mp_scale(mp_add(sum,mp_of(1)),(long)k);
}
static mp mp_atan(mp t) {
    /* atan t = 2 atan(t / (1 + sqrt(1 + t^2))) */
    int halvings=0;
    while(t.sign && t.exponent>-10) {
        t=mp_div(t,mp_add(mp_of(1),mp_sqrt(mp_add(mp_of(1),mp_mul(t,t)))));
        halvings++;
    }
    return mp_scale(mp_arc_series(t,-1),halvings);
}
static void mp_sincos(mp x,mp *sine,mp *cosine) {
    mp turn=mp_scale(mp_pi(),1), q=mp_div(x,turn);
    /* Remove the whole turns. */
    if(q.sign && q.exponent>0) {
        mp whole=q;
        for(int i=0;i<MP_LIMBS;i++) {
            long left=whole.exponent-32L*i;
            if(left<=0) whole.m[i]=0;
            else if(left<32) whole.m[i]&=0xffffffffu<<(32-left);
        }
        x=mp_sub(x,mp_mul(whole,turn));
    }
    mp r=mp_scale(x,-20), square=mp_mul(r,r), term=r, s=r;
    for(uint32_t k=1;k<200;k++) {
        term=mp_neg(mp_div_small(mp_mul(term,square),2*k*(2*k+1)));
        if(mp_negligible(term,s)) break;
        s=mp_add(s,term);
    }
    mp c=mp_sqrt(mp_sub(mp_of(1),mp_mul(s,s)));
    for(int i=0;i<20;i++) {
        mp next=mp_sub(mp_of(1),mp_scale(mp_mul(s,s),1));
        s=mp_scale(mp_mul(s,c),1);
        c=next;
    }
    *sine=s; *cosine=c;
}
