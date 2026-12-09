/* Exact fixed-point interval cover for nearest-facet SNAP+; see REVIEW_REQUEST.md.
 * clang -std=c17 -O3 -Wall -Wextra -Wconversion -Werror A_check.c -lm -o A_check
 * Only sqrt's starting guess uses floating point; its integer bracket is checked.
 */
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define D (INT64_C(1) << 30)
#define LIMIT INT64_C(2000000)
#define MINWIDTH (D >> 15)
typedef int64_t Z;
typedef __int128 W;
typedef struct { Z l, u; } I;
typedef struct { I r, a, b; } Box;
typedef struct { I ab, abk, A, N, k2, cf, cv; } Dual;
static I l, one, half;
static Z seen, fixed, empty, dual;
static int emit;
static int exclude(int tag) { ++empty; if (emit) printf("X %d\n",tag); return 1; }

static void bad(void) { fputs("internal interval error\n", stderr); exit(2); }
static Z min(Z a, Z b) { return a < b ? a : b; }
static Z max(Z a, Z b) { return a > b ? a : b; }
/* The cap keeps all signed additions and negations in range. */
static Z bounded(W x) { if (x < -64*(W)D || x > 64*(W)D) bad(); return (Z)x; }
static Z floorq(W a, W b) { if (b <= 0) bad(); return bounded(a/b - (a%b < 0)); }
static Z ceilq(W a, W b) { return -floorq(-a,b); }
static I rat(Z a, Z b) { return (I){floorq((W)a*D,b),ceilq((W)a*D,b)}; }
static I add(I a, I b) { return (I){bounded((W)a.l+b.l),bounded((W)a.u+b.u)}; }
static I sub(I a, I b) { return (I){bounded((W)a.l-b.u),bounded((W)a.u-b.l)}; }
static I mul(I a, I b) {
    W p=(W)a.l*b.l, q=(W)a.u*b.u, r=(W)a.l*b.u, s=(W)a.u*b.l;
    W lo=p<q?p:q, hi=p>q?p:q;
    if (r<lo) lo=r;
    if (s<lo) lo=s;
    if (r>hi) hi=r;
    if (s>hi) hi=s;
    return (I){floorq(lo,D),ceilq(hi,D)};
}
static I divi(I a, I b) {
    if (b.l <= 0) bad();
    return (I){floorq((W)a.l*D,a.l<0?b.l:b.u),ceilq((W)a.u*D,a.u<0?b.u:b.l)};
}
static I nonneg(I a) { return (I){max(a.l,0),max(a.u,0)}; }
static I abs_i(I a) {
    return (I){max(0,max(a.l,-a.u)),max(-a.l,a.u)};
}
static I sq(I a) { a=abs_i(a); return (I){floorq((W)a.l*a.l,D),ceilq((W)a.u*a.u,D)}; }
static Z isq(Z a) {
    if (a<0 || a>64*D) bad();
    const W n=(W)a*D;
    const double guess=sqrt((double)a*(double)D);
    if (!(guess>=0 && guess<9.0*(double)D)) bad();
    Z x=(Z)guess;
    while ((W)x*x>n) --x;
    while ((W)(x+1)*(x+1)<=n) ++x;
    if (x<0 || (W)x*x>n || (W)(x+1)*(x+1)<=n) bad();
    return x;
}
static I root(I a) {
    const Z u=isq(a.u);
    return (I){isq(a.l),u+((W)u*u<(W)a.u*D)};
}

/* Multipliers (tested contact, omitted contact, radius ball), /100. */
static const int coef[][3] = {
    {81,17,0},{81,18,0},{82,16,0},{82,17,0},{81,15,4},{80,13,8},
    {79,12,12},{78,12,12},{75,10,20},{74,9,24},{86,8,0},{87,11,0},
    {83,12,4},{84,8,8},{85,6,8},{88,4,4},{89,3,4},{90,2,4},
    {79,14,8},{77,11,16},{83,15,0},{84,16,0},{81,19,0}
};
#define NCOEF (sizeof(coef)/sizeof(*coef))
static Dual cert[NCOEF];
static void init(void) {
    l=rat(23,25); one=rat(1,1); half=rat(1,2);
    for (size_t j=0;j<NCOEF;++j) {
        const I a=rat(coef[j][0],100), b=rat(coef[j][1],100), k=rat(coef[j][2],100);
        const I ab=add(a,b), A=add(ab,k), n=sub(A,sq(l));
        const I c=divi(mul(sub(a,l),b),add(mul(sub(one,l),a),add(b,k)));
        cert[j]=(Dual){ab,sub(k,ab),A,n,sq(c),add(one,divi(sq(sub(a,l)),n)),
                       add(sq(c),divi(sq(add(b,mul(l,c))),n))};
    }
}

/* Return 1 only if one analytic proof covers every feasible point of the box. */
static int cover(Box x, size_t *hint) {
    const I a2=sq(x.a), f2=sub(one,a2), f=root(f2), s=mul(x.r,f2);
    if (s.l>rat(1,3).u) return exclude(1);
    const I invr=divi(one,x.r);
    /* Fixed pivot suffices if lambda*(1+alpha) <= f + (1-lambda)*sqrt(1/r-f^2). */
    const I fixedrhs=add(f,mul(sub(one,l),root(sub(invr,f2))));
    if (mul(l,add(one,x.a)).u<=fixedrhs.l) { ++fixed; if (emit) puts("F"); return 1; }
    const I two_r=add(x.r,x.r);
    if (sub(mul(x.b,sub(one,two_r)),mul(two_r,x.a)).u<0
        || sub(mul(x.b,sub(one,add(x.a,x.a))),mul(rat(3,1),a2)).u<0) {
        return exclude(2);
    }
    const I v2=sub(one,sq(x.b));
    const I L=sub(sub(mul(half,invr),one),mul(x.a,x.b));
    const I lp=nonneg(L);
    if (L.u<0 || sub(sq(lp),mul(v2,sub(f2,mul(rat(1,4),invr)))).u<0) return exclude(3);
    const I p=sub(x.b,x.a), q=mul(add(x.b,x.a),a2);
    if (sub(mul(p,mul(rat(1,4),f2)),q).u<0) return exclude(4);
    const I K=sub(mul(p,lp),mul(add(x.a,x.a),v2));
    if (K.u<0 || sub(mul(K,lp),mul(q,v2)).u<0) return exclude(5);
    I h=sub(divi(mul(half,invr),f),f);
    if (p.l>rat(1,64).u) {
        const I h2=nonneg(sub(mul(rat(1,4),f2),divi(q,p)));
        const I hh=add(mul(half,f),root(h2));
        h=(I){min(h.l,hh.l),min(h.u,hh.u)};
    }
    if (sub(mul(nonneg(K),sq(h)),mul(q,lp)).u<0) return exclude(6);
    const I delta=sq(sub(f,l));
    for (size_t j=0;j<NCOEF;++j) {
        const size_t i=(*hint+j)%NCOEF;
        const Dual c=cert[i];
        const I cap2=sub(delta,mul(c.k2,v2));
        if (cap2.l<0) continue;
        const I w=abs_i(sub(mul(rat(coef[i][0],100),x.a),mul(rat(coef[i][1],100),x.b)));
        const I resid=nonneg(sub(divi(mul(l,w),c.A),root(cap2)));
        const I u=add(add(c.abk,mul(c.cf,f2)),add(mul(c.cv,v2),
                      add(divi(sq(w),c.A),divi(mul(c.A,sq(resid)),c.N))));
        if (add(c.ab,mul(x.r,u)).u<=D) {
            *hint=i; ++dual;
            if (emit) printf("D %d %d %d\n",coef[i][0],coef[i][1],coef[i][2]);
            return 1;
        }
    }
    return 0;
}

static int verify(Box x, size_t hint) {
    if (++seen>LIMIT) { puts("STOP box count"); return 0; }
    if (cover(x,&hint)) return 1;
    I *ranges[3]={&x.r,&x.a,&x.b};
    const Z widths[3]={x.r.u-x.r.l,x.a.u-x.a.l,(x.b.u-x.b.l)/2};
    int j=0;
    for (int i=1;i<3;++i) if (widths[i]>widths[j]) j=i;
    I *q=ranges[j];
    if (widths[j]<=MINWIDTH) {
        printf("FAIL exact box numerator / %" PRId64 ": r=[%" PRId64 ",%" PRId64 "] alpha=[%" PRId64 ",%" PRId64 "] beta=[%" PRId64 ",%" PRId64 "]\n",
               D,x.r.l,x.r.u,x.a.l,x.a.u,x.b.l,x.b.u);
        return 0;
    }
    const Z old=q->u, mid=q->l+(q->u-q->l)/2;
    if (emit) printf("S %d\n",j);
    q->u=mid;
    if (!verify(x,hint)) return 0;
    q->l=mid; q->u=old;
    return verify(x,hint);
}

int main(int argc, char **argv) {
    if (argc==2 && strcmp(argv[1],"--tree")==0) emit=1;
    else if (argc!=1) return 2;
    init();
    if (emit) puts("SNAP7-A-v1");
    const Box base={{rat(317,1000).l,rat(3,8).u},{0,rat(1,3).u},{0,D}};
    const int ok=verify(base,0);
    FILE *out=emit?stderr:stdout;
    fprintf(out,"boxes=%" PRId64 " fixed=%" PRId64 " excluded=%" PRId64 " dual=%" PRId64 "\n",seen,fixed,empty,dual);
    if (!ok || seen!=2*(fixed+empty+dual)-1) return 1;
    fputs("CERTIFIED SNAP+ lambda 23/25 for all nearest facets in [317/1000,3/8]\n",out);
    return 0;
}
