/* Exact dyadic-decimal interval checker for same-contact borrower triangles.
 * All bounds are signed int64 in units of S or S*S; sqrt is a starting guess
 * for corrected integer square roots, not used uncorrected in any comparison.
 */
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef int64_t Z;
typedef struct { Z lo, hi; } Range;
typedef struct { Range v[4]; } Box;
static const Z S = 1000000;
static const Z SIG = 989949;   /* lower sigma */
static const Z KAP = 175500;   /* upper sqrt(.0308) */
static const Z L = 251097;
static const Z ALO = 348140, AHI = 348150;
static Z visited, leaves;
static int mutate;

static Z min(Z x, Z y) { return x < y ? x : y; }
static Z max(Z x, Z y) { return x > y ? x : y; }
static Z sq(Z a) { return a*a; }

static Z root(Z n) {
    if (n < 0 || n > S*S) { fputs("square root domain\n",stderr); exit(2); }
    Z r = (Z)sqrt((double)n);
    while (sq(r) > n) --r;
    while (sq(r+1) <= n) ++r;
    return r;
}

/* Returns an outward upper bound (negative sentinel only when infeasible). */
static Z width(Range q, Range d) {
    Z q2 = q.lo > 0 ? sq(q.lo) : (q.hi < 0 ? sq(q.hi) : 0);
    Z m = (375000-d.lo)*S-q2;
    if (m < 0) return -1;
    Z b = (L+d.hi)*S+2*(q.hi >= 0 ? AHI : ALO)*q.hi;
    if (b+KAP*(root(m)+1) < 0) return -1;
    Z lo = 0, hi = root(m)+1;
    while (hi-lo > 1) {
        Z mid = (hi+lo)/2;
        if (sq(mid) > m || SIG*mid > b+KAP*(root(m-sq(mid))+1)) hi = mid;
        else lo = mid;
    }
    return hi;
}

static Z polar(Box b) {
    Z upper = -2*sq(S);
    for (int i=0; i<=1; ++i) {
        const Z p = i != 0 ? b.v[0].hi : b.v[0].lo;
        for (int j=0; j<=1; ++j) {
            const Z q = j != 0 ? b.v[1].hi : b.v[1].lo;
            const Z s = p+q >= 0 ? b.v[2].hi : b.v[2].lo;
            upper = max(upper,2*s*(p+q)-2*p*q);
        }
    }
    return upper;
}

static int constants(void) {
    const Z s2 = sq(S);
    /*  sigma^2=.98; kap^2=.0308; a^2=.121203; L=.251097.
     *  2R/sigma < 1.24 and L-2*a*.354>0. */
    return 50*sq(SIG) < 49*s2 && 2500*sq(KAP) > 77*s2
        && sq(ALO) < 121203*S && sq(AHI) > 121203*S
        && 2*AHI*354000 < L*S && sq(2829000) > 8*s2
        && 49*sq(1240) > 75*S && 3*sq(354000) > 375000*S
        && sq(613000) > 375000*S && sq(1414213) < 2*s2
        /* A triangle vertex has norm² >= (3.5-sqrt(6))/4 > .262.
         * Averaged lender distance then excludes q >= .57. */
        && sq(2452000)>6*s2 && sq(439000)<3*sq(254000)
        && sq(451000)>12*sq(130000) && 375000*S-sq(570000)<sq(224000)
        && (262000+341448)*S+878000*INT64_C(570000)-451000*INT64_C(224000)>s2;
}

static int certify(Box b) {
    ++visited;
    if (visited > 10000000) { fputs("node cap\n", stderr); return 0; }
    if (b.v[0].lo > b.v[1].hi) { ++leaves; return 1; }
    b.v[0].hi = min(b.v[0].hi,b.v[1].hi);
    b.v[1].lo = max(b.v[1].lo,b.v[0].lo);
    const Z r = width(b.v[0],(Range){0,0});
    const Z u = width(b.v[1],(Range){0,0});
    const Z v = min(width((Range){-b.v[2].hi,-b.v[2].lo},b.v[3]),(2829000*b.v[2].hi+S-1)/S);
    if (min(min(r,u),v) < 0) { ++leaves; return 1; }
    /* A negative-q dedicated branch needs rho >= sqrt(2)*(-q). Its
     * excess over the zero-defect radius costs at least sigma*excess. */
    const Z need_r=max(0,-1414213*b.v[0].hi-S*r);
    const Z need_u=max(0,-1414213*b.v[1].hi-S*u);
    if (SIG*(need_r+need_u) > (125000-b.v[3].lo)*sq(S)) { ++leaves; return 1; }
    const Z residual = max(0,root(sq(r)+sq(u)-r*u)-v);
    const Z e = polar(b)+sq(r)+sq(u)+sq(v)-sq(residual);
    const Z d = b.v[3].lo;
    const Z floor9 = 6*sq(S)+12*d*S-4*sq(d);
    if (450*(floor9-9*e) > (mutate != 0 ? 135 : 9)*sq(S)) { ++leaves; return 1; }
    int j=0;
    for (int i=1; i<4; ++i) {
        if (b.v[i].hi-b.v[i].lo > b.v[j].hi-b.v[j].lo) j=i;
    }
    const Z left=b.v[j].lo, right=b.v[j].hi;
    if (right-left <= 1) {
        fprintf(stderr,"unresolved box after %" PRId64 " nodes:",visited);
        for (int i=0; i<4; ++i) fprintf(stderr," [%" PRId64 ",%" PRId64 "]",b.v[i].lo,b.v[i].hi);
        fputc('\n',stderr);
        return 0;
    }
    const Z mid=left+(right-left)/2;
    b.v[j].hi=mid;
    if (!certify(b)) return 0;
    b.v[j]=(Range){mid,right};
    return certify(b);
}

int main(int argc, char **argv) {
    if (argc==2 && strcmp(argv[1],"--mutate")==0) mutate=1;
    else if (argc!=1) { fputs("usage: triangle_bound [--mutate]\n",stderr); return 2; }
    if (!constants()) { fputs("bad bound constants\n",stderr); return 2; }
    if (!certify((Box){{{-354000,570000},{-354000,570000},{0,613000},{0,125000}}})) return 1;
    printf("PASS: %" PRId64 " nodes, %" PRId64 " leaves\n",visited,leaves);
    return 0;
}
