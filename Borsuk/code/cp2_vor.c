/* cp2_vor.c -- rigorous Voronoi cell radius bounds on CP^2 (interval arithmetic, outward rounding by nextafter).
 * For net point p (vector zp in C^3, any norm) and neighbours q, the cell
 *     C_p = { [z] : |<z,zq>|^2 |zp|^2 <= |<z,zp>|^2 |zq|^2 for all neighbours q }  (contains the true Voronoi cell)
 * is, in the gnomonic chart z = zp + v (v in zp-perp), the convex set { v : |<zp,zq> + <v,zq>|^2 <= |zp|^2 |zq|^2 },
 * which contains v = 0.  If every v with |v| = R violates some constraint, convexity gives C_p inside { |v| < R }, i.e.
 * tan d_FS(z, p) < R/|zp| on the cell.  The sphere |v| = R is parametrised by v = R (x/|x|) . (a, b), x on the boundary of
 * the cube [-1,1]^4 (8 facets, adaptive bisection), with (a, b) an orthonormal basis of zp-perp enclosed in intervals.
 * stdin (binary): int32 N, NB; then per point: 6 doubles (re/im of zp), 1 double R, NB int32 neighbour indices.
 * stdout (text): per point "ok patches maxdepth".  ok = 1 certified, 0 failed (some patch at max depth undecided). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef struct { double lo, hi; } I;
static double dn(double x) { return nextafter(x, -INFINITY); }
static double up(double x) { return nextafter(x, INFINITY); }
static I iv(double a) { I r = {a, a}; return r; }
static I add(I a, I b) { I r = {dn(a.lo + b.lo), up(a.hi + b.hi)}; return r; }
static I sub(I a, I b) { I r = {dn(a.lo - b.hi), up(a.hi - b.lo)}; return r; }
static I mul(I a, I b) {
  double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
  double lo = fmin(fmin(p1, p2), fmin(p3, p4)), hi = fmax(fmax(p1, p2), fmax(p3, p4)); I r = {dn(lo), up(hi)}; return r; }
static I sqr(I a) { I r;
  if (a.lo >= 0) { r.lo = dn(a.lo * a.lo); r.hi = up(a.hi * a.hi); }
  else if (a.hi <= 0) { r.lo = dn(a.hi * a.hi); r.hi = up(a.lo * a.lo); }
  else { r.lo = 0; r.hi = up(fmax(a.lo * a.lo, a.hi * a.hi)); }
  if (r.lo < 0) r.lo = 0; return r; }
static I isqrt(I a) { I r = {a.lo > 0 ? dn(sqrt(a.lo)) : 0, up(sqrt(a.hi))}; if (r.lo < 0) r.lo = 0; return r; }
static int DBG_P, DBG_L;
static I idiv(I a, I b) { /* b > 0 */ I inv = {dn(1.0 / b.hi), up(1.0 / b.lo)}; if (b.lo <= 0) { fprintf(stderr, "div [%g, %g] at p=%d loc=%d\n", b.lo, b.hi, DBG_P, DBG_L); exit(2); } return mul(a, inv); }
typedef struct { I re, im; } C;
static C cadd(C a, C b) { C r = {add(a.re, b.re), add(a.im, b.im)}; return r; }
static C csub(C a, C b) { C r = {sub(a.re, b.re), sub(a.im, b.im)}; return r; }
static C cmul(C a, C b) { C r = {sub(mul(a.re, b.re), mul(a.im, b.im)), add(mul(a.re, b.im), mul(a.im, b.re))}; return r; }
static C cconj(C a) { C r = {a.re, {-a.im.hi, -a.im.lo}}; return r; }
static I cabs2(C a) { return add(sqr(a.re), sqr(a.im)); }
/* <u, w> = sum u_i conj(w_i) */
static C dot(const C *u, const C *w) { C s = {iv(0), iv(0)}; for (int i = 0; i < 3; i++) s = cadd(s, cmul(u[i], cconj(w[i]))); return s; }
#define NBMAX 256
static int NB; static C cq[NBMAX], b1[NBMAX], b2[NBMAX]; static I thr[NBMAX]; static double Rr;
static long npatch; static int maxd, lastq;
/* x: 4 intervals (box of directions), one coordinate fixed at +-1 */
static int violated(I *x) {
  I n2 = add(add(sqr(x[0]), sqr(x[1])), add(sqr(x[2]), sqr(x[3])));
  I n = isqrt(n2); I R = iv(Rr); I f = idiv(R, n);
  C s1 = {mul(x[0], f), mul(x[1], f)}, s2 = {mul(x[2], f), mul(x[3], f)};
  for (int t = 0; t < NB; t++) {
    int q = (t + lastq) % NB;
    C val = cadd(cq[q], cadd(cmul(s1, b1[q]), cmul(s2, b2[q])));
    I g = sub(cabs2(val), thr[q]);
    if (g.lo > 0) { lastq = q; return 1; }
  }
  return 0;
}
static int rec(I *x, int depth) {
  npatch++; if (depth > maxd) maxd = depth;
  if (violated(x)) return 1;
  if (depth >= 60 || npatch > 4000000) return 0;
  int k = -1; double wmax = -1;
  for (int i = 0; i < 4; i++) { double w = x[i].hi - x[i].lo; if (w > wmax) { wmax = w; k = i; } }
  double mid = 0.5 * (x[k].lo + x[k].hi); I y[4], z[4];
  for (int i = 0; i < 4; i++) { y[i] = x[i]; z[i] = x[i]; }
  y[k].hi = mid; z[k].lo = mid;
  return rec(y, depth + 1) && rec(z, depth + 1);
}
int main(void) {
  int hdr[2]; if (fread(hdr, 4, 2, stdin) != 2) return 1;
  int N = hdr[0]; NB = hdr[1]; if (NB > NBMAX) return 3;
  double *Zd = malloc(sizeof(double) * 6 * N), *Rd = malloc(sizeof(double) * N); int *nb = malloc(sizeof(int) * NB * N);
  for (int p = 0; p < N; p++) {
    if (fread(Zd + 6 * p, 8, 6, stdin) != 6 || fread(Rd + p, 8, 1, stdin) != 1 || fread(nb + NB * p, 4, NB, stdin) != (size_t)NB) return 4;
  }
  for (int p = 0; p < N; p++) {
    if (Rd[p] <= 0) { printf("0 0 0\n"); continue; }
    DBG_P = p; DBG_L = 1;
    C zp[3]; for (int i = 0; i < 3; i++) { zp[i].re = iv(Zd[6 * p + 2 * i]); zp[i].im = iv(Zd[6 * p + 2 * i + 1]); }
    /* exact orthogonal vectors: a_j = conj(p_k) e_j - conj(p_j) e_k for the two j != k, k = argmax |p_k| */
    int k = 0; double bm = -1; for (int i = 0; i < 3; i++) { double m = Zd[6*p+2*i]*Zd[6*p+2*i] + Zd[6*p+2*i+1]*Zd[6*p+2*i+1]; if (m > bm) { bm = m; k = i; } }
    int j1 = (k + 1) % 3, j2 = (k + 2) % 3; C A[3], B[3], zero = {iv(0), iv(0)};
    for (int i = 0; i < 3; i++) { A[i] = zero; B[i] = zero; }
    A[j1] = cconj(zp[k]); A[k] = cconj(zp[j1]); A[k].re.lo = -A[k].re.hi; A[k].re.hi = -cconj(zp[j1]).re.lo; A[k].im.lo = -cconj(zp[j1]).im.hi; A[k].im.hi = -cconj(zp[j1]).im.lo;
    B[j2] = cconj(zp[k]); { C t = cconj(zp[j2]); B[k].re.lo = -t.re.hi; B[k].re.hi = -t.re.lo; B[k].im.lo = -t.im.hi; B[k].im.hi = -t.im.lo; }
    /* Gram-Schmidt (true a', b' are exactly orthogonal to zp; we hold enclosures) */
    I na = isqrt(add(add(cabs2(A[0]), cabs2(A[1])), cabs2(A[2])));
    C Ap[3]; for (int i = 0; i < 3; i++) { Ap[i].re = idiv(A[i].re, na); Ap[i].im = idiv(A[i].im, na); }
    DBG_L = 2; C ba = dot(B, Ap); C Bt[3]; for (int i = 0; i < 3; i++) Bt[i] = csub(B[i], cmul(ba, Ap[i]));
    I nbt = isqrt(add(add(cabs2(Bt[0]), cabs2(Bt[1])), cabs2(Bt[2])));
    C Bp[3]; for (int i = 0; i < 3; i++) { Bp[i].re = idiv(Bt[i].re, nbt); Bp[i].im = idiv(Bt[i].im, nbt); }
    I zp2 = add(add(cabs2(zp[0]), cabs2(zp[1])), cabs2(zp[2]));
    for (int t = 0; t < NB; t++) {
      int q = nb[NB * p + t]; C zq[3]; for (int i = 0; i < 3; i++) { zq[i].re = iv(Zd[6 * q + 2 * i]); zq[i].im = iv(Zd[6 * q + 2 * i + 1]); }
      cq[t] = dot(zp, zq); b1[t] = dot(Ap, zq); b2[t] = dot(Bp, zq);
      I zq2 = add(add(cabs2(zq[0]), cabs2(zq[1])), cabs2(zq[2])); thr[t] = mul(zp2, zq2);
    }
    DBG_L = 3; Rr = Rd[p]; npatch = 0; maxd = 0; lastq = 0; int ok = 1;
    for (int fix = 0; fix < 4 && ok; fix++) for (int sg = -1; sg <= 1 && ok; sg += 2)
      for (int a = 0; a < 4 && ok; a++) for (int b = 0; b < 4 && ok; b++) for (int c2 = 0; c2 < 4 && ok; c2++) {
        I x[4]; int u = 0; int idx[3] = {a, b, c2};
        for (int i = 0; i < 4; i++) { if (i == fix) x[i] = iv((double)sg); else { x[i].lo = -1 + 0.5 * idx[u]; x[i].hi = -1 + 0.5 * (idx[u] + 1); u++; } }
        ok = rec(x, 0);
      }
    printf("%d %ld %d\n", ok, npatch, maxd);
  }
  return 0;
}
