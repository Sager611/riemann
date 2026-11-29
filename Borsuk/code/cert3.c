// cert3.c: RIGOROUS certificate that max_{x in K_i, y in K_j} |x - y| < target for K = balls ∩ halfspaces in R^4.
// For any multipliers lam >= 0 (sum > 0), mu >= 0, weak duality gives for every u:
//   h_K(u) <= |u + w|^2 / (4 L) + s,  L = sum lam,  w = 2 sum lam c - sum mu a,  s = -sum lam (|c|^2 - r2) + sum mu b,
// hence for unit u:  h_i(u) + h_j(-u) <= C + <u, z>,  C = (1+|w1|^2)/(4L1) + s1 + (1+|w2|^2)/(4L2) + s2,
// z = w1/(2L1) - w2/(2L2).  Directions are covered by the 8 facets of [-1,1]^4 (u = v/|v|), subdivided adaptively.
// Multipliers are found in long double (coordinate descent, warm-started from the parent box) - their values only affect
// tightness.  The bound itself is evaluated in interval arithmetic with outward rounding after every operation
// (nextafter), so certified boxes are rigorous for exactly representable (double) input data.
// Input: nK bodies ("nb nh", nb lines c0..c3 r2, nh lines a0..a3 b meaning a.x <= b); then nQ queries
// "D i j target Rmax maxb" (Rmax >= max |x| over both bodies) or "S i u0 u1 u2 u3" (upper bound on h_i(u)).  Output per query: "ok worst_bound boxes".
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef long double LD;
#define NBMAX 64
#define NHMAX 96
typedef struct { int nb, nh; double c[NBMAX][4], r2[NBMAX], a[NHMAX][4], b[NHMAX]; } Body;
typedef struct { double lo, hi; } I;
static I mk(double x) { I r = {x, x}; return r; }
static I wid(double lo, double hi) { I r = {nextafter(lo, -INFINITY), nextafter(hi, INFINITY)}; return r; }
static I add(I a, I b) { return wid(a.lo + b.lo, a.hi + b.hi); }
static I sub(I a, I b) { return wid(a.lo - b.hi, a.hi - b.lo); }
static I mul(I a, I b) { double p[4] = {a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi}; double lo = p[0], hi = p[0];
  for (int k = 1; k < 4; k++) { if (p[k] < lo) lo = p[k]; if (p[k] > hi) hi = p[k]; } return wid(lo, hi); }
static I divp(I a, I b) { /* b > 0 */ double p[4] = {a.lo/b.lo, a.lo/b.hi, a.hi/b.lo, a.hi/b.hi}; double lo = p[0], hi = p[0];
  for (int k = 1; k < 4; k++) { if (p[k] < lo) lo = p[k]; if (p[k] > hi) hi = p[k]; } return wid(lo, hi); }
static Body *Bs;
static LD gval(const Body *K, const LD *u, const LD *lam, const LD *mu) {
  LD w[4] = {u[0], u[1], u[2], u[3]}, L = 0, s = 0;
  for (int k = 0; k < K->nb; k++) { L += lam[k]; LD cc = 0; for (int d = 0; d < 4; d++) { w[d] += 2 * lam[k] * K->c[k][d]; cc += (LD)K->c[k][d] * K->c[k][d]; } s -= lam[k] * (cc - K->r2[k]); }
  for (int j = 0; j < K->nh; j++) { for (int d = 0; d < 4; d++) w[d] -= mu[j] * K->a[j][d]; s += mu[j] * K->b[j]; }
  return (w[0]*w[0] + w[1]*w[1] + w[2]*w[2] + w[3]*w[3]) / (4 * L) + s;
}
static void optimise(const Body *K, const LD *u, LD *lam, LD *mu, int iters, LD span) {
  for (int it = 0; it < iters; it++) {
    for (int i = 0; i < K->nb; i++) {
      LD c0 = logl(fmaxl(lam[i], 1e-30L)); LD lo = c0 - span, hi = c0 + span;
      if (lo < -40) lo = -40; if (hi > 10) hi = 10;
      for (int t = 0; t < 26; t++) {
        LD m1 = lo + (hi - lo) * 0.382L, m2 = lo + (hi - lo) * 0.618L, keep = lam[i];
        lam[i] = expl(m1); LD g1 = gval(K, u, lam, mu); lam[i] = expl(m2); LD g2 = gval(K, u, lam, mu); lam[i] = keep;
        if (g1 < g2) hi = m2; else lo = m1;
      }
      LD cand = expl((lo + hi) / 2), keep = lam[i]; LD g0 = gval(K, u, lam, mu); lam[i] = cand; if (gval(K, u, lam, mu) > g0) lam[i] = keep;
    }
    for (int j = 0; j < K->nh; j++) {
      LD w[4] = {u[0], u[1], u[2], u[3]}, L = 0;
      for (int k = 0; k < K->nb; k++) { L += lam[k]; for (int d = 0; d < 4; d++) w[d] += 2 * lam[k] * K->c[k][d]; }
      for (int jj = 0; jj < K->nh; jj++) if (jj != j) for (int d = 0; d < 4; d++) w[d] -= mu[jj] * K->a[jj][d];
      LD aa = 0, wa = 0; for (int d = 0; d < 4; d++) { aa += (LD)K->a[j][d] * K->a[j][d]; wa += w[d] * K->a[j][d]; }
      LD m = (wa - 2 * L * K->b[j]) / aa; mu[j] = m > 0 ? m : 0;
    }
  }
}
// rigorous parts with fixed (double) multipliers: L, w[4], s as intervals
static int parts(const Body *K, const double *lam, const double *mu, I *L, I *w, I *s) {
  *L = mk(0); *s = mk(0); for (int d = 0; d < 4; d++) w[d] = mk(0);
  for (int k = 0; k < K->nb; k++) { I lk = mk(lam[k]); *L = add(*L, lk); I cc = mk(0);
    for (int d = 0; d < 4; d++) { I cd = mk(K->c[k][d]); w[d] = add(w[d], mul(mk(2.0 * lam[k]), cd)); cc = add(cc, mul(cd, cd)); }
    *s = sub(*s, mul(lk, sub(cc, mk(K->r2[k])))); }
  for (int j = 0; j < K->nh; j++) { I mj = mk(mu[j]); for (int d = 0; d < 4; d++) w[d] = sub(w[d], mul(mj, mk(K->a[j][d]))); *s = add(*s, mul(mj, mk(K->b[j]))); }
  return L->lo > 1e-300;
}
typedef struct { double v[4], s; int ax; LD l1[NBMAX], m1[NHMAX], l2[NBMAX], m2[NHMAX]; } Box;
static double RMAX = 1.0;
static double box_bound(const Body *A, const Body *Bd, const Box *B) {
  double l1[NBMAX], m1[NHMAX], l2[NBMAX], m2[NHMAX];
  for (int k = 0; k < A->nb; k++) l1[k] = (double)B->l1[k]; for (int k = 0; k < A->nh; k++) m1[k] = (double)B->m1[k];
  for (int k = 0; k < Bd->nb; k++) l2[k] = (double)B->l2[k]; for (int k = 0; k < Bd->nh; k++) m2[k] = (double)B->m2[k];
  I L1, w1[4], s1, L2, w2[4], s2; if (!(parts(A, l1, m1, &L1, w1, &s1) & parts(Bd, l2, m2, &L2, w2, &s2))) return INFINITY;
  I one = mk(1.0), four = mk(4.0), two = mk(2.0), n1 = mk(0), n2 = mk(0);
  for (int d = 0; d < 4; d++) { n1 = add(n1, mul(w1[d], w1[d])); n2 = add(n2, mul(w2[d], w2[d])); }
  I C = add(add(divp(add(one, n1), mul(four, L1)), s1), add(divp(add(one, n2), mul(four, L2)), s2));
  I z[4]; for (int d = 0; d < 4; d++) z[d] = sub(divp(w1[d], mul(two, L1)), divp(w2[d], mul(two, L2)));
  I M = mk(0), nmin = mk(0), nmax = mk(0);
  for (int d = 0; d < 4; d++) {
    double vlo = (d == B->ax) ? B->v[d] : B->v[d] - B->s, vhi = (d == B->ax) ? B->v[d] : B->v[d] + B->s;
    I vd = {vlo, vhi}; I pr = mul(vd, z[d]); M = add(M, mk(pr.hi));
    double a2 = (vlo <= 0 && vhi >= 0) ? 0 : fmin(vlo*vlo, vhi*vhi), b2 = fmax(vlo*vlo, vhi*vhi);
    nmin = add(nmin, mk(nextafter(a2, -INFINITY))); nmax = add(nmax, mk(nextafter(b2, INFINITY)));
  }
  double mx = M.hi, lin;
  if (mx >= 0) { double r = nextafter(sqrt(nextafter(nmin.lo, -INFINITY)), -INFINITY); lin = nextafter(mx / r, INFINITY); }
  else { double r = nextafter(sqrt(nextafter(nmax.hi, INFINITY)), INFINITY); lin = nextafter(mx / r, INFINITY); }
  double linb = nextafter(C.hi + lin, INFINITY);
  // Lipschitz alternative: h_i(u) + h_j(-u) <= g(v0') + 2 RMAX |u - v0'|, v0' = v0/|v0| (floating), g = dual bound at v0'
  double nv0 = sqrt(B->v[0]*B->v[0] + B->v[1]*B->v[1] + B->v[2]*B->v[2] + B->v[3]*B->v[3]); I up[4]; for (int d = 0; d < 4; d++) up[d] = mk(B->v[d] / nv0);
  I g1 = mk(0), g2 = mk(0), t1[4], t2[4];
  for (int d = 0; d < 4; d++) { t1[d] = add(up[d], w1[d]); t2[d] = add(sub(mk(0), up[d]), w2[d]); g1 = add(g1, mul(t1[d], t1[d])); g2 = add(g2, mul(t2[d], t2[d])); }
  I G = add(add(divp(g1, mul(four, L1)), s1), add(divp(g2, mul(four, L2)), s2));
  double ch = nextafter(2.0 * sqrt(3.0) * B->s * (1 + 1e-12) + 1e-14, INFINITY);   // |v/|v| - v0/|v0|| <= 2 sqrt3 s (|v| >= 1)
  double lipb = nextafter(G.hi + nextafter(2.0 * RMAX * ch, INFINITY), INFINITY);
  return linb < lipb ? linb : lipb;
}
int main(void) {
  int nK; if (scanf("%d", &nK) != 1) return 1; Bs = calloc(nK, sizeof(Body));
  for (int q = 0; q < nK; q++) { Body *K = &Bs[q]; if (scanf("%d %d", &K->nb, &K->nh) != 2) return 1; if (K->nb > NBMAX || K->nh > NHMAX) { fprintf(stderr, "too many constraints\n"); return 2; }
    for (int i = 0; i < K->nb; i++) if (scanf("%lf %lf %lf %lf %lf", &K->c[i][0], &K->c[i][1], &K->c[i][2], &K->c[i][3], &K->r2[i]) != 5) return 1;
    for (int j = 0; j < K->nh; j++) if (scanf("%lf %lf %lf %lf %lf", &K->a[j][0], &K->a[j][1], &K->a[j][2], &K->a[j][3], &K->b[j]) != 5) return 1; }
  int nQ; if (scanf("%d", &nQ) != 1) return 1;
  for (int q = 0; q < nQ; q++) {
    char typ[4]; if (scanf("%3s", typ) != 1) return 1;
    if (typ[0] == 'E') {   // E i : certify emptiness (some direction u with certified h(u) + h(-u) < 0)
      int i; if (scanf("%d", &i) != 1) return 1; const Body *K = &Bs[i]; int empty = 0; double bestv = INFINITY;
      unsigned long seedv = 12345;
      for (int trial = 0; trial < 64 && !empty; trial++) {
        LD ul[4]; if (trial < 8) { for (int d = 0; d < 4; d++) ul[d] = 0; ul[trial / 2] = (trial % 2) ? -1 : 1; }
        else { LD nn = 0; for (int d = 0; d < 4; d++) { seedv = seedv * 6364136223846793005UL + 1442695040888963407UL; ul[d] = ((seedv >> 11) * (1.0L / 9007199254740992.0L)) - 0.5L; nn += ul[d] * ul[d]; } nn = sqrtl(nn); for (int d = 0; d < 4; d++) ul[d] /= nn; }
        LD um[4]; for (int d = 0; d < 4; d++) um[d] = -ul[d];
        LD l1[NBMAX], m1[NHMAX], l2[NBMAX], m2[NHMAX]; for (int k = 0; k < NBMAX; k++) l1[k] = l2[k] = 0.1L; for (int k = 0; k < NHMAX; k++) m1[k] = m2[k] = 0;
        optimise(K, ul, l1, m1, 80, 30.0L); optimise(K, um, l2, m2, 80, 30.0L);
        double a1[NBMAX], b1[NHMAX], a2[NBMAX], b2[NHMAX]; for (int k = 0; k < K->nb; k++) { a1[k] = (double)l1[k]; a2[k] = (double)l2[k]; } for (int k = 0; k < K->nh; k++) { b1[k] = (double)m1[k]; b2[k] = (double)m2[k]; }
        I L1, w1[4], s1, L2, w2[4], s2;
        if (!(parts(K, a1, b1, &L1, w1, &s1) & parts(K, a2, b2, &L2, w2, &s2))) continue;
        I g1 = mk(0), g2 = mk(0); for (int d = 0; d < 4; d++) { I t1 = add(mk((double)ul[d]), w1[d]), t2 = add(mk((double)um[d]), w2[d]); g1 = add(g1, mul(t1, t1)); g2 = add(g2, mul(t2, t2)); }
        I G = add(add(divp(g1, mul(mk(4.0), L1)), s1), add(divp(g2, mul(mk(4.0), L2)), s2));
        if (G.hi < bestv) bestv = G.hi; if (G.hi < 0) empty = 1;
      }
      printf("%d %.12g\n", empty, bestv); fflush(stdout); continue;
    }
    if (typ[0] == 'S') {   // S i u0 u1 u2 u3 : certified upper bound on h_K(u) (u any vector)
      int i; double uu[4]; if (scanf("%d %lf %lf %lf %lf", &i, &uu[0], &uu[1], &uu[2], &uu[3]) != 5) return 1;
      const Body *K = &Bs[i]; LD ul[4] = {uu[0], uu[1], uu[2], uu[3]}, lam[NBMAX], mu[NHMAX]; for (int k = 0; k < NBMAX; k++) lam[k] = 0.1L; for (int k = 0; k < NHMAX; k++) mu[k] = 0;
      optimise(K, ul, lam, mu, 60, 25.0L); double l[NBMAX], m[NHMAX]; for (int k = 0; k < K->nb; k++) l[k] = (double)lam[k]; for (int k = 0; k < K->nh; k++) m[k] = (double)mu[k];
      I L, w[4], sv; double ub = INFINITY;
      if (parts(K, l, m, &L, w, &sv)) { I g = mk(0); for (int d = 0; d < 4; d++) { I t = add(mk(uu[d]), w[d]); g = add(g, mul(t, t)); } I G = add(divp(g, mul(mk(4.0), L)), sv); ub = G.hi; }
      printf("%.17g\n", ub); fflush(stdout); continue;
    }
    int i, j; double target; long maxb; if (scanf("%d %d %lf %lf %ld", &i, &j, &target, &RMAX, &maxb) != 5) return 1;
    const Body *A = &Bs[i], *Bd = &Bs[j];
    long cap = 256; Box *st = malloc(sizeof(Box) * cap); long top = 0, n = 0; double worst = -1e300; int ok = 1;
    for (int ax = 0; ax < 4; ax++) for (int sg = -1; sg <= 1; sg += 2) for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int c = 0; c < 2; c++) {
      Box B; memset(&B, 0, sizeof B); int id[3] = {a, b, c}, t = 0; for (int d = 0; d < 4; d++) B.v[d] = (d == ax) ? sg : (-0.5 + id[t++]); B.s = 0.5; B.ax = ax;
      for (int k = 0; k < NBMAX; k++) B.l1[k] = B.l2[k] = 0.1L; st[top++] = B; }
    while (top > 0) {
      Box B = st[--top]; n++; if (n > maxb) { ok = 0; break; }
      LD nv = sqrtl((LD)B.v[0]*B.v[0] + (LD)B.v[1]*B.v[1] + (LD)B.v[2]*B.v[2] + (LD)B.v[3]*B.v[3]), u0[4], mu0[4];
      for (int d = 0; d < 4; d++) { u0[d] = B.v[d] / nv; mu0[d] = -u0[d]; }
      int warm = B.s < 0.5; optimise(A, u0, B.l1, B.m1, warm ? 12 : 40, warm ? 6.0L : 25.0L); optimise(Bd, mu0, B.l2, B.m2, warm ? 12 : 40, warm ? 6.0L : 25.0L);
      double bound = box_bound(A, Bd, &B);
      if (!(bound < target) && warm) {   // cold restart
        Box Cb = B; for (int k = 0; k < NBMAX; k++) Cb.l1[k] = Cb.l2[k] = 0.1L; for (int k = 0; k < NHMAX; k++) Cb.m1[k] = Cb.m2[k] = 0;
        optimise(A, u0, Cb.l1, Cb.m1, 40, 25.0L); optimise(Bd, mu0, Cb.l2, Cb.m2, 40, 25.0L);
        double b2 = box_bound(A, Bd, &Cb); if (b2 < bound) { bound = b2; memcpy(B.l1, Cb.l1, sizeof B.l1); memcpy(B.m1, Cb.m1, sizeof B.m1); memcpy(B.l2, Cb.l2, sizeof B.l2); memcpy(B.m2, Cb.m2, sizeof B.m2); }
      }
      if (bound < target) { if (bound > worst) worst = bound; continue; }
      if (B.s < 1.0 / 131072) { ok = 0; worst = bound; fprintf(stderr, "stuck at v=(%g %g %g %g) s=%g bound=%g\n", B.v[0], B.v[1], B.v[2], B.v[3], B.s, bound); break; }
      if (top + 8 >= cap) { cap *= 2; st = realloc(st, sizeof(Box) * cap); }
      double h2 = B.s / 2; for (int a = 0; a < 8; a++) { Box Cb = B; Cb.s = h2; int t = 0;
        for (int d = 0; d < 4; d++) if (d != B.ax) { Cb.v[d] = B.v[d] + ((a >> t) & 1 ? h2 : -h2); t++; } st[top++] = Cb; }
    }
    printf("%d %.12f %ld\n", ok, worst, n); fflush(stdout); free(st);
  }
  return 0;
}
