// p7lean.c -- P7 certificate in Lean-checkable form (p7cert agent).
// Same mathematics as p7vert.c (convexity reduction to the 11 vertices of Delta), but every patch test is the CORNER
// test: for each vertex configuration s_v and each of the 8 corners x_c of the patch, with n = <d0,d0>_{E_v},
// m = <d0, x_c>_{E_v} (d0 = patch centre direction) and L = G+(x_c) + G-(-x_c): m > 0 and (L <= 0 or L^2 n < m^2).
// Valid because the rule bounds are convex in the direction (Q: convex quadratic; V: linear; Z: zero), the
// Cauchy-Schwarz bound ||x||_E >= <d0,x>_E/||d0||_E is affine in x, and a convex function on a box is maximal at a corner.
// Rules (multipliers as functions of the side direction x, data dyadic with SCALE bits):
//   Q: theta fixed, nu = nu0 - Pi_Z (x - x0);  G = w'Ew/(4 Theta) + <w,eps>/2 + Theta, w = x + nu - 2 theta.
//   V: (S, Z, g): Theta = sum_{j in S} x_j / (2 (1 - g_S)); theta_j = (x_j + 2 Theta g_j)/2 (j in S); nu_j = -x_j - 2 Theta g_j
//      (j in Z); then w = -2 Theta g identically and G = Theta (1 + g'Eg - <g,eps>)  (linear in x).
//   B: G = (1/2) sum_j max(x_j, 0)  (box bound: 0 <= a_j <= (1 - |x - p_1|^2)/2 <= 1/2 on K'; any configuration).
// Validity (multipliers >= 0, Theta > 0) is linear in x, so checking the 8 corners covers the patch.
// Output: plain-text certificate (prefix tree per facet) for the Python exact checker p7lean_check.py and for Lean.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct { double lo, hi; } I;
static I mk(double x) { I r = {x, x}; return r; }
static I wid(double lo, double hi) { I r = {nextafter(lo, -INFINITY), nextafter(hi, INFINITY)}; return r; }
static I add(I a, I b) { return wid(a.lo + b.lo, a.hi + b.hi); }
static I sub(I a, I b) { return wid(a.lo - b.hi, a.hi - b.lo); }
static I neg(I a) { I r = {-a.hi, -a.lo}; return r; }
static I mul(I a, I b) { double p[4] = {a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi}; double lo = p[0], hi = p[0];
  for (int k = 1; k < 4; k++) { if (p[k] < lo) lo = p[k]; if (p[k] > hi) hi = p[k]; } return wid(lo, hi); }
static I dvd(I a, I b) { if (b.lo <= 0 && b.hi >= 0) { I r = {-INFINITY, INFINITY}; return r; }
  double p[4] = {a.lo/b.lo, a.lo/b.hi, a.hi/b.lo, a.hi/b.hi}; double lo = p[0], hi = p[0];
  for (int k = 1; k < 4; k++) { if (p[k] < lo) lo = p[k]; if (p[k] > hi) hi = p[k]; } return wid(lo, hi); }
static I isq(I a) { double lo = a.lo > 0 ? nextafter(sqrt(a.lo), -INFINITY) : 0, hi = nextafter(sqrt(a.hi > 0 ? a.hi : 0), INFINITY); I r = {lo, hi}; return r; }
static double amax(I a) { return fmax(fabs(a.lo), fabs(a.hi)); }
static I scl(double c, I a) { return mul(mk(c), a); }
static double uadd(double a, double b) { return nextafter(a + b, INFINITY); }
static double umul(double a, double b) { return nextafter(a * b, INFINITY); }   // for a, b >= 0

static const int PR[10][2] = {{0,1},{0,2},{0,3},{0,4},{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}};
static double EK[10][4][4], EPSK[10][4];
static void init_ek(void) {
  memset(EK, 0, sizeof EK);
  for (int k = 0; k < 10; k++) { int i = PR[k][0], j = PR[k][1];
    if (i == 0) { int a = j - 1; EK[k][a][a] -= 1.0; for (int b = 0; b < 4; b++) if (b != a) { EK[k][a][b] -= 0.5; EK[k][b][a] -= 0.5; } }
    else { int a = i - 1, b = j - 1; EK[k][a][b] += 0.5; EK[k][b][a] += 0.5; }
    for (int a = 0; a < 4; a++) EPSK[k][a] = EK[k][a][a]; }
}
// ---------------- double linear algebra
static int solve4(double A[4][4], const double *b, double *x) {
  double M[4][5]; for (int i = 0; i < 4; i++) { for (int j = 0; j < 4; j++) M[i][j] = A[i][j]; M[i][4] = b[i]; }
  for (int c = 0; c < 4; c++) { int p = c; for (int r = c + 1; r < 4; r++) if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
    if (fabs(M[p][c]) < 1e-300) return 0; if (p != c) for (int j = 0; j < 5; j++) { double t = M[c][j]; M[c][j] = M[p][j]; M[p][j] = t; }
    for (int r = 0; r < 4; r++) if (r != c) { double f = M[r][c] / M[c][c]; for (int j = c; j < 5; j++) M[r][j] -= f * M[c][j]; } }
  for (int i = 0; i < 4; i++) x[i] = M[i][4] / M[i][i]; return 1;
}
static int inv4(double A[4][4], double B[4][4]) { for (int j = 0; j < 4; j++) { double e[4] = {0,0,0,0}, x[4]; e[j] = 1; if (!solve4(A, e, x)) return 0; for (int i = 0; i < 4; i++) B[i][j] = x[i]; } return 1; }
// ---------------- support solver (double): max <c,a> over {a >= 0, a'Ma - 2<lam,a> + 2 a_j <= 1 - r}
static void slacks(const double M[4][4], const double *lam, double r, const double *a, double *s) {
  double q = 0, la = 0; for (int i = 0; i < 4; i++) { la += lam[i] * a[i]; for (int j = 0; j < 4; j++) q += a[i] * M[i][j] * a[j]; }
  for (int j = 0; j < 4; j++) s[j] = (1 - r) - (q - 2 * la + 2 * a[j]);
}
static double TFIN = 1e10, SOFTT = 512;
static int support(const double M[4][4], const double *lam, double r, const double *c, double *a, double *nu, double *th, double *sl) {
  for (int i = 0; i < 4; i++) a[i] = 1e-3;
  double t = 1.0, s[4];
  for (;;) {
    for (int it = 0; it < 100; it++) {
      slacks(M, lam, r, a, s);
      double Ma[4]; for (int i = 0; i < 4; i++) { Ma[i] = 0; for (int j = 0; j < 4; j++) Ma[i] += M[i][j] * a[j]; }
      double g[4], H[4][4]; double sinv = 0;
      for (int i = 0; i < 4; i++) { g[i] = -t * c[i] - 1 / a[i]; for (int j = 0; j < 4; j++) H[i][j] = 0; H[i][i] = 1 / (a[i] * a[i]); }
      for (int j = 0; j < 4; j++) { double gs[4]; for (int i = 0; i < 4; i++) gs[i] = -2 * Ma[i] + 2 * lam[i] - (i == j ? 2 : 0);
        for (int i = 0; i < 4; i++) { g[i] -= gs[i] / s[j]; for (int k = 0; k < 4; k++) H[i][k] += gs[i] * gs[k] / (s[j] * s[j]); }
        sinv += 1 / s[j]; }
      for (int i = 0; i < 4; i++) for (int k = 0; k < 4; k++) H[i][k] += 2 * M[i][k] * sinv;
      double mg[4], dx[4]; for (int i = 0; i < 4; i++) mg[i] = -g[i];
      if (!solve4(H, mg, dx)) break;
      double dec = 0; for (int i = 0; i < 4; i++) dec -= g[i] * dx[i];
      if (dec < 1e-12) break;
      double st = dec > 0.25 ? 1.0 / (1.0 + sqrt(dec)) : 1.0, an[4], sn[4]; int ok = 0;
      for (int ls = 0; ls < 60; ls++) { int f = 1; for (int i = 0; i < 4; i++) { an[i] = a[i] + st * dx[i]; if (an[i] <= 0) f = 0; }
        if (f) { slacks(M, lam, r, an, sn); for (int j = 0; j < 4; j++) if (sn[j] <= 0) f = 0; }
        if (f) { ok = 1; break; } st *= 0.5; }
      if (!ok) break;
      memcpy(a, an, sizeof an);
      if (dec < 1e-9 && st == 1.0) break;
    }
    if (t >= TFIN) break; t *= 8.0;
  }
  slacks(M, lam, r, a, s);
  for (int j = 0; j < 4; j++) { nu[j] = 1 / (t * a[j]); th[j] = 1 / (t * s[j]); sl[j] = s[j]; }
  return 1;
}
// ---------------- box data
typedef struct { double sc[10], h[10]; I Ec[4][4], epsc[4]; double Ed[4][4], Md[4][4], lamd[4], rd; double T[4][4]; double Rx; } Box;
static I EsumI(const Box *B, int i, int j) { return B->Ec[i][j]; }

static int setup_box(Box *B, const double *slo, const double *shi, double r0) {
  for (int k = 0; k < 10; k++) { B->sc[k] = 0.5 * (slo[k] + shi[k]); double h = fmax(B->sc[k] - slo[k], shi[k] - B->sc[k]); B->h[k] = nextafter(h, INFINITY); }
  for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { I e = mk(i == j ? 1.0 : 0.5); for (int k = 0; k < 10; k++) if (EK[k][i][j] != 0) e = add(e, mul(mk(EK[k][i][j]), mk(B->sc[k]))); B->Ec[i][j] = e; B->Ed[i][j] = 0.5 * (e.lo + e.hi); }
  for (int i = 0; i < 4; i++) B->epsc[i] = B->Ec[i][i];
  if (!inv4(B->Ed, B->Md)) return 0;
  double eps[4]; for (int i = 0; i < 4; i++) eps[i] = B->Ed[i][i];
  B->rd = 0; for (int i = 0; i < 4; i++) { B->lamd[i] = 0; for (int j = 0; j < 4; j++) B->lamd[i] += B->Md[i][j] * eps[j] / 2; B->rd += B->lamd[i] * eps[i] / 2; }
  // Cholesky E = L L', T = L^{-T}
  double L[4][4]; memset(L, 0, sizeof L);
  for (int j = 0; j < 4; j++) { double s = B->Ed[j][j]; for (int k = 0; k < j; k++) s -= L[j][k] * L[j][k]; if (s <= 0) return 0; L[j][j] = sqrt(s);
    for (int i = j + 1; i < 4; i++) { double t = B->Ed[i][j]; for (int k = 0; k < j; k++) t -= L[i][k] * L[j][k]; L[i][j] = t / L[j][j]; } }
  double Li[4][4]; if (!inv4(L, Li)) return 0;
  for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) B->T[i][j] = Li[j][i];
  I rx = isq(sub(mk(1.0), mk(nextafter(r0, -INFINITY)))); B->Rx = rx.hi;   // r0 (decimal) may round up: use the next double below
  // rigour: T must be invertible (directions T v, v on the cube surface, cover all directions): ||L'T - I||_F < 1/2
  { double nr = 0; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { I s = mk(0); for (int k = 0; k < 4; k++) s = add(s, mul(mk(L[k][i]), mk(B->T[k][j]))); s = sub(s, mk(i == j ? 1.0 : 0.0)); nr = uadd(nr, umul(amax(s), amax(s))); }
    if (!(nextafter(sqrt(nr), INFINITY) < 0.5)) return 0; }
  return 1;
}

// ---------------- rules
#define SCALEBITS 24
static double rnd(double x) { return round(ldexp(x, SCALEBITS)); }   // integer numerator
typedef struct { char t; int zm, sm; double nu[4], th[4], g[4]; } Rule;   // t = 'Q', 'V', 'Z'; values stored as integers (numerators)
#define NV 11
static I EVI[NV][4][4], EPSV[NV][4];   // vertex Gram matrices (intervals, exact data)
static double Tm[4][4];                 // T (rounded to SCALEBITS)
static double Dval; static int Dexp; static long long Dnum;
// G for a rule at side direction x (interval), for vertex v; returns 0 if invalid, else sets *G
static int rule_G(const Rule *R, const I *x, const I *x0, int v, I *G) {
  if (R->t == 'B') { I s = mk(0); for (int j = 0; j < 4; j++) { I pj = {fmax(x[j].lo, 0), fmax(x[j].hi, 0)}; s = add(s, pj); } *G = dvd(s, mk(2.0)); return 1; }   // K' within [0,1/2]^4
  if (R->t == 'Q') {
    I nu[4], th[4], Th = mk(0);
    for (int j = 0; j < 4; j++) { th[j] = mk(ldexp(R->th[j], -SCALEBITS)); if (R->th[j] < 0) return 0; Th = (j == 0) ? th[0] : add(Th, th[j]);
      nu[j] = mk(ldexp(R->nu[j], -SCALEBITS)); if (R->nu[j] < 0) return 0; if ((R->zm >> j) & 1) nu[j] = sub(nu[j], sub(x[j], x0[j])); if (!(nu[j].lo >= 0)) return 0; }
    if (!(Th.lo > 0)) return 0;
    I w[4]; for (int j = 0; j < 4; j++) w[j] = sub(add(x[j], nu[j]), mul(mk(2.0), th[j]));
    I q = mk(0); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) q = add(q, mul(w[i], mul(EVI[v][i][j], w[j])));
    I le = mk(0); for (int j = 0; j < 4; j++) le = add(le, mul(w[j], EPSV[v][j]));
    *G = add(add(dvd(q, mul(mk(4.0), Th)), dvd(le, mk(2.0))), Th); return 1; }
  // V
  I g[4]; double gs = 0; for (int j = 0; j < 4; j++) { g[j] = mk(ldexp(R->g[j], -SCALEBITS)); }
  I gS = mk(0), xS = mk(0); for (int j = 0; j < 4; j++) if ((R->sm >> j) & 1) { gS = add(gS, g[j]); xS = add(xS, x[j]); }
  (void)gs; I den = mul(mk(2.0), sub(mk(1.0), gS)); if (!(den.lo > 0)) return 0;
  I Th = dvd(xS, den); if (!(Th.lo > 0)) return 0;
  for (int j = 0; j < 4; j++) {
    if ((R->sm >> j) & 1) { I t = dvd(add(x[j], mul(mk(2.0), mul(Th, g[j]))), mk(2.0)); if (!(t.lo >= 0)) return 0; }
    else if ((R->zm >> j) & 1) { I nu = sub(neg(x[j]), mul(mk(2.0), mul(Th, g[j]))); if (!(nu.lo >= 0)) return 0; }
    else return 0; }
  I kap = mk(1.0); for (int i = 0; i < 4; i++) { for (int j = 0; j < 4; j++) kap = add(kap, mul(g[i], mul(EVI[v][i][j], g[j]))); kap = sub(kap, mul(g[i], EPSV[v][i])); }
  *G = mul(Th, kap); return 1;
}
typedef struct { double v[4], s; int ax; } Patch;
static int DBGC = 0;
// corner test for a rule pair; returns the worst (largest) heuristic slack (< 0 means all corner tests pass rigorously)
static int CT_VBAD = -1;
static int corner_test(const Patch *p, const Rule *Rp, const Rule *Rm, double *worst) {
  // returns 1 iff all corner checks pass rigorously; *worst = max over (corner, vertex) of a heuristic violation
  // ((L sqrt n - m)/m in floating point; +inf for an invalid rule or m <= 0); CT_VBAD = vertex of the worst violation
  int fr[3], t = 0; for (int i = 0; i < 4; i++) if (i != p->ax) fr[t++] = i;
  I d0[4], md0[4]; for (int j = 0; j < 4; j++) { I s = mk(0); for (int i = 0; i < 4; i++) s = add(s, mul(mk(Tm[j][i]), mk(p->v[i]))); d0[j] = s; md0[j] = neg(s); }
  *worst = -INFINITY; CT_VBAD = -1; int ok = 1;
  for (int c = 0; c < 8; c++) {
    double vc[4]; for (int i = 0; i < 4; i++) vc[i] = p->v[i]; for (int q = 0; q < 3; q++) vc[fr[q]] += ((c >> q) & 1) ? p->s : -p->s;
    I x[4], mx[4]; for (int j = 0; j < 4; j++) { I s = mk(0); for (int i = 0; i < 4; i++) s = add(s, mul(mk(Tm[j][i]), mk(vc[i]))); x[j] = s; mx[j] = neg(s); }
    for (int v = 0; v < NV; v++) {
      I Gp, Gm; int okp = rule_G(Rp, x, d0, v, &Gp), okm = rule_G(Rm, mx, md0, v, &Gm);
      if (!okp || !okm) { if (DBGC) fprintf(stderr, "  corner %d vertex %d: rule invalid (%c %d, %c %d)\n", c, v, Rp->t, okp, Rm->t, okm); *worst = INFINITY; CT_VBAD = v; return 0; }
      I L = add(Gp, Gm);
      I n = mk(0), m = mk(0); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { n = add(n, mul(d0[i], mul(EVI[v][i][j], d0[j]))); m = add(m, mul(d0[i], mul(EVI[v][i][j], x[j]))); }
      if (!(m.lo > 0)) { *worst = INFINITY; CT_VBAD = v; return 0; }
      double viol = (L.hi * sqrt(n.hi) - m.lo) / m.lo;
      if (viol > *worst) { *worst = viol; CT_VBAD = v; }
      if (L.hi <= 0) continue;
      I lhs = mul(mul(L, L), n), rhs = mul(m, m);
      if (!(lhs.hi < rhs.lo)) { ok = 0; if (DBGC) fprintf(stderr, "  corner %d vertex %d: L %.5g n %.5g m %.5g\n", c, v, L.hi, n.hi, m.lo); }
    }
  }
  return ok;
}
// ---------------- search
static Box BV[NV]; static double BVS[NV]; static double R0G;
static void make_rules(const Box *Bref, const double *c0d, int sgn, Rule *Q, Rule *V, int *hasV, Rule *Q2, const double *rows) {
  double x[4]; for (int j = 0; j < 4; j++) x[j] = sgn * c0d[j];
  double a[4], nu[4], th[4], sl[4]; support(Bref->Md, Bref->lamd, Bref->rd, x, a, nu, th, sl);
  Q->t = 'Q'; Q->zm = 0; Q->sm = 0; for (int j = 0; j < 4; j++) { Q->nu[j] = rnd(nu[j]); Q->th[j] = rnd(th[j]); if (a[j] < 1e-6 && ldexp(Q->nu[j], -SCALEBITS) >= rows[j] * 1.0000001) Q->zm |= 1 << j; }
  { double a2[4], nu2[4], th2[4], sl2[4]; TFIN = SOFTT; support(Bref->Md, Bref->lamd, Bref->rd, x, a2, nu2, th2, sl2); TFIN = 1e10;
    Q2->t = 'Q'; Q2->zm = 0; Q2->sm = 0; for (int j = 0; j < 4; j++) { Q2->nu[j] = rnd(nu2[j]); Q2->th[j] = rnd(th2[j]); if (a2[j] < 1e-3 && ldexp(Q2->nu[j], -SCALEBITS) >= rows[j] * 1.0000001) Q2->zm |= 1 << j; } }
  *hasV = 0;
  int zm = 0, smk = 0, nz = 0, ns = 0; for (int j = 0; j < 4; j++) { if (a[j] < 1e-6) { zm |= 1 << j; nz++; } else if (sl[j] < 1e-6) { smk |= 1 << j; ns++; } }
  if (nz + ns != 4) return;
  if (ns == 0) { V->t = 'B'; V->zm = 0; V->sm = 0; *hasV = 1; return; }
  double al[4] = {0,0,0,0}; for (int j = 0; j < 4; j++) if ((smk >> j) & 1) al[j] = 1;
  double Qs = 0, la = 0; for (int i = 0; i < 4; i++) { la += Bref->lamd[i] * al[i]; for (int j = 0; j < 4; j++) Qs += al[i] * Bref->Md[i][j] * al[j]; }
  double cc = 1 - la, tau = (1 - Bref->rd) / (cc + sqrt(cc * cc + (1 - Bref->rd) * Qs));
  double av[4]; for (int i = 0; i < 4; i++) av[i] = tau * al[i];
  V->t = 'V'; V->zm = zm; V->sm = smk; for (int i = 0; i < 4; i++) { double gi = Bref->lamd[i]; for (int j = 0; j < 4; j++) gi -= Bref->Md[i][j] * av[j]; V->g[i] = rnd(gi); }
  *hasV = 1;
}
static int KREF = 14;
static long NPATCH = 0, NLEAF = 0, MAXP = 3000000; static double MINSIG = 1.0 / 1024; static int FAIL = 0;
static FILE *OUT;
static void print_rule(const Rule *R) {
  if (R->t == 'B') { fprintf(OUT, " B"); return; }
  if (R->t == 'Q') { fprintf(OUT, " Q %d", R->zm); for (int j = 0; j < 4; j++) fprintf(OUT, " %.0f", R->nu[j]); for (int j = 0; j < 4; j++) fprintf(OUT, " %.0f", R->th[j]); return; }
  fprintf(OUT, " V %d %d", R->sm, R->zm); for (int j = 0; j < 4; j++) fprintf(OUT, " %.0f", R->g[j]);
}
static int DBGP = 0;
static int try_patch(const Patch *p, Rule *bestP, Rule *bestM) {
  double c0d[4], mc[4]; for (int j = 0; j < 4; j++) { c0d[j] = 0; for (int i = 0; i < 4; i++) c0d[j] += Tm[j][i] * p->v[i]; mc[j] = -c0d[j]; }
  double phi[NV]; for (int v = 0; v < NV; v++) { const Box *B = &BV[v]; double a1[4], n1[4], t1[4], s1[4], a2[4], n2[4], t2[4], s2[4];
    support(B->Md, B->lamd, B->rd, c0d, a1, n1, t1, s1); support(B->Md, B->lamd, B->rd, mc, a2, n2, t2, s2);
    double h1 = 0, h2 = 0, nn = 0; for (int i = 0; i < 4; i++) { h1 += c0d[i] * a1[i]; h2 += mc[i] * a2[i]; for (int j = 0; j < 4; j++) nn += c0d[i] * B->Ed[i][j] * c0d[j]; }
    phi[v] = (h1 + h2 - sqrt(nn)) / sqrt(nn); }
  int ord[NV]; for (int v = 0; v < NV; v++) ord[v] = v;
  for (int a = 0; a < NV; a++) for (int b = a + 1; b < NV; b++) if (phi[ord[b]] > phi[ord[a]]) { int tt = ord[a]; ord[a] = ord[b]; ord[b] = tt; }
  double w[NV]; for (int v = 0; v < NV; v++) w[v] = 0; w[ord[0]] = 1;
  for (int it = 0; it < KREF; it++) {
    double sref[10]; for (int k = 0; k < 10; k++) sref[k] = 0; for (int v = 1; v < NV; v++) sref[v - 1] += w[v] * BVS[v];
    Box Bref; if (!setup_box(&Bref, sref, sref, R0G)) return 0;
    double rows[4]; { int fr[3], t = 0; for (int i = 0; i < 4; i++) if (i != p->ax) fr[t++] = i; for (int j = 0; j < 4; j++) { rows[j] = 0; for (int q = 0; q < 3; q++) rows[j] += fabs(Tm[j][fr[q]]) * p->s; } }
    Rule Qp, Vp, Qm, Vm, Q2p, Q2m; int hvp, hvm; make_rules(&Bref, c0d, 1, &Qp, &Vp, &hvp, &Q2p, rows); make_rules(&Bref, c0d, -1, &Qm, &Vm, &hvm, &Q2m, rows);
    Rule Bb; Bb.t = 'B'; Bb.zm = Bb.sm = 0;
    const Rule *Ps[4] = {&Vp, &Qp, &Q2p, &Bb}, *Ms[4] = {&Vm, &Qm, &Q2m, &Bb}; int np0 = hvp ? 0 : 1, nm0 = hvm ? 0 : 1;
    double bestw = INFINITY; int bestv = -1;
    for (int x = np0; x < 4; x++) for (int y = nm0; y < 4; y++) { double wv; int okk = corner_test(p, Ps[x], Ms[y], &wv);
      if (okk) { *bestP = *Ps[x]; *bestM = *Ms[y]; return 1; }
      if (wv < bestw) { bestw = wv; bestv = CT_VBAD; } }
    if (DBGP) { fprintf(stderr, "it %d best violation %.4g at vertex %d; phi:", it, bestw, bestv); for (int v = 0; v < NV; v++) fprintf(stderr, " %.4f", phi[v]); fprintf(stderr, "\n"); }
    if (bestv < 0) break;
    double gam = 1.0 / (it + 2); for (int v = 0; v < NV; v++) w[v] *= (1 - gam); w[bestv] += gam;
  }
  return 0;
}
static void recurse(Patch p) {
  if (FAIL) return;
  NPATCH++; if (NPATCH > MAXP) { FAIL = 1; return; }
  Rule Rp, Rm;
  if (try_patch(&p, &Rp, &Rm)) { NLEAF++; fprintf(OUT, " L"); print_rule(&Rp); print_rule(&Rm); fprintf(OUT, "\n"); return; }
  if (p.s <= MINSIG) { DBGP = 1; try_patch(&p, &Rp, &Rm); DBGP = 0; FAIL = 1; fprintf(stderr, "fail patch v %.6f %.6f %.6f %.6f ax %d s %g\n", p.v[0], p.v[1], p.v[2], p.v[3], p.ax, p.s); return; }
  fprintf(OUT, " N\n");
  double h = p.s / 2; int fr[3], t = 0; for (int i = 0; i < 4; i++) if (i != p.ax) fr[t++] = i;
  for (int a = 0; a < 8; a++) { Patch c = p; c.s = h; for (int q = 0; q < 3; q++) c.v[fr[q]] += ((a >> q) & 1) ? h : -h; recurse(c); if (FAIL) return; }
}
int main(int argc, char **argv) {
  init_ek();
  long long r0n, r0d; double minsig; long maxp;
  if (argc < 6) { fprintf(stderr, "usage: p7lean R0NUM R0DEN DNUM DEXP OUTFILE [MINSIG MAXP KREF]\n"); return 1; }
  r0n = atoll(argv[1]); r0d = atoll(argv[2]); Dnum = atoll(argv[3]); Dexp = atoi(argv[4]);
  minsig = argc > 6 ? atof(argv[6]) : 1.0 / 1024; maxp = argc > 7 ? atol(argv[7]) : 3000000; if (argc > 8) KREF = atoi(argv[8]);
  MINSIG = minsig; MAXP = maxp; Dval = ldexp((double)Dnum, -Dexp); R0G = (double)r0n / (double)r0d;
  OUT = fopen(argv[5], "w"); if (!OUT) return 1;
  double sb[10]; for (int k = 0; k < 10; k++) sb[k] = Dval / 11;
  Box Bc; if (!setup_box(&Bc, sb, sb, R0G)) { fprintf(stderr, "setup failed\n"); return 1; }
  for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) Tm[i][j] = ldexp(round(ldexp(Bc.T[i][j], SCALEBITS)), -SCALEBITS);
  for (int v = 0; v < NV; v++) { double s[10]; for (int k = 0; k < 10; k++) s[k] = 0; if (v > 0) s[v - 1] = Dval; BVS[v] = Dval;
    if (!setup_box(&BV[v], s, s, R0G)) { fprintf(stderr, "vertex setup failed\n"); return 1; }
    for (int i = 0; i < 4; i++) { for (int j = 0; j < 4; j++) EVI[v][i][j] = BV[v].Ec[i][j]; EPSV[v][i] = BV[v].Ec[i][i]; } }
  fprintf(OUT, "P7CERT 1\nR0 %lld %lld\nD %lld %d\nSCALE %d\nT", r0n, r0d, Dnum, Dexp, SCALEBITS);
  for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) fprintf(OUT, " %.0f", ldexp(Tm[i][j], SCALEBITS));
  fprintf(OUT, "\n");
  for (int ax = 0; ax < 4 && !FAIL; ax++) for (int sg = -1; sg <= 1 && !FAIL; sg += 2) {
    fprintf(OUT, "FACET %d %d\n", ax, sg);
    Patch root; for (int d = 0; d < 4; d++) root.v[d] = 0; root.v[ax] = sg; root.s = 1.0; root.ax = ax;
    // root is always split (the facet [-1,1]^3 is too large for one patch); recurse on its 8 children
    fprintf(OUT, " N\n"); int fr[3], t = 0; for (int i = 0; i < 4; i++) if (i != ax) fr[t++] = i;
    for (int a = 0; a < 8 && !FAIL; a++) { Patch c = root; c.s = 0.5; for (int q = 0; q < 3; q++) c.v[fr[q]] += ((a >> q) & 1) ? 0.5 : -0.5; recurse(c); }
  }
  fclose(OUT);
  printf("p7lean r0 %lld/%lld D %lld/2^%d ok %d nodes %ld leaves %ld\n", r0n, r0d, Dnum, Dexp, !FAIL, NPATCH, NLEAF);
  return FAIL ? 2 : 0;
}
