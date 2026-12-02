// p7vert.c -- P7 by the convexity reduction (p7cert agent).  For fixed multipliers the dual bound is affine in s and
// -||d||_E(s) is convex, so Psi_d(s) is convex; admissible configurations with r >= r0 lie in Delta = conv(0, dmax e_k)
// (Lemma S).  Hence it suffices to certify, for every direction patch, ONE multiplier rule whose patch bound is < 0 at
// all 11 vertices of Delta (h = 0 there).  Derived from p7cert.c (same interval arithmetic and candidate bounds).
// Cell body of p_1 for 5 points with squared distances q = 1 - s (s in R^10, pairs PR):
//   K'(q) = {x : |x - p_1| <= |x - p_j| <= 1, j = 2..5}.
// a-coordinates a_j = <x, p_1 - p_j>; E(s) = Gram(p_j - p_1) is affine in s; |x - y|^2 = (a - b)' E^{-1} (a - b).
// Weak duality: for a-direction d, nu >= 0, theta >= 0, Theta = sum theta > 0, w = d + nu - 2 theta:
//   h_q(d) = max_{a in K'(q)} <d, a> <= G = w'E(s)w/(4 Theta) + <w, eps(s)>/2 + Theta,  eps = diag E   (affine in s).
// diam K'(q) < 1  <=>  h(d) + h(-d) < ||d||_E  for all d != 0.  Directions d = T v, v on the surface of [-1,1]^4.
// Lipschitz: |h(d) - h(d0)| <= Rx ||d - d0||_E with Rx >= max|x| over K'(q); |x|^2 <= 1 - r for lambda >= 0, so
//   Rx = sqrt(1 - r0) is valid for every admissible configuration with r >= r0.
// Every accepted bound is evaluated in interval arithmetic with outward rounding (nextafter after each operation).
// Input (stdin): r0 minsig maxpatch verbose nbox, then per box: slo[10] shi[10].
// Output per box: "box k ok npatch worst nQQ ..." (ok = 1 certified).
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
    if (t >= 1e10) break; t *= 8.0;
  }
  slacks(M, lam, r, a, s);
  for (int j = 0; j < 4; j++) { nu[j] = 1 / (t * a[j]); th[j] = 1 / (t * s[j]); sl[j] = s[j]; }
  return 1;
}
// ---------------- box data
typedef struct { double sc[10], h[10]; I Ec[4][4], epsc[4]; double Ed[4][4], Md[4][4], lamd[4], rd; double T[4][4]; double Rx; } Box;
static I EsumI(const Box *B, int i, int j) { return B->Ec[i][j]; }
typedef struct { int kind, ok; I Ac, Ak[10], bc[3], bk[10][3], Cc[3][3], Ck[10][3][3]; double lip, extra; } Cand;
static double Td[4][3];  // T restricted to free coordinates (current patch)
static void zero_cand(Cand *C) { memset(C, 0, sizeof *C); for (int k = 0; k < 10; k++) C->Ak[k] = mk(0); C->Ac = mk(0);
  for (int i = 0; i < 3; i++) { C->bc[i] = mk(0); for (int k = 0; k < 10; k++) C->bk[k][i] = mk(0); for (int j = 0; j < 3; j++) { C->Cc[i][j] = mk(0); for (int k = 0; k < 10; k++) C->Ck[k][i][j] = mk(0); } } }
// quadratic forms with interval vectors
static I qf(I M[4][4], const I *x, const I *y) { I s = mk(0); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) s = add(s, mul(x[i], mul(M[i][j], y[j]))); return s; }
static I qfd(const double M[4][4], const I *x, const I *y) { I s = mk(0); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) if (M[i][j] != 0) s = add(s, mul(x[i], mul(mk(M[i][j]), y[j]))); return s; }
static I dotI(const I *x, const I *y) { I s = mk(0); for (int i = 0; i < 4; i++) s = add(s, mul(x[i], y[i])); return s; }
static I dotd(const double *x, const I *y) { I s = mk(0); for (int i = 0; i < 4; i++) if (x[i] != 0) s = add(s, mul(mk(x[i]), y[i])); return s; }
// Q and L candidates from (nu, theta) at direction sgn*c0
static void cand_Q(const Box *B, int sgn, const I *c0, double sig, const double *nu, const double *th, const double *a, Cand *Q, Cand *L) {
  zero_cand(Q); zero_cand(L); Q->kind = 1; L->kind = 2; Q->ok = L->ok = 0;
  I Th = mk(0); for (int j = 0; j < 4; j++) Th = add(Th, mk(th[j]));
  if (!(Th.lo > 1e-300)) return;
  double P[4]; for (int j = 0; j < 4; j++) { P[j] = 1.0;
    if (a[j] < 1e-6) { double rs = 0; for (int i = 0; i < 3; i++) rs = uadd(rs, umul(fabs(Td[j][i]), sig)); if (nu[j] >= rs * (1 + 1e-12)) P[j] = 0.0; } }
  I w0[4]; for (int j = 0; j < 4; j++) w0[j] = sub(add(sgn > 0 ? c0[j] : neg(c0[j]), mk(nu[j])), mk(2 * th[j]));
  I four = mk(4.0), two = mk(2.0), Th4 = mul(four, Th), Th2 = mul(two, Th);
  I Ac = add(add(dvd(qf((I (*)[4])B->Ec, w0, w0), Th4), dvd(dotI((I *)B->epsc, w0), two)), Th);
  Q->Ac = Ac; L->Ac = Ac;
  for (int k = 0; k < 10; k++) { I v = add(dvd(qfd(EK[k], w0, w0), Th4), dvd(dotd(EPSK[k], w0), two)); Q->Ak[k] = v; L->Ak[k] = v; }
  // b_c[i] = sgn sum_j PTd[j][i] (E_c w0 / (2 Th) + eps_c / 2)_j
  I Ew[4]; for (int j = 0; j < 4; j++) { I s = mk(0); for (int l = 0; l < 4; l++) s = add(s, mul(B->Ec[j][l], w0[l])); Ew[j] = add(dvd(s, Th2), dvd(B->epsc[j], two)); }
  for (int i = 0; i < 3; i++) { I s = mk(0); for (int j = 0; j < 4; j++) if (P[j] != 0) s = add(s, mul(mk(Td[j][i]), Ew[j])); Q->bc[i] = sgn > 0 ? s : neg(s); }
  for (int k = 0; k < 10; k++) { I Ekw[4]; for (int j = 0; j < 4; j++) { I s = mk(0); for (int l = 0; l < 4; l++) if (EK[k][j][l] != 0) s = add(s, mul(mk(EK[k][j][l]), w0[l])); Ekw[j] = add(dvd(s, Th2), mk(EPSK[k][j] / 2)); }
    for (int i = 0; i < 3; i++) { I s = mk(0); for (int j = 0; j < 4; j++) if (P[j] != 0) s = add(s, mul(mk(Td[j][i]), Ekw[j])); Q->bk[k][i] = sgn > 0 ? s : neg(s); } }
  for (int i = 0; i < 3; i++) for (int m = 0; m < 3; m++) { I s = mk(0);
    for (int j = 0; j < 4; j++) if (P[j] != 0) for (int l = 0; l < 4; l++) if (P[l] != 0) s = add(s, mul(mk(Td[j][i]), mul(B->Ec[j][l], mk(Td[l][m]))));
    Q->Cc[i][m] = dvd(s, Th4);
    for (int k = 0; k < 10; k++) { I t = mk(0); for (int j = 0; j < 4; j++) if (P[j] != 0) for (int l = 0; l < 4; l++) if (P[l] != 0 && EK[k][j][l] != 0) t = add(t, mul(mk(Td[j][i]), mk(EK[k][j][l] * Td[l][m])));
      Q->Ck[k][i][m] = dvd(t, Th4); } }
  Q->ok = 1; L->lip = B->Rx; L->ok = 1;
}
// V candidate: exact vertex (Z: a_j = 0, S: sphere active), multipliers mu(d) = L4 d
static void cand_V(const Box *B, const Box *Bref, int sgn, const I *c0, double sig, const double *a, const double *sl, Cand *V) {
  zero_cand(V); V->kind = 3; V->ok = 0;
  int Z[4], S[4], nz = 0, ns = 0; for (int j = 0; j < 4; j++) { if (a[j] < 1e-6) Z[nz++] = j; else if (sl[j] < 1e-6) S[ns++] = j; }
  if (nz + ns != 4) return;
  double av[4] = {0, 0, 0, 0};
  if (ns > 0) { double al[4] = {0,0,0,0}; for (int q = 0; q < ns; q++) al[S[q]] = 1;
    double Qs = 0, la = 0; for (int i = 0; i < 4; i++) { la += Bref->lamd[i] * al[i]; for (int j = 0; j < 4; j++) Qs += al[i] * Bref->Md[i][j] * al[j]; }
    double cc = 1 - la, tau = (1 - Bref->rd) / (cc + sqrt(cc * cc + (1 - Bref->rd) * Qs)); for (int i = 0; i < 4; i++) av[i] = tau * al[i]; }
  double GA[4][4], L4[4][4]; memset(GA, 0, sizeof GA);
  for (int q = 0; q < nz; q++) GA[Z[q]][Z[q]] = -1.0;
  double Mav[4]; for (int i = 0; i < 4; i++) { Mav[i] = 0; for (int j = 0; j < 4; j++) Mav[i] += Bref->Md[i][j] * av[j]; }
  for (int q = 0; q < ns; q++) { int j = S[q]; for (int i = 0; i < 4; i++) GA[i][j] = 2 * Mav[i] - 2 * Bref->lamd[i] + (i == j ? 2 : 0); }
  if (!inv4(GA, L4)) return;
  I d0[4]; for (int j = 0; j < 4; j++) d0[j] = sgn > 0 ? c0[j] : neg(c0[j]);
  // validity mu(d) = L4 d >= 0 over the patch
  for (int j = 0; j < 4; j++) { I m0 = mk(0); for (int i = 0; i < 4; i++) m0 = add(m0, mul(mk(L4[j][i]), d0[i]));
    double dm = 0; for (int i = 0; i < 3; i++) { I t = mk(0); for (int l = 0; l < 4; l++) t = add(t, mul(mk(L4[j][l]), mk(Td[l][i]))); dm = uadd(dm, umul(amax(t), sig)); }
    if (!(m0.lo - dm >= 0)) return; }
  if (ns == 0) {   // all bisectors: G = 0 needs nu(d) = -d exactly, i.e. L4 = -I exactly
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) if (L4[i][j] != (i == j ? -1.0 : 0.0)) return;
    V->ok = 1; return; }
  double g[4]; for (int i = 0; i < 4; i++) { g[i] = Bref->lamd[i]; for (int j = 0; j < 4; j++) g[i] -= Bref->Md[i][j] * av[j]; }
  I ell[4]; for (int i = 0; i < 4; i++) { I s = mk(0); for (int q = 0; q < ns; q++) s = add(s, mk(L4[S[q]][i])); ell[i] = s; }
  I Th0 = dotI(ell, d0); double dTh = 0; I Tl[3];
  for (int i = 0; i < 3; i++) { I s = mk(0); for (int j = 0; j < 4; j++) s = add(s, mul(mk(Td[j][i]), ell[j])); Tl[i] = s; dTh = uadd(dTh, umul(amax(s), sig)); }
  double Thmin = Th0.lo - dTh; if (!(Thmin > 1e-300)) return;
  I gI[4]; for (int i = 0; i < 4; i++) gI[i] = mk(g[i]);
  I kc = sub(add(mk(1.0), qf((I (*)[4])B->Ec, gI, gI)), dotI((I *)B->epsc, gI)); I kk[10];
  for (int k = 0; k < 10; k++) kk[k] = sub(qfd(EK[k], gI, gI), dotd(EPSK[k], gI));
  V->Ac = mul(Th0, kc); for (int k = 0; k < 10; k++) V->Ak[k] = mul(Th0, kk[k]);
  for (int i = 0; i < 3; i++) { I v = mul(kc, Tl[i]); V->bc[i] = sgn > 0 ? v : neg(v); }
  double sk = 0; for (int k = 0; k < 10; k++) sk = uadd(sk, umul(amax(kk[k]), B->h[k]));
  double ex = umul(dTh, sk);
  // R = W + 2 g ell', W = I + Pi_Z L4 - 2 Pi_S L4 ; |R d| over the patch -> tiny extra terms
  int inZ[4] = {0,0,0,0}, inS[4] = {0,0,0,0}; for (int q = 0; q < nz; q++) inZ[Z[q]] = 1; for (int q = 0; q < ns; q++) inS[S[q]] = 1;
  I R[4][4]; for (int j = 0; j < 4; j++) for (int i = 0; i < 4; i++) { I w = mk(j == i ? 1.0 : 0.0); if (inZ[j]) w = add(w, mk(L4[j][i])); if (inS[j]) w = sub(w, mk(2 * L4[j][i])); R[j][i] = add(w, mul(mk(2 * g[j]), ell[i])); }
  double rho[4], rs = 0; for (int j = 0; j < 4; j++) { I t = mk(0); for (int i = 0; i < 4; i++) t = add(t, mul(R[j][i], d0[i])); double v = amax(t);
    for (int i = 0; i < 3; i++) { I u = mk(0); for (int l = 0; l < 4; l++) u = add(u, mul(R[j][l], mk(Td[l][i]))); v = uadd(v, umul(amax(u), sig)); } rho[j] = v; rs = uadd(rs, v); }
  // max over s of |eps(s)/2 - E(s) g|_j and max |E(s)_jl|
  double emax = 0, fmx = 0;
  for (int j = 0; j < 4; j++) { I f = dvd(B->epsc[j], mk(2.0)); for (int l = 0; l < 4; l++) f = sub(f, mul(B->Ec[j][l], gI[l])); double fv = amax(f);
    for (int k = 0; k < 10; k++) { double dk = fabs(EPSK[k][j]) / 2; for (int l = 0; l < 4; l++) dk = uadd(dk, umul(fabs(EK[k][j][l]), fabs(g[l]))); fv = uadd(fv, umul(dk, B->h[k])); }
    fmx = fmax(fmx, fv);
    for (int l = 0; l < 4; l++) { double ev = amax(B->Ec[j][l]); for (int k = 0; k < 10; k++) ev = uadd(ev, umul(fabs(EK[k][j][l]), B->h[k])); emax = fmax(emax, ev); } }
  ex = uadd(ex, umul(rs, fmx)); ex = uadd(ex, nextafter(umul(umul(rs, rs), emax) / (4 * Thmin), INFINITY));
  V->extra = ex; V->ok = 1;
}
// combine two side candidates into a rigorous upper bound of Phi over the patch x box
static double DBG[8];
static double LIPNORM = -1;   // if >= 0: upper bound of max over the vertices of ||T delta||_E(s_v) on the patch
static double combine(const Box *B, const Cand *P, const Cand *M, const I *TV, double sig) {
  I nc = qf((I (*)[4])B->Ec, TV, TV); I nk[10]; double dn = 0;
  for (int k = 0; k < 10; k++) { nk[k] = qfd(EK[k], TV, TV); dn = uadd(dn, umul(amax(nk[k]), B->h[k])); }
  double nmin = nextafter(nc.lo - dn, -INFINITY), nmax = uadd(nc.hi, dn);
  if (!(nmin > 0)) return INFINITY;
  I rn = isq(nc);
  double tot = add(sub(add(P->Ac, M->Ac), rn), mk(0)).hi; DBG[0] = tot;
  for (int k = 0; k < 10; k++) { I v = sub(add(P->Ak[k], M->Ak[k]), dvd(nk[k], mul(mk(2.0), rn))); tot = uadd(tot, umul(amax(v), B->h[k])); }
  tot = uadd(tot, nextafter(umul(dn, dn) / (8 * nextafter(nmin * sqrt(nmin) * (1 - 1e-15), -INFINITY)), INFINITY));
  tot = uadd(tot, P->extra); tot = uadd(tot, M->extra); DBG[1] = tot - DBG[0];
  if (sig == 0) return tot;
  double t1 = tot;
  // linear term: beta_i = max |b_i(s) - g_i(s)|
  I rlo = isq(mk(nmin)), rhi = isq(mk(nmax));
  for (int i = 0; i < 3; i++) {
    I uc = mk(0); for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) uc = add(uc, mul(mk(Td[j][i]), mul(B->Ec[j][l], TV[l])));
    double du = 0; for (int k = 0; k < 10; k++) { I t = mk(0); for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) if (EK[k][j][l] != 0) t = add(t, mul(mk(Td[j][i] * EK[k][j][l]), TV[l])); du = uadd(du, umul(amax(t), B->h[k])); }
    I ui = {nextafter(uc.lo - du, -INFINITY), uadd(uc.hi, du)};
    I g1 = dvd(ui, mk(rlo.lo)), g2 = dvd(ui, mk(rhi.hi)); I gi = {fmin(g1.lo, g2.lo), fmax(g1.hi, g2.hi)};
    I bc = add(P->bc[i], M->bc[i]); double db = 0; for (int k = 0; k < 10; k++) db = uadd(db, umul(amax(add(P->bk[k][i], M->bk[k][i])), B->h[k]));
    I bi = {nextafter(bc.lo - db, -INFINITY), uadd(bc.hi, db)};
    I df = sub(bi, gi); tot = uadd(tot, umul(amax(df), sig));
  }
  DBG[2] = tot - t1; t1 = tot;
  // quadratic term
  double cq = 0; for (int i = 0; i < 3; i++) for (int m = 0; m < 3; m++) { cq = uadd(cq, amax(add(P->Cc[i][m], M->Cc[i][m])));
    for (int k = 0; k < 10; k++) cq = uadd(cq, umul(amax(add(P->Ck[k][i][m], M->Ck[k][i][m])), B->h[k])); }
  tot = uadd(tot, umul(cq, umul(sig, sig)));
  DBG[3] = tot - t1; t1 = tot;
  double lip = P->lip + M->lip;
  if (lip > 0 && LIPNORM >= 0) { tot = uadd(tot, umul(nextafter(lip * (1 + 1e-15), INFINITY), LIPNORM)); }
  else if (lip > 0) {
    double nd = 0; for (int i = 0; i < 3; i++) for (int m = 0; m < 3; m++) { I t = mk(0); for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) t = add(t, mul(mk(Td[j][i]), mul(B->Ec[j][l], mk(Td[l][m]))));
      double v = amax(t); for (int k = 0; k < 10; k++) { I u = mk(0); for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) if (EK[k][j][l] != 0) u = add(u, mk(Td[j][i] * EK[k][j][l] * Td[l][m])); v = uadd(v, umul(amax(u), B->h[k])); }
      nd = uadd(nd, v); }
    double ndq = nextafter(sqrt(nd), INFINITY);
    tot = uadd(tot, umul(nextafter(lip * (1 + 1e-15), INFINITY), umul(sig, ndq)));
  }
  DBG[4] = tot - t1;
  return tot;
}
typedef struct { double v[4], s; int ax; } Patch;
static long SZ[12];
static double ABORT = 0.05;
static long nkind[4][4];
// ---------------- test mode (not part of the certificate): primal Phi at random (delta, s) must not exceed the bound
static int TESTK = 0; static double TESTMAX = -INFINITY; static long TESTN = 0;
static unsigned long long rng_state = 88172645463325252ULL;
static double urand(void) { rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17; return (rng_state >> 11) * (1.0 / 9007199254740992.0); }
static void test_patch(const Box *B, const Patch *p, double bound) {
  for (int t = 0; t < TESTK; t++) {
    double s[10]; for (int k = 0; k < 10; k++) { double u = urand(); u = (u < 0.25) ? -1 : (u > 0.75 ? 1 : 2 * urand() - 1); s[k] = B->sc[k] + u * B->h[k]; }
    double E[4][4]; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { E[i][j] = (i == j) ? 1.0 : 0.5; for (int k = 0; k < 10; k++) E[i][j] += EK[k][i][j] * s[k]; }
    double M[4][4]; if (!inv4(E, M)) continue;
    double eps[4], lam[4], r = 0; for (int i = 0; i < 4; i++) eps[i] = E[i][i];
    for (int i = 0; i < 4; i++) { lam[i] = 0; for (int j = 0; j < 4; j++) lam[i] += M[i][j] * eps[j] / 2; r += lam[i] * eps[i] / 2; }
    double l1 = 1 - lam[0] - lam[1] - lam[2] - lam[3]; if (lam[0] <= 0 || lam[1] <= 0 || lam[2] <= 0 || lam[3] <= 0 || l1 <= 0) continue;
    double v[4]; for (int i = 0; i < 4; i++) v[i] = p->v[i]; for (int i = 0; i < 4; i++) if (i != p->ax) { double u = urand(); u = (u < 0.25) ? -1 : (u > 0.75 ? 1 : 2 * urand() - 1); v[i] += u * p->s; }
    double d[4], md[4]; for (int i = 0; i < 4; i++) { d[i] = 0; for (int j = 0; j < 4; j++) d[i] += B->T[i][j] * v[j]; md[i] = -d[i]; }
    double a1[4], n1[4], t1[4], s1[4], a2[4], n2[4], t2[4], s2[4];
    support(M, lam, r, d, a1, n1, t1, s1); support(M, lam, r, md, a2, n2, t2, s2);
    double h1 = 0, h2 = 0, nn = 0; for (int i = 0; i < 4; i++) { h1 += d[i] * a1[i]; h2 += md[i] * a2[i]; for (int j = 0; j < 4; j++) nn += d[i] * E[i][j] * d[j]; }
    double phi = h1 + h2 - sqrt(nn);
    if (phi - bound > TESTMAX) TESTMAX = phi - bound; TESTN++;
  }
}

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
static double LASTB0, LASTC0;
#define NV 11
static Box BV[NV]; static double BVS[NV]; static double R0G;
static double lipnorm_patch(double sig) {   // max_v sig*sqrt(sum |Td' E(s_v) Td|) (upper bound)
  double best = 0;
  for (int v = 0; v < NV; v++) { const Box *B = &BV[v]; double nd = 0;
    for (int i = 0; i < 3; i++) for (int m = 0; m < 3; m++) { I t = mk(0); for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) t = add(t, mul(mk(Td[j][i]), mul(B->Ec[j][l], mk(Td[l][m])))); nd = uadd(nd, amax(t)); }
    double v2 = umul(sig, nextafter(sqrt(nd), INFINITY)); if (v2 > best) best = v2; }
  return best;
}
static int KREF = 2;
static double patch_bound_multi(const Patch *p, int *kp, int *km, int *kref) {
  int free_[3], t = 0; for (int i = 0; i < 4; i++) if (i != p->ax) free_[t++] = i;
  for (int j = 0; j < 4; j++) for (int i = 0; i < 3; i++) Td[j][i] = BV[0].T[j][free_[i]];
  I c0[4]; double c0d[4]; for (int j = 0; j < 4; j++) { I s = mk(0); double sd = 0; for (int i = 0; i < 4; i++) { s = add(s, mul(mk(BV[0].T[j][i]), mk(p->v[i]))); sd += BV[0].T[j][i] * p->v[i]; } c0[j] = s; c0d[j] = sd; }
  double mc[4]; for (int j = 0; j < 4; j++) mc[j] = -c0d[j];
  static double ap[NV][4], nup[NV][4], thp[NV][4], slp[NV][4], am[NV][4], num[NV][4], thm[NV][4], slm[NV][4]; double phi[NV];
  for (int v = 0; v < NV; v++) { const Box *B = &BV[v];
    support(B->Md, B->lamd, B->rd, c0d, ap[v], nup[v], thp[v], slp[v]); support(B->Md, B->lamd, B->rd, mc, am[v], num[v], thm[v], slm[v]);
    double h1 = 0, h2 = 0, nn = 0; for (int i = 0; i < 4; i++) { h1 += c0d[i] * ap[v][i]; h2 += mc[i] * am[v][i]; for (int j = 0; j < 4; j++) nn += c0d[i] * B->Ed[i][j] * c0d[j]; }
    phi[v] = h1 + h2 - sqrt(nn); }
  int ord[NV]; for (int v = 0; v < NV; v++) ord[v] = v;
  for (int a = 0; a < NV; a++) for (int b = a + 1; b < NV; b++) if (phi[ord[b]] > phi[ord[a]]) { int tt = ord[a]; ord[a] = ord[b]; ord[b] = tt; }
  LIPNORM = lipnorm_patch(p->s);
  double best = INFINITY; *kp = *km = -1; *kref = -1;
  static Cand Cp[NV][3], Cm[NV][3];
  // reference configurations for the multiplier rule: mixtures s_ref = sum_v w_v s_v, starting at the most critical
  // vertex; if the best rule still fails at some vertex, move weight toward that vertex (fictitious play).  The minimax
  // over shared multipliers equals max_w [H(s_w) - sum_v w_v N_v], attained by multipliers optimal at a mixture s_w.
  double w[NV]; for (int v = 0; v < NV; v++) w[v] = 0; w[ord[0]] = 1;
  for (int it = 0; it < KREF; it++) {
    double sref[10]; for (int k = 0; k < 10; k++) sref[k] = 0;
    for (int v = 1; v < NV; v++) sref[v - 1] += w[v] * BVS[v];
    Box Bref; if (!setup_box(&Bref, sref, sref, R0G)) break;
    double ar[4], nr[4], tr[4], sr[4], am2[4], nm2[4], tm2[4], sm2[4];
    support(Bref.Md, Bref.lamd, Bref.rd, c0d, ar, nr, tr, sr); support(Bref.Md, Bref.lamd, Bref.rd, mc, am2, nm2, tm2, sm2);
    for (int v = 0; v < NV; v++) {
      cand_Q(&BV[v], 1, c0, p->s, nr, tr, ar, &Cp[v][0], &Cp[v][1]); cand_V(&BV[v], &Bref, 1, c0, p->s, ar, sr, &Cp[v][2]);
      cand_Q(&BV[v], -1, c0, p->s, nm2, tm2, am2, &Cm[v][0], &Cm[v][1]); cand_V(&BV[v], &Bref, -1, c0, p->s, am2, sm2, &Cm[v][2]); }
    double itbest = INFINITY; int vbad = -1;
    for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) {
      double worst = -INFINITY; int ok = 1, vw = -1;
      for (int v = 0; v < NV; v++) { if (!Cp[v][x].ok || !Cm[v][y].ok) { ok = 0; break; }
        double b = combine(&BV[v], &Cp[v][x], &Cm[v][y], c0, p->s); if (b > worst) { worst = b; vw = v; } }
      if (ok && worst < itbest) { itbest = worst; vbad = vw; }
      if (ok && worst < best) { best = worst; *kp = x; *km = y; *kref = it < 7 ? it : 7; } }
    if (best < -1e-12 || vbad < 0) break;
    double gam = 1.0 / (it + 2); for (int v = 0; v < NV; v++) w[v] *= (1 - gam); w[vbad] += gam;
  }
  LIPNORM = -1;
  return best;
}
int main(void) {
  init_ek();
  double r0, dmax, minsig; long maxpatch; int verbose;
  if (scanf("%lf %lf %lf %ld %d %d", &r0, &dmax, &minsig, &maxpatch, &verbose, &KREF) != 6) return 1;
  { const char *ab = getenv("P7ABORT"); if (ab) ABORT = atof(ab); else ABORT = 0; }
  // vertices of Delta: s = 0 and s = dmax e_k (dmax given as a double >= (2 - 5 r0)/(3 r0 - 1), checked by the caller)
  double sb[10]; for (int k = 0; k < 10; k++) sb[k] = dmax / 11;
  Box Bc; if (!setup_box(&Bc, sb, sb, r0)) { printf("setup failed (barycentre)\n"); return 1; }
  R0G = r0;
  for (int v = 0; v < NV; v++) { double s[10]; for (int k = 0; k < 10; k++) s[k] = 0; if (v > 0) s[v - 1] = dmax; BVS[v] = dmax;
    if (!setup_box(&BV[v], s, s, r0)) { printf("setup failed (vertex %d)\n", v); return 1; }
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) BV[v].T[i][j] = Bc.T[i][j];
    for (int k = 0; k < 10; k++) if (BV[v].h[k] != 0) { BV[v].h[k] = 0; }
    // rigour: E(s_v) positive definite (interval Cholesky of E(s_v) - 1e-6 I), so E(s) > 0 on Delta (convex combinations)
    { I A[4][4], Lc[4][4]; int okc = 1; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) A[i][j] = (i == j) ? sub(BV[v].Ec[i][j], mk(1e-6)) : BV[v].Ec[i][j];
      for (int j = 0; j < 4 && okc; j++) { I s2 = A[j][j]; for (int k = 0; k < j; k++) s2 = sub(s2, mul(Lc[j][k], Lc[j][k])); if (s2.lo <= 0) { okc = 0; break; } Lc[j][j] = isq(s2);
        for (int i = j + 1; i < 4; i++) { I t2 = A[i][j]; for (int k = 0; k < j; k++) t2 = sub(t2, mul(Lc[i][k], Lc[j][k])); Lc[i][j] = dvd(t2, Lc[j][j]); } }
      if (!okc) { printf("vertex %d: E not certified positive definite\n", v); return 1; } } }
  // the common T is invertible: checked in setup_box(&Bc) (||L'T - I||_F < 1/2 for the barycentre's Cholesky factor)
  memset(nkind, 0, sizeof nkind);
  long cap = 4096, top = 0, n = 0; Patch *st = malloc(sizeof(Patch) * cap); double worst = -INFINITY; int ok = 1; long nref[8]; memset(nref, 0, sizeof nref);
  for (int ax = 0; ax < 4; ax++) for (int sg = -1; sg <= 1; sg += 2) for (int a = 0; a < 8; a++) { Patch P; int tt = 0;
    for (int d = 0; d < 4; d++) { if (d == ax) P.v[d] = sg; else { P.v[d] = ((a >> tt) & 1) ? 0.5 : -0.5; tt++; } } P.s = 0.5; P.ax = ax; st[top++] = P; }
  while (top > 0) {
    Patch P = st[--top]; n++; if (n > maxpatch) { ok = 0; break; }
    int kp, km, kr; double b = patch_bound_multi(&P, &kp, &km, &kr);
    if (b < -1e-12) { if (b > worst) worst = b; nkind[kp + 1][km + 1]++; nref[kr]++; { int q = (int)round(-log2(P.s)); if (q >= 0 && q < 12) SZ[q]++; } continue; }
    if (P.s <= minsig) { ok = 0; worst = b; if (verbose) printf("  fail patch v %.6f %.6f %.6f %.6f ax %d s %g bound %.6g\n", P.v[0], P.v[1], P.v[2], P.v[3], P.ax, P.s, b); break; }
    if (top + 8 >= cap) { cap *= 2; st = realloc(st, sizeof(Patch) * cap); }
    double h2 = P.s / 2; for (int a = 0; a < 8; a++) { Patch C = P; C.s = h2; int tt = 0;
      for (int d = 0; d < 4; d++) if (d != P.ax) { C.v[d] = P.v[d] + (((a >> tt) & 1) ? h2 : -h2); tt++; } st[top++] = C; }
  }
  free(st);
  printf("vertices r0 %.10g dmax %.17g ok %d patches %ld worst %.9g\n", r0, dmax, ok, n, worst);
  printf("  kinds QQ %ld QL %ld QV %ld LQ %ld LL %ld LV %ld VQ %ld VL %ld VV %ld\n", nkind[1][1], nkind[1][2], nkind[1][3], nkind[2][1], nkind[2][2], nkind[2][3], nkind[3][1], nkind[3][2], nkind[3][3]);
  printf("  sizes:"); for (int q = 0; q < 12; q++) printf(" %ld", SZ[q]); printf("\n  mixture iterations used:"); for (int v = 0; v < 8; v++) printf(" %ld", nref[v]); printf("\n");
  return ok ? 0 : 2;
}
