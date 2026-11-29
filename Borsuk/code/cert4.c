// cert4.c — rigorous bounds for max distance between two convex bodies given by balls and halfspaces (Borsuk/P16 leaves).
// Bodies: nb balls |x - c|^2 <= r2 and nh halfspaces a.x <= b (exact doubles).  For a unit direction u,
// h_K(u) <= g(u) = |u + 2 sum lam c - sum mu a|^2 / (4 L) + sum lam (r2 - |c|^2) + sum mu b  (weak duality, any lam, mu >= 0, L = sum lam > 0).
// Multipliers: log-barrier interior point at the box centre u0; the multipliers of the active halfspaces vary linearly,
// mu(u) = mu0 + M (u - u0) (M = pseudo-inverse of the active normals), which makes the bound exact at polyhedral vertices.
// Over a patch of directions u = v/|v| (v in a box on a cube face, |u - u0| <= t) g is bounded by linear functions C + <u,z>
// (two Taylor expansions, A and B) and by a Lipschitz bound; all final evaluations use outward-rounded interval arithmetic.
// Input: nK bodies ("nb nh", nb lines "c0 c1 c2 c3 r2", nh lines "a0 a1 a2 a3 b"), then nQ queries:
//   D i j target Rmax maxb : certify max_{x in K_i, y in K_j} |x - y| < target (Rmax >= max |x| over both); prints "ok worst nboxes"
//   S i u0 u1 u2 u3        : certified upper bound of h_{K_i}(u)
//   E i                    : prints "empty interior" (empty = 1 iff K_i certified empty)
//   C i                    : heuristic centre (bounding-box midpoint) of K_i
//   M i j tol Rmax maxb    : branch and bound: prints "ok UB LB nboxes", UB certified >= max distance, UB <= LB + tol
//   Z i j target Rmax maxb smin maxbad : as D, but reports the boxes (v s ax bound) with bound >= target at size <= smin
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NBMAX 128
#define NHMAX 320
typedef struct { int nb, nh; double c[NBMAX][4], r2[NBMAX], a[NHMAX][4], b[NHMAX]; double x0[4]; int haveint, point, empty; } Body;
typedef struct { double lo, hi; } I;
static I mk(double x) { I r = {x, x}; return r; }
static I wid(double lo, double hi) { I r = {nextafter(lo, -INFINITY), nextafter(hi, INFINITY)}; return r; }
static I add(I a, I b) { return wid(a.lo + b.lo, a.hi + b.hi); }
static I sub(I a, I b) { return wid(a.lo - b.hi, a.hi - b.lo); }
static I mul(I a, I b) { double p[4] = {a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi}; double lo = p[0], hi = p[0];
  for (int k = 1; k < 4; k++) { if (p[k] < lo) lo = p[k]; if (p[k] > hi) hi = p[k]; } return wid(lo, hi); }
static I divp(I a, I b) { double p[4] = {a.lo/b.lo, a.lo/b.hi, a.hi/b.lo, a.hi/b.hi}; double lo = p[0], hi = p[0];
  for (int k = 1; k < 4; k++) { if (p[k] < lo) lo = p[k]; if (p[k] > hi) hi = p[k]; } return wid(lo, hi); }
static I isqrt(I a) { double lo = a.lo > 0 ? nextafter(sqrt(a.lo), -INFINITY) : 0, hi = nextafter(sqrt(a.hi > 0 ? a.hi : 0), INFINITY); I r = {lo, hi}; return r; }
static double absmax(I a) { return fmax(fabs(a.lo), fabs(a.hi)); }
static Body *Bs;
static double slackb(const Body *K, int k, const double *x) { double s = K->r2[k]; for (int d = 0; d < 4; d++) { double t = x[d] - K->c[k][d]; s -= t * t; } return s; }
static double slackh(const Body *K, int j, const double *x) { double s = K->b[j]; for (int d = 0; d < 4; d++) s -= K->a[j][d] * x[d]; return s; }
static int interior_ok(const Body *K, const double *x) { for (int k = 0; k < K->nb; k++) if (slackb(K, k, x) <= 0) return 0; for (int j = 0; j < K->nh; j++) if (slackh(K, j, x) <= 0) return 0; return 1; }
static int solven(int n, double A[5][5], double *b, double *x) {
  double M[5][6]; for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) M[i][j] = A[i][j]; M[i][n] = b[i]; }
  for (int c = 0; c < n; c++) { int p = c; for (int r = c + 1; r < n; r++) if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
    if (fabs(M[p][c]) < 1e-300) return 0; if (p != c) for (int j = 0; j <= n; j++) { double t = M[c][j]; M[c][j] = M[p][j]; M[p][j] = t; }
    for (int r = 0; r < n; r++) if (r != c) { double f = M[r][c] / M[c][c]; for (int j = c; j <= n; j++) M[r][j] -= f * M[c][j]; } }
  for (int i = 0; i < n; i++) x[i] = M[i][n] / M[i][i]; return 1;
}
// rigorous parts with fixed multipliers: L, w = 2 sum lam c - sum mu a, s = sum lam (r2 - |c|^2) + sum mu b
static int parts(const Body *K, const double *lam, const double *mu, I *L, I *w, I *s) {
  *L = mk(0); *s = mk(0); for (int d = 0; d < 4; d++) w[d] = mk(0);
  for (int k = 0; k < K->nb; k++) { I lk = mk(lam[k]); *L = add(*L, lk); I cc = mk(0);
    for (int d = 0; d < 4; d++) { I cd = mk(K->c[k][d]); w[d] = add(w[d], mul(mk(2.0 * lam[k]), cd)); cc = add(cc, mul(cd, cd)); }
    *s = sub(*s, mul(lk, sub(cc, mk(K->r2[k])))); }
  for (int j = 0; j < K->nh; j++) { I mj = mk(mu[j]); for (int d = 0; d < 4; d++) w[d] = sub(w[d], mul(mj, mk(K->a[j][d]))); *s = add(*s, mul(mj, mk(K->b[j]))); }
  return L->lo > 1e-300;
}
// phase 1: minimise t s.t. s_i(x) + t > 0.  1 = interior point found, -1 = certified empty, 0 = unknown
static int phase1(Body *K) {
  int m = K->nb + K->nh; double z[5] = {0, 0, 0, 0, 0}, mins = INFINITY;
  for (int k = 0; k < K->nb; k++) { double s = slackb(K, k, z); if (s < mins) mins = s; }
  for (int j = 0; j < K->nh; j++) { double s = slackh(K, j, z); if (s < mins) mins = s; }
  if (mins > 0) { memcpy(K->x0, z, 4 * sizeof(double)); K->haveint = 1; return 1; }
  z[4] = -mins + 1.0; double T = 1.0;
  for (int outer = 0; outer < 40; outer++) {
    for (int it = 0; it < 80; it++) {
      double g[5] = {0, 0, 0, 0, T}, H[5][5]; memset(H, 0, sizeof H);
      for (int i = 0; i < m; i++) {
        double gr[5], sp; if (i < K->nb) { sp = slackb(K, i, z) + z[4]; for (int d = 0; d < 4; d++) gr[d] = -2 * (z[d] - K->c[i][d]); }
        else { int j = i - K->nb; sp = slackh(K, j, z) + z[4]; for (int d = 0; d < 4; d++) gr[d] = -K->a[j][d]; }
        gr[4] = 1; if (sp <= 0) return 0;
        for (int d = 0; d < 5; d++) { g[d] -= gr[d] / sp; for (int e = 0; e < 5; e++) H[d][e] += gr[d] * gr[e] / (sp * sp); }
        if (i < K->nb) for (int d = 0; d < 4; d++) H[d][d] += 2 / sp;
      }
      double dz[5], mg[5]; for (int d = 0; d < 5; d++) mg[d] = -g[d]; if (!solven(5, H, mg, dz)) break;
      double dec = 0; for (int d = 0; d < 5; d++) dec -= g[d] * dz[d]; if (dec < 1e-14) break;
      double st = dec > 0.25 ? 1.0 / (1.0 + sqrt(dec)) : 1.0, zn[5];
      for (int ls = 0; ls < 60; ls++) { for (int d = 0; d < 5; d++) zn[d] = z[d] + st * dz[d]; int ok = 1;
        for (int k = 0; k < K->nb && ok; k++) if (slackb(K, k, zn) + zn[4] <= 0) ok = 0;
        for (int j = 0; j < K->nh && ok; j++) if (slackh(K, j, zn) + zn[4] <= 0) ok = 0;
        if (ok) break; st *= 0.5; }
      memcpy(z, zn, sizeof z);
      if (z[4] < 0 && interior_ok(K, z)) { memcpy(K->x0, z, 4 * sizeof(double)); K->haveint = 1; return 1; }
    }
    if (T > 1e12) break; T *= 10;
  }
  double lam[NBMAX], mu[NHMAX];
  for (int k = 0; k < K->nb; k++) lam[k] = 1.0 / (T * (slackb(K, k, z) + z[4]));
  for (int j = 0; j < K->nh; j++) mu[j] = 1.0 / (T * (slackh(K, j, z) + z[4]));
  I L, w[4], sv; if (!parts(K, lam, mu, &L, w, &sv)) return 0;
  I g = mk(0); for (int d = 0; d < 4; d++) g = add(g, mul(w[d], w[d]));
  I G = add(divp(g, mul(mk(4.0), L)), sv); return G.hi < 0 ? -1 : 0;     // max_x sum lam s(x) < 0 => empty
}
// barrier solve of max <u,x> over K; multipliers lam = 1/(t s); returns the final point in xo
static double TMAXF = 1e10;
static int barrier(const Body *K, const double *u, double *lam, double *mu, double *xo) {
  double x[4]; memcpy(x, K->x0, sizeof x); int m = K->nb + K->nh; double t = 1.0, tg = -1, xg[4];
  for (;;) {
    int conv = 0;
    for (int it = 0; it < 60; it++) {
      double g[5], H[5][5]; for (int d = 0; d < 4; d++) { g[d] = t * u[d]; for (int e = 0; e < 4; e++) H[d][e] = 0; }
      for (int k = 0; k < K->nb; k++) { double s = slackb(K, k, x), v[4]; for (int d = 0; d < 4; d++) v[d] = x[d] - K->c[k][d];
        for (int d = 0; d < 4; d++) { g[d] -= 2 * v[d] / s; for (int e = 0; e < 4; e++) H[d][e] += 4 * v[d] * v[e] / (s * s); H[d][d] += 2 / s; } }
      for (int j = 0; j < K->nh; j++) { double s = slackh(K, j, x); for (int d = 0; d < 4; d++) { g[d] -= K->a[j][d] / s; for (int e = 0; e < 4; e++) H[d][e] += K->a[j][d] * K->a[j][e] / (s * s); } }
      double dx[5]; if (!solven(4, H, g, dx)) break;
      double dec = 0; for (int d = 0; d < 4; d++) dec += g[d] * dx[d]; if (dec < 1e-12) { conv = 1; break; }
      double st = dec > 0.25 ? 1.0 / (1.0 + sqrt(dec)) : 1.0, xn[4];
      for (int ls = 0; ls < 60; ls++) { for (int d = 0; d < 4; d++) xn[d] = x[d] + st * dx[d]; if (interior_ok(K, xn)) break; st *= 0.5; }
      if (!interior_ok(K, xn)) break; memcpy(x, xn, sizeof x);
      if (dec < 1e-6 && st == 1.0) { conv = 1; break; }
    }
    if (!conv) break;
    tg = t; memcpy(xg, x, sizeof xg);
    if (t > TMAXF * m) break; t *= 10;
  }
  if (tg < 0) return 0;
  for (int k = 0; k < K->nb; k++) lam[k] = 1.0 / (tg * slackb(K, k, xg));
  for (int j = 0; j < K->nh; j++) mu[j] = 1.0 / (tg * slackh(K, j, xg));
  // stationarity residual r = u - 2 sum lam (x - c) - sum mu a; if |r|^2/(4L) is not negligible, add delta to the smallest ball
  { double r[4], L = 0; for (int d = 0; d < 4; d++) r[d] = u[d];
    for (int k = 0; k < K->nb; k++) { L += lam[k]; for (int d = 0; d < 4; d++) r[d] -= 2 * lam[k] * (xg[d] - K->c[k][d]); }
    for (int j = 0; j < K->nh; j++) for (int d = 0; d < 4; d++) r[d] -= mu[j] * K->a[j][d];
    double rr = sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2] + r[3]*r[3]);
    if (rr * rr / (4 * L) > 1e-12) { int kb = 0; for (int k = 1; k < K->nb; k++) if (K->r2[k] < K->r2[kb]) kb = k; double dl = rr / (2 * sqrt(K->r2[kb])); if (dl > L) lam[kb] += dl; } }
  memcpy(xo, xg, sizeof xg); return 1;
}
// interval Cholesky check that S + eps I is positive definite
static int pd_check(I S[4][4], double eps) {
  I A[4][4]; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) A[i][j] = S[i][j]; for (int i = 0; i < 4; i++) A[i][i] = add(A[i][i], mk(eps));
  I Lm[4][4]; for (int j = 0; j < 4; j++) { I s = A[j][j]; for (int k = 0; k < j; k++) s = sub(s, mul(Lm[j][k], Lm[j][k]));
    if (s.lo <= 0) return 0; Lm[j][j] = isqrt(s);
    for (int i = j + 1; i < 4; i++) { I t = A[i][j]; for (int k = 0; k < j; k++) t = sub(t, mul(Lm[i][k], Lm[j][k])); Lm[i][j] = divp(t, Lm[j][j]); } }
  return 1;
}
// linear bounds h_K(u) <= C[q] + <u, z[q]> for unit u with |u - u0| <= t (q = 0, 1: expansions A, B); returns number of bounds
static double PRIMAL;   // <u0, x_t> of the last linbounds call (x_t interior point: a lower bound of h_K(u0) up to rounding)
static int linbounds(const Body *K, const double *u0, double t, I *C, I z[][4]) {
  if (K->point) { C[0] = mk(0); for (int d = 0; d < 4; d++) z[0][d] = mk(K->c[0][d]); PRIMAL = 0; for (int d = 0; d < 4; d++) PRIMAL += u0[d] * K->c[0][d]; return 1; }
  double lam[NBMAX], mu[NHMAX], xs[4]; if (!barrier(K, u0, lam, mu, xs)) return 0;
  PRIMAL = 0; for (int d = 0; d < 4; d++) PRIMAL += u0[d] * xs[d];
  // active halfspaces: largest multipliers with small slack, linearly independent, at most 4, mu0_j - |M_j| t >= 0
  int act[4], k = 0; int used[NHMAX]; memset(used, 0, sizeof used);
  double Mr[4][4];
  for (;;) {
    int best = -1; double bv = 0;
    for (int j = 0; j < K->nh; j++) if (!used[j]) { double nn = 0; for (int d = 0; d < 4; d++) nn += K->a[j][d] * K->a[j][d]; double v = mu[j] * sqrt(nn); if (v > bv) { bv = v; best = j; } }
    if (best < 0 || bv < 1e-9 || k == 4) break;
    used[best] = 1; act[k] = best; int kk = k + 1;
    // Gram matrix and pseudo-inverse rows
    double Gm[5][5], ok = 1, Mt[4][4];
    for (int i = 0; i < kk; i++) for (int j = 0; j < kk; j++) { double s = 0; for (int d = 0; d < 4; d++) s += K->a[act[i]][d] * K->a[act[j]][d]; Gm[i][j] = s; }
    for (int d = 0; d < 4 && ok; d++) { double rhs[5], sol[5]; for (int i = 0; i < kk; i++) rhs[i] = K->a[act[i]][d]; if (!solven(kk, Gm, rhs, sol)) ok = 0; else for (int i = 0; i < kk; i++) Mt[i][d] = sol[i]; }
    if (!ok) continue;   // dependent: skip this one
    double cond = 0; for (int i = 0; i < kk; i++) for (int d = 0; d < 4; d++) cond = fmax(cond, fabs(Mt[i][d]));
    if (cond > 1e6) continue;
    int valid = 1; for (int i = 0; i < kk; i++) { double nm = 0; for (int d = 0; d < 4; d++) nm += Mt[i][d] * Mt[i][d]; if (mu[act[i]] - sqrt(nm) * t * 1.000001 < 0) valid = 0; }
    if (!valid) continue;
    k = kk; memcpy(Mr, Mt, sizeof Mr);
  }
  // rigorous pieces
  I L, w[4], s; if (!parts(K, lam, mu, &L, w, &s)) return 0;
  I N[4][4]; for (int d = 0; d < 4; d++) for (int e = 0; e < 4; e++) { I v = mk(0); for (int i = 0; i < k; i++) v = add(v, mul(mk(K->a[act[i]][d]), mk(Mr[i][e]))); N[d][e] = v; }
  // validity of mu(u) >= 0 (rigorous): mu0 - |M_i| t >= 0
  for (int i = 0; i < k; i++) { I nm = mk(0); for (int d = 0; d < 4; d++) nm = add(nm, mul(mk(Mr[i][d]), mk(Mr[i][d]))); I lowb = sub(mk(mu[act[i]]), mul(isqrt(nm), mk(t))); if (lowb.lo < 0) return 0; }
  I Q[4][4]; for (int d = 0; d < 4; d++) for (int e = 0; e < 4; e++) Q[d][e] = sub(mk(d == e ? 1.0 : 0.0), N[d][e]);
  I r[4]; for (int d = 0; d < 4; d++) { I v = w[d]; for (int e = 0; e < 4; e++) v = add(v, mul(N[d][e], mk(u0[e]))); r[d] = v; }
  I G[4][4], S[4][4]; for (int d = 0; d < 4; d++) for (int e = 0; e < 4; e++) { I g = mk(0), nn = mk(0); for (int f = 0; f < 4; f++) { g = add(g, mul(Q[f][d], Q[f][e])); nn = add(nn, mul(N[f][d], N[f][e])); } G[d][e] = g; S[d][e] = sub(add(N[d][e], N[e][d]), nn); }
  I Mb[4]; for (int d = 0; d < 4; d++) { I v = mk(0); for (int i = 0; i < k; i++) v = add(v, mul(mk(Mr[i][d]), mk(K->b[act[i]]))); Mb[d] = v; }
  I Mbu0 = mk(0); for (int d = 0; d < 4; d++) Mbu0 = add(Mbu0, mul(Mb[d], mk(u0[d])));
  I rr = mk(0); for (int d = 0; d < 4; d++) rr = add(rr, mul(r[d], r[d]));
  I Qr[4]; for (int d = 0; d < 4; d++) { I v = mk(0); for (int f = 0; f < 4; f++) v = add(v, mul(Q[f][d], r[f])); Qr[d] = v; }
  I Gu0[4], Su0[4]; for (int d = 0; d < 4; d++) { I g = mk(0), h = mk(0); for (int e = 0; e < 4; e++) { g = add(g, mul(G[d][e], mk(u0[e]))); h = add(h, mul(S[d][e], mk(u0[e]))); } Gu0[d] = g; Su0[d] = h; }
  I uGu = mk(0), uSu = mk(0); for (int d = 0; d < 4; d++) { uGu = add(uGu, mul(Gu0[d], mk(u0[d]))); uSu = add(uSu, mul(Su0[d], mk(u0[d]))); }
  I t2 = mul(mk(t), mk(t)), four = mk(4.0), two = mk(2.0), base = sub(s, Mbu0);
  int nq = 0;
  // A: u'Gu <= 2<G u0, u> - u0'G u0 + gamma t^2, gamma >= ||G||_F
  { I gf = mk(0); for (int d = 0; d < 4; d++) for (int e = 0; e < 4; e++) gf = add(gf, mul(G[d][e], G[d][e])); I gam = isqrt(gf);
    C[nq] = add(divp(add(add(sub(mk(0), uGu), mul(gam, t2)), rr), mul(four, L)), base);
    for (int d = 0; d < 4; d++) z[nq][d] = add(divp(add(Gu0[d], Qr[d]), mul(two, L)), Mb[d]); nq++; }
  // B: u'Gu = 1 - u'Su <= 1 + u0'S u0 - 2<S u0, u> + eps t^2 (S + eps I > 0)
  { double eps = -1; if (k == 0) eps = 0; else { double cand[3] = {1e-12, 1e-9, 1e-6}; for (int q = 0; q < 3; q++) if (pd_check(S, cand[q])) { eps = cand[q]; break; } }
    if (eps >= 0) {
      C[nq] = add(divp(add(add(add(mk(1.0), uSu), mul(mk(eps), t2)), rr), mul(four, L)), base);
      for (int d = 0; d < 4; d++) z[nq][d] = add(divp(sub(Qr[d], Su0[d]), mul(two, L)), Mb[d]); nq++; } }
  return nq;
}
typedef struct { double v[4], s; int ax; } Box;
static double RMAX = 1.0;
static double capmax(const Box *B, const I *z) {   // max of <u, z> over the cap of directions u = v/|v|, v in box (angular radius tau)
  double v0 = 0, zm[4], zz = 0, rz = 0, dz = 0;
  for (int d = 0; d < 4; d++) { v0 += B->v[d] * B->v[d]; zm[d] = 0.5 * (z[d].lo + z[d].hi); zz += zm[d] * zm[d]; rz += (z[d].hi - z[d].lo) * (z[d].hi - z[d].lo); dz += zm[d] * B->v[d]; }
  v0 = sqrt(v0); zz = sqrt(zz); rz = 0.5 * sqrt(rz) + 1e-15;
  if (zz < 1e-300) return rz;
  double cphi = dz / (v0 * zz); if (cphi > 1) cphi = 1; if (cphi < -1) cphi = -1;
  double phi = acos(cphi) - 1e-9, sr = sqrt(3.0) * B->s / v0, tau = (sr >= 1 ? M_PI : asin(sr)) * (1 + 1e-12) + 1e-9;
  double ang = phi - tau; if (ang < 0) ang = 0;
  return zz * (1 + 1e-12) * cos(ang) + (cos(ang) < 0 ? 0 : 0) + rz + 1e-12;
}
static double patchmax(const Box *B, I C, const I *z) {   // max over u = v/|v|, v in box, of C + <u, z>
  double cm = nextafter(C.hi + capmax(B, z), INFINITY);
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
  double ib = nextafter(C.hi + lin, INFINITY); return ib < cm ? ib : cm;
}
static double hval(const I C, const I *z, const double *u) { I v = C; for (int d = 0; d < 4; d++) v = add(v, mul(z[d], mk(u[d]))); return v.hi; }
// rigorous upper bound of h_K(vec) for an arbitrary (exact) vector vec: weak duality with barrier multipliers at vec
static double dualbound(const Body *K, const double *vec) {
  if (K->point) { I s = mk(0); for (int d = 0; d < 4; d++) s = add(s, mul(mk(vec[d]), mk(K->c[0][d]))); return s.hi; }
  double lam[NBMAX], mu[NHMAX], xs[4]; if (!barrier(K, vec, lam, mu, xs)) return INFINITY;
  I L, w[4], sv; if (!parts(K, lam, mu, &L, w, &sv)) return INFINITY;
  I g = mk(0); for (int d = 0; d < 4; d++) { I t = add(mk(vec[d]), w[d]); g = add(g, mul(t, t)); }
  return add(divp(g, mul(mk(4.0), L)), sv).hi;
}
// convexity bound: w(v) = h_A(v) + h_B(-v) is convex in v, so max over the box is at its 8 corners; then divide by |v|
static double patchmax(const Box *B, I C, const I *z);
static double corner_bound(const Body *A, const Body *Bd, const Box *B) {
  double V[8][4], W[8];
  for (int a = 0; a < 8; a++) {
    double vm[4]; int tt = 0;
    for (int d = 0; d < 4; d++) { if (d == B->ax) V[a][d] = B->v[d]; else { V[a][d] = B->v[d] + (((a >> tt) & 1) ? B->s : -B->s); tt++; } vm[d] = -V[a][d]; }
    W[a] = nextafter(dualbound(A, V[a]) + dualbound(Bd, vm), INFINITY);
    if (!(W[a] < INFINITY)) return INFINITY;
  }
  static const int perm[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  double best = -INFINITY;
  for (int p = 0; p < 6; p++) {
    int idx[4]; idx[0] = 0; int cur = 0; for (int q = 0; q < 3; q++) { cur |= 1 << perm[p][q]; idx[q + 1] = cur; }
    double Am[5][5], rhs[5], zf[5]; for (int i = 0; i < 4; i++) { for (int d = 0; d < 4; d++) Am[i][d] = V[idx[i]][d]; rhs[i] = W[idx[i]]; }
    if (!solven(4, Am, rhs, zf)) return INFINITY;
    I z[4]; for (int d = 0; d < 4; d++) z[d] = mk(zf[d]);
    double E = -INFINITY; for (int i = 0; i < 4; i++) { I e = mk(W[idx[i]]); for (int d = 0; d < 4; d++) e = sub(e, mul(mk(V[idx[i]][d]), z[d])); if (e.hi > E) E = e.hi; }
    // w(v) <= <v,z> + E on the tetrahedron; w(u) = w(v)/|v| <= <u,z> + E/|v|
    I nmin = mk(0), nmax = mk(0);
    for (int d = 0; d < 4; d++) { double vlo = (d == B->ax) ? B->v[d] : B->v[d] - B->s, vhi = (d == B->ax) ? B->v[d] : B->v[d] + B->s;
      double a2 = (vlo <= 0 && vhi >= 0) ? 0 : fmin(vlo*vlo, vhi*vhi), b2 = fmax(vlo*vlo, vhi*vhi); nmin = add(nmin, mk(nextafter(a2, -INFINITY))); nmax = add(nmax, mk(nextafter(b2, INFINITY))); }
    double eterm = E >= 0 ? nextafter(E / nextafter(sqrt(nextafter(nmin.lo, -INFINITY)), -INFINITY), INFINITY) : nextafter(E / nextafter(sqrt(nextafter(nmax.hi, INFINITY)), INFINITY), INFINITY);
    double b = nextafter(patchmax(B, mk(0), z) + eterm, INFINITY); if (b > best) best = b;
  }
  return best;
}
static double CORNER_THR = INFINITY;
static double LASTLB;
static double box_bound_lin(const Body *A, const Body *Bd, Box *B);
static double box_bound(const Body *A, const Body *Bd, Box *B) {
  double b = box_bound_lin(A, Bd, B);
  if (b >= CORNER_THR) { double cb = corner_bound(A, Bd, B); if (cb < b) b = cb; }
  return b;
}
static double box_bound_lin(const Body *A, const Body *Bd, Box *B) {
  double nv = sqrt(B->v[0]*B->v[0] + B->v[1]*B->v[1] + B->v[2]*B->v[2] + B->v[3]*B->v[3]), u0[4], mu0[4];
  for (int d = 0; d < 4; d++) { u0[d] = B->v[d] / nv; mu0[d] = -u0[d]; }
  double t = nextafter(2.0 * sqrt(3.0) * B->s * (1 + 1e-12) + 1e-14, INFINITY);
  I C1[2], z1[2][4], C2[2], z2[2][4]; int n1 = linbounds(A, u0, t, C1, z1); double p1 = PRIMAL; int n2 = linbounds(Bd, mu0, t, C2, z2); double p2 = PRIMAL;
  LASTLB = (n1 && n2) ? p1 + p2 : -1e300;
  if (n1 == 0 || n2 == 0) return INFINITY;
  double best = INFINITY, c1 = INFINITY, c2 = INFINITY;
  for (int p = 0; p < n1; p++) for (int q = 0; q < n2; q++) {
    I C = add(C1[p], C2[q]), z[4]; for (int d = 0; d < 4; d++) z[d] = sub(z1[p][d], z2[q][d]);
    double b = patchmax(B, C, z); if (b < best) best = b; }
  for (int p = 0; p < n1; p++) c1 = fmin(c1, hval(C1[p], z1[p], u0));
  for (int q = 0; q < n2; q++) c2 = fmin(c2, hval(C2[q], z2[q], mu0));
  // Lipschitz: h_A(u) + h_B(-u) <= h_A(u0) + h_B(-u0) + 2 RMAX t   (u0 here is the rounded centre, |u - u0| <= t)
  double lip = nextafter(nextafter(c1 + c2, INFINITY) + nextafter(2.0 * RMAX * t, INFINITY), INFINITY);
  return best < lip ? best : lip;
}
int main(void) {
  int nK; if (scanf("%d", &nK) != 1) return 1; Bs = calloc(nK, sizeof(Body));
  for (int q = 0; q < nK; q++) { Body *K = &Bs[q]; if (scanf("%d %d", &K->nb, &K->nh) != 2) return 1;
    if (K->nb > NBMAX || K->nh > NHMAX || K->nb < 1) { fprintf(stderr, "bad constraint counts\n"); return 2; }
    for (int i = 0; i < K->nb; i++) if (scanf("%lf %lf %lf %lf %lf", &K->c[i][0], &K->c[i][1], &K->c[i][2], &K->c[i][3], &K->r2[i]) != 5) return 1;
    for (int j = 0; j < K->nh; j++) if (scanf("%lf %lf %lf %lf %lf", &K->a[j][0], &K->a[j][1], &K->a[j][2], &K->a[j][3], &K->b[j]) != 5) return 1;
    K->point = (K->nb == 1 && K->nh == 0 && K->r2[0] == 0); K->haveint = 0; K->empty = 0;
    if (!K->point) { int st = phase1(K); if (st < 0) K->empty = 1; } }
  int nQ; if (scanf("%d", &nQ) != 1) return 1;
  for (int q = 0; q < nQ; q++) {
    char typ[4]; if (scanf("%3s", typ) != 1) return 1;
    if (typ[0] == 'C') { int i; if (scanf("%d", &i) != 1) return 1; const Body *K = &Bs[i]; double lo[4], hi[4];
      if (!K->haveint) { printf("nan nan nan nan\n"); fflush(stdout); continue; }
      for (int d = 0; d < 4; d++) { double u[4] = {0, 0, 0, 0}, lam[NBMAX], mu[NHMAX], xs[4]; u[d] = 1; barrier(K, u, lam, mu, xs); hi[d] = xs[d]; u[d] = -1; barrier(K, u, lam, mu, xs); lo[d] = xs[d]; }
      printf("%.17g %.17g %.17g %.17g\n", (lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2, (lo[2] + hi[2]) / 2, (lo[3] + hi[3]) / 2); fflush(stdout); continue; }
    if (typ[0] == 'X') {   // debug: X i u0 u1 u2 u3 t
      int i; double uu[4], tt; if (scanf("%d %lf %lf %lf %lf %lf", &i, &uu[0], &uu[1], &uu[2], &uu[3], &tt) != 6) return 1;
      const Body *K = &Bs[i]; double nn = sqrt(uu[0]*uu[0]+uu[1]*uu[1]+uu[2]*uu[2]+uu[3]*uu[3]); for (int d = 0; d < 4; d++) uu[d] /= nn;
      double lam[NBMAX], mu[NHMAX], xs[4]; int okb = barrier(K, uu, lam, mu, xs);
      printf("barrier ok %d x %.6f %.6f %.6f %.6f primal %.9f\n", okb, xs[0], xs[1], xs[2], xs[3], uu[0]*xs[0]+uu[1]*xs[1]+uu[2]*xs[2]+uu[3]*xs[3]);
      for (int k = 0; k < K->nb; k++) printf(" ball %d lam %.3e slack %.3e\n", k, lam[k], slackb(K, k, xs));
      for (int j = 0; j < K->nh; j++) printf(" half %d mu %.3e slack %.3e\n", j, mu[j], slackh(K, j, xs));
      I C[2], z[2][4]; int nq = linbounds(K, uu, tt, C, z);
      for (int p = 0; p < nq; p++) printf(" bound %d: C [%.6f,%.6f] hval %.9f |z| %.3f\n", p, C[p].lo, C[p].hi, hval(C[p], z[p], uu), sqrt(z[p][0].hi*z[p][0].hi+z[p][1].hi*z[p][1].hi+z[p][2].hi*z[p][2].hi+z[p][3].hi*z[p][3].hi));
      fflush(stdout); continue; }
    if (typ[0] == 'F') {   // F i nfan : then nfan lines "E(20) c(4)"; prints per fan 5 piece diameter lower bounds (alternating support points)
      int i, nf; if (scanf("%d %d", &i, &nf) != 2) return 1; const Body *K0 = &Bs[i];
      for (int f = 0; f < nf; f++) {
        double E[5][4], cc[4]; for (int a = 0; a < 5; a++) for (int d = 0; d < 4; d++) if (scanf("%lf", &E[a][d]) != 1) return 1; for (int d = 0; d < 4; d++) if (scanf("%lf", &cc[d]) != 1) return 1;
        for (int j = 0; j < 5; j++) {
          Body P = *K0; int ok = 1;
          for (int k = 0; k < 5; k++) if (k != j) { if (P.nh >= NHMAX) { ok = 0; break; } double bb = 0; for (int d = 0; d < 4; d++) { P.a[P.nh][d] = E[k][d] - E[j][d]; bb += P.a[P.nh][d] * cc[d]; } P.b[P.nh] = bb; P.nh++; }
          P.point = 0; P.haveint = 0; P.empty = 0; double best = 0, bu[4] = {0, 0, 0, 0};
          if (ok && phase1(&P) == 1) {
            double save = TMAXF; TMAXF = 1e5;
            for (int s0 = 0; s0 < 12; s0++) {
              double u[4] = {0, 0, 0, 0};
              if (s0 < 8) u[s0 / 2] = (s0 % 2) ? -1 : 1; else { unsigned long sd = 1469598103934665603UL * (s0 + 1); double nn = 0; for (int d = 0; d < 4; d++) { sd = sd * 6364136223846793005UL + 1442695040888963407UL; u[d] = ((sd >> 11) * (1.0 / 9007199254740992.0)) - 0.5; nn += u[d] * u[d]; } nn = sqrt(nn); for (int d = 0; d < 4; d++) u[d] /= nn; }
              double wv = 0;
              for (int it = 0; it < 25; it++) {
                double lam[NBMAX], mu[NHMAX], xp[4], xm[4], um[4]; for (int d = 0; d < 4; d++) um[d] = -u[d];
                if (!barrier(&P, u, lam, mu, xp) || !barrier(&P, um, lam, mu, xm)) break;
                double dd[4], nn = 0; for (int d = 0; d < 4; d++) { dd[d] = xp[d] - xm[d]; nn += dd[d] * dd[d]; } nn = sqrt(nn);
                if (nn < 1e-12) break; double nu = 0; for (int d = 0; d < 4; d++) { double v = dd[d] / nn; nu += (v - u[d]) * (v - u[d]); u[d] = v; }
                wv = nn; if (nu < 1e-14) break;
              }
              if (wv > best) { best = wv; memcpy(bu, u, sizeof bu); }
            }
            TMAXF = save;
          }
          printf("%.9f %.6f %.6f %.6f %.6f%s", best, bu[0], bu[1], bu[2], bu[3], j < 4 ? " | " : "\n");
        }
        fflush(stdout);
      }
      continue; }
    if (typ[0] == 'Z') {   // Z i j target Rmax maxb smin maxbad : like D, but boxes still >= target at size <= smin are reported (bad patches)
      int i, j; double target, smin; long maxb, maxbad; if (scanf("%d %d %lf %lf %ld %lf %ld", &i, &j, &target, &RMAX, &maxb, &smin, &maxbad) != 7) return 1;
      const Body *A = &Bs[i], *Bd = &Bs[j]; CORNER_THR = target;
      if (A->empty || Bd->empty) { printf("1 0 -1 0\n"); fflush(stdout); continue; }
      if ((!A->point && !A->haveint) || (!Bd->point && !Bd->haveint)) { printf("0 0 inf 0\n"); fflush(stdout); continue; }
      long cap = 256, bcap = 64, nbad = 0; Box *st = malloc(sizeof(Box) * cap); Box *bad = malloc(sizeof(Box) * bcap); double *bb = malloc(sizeof(double) * bcap);
      long top = 0, n = 0; double worst = -1e300; int ok = 1;
      for (int ax = 0; ax < 4; ax++) for (int sg = -1; sg <= 1; sg += 2) for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int cc = 0; cc < 2; cc++) {
        Box B; int id[3] = {a, b, cc}, tt = 0; for (int d = 0; d < 4; d++) B.v[d] = (d == ax) ? sg : (-0.5 + id[tt++]); B.s = 0.5; B.ax = ax; st[top++] = B; }
      while (top > 0) {
        Box B = st[--top]; n++; if (n > maxb) { ok = 0; break; }
        double bound = box_bound(A, Bd, &B);
        if (bound < target) continue;
        if (B.s <= smin) { if (nbad >= maxbad) { ok = 0; break; } if (nbad == bcap) { bcap *= 2; bad = realloc(bad, sizeof(Box) * bcap); bb = realloc(bb, sizeof(double) * bcap); } bad[nbad] = B; bb[nbad++] = bound; if (bound > worst) worst = bound; continue; }
        if (top + 8 >= cap) { cap *= 2; st = realloc(st, sizeof(Box) * cap); }
        double h2 = B.s / 2; for (int a = 0; a < 8; a++) { Box Cb = B; Cb.s = h2; int tt = 0;
          for (int d = 0; d < 4; d++) if (d != B.ax) { Cb.v[d] = B.v[d] + ((a >> tt) & 1 ? h2 : -h2); tt++; } st[top++] = Cb; }
      }
      printf("%d %ld %.12f %ld\n", ok, nbad, worst, n);
      for (long k = 0; k < nbad; k++) printf("%.17g %.17g %.17g %.17g %.17g %d %.12f\n", bad[k].v[0], bad[k].v[1], bad[k].v[2], bad[k].v[3], bad[k].s, bad[k].ax, bb[k]);
      fflush(stdout); free(st); free(bad); free(bb); continue; }
    if (typ[0] == 'M') { int i, j; double tol; long maxb; if (scanf("%d %d %lf %lf %ld", &i, &j, &tol, &RMAX, &maxb) != 4 + 1) return 1;
      const Body *A = &Bs[i], *Bd = &Bs[j];
      if (A->empty || Bd->empty) { printf("1 -1 -1 0\n"); fflush(stdout); continue; }
      if ((!A->point && !A->haveint) || (!Bd->point && !Bd->haveint)) { printf("0 inf -1 0\n"); fflush(stdout); continue; }
      long cap = 256; Box *st = malloc(sizeof(Box) * cap); long top = 0, n = 0; double worst = -1e300, LB = -1e300; int ok = 1;
      for (int ax = 0; ax < 4; ax++) for (int sg = -1; sg <= 1; sg += 2) for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int cc = 0; cc < 2; cc++) {
        Box B; int id[3] = {a, b, cc}, tt = 0; for (int d = 0; d < 4; d++) B.v[d] = (d == ax) ? sg : (-0.5 + id[tt++]); B.s = 0.5; B.ax = ax; st[top++] = B; }
      while (top > 0) {
        Box B = st[--top]; n++; if (n > maxb) { ok = 0; break; }
        CORNER_THR = LB + tol; double bound = box_bound(A, Bd, &B); if (LASTLB > LB) LB = LASTLB;
        if (bound <= LB + tol) { if (bound > worst) worst = bound; continue; }
        if (B.s < 1.0 / 131072) { ok = 0; worst = bound; break; }
        if (top + 8 >= cap) { cap *= 2; st = realloc(st, sizeof(Box) * cap); }
        double h2 = B.s / 2; for (int a = 0; a < 8; a++) { Box Cb = B; Cb.s = h2; int tt = 0;
          for (int d = 0; d < 4; d++) if (d != B.ax) { Cb.v[d] = B.v[d] + ((a >> tt) & 1 ? h2 : -h2); tt++; } st[top++] = Cb; }
      }
      printf("%d %.12f %.12f %ld\n", ok, worst, LB, n); fflush(stdout); free(st); continue; }
    if (typ[0] == 'E') { int i; if (scanf("%d", &i) != 1) return 1; printf("%d %d\n", Bs[i].empty, Bs[i].haveint); fflush(stdout); continue; }
    if (typ[0] == 'S') { int i; double uu[4]; if (scanf("%d %lf %lf %lf %lf", &i, &uu[0], &uu[1], &uu[2], &uu[3]) != 5) return 1;
      const Body *K = &Bs[i]; double ub = INFINITY;
      if (K->empty) ub = -1e300;
      else if (K->point || K->haveint) { I C[2], z[2][4]; int n = linbounds(K, uu, 0.0, C, z); for (int p = 0; p < n; p++) ub = fmin(ub, hval(C[p], z[p], uu)); }
      printf("%.17g\n", ub); fflush(stdout); continue; }
    int i, j; double target; long maxb; if (scanf("%d %d %lf %lf %ld", &i, &j, &target, &RMAX, &maxb) != 5) return 1;
    const Body *A = &Bs[i], *Bd = &Bs[j]; CORNER_THR = target;
    if (A->empty || Bd->empty) { printf("1 -1 0\n"); fflush(stdout); continue; }
    if ((!A->point && !A->haveint) || (!Bd->point && !Bd->haveint)) { printf("0 inf 0\n"); fflush(stdout); continue; }
    long cap = 256; Box *st = malloc(sizeof(Box) * cap); long top = 0, n = 0; double worst = -1e300; int ok = 1;
    for (int ax = 0; ax < 4; ax++) for (int sg = -1; sg <= 1; sg += 2) for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int c = 0; c < 2; c++) {
      Box B; int id[3] = {a, b, c}, tt = 0; for (int d = 0; d < 4; d++) B.v[d] = (d == ax) ? sg : (-0.5 + id[tt++]); B.s = 0.5; B.ax = ax; st[top++] = B; }
    while (top > 0) {
      Box B = st[--top]; n++; if (n > maxb) { ok = 0; break; }
      double bound = box_bound(A, Bd, &B);
      if (bound < target) { if (bound > worst) worst = bound; continue; }
      if (B.s < 1.0 / 131072) { ok = 0; worst = bound; fprintf(stderr, "stuck at v=(%g,%g,%g,%g) s=%g bound=%g\n", B.v[0], B.v[1], B.v[2], B.v[3], B.s, bound); break; }
      if (top + 8 >= cap) { cap *= 2; st = realloc(st, sizeof(Box) * cap); }
      double h2 = B.s / 2; for (int a = 0; a < 8; a++) { Box Cb = B; Cb.s = h2; int tt = 0;
        for (int d = 0; d < 4; d++) if (d != B.ax) { Cb.v[d] = B.v[d] + ((a >> tt) & 1 ? h2 : -h2); tt++; } st[top++] = Cb; }
    }
    printf("%d %.12f %ld\n", ok, worst, n); fflush(stdout); free(st);
  }
  return 0;
}
