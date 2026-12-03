// t4d_lib.c (agent t4dep): NUMERICAL tools for ball-polyhedra in R^4 (not a certificate).
// Body: nb balls |x - c_k|^2 <= r2_k and nh halfspaces a_j . x <= b_j.
// interior(): phase-1 barrier -> a strictly interior point;  support(): argmax u.x by barrier Newton, with KKT multipliers;
// diam(): double-normal iteration from nstart directions (monotone: width(u_{k+1}) >= |x_k - y_k| >= width(u_k)).
#include <math.h>
#include <string.h>
#include <stdlib.h>
#define MAXM 96
long t4d_cnt[4];
void t4d_counters(long *o) { for (int k = 0; k < 4; k++) { o[k] = t4d_cnt[k]; t4d_cnt[k] = 0; } }
typedef struct { int nb, nh; const double *c, *r2, *A, *b; } Body;
static double slack(const Body *B, int i, const double *x) {
  if (i < B->nb) { const double *c = B->c + 4 * i; double s = B->r2[i]; for (int d = 0; d < 4; d++) { double t = x[d] - c[d]; s -= t * t; } return s; }
  int j = i - B->nb; const double *a = B->A + 4 * j; double s = B->b[j]; for (int d = 0; d < 4; d++) s -= a[d] * x[d]; return s;
}
static void gradf(const Body *B, int i, const double *x, double *g) {  // gradient of f_i = -slack_i
  if (i < B->nb) { const double *c = B->c + 4 * i; for (int d = 0; d < 4; d++) g[d] = 2 * (x[d] - c[d]); }
  else { const double *a = B->A + 4 * (i - B->nb); for (int d = 0; d < 4; d++) g[d] = a[d]; }
}
static int chol_solve(int n, double H[5][5], const double *rhs, double *x) {
  double L[5][5]; memset(L, 0, sizeof L);
  for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
    double s = H[i][j]; for (int k = 0; k < j; k++) s -= L[i][k] * L[j][k];
    if (i == j) { if (!(s > 0)) return 0; L[i][i] = sqrt(s); } else L[i][j] = s / L[j][j]; }
  double y[5]; for (int i = 0; i < n; i++) { double s = rhs[i]; for (int k = 0; k < i; k++) s -= L[i][k] * y[k]; y[i] = s / L[i][i]; }
  for (int i = n - 1; i >= 0; i--) { double s = y[i]; for (int k = i + 1; k < n; k++) s -= L[k][i] * x[k]; x[i] = s / L[i][i]; }
  return 1;
}
// phase 1: maximise tau s.t. slack_i(x) >= tau (balls scaled by 1).  Returns best tau; x0 gets the point.
double t4d_interior(int nb, const double *c, const double *r2, int nh, const double *A, const double *b, double *x0) {
  Body B = {nb, nh, c, r2, A, b}; int m = nb + nh; double z[5] = {0, 0, 0, 0, 0};
  for (int d = 0; d < 4; d++) z[d] = x0[d];
  double mins = INFINITY; for (int i = 0; i < m; i++) { double s = slack(&B, i, z); if (s < mins) mins = s; }
  z[4] = mins - 1.0;  // tau below every slack
  double t = 1.0;
  for (int stage = 0; stage < 9; stage++) {
    for (int it = 0; it < 60; it++) {
      // objective: -t*tau - sum log(slack_i - tau)
      double g[5] = {0, 0, 0, 0, -t}, H[5][5]; memset(H, 0, sizeof H);
      for (int i = 0; i < m; i++) {
        double gf[4]; gradf(&B, i, z, gf); double s = slack(&B, i, z) - z[4]; if (!(s > 0)) return -INFINITY;
        double gt[5] = {gf[0], gf[1], gf[2], gf[3], 1.0};   // grad of -(slack - tau) = gf + e_tau
        for (int d = 0; d < 5; d++) { g[d] += gt[d] / s; for (int e = 0; e < 5; e++) H[d][e] += gt[d] * gt[e] / (s * s); }
        if (i < nb) for (int d = 0; d < 4; d++) H[d][d] += 2.0 / s;
      }
      double dz[5], mg[5]; for (int d = 0; d < 5; d++) mg[d] = -g[d];
      if (!chol_solve(5, H, mg, dz)) break;
      double dec = 0; for (int d = 0; d < 5; d++) dec -= g[d] * dz[d];
      if (dec < 1e-12) break;
      double st = 1.0, zn[5];
      for (int ls = 0; ls < 60; ls++) { for (int d = 0; d < 5; d++) zn[d] = z[d] + st * dz[d]; int ok = 1;
        for (int i = 0; i < m && ok; i++) if (!(slack(&B, i, zn) - zn[4] > 0)) ok = 0;
        if (ok) break; st *= 0.5; }
      memcpy(z, zn, sizeof z);
    }
    t *= 8;
  }
  for (int d = 0; d < 4; d++) x0[d] = z[d];
  double mn = INFINITY; for (int i = 0; i < m; i++) { double s = slack(&B, i, z); if (s < mn) mn = s; }
  return mn;
}
// support point: argmax u.x from interior point x0 (damped Newton on the log barrier, t *= 20). lam_i = 1/(t s_i).
static double support(const Body *B, const double *u, const double *x0, double *x, double *lam) {
  t4d_cnt[0]++;
  int m = B->nb + B->nh; double z[4]; memcpy(z, x0, sizeof z); double t = 1.0;
  for (int stage = 0; stage < 30; stage++) {
    for (int it = 0; it < 50; it++) {
      double g[5], H[5][5]; memset(H, 0, sizeof H); for (int d = 0; d < 4; d++) g[d] = -t * u[d];
      for (int i = 0; i < m; i++) {
        double gf[4]; gradf(B, i, z, gf); double s = slack(B, i, z); if (!(s > 0)) return NAN;
        for (int d = 0; d < 4; d++) { g[d] += gf[d] / s; for (int e = 0; e < 4; e++) H[d][e] += gf[d] * gf[e] / (s * s); }
        if (i < B->nb) for (int d = 0; d < 4; d++) H[d][d] += 2.0 / s;
      }
      double dz[4], mg[4]; for (int d = 0; d < 4; d++) mg[d] = -g[d];
      if (!chol_solve(4, H, mg, dz)) break;
      t4d_cnt[1]++;
      double dec = 0; for (int d = 0; d < 4; d++) dec -= g[d] * dz[d];
      double st = dec > 0.25 ? 1.0 / (1.0 + sqrt(dec)) : 1.0, zn[4];
      for (int ls = 0; ls < 60; ls++) { for (int d = 0; d < 4; d++) zn[d] = z[d] + st * dz[d]; int ok = 1;
        for (int i = 0; i < m && ok; i++) if (!(slack(B, i, zn) > 0)) ok = 0;
        if (ok) break; st *= 0.5; }
      memcpy(z, zn, sizeof z);
      if (dec < 1e-10) break;
    }
    if (m / t < 1e-11) break;
    t *= 20;
  }
  memcpy(x, z, sizeof z);
  for (int i = 0; i < m; i++) lam[i] = 1.0 / (t * slack(B, i, z));
  double v = 0; for (int d = 0; d < 4; d++) v += u[d] * z[d]; return v;
}

// dense solve (Gaussian elimination with partial pivoting), n <= 12
static int gsolve(int n, double M[12][13]) {
  for (int c = 0; c < n; c++) { int p = c; for (int r = c + 1; r < n; r++) if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
    if (fabs(M[p][c]) < 1e-300) return 0; if (p != c) for (int j = 0; j <= n; j++) { double t = M[c][j]; M[c][j] = M[p][j]; M[p][j] = t; }
    for (int r = c + 1; r < n; r++) { double f = M[r][c] / M[c][c]; if (f != 0) for (int j = c; j <= n; j++) M[r][j] -= f * M[c][j]; } }
  for (int i = n - 1; i >= 0; i--) { double s = M[i][n]; for (int j = i + 1; j < n; j++) s -= M[i][j] * M[j][n]; M[i][n] = s / M[i][i]; }
  return 1;
}
// active-set KKT Newton for argmax u.x: unknowns x (4) and nu_S. On success writes x, lam (0 off S) and returns u.x; else NAN.
static double support_as(const Body *B, const double *u, const double *xi, const int *S, int ns, const double *nu0, double *x, double *lam) {
  int m = B->nb + B->nh; if (ns < 1 || ns > 8) return NAN;
  double z[4], nu[8]; memcpy(z, xi, sizeof z); for (int k = 0; k < ns; k++) nu[k] = nu0[k];
  int conv = 0;
  for (int it = 0; it < 12; it++) {
    double M[12][13]; memset(M, 0, sizeof M); int n = 4 + ns; double res = 0;
    double gf[8][4]; double lb = 0;
    for (int k = 0; k < ns; k++) { gradf(B, S[k], z, gf[k]); if (S[k] < B->nb) lb += 2 * nu[k]; }
    for (int d = 0; d < 4; d++) { double F = -u[d]; for (int k = 0; k < ns; k++) F += nu[k] * gf[k][d]; M[d][n] = -F; res += F * F;
      M[d][d] = lb; for (int k = 0; k < ns; k++) M[d][4 + k] = gf[k][d]; }
    for (int k = 0; k < ns; k++) { double F = -slack(B, S[k], z); M[4 + k][n] = -F; res += F * F; for (int d = 0; d < 4; d++) M[4 + k][d] = gf[k][d]; }
    if (res < 1e-28) { conv = 1; break; }
    if (!gsolve(n, M)) return NAN;
    for (int d = 0; d < 4; d++) z[d] += M[d][n]; for (int k = 0; k < ns; k++) nu[k] += M[4 + k][n];
  }
  if (!conv) return NAN;
  for (int k = 0; k < ns; k++) if (nu[k] < -1e-12) return NAN;
  for (int i = 0; i < m; i++) { int in = 0; for (int k = 0; k < ns; k++) if (S[k] == i) in = 1; if (!in && slack(B, i, z) < -1e-12) return NAN; }
  memcpy(x, z, sizeof z); for (int i = 0; i < m; i++) lam[i] = 0; for (int k = 0; k < ns; k++) lam[S[k]] = nu[k] > 0 ? nu[k] : 0;
  double v = 0; for (int d = 0; d < 4; d++) v += u[d] * z[d]; return v;
}
// support with warm start: try the active set of the previous solution (lamprev), else barrier + polish.
static double support_ws(const Body *B, const double *u, const double *x0, const double *xprev, const double *lamprev, int have, double *x, double *lam) {
  int m = B->nb + B->nh; int S[8], ns = 0; double nu[8];
  if (have) { for (int i = 0; i < m && ns < 8; i++) if (lamprev[i] > 1e-10) { S[ns] = i; nu[ns] = lamprev[i]; ns++; }
    if (ns >= 1 && ns <= 4) { double v = support_as(B, u, xprev, S, ns, nu, x, lam); if (!isnan(v)) return v; } }
  double v = support(B, u, x0, x, lam); if (isnan(v)) return v;
  // polish: active = slack small relative; pick by multiplier size (at most 4)
  ns = 0; double lmax = 0; for (int i = 0; i < m; i++) if (lam[i] > lmax) lmax = lam[i];
  int idx[MAXM]; int cnt = 0; for (int i = 0; i < m; i++) if (lam[i] > 1e-6 * lmax) idx[cnt++] = i;
  for (int a = 0; a < cnt; a++) for (int b2 = a + 1; b2 < cnt; b2++) if (lam[idx[b2]] > lam[idx[a]]) { int t = idx[a]; idx[a] = idx[b2]; idx[b2] = t; }
  for (int a = 0; a < cnt && ns < 4; a++) { S[ns] = idx[a]; nu[ns] = lam[idx[a]]; ns++; }
  double xp[4], lp[MAXM]; double v2 = support_as(B, u, x, S, ns, nu, xp, lp);
  if (!isnan(v2) && v2 >= v - 1e-9) { memcpy(x, xp, sizeof xp); memcpy(lam, lp, m * sizeof(double)); return v2; }
  return v;
}
// out per start: [width, u(4), x(4), y(4), lamx(mA), lamy(mB)]  (stride 13 + mA + mB); x in A maximises u.x, y in B minimises u.y.
static double dn_core(const Body *BA, const Body *BB, const double *x0A, const double *x0B, int nstart, const double *U0, int maxit, double *out) {
  int mA = BA->nb + BA->nh, mB = BB->nb + BB->nh, stride = 13 + mA + mB; double best = 0;
  for (int s = 0; s < nstart; s++) {
    double u[4], x[4], y[4], lx[MAXM], ly[MAXM], nu[4], w = -1; int have = 0;
    double nr = 0; for (int d = 0; d < 4; d++) { u[d] = U0[4 * s + d]; nr += u[d] * u[d]; } nr = sqrt(nr); for (int d = 0; d < 4; d++) u[d] /= nr;
    for (int it = 0; it < maxit; it++) {
      t4d_cnt[2]++;
      double mu[4]; for (int d = 0; d < 4; d++) mu[d] = -u[d];
      double hx = support_ws(BA, u, x0A, x, lx, have, x, lx), hy = support_ws(BB, mu, x0B, y, ly, have, y, ly); have = 1;
      if (isnan(hx) || isnan(hy)) { w = NAN; break; }
      w = hx + hy;
      double dn = 0; for (int d = 0; d < 4; d++) { nu[d] = x[d] - y[d]; dn += nu[d] * nu[d]; } dn = sqrt(dn);
      if (dn < 1e-14) break;
      double ch = 0; for (int d = 0; d < 4; d++) { nu[d] /= dn; ch += (nu[d] - u[d]) * (nu[d] - u[d]); }
      if (ch < 1e-17) break;
      memcpy(u, nu, sizeof u);
    }
    double *o = out + (size_t)s * stride; o[0] = w; memcpy(o + 1, u, 4 * sizeof(double)); memcpy(o + 5, x, 4 * sizeof(double));
    memcpy(o + 9, y, 4 * sizeof(double)); memcpy(o + 13, lx, mA * sizeof(double)); memcpy(o + 13 + mA, ly, mB * sizeof(double));
    if (w > best) best = w;
  }
  return best;
}
double t4d_diam(int nb, const double *c, const double *r2, int nh, const double *A, const double *b,
                const double *x0, int nstart, const double *U0, int maxit, double *out) {
  Body B = {nb, nh, c, r2, A, b}; return dn_core(&B, &B, x0, x0, nstart, U0, maxit, out);
}
double t4d_maxdist(int nbA, const double *cA, const double *r2A, int nhA, const double *AA, const double *bA, const double *x0A,
                   int nbB, const double *cB, const double *r2B, int nhB, const double *AB, const double *bB, const double *x0B,
                   int nstart, const double *U0, int maxit, double *out) {
  Body BA = {nbA, nhA, cA, r2A, AA, bA}, BB = {nbB, nhB, cB, r2B, AB, bB}; return dn_core(&BA, &BB, x0A, x0B, nstart, U0, maxit, out);
}
