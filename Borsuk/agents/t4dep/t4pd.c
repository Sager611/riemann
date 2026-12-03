// t4pd.c (agent t4dep) -- certifier for contact-frame polyhedral rules on four-contact configurations (design: ENGINE.md).
// Generalizes crux's t4vert.c (agents/crux/t4vert.c): cells are Omega cap {z <= ZT} cap {halfspaces L_c(g) + m z + kappa >= 0} in the
// contact frame (L_c(g) = <c, eps>/2 - c'E g = <y, -sum_j c_j e_j>), certified for every configuration in the convex hull of NV
// configuration vertices (defects s_ab) by the vertex reduction, for all directions by patches on the faces of [-1,1]^4.
// Input (stdin):  ZT minsig maxpatch verbose
//                 NV, then NV lines: s01 s02 s03 s12 s13 s23   (decimal or C99 hex floats; used as exact binary64)
//                 MODE: "sites K" then K lines "c0 c1 c2 beta b colour" (power diagram; pieces P_k = {l_k - l_j >= 0, col_j != col_k};
//                       site data must be multiples of 2^-40 with |.| < 2^10 so that differences are exact)
//                    or "cells N" then per cell: "nh" + nh lines "c0 c1 c2 m kappa" (explicit cells; coverage is NOT implied)
//                 NPAIR then NPAIR lines "a b" (certify maxdist(piece a, piece b) < 1; a = b: diameter); NPAIR = -1: all same-colour pairs
// Output: per pair and face ok/FAIL; final line "ALL OK" or "FAIL".  Optional env T4PD_CERT=file: winning candidates per accepted leaf.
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
static int fin(I a) { return isfinite(a.lo) && isfinite(a.hi); }
#define MAXV 96
#define MAXK 24
#define MAXH 26
static const int PR[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
typedef struct { I E[3][3], eps[3], F; double Ed[3][3], epsd[3], ev[3][3], q1[3], r, rv; } Vert;   // rv: dyadic (2^-50) upper bound of F/4 used in the bound (Lean semantics)
static int NV, NXV = 0; static double SV[MAXV][6]; static Vert V[MAXV];   // V[NV..NV+NXV-1]: extra configurations used only to propose candidates
typedef struct { int nh; double c[MAXH][3], m[MAXV][MAXH], k[MAXV][MAXH]; } Piece;   // m, k per configuration vertex (affine in s)
static int NP; static Piece PC[MAXK]; static int COL[MAXK];
static double ZT;
static int setup_vertex(int v) {
  I q[4][4]; for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) q[a][b] = mk(0.0);
  for (int p = 0; p < 6; p++) { int a = PR[p][0], b = PR[p][1]; double s = SV[v][p]; if (!(s >= 0 && s < 1)) return 0; q[a][b] = q[b][a] = sub(mk(1.0), mk(s)); }
  Vert *X = &V[v];
  for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) {
    if (j == k) X->E[j][k] = q[0][j+1];
    else X->E[j][k] = mul(mk(0.5), sub(add(q[0][j+1], q[0][k+1]), q[j+1][k+1])); }
  for (int j = 0; j < 3; j++) X->eps[j] = X->E[j][j];
  I (*E)[3] = X->E;
  I m1 = E[0][0], m2 = sub(mul(E[0][0], E[1][1]), mul(E[0][1], E[1][0]));
  I A[3][3];
  A[0][0] = sub(mul(E[1][1], E[2][2]), mul(E[1][2], E[2][1])); A[1][1] = sub(mul(E[0][0], E[2][2]), mul(E[0][2], E[2][0]));
  A[2][2] = sub(mul(E[0][0], E[1][1]), mul(E[0][1], E[1][0])); A[0][1] = A[1][0] = sub(mul(E[0][2], E[2][1]), mul(E[0][1], E[2][2]));
  A[0][2] = A[2][0] = sub(mul(E[0][1], E[1][2]), mul(E[0][2], E[1][1])); A[1][2] = A[2][1] = sub(mul(E[0][2], E[1][0]), mul(E[0][0], E[1][2]));
  I det = add(add(mul(E[0][0], A[0][0]), mul(E[0][1], A[1][0])), mul(E[0][2], A[2][0]));
  if (!(m1.lo > 0 && m2.lo > 0 && det.lo > 0)) return 0;
  I s = mk(0); for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) s = add(s, mul(X->eps[j], mul(A[j][k], X->eps[k])));
  X->F = dvd(s, det); if (!fin(X->F)) return 0;
  X->rv = ldexp(ceil(ldexp(X->F.hi / 4, 50)), -50); if (!(X->rv * 4 >= X->F.hi)) return 0;
  for (int j = 0; j < 3; j++) { X->epsd[j] = 0.5 * (X->eps[j].lo + X->eps[j].hi); for (int k = 0; k < 3; k++) X->Ed[j][k] = 0.5 * (E[j][k].lo + E[j][k].hi); }
  // double embedding: Ed = L L', e_j = row j of L, q1 solves L q1 = -eps/2
  double L[3][3] = {{0}}; for (int j = 0; j < 3; j++) { double t = X->Ed[j][j]; for (int k = 0; k < j; k++) t -= L[j][k] * L[j][k]; if (!(t > 0)) return 0; L[j][j] = sqrt(t);
    for (int i = j + 1; i < 3; i++) { double u = X->Ed[i][j]; for (int k = 0; k < j; k++) u -= L[i][k] * L[j][k]; L[i][j] = u / L[j][j]; } }
  for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) X->ev[j][k] = L[j][k];
  for (int j = 0; j < 3; j++) { double t = -0.5 * X->epsd[j]; for (int k = 0; k < j; k++) t -= L[j][k] * X->q1[k]; X->q1[j] = t / L[j][j]; }
  X->r = X->q1[0]*X->q1[0] + X->q1[1]*X->q1[1] + X->q1[2]*X->q1[2];
  return 1;
}
// ---------------- double support solver in x-space (ball-polyhedron), as in t4d_lib.c ----------------
#define MAXM (5 + MAXH)
typedef struct { int nb, nh; double c[5][4], r2[5], A[MAXH][4], b[MAXH]; } Body;
static double slackB(const Body *B, int i, const double *x) {
  if (i < B->nb) { double s = B->r2[i]; for (int d = 0; d < 4; d++) { double t = x[d] - B->c[i][d]; s -= t * t; } return s; }
  int j = i - B->nb; double s = B->b[j]; for (int d = 0; d < 4; d++) s -= B->A[j][d] * x[d]; return s; }
static void gradfB(const Body *B, int i, const double *x, double *g) {
  if (i < B->nb) { for (int d = 0; d < 4; d++) g[d] = 2 * (x[d] - B->c[i][d]); } else { for (int d = 0; d < 4; d++) g[d] = B->A[i - B->nb][d]; } }
static int chol_solve(int n, double H[5][5], const double *rhs, double *x) {
  double L[5][5]; memset(L, 0, sizeof L);
  for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) { double s = H[i][j]; for (int k = 0; k < j; k++) s -= L[i][k] * L[j][k];
    if (i == j) { if (!(s > 0)) return 0; L[i][i] = sqrt(s); } else L[i][j] = s / L[j][j]; }
  double y[5]; for (int i = 0; i < n; i++) { double s = rhs[i]; for (int k = 0; k < i; k++) s -= L[i][k] * y[k]; y[i] = s / L[i][i]; }
  for (int i = n - 1; i >= 0; i--) { double s = y[i]; for (int k = i + 1; k < n; k++) s -= L[k][i] * x[k]; x[i] = s / L[i][i]; }
  return 1; }
static double interiorB(const Body *B, double *x0) {
  int m = B->nb + B->nh; double z[5] = {x0[0], x0[1], x0[2], x0[3], 0}; double mins = INFINITY;
  for (int i = 0; i < m; i++) { double s = slackB(B, i, z); if (s < mins) mins = s; } z[4] = mins - 1.0; double t = 1.0;
  for (int stage = 0; stage < 9; stage++) { for (int it = 0; it < 60; it++) {
      double g[5] = {0, 0, 0, 0, -t}, H[5][5]; memset(H, 0, sizeof H);
      for (int i = 0; i < m; i++) { double gf[4]; gradfB(B, i, z, gf); double s = slackB(B, i, z) - z[4]; if (!(s > 0)) return -INFINITY;
        double gt[5] = {gf[0], gf[1], gf[2], gf[3], 1.0};
        for (int d = 0; d < 5; d++) { g[d] += gt[d] / s; for (int e = 0; e < 5; e++) H[d][e] += gt[d] * gt[e] / (s * s); }
        if (i < B->nb) for (int d = 0; d < 4; d++) H[d][d] += 2.0 / s; }
      double dz[5], mg[5]; for (int d = 0; d < 5; d++) mg[d] = -g[d]; if (!chol_solve(5, H, mg, dz)) break;
      double dec = 0; for (int d = 0; d < 5; d++) dec -= g[d] * dz[d]; if (dec < 1e-12) break;
      double st = dec > 0.25 ? 1.0 / (1.0 + sqrt(dec)) : 1.0, zn[5];
      for (int ls = 0; ls < 60; ls++) { for (int d = 0; d < 5; d++) zn[d] = z[d] + st * dz[d]; int ok = 1;
        for (int i = 0; i < m && ok; i++) if (!(slackB(B, i, zn) - zn[4] > 0)) ok = 0; if (ok) break; st *= 0.5; }
      memcpy(z, zn, sizeof z); }
    t *= 8; }
  for (int d = 0; d < 4; d++) x0[d] = z[d];
  double mn = INFINITY; for (int i = 0; i < m; i++) { double s = slackB(B, i, z); if (s < mn) mn = s; } return mn; }
static double supportB(const Body *B, const double *u, const double *x0, double *x, double *lam) {
  int m = B->nb + B->nh; double z[4]; memcpy(z, x0, sizeof z); double t = 1.0;
  for (int stage = 0; stage < 30; stage++) {
    for (int it = 0; it < 50; it++) {
      double g[5], H[5][5]; memset(H, 0, sizeof H); for (int d = 0; d < 4; d++) g[d] = -t * u[d];
      for (int i = 0; i < m; i++) { double gf[4]; gradfB(B, i, z, gf); double s = slackB(B, i, z); if (!(s > 0)) return NAN;
        for (int d = 0; d < 4; d++) { g[d] += gf[d] / s; for (int e = 0; e < 4; e++) H[d][e] += gf[d] * gf[e] / (s * s); }
        if (i < B->nb) for (int d = 0; d < 4; d++) H[d][d] += 2.0 / s; }
      double dz[4], mg[4]; for (int d = 0; d < 4; d++) mg[d] = -g[d]; if (!chol_solve(4, H, mg, dz)) break;
      double dec = 0; for (int d = 0; d < 4; d++) dec -= g[d] * dz[d];
      double st = dec > 0.25 ? 1.0 / (1.0 + sqrt(dec)) : 1.0, zn[4];
      for (int ls = 0; ls < 60; ls++) { for (int d = 0; d < 4; d++) zn[d] = z[d] + st * dz[d]; int ok = 1;
        for (int i = 0; i < m && ok; i++) if (!(slackB(B, i, zn) > 0)) ok = 0; if (ok) break; st *= 0.5; }
      memcpy(z, zn, sizeof z); if (dec < 1e-10) break; }
    if (m / t < 1e-11) break; t *= 20; }
  memcpy(x, z, sizeof z); for (int i = 0; i < m; i++) lam[i] = 1.0 / (t * slackB(B, i, z));
  double v = 0; for (int d = 0; d < 4; d++) v += u[d] * z[d]; return v; }

// exact-KKT polish on an active set (as t4d_lib.c support_as): unknowns x (4), nu_S; on success overwrites x, lam (0 off S).
static int gsolve12(int n, double M[12][13]) {
  for (int c = 0; c < n; c++) { int p = c; for (int r = c + 1; r < n; r++) if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
    if (fabs(M[p][c]) < 1e-300) return 0; if (p != c) for (int j = 0; j <= n; j++) { double t = M[c][j]; M[c][j] = M[p][j]; M[p][j] = t; }
    for (int r = c + 1; r < n; r++) { double f = M[r][c] / M[c][c]; if (f != 0) for (int j = c; j <= n; j++) M[r][j] -= f * M[c][j]; } }
  for (int i = n - 1; i >= 0; i--) { double s = M[i][n]; for (int j = i + 1; j < n; j++) s -= M[i][j] * M[j][n]; M[i][n] = s / M[i][i]; }
  return 1; }
static int polishB(const Body *B, const double *u, double *x, double *lam) {
  int m = B->nb + B->nh; int S[8], ns = 0; double nu[8]; double lmax = 0; for (int i = 0; i < m; i++) if (lam[i] > lmax) lmax = lam[i];
  int idx[MAXM], cnt = 0; for (int i = 0; i < m; i++) if (lam[i] > 1e-6 * lmax) idx[cnt++] = i;
  for (int a = 0; a < cnt; a++) for (int b2 = a + 1; b2 < cnt; b2++) if (lam[idx[b2]] > lam[idx[a]]) { int t = idx[a]; idx[a] = idx[b2]; idx[b2] = t; }
  for (int a = 0; a < cnt && ns < 4; a++) { S[ns] = idx[a]; nu[ns] = lam[idx[a]]; ns++; }
  if (ns < 1) return 0;
  double z[4]; memcpy(z, x, sizeof z); int conv = 0;
  for (int it = 0; it < 12; it++) {
    double M[12][13]; memset(M, 0, sizeof M); int n = 4 + ns; double res = 0, gf[8][4], lb = 0;
    for (int k = 0; k < ns; k++) { gradfB(B, S[k], z, gf[k]); if (S[k] < B->nb) lb += 2 * nu[k]; }
    for (int d = 0; d < 4; d++) { double F = -u[d]; for (int k = 0; k < ns; k++) F += nu[k] * gf[k][d]; M[d][n] = -F; res += F * F;
      M[d][d] = lb; for (int k = 0; k < ns; k++) M[d][4 + k] = gf[k][d]; }
    for (int k = 0; k < ns; k++) { double F = -slackB(B, S[k], z); M[4 + k][n] = -F; res += F * F; for (int d = 0; d < 4; d++) M[4 + k][d] = gf[k][d]; }
    if (res < 1e-28) { conv = 1; break; }
    if (!gsolve12(n, M)) return 0;
    for (int d = 0; d < 4; d++) z[d] += M[d][n]; for (int k = 0; k < ns; k++) nu[k] += M[4 + k][n]; }
  if (!conv) return 0;
  for (int k = 0; k < ns; k++) if (nu[k] < -1e-12) return 0;
  for (int i = 0; i < m; i++) { int in = 0; for (int k = 0; k < ns; k++) if (S[k] == i) in = 1; if (!in && slackB(B, i, z) < -1e-12) return 0; }
  memcpy(x, z, sizeof z); for (int i = 0; i < m; i++) lam[i] = 0; for (int k = 0; k < ns; k++) lam[S[k]] = nu[k] > 0 ? nu[k] : 0;
  return 1; }
// body of piece p at vertex v
static void make_body(int p, int v, Body *B) {
  const Vert *X = &V[v]; B->nb = 5; B->nh = PC[p].nh;
  for (int d = 0; d < 4; d++) B->c[0][d] = 0; B->r2[0] = X->r;
  double Q[4][3]; for (int k = 0; k < 3; k++) Q[0][k] = X->q1[k];
  for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) Q[j+1][k] = X->q1[k] + X->ev[j][k];
  for (int a = 0; a < 4; a++) { for (int k = 0; k < 3; k++) B->c[a+1][k] = Q[a][k]; B->c[a+1][3] = 0; B->r2[a+1] = 1.0; }
  for (int h = 0; h < B->nh; h++) { double a3[3] = {0, 0, 0};
    for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) a3[k] += PC[p].c[h][j] * X->ev[j][k];
    for (int k = 0; k < 3; k++) B->A[h][k] = a3[k]; B->A[h][3] = -PC[p].m[v][h]; B->b[h] = PC[p].k[v][h]; } }
// direction (d, dz) in the contact frame -> u = (-sum d_j e_j, dz)
static void dir_u(int v, const double *d, double dz, double *u) {
  for (int k = 0; k < 3; k++) { u[k] = 0; for (int j = 0; j < 3; j++) u[k] -= d[j] * V[v].ev[j][k]; } u[3] = dz; }
// ---------------- candidates ----------------
typedef struct { int ok, nh; double th[5], mu0[MAXH], M[MAXH][4], d0[3], dz0; } Cand;
static int solve_small(int n, double A[4][4], double *b, double *x) {   // n <= 4, Gaussian elimination
  double M[4][5]; for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) M[i][j] = A[i][j]; M[i][n] = b[i]; }
  for (int c = 0; c < n; c++) { int p = c; for (int r = c + 1; r < n; r++) if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
    if (fabs(M[p][c]) < 1e-12) return 0; if (p != c) for (int j = 0; j <= n; j++) { double t = M[c][j]; M[c][j] = M[p][j]; M[p][j] = t; }
    for (int r = 0; r < n; r++) if (r != c) { double f = M[r][c] / M[c][c]; for (int j = c; j <= n; j++) M[r][j] -= f * M[c][j]; } }
  for (int i = 0; i < n; i++) x[i] = M[i][n] / M[i][i]; return 1; }
// from multipliers lam (balls 0..4, halfspaces 5..) and slacks: freeze active halfspaces (pinv of their normals)
static void make_cand(int p, int v, const double *lam, const double *slk, const double *d0, double dz0, Cand *C, unsigned excl) {
  memset(C, 0, sizeof *C); C->ok = 1; C->nh = PC[p].nh;
  for (int k = 0; k < 5; k++) { C->th[k] = lam[k] > 1e-13 ? lam[k] : 0.0; if (!isfinite(C->th[k])) C->ok = 0; }
  double Th = 0; for (int k = 0; k < 5; k++) Th += C->th[k];
  if (!(Th >= 1e-9)) { C->th[0] += 1e-9; }
  for (int j = 0; j < 3; j++) C->d0[j] = d0[j]; C->dz0 = dz0;
  int act[MAXH], na = 0;
  for (int h = 0; h < C->nh; h++) { double l = lam[5 + h]; C->mu0[h] = (l > 1e-13) ? l : 0.0; if (!isfinite(C->mu0[h])) C->ok = 0;
    if (slk[5 + h] < 1e-7 && na < 4 && !((excl >> h) & 1u)) act[na++] = h; }
  if (na == 0) return;
  // normals n_h = (c_h, m_h); M_A = -(N'N)^{-1} N'  (least squares), dropping dependent ones
  for (;;) {
    double G[4][4] = {{0}}; for (int a = 0; a < na; a++) for (int b = 0; b < na; b++) { double s = 0; for (int k = 0; k < 3; k++) s += PC[p].c[act[a]][k] * PC[p].c[act[b]][k]; s += PC[p].m[v][act[a]] * PC[p].m[v][act[b]]; G[a][b] = s; }
    int okall = 1; double Mt[4][4];
    for (int i = 0; i < 4 && okall; i++) { double rhs[4]; for (int a = 0; a < na; a++) rhs[a] = -(i < 3 ? PC[p].c[act[a]][i] : PC[p].m[v][act[a]]);
      double sol[4]; double Gc[4][4]; memcpy(Gc, G, sizeof G); if (!solve_small(na, Gc, rhs, sol)) okall = 0; else for (int a = 0; a < na; a++) Mt[a][i] = sol[a]; }
    if (okall) { for (int a = 0; a < na; a++) for (int i = 0; i < 4; i++) C->M[act[a]][i] = Mt[a][i]; return; }
    na--; if (na == 0) return; } }
// interval bound G for piece p at vertex v, direction (d, dz) (intervals), candidate C (direction difference from C->d0)
static int bound(int p, int v, const Cand *C, const I *d, I dz, I *G) {
  const Vert *X = &V[v]; int nh = PC[p].nh;
  I del[4]; for (int j = 0; j < 3; j++) del[j] = sub(d[j], mk(C->d0[j])); del[3] = sub(dz, mk(C->dz0));
  I mu[MAXH]; for (int h = 0; h < nh; h++) { I s = mk(C->mu0[h]); for (int i = 0; i < 4; i++) if (C->M[h][i] != 0) s = add(s, mul(mk(C->M[h][i]), del[i]));
    if (!(s.lo >= 0)) return 0; mu[h] = s; }
  I Th = mk(0); for (int k = 0; k < 5; k++) { if (!(C->th[k] >= 0)) return 0; Th = add(Th, mk(C->th[k])); } if (!(Th.lo > 0)) return 0;
  I D[3]; for (int j = 0; j < 3; j++) { I s = d[j]; for (int h = 0; h < nh; h++) if (PC[p].c[h][j] != 0) s = add(s, mul(mu[h], mk(PC[p].c[h][j]))); D[j] = s; }
  I zeta = dz; for (int h = 0; h < nh; h++) if (PC[p].m[v][h] != 0) zeta = add(zeta, mul(mu[h], mk(PC[p].m[v][h])));
  I w[3]; for (int j = 0; j < 3; j++) w[j] = sub(D[j], mk(2 * C->th[j + 2]));
  I wEw = mk(0), we = mk(0), De = mk(0);
  for (int j = 0; j < 3; j++) { we = add(we, mul(w[j], X->eps[j])); De = add(De, mul(D[j], X->eps[j])); for (int k = 0; k < 3; k++) wEw = add(wEw, mul(w[j], mul(X->E[j][k], w[k]))); }
  I th0 = mk(C->th[0]);
  I num = add(add(sub(wEw, mul(mk(2.0), mul(th0, we))), mul(mul(th0, th0), mk(4 * X->rv))), mul(zeta, zeta));
  I q = dvd(num, mul(mk(4.0), Th));
  I cst = mk(C->th[1]); for (int j = 0; j < 3; j++) cst = add(cst, mul(mk(C->th[j + 2]), sub(mk(1.0), X->eps[j])));
  for (int h = 0; h < nh; h++) if (PC[p].k[v][h] != 0) cst = add(cst, mul(mu[h], mk(PC[p].k[v][h])));
  *G = add(add(q, mul(mk(0.5), De)), cst);
  return fin(*G); }

static double NB[MAXV][8];
// ---------------- joint multiplier optimisation (untrusted heuristic; its output is checked like every candidate) ----------------
// double-precision G and gradient wrt (theta[5], mu[nh]) at vertex v for piece p, direction (d, dz); multipliers constant.
static double Gd(int p, int v, const double *th, const double *mu, const double *d, double dz, double *grad) {
  const Vert *X = &V[v]; int nh = PC[p].nh; double D[3], zeta = dz, w[3], Th = 0;
  for (int k = 0; k < 5; k++) Th += th[k];
  for (int j = 0; j < 3; j++) { D[j] = d[j]; for (int h = 0; h < nh; h++) D[j] += mu[h] * PC[p].c[h][j]; }
  for (int h = 0; h < nh; h++) zeta += mu[h] * PC[p].m[v][h];
  for (int j = 0; j < 3; j++) w[j] = D[j] - 2 * th[j + 2];
  double Ew[3], u[3], wEw = 0, we = 0, De = 0, F = 4 * X->rv;
  for (int j = 0; j < 3; j++) { Ew[j] = 0; for (int k = 0; k < 3; k++) Ew[j] += X->Ed[j][k] * w[k]; }
  for (int j = 0; j < 3; j++) { wEw += w[j] * Ew[j]; we += w[j] * X->epsd[j]; De += D[j] * X->epsd[j]; u[j] = Ew[j] - th[0] * X->epsd[j]; }
  double num = wEw - 2 * th[0] * we + th[0] * th[0] * F + zeta * zeta;
  double cst = th[1]; for (int j = 0; j < 3; j++) cst += th[j + 2] * (1 - X->epsd[j]); for (int h = 0; h < nh; h++) cst += mu[h] * PC[p].k[v][h];
  double G = num / (4 * Th) + 0.5 * De + cst;
  if (grad) { double q = num / (4 * Th * Th);
    grad[0] = (-2 * we + 2 * th[0] * F) / (4 * Th) - q; grad[1] = 1 - q;
    for (int j = 0; j < 3; j++) grad[2 + j] = -u[j] / Th - q + 1 - X->epsd[j];
    for (int h = 0; h < nh; h++) { double uc = 0, ce = 0; for (int j = 0; j < 3; j++) { uc += u[j] * PC[p].c[h][j]; ce += PC[p].c[h][j] * X->epsd[j]; }
      grad[5 + h] = (uc + zeta * PC[p].m[v][h]) / (2 * Th) + 0.5 * ce + PC[p].k[v][h]; } }
  return G; }
// dense simplex: maximise c'x s.t. A x <= b (b >= 0), x >= 0.  A is m x n (row-major, stride n).  Returns 1 on optimum.
static int simplex_max(int m, int n, double *A, const double *b, const double *cobj, double *x) {
  int N = n + m; double *T = calloc((size_t)(m + 1) * (N + 1), sizeof(double)); int *basis = malloc(m * sizeof(int));
  if (!T || !basis) { free(T); free(basis); return 0; }
  for (int i = 0; i < m; i++) { for (int j = 0; j < n; j++) T[i * (N + 1) + j] = A[i * n + j]; T[i * (N + 1) + n + i] = 1; T[i * (N + 1) + N] = b[i]; basis[i] = n + i; }
  for (int j = 0; j < n; j++) T[m * (N + 1) + j] = -cobj[j];
  int ok = 0;
  for (int it = 0; it < 5000; it++) {
    int pc = -1; double mn = -1e-12; for (int j = 0; j < N; j++) if (T[m * (N + 1) + j] < mn) { mn = T[m * (N + 1) + j]; pc = j; }
    if (pc < 0) { ok = 1; break; }
    int pr = -1; double best = INFINITY;
    for (int i = 0; i < m; i++) { double a = T[i * (N + 1) + pc]; if (a > 1e-12) { double rt = T[i * (N + 1) + N] / a; if (rt < best - 1e-15 || (rt < best + 1e-15 && pr >= 0 && basis[i] < basis[pr])) { best = rt; pr = i; } } }
    if (pr < 0) break;   // unbounded (cannot happen: bounded variables)
    double piv = T[pr * (N + 1) + pc]; for (int j = 0; j <= N; j++) T[pr * (N + 1) + j] /= piv;
    for (int i = 0; i <= m; i++) { if (i == pr) continue; double f = T[i * (N + 1) + pc]; if (f != 0) for (int j = 0; j <= N; j++) T[i * (N + 1) + j] -= f * T[pr * (N + 1) + j]; }
    basis[pr] = pc; }
  for (int j = 0; j < n; j++) x[j] = 0; for (int i = 0; i < m; i++) if (basis[i] < n) x[basis[i]] = T[i * (N + 1) + N];
  free(T); free(basis); return ok; }
// SLP: minimise max_{v,c} [G+_v(m+; d_c) + G-_v(m-; -d_c) - NB[v][c]] over m = (th+, mu+, th-, mu-) >= 0 (constant on the patch).
static double joint_opt(int pa, int pb, const Cand *A0, const Cand *B0, double dd[9][3], double vc[9][4], Cand *OA, Cand *OB) {
  int na = 5 + PC[pa].nh, nb = 5 + PC[pb].nh, n = na + nb, ncon = NV * 8;
  double m[2 * (5 + MAXH)], g1[5 + MAXH], g2[5 + MAXH];
  for (int k = 0; k < 5; k++) { m[k] = A0->th[k]; m[na + k] = B0->th[k]; }
  for (int h = 0; h < PC[pa].nh; h++) { double s = A0->mu0[h]; for (int i = 0; i < 4; i++) s += A0->M[h][i] * ((i < 3 ? dd[8][i] : vc[8][3]) - (i < 3 ? A0->d0[i] : A0->dz0)); m[5 + h] = s > 0 ? s : 0; }
  for (int h = 0; h < PC[pb].nh; h++) { double s = B0->mu0[h]; for (int i = 0; i < 4; i++) s += B0->M[h][i] * ((i < 3 ? -dd[8][i] : -vc[8][3]) - (i < 3 ? B0->d0[i] : B0->dz0)); m[na + 5 + h] = s > 0 ? s : 0; }
  if (m[0] < 1e-6) m[0] = 1e-6; if (m[na] < 1e-6) m[na] = 1e-6;
  static double fv[MAXV * 8], gv[MAXV * 8][2 * (5 + MAXH)];
  #define EVAL(mm, F, Gr) { for (int v = 0; v < NV; v++) for (int c = 0; c < 8; c++) { int i = v * 8 + c; double md[3] = {-dd[c][0], -dd[c][1], -dd[c][2]}; \
      double a = Gd(pa, v, mm, mm + 5, dd[c], vc[c][3], Gr ? g1 : NULL), b2 = Gd(pb, v, mm + na, mm + na + 5, md, -vc[c][3], Gr ? g2 : NULL); \
      F[i] = a + b2 - NB[v][c]; if (Gr) { for (int j = 0; j < na; j++) gv[i][j] = g1[j]; for (int j = 0; j < nb; j++) gv[i][na + j] = g2[j]; } } }
  EVAL(m, fv, 1); double cur = -INFINITY; for (int i = 0; i < ncon; i++) if (fv[i] > cur) cur = fv[i];
  double delta = 0.05; double *A = malloc(sizeof(double) * (ncon + n) * (n + 1)); double *bb = malloc(sizeof(double) * (ncon + n)); double cobj[2 * (5 + MAXH) + 1], x[2 * (5 + MAXH) + 1];
  for (int it = 0; it < 60 && delta > 1e-9; it++) {
    double lo[2 * (5 + MAXH)], up[2 * (5 + MAXH)]; for (int j = 0; j < n; j++) { double scale = fmax(fabs(m[j]), 0.05); lo[j] = fmax(-delta * scale, (j == 0 || j == na) ? 1e-6 - m[j] : -m[j]); up[j] = delta * scale; if (lo[j] > 0) lo[j] = 0; }
    // variables y_j = Delta_j - lo_j in [0, up_j - lo_j], s'' = s_hi - s >= 0; rows: g_i'y + s'' <= s_hi - f_i - g_i'lo ; y_j <= up_j - lo_j
    double shi = -INFINITY; for (int i = 0; i < ncon; i++) { double t = fv[i]; for (int j = 0; j < n; j++) t += gv[i][j] * lo[j]; double t2 = t; for (int j = 0; j < n; j++) if (gv[i][j] > 0) t2 += gv[i][j] * (up[j] - lo[j]); if (t2 > shi) shi = t2; }
    shi += 1.0; int rows = ncon + n, cols = n + 1;
    for (int i = 0; i < ncon; i++) { double t = fv[i]; for (int j = 0; j < n; j++) { A[i * cols + j] = gv[i][j]; t += gv[i][j] * lo[j]; } A[i * cols + n] = 1; bb[i] = shi - t; if (bb[i] < 0) bb[i] = 0; }
    for (int j = 0; j < n; j++) { for (int k = 0; k < cols; k++) A[(ncon + j) * cols + k] = 0; A[(ncon + j) * cols + j] = 1; bb[ncon + j] = up[j] - lo[j]; }
    for (int j = 0; j < n; j++) cobj[j] = 0; cobj[n] = 1;
    if (!simplex_max(rows, cols, A, bb, cobj, x)) { delta *= 0.5; continue; }
    double m2[2 * (5 + MAXH)]; for (int j = 0; j < n; j++) { m2[j] = m[j] + lo[j] + x[j]; if (m2[j] < 0) m2[j] = 0; } if (m2[0] < 1e-6) m2[0] = 1e-6; if (m2[na] < 1e-6) m2[na] = 1e-6;
    double f2[MAXV * 8]; EVAL(m2, f2, 0); double nw = -INFINITY; for (int i = 0; i < ncon; i++) if (f2[i] > nw) nw = f2[i];
    if (getenv("T4PD_JDBG2")) printf("     it %d cur %.6g trial %.6g delta %.3g\n", it, cur, nw, delta);
    if (nw < cur - 1e-12) { memcpy(m, m2, sizeof(double) * n); EVAL(m, fv, 1); cur = nw; delta = fmin(delta * 1.5, 0.5); if (cur < -2e-4) break; }
    else delta *= 0.5; }
  free(A); free(bb);
  memset(OA, 0, sizeof *OA); memset(OB, 0, sizeof *OB); OA->ok = OB->ok = 1; OA->nh = PC[pa].nh; OB->nh = PC[pb].nh;
  for (int k = 0; k < 5; k++) { OA->th[k] = m[k]; OB->th[k] = m[na + k]; }
  for (int h = 0; h < PC[pa].nh; h++) OA->mu0[h] = m[5 + h]; for (int h = 0; h < PC[pb].nh; h++) OB->mu0[h] = m[na + 5 + h];
  for (int j = 0; j < 3; j++) { OA->d0[j] = dd[8][j]; OB->d0[j] = -dd[8][j]; } OA->dz0 = vc[8][3]; OB->dz0 = -vc[8][3];
  #undef EVAL
  return cur; }
static double T3[3][3];
static long NPATCH = 0, NFAIL = 0, NLEAF = 0, NJOINT = 0, NJOINTOK = 0; static int VERB = 0; static double MINSIG = 1e-3; static long MAXPATCH = 1000000;
static double WORST = -INFINITY; static FILE *CERT = NULL;
static double X0[MAXK][MAXV][4]; static int HAVEX0[MAXK][MAXV];
#define MAXC (MAXV * 9 * 4 + 8)
static Cand CP[MAXC], CM[MAXC]; static double GP[MAXC][MAXV][8], GM[MAXC][MAXV][8]; static char OKP[MAXC][MAXV], OKM[MAXC][MAXV];
// support candidate(s) for piece p at vertex v, direction (d, dz); corners dc[8][4] (signed like d) for the validity of frozen
// multipliers; writes up to 4 candidates (base; boundary-crossing constraints unfrozen + circumball weight); returns the count.
static int add_support_cands(int p, int v, const double *d, double dz, double dc[8][4], double sig, Cand *out) {
  if (!HAVEX0[p][v]) return 0;
  Body B; make_body(p, v, &B); double u[4]; dir_u(v, d, dz, u); double x[4], lam[MAXM];
  double val = supportB(&B, u, X0[p][v], x, lam); if (isnan(val)) return 0;
  polishB(&B, u, x, lam);
  double slk[MAXM]; for (int i = 0; i < B.nb + B.nh; i++) slk[i] = slackB(&B, i, x);
  make_cand(p, v, lam, slk, d, dz, &out[0], 0u); if (!out[0].ok) return 0;
  unsigned bad = 0u; const Cand *C = &out[0];
  for (int h = 0; h < C->nh; h++) { int fr = 0; for (int i = 0; i < 4; i++) if (C->M[h][i] != 0) fr = 1; if (!fr) continue;
    for (int cc = 0; cc < 8; cc++) { double mu = C->mu0[h]; for (int i = 0; i < 4; i++) mu += C->M[h][i] * (dc[cc][i] - (i < 3 ? d[i] : dz)); if (mu < 1e-12) bad |= 1u << h; } }
  if (!bad) return 1;
  Cand base; make_cand(p, v, lam, slk, d, dz, &base, bad); if (!base.ok) return 1;
  double nd = sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2] + u[3]*u[3]); int n = 1; double f[3] = {0.5, 2.0, 8.0};
  for (int k = 0; k < 3; k++) { out[n] = base; out[n].th[0] += f[k] * sig * nd; n++; }
  return n; }
static double rnd40(double x) { return ldexp(nearbyint(ldexp(x, 40)), -40); }
static void round_cand(Cand *C) {   // all candidate data on the 2^-40 grid (exact rationals for the Lean checker)
  for (int k = 0; k < 5; k++) C->th[k] = rnd40(C->th[k]); for (int j = 0; j < 3; j++) C->d0[j] = rnd40(C->d0[j]); C->dz0 = rnd40(C->dz0);
  for (int h = 0; h < C->nh; h++) { C->mu0[h] = rnd40(C->mu0[h]); for (int i = 0; i < 4; i++) C->M[h][i] = rnd40(C->M[h][i]); } }
static void eval_cand(int p, Cand *C, I dI[9][3], I *dzI, int sgn, double G[MAXV][8], char *ok) {
  round_cand(C);
  for (int w = 0; w < NV; w++) { ok[w] = 1; for (int c = 0; c < 8; c++) { I dd[3]; I dz;
      if (sgn > 0) { for (int j = 0; j < 3; j++) dd[j] = dI[c][j]; dz = dzI[c]; } else { for (int j = 0; j < 3; j++) dd[j] = neg(dI[c][j]); dz = neg(dzI[c]); }
      I g; if (!bound(p, w, C, dd, dz, &g)) { ok[w] = 0; break; } G[w][c] = g.hi; } } }
static int patch(int pa, int pb, const double *v0, int ax, double sig, int depth) {
  NPATCH++; if (NPATCH > MAXPATCH) return 0;
  int fr[3], t = 0; for (int i = 0; i < 4; i++) if (i != ax) fr[t++] = i;
  double vc[9][4]; for (int c = 0; c < 9; c++) { for (int i = 0; i < 4; i++) vc[c][i] = v0[i]; if (c < 8) for (int b = 0; b < 3; b++) vc[c][fr[b]] += ((c >> b) & 1) ? sig : -sig; }
  I dI[9][3], dzI[9]; double dd[9][3];
  for (int c = 0; c < 9; c++) { for (int j = 0; j < 3; j++) { I s = mk(0); double sd = 0; for (int k = 0; k < 3; k++) { s = add(s, mul(mk(T3[j][k]), mk(vc[c][k]))); sd += T3[j][k] * vc[c][k]; } dI[c][j] = s; dd[c][j] = sd; } dzI[c] = mk(vc[c][3]); }
  for (int v = 0; v < NV; v++) {
    I n0 = mk(0); for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) n0 = add(n0, mul(dI[8][j], mul(V[v].E[j][k], dI[8][k]))); n0 = add(n0, mul(dzI[8], dzI[8]));
    I N0 = isq(n0); if (!(N0.lo > 0)) return 0;
    I Ed0[3]; for (int j = 0; j < 3; j++) { Ed0[j] = mk(0); for (int k = 0; k < 3; k++) Ed0[j] = add(Ed0[j], mul(V[v].E[j][k], dI[8][k])); }
    for (int c = 0; c < 8; c++) { I lin = mk(0); for (int j = 0; j < 3; j++) lin = add(lin, mul(Ed0[j], sub(dI[c][j], dI[8][j]))); lin = add(lin, mul(dzI[8], sub(dzI[c], dzI[8])));
      I tp = add(N0, dvd(lin, N0)); NB[v][c] = isfinite(tp.lo) ? tp.lo : -INFINITY; } }
  double best = INFINITY; int np = 0, nm = 0, ba = -1, bb = -1;
  for (int pass = 0; pass < 2 && !(best < -1e-12); pass++) {
    int c0 = pass == 0 ? 8 : 0, c1 = pass == 0 ? 9 : 8; int np0 = np, nm0 = nm;
    if (pass == 0) for (int sgn = 1; sgn >= -1; sgn -= 2) {      // ball candidates: circumball only
      int p = sgn > 0 ? pa : pb; Cand Cb; memset(&Cb, 0, sizeof Cb); Cb.ok = 1; Cb.nh = PC[p].nh;
      double ds[3] = {sgn * dd[8][0], sgn * dd[8][1], sgn * dd[8][2]}, dzs = sgn * vc[8][3];
      double nE = dzs * dzs; for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) nE += ds[j] * V[0].Ed[j][k] * ds[k];
      Cb.th[0] = fmax(sqrt(fmax(nE, 0)) / (2 * sqrt(V[0].r)), 1e-9); for (int j = 0; j < 3; j++) Cb.d0[j] = ds[j]; Cb.dz0 = dzs;
      if (sgn > 0) { CP[np] = Cb; eval_cand(pa, &CP[np], dI, dzI, 1, GP[np], OKP[np]); np++; } else { CM[nm] = Cb; eval_cand(pb, &CM[nm], dI, dzI, -1, GM[nm], OKM[nm]); nm++; } }
    double cP[8][4], cM[8][4]; for (int c2 = 0; c2 < 8; c2++) { for (int j = 0; j < 3; j++) { cP[c2][j] = dd[c2][j]; cM[c2][j] = -dd[c2][j]; } cP[c2][3] = vc[c2][3]; cM[c2][3] = -vc[c2][3]; }
    for (int v = 0; v < NV + NXV; v++) for (int cc = c0; cc < c1; cc++) {
      double md[3] = {-dd[cc][0], -dd[cc][1], -dd[cc][2]}; Cand tmp[4]; int n;
      n = add_support_cands(pa, v, dd[cc], vc[cc][3], cP, sig, tmp);
      for (int k = 0; k < n && np < MAXC; k++) { CP[np] = tmp[k]; eval_cand(pa, &CP[np], dI, dzI, 1, GP[np], OKP[np]); np++; }
      n = add_support_cands(pb, v, md, -vc[cc][3], cM, sig, tmp);
      for (int k = 0; k < n && nm < MAXC; k++) { CM[nm] = tmp[k]; eval_cand(pb, &CM[nm], dI, dzI, -1, GM[nm], OKM[nm]); nm++; } }
    if (getenv("T4PD_AVG")) {   // averaged candidates: G is jointly convex in the multipliers, so averages of vertex-specialised candidates can serve all vertices
      for (int sgn = 1; sgn >= -1; sgn -= 2) { Cand *L = sgn > 0 ? CP : CM; int n0 = sgn > 0 ? np0 : nm0, n1 = sgn > 0 ? np : nm; int cnt = 0; Cand A; memset(&A, 0, sizeof A);
        for (int a = n0; a < n1; a++) { if (L[a].th[0] + L[a].th[1] + L[a].th[2] + L[a].th[3] + L[a].th[4] <= 0) continue; if (cnt == 0) { A = L[a]; } else {
            for (int k = 0; k < 5; k++) A.th[k] += L[a].th[k]; for (int h = 0; h < A.nh; h++) { A.mu0[h] += L[a].mu0[h]; for (int i = 0; i < 4; i++) A.M[h][i] += L[a].M[h][i]; } } cnt++; }
        if (cnt > 1) { for (int k = 0; k < 5; k++) A.th[k] /= cnt; for (int h = 0; h < A.nh; h++) { A.mu0[h] /= cnt; for (int i = 0; i < 4; i++) A.M[h][i] /= cnt; }
          if (sgn > 0 && np < MAXC) { CP[np] = A; eval_cand(pa, &CP[np], dI, dzI, 1, GP[np], OKP[np]); np++; }
          if (sgn < 0 && nm < MAXC) { CM[nm] = A; eval_cand(pb, &CM[nm], dI, dzI, -1, GM[nm], OKM[nm]); nm++; } } } }
    for (int a = 0; a < np; a++) for (int b = 0; b < nm; b++) { if (a < np0 && b < nm0) continue; double wst = -INFINITY; int good = 1;
      for (int v = 0; v < NV && good; v++) { if (!OKP[a][v] || !OKM[b][v]) { good = 0; break; }
        for (int c = 0; c < 8; c++) { double val = nextafter(nextafter(GP[a][v][c] + GM[b][v][c], INFINITY) - NB[v][c], INFINITY); if (!isfinite(val)) { good = 0; break; } if (val > wst) wst = val; } }
      if (good && wst < best) { best = wst; ba = a; bb = b; } }
  }
  { static double JSIG = -1; if (JSIG < 0) { const char *e = getenv("T4PD_JOINT"); JSIG = e ? atof(e) : 0; }
    if (!(best < -1e-12) && sig <= JSIG && np > 0 && nm > 0) {
      int a0 = ba >= 0 ? ba : 0, b0 = bb >= 0 ? bb : 0; Cand JA, JB;
      double jv = joint_opt(pa, pb, &CP[a0], &CM[b0], dd, vc, &JA, &JB); NJOINT++;
      if (getenv("T4PD_JDBG")) printf("  joint sig %g v0 %.4f %.4f %.4f %.4f start best %.3g -> %.3g\n", sig, v0[0], v0[1], v0[2], v0[3], best, jv);
      if (np < MAXC && nm < MAXC) { CP[np] = JA; eval_cand(pa, &CP[np], dI, dzI, 1, GP[np], OKP[np]); CM[nm] = JB; eval_cand(pb, &CM[nm], dI, dzI, -1, GM[nm], OKM[nm]);
        int a = np, b = nm; np++; nm++; double wst = -INFINITY; int good = 1;
        for (int v = 0; v < NV && good; v++) { if (!OKP[a][v] || !OKM[b][v]) { good = 0; break; }
          for (int c2 = 0; c2 < 8; c2++) { double val = nextafter(nextafter(GP[a][v][c2] + GM[b][v][c2], INFINITY) - NB[v][c2], INFINITY); if (!isfinite(val)) { good = 0; break; } if (val > wst) wst = val; } }
        if (good && wst < best) { best = wst; ba = a; bb = b; if (best < -1e-12) NJOINTOK++; } } } }
  if (isfinite(best) && best < -1e-12) { if (best > WORST) WORST = best; NLEAF++;
    if (CERT) { const Cand *A = &CP[ba], *B = &CM[bb];
      fprintf(CERT, "L %d %d %d %a %a %a %a %a %d\n", pa, pb, ax, v0[0], v0[1], v0[2], v0[3], sig, depth);
      for (int s2 = 0; s2 < 2; s2++) { const Cand *C = s2 ? B : A; fprintf(CERT, " C th %a %a %a %a %a d0 %a %a %a %a nh %d", C->th[0], C->th[1], C->th[2], C->th[3], C->th[4], C->d0[0], C->d0[1], C->d0[2], C->dz0, C->nh);
        for (int h = 0; h < C->nh; h++) fprintf(CERT, " | %a %a %a %a %a", C->mu0[h], C->M[h][0], C->M[h][1], C->M[h][2], C->M[h][3]); fprintf(CERT, "\n"); } }
    return 1; }
  if (getenv("T4PD_DBG") && sig <= MINSIG) {
    printf("  patch dbg: np %d nm %d  v0 %.5f %.5f %.5f %.5f\n", np, nm, v0[0], v0[1], v0[2], v0[3]);
    for (int v = 0; v < NV; v++) { double mn = INFINITY; for (int c2 = 0; c2 < 8; c2++) if (NB[v][c2] < mn) mn = NB[v][c2]; printf("   NB v%d min %.6f\n", v, mn); }
    for (int s2 = 0; s2 < 2; s2++) { int n = s2 ? nm : np; for (int a = 0; a < n; a++) { printf("   %ccand %2d:", s2 ? '-' : '+', a);
        for (int v = 0; v < NV; v++) { if (!(s2 ? OKM[a][v] : OKP[a][v])) { printf("      X"); continue; } double mx = -INFINITY; for (int c2 = 0; c2 < 8; c2++) { double g = s2 ? GM[a][v][c2] : GP[a][v][c2]; if (g > mx) mx = g; } printf(" %.5f", mx); }
        printf("\n"); } }
    exit(3); }
  if (sig <= MINSIG) { NFAIL++; if (VERB) printf("  FAIL pair %d %d ax %d v0 %.5f %.5f %.5f %.5f sig %g best %.3g\n", pa, pb, ax, v0[0], v0[1], v0[2], v0[3], sig, best); return 0; }
  double h = sig / 2; int ok = 1;
  for (int c = 0; c < 8; c++) { double v1[4]; for (int i = 0; i < 4; i++) v1[i] = v0[i]; for (int b2 = 0; b2 < 3; b2++) v1[fr[b2]] += ((c >> b2) & 1) ? h : -h;
    if (!patch(pa, pb, v1, ax, h, depth + 1)) { ok = 0; if (!VERB) break; } }
  return ok; }
static int read_d(double *x) { char buf[128]; if (scanf("%127s", buf) != 1) return 0; char *e; *x = strtod(buf, &e); return *e == 0; }
int main(int argc, char **argv) {
  double minsig; long maxpatch; int verbose;
  if (argc > 1 && !freopen(argv[1], "r", stdin)) { printf("cannot open %s\n", argv[1]); return 1; }
  if (!read_d(&ZT) || !read_d(&minsig) || scanf("%ld %d", &maxpatch, &verbose) != 2) { printf("bad header\n"); return 1; }
  MINSIG = minsig; MAXPATCH = maxpatch; VERB = verbose;
  if (scanf("%d", &NV) != 1 || NV < 1 || NV > MAXV) { printf("bad NV\n"); return 1; }
  for (int v = 0; v < NV; v++) for (int p = 0; p < 6; p++) if (!read_d(&SV[v][p])) { printf("bad vertex\n"); return 1; }
  for (int v = 0; v < NV; v++) if (!setup_vertex(v)) { printf("vertex %d: E not certified positive definite / bad defects\n", v); return 1; }
  char mode[16]; int K; if (scanf("%15s %d", mode, &K) != 2 || K < 1 || K > MAXK) { printf("bad mode\n"); return 1; }
  if (!strcmp(mode, "sites") || !strcmp(mode, "sitesv")) {
    int pv = !strcmp(mode, "sitesv");
    static double S[MAXK][3], BB[MAXV][MAXK][2];
    for (int k = 0; k < K; k++) { for (int i = 0; i < 3; i++) if (!read_d(&S[k][i])) { printf("bad site\n"); return 1; }
      if (!pv) { if (!read_d(&BB[0][k][0]) || !read_d(&BB[0][k][1])) { printf("bad site\n"); return 1; } }
      if (scanf("%d", &COL[k]) != 1 || COL[k] < 0 || COL[k] > 4) { printf("bad colour\n"); return 1; } }
    if (pv) { for (int v = 0; v < NV; v++) for (int k = 0; k < K; k++) if (!read_d(&BB[v][k][0]) || !read_d(&BB[v][k][1])) { printf("bad vertex site data\n"); return 1; } }
    else for (int v = 1; v < NV; v++) for (int k = 0; k < K; k++) { BB[v][k][0] = BB[0][k][0]; BB[v][k][1] = BB[0][k][1]; }
    for (int k = 0; k < K; k++) { for (int i = 0; i < 3; i++) { double sc = ldexp(S[k][i], 40); if (!(fabs(S[k][i]) < 1024.0) || sc != floor(sc)) { printf("site %d not dyadic\n", k); return 1; } }
      for (int v = 0; v < NV; v++) for (int i = 0; i < 2; i++) { double sc = ldexp(BB[v][k][i], 40); if (!(fabs(BB[v][k][i]) < 1024.0) || sc != floor(sc)) { printf("site %d vertex %d not dyadic\n", k, v); return 1; } } }
    NP = K;
    for (int k = 0; k < K; k++) { Piece *P = &PC[k];
      P->c[0][0] = P->c[0][1] = P->c[0][2] = 0; for (int v = 0; v < NV; v++) { P->m[v][0] = -1; P->k[v][0] = ZT; } P->nh = 1;     // frame z <= ZT
      for (int j = 0; j < K; j++) { if (COL[j] == COL[k]) continue; int h = P->nh++;
        for (int i = 0; i < 3; i++) { P->c[h][i] = S[k][i] - S[j][i]; if (P->c[h][i] + S[j][i] != S[k][i]) { printf("inexact difference\n"); return 1; } }
        for (int v = 0; v < NV; v++) { P->m[v][h] = BB[v][k][0] - BB[v][j][0]; P->k[v][h] = BB[v][k][1] - BB[v][j][1];
          if (P->m[v][h] + BB[v][j][0] != BB[v][k][0] || P->k[v][h] + BB[v][j][1] != BB[v][k][1]) { printf("inexact difference\n"); return 1; } } } }
  } else if (!strcmp(mode, "cells")) {
    NP = K; for (int k = 0; k < K; k++) { COL[k] = k; Piece *P = &PC[k]; if (scanf("%d", &P->nh) != 1 || P->nh < 0 || P->nh > MAXH) { printf("bad nh\n"); return 1; }
      for (int h = 0; h < P->nh; h++) { double mm, kk; if (!read_d(&P->c[h][0]) || !read_d(&P->c[h][1]) || !read_d(&P->c[h][2]) || !read_d(&mm) || !read_d(&kk)) { printf("bad halfspace\n"); return 1; }
        for (int v = 0; v < NV; v++) { P->m[v][h] = mm; P->k[v][h] = kk; } } }
  } else { printf("bad mode\n"); return 1; }
  int npair; if (scanf("%d", &npair) != 1) { printf("bad npair\n"); return 1; }
  int PA[400], PB[400], nq = 0;
  if (npair < 0) { for (int a = 0; a < NP; a++) for (int b = a; b < NP; b++) if (COL[a] == COL[b] && nq < 400) { PA[nq] = a; PB[nq] = b; nq++; } }
  else for (int i = 0; i < npair && i < 400; i++) { if (scanf("%d %d", &PA[i], &PB[i]) != 2) { printf("bad pair\n"); return 1; } nq++; }
  // interior points of every piece at every vertex (double; only used to start the support solver)
  { const char *e = getenv("T4PD_EXTRA"); int want = e ? atoi(e) : 0;   // extra candidate configurations (untrusted; never checked)
    if (want > 0 && NV + 2 <= MAXV) {
      double cen[6] = {0}, ceo[6] = {0}; for (int v = 0; v < NV; v++) for (int p = 0; p < 6; p++) { cen[p] += SV[v][p] / NV; if (v > 0) ceo[p] += SV[v][p] / (NV - 1); }
      for (int p = 0; p < 6; p++) { SV[NV][p] = cen[p]; SV[NV + 1][p] = ceo[p]; }
      NXV = 0; if (setup_vertex(NV)) NXV = 1; if (NXV == 1 && NV > 1 && setup_vertex(NV + 1)) NXV = 2;
      for (int x = 0; x < NXV; x++) for (int p = 0; p < NP; p++) { PC[p].nh = PC[p].nh; for (int h = 0; h < PC[p].nh; h++) {
          double mm = 0, kk = 0, mo = 0, ko = 0; for (int v = 0; v < NV; v++) { mm += PC[p].m[v][h] / NV; kk += PC[p].k[v][h] / NV; if (v > 0) { mo += PC[p].m[v][h] / (NV - 1); ko += PC[p].k[v][h] / (NV - 1); } }
          PC[p].m[NV + x][h] = x == 0 ? mm : mo; PC[p].k[NV + x][h] = x == 0 ? kk : ko; } }
      printf("extra candidate configurations: %d\n", NXV); } }
  for (int p = 0; p < NP; p++) for (int v = 0; v < NV + NXV; v++) { Body B; make_body(p, v, &B); double x0[4] = {0, 0, 0, 0}; double s = interiorB(&B, x0);
    HAVEX0[p][v] = s > 1e-9; memcpy(X0[p][v], x0, sizeof x0); if (VERB > 1) printf("piece %d vertex %d interior slack %.3g\n", p, v, s); }
  for (int v = 0; v < NV; v++) printf("vertex %d: r(embedding) %.6f F/4 in [%.9f, %.9f] rv %a\n", v, V[v].r, V[v].F.lo / 4, V[v].F.hi / 4, V[v].rv);
  { const char *e = getenv("T4PD_R1"); if (e) {   // cone check: vertex 0 is the origin, every other vertex has F/4 <= r1 (so g <= r1)
      double r1 = strtod(e, NULL); int okc = 1; for (int p = 0; p < 6; p++) if (SV[0][p] != 0) okc = 0;
      I R1 = mk(r1); for (int v = 1; v < NV; v++) { if (!(V[v].rv < R1.lo)) okc = 0; I f4 = mul(V[v].F, mk(0.25)); if (!(f4.hi < R1.lo)) okc = 0; }   // strict: g < r1 on the outer facet
      printf("cone check r1 = %.17g: %s\n", r1, okc ? "ok" : "FAIL"); if (!okc) { printf("FAIL  cone check\n"); return 2; } } }
  // T3 = L^{-T}, L = Cholesky of the regular Gram (1 diag, 1/2 off); any invertible T is valid
  double Ereg[3][3] = {{1, .5, .5}, {.5, 1, .5}, {.5, .5, 1}}, Lc[3][3] = {{0}};
  for (int j = 0; j < 3; j++) { double s = Ereg[j][j]; for (int k = 0; k < j; k++) s -= Lc[j][k] * Lc[j][k]; Lc[j][j] = sqrt(s);
    for (int i = j + 1; i < 3; i++) { double tt = Ereg[i][j]; for (int k = 0; k < j; k++) tt -= Lc[i][k] * Lc[j][k]; Lc[i][j] = tt / Lc[j][j]; } }
  double Li[3][3] = {{0}}; for (int i = 0; i < 3; i++) { Li[i][i] = 1 / Lc[i][i]; for (int j = 0; j < i; j++) { double s = 0; for (int k = j; k < i; k++) s += Lc[i][k] * Li[k][j]; Li[i][j] = -s / Lc[i][i]; } }
  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) T3[i][j] = Li[j][i];
  { const char *e = getenv("T4PD_DEBUG"); if (e) { int p, v; double d[3], dz; if (sscanf(e, "%d %d %lf %lf %lf %lf", &p, &v, &d[0], &d[1], &d[2], &dz) == 6) {
      Body B; make_body(p, v, &B); double u[4]; dir_u(v, d, dz, u); double x[4], lam[MAXM]; double val = supportB(&B, u, X0[p][v], x, lam); int pol = polishB(&B, u, x, lam); printf("polish %d\n", pol);
      printf("debug piece %d vertex %d: support %.10f at x = %.5f %.5f %.5f %.5f (interior %d)\n", p, v, val, x[0], x[1], x[2], x[3], HAVEX0[p][v]);
      double slk[MAXM]; for (int i = 0; i < B.nb + B.nh; i++) { slk[i] = slackB(&B, i, x); printf("  cons %d slack %.3g lam %.6g\n", i, slk[i], lam[i]); }
      Cand C; make_cand(p, v, lam, slk, d, dz, &C, 0u); I dI[3] = {mk(d[0]), mk(d[1]), mk(d[2])}; I G; int ok = bound(p, v, &C, dI, mk(dz), &G);
      printf("  bound ok %d G [%.10f, %.10f]\n", ok, G.lo, G.hi);
      double nn = dz * dz; for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) nn += d[j] * V[v].Ed[j][k] * d[k]; printf("  N %.10f |u| %.10f\n", sqrt(nn), sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]+u[3]*u[3])); }
    return 0; } }
  { const char *cf = getenv("T4PD_CERT"); if (cf) { CERT = fopen(cf, "w"); if (!CERT) { printf("cannot open cert\n"); return 1; }
      for (int v = 0; v < NV; v++) fprintf(CERT, "V %d %a\n", v, V[v].rv);
      fprintf(CERT, "T %a %a %a %a %a %a\n", T3[0][0], T3[0][1], T3[0][2], T3[1][1], T3[1][2], T3[2][2]); } }
  int allok = 1;
  for (int q = 0; q < nq; q++) for (int ax = 0; ax < 4; ax++) for (int sg = -1; sg <= 1; sg += 2) {
    if (PA[q] == PB[q] && sg < 0) continue;   // diameter: direction v and -v give the same width
    long n0 = NPATCH, f0 = NFAIL; int ok = 1; WORST = -INFINITY;
    for (int a = 0; a < 8; a++) { double v0[4]; int tt = 0; for (int i = 0; i < 4; i++) { if (i == ax) v0[i] = sg; else { v0[i] = ((a >> tt) & 1) ? 0.5 : -0.5; tt++; } }
      if (!patch(PA[q], PB[q], v0, ax, 0.5, 0)) { ok = 0; if (!VERB) break; } }
    printf("pair %d %d face ax %d sg %+d: %s, patches %ld, fails %ld, worst %.6g\n", PA[q], PB[q], ax, sg, ok ? "ok" : "FAIL", NPATCH - n0, NFAIL - f0, WORST); fflush(stdout);
    if (!ok) { allok = 0; if (!VERB) goto done; } }
done:
  if (CERT) fclose(CERT);
  if (NJOINT) printf("joint optimisations %ld, successful %ld\n", NJOINT, NJOINTOK);
  printf("%s  total patches %ld leaves %ld\n", allok ? "ALL OK" : "FAIL", NPATCH, NLEAF);
  return allok ? 0 : 2; }
