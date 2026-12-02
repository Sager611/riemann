// celldiam.c -- numerical max cell diameter of power diagrams of five points (agent dr5; floating point, NOT rigorous).
// Input (stdin): N CIRC NSTART, then N lines: s[10] (s_ab = 1 - |p_a - p_b|^2, pairs 01 02 03 04 12 13 14 23 24 34) W[5] (power weights).
// Cell i = {y : |y - p_i|^2 - W_i <= |y - p_j|^2 - W_j for all j, |y - p_b| <= 1 for all b [, |y - o|^2 <= R (CIRC=1)]}.
// Support function by face enumeration: the maximiser of <u,y> over C lies on a face F_S (S = active set with >= 1 sphere, |S| <= 4),
// a sphere in an affine subspace; each face's maximiser is a candidate, the best feasible candidate is h(u).  Diameter by the
// antipodal fixed-point iteration u <- (y+ - y-)/|y+ - y-| from NSTART random starts.
// Output per line: maxdiam d0 d1 d2 d3 d4 (diameter of each cell; -1 if the cell is empty).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static const int PR[10][2] = {{0,1},{0,2},{0,3},{0,4},{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}};
#define MAXF 512
typedef struct { int nb, nh; double c[6][4], r2[6]; double a[4][4], b[4];
  int nf; double y1[MAXF][4], rho[MAXF], Pv[MAXF][4][4]; int dimv[MAXF]; } Body;
static int feas(const Body *K, const double *y, double tol) {
  for (int k = 0; k < K->nb; k++) { double s = -K->r2[k]; for (int d = 0; d < 4; d++) { double t = y[d] - K->c[k][d]; s += t * t; } if (s > tol) return 0; }
  for (int j = 0; j < K->nh; j++) { double s = -K->b[j]; for (int d = 0; d < 4; d++) s += K->a[j][d] * y[d]; if (s > tol) return 0; }
  return 1;
}
// orthonormal basis of the row space of M (nr x 4) -> Q rows; returns rank
static int rowbasis(int nr, double M[][4], double Q[][4]) {
  int r = 0;
  for (int i = 0; i < nr; i++) { double v[4]; memcpy(v, M[i], sizeof v);
    for (int k = 0; k < r; k++) { double t = 0; for (int d = 0; d < 4; d++) t += v[d] * Q[k][d]; for (int d = 0; d < 4; d++) v[d] -= t * Q[k][d]; }
    double n = 0; for (int d = 0; d < 4; d++) n += v[d] * v[d]; n = sqrt(n);
    if (n > 1e-10) { for (int d = 0; d < 4; d++) Q[r][d] = v[d] / n; r++; } }
  return r;
}
static void build_faces(Body *K) {
  int m = K->nb + K->nh; K->nf = 0;
  for (int mask = 1; mask < (1 << m); mask++) {
    int cnt = __builtin_popcount(mask); if (cnt > 4) continue;
    int b0 = -1; for (int k = 0; k < K->nb; k++) if (mask >> k & 1) { b0 = k; break; }
    if (b0 < 0) continue;
    double M[4][4], c[4]; int nr = 0;
    for (int k = 0; k < K->nb; k++) if ((mask >> k & 1) && k != b0) {   // |y-c_k|^2 - r2_k = |y-c_b0|^2 - r2_b0
      double nk = 0, n0 = 0; for (int d = 0; d < 4; d++) { M[nr][d] = 2 * (K->c[b0][d] - K->c[k][d]); nk += K->c[k][d] * K->c[k][d]; n0 += K->c[b0][d] * K->c[b0][d]; }
      c[nr] = n0 - nk + K->r2[k] - K->r2[b0]; nr++; }
    for (int j = 0; j < K->nh; j++) if (mask >> (K->nb + j) & 1) { for (int d = 0; d < 4; d++) M[nr][d] = K->a[j][d]; c[nr] = K->b[j]; nr++; }
    // particular solution: y1 = point of {My = c} closest to c_b0  (least squares via normal equations on an orthonormal row basis)
    double Q[4][4]; int rk = rowbasis(nr, M, Q);
    if (rk < nr) {  // dependent rows: check consistency later via feasibility; use least-squares anyway
    }
    // solve M y = c minimising |y - c_b0|: y = c_b0 + M^T z, M M^T z = c - M c_b0
    double y1[4]; memcpy(y1, K->c[b0], sizeof y1);
    if (nr > 0) {
      double G[4][4], rhs[4]; for (int i = 0; i < nr; i++) { rhs[i] = c[i]; for (int d = 0; d < 4; d++) rhs[i] -= M[i][d] * K->c[b0][d];
        for (int l = 0; l < nr; l++) { G[i][l] = 0; for (int d = 0; d < 4; d++) G[i][l] += M[i][d] * M[l][d]; } }
      // Gaussian elimination nr x nr with pivoting
      double A[4][5]; for (int i = 0; i < nr; i++) { for (int l = 0; l < nr; l++) A[i][l] = G[i][l]; A[i][nr] = rhs[i]; }
      int ok = 1; for (int cc = 0; cc < nr; cc++) { int p = cc; for (int r = cc + 1; r < nr; r++) if (fabs(A[r][cc]) > fabs(A[p][cc])) p = r;
        if (fabs(A[p][cc]) < 1e-14) { ok = 0; break; } if (p != cc) for (int j = 0; j <= nr; j++) { double t = A[cc][j]; A[cc][j] = A[p][j]; A[p][j] = t; }
        for (int r = 0; r < nr; r++) if (r != cc) { double f = A[r][cc] / A[cc][cc]; for (int j = cc; j <= nr; j++) A[r][j] -= f * A[cc][j]; } }
      if (!ok) continue;
      for (int i = 0; i < nr; i++) { double z = A[i][nr] / A[i][i]; for (int d = 0; d < 4; d++) y1[d] += M[i][d] * z; }
    }
    double dd = 0; for (int d = 0; d < 4; d++) { double t = y1[d] - K->c[b0][d]; dd += t * t; }
    double rho2 = K->r2[b0] - dd; if (rho2 < -1e-12) continue; if (rho2 < 0) rho2 = 0;
    int f = K->nf++; memcpy(K->y1[f], y1, sizeof y1); K->rho[f] = sqrt(rho2); K->dimv[f] = 4 - rk;
    // projector onto the null space of M: I - Q^T Q
    for (int p = 0; p < 4; p++) for (int q = 0; q < 4; q++) { double t = (p == q); for (int k = 0; k < rk; k++) t -= Q[k][p] * Q[k][q]; K->Pv[f][p][q] = t; }
    if (K->nf >= MAXF) return;
  }
}
static double support(const Body *K, const double *u, double *yo) {
  double best = -INFINITY;
  for (int f = 0; f < K->nf; f++) {
    double pu[4], n = 0; for (int p = 0; p < 4; p++) { pu[p] = 0; for (int q = 0; q < 4; q++) pu[p] += K->Pv[f][p][q] * u[q]; n += pu[p] * pu[p]; }
    n = sqrt(n);
    for (int sg = 0; sg < (K->dimv[f] == 1 ? 2 : 1); sg++) {
      double y[4];
      if (n > 1e-13) { double s = (K->dimv[f] == 1 && sg == 1) ? -1 : 1; for (int d = 0; d < 4; d++) y[d] = K->y1[f][d] + s * K->rho[f] * pu[d] / n; }
      else if (K->dimv[f] == 0 || K->rho[f] < 1e-13) { for (int d = 0; d < 4; d++) y[d] = K->y1[f][d]; }
      else continue;
      double v = 0; for (int d = 0; d < 4; d++) v += u[d] * y[d];
      if (v > best && feas(K, y, 1e-10)) { best = v; memcpy(yo, y, sizeof y); }
    }
  }
  return best;
}
static unsigned long long rs = 88172645463325252ULL;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }
static double nrand(void) { double u1 = urand() + 1e-300, u2 = urand(); return sqrt(-2 * log(u1)) * cos(6.283185307179586 * u2); }
static double diameter(Body *K, int nstart, double *xy) {
  build_faces(K);
  double best = -1;
  for (int st = 0; st < nstart; st++) {
    double u[4], n = 0; for (int d = 0; d < 4; d++) { u[d] = nrand(); n += u[d] * u[d]; } n = sqrt(n); for (int d = 0; d < 4; d++) u[d] /= n;
    double w = -INFINITY, yp[4], ym[4];
    for (int it = 0; it < 100; it++) {
      double mu[4]; for (int d = 0; d < 4; d++) mu[d] = -u[d];
      double hp = support(K, u, yp), hm = support(K, mu, ym);
      if (hp == -INFINITY || hm == -INFINITY) return -1;
      double v[4], nv = 0; for (int d = 0; d < 4; d++) { v[d] = yp[d] - ym[d]; nv += v[d] * v[d]; } nv = sqrt(nv);
      double wn = hp + hm;
      if (nv < 1e-12) { w = wn; break; }
      for (int d = 0; d < 4; d++) u[d] = v[d] / nv;
      if (wn - w < 1e-13) { w = wn; break; } w = wn;
    }
    if (w > best) { best = w; if (xy) { memcpy(xy, yp, 4 * sizeof(double)); memcpy(xy + 4, ym, 4 * sizeof(double)); } }
  }
  return best;
}
int main(void) {
  int N, CIRC, NS; if (scanf("%d %d %d", &N, &CIRC, &NS) != 3) return 1;
  for (int n = 0; n < N; n++) {
    double s[10], W[5]; for (int k = 0; k < 10; k++) if (scanf("%lf", &s[k]) != 1) return 1; for (int a = 0; a < 5; a++) if (scanf("%lf", &W[a]) != 1) return 1;
    double q[5][5] = {{0}}; for (int k = 0; k < 10; k++) { q[PR[k][0]][PR[k][1]] = q[PR[k][1]][PR[k][0]] = 1 - s[k]; }
    double E[4][4]; for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) E[j][l] = (j == l) ? q[0][j+1] : (q[0][j+1] + q[0][l+1] - q[j+1][l+1]) / 2;
    double L[4][4] = {{0}}; int pd = 1;
    for (int j = 0; j < 4 && pd; j++) { double d = E[j][j]; for (int k = 0; k < j; k++) d -= L[j][k] * L[j][k]; if (d <= 0) { pd = 0; break; } L[j][j] = sqrt(d);
      for (int i = j + 1; i < 4; i++) { double t = E[i][j]; for (int k = 0; k < j; k++) t -= L[i][k] * L[j][k]; L[i][j] = t / L[j][j]; } }
    if (!pd) { printf("nan\n"); fflush(stdout); continue; }
    double P[5][4] = {{0}}; for (int j = 0; j < 4; j++) for (int d = 0; d < 4; d++) P[j+1][d] = L[j][d];
    double o[4] = {0}, A[4][5]; for (int j = 0; j < 4; j++) { double n2 = 0; for (int d = 0; d < 4; d++) { A[j][d] = 2 * P[j+1][d]; n2 += P[j+1][d] * P[j+1][d]; } A[j][4] = n2; }
    for (int cc = 0; cc < 4; cc++) { int p = cc; for (int r = cc + 1; r < 4; r++) if (fabs(A[r][cc]) > fabs(A[p][cc])) p = r;
      if (p != cc) for (int j = 0; j < 5; j++) { double t = A[cc][j]; A[cc][j] = A[p][j]; A[p][j] = t; }
      for (int r = 0; r < 4; r++) if (r != cc) { double f = A[r][cc] / A[cc][cc]; for (int j = cc; j < 5; j++) A[r][j] -= f * A[cc][j]; } }
    for (int d = 0; d < 4; d++) o[d] = A[d][4] / A[d][d];
    double R = 0; for (int d = 0; d < 4; d++) R += o[d] * o[d];
    double dm[5], mx = -1;
    for (int i = 0; i < 5; i++) {
      Body K; K.nb = 5 + (CIRC ? 1 : 0); K.nh = 4;
      for (int b = 0; b < 5; b++) { for (int d = 0; d < 4; d++) K.c[b][d] = P[b][d]; K.r2[b] = 1; }
      if (CIRC) { for (int d = 0; d < 4; d++) K.c[5][d] = o[d]; K.r2[5] = R; }
      int h = 0;
      for (int j = 0; j < 5; j++) if (j != i) { double ni = 0, nj = 0; for (int d = 0; d < 4; d++) { K.a[h][d] = 2 * (P[j][d] - P[i][d]); ni += P[i][d] * P[i][d]; nj += P[j][d] * P[j][d]; }
        K.b[h] = nj - ni - (W[j] - W[i]); h++; }
      dm[i] = diameter(&K, NS, NULL); if (dm[i] > mx) mx = dm[i];
    }
    printf("%.7f %.7f %.7f %.7f %.7f %.7f\n", mx, dm[0], dm[1], dm[2], dm[3], dm[4]); fflush(stdout);
  }
  return 0;
}

