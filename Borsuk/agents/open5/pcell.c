// pcell.c — numerical max distances between convex pieces {|x-c_i|^2 <= r2_i} ∩ {a_j.x <= b_j} in R^4 (agent open5).
// Same barrier/alternating-support method as low5's fastdiam.c, but each piece gets its own interior hint (c0, rad), several
// sampling radii, and an exact feasibility report. NUMERICAL ONLY (lower bounds on max distances; "empty" = no interior point found).
#include <math.h>
#include <string.h>
#include <stdlib.h>
#define MB 48
#define MH 64
typedef struct { int nb, nh; double c[MB][4], r2[MB], a[MH][4], b[MH]; } Body;
static int chol4(double H[4][4], double g[4], double x[4]) {
  double L[4][4] = {{0}};
  for (int i = 0; i < 4; i++) for (int j = 0; j <= i; j++) { double s = H[i][j]; for (int k = 0; k < j; k++) s -= L[i][k]*L[j][k];
    if (i == j) { if (s <= 1e-300) return 0; L[i][i] = sqrt(s); } else L[i][j] = s / L[j][j]; }
  double y[4]; for (int i = 0; i < 4; i++) { double s = g[i]; for (int k = 0; k < i; k++) s -= L[i][k]*y[k]; y[i] = s / L[i][i]; }
  for (int i = 3; i >= 0; i--) { double s = y[i]; for (int k = i+1; k < 4; k++) s -= L[k][i]*x[k]; x[i] = s / L[i][i]; }
  return 1; }
static int slacks(const Body *K, const double *x, double *sb, double *sh) {
  for (int i = 0; i < K->nb; i++) { double s = K->r2[i]; for (int d = 0; d < 4; d++) { double t = x[d]-K->c[i][d]; s -= t*t; } sb[i] = s; if (s <= 0) return 0; }
  for (int j = 0; j < K->nh; j++) { double s = K->b[j]; for (int d = 0; d < 4; d++) s -= K->a[j][d]*x[d]; sh[j] = s; if (s <= 0) return 0; }
  return 1; }
static void barrier_path(const Body *K, const double *u, double *x, double mu0, double mumin, int nnewt) {
  double sb[MB], sh[MH];
  for (double mu = mu0; mu >= mumin; mu *= 0.1) {
    for (int it = 0; it < nnewt; it++) {
      if (!slacks(K, x, sb, sh)) return;
      double g[4], H[4][4]; memset(H, 0, sizeof H);
      for (int d = 0; d < 4; d++) g[d] = u[d];
      for (int i = 0; i < K->nb; i++) { double D[4]; for (int d = 0; d < 4; d++) D[d] = x[d]-K->c[i][d]; double is = 1.0/sb[i];
        for (int d = 0; d < 4; d++) { g[d] -= mu*2*D[d]*is; H[d][d] += mu*2*is; for (int e = 0; e < 4; e++) H[d][e] += mu*4*D[d]*D[e]*is*is; } }
      for (int j = 0; j < K->nh; j++) { double is = 1.0/sh[j];
        for (int d = 0; d < 4; d++) { g[d] -= mu*K->a[j][d]*is; for (int e = 0; e < 4; e++) H[d][e] += mu*K->a[j][d]*K->a[j][e]*is*is; } }
      double dx[4]; if (!chol4(H, g, dx)) return;
      double dec = 0; for (int d = 0; d < 4; d++) dec += g[d]*dx[d];
      double t = 1.0;
      for (int j = 0; j < K->nh; j++) { double ad = 0; for (int d = 0; d < 4; d++) ad += K->a[j][d]*dx[d]; if (ad > 0) { double tt = sh[j]/ad; if (0.9*tt < t) t = 0.9*tt; } }
      for (int i = 0; i < K->nb; i++) { double Dd = 0, dd = 0; for (int d = 0; d < 4; d++) { Dd += (x[d]-K->c[i][d])*dx[d]; dd += dx[d]*dx[d]; }
        if (dd > 0) { double tt = (-Dd + sqrt(Dd*Dd + dd*sb[i]))/dd; if (0.9*tt < t) t = 0.9*tt; } }
      for (int d = 0; d < 4; d++) x[d] += t*dx[d];
      if (dec < 1e-14*mu && t == 1.0) break;
    }
  }
}
static unsigned long long rs = 88172645463325252ULL;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0/9007199254740992.0); }
static double nrand(void) { double u = urand(), v = urand(); return sqrt(-2*log(u + 1e-300))*cos(6.283185307179586*v); }
static double minslack(const Body *K, const double *z) {
  double m = 1e300;
  for (int i = 0; i < K->nb; i++) { double v = K->r2[i]; for (int d = 0; d < 4; d++) { double t = z[d]-K->c[i][d]; v -= t*t; } if (v < m) m = v; }
  for (int j = 0; j < K->nh; j++) { double v = K->b[j], n = 0; for (int d = 0; d < 4; d++) { v -= K->a[j][d]*z[d]; n += K->a[j][d]*K->a[j][d]; } v /= sqrt(n) + 1e-300; if (v < m) m = v; }
  return m; }
// interior point: sample around hint c0 with radii rad, rad/4, rad/16, then a local hill climb of the min slack, then analytic centre.
static int interior(const Body *K, const double *c0, double rad, double *x0, int nsamp) {
  double best = minslack(K, c0); memcpy(x0, c0, sizeof(double)*4);
  double rads[3] = {rad, rad/4, rad/16};
  for (int q = 0; q < 3; q++) for (int s = 0; s < nsamp; s++) {
    double z[4], n = 0; for (int d = 0; d < 4; d++) { z[d] = nrand(); n += z[d]*z[d]; } n = sqrt(n); double rr = rads[q]*pow(urand(), 0.25);
    for (int d = 0; d < 4; d++) z[d] = c0[d] + rr*z[d]/n;
    double m = minslack(K, z); if (m > best) { best = m; memcpy(x0, z, sizeof(double)*4); } }
  // hill climb (random directions, shrinking step)
  double step = rad/8;
  for (int it = 0; it < 4000 && step > 1e-9; it++) {
    double z[4], n = 0; for (int d = 0; d < 4; d++) { z[d] = nrand(); n += z[d]*z[d]; } n = sqrt(n);
    for (int d = 0; d < 4; d++) z[d] = x0[d] + step*z[d]/n;
    double m = minslack(K, z); if (m > best) { best = m; memcpy(x0, z, sizeof(double)*4); step *= 1.2; } else step *= 0.97; }
  if (best <= 0) return 0;
  double sb[MB], sh[MH], zero[4] = {0,0,0,0}; barrier_path(K, zero, x0, 1.0, 1.0, 30);
  return slacks(K, x0, sb, sh);
}
static void load_body(Body *K, int nb, int nh, const double *C, const double *R2, const double *A, const double *B) {
  K->nb = nb; K->nh = nh;
  for (int i = 0; i < nb; i++) { for (int d = 0; d < 4; d++) K->c[i][d] = C[i*4+d]; K->r2[i] = R2[i]; }
  for (int j = 0; j < nh; j++) { for (int d = 0; d < 4; d++) K->a[j][d] = A[j*4+d]; K->b[j] = B[j]; }
}
// Pieces: npc pieces sharing the ball set (nb balls), each with nh halfspaces (pad with a = 0, b = 1). Hints c0 (npc x 4), rad (npc).
// First pass: interior points (feas[k] = 1/0, X0). Then njobs pairs (I[k], J[k]) -> out (njobs x 9): maxdist (-1 if empty), x, y.
// For I == J this is the diameter.
void pairs_maxdist(int npc, int nb, int nh, const double *C, const double *R2, const double *A, const double *B,
                   const double *c0, const double *rad, int njobs, const int *I, const int *J, int nstart, int iters,
                   unsigned long long seed, double *feas, double *X0, double *out) {
  rs = seed ? seed : 88172645463325252ULL;
  Body *K = (Body*)malloc(sizeof(Body)*npc);
  for (int k = 0; k < npc; k++) { load_body(&K[k], nb, nh, C, R2, A + k*nh*4, B + k*nh);
    feas[k] = interior(&K[k], c0 + 4*k, rad[k], X0 + 4*k, 1500); }
  for (int q = 0; q < njobs; q++) {
    int i = I[q], j = J[q]; out[9*q] = -1; if (!feas[i] || !feas[j]) continue;
    double best = 0, pair[8] = {0};
    for (int s = 0; s < nstart; s++) {
      double u[4], n = 0;
      if (s == 0 && i != j) { for (int d = 0; d < 4; d++) u[d] = X0[4*i+d] - X0[4*j+d]; } else for (int d = 0; d < 4; d++) u[d] = nrand();
      for (int d = 0; d < 4; d++) n += u[d]*u[d]; n = sqrt(n); if (n < 1e-14) continue; for (int d = 0; d < 4; d++) u[d] /= n;
      double xp[4], xm[4], w = 0, um[4];
      for (int it = 0; it < iters; it++) {
        memcpy(xp, X0 + 4*i, sizeof xp); memcpy(xm, X0 + 4*j, sizeof xm); for (int d = 0; d < 4; d++) um[d] = -u[d];
        barrier_path(&K[i], u, xp, 1.0, 1e-12, 12); barrier_path(&K[j], um, xm, 1.0, 1e-12, 12);
        double v[4]; n = 0; for (int d = 0; d < 4; d++) { v[d] = xp[d]-xm[d]; n += v[d]*v[d]; } n = sqrt(n);
        double ch = 0; if (n < 1e-14) break; for (int d = 0; d < 4; d++) { double nv = v[d]/n; ch += fabs(nv-u[d]); u[d] = nv; }
        w = n; if (ch < 1e-11) break;
      }
      if (w > best) { best = w; memcpy(pair, xp, sizeof xp); memcpy(pair+4, xm, sizeof xm); }
    }
    out[9*q] = best; memcpy(out + 9*q + 1, pair, sizeof pair);
  }
  free(K);
}
