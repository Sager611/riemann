// fastdiam.c — numerical diameter lower bounds of bodies {|x-c_i|^2 <= r2_i} ∩ {a_j.x <= b_j} in R^4 (agent low5).
// Support points by a log-barrier Newton method; diameter by alternating support points from several starts. NUMERICAL ONLY.
#include <math.h>
#include <string.h>
#include <stdlib.h>
#define MB 160
#define MH 24
typedef struct { int nb, nh; double c[MB][4], r2[MB], a[MH][4], b[MH]; } Body;
static int chol4(double H[4][4], double g[4], double x[4]) { // solve H x = g, H SPD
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
// maximise <u,x> + mu * sum log slacks (u may be 0 -> analytic centre). x in/out strictly feasible.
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
      double dx[4]; if (!chol4(H, g, dx)) return;   // ascent: x += H^{-1} g  (H here = -Hessian, SPD)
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
// find a strictly interior point: sample from ball(c0, rad); return 1 if found
static int interior(const Body *K, const double *c0, double rad, double *x0, int nsamp) {
  double best = -1e300, sb[MB], sh[MH];
  for (int s = 0; s < nsamp; s++) { double z[4], n = 0; for (int d = 0; d < 4; d++) { z[d] = nrand(); n += z[d]*z[d]; } n = sqrt(n); double rr = rad*pow(urand(), 0.25);
    for (int d = 0; d < 4; d++) z[d] = c0[d] + rr*z[d]/n;
    double m = 1e300; for (int i = 0; i < K->nb; i++) { double v = K->r2[i]; for (int d = 0; d < 4; d++) { double t = z[d]-K->c[i][d]; v -= t*t; } if (v < m) m = v; }
    for (int j = 0; j < K->nh; j++) { double v = K->b[j]; for (int d = 0; d < 4; d++) v -= K->a[j][d]*z[d]; if (v < m) m = v; }
    if (m > best) { best = m; memcpy(x0, z, sizeof(double)*4); } }
  if (best <= 0) return 0;
  double zero[4] = {0,0,0,0}; barrier_path(K, zero, x0, 1.0, 1.0, 30);  // analytic centre
  return slacks(K, x0, sb, sh);
}
// diameter lower bound by alternating supports. out[0] = width, out[1..4] = x+, out[5..8] = x-.
static double diam1(const Body *K, const double *xc, int nstart, int iters, double *best_pair) {
  double best = 0;
  for (int s = 0; s < nstart; s++) {
    double u[4], n = 0; for (int d = 0; d < 4; d++) { u[d] = nrand(); n += u[d]*u[d]; } n = sqrt(n); for (int d = 0; d < 4; d++) u[d] /= n;
    double xp[4], xm[4], w = 0, um[4];
    for (int it = 0; it < iters; it++) {
      memcpy(xp, xc, sizeof xp); memcpy(xm, xc, sizeof xm); for (int d = 0; d < 4; d++) um[d] = -u[d];
      barrier_path(K, u, xp, 1.0, 1e-12, 12); barrier_path(K, um, xm, 1.0, 1e-12, 12);
      double v[4]; n = 0; for (int d = 0; d < 4; d++) { v[d] = xp[d]-xm[d]; n += v[d]*v[d]; } n = sqrt(n);
      double ch = 0; if (n < 1e-14) break; for (int d = 0; d < 4; d++) { double nv = v[d]/n; ch += fabs(nv-u[d]); u[d] = nv; }
      w = n; if (ch < 1e-11) break;
    }
    if (w > best) { best = w; if (best_pair) { memcpy(best_pair, xp, sizeof xp); memcpy(best_pair+4, xm, sizeof xm); } }
  }
  return best;
}
// API: nbody bodies with nb balls, nh halfspaces each, flattened arrays. c0/rad: sampling ball for interior points.
// out (nbody x 9): width, x+, x- ; width = -1 if no interior point found.
void diam_bodies(int nbody, int nb, int nh, const double *C, const double *R2, const double *A, const double *Bv,
                 const double *c0, double rad, int nstart, int iters, unsigned long long seed, double *out) {
  rs = seed ? seed : 88172645463325252ULL;
  for (int k = 0; k < nbody; k++) {
    Body K; K.nb = nb; K.nh = nh;
    for (int i = 0; i < nb; i++) { for (int d = 0; d < 4; d++) K.c[i][d] = C[(k*nb+i)*4+d]; K.r2[i] = R2[k*nb+i]; }
    for (int j = 0; j < nh; j++) { for (int d = 0; d < 4; d++) K.a[j][d] = A[(k*nh+j)*4+d]; K.b[j] = Bv[k*nh+j]; }
    double xc[4], pair[8] = {0};
    if (!interior(&K, c0 + 4*k, rad, xc, 2000)) { out[9*k] = -1; continue; }
    out[9*k] = diam1(&K, xc, nstart, iters, pair); memcpy(out + 9*k + 1, pair, sizeof pair);
  }
}

// As diam_bodies, but with k_init initial directions per body (U0: nbody x k_init x 4) tried before nstart random starts.
void diam_bodies2(int nbody, int nb, int nh, const double *C, const double *R2, const double *A, const double *Bv,
                  const double *c0, double rad, int k_init, const double *U0, int nstart, int iters, unsigned long long seed, double *out) {
  rs = seed ? seed : 88172645463325252ULL;
  for (int k = 0; k < nbody; k++) {
    Body K; K.nb = nb; K.nh = nh;
    for (int i = 0; i < nb; i++) { for (int d = 0; d < 4; d++) K.c[i][d] = C[(k*nb+i)*4+d]; K.r2[i] = R2[k*nb+i]; }
    for (int j = 0; j < nh; j++) { for (int d = 0; d < 4; d++) K.a[j][d] = A[(k*nh+j)*4+d]; K.b[j] = Bv[k*nh+j]; }
    double xc[4], pair[8] = {0}, best = 0;
    if (!interior(&K, c0 + 4*k, rad, xc, 2000)) { out[9*k] = -1; continue; }
    for (int s = 0; s < k_init + nstart; s++) {
      double u[4], n = 0;
      if (s < k_init) for (int d = 0; d < 4; d++) u[d] = U0[(k*k_init + s)*4 + d]; else for (int d = 0; d < 4; d++) u[d] = nrand();
      for (int d = 0; d < 4; d++) n += u[d]*u[d]; n = sqrt(n); if (n < 1e-14) continue; for (int d = 0; d < 4; d++) u[d] /= n;
      double xp[4], xm[4], w = 0, um[4];
      for (int it = 0; it < iters; it++) {
        memcpy(xp, xc, sizeof xp); memcpy(xm, xc, sizeof xm); for (int d = 0; d < 4; d++) um[d] = -u[d];
        barrier_path(&K, u, xp, 1.0, 1e-12, 12); barrier_path(&K, um, xm, 1.0, 1e-12, 12);
        double v[4]; n = 0; for (int d = 0; d < 4; d++) { v[d] = xp[d]-xm[d]; n += v[d]*v[d]; } n = sqrt(n);
        double ch = 0; if (n < 1e-14) break; for (int d = 0; d < 4; d++) { double nv = v[d]/n; ch += fabs(nv-u[d]); u[d] = nv; }
        w = n; if (ch < 1e-11) break;
      }
      if (w > best) { best = w; memcpy(pair, xp, sizeof xp); memcpy(pair+4, xm, sizeof xm); }
    }
    out[9*k] = best; memcpy(out + 9*k + 1, pair, sizeof pair);
  }
}

// Max distance between two bodies A, B (same ball set, different halfspace sets; padded rows a=0,b=1 allowed), alternating supports.
// njobs jobs; C (njobs x nb x 4), R2 (njobs x nb), AA (njobs x nh x 4), BA (njobs x nh), AB, BB likewise for body B.
// out (njobs x 9): maxdist (-1 if a body has no interior point), x in A, y in B.
void maxdist2(int njobs, int nb, int nh, const double *C, const double *R2, const double *AA, const double *BA, const double *AB, const double *BB,
              const double *c0, double rad, int nstart, int iters, unsigned long long seed, double *out) {
  rs = seed ? seed : 88172645463325252ULL;
  for (int k = 0; k < njobs; k++) {
    Body KA, KB; KA.nb = KB.nb = nb; KA.nh = KB.nh = nh;
    for (int i = 0; i < nb; i++) { for (int d = 0; d < 4; d++) { KA.c[i][d] = KB.c[i][d] = C[(k*nb+i)*4+d]; } KA.r2[i] = KB.r2[i] = R2[k*nb+i]; }
    for (int j = 0; j < nh; j++) { for (int d = 0; d < 4; d++) { KA.a[j][d] = AA[(k*nh+j)*4+d]; KB.a[j][d] = AB[(k*nh+j)*4+d]; } KA.b[j] = BA[k*nh+j]; KB.b[j] = BB[k*nh+j]; }
    double xa[4], xb[4], best = 0, pair[8] = {0};
    if (!interior(&KA, c0 + 4*k, rad, xa, 3000) || !interior(&KB, c0 + 4*k, rad, xb, 3000)) { out[9*k] = -1; continue; }
    for (int s = 0; s < nstart; s++) {
      double u[4], n = 0;
      if (s == 0) { for (int d = 0; d < 4; d++) u[d] = xa[d] - xb[d]; } else for (int d = 0; d < 4; d++) u[d] = nrand();
      for (int d = 0; d < 4; d++) n += u[d]*u[d]; n = sqrt(n); if (n < 1e-14) continue; for (int d = 0; d < 4; d++) u[d] /= n;
      double xp[4], xm[4], w = 0, um[4];
      for (int it = 0; it < iters; it++) {
        memcpy(xp, xa, sizeof xp); memcpy(xm, xb, sizeof xm); for (int d = 0; d < 4; d++) um[d] = -u[d];
        barrier_path(&KA, u, xp, 1.0, 1e-12, 12); barrier_path(&KB, um, xm, 1.0, 1e-12, 12);
        double v[4]; n = 0; for (int d = 0; d < 4; d++) { v[d] = xp[d]-xm[d]; n += v[d]*v[d]; } n = sqrt(n);
        double ch = 0; if (n < 1e-14) break; for (int d = 0; d < 4; d++) { double nv = v[d]/n; ch += fabs(nv-u[d]); u[d] = nv; }
        w = n; if (ch < 1e-11) break;
      }
      if (w > best) { best = w; memcpy(pair, xp, sizeof xp); memcpy(pair+4, xm, sizeof xm); }
    }
    out[9*k] = best; memcpy(out + 9*k + 1, pair, sizeof pair);
  }
}
