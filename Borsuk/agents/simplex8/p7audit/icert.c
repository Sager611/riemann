// icert.c -- INDEPENDENT re-certifier for P7 boxes (agent simplex8, audit of p7cert). Own code and own formulation.
// Claim per box B (10 squared-edge deficits s = 1 - q, label 0 = cell): for every admissible s in B (5 affinely independent
// contacts, circumcentre weights > 0, r >= r0) and every direction d != 0:  Phi(d,s) = h_s(d) + h_s(-d) - ||d||_E(s) < 0,
// i.e. diam K'_0(s) < 1, K'_0 = {x : |x - p_0| <= |x - p_j| <= 1}.
// Coordinates: x = p_0 + sum gamma_j e_j (e_j = p_j - p_0), E = Gram(e), a(gamma) = eps/2 - E gamma (a_j >= 0 <=> x in cell),
// c_j(gamma) = gamma'E gamma - 2 (E gamma)_j + eps_j - 1 = |x - p_j|^2 - 1 <= 0.  h(d) = max <d, a>.
// Dual bound (any nu, theta >= 0): h(d) <= max_gamma L(gamma), L = <d + nu, a(gamma)> - sum theta_j c_j(gamma);
//   for any point g:  max L = L(g) + r'E r/(4 Theta),  r = w + 2 Theta g,  w = d + nu - 2 theta,  Theta = sum theta > 0.
// Candidates per side: Z (d <= 0 on the patch: h <= 0), Q (theta fixed, nu = nu0 - (d - d0) on near-zero a_j, g = -w/(2Theta)
// at the patch centre: exact quadratic in delta), L (Q at the centre + Lipschitz sqrt(1 - r0) ||d - d0||_E),
// V (vertex g with Z/S active sets, multipliers mu(d) = Lm d, Lm = -K^{-1}: L(g) bilinear in (d, s), residual r small).
// Norm: -||d0 + D delta||_E(s) <= -sqrt(n(s)) - u(s)'delta / sqrt(n(s)) (convexity), -sqrt(n) <= -(an + bn n) (line below
// the chord of sqrt on [n_lo, n_hi]).  All bound arithmetic in outward-rounded intervals (nextafter after each operation).
// Input: r0 minsig maxpatch nbox, then per box slo[10] shi[10].  Output: "box k ok npatch worst".
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct { double lo, hi; } V;
static double dn_(double x) { return nextafter(x, -INFINITY); }
static double up_(double x) { return nextafter(x, INFINITY); }
static V iv(double x) { V r = {x, x}; return r; }
static V ivw(double lo, double hi) { V r = {dn_(lo), up_(hi)}; return r; }
static V iad(V a, V b) { return ivw(a.lo + b.lo, a.hi + b.hi); }
static V isb(V a, V b) { return ivw(a.lo - b.hi, a.hi - b.lo); }
static V ing(V a) { V r = {-a.hi, -a.lo}; return r; }
static V imu(V a, V b) { double p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
  if (isnan(p0) || isnan(p1) || isnan(p2) || isnan(p3)) { V r = {-INFINITY, INFINITY}; return r; }
  return ivw(fmin(fmin(p0, p1), fmin(p2, p3)), fmax(fmax(p0, p1), fmax(p2, p3))); }
static V idv(V a, V b) { if (!(b.lo > 0) || !(b.hi >= b.lo)) { V r = {-INFINITY, INFINITY}; return r; }
  double p0 = a.lo / b.lo, p1 = a.lo / b.hi, p2 = a.hi / b.lo, p3 = a.hi / b.hi;
  if (isnan(p0) || isnan(p1) || isnan(p2) || isnan(p3)) { V r = {-INFINITY, INFINITY}; return r; }
  return ivw(fmin(fmin(p0, p1), fmin(p2, p3)), fmax(fmax(p0, p1), fmax(p2, p3))); }
static double mag(V a) { double m = fmax(fabs(a.lo), fabs(a.hi)); return isnan(a.lo) || isnan(a.hi) ? INFINITY : m; }
static double sqdn(double x) { return x > 0 ? dn_(sqrt(x)) : 0; }
static double squp(double x) { if (isnan(x)) return INFINITY; return up_(sqrt(x > 0 ? x : 0)); }   // NaN -> +inf (fail closed)
static double pu(double a, double b) { return up_(a + b); }            // upward sum
static double mu_(double a, double b) { return up_(a * b); }           // upward product, a, b >= 0
// ---------------- configuration
static int PI_[5][5];          // pair index of (a,b)
static double DE[10][4][4], DEPS[10][4];
static void init_cfg(void) { int k = 0; for (int a = 0; a < 5; a++) for (int b = a + 1; b < 5; b++) { PI_[a][b] = PI_[b][a] = k++; }
  memset(DE, 0, sizeof DE);
  // E_jj = 1 - s(0,j+1);  E_jl = (1 - s(0,j+1) - s(0,l+1) + s(j+1,l+1))/2
  for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) {
    if (j == l) DE[PI_[0][j + 1]][j][j] += -1.0;
    else { DE[PI_[0][j + 1]][j][l] += -0.5; DE[PI_[0][l + 1]][j][l] += -0.5; DE[PI_[j + 1][l + 1]][j][l] += 0.5; } }
  for (int k = 0; k < 10; k++) for (int j = 0; j < 4; j++) DEPS[k][j] = DE[k][j][j]; }
typedef struct { double sc[10], h[10]; V Ec[4][4]; double Ed[4][4], T[4][4], Rx; } Box;
// interval E over the whole box: Ec +- sum |DE_k| h_k
static V Ebox(const Box *B, int j, int l) { double v = 0; for (int k = 0; k < 10; k++) if (DE[k][j][l] != 0) v = pu(v, mu_(fabs(DE[k][j][l]), B->h[k]));
  return ivw(B->Ec[j][l].lo - v, B->Ec[j][l].hi + v); }
// ---------------- small dense linear algebra (double, heuristic only)
static int solve(int n, double A_[4][4], const double *b, double *x) { double M[4][5];
  for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) M[i][j] = A_[i][j]; M[i][n] = b[i]; }
  for (int c = 0; c < n; c++) { int p = c; for (int r = c + 1; r < n; r++) if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
    if (!(fabs(M[p][c]) > 1e-300)) return 0; for (int j = 0; j <= n; j++) { double t = M[c][j]; M[c][j] = M[p][j]; M[p][j] = t; }
    for (int r = 0; r < n; r++) if (r != c) { double f = M[r][c] / M[c][c]; for (int j = c; j <= n; j++) M[r][j] -= f * M[c][j]; } }
  for (int i = 0; i < n; i++) x[i] = M[i][n] / M[i][i]; return 1; }
static int inverse(double A_[4][4], double R[4][4]) { for (int j = 0; j < 4; j++) { double e[4] = {0, 0, 0, 0}, x[4]; e[j] = 1; if (!solve(4, A_, e, x)) return 0; for (int i = 0; i < 4; i++) R[i][j] = x[i]; } return 1; }
static void jacobi(double A_[4][4], double U[4][4], double lam[4]) {   // symmetric eigen-decomposition A = U diag(lam) U'
  double A[4][4]; memcpy(A, A_, sizeof A); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) U[i][j] = (i == j);
  for (int sweep = 0; sweep < 60; sweep++) { double off = 0; for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++) off += A[i][j] * A[i][j];
    if (off < 1e-30) break;
    for (int p = 0; p < 4; p++) for (int q = p + 1; q < 4; q++) { if (fabs(A[p][q]) < 1e-300) continue;
      double th = (A[q][q] - A[p][p]) / (2 * A[p][q]); double t = (th >= 0 ? 1 : -1) / (fabs(th) + sqrt(th * th + 1)); double c = 1 / sqrt(t * t + 1), s = t * c;
      for (int k = 0; k < 4; k++) { double akp = A[k][p], akq = A[k][q]; A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq; }
      for (int k = 0; k < 4; k++) { double apk = A[p][k], aqk = A[q][k]; A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk; }
      for (int k = 0; k < 4; k++) { double ukp = U[k][p], ukq = U[k][q]; U[k][p] = c * ukp - s * ukq; U[k][q] = s * ukp + c * ukq; } } }
  for (int i = 0; i < 4; i++) lam[i] = A[i][i]; }
// ---------------- barrier solver in gamma-space (heuristic): max <d, a(gamma)> s.t. a >= 0, c <= 0
static void acvals(const double E[4][4], const double *eps, const double *g, double *a, double *c) {
  double Eg[4], q = 0; for (int i = 0; i < 4; i++) { Eg[i] = 0; for (int j = 0; j < 4; j++) Eg[i] += E[i][j] * g[j]; q += g[i] * Eg[i]; }
  for (int j = 0; j < 4; j++) { a[j] = eps[j] / 2 - Eg[j]; c[j] = q - 2 * Eg[j] + eps[j] - 1; } }
static int barrier(const double E[4][4], const double *d, double *g, double *a, double *c, double *nu, double *th) {
  double eps[4], Ei[4][4], lam[4]; for (int i = 0; i < 4; i++) eps[i] = E[i][i];
  if (!inverse((double (*)[4])E, Ei)) return 0;
  for (int i = 0; i < 4; i++) { lam[i] = 0; for (int j = 0; j < 4; j++) lam[i] += Ei[i][j] * eps[j] / 2; g[i] = 0.9 * lam[i]; }
  acvals(E, eps, g, a, c); for (int j = 0; j < 4; j++) if (!(a[j] > 0 && c[j] < 0)) return 0;
  double t = 1;
  for (int outer = 0; outer < 40; outer++) {
    for (int it = 0; it < 80; it++) {
      acvals(E, eps, g, a, c);
      double grad[4], H[4][4]; double Ed[4]; for (int i = 0; i < 4; i++) { Ed[i] = 0; for (int j = 0; j < 4; j++) Ed[i] += E[i][j] * d[j]; }
      for (int i = 0; i < 4; i++) { grad[i] = t * Ed[i]; for (int j = 0; j < 4; j++) H[i][j] = 0; }   // F = -t<d,a> - sum log a - sum log(-c)
      for (int j = 0; j < 4; j++) {   // -log a_j: grad += E e_j / a_j ; hess += (E e_j)(E e_j)' / a_j^2
        for (int i = 0; i < 4; i++) { grad[i] += E[i][j] / a[j]; for (int k = 0; k < 4; k++) H[i][k] += E[i][j] * E[k][j] / (a[j] * a[j]); } }
      double Eg[4]; for (int i = 0; i < 4; i++) { Eg[i] = 0; for (int k = 0; k < 4; k++) Eg[i] += E[i][k] * g[k]; }
      for (int j = 0; j < 4; j++) {   // -log(-c_j): grad c_j = 2(E g - E e_j); grad += gc/(-c); hess += gc gc'/c^2 + 2E/(-c)
        double gc[4]; for (int i = 0; i < 4; i++) gc[i] = 2 * (Eg[i] - E[i][j]);
        for (int i = 0; i < 4; i++) { grad[i] += gc[i] / (-c[j]); for (int k = 0; k < 4; k++) H[i][k] += gc[i] * gc[k] / (c[j] * c[j]) + 2 * E[i][k] / (-c[j]); } }
      double mg[4], dx[4]; for (int i = 0; i < 4; i++) mg[i] = -grad[i];
      if (!solve(4, H, mg, dx)) break;
      double dec = 0; for (int i = 0; i < 4; i++) dec += grad[i] * (-dx[i]);
      if (dec < 1e-13) break;
      double st = dec > 0.25 ? 1 / (1 + sqrt(dec)) : 1, gn[4], an[4], cn[4]; int ok = 0;
      for (int ls = 0; ls < 60; ls++) { for (int i = 0; i < 4; i++) gn[i] = g[i] + st * dx[i]; acvals(E, eps, gn, an, cn);
        int f = 1; for (int j = 0; j < 4; j++) if (!(an[j] > 0 && cn[j] < 0)) f = 0; if (f) { ok = 1; break; } st *= 0.5; }
      if (!ok) break; memcpy(g, gn, sizeof gn);
    }
    if (t > 1e11) break; t *= 6;
  }
  acvals(E, eps, g, a, c); for (int j = 0; j < 4; j++) { nu[j] = 1 / (t * a[j]); th[j] = 1 / (t * (-c[j])); }
  return 1; }
// ---------------- candidate representation: value <= c0 + sum_k cs_k ds_k + sum_i bd_i(s) delta_i + delta'Q(s)delta + lip*||D delta||_E + extra
typedef struct { int ok, kind; V c0; V cs[10]; V bd[3]; V Q[3][3]; double lip, extra; } Cand;
static void cand_zero(Cand *C) { memset(C, 0, sizeof *C); C->ok = 1; C->kind = 0; for (int k = 0; k < 10; k++) C->cs[k] = iv(0); C->c0 = iv(0);
  for (int i = 0; i < 3; i++) { C->bd[i] = iv(0); for (int m = 0; m < 3; m++) C->Q[i][m] = iv(0); } }
// interval quadratic forms
static V qE(const V M[4][4], const V *x, const V *y) { V s = iv(0); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) s = iad(s, imu(x[i], imu(M[i][j], y[j]))); return s; }
static V qD(const double M[4][4], const V *x, const V *y) { V s = iv(0); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) if (M[i][j] != 0) s = iad(s, imu(x[i], imu(iv(M[i][j]), y[j]))); return s; }
static V dotv(const V *x, const V *y) { V s = iv(0); for (int i = 0; i < 4; i++) s = iad(s, imu(x[i], y[i])); return s; }
static V dotd(const double *x, const V *y) { V s = iv(0); for (int i = 0; i < 4; i++) if (x[i] != 0) s = iad(s, imu(iv(x[i]), y[i])); return s; }
// widen an affine-in-s interval quantity: centre value + sum_k |coef_k| h_k
static V aff(V c, const V *ck, const Box *B) { double v = 0; for (int k = 0; k < 10; k++) v = pu(v, mu_(mag(ck[k]), B->h[k])); return ivw(c.lo - v, c.hi + v); }
// Q and L candidates from multipliers (nu0, th) at side direction d0 (interval), D = side delta-columns (4x3 doubles)
static void cand_QL(const Box *B, const V *d0, const double D[4][3], double sig, const double *a, const double *nu0, const double *th, Cand *Qc, Cand *Lc) {
  Qc->ok = Lc->ok = 0;
  V Th = iv(0); for (int j = 0; j < 4; j++) { if (!(th[j] >= 0 && nu0[j] >= 0)) return; Th = iad(Th, iv(th[j])); }
  if (!(Th.lo > 1e-300)) return;
  double P[4]; for (int j = 0; j < 4; j++) { P[j] = 1; if (a[j] < 1e-6) { double r = 0; for (int i = 0; i < 3; i++) r = pu(r, mu_(fabs(D[j][i]), sig)); if (nu0[j] >= r * (1 + 1e-9)) P[j] = 0; } }
  V w0[4]; for (int j = 0; j < 4; j++) w0[j] = isb(iad(d0[j], iv(nu0[j])), iv(2 * th[j]));
  V Th4 = imu(iv(4), Th), Th2 = imu(iv(2), Th);
  memset(Qc, 0, sizeof *Qc); memset(Lc, 0, sizeof *Lc);
  V epsc[4]; for (int j = 0; j < 4; j++) epsc[j] = B->Ec[j][j];
  V c0 = iad(iad(idv(qE(B->Ec, w0, w0), Th4), idv(dotv(epsc, w0), iv(2))), Th);
  Qc->c0 = Lc->c0 = c0;
  for (int k = 0; k < 10; k++) { V v = iad(idv(qD(DE[k], w0, w0), Th4), idv(dotd(DEPS[k], w0), iv(2))); Qc->cs[k] = Lc->cs[k] = v; }
  // bd_i(s) = sum_j P_j D_ji [ (E(s) w0)_j / (2 Th) + eps_j(s)/2 ]  over the box
  for (int i = 0; i < 3; i++) { V cen = iv(0), ck[10]; for (int k = 0; k < 10; k++) ck[k] = iv(0);
    for (int j = 0; j < 4; j++) { if (P[j] == 0 || D[j][i] == 0) continue;
      V Ew = iv(0); for (int l = 0; l < 4; l++) Ew = iad(Ew, imu(B->Ec[j][l], w0[l]));
      V tj = iad(idv(Ew, Th2), idv(B->Ec[j][j], iv(2))); cen = iad(cen, imu(iv(D[j][i]), tj));
      for (int k = 0; k < 10; k++) { V e = iv(0); for (int l = 0; l < 4; l++) if (DE[k][j][l] != 0) e = iad(e, imu(iv(DE[k][j][l]), w0[l]));
        V tk = iad(idv(e, Th2), iv(DEPS[k][j] / 2)); ck[k] = iad(ck[k], imu(iv(D[j][i]), tk)); } }
    Qc->bd[i] = aff(cen, ck, B); Lc->bd[i] = iv(0); }
  // Q(s) = (P D)' E(s) (P D) / (4 Th) over the box
  for (int i = 0; i < 3; i++) for (int m = 0; m < 3; m++) { V s = iv(0);
    for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) if (P[j] != 0 && P[l] != 0 && D[j][i] != 0 && D[l][m] != 0) s = iad(s, imu(iv(D[j][i]), imu(Ebox(B, j, l), iv(D[l][m]))));
    Qc->Q[i][m] = idv(s, Th4); Lc->Q[i][m] = iv(0); }
  Qc->lip = 0; Lc->lip = B->Rx; Qc->ok = Lc->ok = 1; Qc->kind = 1; Lc->kind = 2;
}
// V candidate: vertex g with active sets Zs (a_j = 0) and Ss (c_j = 0), multipliers mu(d) = Lm d >= 0 on the patch
static void cand_V(const Box *B, const V *d0, const double D[4][3], double sig, const double *g0, const double *a, const double *c, Cand *Vc) {
  Vc->ok = 0; int inZ[4], inS[4], nz = 0, ns = 0;
  for (int j = 0; j < 4; j++) { inZ[j] = a[j] < 1e-7; inS[j] = !inZ[j] && (-c[j]) < 1e-7; nz += inZ[j]; ns += inS[j]; }
  if (nz + ns != 4 || ns == 0) return;
  // polish g: Newton on a_j(g) = 0 (Z), c_j(g) = 0 (S) with E = Ed
  double g[4]; memcpy(g, g0, sizeof g); double eps[4]; for (int j = 0; j < 4; j++) eps[j] = B->Ed[j][j];
  for (int it = 0; it < 8; it++) { double av[4], cv[4], F[4], J[4][4], Eg[4]; acvals(B->Ed, eps, g, av, cv);
    for (int i = 0; i < 4; i++) { Eg[i] = 0; for (int k = 0; k < 4; k++) Eg[i] += B->Ed[i][k] * g[k]; }
    for (int j = 0; j < 4; j++) { if (inZ[j]) { F[j] = av[j]; for (int k = 0; k < 4; k++) J[j][k] = -B->Ed[j][k]; }
      else { F[j] = cv[j]; for (int k = 0; k < 4; k++) J[j][k] = 2 * (Eg[k] - B->Ed[k][j]); } }
    double mF[4], dg[4]; for (int j = 0; j < 4; j++) mF[j] = -F[j]; if (!solve(4, J, mF, dg)) break; for (int k = 0; k < 4; k++) g[k] += dg[k]; }
  // K columns: e_j (Z), 2(g - e_j) (S); Lm = -K^{-1}
  double K[4][4], Ki[4][4], Lm[4][4]; for (int j = 0; j < 4; j++) for (int i = 0; i < 4; i++) K[i][j] = inZ[j] ? (i == j) : 2 * (g[i] - (i == j));
  if (!inverse(K, Ki)) return; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) Lm[i][j] = -Ki[i][j];
  // mu(d) = Lm d >= 0 on the patch; Theta(d) = sum_S mu_j >= Thmin > 0
  V LmD[4][3]; double dmu[4]; V mu0[4];
  for (int j = 0; j < 4; j++) { mu0[j] = iv(0); for (int l = 0; l < 4; l++) mu0[j] = iad(mu0[j], imu(iv(Lm[j][l]), d0[l]));
    dmu[j] = 0; for (int i = 0; i < 3; i++) { V t = iv(0); for (int l = 0; l < 4; l++) t = iad(t, imu(iv(Lm[j][l]), iv(D[l][i]))); LmD[j][i] = t; dmu[j] = pu(dmu[j], mu_(mag(t), sig)); }
    if (!(dn_(mu0[j].lo - dmu[j]) >= 0)) return; }
  V Th0 = iv(0); double dTh = 0; for (int j = 0; j < 4; j++) if (inS[j]) { Th0 = iad(Th0, mu0[j]); dTh = pu(dTh, dmu[j]); }
  double Thmin = dn_(Th0.lo - dTh); if (!(Thmin > 1e-12)) return;
  // psi(s) = a(g;s) + Lm' phi(g;s), phi_j = a_j(g;s) (Z), -c_j(g;s) (S); all affine in s (exact for this g)
  V gI[4]; for (int i = 0; i < 4; i++) gI[i] = iv(g[i]);
  V ac[4], cc[4], ak[10][4], ck[10][4];
  V Egc[4]; for (int i = 0; i < 4; i++) { Egc[i] = iv(0); for (int l = 0; l < 4; l++) Egc[i] = iad(Egc[i], imu(B->Ec[i][l], gI[l])); }
  V gEg = dotv(gI, Egc);
  for (int j = 0; j < 4; j++) { ac[j] = isb(idv(B->Ec[j][j], iv(2)), Egc[j]); cc[j] = isb(iad(isb(gEg, imu(iv(2), Egc[j])), B->Ec[j][j]), iv(1)); }
  for (int k = 0; k < 10; k++) { V Egk[4]; for (int i = 0; i < 4; i++) { Egk[i] = iv(0); for (int l = 0; l < 4; l++) if (DE[k][i][l] != 0) Egk[i] = iad(Egk[i], imu(iv(DE[k][i][l]), gI[l])); }
    V gEgk = dotv(gI, Egk);
    for (int j = 0; j < 4; j++) { ak[k][j] = isb(iv(DEPS[k][j] / 2), Egk[j]); ck[k][j] = iad(isb(gEgk, imu(iv(2), Egk[j])), iv(DEPS[k][j])); } }
  V psic[4], psik[10][4];
  for (int i = 0; i < 4; i++) { V s = ac[i]; for (int j = 0; j < 4; j++) { V ph = inZ[j] ? ac[j] : ing(cc[j]); s = iad(s, imu(iv(Lm[j][i]), ph)); } psic[i] = s;
    for (int k = 0; k < 10; k++) { V t = ak[k][i]; for (int j = 0; j < 4; j++) { V ph = inZ[j] ? ak[k][j] : ing(ck[k][j]); t = iad(t, imu(iv(Lm[j][i]), ph)); } psik[k][i] = t; } }
  memset(Vc, 0, sizeof *Vc);
  Vc->c0 = dotv(d0, psic); for (int k = 0; k < 10; k++) Vc->cs[k] = dotv(d0, psik[k]);
  for (int i = 0; i < 3; i++) { V cen = iv(0), cki[10]; for (int j = 0; j < 4; j++) cen = iad(cen, imu(iv(D[j][i]), psic[j]));
    for (int k = 0; k < 10; k++) { cki[k] = iv(0); for (int j = 0; j < 4; j++) cki[k] = iad(cki[k], imu(iv(D[j][i]), psik[k][j])); }
    Vc->bd[i] = aff(cen, cki, B); for (int m = 0; m < 3; m++) Vc->Q[i][m] = iv(0); }
  // residual r_d = (I + K Lm) d ;  extra >= r'E r / (4 Thmin) over patch x box
  // exact K: column j = e_j (Z) or 2(g - e_j) (S), enclosed in intervals (g[i] - 1 need not be a double)
  V KI[4][4]; for (int i = 0; i < 4; i++) for (int l = 0; l < 4; l++) KI[i][l] = inZ[l] ? iv(i == l ? 1.0 : 0.0) : imu(iv(2.0), isb(iv(g[i]), iv(i == l ? 1.0 : 0.0)));
  double Nr[4][4]; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { V s = iv(i == j ? 1.0 : 0.0); for (int l = 0; l < 4; l++) s = iad(s, imu(KI[i][l], iv(Lm[l][j]))); Nr[i][j] = mag(s); }
  double dmax[4]; for (int l = 0; l < 4; l++) { double v = mag(d0[l]); for (int i = 0; i < 3; i++) v = pu(v, mu_(fabs(D[l][i]), sig)); dmax[l] = v; }
  double rs = 0; for (int i = 0; i < 4; i++) { double ri = 0; for (int l = 0; l < 4; l++) ri = pu(ri, mu_(Nr[i][l], dmax[l])); rs = pu(rs, ri); }
  double em = 0; for (int i = 0; i < 4; i++) for (int l = 0; l < 4; l++) em = fmax(em, mag(Ebox(B, i, l)));
  Vc->extra = up_(mu_(mu_(rs, rs), em) / (4 * Thmin)); Vc->lip = 0; Vc->ok = 1; Vc->kind = 3;
}
// ---------------- combine two side candidates with the norm term
static double combine(const Box *B, const Cand *P, const Cand *M, const V *d0, const double D[4][3], double sig) {
  // n(s) = d0' E(s) d0 (affine), u(s) = D' E(s) d0
  V nc = qE(B->Ec, d0, d0); V nk[10]; double dnv = 0; for (int k = 0; k < 10; k++) { nk[k] = qD(DE[k], d0, d0); dnv = pu(dnv, mu_(mag(nk[k]), B->h[k])); }
  double nlo = dn_(nc.lo - dnv), nhi = pu(nc.hi, dnv); if (!(nlo > 0) || !isfinite(nlo) || !isfinite(nhi) || !(nhi >= nlo)) return INFINITY;
  double slo = sqdn(nlo), shi = squp(nhi);
  double bn = 1 / (sqrt(nlo) + sqrt(nhi));                       // any slope; the line an + bn n lies below sqrt on [nlo, nhi]
  double an = fmin(dn_(slo - mu_(bn, nhi > 0 ? nlo : 0)), dn_(sqdn(nhi) - mu_(bn, nhi)));
  // NB: an + bn n <= sqrt(n) at n = nlo and n = nhi (with rounding toward smaller an), hence on [nlo, nhi] (sqrt concave)
  if (!isfinite(an) || !isfinite(bn)) return INFINITY;
  V tot = isb(iad(P->c0, M->c0), iad(iv(an), imu(iv(bn), nc)));
  double t = tot.hi;
  for (int k = 0; k < 10; k++) { V v = isb(iad(P->cs[k], M->cs[k]), imu(iv(bn), nk[k])); t = pu(t, mu_(mag(v), B->h[k])); }
  t = pu(t, pu(P->extra, M->extra));
  if (sig > 0) {
    for (int i = 0; i < 3; i++) { V uc = iv(0); double du = 0;
      for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) if (D[j][i] != 0) uc = iad(uc, imu(iv(D[j][i]), imu(B->Ec[j][l], d0[l])));
      for (int k = 0; k < 10; k++) { V e = iv(0); for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) if (DE[k][j][l] != 0 && D[j][i] != 0) e = iad(e, imu(imu(iv(D[j][i]), iv(DE[k][j][l])), d0[l])); du = pu(du, mu_(mag(e), B->h[k])); }
      V u = ivw(uc.lo - du, uc.hi + du); V gi = idv(u, ivw(slo, shi)); if (u.lo < 0 || u.hi > 0) { V g1 = idv(u, iv(slo)), g2 = idv(u, iv(shi)); gi = ivw(fmin(g1.lo, g2.lo), fmax(g1.hi, g2.hi)); }
      V df = isb(iad(P->bd[i], M->bd[i]), gi); t = pu(t, mu_(mag(df), sig)); }
    double cq = 0; for (int i = 0; i < 3; i++) for (int m = 0; m < 3; m++) cq = pu(cq, mag(iad(P->Q[i][m], M->Q[i][m])));
    t = pu(t, mu_(cq, mu_(sig, sig)));
    double lip = pu(P->lip, M->lip);
    if (lip > 0) { double nd = 0; for (int i = 0; i < 3; i++) for (int m = 0; m < 3; m++) { V s = iv(0);
        for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) if (D[j][i] != 0 && D[l][m] != 0) s = iad(s, imu(iv(D[j][i]), imu(Ebox(B, j, l), iv(D[l][m]))));
        nd = pu(nd, mag(s)); }
      t = pu(t, mu_(lip, mu_(sig, squp(nd)))); }
  }
  if (!(t < INFINITY)) return INFINITY;   // NaN or +inf: reject
  return t;
}
typedef struct { double v[4], s; int ax; } Patch;
static int DBG = 0;
static double patch_bound(const Box *B, const Patch *p) {
  int fr[3], q = 0; for (int i = 0; i < 4; i++) if (i != p->ax) fr[q++] = i;
  V d0[4]; double d0m[4]; for (int j = 0; j < 4; j++) { V s = iv(0); for (int i = 0; i < 4; i++) s = iad(s, imu(iv(B->T[j][i]), iv(p->v[i]))); d0[j] = s; d0m[j] = 0.5 * (s.lo + s.hi); }
  double Dp[4][3], Dm[4][3]; for (int j = 0; j < 4; j++) for (int i = 0; i < 3; i++) { Dp[j][i] = B->T[j][fr[i]]; Dm[j][i] = -B->T[j][fr[i]]; }
  V md0[4]; double mdm[4]; for (int j = 0; j < 4; j++) { md0[j] = ing(d0[j]); mdm[j] = -d0m[j]; }
  Cand Cp[5], Cm[5];
  for (int side = 0; side < 2; side++) { Cand *C = side == 0 ? Cp : Cm; const V *dd = side == 0 ? d0 : md0; double (*Dd)[3] = side == 0 ? Dp : Dm; const double *dm = side == 0 ? d0m : mdm;
    for (int x = 0; x < 5; x++) C[x].ok = 0;
    // P (positive part): h(d) <= Rx sum_j max(d_j, 0) over the patch (valid for admissible s; all leaves have s >= 0)
    { double sp = 0; for (int j = 0; j < 4; j++) { double v = dd[j].hi; for (int i = 0; i < 3; i++) v = pu(v, mu_(fabs(Dd[j][i]), p->s)); if (v > 0) sp = pu(sp, v); }
      cand_zero(&C[4]); C[4].kind = 4; C[4].c0 = iv(mu_(B->Rx, sp)); }
    // Z: d <= 0 on the patch
    int neg = 1; for (int j = 0; j < 4; j++) { double v = dd[j].hi; for (int i = 0; i < 3; i++) v = pu(v, mu_(fabs(Dd[j][i]), p->s)); if (!(v <= 0)) neg = 0; }
    if (neg) { cand_zero(&C[0]); continue; }
    double g[4], a[4], c[4], nu[4], th[4];
    if (!barrier(B->Ed, dm, g, a, c, nu, th)) continue;
    cand_QL(B, dd, Dd, p->s, a, nu, th, &C[1], &C[2]);
    cand_V(B, dd, Dd, p->s, g, a, c, &C[3]);
  }
  double best = INFINITY;
  for (int x = 0; x < 5; x++) if (Cp[x].ok) for (int y = 0; y < 5; y++) if (Cm[y].ok) { double b = combine(B, &Cp[x], &Cm[y], d0, Dp, p->s); if (DBG) fprintf(stderr, "   cand %d %d bound %.6g\n", x, y, b); if (b < best) best = b; }
  if (DBG) { fprintf(stderr, "patch ax %d v %.4f %.4f %.4f %.4f s %.5f best %.6g okP %d%d%d%d%d okM %d%d%d%d%d\n", p->ax, p->v[0], p->v[1], p->v[2], p->v[3], p->s, best, Cp[0].ok, Cp[1].ok, Cp[2].ok, Cp[3].ok, Cp[4].ok, Cm[0].ok, Cm[1].ok, Cm[2].ok, Cm[3].ok, Cm[4].ok); }
  return best;
}
static int setup(Box *B, const double *lo, const double *hi, double r0) {
  for (int k = 0; k < 10; k++) { B->sc[k] = 0.5 * (lo[k] + hi[k]); B->h[k] = up_(fmax(B->sc[k] - lo[k], hi[k] - B->sc[k])); }
  for (int j = 0; j < 4; j++) for (int l = 0; l < 4; l++) { V e = iv(j == l ? 1.0 : 0.5); for (int k = 0; k < 10; k++) if (DE[k][j][l] != 0) e = iad(e, imu(iv(DE[k][j][l]), iv(B->sc[k]))); B->Ec[j][l] = e; B->Ed[j][l] = 0.5 * (e.lo + e.hi); }
  double U[4][4], lam[4]; jacobi(B->Ed, U, lam); for (int i = 0; i < 4; i++) if (!(lam[i] > 0)) return 0;
  double S[4][4]; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { double t = 0, s = 0; for (int k = 0; k < 4; k++) { t += U[i][k] * U[j][k] / sqrt(lam[k]); s += U[i][k] * U[j][k] * sqrt(lam[k]); } B->T[i][j] = t; S[i][j] = s; }
  // T invertible: || S T - I ||_F < 1/2 (rigorous)
  double fr = 0; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { V s = iv(i == j ? -1.0 : 0.0); for (int k = 0; k < 4; k++) s = iad(s, imu(iv(S[i][k]), iv(B->T[k][j]))); fr = pu(fr, mu_(mag(s), mag(s))); }
  if (!(squp(fr) < 0.5)) return 0;
  B->Rx = squp(isb(iv(1), iv(dn_(r0))).hi);
  return 1;
}
int main(void) {
  init_cfg(); double r0, minsig; long maxp; int nbox; { const char *e = getenv("ICDBG"); if (e) DBG = atoi(e); }
  if (scanf("%lf %lf %ld %d", &r0, &minsig, &maxp, &nbox) != 4) return 1;
  if (!(minsig >= 0x1p-40) || !(r0 > 0.375 && r0 < 0.5)) return 1;   // patch centres/half-widths stay exact (dyadic, >= 2^-41); 3/8 < r0
  for (int b = 0; b < nbox; b++) {
    double lo[10], hi[10]; for (int k = 0; k < 10; k++) if (scanf("%lf", &lo[k]) != 1) return 1; for (int k = 0; k < 10; k++) if (scanf("%lf", &hi[k]) != 1) return 1;
    Box B; if (!setup(&B, lo, hi, r0)) { printf("box %d 0 0 setupfail\n", b); fflush(stdout); continue; }
    if (DBG == 2) { for (int ax = 0; ax < 4; ax++) for (int sg = -1; sg <= 1; sg += 2) for (int t = 0; t < 3; t++) { Patch P; for (int i = 0; i < 4; i++) P.v[i] = (i == ax) ? sg : 0.37 * (t - 1) * (i + 1) / 4.0; P.ax = ax; P.s = 0; patch_bound(&B, &P); } return 0; }
    long cap = 1 << 14, top = 0, n = 0; Patch *st = malloc(sizeof(Patch) * cap); int ok = 1; double worst = -INFINITY;
    for (int ax = 0; ax < 4; ax++) for (int sg = -1; sg <= 1; sg += 2) { Patch P; for (int i = 0; i < 4; i++) P.v[i] = 0; P.v[ax] = sg; P.s = 1.0; P.ax = ax; st[top++] = P; }
    while (top > 0) { Patch P = st[--top]; n++; if (n > maxp) { ok = 0; break; }
      double bnd = patch_bound(&B, &P);
      if (bnd < 0) { if (bnd > worst) worst = bnd; continue; }
      if (P.s <= minsig) { ok = 0; worst = bnd; break; }
      if (top + 8 >= cap) { cap *= 2; st = realloc(st, sizeof(Patch) * cap); }
      double hs = P.s / 2; for (int a = 0; a < 8; a++) { Patch C = P; C.s = hs; int t = 0; for (int i = 0; i < 4; i++) if (i != P.ax) { C.v[i] = P.v[i] + (((a >> t) & 1) ? hs : -hs); t++; } st[top++] = C; } }
    free(st);
    printf("box %d %d %ld %.9g\n", b, ok, n, worst); fflush(stdout);
  }
  return 0;
}
