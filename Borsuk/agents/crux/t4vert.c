// t4vert.c -- certifier for the type-4 cap rule by the vertex reduction (agent crux).
// Setting: contacts q_1..q_4 in the hyperplane z = 0 of R^4 = R^3 x R, |q_a|^2 = r, circumcentre 0, s_ab = 1 - |q_a - q_b|^2 >= 0.
// Coordinates: x = (y, z), y = q_1 + sum_j g_j e_j (e_j = q_{j+1} - q_1), a_j = eps_j/2 - (E g)_j = <y, q_1 - q_{j+1}>, E = Gram(e_j)
// (affine in s), eps = diag E.  |x - x'|^2 = (a - a')' E^{-1} (a - a') + (z - z')^2, dual norm N(d, dz) = sqrt(d'E d + dz^2).
// Omega = B(0, sqrt r) cap_b B(q_b, 1):  S0: <g, eps> - g'E g - z^2 >= 0,  S1: 1 - g'E g - z^2 >= 0,
//   S_{j+1}: 1 - g'E g + 2 (E g)_j - eps_j - z^2 >= 0 (j = 1..3).
// Cells: CYL (cylinder of q_1): Omega cap {a >= 0} cap {C <= z <= ZT};  CAP: Omega cap {z <= C}.  (ZT = 1/2: frame bit.)
// Dual bound, multipliers th0..th4 >= 0 (Theta = sum > 0), nu >= 0 (bisectors), mu_t, mu_c >= 0 (z <= ZT, z >= C or z <= C):
//   h(d,dz) <= G = [w'E w - 2 th0 <w,eps> + th0^2 F + zeta^2]/(4 Theta) + <d + nu, eps>/2 + th1 + sum_j th_{j+1}(1 - eps_j) + K_z,
//   w = d + nu - 2 (th2,th3,th4), F = eps' E^{-1} eps (= 4 r), zeta = dz - mu_up + mu_lo, K_z = sum mu_up*b_up - sum mu_lo*b_lo.
// G is convex in s on {E > 0} (matrix-fractional term) and -N is convex in s, so for fixed multiplier rules the bound
// Psi(s) = G(d) + G(-d) - N_s(d) is maximal at a vertex of the defect simplex conv{0, DMAX e_k} (contains all configurations
// with r >= r0, Lemma S4).  In the direction patch, G is a convex quadratic in delta and -N <= tangent plane at the centre,
// so the bound is maximal at a corner of the patch.  All accepted bounds use outward-rounded interval arithmetic.
// Input (stdin): r0 DMAX C ZT minsig maxpatch verbose.  Output: summary per face and 'ALL OK' or 'FAIL'.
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
static I hull(I a, I b) { I r = {fmin(a.lo, b.lo), fmax(a.hi, b.hi)}; return r; }
static const int PR[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
#define NV 7
typedef struct { I E[3][3], eps[3], F; double Ed[3][3], epsd[3]; } Vert;
static Vert V[NV];
static double C_, ZT, R0, DMAX;
// ---- vertex data: s = 0 (v = 0) and s = DMAX e_{v-1}
static int setup_vertex(int v) {
  I q[4][4]; for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) q[a][b] = mk(a == b ? 0.0 : 1.0);
  if (v > 0) { int a = PR[v-1][0], b = PR[v-1][1]; q[a][b] = q[b][a] = sub(mk(1.0), mk(DMAX)); }
  Vert *X = &V[v];
  for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) {
    if (j == k) X->E[j][k] = q[0][j+1];
    else X->E[j][k] = mul(mk(0.5), sub(add(q[0][j+1], q[0][k+1]), q[j+1][k+1])); }
  for (int j = 0; j < 3; j++) X->eps[j] = X->E[j][j];
  for (int j = 0; j < 3; j++) { X->epsd[j] = 0.5 * (X->eps[j].lo + X->eps[j].hi); for (int k = 0; k < 3; k++) X->Ed[j][k] = 0.5 * (X->E[j][k].lo + X->E[j][k].hi); }
  // positive definiteness by leading principal minors (interval)
  I m1 = X->E[0][0], m2 = sub(mul(X->E[0][0], X->E[1][1]), mul(X->E[0][1], X->E[1][0]));
  I c00 = sub(mul(X->E[1][1], X->E[2][2]), mul(X->E[1][2], X->E[2][1])), c01 = sub(mul(X->E[1][0], X->E[2][2]), mul(X->E[1][2], X->E[2][0])),
    c02 = sub(mul(X->E[1][0], X->E[2][1]), mul(X->E[1][1], X->E[2][0]));
  I det = add(sub(mul(X->E[0][0], c00), mul(X->E[0][1], c01)), mul(X->E[0][2], c02));
  if (!(m1.lo > 0 && m2.lo > 0 && det.lo > 0)) return 0;
  // F = eps' adj(E) eps / det  (adjugate of a symmetric 3x3)
  I A[3][3]; const I (*E)[3] = (const I (*)[3])X->E;
  A[0][0] = sub(mul(E[1][1], E[2][2]), mul(E[1][2], E[2][1])); A[1][1] = sub(mul(E[0][0], E[2][2]), mul(E[0][2], E[2][0]));
  A[2][2] = sub(mul(E[0][0], E[1][1]), mul(E[0][1], E[1][0])); A[0][1] = A[1][0] = sub(mul(E[0][2], E[2][1]), mul(E[0][1], E[2][2]));
  A[0][2] = A[2][0] = sub(mul(E[0][1], E[1][2]), mul(E[0][2], E[1][1])); A[1][2] = A[2][1] = sub(mul(E[0][2], E[1][0]), mul(E[0][0], E[1][2]));
  I s = mk(0); for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) s = add(s, mul(X->eps[j], mul(A[j][k], X->eps[k])));
  X->F = dvd(s, det); return 1;
}
// ---- support solver (double): max <d, a> + dz z over the cell at a vertex; log barrier on all constraints
// variables u = (g0, g1, g2, z). cell 0 = CYL, 1 = CAP.  Returns multipliers: th[5] (S0..S4), nu[3], mut (z <= ZT), muc (z >= C or z <= C).
typedef struct { double th[5], nu[3], mut, muc, slk[5], a[3], z, val; } Sup;
static int nconsL(int cell) { return cell == 0 ? 5 : 1; }
static void cons_eval(const Vert *X, int cell, const double *u, double *sq, double *ln) {
  double Eg[3]; for (int j = 0; j < 3; j++) { Eg[j] = 0; for (int k = 0; k < 3; k++) Eg[j] += X->Ed[j][k] * u[k]; }
  double gEg = u[0]*Eg[0] + u[1]*Eg[1] + u[2]*Eg[2], ge = u[0]*X->epsd[0] + u[1]*X->epsd[1] + u[2]*X->epsd[2], z2 = u[3]*u[3];
  sq[0] = ge - gEg - z2; sq[1] = 1 - gEg - z2; for (int j = 0; j < 3; j++) sq[j+2] = 1 - gEg + 2*Eg[j] - X->epsd[j] - z2;
  if (cell == 0) { for (int j = 0; j < 3; j++) ln[j] = X->epsd[j]/2 - Eg[j]; ln[3] = ZT - u[3]; ln[4] = u[3] - C_; }
  else ln[0] = C_ - u[3];
}
static int solve4(double A[4][4], const double *b, double *x) {
  double M[4][5]; for (int i = 0; i < 4; i++) { for (int j = 0; j < 4; j++) M[i][j] = A[i][j]; M[i][4] = b[i]; }
  for (int c = 0; c < 4; c++) { int p = c; for (int r = c + 1; r < 4; r++) if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
    if (fabs(M[p][c]) < 1e-300) return 0; if (p != c) for (int j = 0; j < 5; j++) { double t = M[c][j]; M[c][j] = M[p][j]; M[p][j] = t; }
    for (int r = 0; r < 4; r++) if (r != c) { double f = M[r][c] / M[c][c]; for (int j = c; j < 5; j++) M[r][j] -= f * M[c][j]; } }
  for (int i = 0; i < 4; i++) x[i] = M[i][4] / M[i][i]; return 1;
}
static int support(const Vert *X, int cell, const double *d, double dz, Sup *S) {
  // objective c(u) = <d, eps/2 - E g> + dz z: gradient in g is -E d, in z is dz
  double Ed_[3]; for (int j = 0; j < 3; j++) { Ed_[j] = 0; for (int k = 0; k < 3; k++) Ed_[j] += X->Ed[j][k] * d[k]; }
  double cg[4] = {-Ed_[0], -Ed_[1], -Ed_[2], dz};
  int nl = nconsL(cell); double u[4] = {0.25, 0.25, 0.25, cell == 0 ? 0.5 * (C_ + ZT) : C_ - 0.05};
  { double sq[5], ln[5]; cons_eval(X, cell, u, sq, ln); int ok = 1; for (int k = 0; k < 5; k++) if (sq[k] <= 0) ok = 0; for (int k = 0; k < nl; k++) if (ln[k] <= 0) ok = 0;
    if (!ok) { // find an interior point: centroid of the cell-ish (y near 0 means g solves q_1 + sum g e = 0 -> E g = eps/2)
      double b[3] = {X->epsd[0]/2, X->epsd[1]/2, X->epsd[2]/2}; double A4[4][4] = {{0}}; for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) A4[j][k] = X->Ed[j][k]; A4[3][3] = 1;
      double bb[4] = {b[0], b[1], b[2], cell == 0 ? 0.5 * (C_ + ZT) : C_ - 0.05}; double g0[4]; solve4(A4, bb, g0);
      // move slightly into the q_1 cell for CYL
      for (int k = 0; k < 4; k++) u[k] = g0[k]; if (cell == 0) { for (int j = 0; j < 3; j++) u[j] -= 0.02; }
      cons_eval(X, cell, u, sq, ln); for (int k = 0; k < 5; k++) if (sq[k] <= 0) return 0; for (int k = 0; k < nl; k++) if (ln[k] <= 0) return 0; } }
  double t = 1.0;
  for (int outer = 0; outer < 40; outer++) {
    for (int it = 0; it < 80; it++) {
      double sq[5], ln[5]; cons_eval(X, cell, u, sq, ln);
      double Eg[3]; for (int j = 0; j < 3; j++) { Eg[j] = 0; for (int k = 0; k < 3; k++) Eg[j] += X->Ed[j][k] * u[k]; }
      // gradients of constraints wrt u
      double gs[5][4], gl[5][4];
      for (int j = 0; j < 3; j++) { gs[0][j] = X->epsd[j] - 2*Eg[j]; gs[1][j] = -2*Eg[j]; }
      gs[0][3] = -2*u[3]; gs[1][3] = -2*u[3];
      for (int m = 0; m < 3; m++) { for (int j = 0; j < 3; j++) gs[m+2][j] = -2*Eg[j] + 2*X->Ed[m][j]; gs[m+2][3] = -2*u[3]; }
      if (cell == 0) { for (int m = 0; m < 3; m++) { for (int j = 0; j < 3; j++) gl[m][j] = -X->Ed[m][j]; gl[m][3] = 0; }
        gl[3][0] = gl[3][1] = gl[3][2] = 0; gl[3][3] = -1; gl[4][0] = gl[4][1] = gl[4][2] = 0; gl[4][3] = 1; }
      else { gl[0][0] = gl[0][1] = gl[0][2] = 0; gl[0][3] = -1; }
      // f = -t c - sum log sq - sum log ln ; gradient and Hessian
      double g[4], H[4][4]; for (int i = 0; i < 4; i++) { g[i] = -t * cg[i]; for (int k = 0; k < 4; k++) H[i][k] = 0; }
      for (int k = 0; k < 5; k++) { for (int i = 0; i < 4; i++) g[i] -= gs[k][i] / sq[k];
        for (int i = 0; i < 4; i++) for (int m = 0; m < 4; m++) H[i][m] += gs[k][i] * gs[k][m] / (sq[k] * sq[k]);
        // second derivative of sq: -2E (g block) and -2 (z)
        for (int i = 0; i < 3; i++) for (int m = 0; m < 3; m++) H[i][m] += 2 * X->Ed[i][m] / sq[k];
        H[3][3] += 2 / sq[k]; }
      for (int k = 0; k < nl; k++) { for (int i = 0; i < 4; i++) g[i] -= gl[k][i] / ln[k];
        for (int i = 0; i < 4; i++) for (int m = 0; m < 4; m++) H[i][m] += gl[k][i] * gl[k][m] / (ln[k] * ln[k]); }
      double mg[4] = {-g[0], -g[1], -g[2], -g[3]}, dx[4]; if (!solve4(H, mg, dx)) break;
      double dec = -(g[0]*dx[0] + g[1]*dx[1] + g[2]*dx[2] + g[3]*dx[3]); if (dec < 1e-13) break;
      double st = dec > 0.25 ? 1.0 / (1.0 + sqrt(dec)) : 1.0; int ok = 0; double un[4];
      for (int ls = 0; ls < 60; ls++) { for (int i = 0; i < 4; i++) un[i] = u[i] + st * dx[i]; double s2[5], l2[5]; cons_eval(X, cell, un, s2, l2);
        int f = 1; for (int k = 0; k < 5; k++) if (s2[k] <= 0) f = 0; for (int k = 0; k < nl; k++) if (l2[k] <= 0) f = 0; if (f) { ok = 1; break; } st *= 0.5; }
      if (!ok) break; memcpy(u, un, sizeof un); if (dec < 1e-10 && st == 1.0) break; }
    if (t >= 1e11) break; t *= 6.0; }
  double sq[5], ln[5]; cons_eval(X, cell, u, sq, ln);
  for (int k = 0; k < 5; k++) { S->th[k] = 1 / (t * sq[k]); S->slk[k] = sq[k]; }
  S->nu[0] = S->nu[1] = S->nu[2] = 0; S->mut = S->muc = 0;
  if (cell == 0) { for (int j = 0; j < 3; j++) { S->nu[j] = 1 / (t * ln[j]); S->a[j] = ln[j]; } S->mut = 1 / (t * ln[3]); S->muc = 1 / (t * ln[4]); }
  else { S->muc = 1 / (t * ln[0]); for (int j = 0; j < 3; j++) S->a[j] = X->epsd[j]/2 - 0; }
  S->z = u[3]; S->val = 0; for (int j = 0; j < 3; j++) S->val += d[j] * (X->epsd[j]/2 - (X->Ed[j][0]*u[0] + X->Ed[j][1]*u[1] + X->Ed[j][2]*u[2])); S->val += dz * u[3];
  return 1;
}
// ---- candidate: multipliers with affine rules on the active linear constraints
typedef struct { int ok, cell; double th[5], nu0[3], mut0, muc0; int fz[3], fzt, fzc; double d0[3], dz0; } Cand;
static void make_cand(const Sup *S, int cell, const double *d0, double dz0, Cand *Cd) {
  memset(Cd, 0, sizeof *Cd); Cd->cell = cell; Cd->ok = 1;
  for (int k = 0; k < 5; k++) Cd->th[k] = S->th[k] > 1e-11 ? S->th[k] : 0.0;
  for (int j = 0; j < 3; j++) { Cd->d0[j] = d0[j]; }
  Cd->dz0 = dz0;
  if (cell == 0) { for (int j = 0; j < 3; j++) { Cd->nu0[j] = S->nu[j]; Cd->fz[j] = (S->a[j] < 1e-6); if (!Cd->fz[j] && S->nu[j] < 1e-9) Cd->nu0[j] = 0; }
    Cd->mut0 = S->mut; Cd->fzt = (ZT - S->z < 1e-6); if (!Cd->fzt && S->mut < 1e-9) Cd->mut0 = 0;
    Cd->muc0 = S->muc; Cd->fzc = (S->z - C_ < 1e-6); if (!Cd->fzc && S->muc < 1e-9) Cd->muc0 = 0; }
  else { Cd->muc0 = S->muc; Cd->fzc = (C_ - S->z < 1e-6); if (!Cd->fzc && S->muc < 1e-9) Cd->muc0 = 0; }
  double Th = 0; for (int k = 0; k < 5; k++) Th += Cd->th[k]; if (Th < 1e-12) { Cd->th[1] = 1e-9; }
}
// bound G at vertex X for direction (d, dz) given as intervals; sgn handled by the caller (d already signed).
// multiplier rules: nu_j(d) = nu0_j - (d_j - d0_j) if fz[j];  mu_t(d) = mut0 + (dz - dz0) if fzt;  mu_c: CYL (z >= C): muc0 - (dz - dz0); CAP (z <= C): muc0 + (dz - dz0).
static int bound(const Vert *X, const Cand *Cd, const I *d, I dz, I *G) {
  I nu[3]; for (int j = 0; j < 3; j++) { nu[j] = Cd->fz[j] ? sub(mk(Cd->nu0[j]), sub(d[j], mk(Cd->d0[j]))) : mk(Cd->nu0[j]); if (nu[j].lo < 0) return 0; }
  I mut = mk(0), muc = mk(0);
  if (Cd->cell == 0) { mut = Cd->fzt ? add(mk(Cd->mut0), sub(dz, mk(Cd->dz0))) : mk(Cd->mut0); muc = Cd->fzc ? sub(mk(Cd->muc0), sub(dz, mk(Cd->dz0))) : mk(Cd->muc0); }
  else muc = Cd->fzc ? add(mk(Cd->muc0), sub(dz, mk(Cd->dz0))) : mk(Cd->muc0);
  if (mut.lo < 0 || muc.lo < 0) return 0;
  if (Cd->cell == 1) { nu[0] = nu[1] = nu[2] = mk(0); }
  I Th = mk(0); for (int k = 0; k < 5; k++) Th = add(Th, mk(Cd->th[k]));
  I w[3]; for (int j = 0; j < 3; j++) w[j] = sub(add(d[j], nu[j]), mk(2 * Cd->th[j+2]));
  I wEw = mk(0), we = mk(0); for (int j = 0; j < 3; j++) { we = add(we, mul(w[j], X->eps[j])); for (int k = 0; k < 3; k++) wEw = add(wEw, mul(w[j], mul(X->E[j][k], w[k]))); }
  I zeta, Kz;
  if (Cd->cell == 0) { zeta = add(sub(dz, mut), muc); Kz = sub(mul(mut, mk(ZT)), mul(muc, mk(C_))); }
  else { zeta = sub(dz, muc); Kz = mul(muc, mk(C_)); }
  I th0 = mk(Cd->th[0]);
  I num = add(add(sub(wEw, mul(mk(2.0), mul(th0, we))), mul(mul(th0, th0), X->F)), mul(zeta, zeta));
  I q = dvd(num, mul(mk(4.0), Th));
  I lin = mk(0); for (int j = 0; j < 3; j++) lin = add(lin, mul(add(d[j], nu[j]), X->eps[j])); lin = mul(lin, mk(0.5));
  I cst = mk(Cd->th[1]); for (int j = 0; j < 3; j++) cst = add(cst, mul(mk(Cd->th[j+2]), sub(mk(1.0), X->eps[j])));
  *G = add(add(add(q, lin), cst), Kz); return 1;
}
static double T3[3][3];  // direction map for d: d = T3 v[0..2], dz = v[3]
static long NPATCH = 0, NFAIL = 0; static int VERB = 0; static double MINSIG = 1e-3; static long MAXPATCH = 1000000;
static double WORST = -INFINITY;
// certify one patch: face (ax, sg), centre v0 (4-vector), half-width sig on the free coordinates
static int patch(int cell, const double *v0, int ax, double sig) {
  NPATCH++; if (NPATCH > MAXPATCH) return 0;
  int fr[3], t = 0; for (int i = 0; i < 4; i++) if (i != ax) fr[t++] = i;
  // directions at the 8 corners and the centre
  double vc[9][4]; for (int c = 0; c < 9; c++) { for (int i = 0; i < 4; i++) vc[c][i] = v0[i]; if (c < 8) for (int b = 0; b < 3; b++) vc[c][fr[b]] += ((c >> b) & 1) ? sig : -sig; }
  I dI[9][3], dzI[9]; double dd[9][3];
  for (int c = 0; c < 9; c++) { for (int j = 0; j < 3; j++) { I s = mk(0); double sd = 0; for (int k = 0; k < 3; k++) { s = add(s, mul(mk(T3[j][k]), mk(vc[c][k]))); sd += T3[j][k] * vc[c][k]; } dI[c][j] = s; dd[c][j] = sd; } dzI[c] = mk(vc[c][3]); }
  // candidates from the support solutions at each vertex, for +d0 and -d0
  Cand cp[NV], cm[NV]; int np = 0, nm = 0;
  for (int v = 0; v < NV; v++) { Sup S; double md[3] = {-dd[8][0], -dd[8][1], -dd[8][2]};
    if (support(&V[v], cell, dd[8], vc[8][3], &S)) { make_cand(&S, cell, dd[8], vc[8][3], &cp[np]); np++; }
    if (support(&V[v], cell, md, -vc[8][3], &S)) { make_cand(&S, cell, md, -vc[8][3], &cm[nm]); nm++; } }
  // per vertex: norm tangent plane at the centre; per corner: bounds
  double best = INFINITY;
  static double Gp[NV][NV][8], Gm[NV][NV][8]; static int okp[NV][NV], okm[NV][NV];
  for (int a = 0; a < np; a++) for (int v = 0; v < NV; v++) { okp[a][v] = 1; for (int c = 0; c < 8; c++) { I G; if (!bound(&V[v], &cp[a], dI[c], dzI[c], &G)) { okp[a][v] = 0; break; } Gp[a][v][c] = G.hi; } }
  for (int a = 0; a < nm; a++) for (int v = 0; v < NV; v++) { okm[a][v] = 1; for (int c = 0; c < 8; c++) { I md[3] = {neg(dI[c][0]), neg(dI[c][1]), neg(dI[c][2])}; I G; if (!bound(&V[v], &cm[a], md, neg(dzI[c]), &G)) { okm[a][v] = 0; break; } Gm[a][v][c] = G.hi; } }
  // norm part: -N(d) <= -N(d0) - <grad N(d0), d - d0>, per vertex, evaluated at the corners
  static double Nb[NV][8];
  for (int v = 0; v < NV; v++) {
    I n0 = mk(0); for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) n0 = add(n0, mul(dI[8][j], mul(V[v].E[j][k], dI[8][k]))); n0 = add(n0, mul(dzI[8], dzI[8]));
    I N0 = isq(n0); if (!(N0.lo > 0)) return 0;
    I Ed0[3]; for (int j = 0; j < 3; j++) { Ed0[j] = mk(0); for (int k = 0; k < 3; k++) Ed0[j] = add(Ed0[j], mul(V[v].E[j][k], dI[8][k])); }
    for (int c = 0; c < 8; c++) { I lin = mk(0); for (int j = 0; j < 3; j++) lin = add(lin, mul(Ed0[j], sub(dI[c][j], dI[8][j]))); lin = add(lin, mul(dzI[8], sub(dzI[c], dzI[8])));
      // N(d) >= N0 + lin / N0 ; we need -N(d) <= -(N0 + lin/N0): take the lower end of N0 + lin/N0 (interval: N0 in [lo,hi], lin/N0 interval)
      I tp = add(N0, dvd(lin, N0)); Nb[v][c] = tp.lo; } }
  for (int a = 0; a < np; a++) for (int b = 0; b < nm; b++) { double wst = -INFINITY; int good = 1;
    for (int v = 0; v < NV && good; v++) { if (!okp[a][v] || !okm[b][v]) { good = 0; break; }
      for (int c = 0; c < 8; c++) { double val = nextafter(nextafter(Gp[a][v][c] + Gm[b][v][c], INFINITY) - Nb[v][c], INFINITY); if (val > wst) wst = val; } }
    if (good && wst < best) best = wst; }
  if (best < -1e-12) { if (best > WORST) WORST = best; return 1; }
  if (sig <= MINSIG) { NFAIL++; if (VERB) printf("  FAIL cell %d ax %d v0 %.5f %.5f %.5f %.5f sig %g best %.3g\n", cell, ax, v0[0], v0[1], v0[2], v0[3], sig, best); return 0; }
  double h = sig / 2; int ok = 1;
  for (int c = 0; c < 8 && ok; c++) { double v1[4]; for (int i = 0; i < 4; i++) v1[i] = v0[i]; for (int b2 = 0; b2 < 3; b2++) v1[fr[b2]] += ((c >> b2) & 1) ? h : -h;
    if (!patch(cell, v1, ax, h)) ok = 0; }
  return ok;
}
int main(void) {
  double minsig; long maxpatch; int verbose;
  if (scanf("%lf %lf %lf %lf %lf %ld %d", &R0, &DMAX, &C_, &ZT, &minsig, &maxpatch, &verbose) != 7) return 1;
  MINSIG = minsig; MAXPATCH = maxpatch; VERB = verbose;
  // Lemma S4 check (double, informative): dmax(r0) = (3 - 8 r0)/(4 r0 - 1) <= DMAX
  double dm = (3 - 8 * R0) / (4 * R0 - 1); printf("r0 %.6f dmax(r0) %.9f DMAX %.9f C %.4f ZT %.4f\n", R0, dm, DMAX, C_, ZT);
  if (!(DMAX >= dm)) { printf("DMAX too small\n"); return 1; }
  for (int v = 0; v < NV; v++) if (!setup_vertex(v)) { printf("vertex %d: E not certified positive definite\n", v); return 1; }
  for (int v = 0; v < NV; v++) printf("vertex %d: F = eps'E^-1 eps in [%.9f, %.9f] (r = F/4)\n", v, V[v].F.lo, V[v].F.hi);
  // T3 = L^{-T} for the regular tetrahedron E (1 on the diagonal, 1/2 off): Cholesky in double (any invertible T is valid)
  double Ereg[3][3] = {{1, .5, .5}, {.5, 1, .5}, {.5, .5, 1}}, Lc[3][3] = {{0}};
  for (int j = 0; j < 3; j++) { double s = Ereg[j][j]; for (int k = 0; k < j; k++) s -= Lc[j][k] * Lc[j][k]; Lc[j][j] = sqrt(s);
    for (int i = j + 1; i < 3; i++) { double tt = Ereg[i][j]; for (int k = 0; k < j; k++) tt -= Lc[i][k] * Lc[j][k]; Lc[i][j] = tt / Lc[j][j]; } }
  // inverse of lower-triangular Lc, then transpose
  double Li[3][3] = {{0}}; for (int i = 0; i < 3; i++) { Li[i][i] = 1 / Lc[i][i]; for (int j = 0; j < i; j++) { double s = 0; for (int k = j; k < i; k++) s += Lc[i][k] * Li[k][j]; Li[i][j] = -s / Lc[i][i]; } }
  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) T3[i][j] = Li[j][i];
  // T3 is upper triangular with positive diagonal (exact double values used throughout), hence invertible: the directions T v,
  // v on the surface of [-1,1]^4, cover all nonzero directions up to positive scaling (the criterion is 1-homogeneous).
  int allok = 1;
  for (int cell = 0; cell < 2; cell++) for (int ax = 0; ax < 4; ax++) for (int sg = -1; sg <= 1; sg += 2) {
    long n0 = NPATCH, f0 = NFAIL; int ok = 1;
    for (int a = 0; a < 8; a++) { double v0[4]; int tt = 0; for (int i = 0; i < 4; i++) { if (i == ax) v0[i] = sg; else { v0[i] = ((a >> tt) & 1) ? 0.5 : -0.5; tt++; } }
      if (!patch(cell, v0, ax, 0.5)) ok = 0; }
    printf("cell %s face ax %d sg %+d: %s, patches %ld, fails %ld, worst %.6g\n", cell == 0 ? "CYL" : "CAP", ax, sg, ok ? "ok" : "FAIL", NPATCH - n0, NFAIL - f0, WORST); fflush(stdout);
    if (!ok) allok = 0; }
  printf("%s  total patches %ld\n", allok ? "ALL OK" : "FAIL", NPATCH);
  return allok ? 0 : 2;
}
