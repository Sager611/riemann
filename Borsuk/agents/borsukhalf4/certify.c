// Interval certificate for the one-step inequality (OSI) of REDUCTION.md, section 5.
// Every arithmetic result is widened outwards by at least half a unit in the last place, so all bounds are rigorous.
// Build:  clang -O2 -ffp-contract=off -o certify certify.c -lm
// check:  certify check table.txt          verifies every row of the table; prints one line per row and a summary
// find:   certify find MU0 MU1 STEP BMAX [INC PAD]   proposes a row for mu_b in [MU0/1024, MU1/1024]: least L found, plus PAD
// Row format: mu0 mu1 J  then J triples  num den L  (tan(beta/2) = num/den, L in units 1/1024)
// Slack: every relation is relaxed by SLACK, so the certified statement is stronger than (OSI).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#pragma STDC FP_CONTRACT OFF
#define SLACK 0x1p-12
#define JM 64
typedef struct { double a, b; } I;
static inline double dn(double x) { return x - (fabs(x)*0x1p-52 + 0x1p-1000); }
static inline double up(double x) { return x + (fabs(x)*0x1p-52 + 0x1p-1000); }
static inline double mx(double a, double b) { return a > b ? a : b; }
static inline double mn(double a, double b) { return a < b ? a : b; }
static inline I iv(double a, double b) { I r = {a, b}; return r; }
static inline I add(I x, I y) { return iv(dn(x.a+y.a), up(x.b+y.b)); }
static inline I sub(I x, I y) { return iv(dn(x.a-y.b), up(x.b-y.a)); }
static inline I mul(I x, I y) { double p = x.a*y.a, q = x.a*y.b, r = x.b*y.a, s = x.b*y.b; return iv(dn(mn(mn(p, q), mn(r, s))), up(mx(mx(p, q), mx(r, s)))); }
static inline I sq(I x) { double p = x.a*x.a, q = x.b*x.b; return iv(x.a <= 0 && x.b >= 0 ? 0 : dn(mn(p, q)), up(mx(p, q))); }
static inline I meet(I x, I y) { return iv(mx(x.a, y.a), mn(x.b, y.b)); }
static int J; static long num[JM], den[JM], Lk[JM]; static I C[JM], S[JM], cg[JM][JM], sg[JM][JM]; static double L[JM];
static double mu0, mu1, Mmax, Msub; static long nt, nc; static double HT = 0x1p-11, HC = 0x1p-9;
static void setdir(int j) {                       // exact integers, one rounded division
  double n = (double)num[j], d = (double)den[j], h = d*d+n*n, u = (d*d-n*n)/h, v = 2*d*n/h; C[j] = iv(dn(u), up(u)); S[j] = iv(dn(v), up(v)); }
static void setpairs(void) { for (int j = 1; j <= J; j++) for (int i = 1; i < j; i++) { cg[j][i] = add(mul(C[j], C[i]), mul(S[j], S[i])); sg[j][i] = sub(mul(S[j], C[i]), mul(C[j], S[i])); } }
static double Ms_lo(double rho) { return dn(dn(2*rho)/up(up(3*rho)-1)); }   // lower bound of 2 rho/(3 rho-1), decreasing in rho; call with an upper bound rho >= 1
// upper bound of rho/(3-2M)-1 for rho <= r, M <= m
static double Dhi(double r, double m) { double q = dn(3-2*m); return q <= 0 ? INFINITY : up(up(r/q)-1); }
// lower bound of rho/(3-2M)-1 for rho >= r >= 0, M >= m
static double Nlo(double r, double m) { double q = up(3-2*m); return q <= 0 ? INFINITY : dn(dn(r/q)-1); }
static const I ONE = {1, 1};
typedef struct { I la, nu, M, x, y, r2, xi; int sub; } T;   // xi = P_t.e(-beta_j)
static int possible(double lhs_lo, double rhs_hi, const T *t, int csub, double Mmin, double *Mhat) { // lhs <= max(1, M_t/M_c) rhs ?
  if (lhs_lo <= up(rhs_hi+SLACK)) { *Mhat = 0; return 1; }
  if (rhs_hi <= 0 || lhs_lo <= 0) return lhs_lo <= up(rhs_hi+SLACK);
  if (t->sub && !csub) return 0;
  double m = up(up(t->M.b*rhs_hi)/lhs_lo) + SLACK; m = mn(up(m), csub ? 1 : Mmax);
  *Mhat = m; return m >= Mmin; }
static int cbox(const T *t, int j, int i, int csub, I la, I nu, I te) {      // 1: some c in the box may satisfy (A) or (B)
  nc++;
  I x = add(ONE, add(mul(la, C[i]), mul(nu, S[i]))), y = sub(mul(nu, C[i]), mul(la, S[i]));
  if (y.a > SLACK) return 0;
  I ce = add(C[i], la), se = add(S[i], nu); if (ce.b < -SLACK || se.b < -SLACK) return 0;
  I r2 = add(sq(x), sq(y)); double Mmin;
  if (!csub) { if (x.a > Mmax+SLACK) return 0; Mmin = mx(1, x.a-SLACK); }
  else { if (x.a > 1+SLACK || r2.b < 1-SLACK) return 0; double m = Ms_lo(mx(r2.b, 1)); if (se.b < dn(S[i].a*m)-SLACK) return 0; Mmin = mx(Msub, m)-SLACK; }
  I cr = sub(mul(t->x, y), mul(t->y, x)); double Mh; int pos = 0;            // cross product P_t x P_c
  if (cr.b >= -SLACK && possible(te.a, ce.b, t, csub, Mmin, &Mh)) {          // (A)
    if (Mh == 0 || t->sub) pos = 1;
    else {
      I pj = sub(add(mul(x, S[j]), mul(y, C[j])), S[j]); double al, N = Nlo(t->r2.a, t->M.a), D = Dhi(r2.b, Mh);
      if (N <= 0) al = 0; else if (D <= N) al = 1; else al = D == INFINITY ? 0 : dn(N/D);
      if (!(pj.a > 0 && dn(al*pj.a) > t->nu.b+SLACK)) pos = 1; } }
  if (!pos && cr.a <= SLACK) {                                               // (B)
    I cj = sub(mul(x, C[j]), mul(y, S[j])); if (possible(t->xi.a, cj.b, t, csub, Mmin, &Mh)) pos = 1; }
  if (!pos) return 0;
  double wl = la.b-la.a, wn = nu.b-nu.a; if (wl < HC && wn < HC) return 1;
  if (wl >= wn) { double m = .5*(la.a+la.b); return cbox(t, j, i, csub, iv(m, la.b), nu, te) || cbox(t, j, i, csub, iv(la.a, m), nu, te); }
  double m = .5*(nu.a+nu.b); return cbox(t, j, i, csub, la, iv(nu.a, m), te) || cbox(t, j, i, csub, la, iv(m, nu.b), te); }
static int kills(const T *t, int j, int i) {                                 // 1: no point of the box t is compatible at direction i
  I te = add(C[i], add(mul(t->la, cg[j][i]), mul(t->nu, sg[j][i])));
  if (te.a <= SLACK || te.a <= up(1.5*C[i].b)+SLACK) return 0;               // (F) possible
  if (te.a <= C[i].b+L[i]) return 0;                                         // quick exit, c with K = 1 exists
  I la = iv(mx(-1.25, dn(-C[i].b)-SLACK), L[i]), nu = iv(-0.375, 5);
  if (cbox(t, j, i, 0, la, iv(-SLACK, 5), te)) return 0;
  if (mu1 > 1 && cbox(t, j, i, 1, la, nu, te)) return 0;
  return 1; }
static int last;
static int tbox(int j, int tsub, I la, I nu, I M) {
  nt++; T t; t.la = la; t.nu = nu; t.M = M; t.sub = tsub;
  t.x = add(ONE, add(mul(la, C[j]), mul(nu, S[j]))); t.y = sub(mul(nu, C[j]), mul(la, S[j])); if (t.y.a > SLACK) return 1;
  t.xi = add(C[j], la); I se = add(S[j], nu); if (se.b < -SLACK) return 1;
  t.r2 = meet(add(sq(t.x), sq(t.y)), add(sq(t.xi), sq(se)));                 // e(-beta), e(90-beta) are orthonormal
  if (!tsub) { if (t.x.a > M.b+SLACK) return 1; }
  else { if (t.x.a > 1+SLACK || t.r2.b < 1-SLACK) return 1; double m = Ms_lo(mx(t.r2.b, 1)); if (M.b < m-SLACK || se.b < dn(S[j].a*m)-SLACK) return 1; }
  if (last > 0 && last < j && kills(&t, j, last)) return 1;
  for (int i = j-1; i >= 1; i--) if (i != last && kills(&t, j, i)) { last = i; return 1; }
  double w1 = la.b-la.a, w2 = nu.b-nu.a, w3 = .7*(M.b-M.a); if (w1 < HT && w2 < HT && w3 < HT) return 0;
  if (w1 >= w2 && w1 >= w3) { double m = .5*(la.a+la.b); return tbox(j, tsub, iv(la.a, m), nu, M) && tbox(j, tsub, iv(m, la.b), nu, M); }
  if (w2 >= w3) { double m = .5*(nu.a+nu.b); return tbox(j, tsub, la, iv(nu.a, m), M) && tbox(j, tsub, la, iv(m, nu.b), M); }
  double m = .5*(M.a+M.b); return tbox(j, tsub, la, nu, iv(M.a, m)) && tbox(j, tsub, la, nu, iv(m, M.b)); }
static int step(int j) { I la = iv(L[j], 3); last = 0; if (!tbox(j, 0, la, iv(-SLACK, 5), iv(1, Mmax))) return 0; return mu1 <= 1 || tbox(j, 1, la, iv(-0.375, 5), iv(Msub, 1)); }
static void setmu(void) { Mmax = up(1.5/mu0); Msub = dn(1/mu1); }
int main(int n, char **v) {
  if (n >= 3 && !strcmp(v[1], "check")) {
    FILE *f = fopen(v[2], "r"); if (!f) return 2; long k0, k1, prev = 1024; int rows = 0, ok = 1; double worst = 1e9;
    while (fscanf(f, "%ld %ld %d", &k0, &k1, &J) == 3) { int good = J < JM && k0 == prev && k1 >= k0; prev = k1;
      for (int j = 1; j <= J; j++) if (fscanf(f, "%ld %ld %ld", &num[j], &den[j], &Lk[j]) != 3) return 2;
      mu0 = k0/1024.; mu1 = k1/1024.; setmu(); nt = nc = 0;
      for (int j = 1; j <= J; j++) { setdir(j); L[j] = Lk[j]/1024.; good &= num[j] > 0 && den[j] > 0 && den[j] < 4096 && num[j] < 4096 && Lk[j] >= 0 && Lk[j] <= 1024; }
      setpairs(); for (int j = 2; j <= J; j++) good &= sg[j][j-1].a > 0 && sg[j][j-1].b < 0.1736 && cg[j][j-1].a > 0;   // increasing, gaps below 10 degrees
      good &= S[1].b < 0.1736 && C[1].a > 0 && C[J].b < 0 && C[J].a > -0.7933;                                        // beta_1 < 10, 90 < beta_J < 142.5
      int bad = 0; for (int j = 1; j <= J && good && !bad; j++) if (!step(j)) bad = j;
      double gap = dn(-C[J].b-L[J]); worst = mn(worst, gap); good &= !bad && gap > 0; ok &= good; rows++;
      printf("mu_b in [%ld, %ld]/1024: J %d, end gap %.4f, boxes t %ld c %ld: %s\n", k0, k1, J, gap, nt, nc, good ? "certified" : "FAILED"); fflush(stdout); }
    ok &= prev == 1536; printf("%d rows, mu_b range %s [1, 3/2], least end gap %.4f, slack 2^-12: %s\n", rows, prev == 1536 ? "covers" : "does not cover", worst, ok ? "ALL CERTIFIED" : "NOT CERTIFIED"); return ok ? 0 : 1; }
  if (n >= 6 && !strcmp(v[1], "find")) {
    long k0 = atol(v[2]), k1 = atol(v[3]); double st = atof(v[4]), bm = atof(v[5]); int inc = n > 6 ? atoi(v[6]) : 1, PAD = n > 7 ? atoi(v[7]) : 2; mu0 = k0/1024.; mu1 = k1/1024.; setmu(); J = (int)(bm/st+.5);
    for (int j = 1; j <= J; j++) { double z = tan(j*st*M_PI/360); for (long d = 1; d < 400; d++) { long p = lround(z*d); if (p > 0 && fabs((double)p/d-z) < .0015*(1+z*z)) { num[j] = p; den[j] = d; break; } } setdir(j); }
    setpairs(); for (int j = 1; j <= J; j++) { long k = j == 1 ? 0 : Lk[j-1]-30-PAD; if (k < 0) k = 0; for (;; k += inc) { Lk[j] = k; L[j] = k/1024.; if (step(j)) break; if (k > 1024) { printf("no\n"); return 1; } } Lk[j] = k+PAD; L[j] = Lk[j]/1024.; }
    fprintf(stderr, "gap %.4f boxes %ld %ld\n", -C[J].b-L[J], nt, nc); printf("%ld %ld %d", k0, k1, J); for (int j = 1; j <= J; j++) printf(" %ld %ld %ld", num[j], den[j], Lk[j]); printf("\n"); return 0; }
  return 2; }
