// p14_zone.c: exact (integer) branch-and-bound enclosure of the critical zone of one simplex-fan cone in an outer body.
// Coordinates are integers scaled by S = 2^D.  Omega = B(0, sqrt(R2)) ∩ ⋂_i B(P_i, sqrt(r2_i)) ∩ {x4 <= cut4} (all scaled),
// cone j = {x : <x - c, e_j - e_k> >= 0 for all k}.  Output: box pairs (lo/hi of both boxes) of side <= minside whose box-box
// max distance is >= 1 (= S^2 in scaled squared units) and that are not certified empty.  Discarded pairs are certified:
// empty box ∩ (cone ∩ Omega) by a single violated constraint, or box-box max distance^2 < S^2.
#include <stdio.h>
#include <stdlib.h>
typedef __int128 I;
typedef long long L;
static int nb; static L P[8][4]; static I r2[8]; static I R2; static L cut4; static L cc[4]; static L E[5][4]; static int J;
static L minside; static long maxout, nout = 0, nproc = 0;
static int empty(const L *lo, const L *hi) {
  // ball around origin: min |x|^2 over box
  I s = 0; for (int k = 0; k < 4; k++) { L m = lo[k] > 0 ? lo[k] : (hi[k] < 0 ? -hi[k] : 0); s += (I)m * m; } if (s > R2) return 1;
  for (int i = 0; i < nb; i++) { I t = 0; for (int k = 0; k < 4; k++) { L a = lo[k] - P[i][k], b = hi[k] - P[i][k]; L m = a > 0 ? a : (b < 0 ? -b : 0); t += (I)m * m; } if (t > r2[i]) return 1; }
  if (lo[3] > cut4) return 1;
  for (int k = 0; k < 5; k++) { if (k == J) continue; // max over box of <x - c, e_J - e_k> < 0 -> empty
    I m = 0; for (int q = 0; q < 4; q++) { L w = E[J][q] - E[k][q]; m += (I)w * ((w > 0 ? hi[q] : lo[q]) - cc[q]); } if (m < 0) return 1; }
  return 0;
}
static I maxd2(const L *a0, const L *a1, const L *b0, const L *b1) { I s = 0; for (int k = 0; k < 4; k++) { L u = a1[k] - b0[k], v = b1[k] - a0[k]; if (u < 0) u = -u; if (v < 0) v = -v; L m = u > v ? u : v; s += (I)m * m; } return s; }
static I S2;
static void rec(L *a0, L *a1, L *b0, L *b1, int same) {
  nproc++;
  if (empty(a0, a1) || empty(b0, b1)) return;
  if (maxd2(a0, a1, b0, b1) < S2) return;
  int ka = 0, kb = 0; for (int k = 1; k < 4; k++) { if (a1[k] - a0[k] > a1[ka] - a0[ka]) ka = k; if (b1[k] - b0[k] > b1[kb] - b0[kb]) kb = k; }
  L sa = a1[ka] - a0[ka], sb = b1[kb] - b0[kb];
  if (sa <= minside && sb <= minside) { nout++; if (nout <= maxout) { for (int k = 0; k < 4; k++) printf("%lld %lld ", a0[k], a1[k]); for (int k = 0; k < 4; k++) printf("%lld %lld ", b0[k], b1[k]); printf("\n"); } return; }
  if (same) { // split a (== b) into halves h1,h2: pairs (h1,h1), (h1,h2), (h2,h2)
    L m = (a0[ka] + a1[ka]) / 2; L l0[4], l1[4], u0[4], u1[4];
    for (int k = 0; k < 4; k++) { l0[k] = a0[k]; l1[k] = a1[k]; u0[k] = a0[k]; u1[k] = a1[k]; } l1[ka] = m; u0[ka] = m;
    rec(l0, l1, l0, l1, 1); rec(l0, l1, u0, u1, 0); rec(u0, u1, u0, u1, 1); return;
  }
  if (sa >= sb) { L m = (a0[ka] + a1[ka]) / 2, t = a1[ka]; a1[ka] = m; rec(a0, a1, b0, b1, 0); a1[ka] = t; t = a0[ka]; a0[ka] = m; rec(a0, a1, b0, b1, 0); a0[ka] = t; }
  else { L m = (b0[kb] + b1[kb]) / 2, t = b1[kb]; b1[kb] = m; rec(a0, a1, b0, b1, 0); b1[kb] = t; t = b0[kb]; b0[kb] = m; rec(a0, a1, b0, b1, 0); b0[kb] = t; }
}
int main(void) {
  int D; long long R2n; if (scanf("%d %lld", &D, &R2n) != 2) return 1; L S = 1LL << D; S2 = (I)S * S; R2 = (I)R2n;
  if (scanf("%d", &nb) != 1) return 1;
  for (int i = 0; i < nb; i++) { long long t; for (int k = 0; k < 4; k++) if (scanf("%lld", &P[i][k]) != 1) return 1; if (scanf("%lld", &t) != 1) return 1; r2[i] = (I)t; }
  if (scanf("%lld", &cut4) != 1) return 1;
  for (int k = 0; k < 4; k++) if (scanf("%lld", &cc[k]) != 1) return 1;
  for (int j = 0; j < 5; j++) for (int k = 0; k < 4; k++) if (scanf("%lld", &E[j][k]) != 1) return 1;
  int lg; if (scanf("%d %ld", &lg, &maxout) != 2) return 1; minside = S >> lg;
  for (J = 0; J < 5; J++) { L a0[4], a1[4], b0[4], b1[4]; for (int k = 0; k < 4; k++) { a0[k] = b0[k] = -S; a1[k] = b1[k] = S; }
    long before = nout; printf("# cone %d\n", J); rec(a0, a1, b0, b1, 1); fprintf(stderr, "cone %d pairs %ld processed %ld\n", J, nout - before, nproc); }
  return 0;
}
