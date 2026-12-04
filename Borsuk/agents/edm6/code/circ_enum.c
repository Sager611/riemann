/* edm6 circ_enum.c: enumerate connection sets S of {1..H} (H = N/2) such that Cay(Z_N, +-S) has
   clique number <= KMAX and independence number <= IMAX (i.e. no (KMAX+1)-clique, no (IMAX+1)-independent set).
   Output: one line per S that is canonical under multipliers a in Z_N^* (lexicographically smallest sorted folded set).
   Usage: circ_enum N KMAX IMAX  > out.txt   (stderr: counts)
   Patterns: all subsets {0 < a_1 < ... < a_k} of Z_N with k = KMAX (clique pattern of size KMAX+1) / k = IMAX, encoded as bitmasks
   of folded differences; grouped by highest bit; DFS over s = 1..H checks patterns completed at s. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
static int N, H, KMAX, IMAX;
static u64 *cm, *im; static long ncm = 0, nim = 0, capc = 0, capi = 0;
static long *cstart, *istart;  /* index ranges per top bit after sorting */
static int fold(int x) { x %= N; if (x < 0) x += N; return x <= N - x ? x : N - x; }
static int topbit(u64 m) { return 63 - __builtin_clzll(m); }
static int cmpu(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; int tx = topbit(x), ty = topbit(y); if (tx != ty) return tx - ty; return x < y ? -1 : x > y; }
static void addpat(u64 m, int isc) {
  if (isc) { if (ncm == capc) { capc = capc ? 2 * capc : 1 << 16; cm = realloc(cm, capc * sizeof(u64)); } cm[ncm++] = m; }
  else { if (nim == capi) { capi = capi ? 2 * capi : 1 << 16; im = realloc(im, capi * sizeof(u64)); } im[nim++] = m; }
}
static int sel[16];
static void gen(int k, int start, int depth, int isc) {
  if (depth == k) {
    u64 m = 0; int pts[17]; pts[0] = 0; for (int i = 0; i < k; i++) pts[i + 1] = sel[i];
    for (int i = 0; i <= k; i++) for (int j = i + 1; j <= k; j++) { int f = fold(pts[j] - pts[i]); m |= 1ULL << (f - 1); }
    addpat(m, isc); return;
  }
  for (int a = start; a < N; a++) { sel[depth] = a; gen(k, a + 1, depth + 1, isc); }
}
static void dedupe(u64 *a, long *n) { qsort(a, *n, sizeof(u64), cmpu); long w = 0; for (long i = 0; i < *n; i++) if (w == 0 || a[i] != a[w - 1]) a[w++] = a[i]; *n = w; }
/* remove masks that are supersets of another mask with the same or lower top bit? (a superset pattern is implied) -- skip, cheap enough */
static int gcdi(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }
static int mults[64], nmult = 0;
static long found = 0, canon = 0, nodes = 0;
static int canonical(u64 S) {
  /* sorted folded set as bitmask; lexicographic order on sorted element lists == compare via ... use explicit lists */
  int base[64], nb = 0; for (int s = 1; s <= H; s++) if (S >> (s - 1) & 1) base[nb++] = s;
  for (int t = 0; t < nmult; t++) {
    int a = mults[t]; u64 T = 0; for (int i = 0; i < nb; i++) T |= 1ULL << (fold(a * base[i]) - 1);
    if (T == S) continue;
    int lt[64], nl = 0; for (int s = 1; s <= H; s++) if (T >> (s - 1) & 1) lt[nl++] = s;
    for (int i = 0; i < nb; i++) { if (lt[i] < base[i]) return 0; if (lt[i] > base[i]) break; }
  }
  return 1;
}
static void dfs(int s, u64 S) {
  nodes++;
  if (s > H) { found++; if (canonical(S)) { canon++; printf("%d", N); for (int t = 1; t <= H; t++) if (S >> (t - 1) & 1) printf(" %d", t); printf("\n"); } return; }
  for (int b = 1; b >= 0; b--) {
    u64 S2 = b ? (S | 1ULL << (s - 1)) : S;
    int ok = 1;
    if (b) { for (long i = cstart[s - 1]; i < cstart[s]; i++) if ((cm[i] & S2) == cm[i]) { ok = 0; break; } }
    else { for (long i = istart[s - 1]; i < istart[s]; i++) if ((im[i] & S2) == 0) { ok = 0; break; } }
    if (ok) dfs(s + 1, S2);
  }
}
int main(int argc, char **argv) {
  N = atoi(argv[1]); KMAX = atoi(argv[2]); IMAX = atoi(argv[3]); H = N / 2;
  if (H > 63) { fprintf(stderr, "N too large\n"); return 1; }
  for (int a = 1; a < N; a++) if (gcdi(a, N) == 1 && a <= N - a) mults[nmult++] = a;
  gen(KMAX, 1, 0, 1); gen(IMAX, 1, 0, 0);
  dedupe(cm, &ncm); dedupe(im, &nim);
  cstart = calloc(H + 2, sizeof(long)); istart = calloc(H + 2, sizeof(long));
  /* cstart[t] = first index with topbit >= t (bit index t means difference t+1) */
  for (int t = 0; t <= H; t++) { long i = 0; while (i < ncm && topbit(cm[i]) < t) i++; cstart[t] = i; i = 0; while (i < nim && topbit(im[i]) < t) i++; istart[t] = i; }
  cstart[H + 1] = ncm; istart[H + 1] = nim;
  fprintf(stderr, "N=%d H=%d clique-patterns=%ld indep-patterns=%ld\n", N, H, ncm, nim);
  dfs(1, 0);
  fprintf(stderr, "N=%d nodes=%ld found=%ld canonical=%ld\n", N, nodes, found, canon);
  return 0;
}
