/* Exact absolute A-cell bound at H=2/5. Geometry: REVIEW_REQUEST2.md. */
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* All scaled coordinates have magnitude <= S. Even the largest quadratic
 * intermediate is < 64*S*S, far below INT64_MAX. */
enum { S = 1024, DIM = 8, BUDGET = 5000000 };
typedef struct { int64_t lo, hi; } Interval;
typedef struct { Interval a[DIM]; } Box;
static int64_t nbox, max_bound;

static int64_t max(int64_t a, int64_t b) { return a > b ? a : b; }
static int64_t min(int64_t a, int64_t b) { return a < b ? a : b; }
static int64_t sq(int64_t a) { return a * a; }
static int64_t min_abs(Interval a, int64_t c) { return max(0, max(a.lo-c, c-a.hi)); }
static int64_t max_dist(Interval a, Interval b) { return max(a.hi-b.lo, b.hi-a.lo); }

/* Radius squared <= 1 and opposite contact distance squared <= 3. */
static bool possible(const Interval a[static 4], int64_t h_num) {
    const Interval s = a[0], h = a[1], z = a[2], t = a[3];
    if (s.hi < h.lo || 5 * (2*s.hi + 2*z.hi - t.lo) < 2*h_num*S) return false;
    const int64_t p = sq(min_abs(z, 0)) + sq(t.lo);
    const int64_t r2 = sq(s.lo) + 3*sq(h.lo) + p;
    return r2 <= (int64_t) S*S && r2 + (s.lo+3*h.lo)*S <= (int64_t) 2*S*S;
}

static int64_t norm_hi(const Interval a[static 4]) {
    const int64_t contact = (int64_t) 2*S*S - (a[0].lo+3*a[1].lo)*S;
    return min((int64_t) S*S, contact);
}

static bool cover(Box b, int64_t h_num) {
    if (++nbox > BUDGET) return false;
    const Interval *x = b.a, *y = b.a + 4;
    if (x[0].lo > y[0].hi || !possible(x, h_num) || !possible(y, h_num)) return true;
    const int64_t dh = x[1].hi + y[1].hi, dt = x[3].hi + y[3].hi;
    const int64_t ds = max_dist(x[0], y[0]), dz = max_dist(x[2], y[2]);
    const int64_t zdot = min(min(x[2].lo*y[2].lo, x[2].lo*y[2].hi),
                             min(x[2].hi*y[2].lo, x[2].hi*y[2].hi));
    const int64_t dot_lo = x[0].lo*y[0].lo - 3*x[1].hi*y[1].hi + zdot - x[3].hi*y[3].hi;
    const int64_t d2 = min(sq(ds) + 3*sq(dh) + sq(dz) + sq(dt),
                           norm_hi(x) + norm_hi(y) - 2*dot_lo);
    if (d2 < (int64_t) 3*S*S) {
        max_bound = max(max_bound, d2);
        return true;
    }
    const int64_t weight[DIM] = {1, 2, 1, 1, 1, 2, 1, 1};
    int i = 0;
    for (int j = 1; j < DIM; ++j) {
        if ((b.a[j].hi-b.a[j].lo)*weight[j] > (b.a[i].hi-b.a[i].lo)*weight[i]) i = j;
    }
    const Interval a = b.a[i];
    const int64_t mid = a.lo + (a.hi-a.lo)/2;
    if (mid <= a.lo || mid >= a.hi) return false;
    b.a[i].hi = mid;
    if (!cover(b, h_num)) return false;
    b.a[i] = (Interval){mid, a.hi};
    return cover(b, h_num);
}

int main(int argc, char **argv) {
    if (argc != 1 && (argc != 2 || strcmp(argv[1], "--mutate") != 0)) return EXIT_FAILURE;
    const int64_t h_num = argc == 1 ? 2 : 1; /* H=h_num/5 */
    const Box root = {{{0,S},{0,S/2},{-S,S},{0,S}, {0,S},{0,S/2},{-S,S},{0,S}}};
    if (!cover(root, h_num)) {
        (void) fputs("unresolved BnB\n", stderr);
        return EXIT_FAILURE;
    }
    (void) printf("A cells: %lld boxes, D^2 <= %lld/%d < 3\n", (long long) nbox,
                  (long long) max_bound, S*S);
    return EXIT_SUCCESS;
}
