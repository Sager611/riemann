/* Exact four-chart rotation cover for R104. Input: 855 rows of 5 integers at scale 10^12. */
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

__extension__ typedef __int128 Wide;
enum { N = 855, DIM = 5, MAX_EDGES = N * (N - 1) / 2, MAX_DEPTH = 10 };
static const int64_t scale = INT64_C(1000000000000);
static int64_t points[N][DIM];
static struct { int i, j; } edges[MAX_EDGES];
static size_t n_edges, n_boxes, n_leaves;
static int max_m;

typedef struct { int64_t h; int quarter; } Score;

static int64_t abs64(int64_t a) { return a < 0 ? -a : a; }

static bool load(int64_t threshold) {
    for (int i = 0; i < N; ++i) {
        Wide norm = 0;
        for (int k = 0; k < DIM; ++k) {
            char token[64], *end = NULL;
            if (scanf("%63s", token) != 1) return false;
            points[i][k] = strtoll(token, &end, 10);
            if (end == token || *end != '\0' || end - token >= 63 || points[i][k] < -scale || points[i][k] > scale) return false;
            norm += (Wide)points[i][k] * points[i][k];
        }
        if (3 * norm > (Wide)scale * scale) return false;
        for (int j = 0; j < i; ++j) {
            Wide dij = 0;
            for (int k = 0; k < DIM; ++k) {
                const int64_t d = points[i][k] - points[j][k];
                dij += (Wide)d * d;
            }
            if (dij <= 0 || dij > (Wide)scale * scale) return false;
            if (dij >= (Wide)threshold * INT64_C(1000000000)) {
                edges[n_edges].i = i;
                edges[n_edges++].j = j;
            }
        }
    }
    char extra;
    return scanf(" %c", &extra) == EOF && n_edges > 0;
}

static int64_t dot(const int64_t a[3], const int64_t b[3]) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static bool closes(int chart, int m, const int centre[3]) {
    int64_t p[4];
    for (int i = 0, j = 0; i < 4; ++i) p[i] = (i == chart) ? m : centre[j++];
    const int64_t w = p[0], x = p[1], y = p[2], z = p[3];
    const int64_t ww = w*w, xx = x*x, yy = y*y, zz = z*z;
    const int64_t s = ww + xx + yy + zz;
    const int64_t u[3] = {ww + xx - yy - zz, 2*(x*y + w*z), 2*(x*z - w*y)};
    const int64_t v[3] = {2*(x*y - w*z), ww - xx + yy - zz, 2*(y*z + w*x)};
    const int64_t n[3] = {2*(x*z + w*y), 2*(y*z - w*x), ww - xx - yy + zz};
    const int64_t error = (int64_t)(((Wide)2 * scale * s + m - 1) / m);
    Score scores[N];
    for (int i = 0; i < N; ++i) {
        const int64_t a = dot(&points[i][2], u), b = dot(&points[i][2], v);
        scores[i].h = abs64(dot(&points[i][2], n));
        scores[i].quarter = abs64(a) <= error || abs64(b) <= error ? -1 : (a < 0) + 2 * (b < 0);
    }
    int64_t cap = 0;
    for (size_t k = 0; k < n_edges; ++k) {
        const int64_t a = scores[edges[k].i].h, b = scores[edges[k].j].h;
        const int64_t lo = a < b ? a : b;
        if (lo > cap) cap = lo;
    }
    unsigned bad_quarters = 0;
    bool globally_bad = false;
    for (size_t k = 0; k < n_edges; ++k) {
        const Score a = scores[edges[k].i], b = scores[edges[k].j];
        if (a.quarter < 0 || a.quarter != b.quarter) continue;
        bad_quarters |= 1u << a.quarter;
        if ((a.h > b.h ? a.h : b.h) + 2 * error < cap) globally_bad = true;
        if (globally_bad && (bad_quarters & (bad_quarters - 1u)) != 0) return true;
    }
    return false;
}

static bool cover(int chart, int m, const int c[3]) {
    ++n_boxes;
    if (m > max_m) max_m = m;
    if (closes(chart, m, c)) {
        ++n_leaves;
        return true;
    }
    if (m >= (1 << MAX_DEPTH)) {
        printf("UNCLOSED chart=%d m=%d centre=(%d,%d,%d) boxes=%zu\n", chart, m, c[0], c[1], c[2], n_boxes);
        return false;
    }
    for (int child = 0; child < 8; ++child) {
        int cc[3];
        for (int k = 0; k < 3; ++k) cc[k] = 2*c[k] + ((child >> k) & 1 ? 1 : -1);
        if (!cover(chart, 2*m, cc)) return false;
    }
    return true;
}

int main(int argc, char **argv) {
    if (argc != 2) { fputs("usage: far090_cover d2_at_scale_10^15 < rows\n", stderr); return 2; }
    char *end = NULL;
    const int64_t bound = strtoll(argv[1], &end, 10);
    if (end == argv[1] || *end != '\0' || bound <= 0 || bound > INT64_C(1000000000000000) || !load(bound)) {
        fputs("invalid bound or points; require positive bound and at least one far pair\n", stderr);
        return 2;
    }
    for (int chart = 0; chart < 4; ++chart) {
        if (!cover(chart, 1, (int[3]){0, 0, 0})) return 1;
        printf("chart %d closed; cumulative boxes=%zu leaves=%zu m_max=%d\n", chart, n_boxes, n_leaves, max_m);
    }
    printf("COVERED: d2 >= %" PRId64 "/10^15, %zu far pairs; global and single-quarter cuts.\n", bound, n_edges);
    return 0;
}
