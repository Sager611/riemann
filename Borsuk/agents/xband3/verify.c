/* Exact arithmetic QA: shrink constants, cover counts, three instances of §1. */
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void check(bool good, const char *msg) {
    if (!good) {
        fprintf(stderr, "%s\n", msg);
        exit(EXIT_FAILURE);
    }
}

static void constants(bool mutate) {
    const int64_t den = 81 * 41 * 800;
    for (int64_t m = 1; m <= 4; ++m) {
        /* z=m/4, K=n/2. Use the sharper bound at z=1. */
        const int64_t n = 2 * m + 3 - (mutate && m == 4 ? 1 : 0);
        const int64_t a = 21 * (den / 41) +
            (m == 4 ? 7 * (den / 40) : 9 * m * m * (den / 800));
        const int64_t d2 = 64 * (den / 81) +
            (m == 4 ? 35 * (den / 3) : 3 * m * m * (den / 4));
        check(n * n * (den / 6) - n * a - d2 > 0, "shrink inequality failed");
    }
}

static int box_count(int64_t t0) {
    const int64_t k2[] = {5, 7, 7, 9, 11};
    const int64_t lo[][2] = {{1521, 5000}, {8, 25}, {332667, 1000000}};
    int count = 0;
    check(0 < t0 && t0 <= 999, "example T0 outside [1/1000, 999/1000]");
    /* Here T0=t0/1000, T*=9999/10000; keep strips with b_i > lower end. */
    for (size_t i = 0; i < sizeof k2 / sizeof *k2; ++i) {
        for (size_t j = 0; j < sizeof lo / sizeof *lo; ++j) {
            const int64_t l = lo[j][0], d = lo[j][1];
            if (10 * t0 * (6 * d + k2[i] * (d - 3 * l)) > 9999 * 6 * d) ++count;
        }
    }
    return count;
}

typedef struct { int64_t x, y; } Planar;
typedef struct { Planar w; int ray; } Point;

static int64_t norm(Planar w) { return w.x * w.x + 3 * w.y * w.y; }

static Planar rot(Planar w) {
    check((w.x - w.y) % 2 == 0, "rotation would round");
    return (Planar){(-w.x - 3 * w.y) / 2, (w.x - w.y) / 2};
}

static void instance(int64_t z, int64_t n) {
    /* s=z/(n√3); planar (x,y) means (x/(√3D), y/D), D=4nz.
       The n bound keeps every intermediate below INT64_MAX. */
    check(0 < z && z < n && n <= 10000, "invalid sample scale");
    check(5000 * z * z >= 4563 * n * n, "r below row");
    const int64_t d = 4 * n * z;
    const int64_t den = 6 * d * d;
    const int64_t radius = z * d / n;
    const int64_t zz = z * z;
    Point x[9] = {{{-4 * zz, 0}, -1}, {{2 * zz, 2 * zz}, -1}, {{2 * zz, -2 * zz}, -1}};
    Planar lo = {2 * (3 * zz - 2 * n * n), -d / 2}, hi = {lo.x, -lo.y};
    const int64_t h = radius * radius - norm(lo);  /* h equals the numerator of h² over den. */
    check(h > 0, "zero normal component");
    for (int i = 0; i < 3; ++i) {
        x[3 + 2 * i] = (Point){lo, i};
        x[4 + 2 * i] = (Point){hi, i};
        lo = rot(lo);
        hi = rot(hi);
    }
    int edges = 0;
    for (int i = 0; i < 9; ++i) {
        check(2 * norm(x[i].w) + (x[i].ray < 0 ? 0 : h) ==
            2 * radius * radius - (x[i].ray < 0 ? 0 : h), "wrong norm");
        for (int j = 0; j < i; ++j) {
            const Point u = x[i], v = x[j];
            const int64_t b2 = u.ray == v.ray ? 0 : (u.ray < 0 || v.ray < 0 ? h : 3 * h);
            const int64_t dist = 2 * norm((Planar){u.w.x - v.w.x, u.w.y - v.w.y}) + b2;
            check(0 < dist && dist <= den, "duplicate or nonadmissible point");
            check((dist == den) == (u.ray >= 0 && u.ray == v.ray), "unexpected unit pair");
            if (dist == den) ++edges;
        }
    }
    check(edges == 3, "expected three unit chords");
    printf("z/n=%" PRId64 "/%" PRId64 ": 36 pairs, 3 unit chords\n", z, n);
}

int main(int argc, char **argv) {
    const bool mutate = argc == 2 && strcmp(argv[1], "--mutate-bound") == 0;
    check(argc == 1 || mutate, "unexpected argument");
    constants(mutate);
    const int last = box_count(999), mid = box_count(950), first = box_count(903);
    check(last == 15 && mid == 7 && first == 2, "different box counts");
    printf("4 shrink inequalities; residual box counts %d/%d/%d\n", last, mid, first);
    instance(956, 1000);
    instance(99, 100);
    instance(9999, 10000);
    return EXIT_SUCCESS;
}
