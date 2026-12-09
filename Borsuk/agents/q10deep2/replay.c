/* Directed-integer QA of the mesh in REVIEW_REQUEST.md. Edge equalities use
 * its algebraic identities; enclosing 3 here only checks data/graph fidelity. */
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define S (INT64_C(1) << 28)
enum { SZ = 249, MENU = 60, X0 = 9, Y0 = X0 + 2 * MENU };
typedef struct { int64_t lo, hi; } I;
typedef struct { I v[5]; } Pt;
static Pt pts[SZ];
static I u[2 * MENU][3];
static bool edges[SZ][SZ], core[SZ];

static void require(bool ok, const char *msg) {
    if (!ok) { fprintf(stderr, "FAIL: %s\n", msg); exit(1); }
}
static I iv(int64_t lo, int64_t hi) {
    require(-8 * S <= lo && lo <= hi && hi <= 8 * S, "interval range");
    return (I){lo, hi};
}
static int64_t fl(int64_t x, int64_t y) { return x / y - (x % y < 0); }
static int64_t cl(int64_t x, int64_t y) { return x / y + (x % y > 0); }
static I r(int64_t n, int64_t d) { return iv(fl(n * S, d), cl(n * S, d)); }
static I plus(I a, I b) { return iv(a.lo + b.lo, a.hi + b.hi); }
static I neg(I a) { return iv(-a.hi, -a.lo); }
static I sub(I a, I b) { return plus(a, neg(b)); }
static I times(I a, I b) {
    const int64_t p[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
    int64_t mn = p[0], mx = p[0];
    for (int i = 1; i < 4; ++i) { if (p[i] < mn) mn = p[i]; if (p[i] > mx) mx = p[i]; }
    return iv(fl(mn, S), cl(mx, S));
}
static I sq(I a) {
    const int64_t x = a.lo * a.lo, y = a.hi * a.hi;
    return iv(a.lo <= 0 && a.hi >= 0 ? 0 : fl(x < y ? x : y, S), cl(x > y ? x : y, S));
}
static I divp(I a, I b) {
    require(b.lo > 0, "positive denominator");
    return times(a, iv(fl(S * S, b.hi), cl(S * S, b.lo)));
}
static int64_t isqrt(int64_t n) {
    int64_t a = 0, b = INT64_C(1) << 31;
    while (b - a > 1) { const int64_t m = (a + b) / 2; if (m * m <= n) a = m; else b = m; }
    return a;
}
static I root(I x) {
    require(x.lo >= 0, "sqrt of negative endpoint");
    const int64_t h = isqrt(x.hi * S);
    return iv(isqrt(x.lo * S), h + (h * h < x.hi * S));
}
static I norm2(const I *x, int count) {
    I ans = r(0, 1);
    for (int i = 0; i < count; ++i) ans = plus(ans, sq(x[i]));
    return ans;
}
static void link(int a, int b) { edges[a][b] = edges[b][a] = true; }
static void bridge(int a, int b, int k, I R, I v) {
    I sum[3];
    for (int i = 0; i < 3; ++i) sum[i] = plus(u[a][i], u[b][i]);
    const I len = root(norm2(sum, 3)), g = times(len, r(1, 2));
    const I rho = times(R, sub(root(plus(r(3, 1), sq(g))), g));
    pts[Y0 + k].v[0] = neg(v);
    for (int i = 0; i < 3; ++i) pts[Y0 + k].v[2 + i] = neg(times(rho, divp(sum[i], len)));
    link(Y0 + k, X0 + a); link(Y0 + k, X0 + b);
}
static void data(void) {
    const I h = r(1, 2), v = r(1, 8), a = root(r(3, 4)), R = root(r(47, 64));
    const I P = sub(times(r(3, 4), root(r(5, 1))), a);
    pts[0].v[0] = r(1, 1);
    pts[1].v[0] = pts[2].v[0] = neg(h);
    pts[1].v[1] = a; pts[2].v[1] = neg(a);
    link(0, 1); link(1, 2); link(2, 0); link(3, 4);
    for (int side = 0; side < 2; ++side) {
        const I sign = r(1 - 2 * side, 1);
        Pt *tip = &pts[3 + side];
        tip->v[0] = neg(h); tip->v[4] = times(sign, a); link(3 + side, 0);
        for (int j = 1; j <= 2; ++j) {
            const int idx = 4 + 2 * side + j;
            pts[idx].v[0] = times(r(1, 4), pts[j].v[0]);
            pts[idx].v[1] = times(r(1, 4), pts[j].v[1]);
            pts[idx].v[4] = times(sign, P); link(idx, 4 - side);
        }
    }
    I co[3], si[3];
    co[0] = divp(root(r(107, 256)), R); si[0] = divp(r(9, 16), R);
    co[2] = divp(root(r(5, 16)), R); si[2] = divp(times(r(3, 4), a), R);
    const I sum[] = {plus(co[0], co[2]), plus(si[0], si[2])};
    const I len = root(norm2(sum, 2));
    co[1] = divp(sum[0], len); si[1] = divp(sum[1], len);
    I ch = h;
    for (int j = 0; j < 3; ++j) ch = root(times(h, plus(r(1, 1), ch)));
    const I sh = root(sub(r(1, 1), sq(ch)));
    I sectorx = r(1, 1), sectory = r(0, 1);
    for (int k = 0; k < 6; ++k) {
        I px = sectorx, py = sectory;
        for (int m = 0; m < 8; ++m) {
            for (int j = 0; j <= 2; ++j) {
                if (m != 0 && j != 0) continue;
                for (int side = 0; side < 2; ++side) {
                    const int id = side * MENU + (j == 0 ? 8 * k + m : 48 + 2 * k + j - 1);
                    u[id][0] = times(px, co[j]); u[id][1] = times(py, co[j]);
                    u[id][2] = side == 0 ? si[j] : neg(si[j]);
                    pts[X0 + id].v[0] = v;
                    for (int i = 0; i < 3; ++i) pts[X0 + id].v[2 + i] = times(R, u[id][i]);
                    if (j == 2) link(X0 + id, 4 - side);
                }
            }
            const I nx = sub(times(ch, px), times(sh, py));
            py = plus(times(sh, px), times(ch, py)); px = nx;
        }
        const I nx = sub(times(h, sectorx), times(a, sectory));
        sectory = plus(times(a, sectorx), times(h, sectory)); sectorx = nx;
    }
    for (int side = 0; side < 2; ++side) {
        const int base = side * MENU;
        for (int k = 0; k < 48; ++k) bridge(base + k, base + (k + 1) % 48, base + k, R, v);
        for (int k = 0; k < 6; ++k) {
            const int j = base + 48 + 2 * k;
            bridge(base + 8 * k, j, j, R, v); bridge(j, j + 1, j + 1, R, v);
        }
    }
}
static void geometry(void) {
    const int64_t three = 3 * S, d = three - S / 65536;
    int far = 0, near = 0;
    for (int i = 0; i < SZ; ++i) {
        const I n = norm2(pts[i].v, 5);
        if (i < 5) require(n.lo <= S && S <= n.hi && n.hi - n.lo < S / 65536, "unit norm identity");
        else require(n.hi <= 769 * (S / 1024), "low norm");
        for (int j = 0; j < i; ++j) {
            I diff[5];
            for (int k = 0; k < 5; ++k) diff[k] = sub(pts[i].v[k], pts[j].v[k]);
            const I dsq = norm2(diff, 5);
            const bool ok = edges[i][j] ? dsq.lo <= three && three <= dsq.hi && dsq.lo > d : dsq.hi < d;
            if (!ok) fprintf(stderr, "pair %d %d expected edge=%d; bound [%lld,%lld]/%lld\n", i, j,
                             edges[i][j], (long long)dsq.lo, (long long)dsq.hi, (long long)S);
            require(ok, "far graph identity or separation");
            if (edges[i][j]) ++far; else ++near;
        }
    }
    require(far == 262 && near == SZ * (SZ - 1) / 2 - far, "graph counters");
    printf("Geometry: %d exact edges, %d pairs strictly shorter than D_*\n", far, near);
}
static int leafbit(int i) {
    for (int j = 0; j < 3; ++j) if (i == X0 + 49 + 4 * j) return 1 << j;
    return 0;
}
static bool blocked(int skip) {
    const int apex = 4;
    if (skip == apex) return false;
    const int fixed[] = {0, 5, 6};
    unsigned mask = 0;
    for (int j = 0; j < 3; ++j) if (fixed[j] != skip && edges[apex][fixed[j]]) mask |= 1u << j;
    if (mask != 7) return false;
    bool seen[SZ] = {false};
    for (int v = X0; v < SZ; ++v) {
        if (!core[v] || v == skip || seen[v]) continue;
        int queue[SZ] = {v}, count = 1, demand = 0;
        seen[v] = true;
        for (int head = 0; head < count; ++head) {
            const int here = queue[head];
            if (edges[here][apex]) demand |= leafbit(here);
            for (int u0 = X0; u0 < SZ; ++u0) if (core[u0] && u0 != skip && !seen[u0] && edges[here][u0]) {
                seen[u0] = true; queue[count++] = u0;
            }
        }
        if (demand == 7) return true;
    }
    return false;
}
static void minimal(void) {
    for (int i = 0; i <= 2; ++i) core[i] = true;
    core[4] = core[5] = core[6] = true;
    for (int i = 0; i <= 32; ++i) core[X0 + i] = true;
    for (int i = 0; i < 32; ++i) core[Y0 + i] = true;
    for (int j = 0; j < 3; ++j) for (int k = 0; k < 2; ++k) {
        core[X0 + 48 + 4 * j + k] = core[Y0 + 48 + 4 * j + k] = true;
    }
    require(blocked(-1), "fixed-frame core must fail Hall");
    int checks = 0;
    for (int j = 3; j < SZ; ++j) if (core[j]) {
        require(!blocked(j), "deleting any noncontact restores Hall"); ++checks;
    }
    require(checks == 80, "deletion coverage");
    puts("83-point core: failure, all 80 noncontact deletions repair.");
}
int main(int argc, char **argv) {
    require(argc == 1 || (argc == 2 && strcmp(argv[1], "--mutate") == 0), "usage: replay [--mutate]");
    data();
    if (argc == 2) pts[X0].v[0] = r(0, 1);
    geometry(); minimal();
    return 0;
}
