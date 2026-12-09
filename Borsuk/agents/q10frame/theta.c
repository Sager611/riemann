/* One pressured theta. Outward integer QA; use the analytic identities in R1 for d²=3. */
#define main inherited_mesh_main
#include "../q10deep2/replay.c"
#undef main

enum { N = 801, M = (N - 1) / 2, K = 200, L = 3, PATH = L + N,
       HIGH = PATH + 3, PIN = HIGH + 4, COUNT = PIN + 6, ALL = 63 };
static const int high_j[4] = {0, N - 1, M - 1, M};
static const int pressure[2] = {L, L + M};
static const int bad_high[4] = {3, 4, 3, 4};
static Pt xx[COUNT];
static unsigned char graph[COUNT][COUNT]; /* 1: strict D-edge; 2: exact diameter */

static bool lt(I a, I b) { return a.hi < b.lo; }
static bool contains(I a, I b) { return a.lo <= b.lo && b.hi <= a.hi; }
static I imax(I a, I b) {
    return iv(a.lo > b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi);
}

/* Range reduction to [0,pi/2]; 9 Taylor terms, error < 2^-28. */
static I sin_pi(int k, int den) {
    k %= 2 * den;
    if (k < 0) k += 2 * den;
    const bool minus = k >= den;
    if (minus) k -= den;
    if (2 * k > den) k = den - k;
    if (k == 0) return r(0, 1);
    if (2 * k == den) return r(minus ? -1 : 1, 1);
    const I pi = iv(r(3141592653, 1000000000).lo, r(3141592654, 1000000000).hi);
    const I x = times(pi, r(k, den)), x2 = sq(x);
    I s = x, term = x;
    for (int j = 1; j <= 8; ++j) {
        term = times(times(term, x2), r(1, 2 * j * (2 * j + 1)));
        s = j % 2 == 0 ? plus(s, term) : sub(s, term);
    }
    s = iv(s.lo - 1, s.hi + 1);
    return minus ? neg(s) : s;
}
static I cos_pi(int k, int den) { return sin_pi(den + 2 * k, 2 * den); }

/* W = (a0,g). Transverse input = (e,e1,n); output = (e0,e1,c). */
static Pt point(I a, I g, I e, I t, I n) {
    const I ca = r(1599, 1601), sa = r(80, 1601);
    return (Pt){{a, g, sub(times(ca, e), times(sa, n)), t,
                 plus(times(sa, e), times(ca, n))}};
}
static void add_edge(int a, int b, unsigned char kind) {
    require(a != b && graph[a][b] == 0, "distinct fresh expected edge");
    graph[a][b] = graph[b][a] = kind;
}
static void place(bool flatten) {
    const I rr = root(r(3, 4)), one = r(1, 1), zero = r(0, 1);
    xx[0].v[0] = one;
    xx[1].v[0] = xx[2].v[0] = r(-1, 2);
    xx[1].v[1] = rr; xx[2].v[1] = neg(rr);
    for (int i = 0; i < 3; ++i) add_edge(i, (i + 1) % 3, 2);
    for (int j = 0; j < N; ++j) {
        xx[L + j] = point(zero, zero, times(rr, cos_pi(2 * j, N)), times(rr, sin_pi(2 * j, N)), zero);
        add_edge(L + j, L + (j + M) % N, 1);
    }
    const I co = cos_pi(2 * K, N), si = sin_pi(2 * K, N);
    const int offsets[3] = {-2, 0, 2}, lifts[3] = {2, flatten ? 1 : 4, 2};
    for (int k = 0; k < 3; ++k) {
        const I du = r(offsets[k], 765), dv = r(lifts[k], 765);
        const I sc = divp(k == 1 ? neg(rr) : rr, root(plus(one, plus(sq(du), sq(dv)))));
        xx[PATH + k] = point(zero, zero, times(sc, sub(co, times(du, si))),
                             times(sc, plus(si, times(du, co))), times(sc, dv));
    }
    add_edge(L + K + M, PATH, 1); add_edge(PATH, PATH + 1, 1);
    add_edge(PATH + 1, PATH + 2, 1); add_edge(PATH + 2, L + K + M + 1, 1);

    const I p0 = divp(r(5, 8), rr), p = divp(p0, cos_pi(1, N)), t = r(17, 100);
    const I w = root(sub(r(3, 4), sq(times(p, cos_pi(1, 2 * N)))));
    const I z = root(sub(sub(sub(one, sq(t)), sq(w)), sq(p)));
    for (int h = 0; h < 4; ++h) {
        const int j = high_j[h];
        xx[HIGH + h] = point(t, j < M ? w : neg(w), neg(times(p, cos_pi(2 * j + 1, N))),
                             neg(times(p, sin_pi(2 * j + 1, N))), z);
        add_edge(HIGH + h, L + j, 2); add_edge(HIGH + h, L + (j + 1) % N, 2);
    }
    add_edge(HIGH, HIGH + 3, 2); add_edge(HIGH + 1, HIGH + 2, 2);
    for (int b = 0; b < 2; ++b) {
        const int j = pressure[b] - L;
        const I s = r(b == 0 ? 3 : 1, 10), zp = root(sub(sub(one, sq(p0)), sq(s)));
        for (int a = 0; a < 3; ++a) {
            const int k = PIN + 3 * b + a;
            xx[k] = point(times(s, xx[a].v[0]), times(s, xx[a].v[1]),
                          neg(times(p0, cos_pi(2 * j, N))), neg(times(p0, sin_pi(2 * j, N))), zp);
            add_edge(k, L + j, 2);
        }
    }
}

static int other_reserve(int a, int b) {
    for (int j = 3; j < 6; ++j) if (j != a && j != b) return j;
    require(false, "3 reserves against two colours");
    return -1;
}
static void geometry_and_global_colouring(void) {
    const I three = r(3, 1), d2 = sub(three, r(1, 65536)), zero = r(0, 1);
    int col[COUNT] = {0, 1, 2};
    for (int i = 0; i < N; ++i) col[L + (M * i) % N] = i == N - 1 ? 5 : 3 + i % 2;
    col[PATH + 1] = col[L + K + M];
    col[PATH] = other_reserve(col[PATH + 1], col[L + K + M]);
    col[PATH + 2] = other_reserve(col[PATH + 1], col[L + K + M + 1]);
    for (int h = 0; h < 4; ++h) col[HIGH + h] = col[L + (high_j[h] + M + 1) % N];
    for (int k = PIN; k < COUNT; ++k) col[k] = other_reserve(col[pressure[(k - PIN) / 3]], -1);
    int count[3] = {0};
    for (int j = 0; j < COUNT; ++j) {
        const bool low = L <= j && j < HIGH;
        require(contains(norm2(xx[j].v, 5), low ? r(3, 4) : r(1, 1)), "analytic norm identity enclosure");
        require(!low || col[j] >= 3, "low uses a reserve");
        for (int i = 0; i < j; ++i) {
            I d[5];
            for (int k = 0; k < 5; ++k) d[k] = sub(xx[i].v[k], xx[j].v[k]);
            const I ds = norm2(d, 5);
            const unsigned char g = graph[i][j];
            const bool ok = lt(zero, ds) && (g == 0 ? lt(ds, d2) :
                lt(d2, ds) && (g == 1 ? lt(ds, three) : contains(ds, three)) && col[i] != col[j]);
            if (!ok) fprintf(stderr, "pair %d,%d kind %u\n", i, j, (unsigned)g);
            require(ok, "complete distance graph and global colouring");
            ++count[g];
        }
    }
    require(count[1] == N + 4 && count[2] == 19, "far counts");
    printf("strict near/unit/short pairs: %d/%d/%d\n", count[1], count[2], count[0]);
}

static unsigned bit(int k) { return 1u << (unsigned)k; }
static unsigned mask(int v, const int *high_col, int drop, bool mutate) {
    unsigned out = ALL;
    for (int k = 0; k < COUNT; ++k) {
        if (k == drop || !graph[k][v]) continue;
        if (k < L) out &= ~bit(k);
        if (k >= PIN && !(mutate && k == PIN + 1 && v == pressure[0])) out &= ~bit((k - PIN) % 3);
        if (HIGH <= k && k < PIN && high_col != NULL) out &= ~bit(high_col[k - HIGH]);
    }
    return out;
}
static void check_frames(bool mutate) {
    const I hr = root(r(3, 4)), threshold = sub(r(2, 5), r(1, 20480)), drift = r(1, 500);
    for (int k = L; k < COUNT; ++k) {
        Pt x = xx[k];
        I l = x.v[0];
        for (int j = 1; j < 3; ++j) l = imax(l, plus(times(xx[j].v[0], x.v[0]), times(xx[j].v[1], x.v[1])));
        const I l1 = times(r(-1, 2), x.v[2]), l2 = times(hr, x.v[3]);
        const I m = imax(x.v[2], imax(plus(l1, l2), sub(l1, l2)));
        const I score = sub(plus(l, x.v[4]), m), rev = sub(sub(l, x.v[4]), m);
        require(lt(plus(rev, drift), threshold) && lt(plus(neg(x.v[4]), drift), r(7, 10)), "reverse cap: no strip or band");
        if (k < PIN) require(lt(plus(score, drift), threshold) && lt(plus(x.v[4], drift), r(7, 10)), "base cap: residual");
        else if (k < PIN + 3) require(lt(plus(r(2, 5), drift), score), "base cap: first pins strictly top");
        else require(lt(plus(r(7, 10), drift), x.v[4]), "base cap: other pins high band");
        if (k >= HIGH) require(lt(r(9, 10000), norm2(x.v, 2)), "high W projection excludes all patches");
    }
    for (int h = HIGH; h < PIN; ++h) require(mask(h, NULL, -1, false) == ALL, "four high lists full");
    for (int b = 0; b < 2; ++b) {
        const int v = pressure[b];
        const unsigned initial = mask(v, NULL, -1, mutate), after = mask(v, bad_high, -1, mutate);
        if (initial != 56u || after != 32u) fprintf(stderr, "pressure %d masks %u -> %u\n", b, initial, after);
        require(initial == 56u && after == 32u, "genuine joint A/B deletion");
        for (int a = 0; a < 3; ++a)
            require(mask(v, bad_high, PIN + 3 * b + a, false) == (32u | bit(a)), "each pin deletion restores its unique loan");
        for (int h = 2 * b; h < 2 * b + 2; ++h)
            require(mask(v, bad_high, HIGH + h, false) == (32u | bit(bad_high[h])), "each high deletion restores its unique B");
    }
    int tested = 0, no = 0;
    for (int a = 0; a < 6; ++a) for (int b = 0; b < 6; ++b)
        for (int c = 0; c < 6; ++c) for (int d = 0; d < 6; ++d) {
            if (a == d || b == c) continue;
            const int col[4] = {a, b, c, d};
            const unsigned x = mask(pressure[0], col, -1, false), y = mask(pressure[1], col, -1, false);
            require(x != 0 && y != 0, "each pressure list nonempty");
            ++tested;
            if (x == y && (x & (x - 1u)) == 0u) ++no;
        }
    require(tested == 900 && no == 6, "base cap high-colouring counts");
    printf("base cap: %d/%d proper high colourings blocked; both 56 -> 32 in the sign choice\n", no, tested);
}

int main(int argc, char **argv) {
    const bool mutate = argc == 2 && !strcmp(argv[1], "--mutate");
    const bool flatten = argc == 2 && !strcmp(argv[1], "--flatten");
    require(argc == 1 || mutate || flatten, "usage: theta [--mutate|--flatten]");
    place(flatten);
    geometry_and_global_colouring();
    check_frames(mutate);
    puts("all frames and ties extend by restricting the global reserve colouring");
    return 0;
}
