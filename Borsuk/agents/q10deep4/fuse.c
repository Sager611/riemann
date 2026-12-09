/* Directed replay of the skew double fusion in REVIEW_REQUEST2.md.
 * All squared-distance equalities follow from its algebraic identities. */
#define main inherited_mesh_main
#include "../q10deep2/replay.c"
#undef main

enum { N = 65, Y = 3, PIN0 = Y + 4, PIN1 = PIN0 + 4, PIN2 = PIN1 + 4,
       LOW0 = PIN2 + 2, COUNT = LOW0 + 2 * N, ALL = 63 };
static Pt fusion[COUNT];
static bool lt(I a, I b) { return a.hi < b.lo; }
static bool gt(I a, I b) { return lt(b, a); }
static bool has(I a, I b) { return a.lo <= b.lo && b.hi <= a.hi; }
static I dist(Pt a, Pt b) {
    I d[5];
    for (int i = 0; i < 5; ++i) d[i] = sub(a.v[i], b.v[i]);
    return norm2(d, 5);
}
static I dotw(Pt a, Pt b) {
    return plus(times(a.v[0], b.v[0]), times(a.v[1], b.v[1]));
}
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
        s = (j % 2 == 0) ? plus(s, term) : sub(s, term);
    }
    s = iv(s.lo - 1, s.hi + 1);
    return minus ? neg(s) : s;
}
static I cos_pi(int k, int den) { return sin_pi(den + 2 * k, 2 * den); }
static I lateral(Pt x) { return root(norm2(x.v + 2, 2)); }

static I support(Pt x) {
    I L = dotw(x, fusion[0]);
    for (int k = 1; k < 3; ++k) {
        const I other = dotw(x, fusion[k]);
        L = iv(L.lo > other.lo ? L.lo : other.lo, L.hi > other.hi ? L.hi : other.hi);
    }
    return L;
}
static Pt basis(I a, I b, I g, I e0, I e1, I rr) {
    return (Pt){{sub(times(rr, b), times(r(1, 2), a)), g, e0, e1, plus(times(rr, a), times(r(1, 2), b))}};
}
static int owner(int index) { return index < PIN1 ? 0 : (index < PIN2 ? 1 : 2); }

static void place(bool flatten) {
    const I rr = root(r(3, 4)), one = r(1, 1), half = r(1, 2), zero = r(0, 1);
    const I qv = r(3, 5), qe = r(4, 5);
    fusion[0].v[0] = one;
    fusion[1].v[0] = fusion[2].v[0] = neg(half);
    fusion[1].v[1] = rr; fusion[2].v[1] = neg(rr);
    const I a = r(99, 100), k = divp(sub(one, a), times(r(2, 1), rr));
    const I g1 = root(sub(sub(one, sq(a)), sq(k)));
    const I g2 = neg(root(sub(sub(one, sq(a)), times(r(2, 1), sq(k)))));
    const I a0 = r(7, 10), b0 = root(r(12, 25)), k0 = divp(sub(one, a0), times(r(2, 1), rr));
    for (int s = 0; s < 2; ++s) {
        const I vh = s == 0 ? rr : neg(rr), vk = s == 0 ? neg(k) : k;
        const I vk0 = s == 0 ? neg(k0) : k0;
        fusion[Y + s] = basis(neg(half), zero, zero, zero, vh, rr);
        fusion[Y + 2 + s] = basis(neg(half), times(vh, qv), zero, times(vh, qe), zero, rr);
        fusion[PIN0 + s] = basis(zero, root(r(2, 3)), zero, zero, s == 0 ? neg(divp(one, times(r(2, 1), rr))) : divp(one, times(r(2, 1), rr)), rr);
        fusion[PIN0 + 2 + s] = basis(a0, plus(times(b0, qe), times(vk0, qv)), zero,
                                       sub(times(vk0, qe), times(b0, qv)), zero, rr);
        fusion[PIN1 + s] = basis(a, zero, g1, zero, vk, rr);
        fusion[PIN1 + 2 + s] = basis(a, times(vk, qv), g1, times(vk, qe), zero, rr);
        fusion[PIN2 + s] = basis(a, times(vk, qv), g2, times(vk, qe), vk, rr);
    }
    for (int i = Y; i < PIN0; ++i) {
        const Pt x = fusion[i];
        require(lt(sub(plus(support(x), x.v[4]), times(half, lateral(x))), r(21, 100)) &&
                lt(x.v[4], r(-17, 100)), "tips deep for every roll");
    }
    for (int i = PIN0; i < LOW0; ++i) {
        const Pt f = fusion[i];
        const int j = owner(i);
        const I own = dotw(f, fusion[j]);
        for (int k1 = 0; k1 < 3; ++k1) if (j != k1)
            require(gt(own, dotw(f, fusion[k1])), "pin owner strict");
        require(gt(sub(plus(own, f.v[4]), lateral(f)), r(41, 100)) ||
                gt(f.v[4], r(72, 100)), "pin frozen for every roll");
        if (j != 0) require(gt(norm2(f.v, 2), r(1, 10)), "non-A0 pins outside patches");
    }
    const I R = divp(rr, cos_pi(1, 2 * N)), R2 = sq(R);
    const I mu = divp(sub(r(2, 1), R2), r(3, 2)), nu = root(sub(one, sq(mu)));
    const I eta = r(7, 20), zet = root(sub(one, sq(eta))), xi = times(r(1, 4), root(r(7, 1)));
    const I uv = sub(times(mu, qv), times(times(nu, zet), qe));
    const I ue = plus(times(mu, qe), times(times(nu, zet), qv));
    const I ev = times(times(xi, eta), qe), ee = neg(times(times(xi, eta), qv));
    const I invrt2 = root(half);
    for (int j = 0; j < 2; ++j) {
        const Pt x = fusion[Y + 2 * j];
        const I z = times(plus(x.v[2], x.v[3]), invrt2);
        const I p = root(sub(norm2(x.v + 2, 3), sq(z)));
        require(gt(sub(plus(support(x), z), j == 0 ? times(half, p) : p), r(2, 5)), "explicit tilt freezes both positive tips");
    }
    require(gt(R2, r(3, 4)) && lt(R2, r(1501, 2000)), "low radius exact band");
    for (int j = 0; j < N; ++j) {
        const I along = times(R, cos_pi(4 * j + 1, 2 * N));
        const I up = times(R, sin_pi(4 * j + 1, 2 * N));
        fusion[LOW0 + j] = basis(zero, zero, times(nu, along), up, times(mu, along), rr);
        fusion[LOW0 + N + j] = flatten ? fusion[LOW0 + j] :
            basis(zero, plus(times(uv, along), times(ev, up)), neg(plus(times(times(nu, eta), along), times(times(xi, zet), up))),
                  plus(times(ue, along), times(ee, up)), times(r(3, 4), up), rr);
    }
    for (int j = LOW0; j < COUNT; ++j) {
        const Pt x = fusion[j];
        require(lt(sub(plus(support(x), x.v[4]), times(half, lateral(x))), r(39, 100)), "both odd cycles deep at every roll");
        require(lt(x.v[4], r(69, 100)) && gt(R2, r(5329, 10000)) && lt(R2, r(9409, 10000)), "no other low loans");
    }
    for (int i = 0; i < LOW0; ++i) require(has(norm2(fusion[i].v, 5), one), "unit enclosure");
}

static bool exact_edge(int i, int j) {
    if (j < PIN0) {
        if (j < Y) return true;
        return (j - Y) % 2 == 1 && i == j - 1;
    }
    if (j < PIN2) return i == Y + (j - PIN0) % 4;
    if (j < LOW0) return i == Y + j - PIN2 || i == Y + 2 + j - PIN2;
    const int k = (j - LOW0) % N;
    if (i < LOW0) {
        const int tip = Y + 2 * ((j - LOW0) / N);
        return (i == tip && k == 32) || (i == tip + 1 && k == 0);
    }
    return (j - LOW0) / N == (i - LOW0) / N && (j - i == 32 || j - i == 33);
}

static int skew(bool mutate, bool flatten) {
    place(flatten);
    const I three = r(3, 1), far = sub(three, r(1, 65536));
    unsigned high[4] = {ALL, ALL, ALL, ALL}, no_plus_pin[4] = {ALL, ALL, ALL, ALL};
    unsigned low[2 * N];
    int colours[COUNT] = {0, 1, 2, 3, 4, 3, 4};
    for (int i = PIN0; i < LOW0; ++i) colours[i] = 5;
    for (int j = LOW0 + N; j < COUNT; ++j) for (int i = LOW0; i < LOW0 + N; ++i)
        require(lt(dist(fusion[i], fusion[j]), far), "skew cycles have no far cross edge");
    for (int c = 0; c < 2; ++c) for (int j = 0; j < N; ++j) {
        const int k = c * N + (32 * j) % N;
        colours[LOW0 + k] = j == N - 1 ? 5 : 3 + j % 2;
        low[k] = ALL;
    }
    int units = 0, shorts = 0, cross = 0;
    for (int j = 1; j < COUNT; ++j) for (int i = 0; i < j; ++i) {
        const I d = dist(fusion[i], fusion[j]);
        if (!exact_edge(i, j)) {
            if (!lt(d, far)) fprintf(stderr, "short-pair failure %d,%d\n", i, j);
            require(lt(d, far), "all nonedges short at D");
            ++shorts;
            continue;
        }
        require(gt(d, far) && has(d, three), "declared unit identity enclosure");
        require(colours[i] != colours[j], "frame-independent residual reserve colouring");
        ++units;
        if (Y <= i && i < PIN0 && PIN0 <= j && j < LOW0) {
            const unsigned label = (unsigned)owner(j);
            if (!(mutate && i == Y && label == 2u)) high[i - Y] &= ~(1u << label);
            if (j != PIN2) no_plus_pin[i - Y] &= ~(1u << label);
        }
        if (Y <= i && i < PIN0 && j >= LOW0) {
            low[j - LOW0] &= ~(1u << (unsigned)colours[i]);
            ++cross;
        }
    }
    printf("units/shorts %d/%d, mixed %d, high %u,%u;%u,%u omitting shared +pin %u,%u;%u,%u\n",
           units, shorts, cross, high[0], high[1], high[2], high[3],
           no_plus_pin[0], no_plus_pin[1], no_plus_pin[2], no_plus_pin[3]);
    require(units == 151 && shorts == COUNT * (COUNT - 1) / 2 - units && cross == 4, "graph counts");
    for (int j = 0; j < 4; ++j)
        require(high[j] == 56u && no_plus_pin[j] == (j % 2 == 0 ? 60u : 56u), "actual high lists");
    for (int k = 0; k < 2 * N; ++k) {
        const unsigned mask = (k % N == 0) ? 47u : ((k % N == 32) ? 55u : ALL);
        require(low[k] == mask && (mask & (1u << (unsigned)colours[LOW0 + k])) != 0u, "actual low masks");
    }
    puts("two disjoint 65-cycles extend at D and diameter, every frame and allowed ties");
    return 0;
}

enum { OL = 3, OH = OL + N, OP = OH + N, OC = OP + 3 * N };
static Pt overlap[OC];
static bool plus_side(int j) { return j < 32; }

static void place_overlap(void) {
    const I rr = root(r(3, 4)), one = r(1, 1), zero = r(0, 1), half = r(1, 2);
    const I cd = cos_pi(1, 2 * N), R = divp(rr, cd), R2 = sq(R);
    const I pp = divp(sub(r(2, 1), R2), times(times(r(2, 1), R), cos_pi(1, N)));
    const I hs = root(sub(r(3, 4), sq(times(pp, cd))));
    const I ht = root(sub(sub(one, sq(pp)), sq(hs)));
    require(gt(R2, r(3, 4)) && lt(R2, r(1501, 2000)), "overlap low radius");
    overlap[0].v[0] = one;
    overlap[1].v[0] = overlap[2].v[0] = neg(half);
    overlap[1].v[1] = rr; overlap[2].v[1] = neg(rr);
    for (int j = 0; j < N; ++j) {
        const I c0 = cos_pi(2 * j, N), s0 = sin_pi(2 * j, N);
        const I cp = cos_pi(2 * j + 1, N), sp = sin_pi(2 * j + 1, N);
        overlap[OL + j] = (Pt){{zero, zero, times(R, c0), times(R, s0), zero}};
        const Pt y = {{neg(ht), plus_side(j) ? hs : neg(hs), neg(times(pp, cp)), neg(times(pp, sp)), zero}};
        overlap[OH + j] = y;
        require(lt(sub(plus(times(half, ht), times(rr, hs)), times(half, pp)), r(31, 100)), "overlap high residual");
        for (int i = 0; i < 3; ++i) {
            Pt f = {{i == 0 ? r(9, 10) : r(-1, 200), i == 0 ? zero : r(i == 1 ? 1 : -1, 1000), zero, zero, zero}};
            const I k = divp(plus(half, dotw(f, y)), pp);
            f.v[2] = times(k, cp); f.v[3] = times(k, sp);
            f.v[4] = root(sub(sub(one, norm2(f.v, 2)), sq(k)));
            const I own = dotw(f, overlap[i]);
            for (int l = 0; l < 3; ++l) if (i != l)
                require(gt(own, dotw(f, overlap[l])), "overlap pin strict owner");
            if (i == 0) require(gt(sub(plus(own, f.v[4]), k), r(2, 5)), "overlap pin A0 top");
            else require(gt(f.v[4], r(71, 100)) && lt(f.v[4], r(73, 100)), "overlap pin A1/A2 band, outside patches");
            overlap[OP + 3 * j + i] = f;
        }
    }
}
static bool overlap_edge(int i, int j) {
    if (j < OL) return true;
    if (j < OH) return i >= OL && (j - i == 32 || j - i == 33);
    if (j < OP) {
        const int h = j - OH;
        if (i < OH) return i == OL + h || i == OL + (h + 1) % N;
        return plus_side(i - OH) != plus_side(h) && (j - i == 32 || j - i == 33);
    }
    return i == OH + (j - OP) / 3;
}

static int check_overlap(bool mutate) {
    place_overlap();
    const I three = r(3, 1), far = sub(three, r(1, 65536));
    int colour[OC] = {0, 1, 2};
    unsigned high[N], sign_low[N], actual_low[N];
    for (int i = 0; i < N; ++i) {
        colour[OL + (32 * i) % N] = i == N - 1 ? 5 : 3 + i % 2;
        high[i] = sign_low[i] = actual_low[i] = ALL;
    }
    for (int j = 0; j < N; ++j) {
        colour[OH + j] = colour[OL + (j + 33) % N];
        for (int i = 0; i < 3; ++i) colour[OP + 3 * j + i] = 3 + (colour[OH + j] - 2) % 3;
    }
    int units = 0, shorts = 0;
    for (int j = 1; j < OC; ++j) for (int i = 0; i < j; ++i) {
        const I d = dist(overlap[i], overlap[j]);
        if (!overlap_edge(i, j)) {
            if (!lt(d, far)) fprintf(stderr, "overlap short-pair failure %d,%d\n", i, j);
            require(lt(d, far), "overlap nonedge short at D");
            ++shorts;
            continue;
        }
        require(gt(d, far) && has(d, three) && colour[i] != colour[j], "overlap unit enclosure and pullback colouring");
        ++units;
        if (OH <= i && i < OP && j >= OP) high[i - OH] &= ~(1u << (unsigned)((j - OP) % 3));
        if (OL <= i && i < OH && OH <= j && j < OP) {
            const unsigned bit = plus_side(j - OH) ? 3u : 4u;
            if (!(mutate && i == OL && j == OH + N - 1)) sign_low[i - OL] &= ~(1u << bit);
            actual_low[i - OL] &= ~(1u << (unsigned)colour[j]);
        }
    }
    printf("overlap units/shorts %d/%d, two-reserve masks %u,%u; pullback masks %u,%u\n",
           units, shorts, sign_low[0], sign_low[32], actual_low[0], actual_low[32]);
    require(units == 457 && shorts == OC * (OC - 1) / 2 - units, "overlap graph counts");
    for (int j = 0; j < N; ++j) {
        const unsigned want = j == 0 || j == 32 ? 39u : (plus_side(j) ? 55u : 47u);
        require(high[j] == 56u && sign_low[j] == want, "overlap actual two-reserve lists");
        require((actual_low[j] & (1u << (unsigned)colour[OL + j])) != 0u, "overlap actual pullback list");
    }
    return 0;
}

int main(int argc, char **argv) {
    require(argc <= 2, "usage: fuse [--mutate|--flatten|--overlap|--overlap-mutate]");
    if (argc == 1) return skew(false, false);
    if (strcmp(argv[1], "--mutate") == 0) return skew(true, false);
    if (strcmp(argv[1], "--flatten") == 0) return skew(false, true);
    if (strcmp(argv[1], "--overlap") == 0) return check_overlap(false);
    if (strcmp(argv[1], "--overlap-mutate") == 0) return check_overlap(true);
    require(false, "unknown mode");
    return 1;
}
