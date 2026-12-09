/* Directed replay of the two exact fixtures in REVIEW_REQUEST.md.
 * The proof supplies equality at 3; interval overlap is not an equality test. */
#define main inherited_mesh_main
#include "../q10deep2/replay.c"
#undef main

enum { LOW = 65, RIM = 1025, ALL = 63 };
static bool lt(I a, I b) { return a.hi < b.lo; }
static bool gt(I a, I b) { return lt(b, a); }
static bool has(I a, I b) { return a.lo <= b.lo && b.hi <= a.hi; }
static I max_i(I a, I b) {
    return iv(a.lo > b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi);
}
static I dist(Pt a, Pt b) {
    I d[5];
    for (int i = 0; i < 5; ++i) d[i] = sub(a.v[i], b.v[i]);
    return norm2(d, 5);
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
    s = iv(s.lo - 1, s.hi + 1); /* |x|^19 / 19! < 2^-28 on [0, pi/2]. */
    return minus ? neg(s) : s;
}
static I cos_pi(int k, int den) { return sin_pi(den + 2 * k, 2 * den); }
static Pt rim(I t, I q, int axis, I rad) {
    Pt y = {0};
    y.v[0] = times(r(1, 4), plus(r(1, 1), times(r(3, 1), t)));
    y.v[axis] = times(rad, q);
    y.v[4] = times(times(rad, r(1, 2)), sub(t, r(1, 1)));
    return y;
}
static I strip(void) { return sub(r(2, 5), r(1, 20480)); }

static void tangent(Pt apex, const Pt *a, I rad, I far, bool mutate) {
    const I one = r(1, 1), three = r(3, 1), cutoff = r(769, 1024);
    const I rad_low = divp(rad, cos_pi(1, 2 * LOW)), N = sq(rad_low);
    const I mu = divp(sub(r(2, 1), N), r(3, 2)), nu = root(sub(one, sq(mu)));
    const I zeta = cos_pi(1, 2 * RIM);
    require(lt(N, cutoff) && gt(N, r(3, 4)), "odd polygon radius");
    require(gt(times(three, sq(zeta)), far), "high rim has odd step cycle");
    Pt lows[LOW];
    int sectors[LOW];
    unsigned at_d[LOW], at_diameter[LOW], loan_d[LOW], loan_diameter[LOW];
    for (int i = 0; i < LOW; ++i) {
        const I along = times(rad_low, cos_pi(4 * i + 1, 2 * LOW));
        const I b0 = times(rad_low, sin_pi(4 * i + 1, 2 * LOW));
        const I w = times(nu, along), b1 = times(mu, along);
        lows[i] = (Pt){{r(0, 1), w, b0, b1, r(0, 1)}};
        at_d[i] = at_diameter[i] = loan_d[i] = loan_diameter[i] = ALL;
        const I support[3] = {plus(times(rad, b1), times(r(1, 2), b0)),
                              plus(neg(times(rad, b1)), times(r(1, 2), b0)), neg(b0)};
        int j = 0;
        if (i != 16) {
            for (int k = 1; k < 3; ++k) if (gt(support[k], support[j])) j = k;
            for (int k = 0; k < 3; ++k) if (j != k)
                require(gt(support[j], support[k]), "strict lateral winner");
        } /* Index 16: p lies exactly along +e0, tied B0/B1. */
        sectors[i] = j;
        require(lt(sub(max_i(times(rad, w), neg(times(rad, w))), support[j]), strip()), "odd site deep");
        require(gt(N, r(5329, 10000)) && lt(N, r(9409, 10000)), "no central or patch loan");
        require(lt(dist(lows[i], apex), far), "short to apex");
        for (int k = 0; k < 3; ++k) require(lt(dist(lows[i], a[k]), far), "short to contact");
        for (int k = 0; k < i; ++k) {
            const I d = dist(lows[i], lows[k]);
            if (i - k == 32 || i - k == 33)
                require(gt(d, far) && has(d, three) && j != sectors[k], "low odd edge / colour");
            else require(lt(d, far), "short low pair");
        }
    }
    int far_mixed = 0, exact_mixed = 0;
    for (int j = 0; j < RIM + 2; ++j) {
        const bool endpoint = j >= RIM;
        const I t = endpoint ? r(0, 1) : cos_pi(2 * j, RIM);
        const I q = endpoint ? r(j == RIM ? 1 : -1, 1) : sin_pi(2 * j, RIM);
        const Pt y = rim(t, q, 3, rad);
        if (lt(q, r(0, 1)) && !lt(dist(y, a[2]), far)) {
            require(gt(y.v[0], r(0, 1)) && gt(plus(plus(y.v[0], y.v[4]), y.v[3]), r(2, 5)),
                    "negative rim near A2 contact is top, not a borrower");
        }
        for (int i = 0; i < LOW; ++i) {
            const bool exact = endpoint && i == (j == RIM ? 32 : 0);
            const I d = dist(lows[i], y);
            if (exact) {
                require(has(d, three), "tangent unit identity enclosure");
                ++exact_mixed;
            } else require(lt(d, three), "mixed nonedge at diameter");
            if (lt(d, far)) continue;
            require(gt(d, far), "decide mixed distance at D");
            require(gt(q, r(0, 1)) || lt(q, r(0, 1)), "nonzero tangent bearing");
            const unsigned label = gt(q, r(0, 1)) ? 3u : 4u;
            require(lt(t, r(1, 100)) && gt(t, r(-1, 100)), "near rim tangency");
            require(lt(y.v[0], r(26, 100)) && lt(y.v[4], r(0, 1)), "tangent high residual");
            require(label != (unsigned)(3 + sectors[i]), "actual low colour avoids B deletion");
            const unsigned loan = label == 4u ? 2u : label;
            at_d[i] &= ~(1u << label);
            loan_d[i] &= ~(1u << loan);
            if (exact) {
                if (!(mutate && i == 0)) at_diameter[i] &= ~(1u << label);
                loan_diameter[i] &= ~(1u << loan);
            }
            ++far_mixed;
        }
    }
    printf("odd %d; mixed D/diameter %d/%d; masks D %u,%u; diameter %u,%u\n",
           LOW, far_mixed, exact_mixed, at_d[0], at_d[32], at_diameter[0], at_diameter[32]);
    require(far_mixed == 6 && exact_mixed == 2, "mixed edge counts");
    for (int i = 0; i < LOW; ++i) {
        const unsigned expected = i == 0 ? 47u : (i == 32 ? 55u : ALL);
        require(at_d[i] == expected && at_diameter[i] == expected, "updated actual masks");
        const unsigned expected_loan = i == 0 ? 59u : expected;
        require(loan_d[i] == expected_loan && loan_diameter[i] == expected_loan &&
                (loan_d[i] & (1u << (unsigned)(3 + sectors[i]))) != 0u, "high A2 loan masks");
    }
    printf("negative rim borrows A2; masks %u,%u at both thresholds\n", loan_d[0], loan_d[32]);
}

static void strict_loan(Pt apex, const Pt *a, I rad, I far) {
    const I alpha = r(7, 50), p = r(11, 20), q = r(1, 1000);
    const I h3 = times(r(2, 1), rad), co = root(sub(r(1, 1), sq(q)));
    const I half_b = times(rad, co);
    const I constant = sub(plus(plus(alpha, sq(alpha)), sq(p)), times(times(h3, q), p));
    const I beta = sub(root(plus(sq(half_b), sub(r(2, 1), constant))), half_b);
    const I w = sub(times(rad, beta), times(r(1, 2), alpha));
    const I z = plus(times(rad, alpha), times(r(1, 2), beta));
    const Pt x = {{w, r(0, 1), p, r(0, 1), z}}, y = rim(neg(co), q, 2, rad);
    const I N = norm2(x.v, 5);
    require(gt(w, r(0, 1)) && gt(p, r(0, 1)) && gt(y.v[2], r(0, 1)), "strict same sector");
    require(lt(sub(plus(w, z), p), strip()) && lt(z, r(7, 10)) &&
            gt(N, r(5329, 10000)) && lt(N, r(769, 1024)), "low residual");
    require(lt(y.v[0], r(0, 1)) && lt(y.v[4], r(0, 1)) &&
            lt(plus(neg(times(r(1, 2), y.v[0])), y.v[4]), strip()), "high residual");
    require(gt(dist(x, y), far) && has(dist(x, y), r(3, 1)), "strict-sector unit edge");
    require(lt(dist(x, apex), far) && has(dist(y, apex), r(3, 1)), "apex distances");
    for (int j = 0; j < 3; ++j) {
        require(lt(dist(x, a[j]), far), "strict control low to contacts");
        if (j == 0)
            require(gt(dist(y, a[j]), far) && lt(dist(y, a[j]), r(3, 1)), "additional D-only A0 deletion");
        else require(lt(dist(y, a[j]), far), "strict control high to other contacts");
    }
    puts("strict same-sector loss B0; borrow A1");
}

int main(int argc, char **argv) {
    require(argc == 1 || (argc == 2 && strcmp(argv[1], "--mutate") == 0), "usage: wheel [--mutate]");
    const I rad = root(r(3, 4)), far = sub(r(3, 1), r(1, 65536));
    const Pt a[3] = {{{r(1, 1), r(0, 1), r(0, 1), r(0, 1), r(0, 1)}},
                     {{r(-1, 2), rad, r(0, 1), r(0, 1), r(0, 1)}},
                     {{r(-1, 2), neg(rad), r(0, 1), r(0, 1), r(0, 1)}}};
    const Pt apex = {{r(-1, 2), r(0, 1), r(0, 1), r(0, 1), rad}};
    strict_loan(apex, a, rad, far);
    tangent(apex, a, rad, far, argc == 2);
    return 0;
}
