/* Directed-interval replay of the local joint deletion in REVIEW_REQUEST2 §7.
 * The symbolic equalities and whole-carrier admissibility are in the proof. */
#define main mesh_replay_main
#include "../q10deep2/replay.c"
#undef main

static I dot(const I *a, const I *b, int n) {
    I s = r(0, 1);
    for (int i = 0; i < n; ++i) s = plus(s, times(a[i], b[i]));
    return s;
}

static I dist2(Pt a, Pt b) {
    I d[5];
    for (int i = 0; i < 5; ++i) d[i] = sub(a.v[i], b.v[i]);
    return norm2(d, 5);
}

static bool gt(I a, I b) { return a.lo > b.hi; }
static bool lt(I a, I b) { return a.hi < b.lo; }

int main(int argc, char **argv) {
    require(argc == 1 || (argc == 2 && strcmp(argv[1], "--mutate") == 0), "usage: joint [--mutate]");
    const I root3 = root(r(3, 1)), invroot2 = divp(r(1, 1), root(r(2, 1)));
    const I h = times(root3, r(1, 2)), small = r(1, 1000);
    const I rad = root(times(r(3, 4), sub(r(1, 1), sq(small))));
    const I N = plus(sq(rad), sq(small));
    const I t = divp(sub(sub(r(2, 1), N), small), root3);
    const I d = divp(t, rad), k = root(sub(r(1, 1), sq(d)));
    const I nd = times(d, invroot2), ek = neg(times(k, invroot2));
    const I normal[3] = {k, nd, nd}, e[3] = {d, ek, ek};
    I c[3];
    for (int i = 0; i < 3; ++i) c[i] = sub(times(r(24, 25), e[i]), times(r(7, 25), normal[i]));
    require(gt(sq(d), r(2, 3)), "other tip shadows bounded by t");
    const I far = sub(r(3, 1), r(1, 65536));
    const I owner[3][2] = {{r(1, 1), r(0, 1)}, {r(-1, 2), h}, {r(-1, 2), neg(h)}};
    Pt x = {0}, ys[3] = {0};
    for (int i = 0; i < 2; ++i) {
        x.v[i] = times(small, owner[0][i]);
        for (int j = 0; j < 3; ++j) ys[j].v[i] = times(small, owner[j][i]);
    }
    for (int i = 0; i < 3; ++i) {
        x.v[2 + i] = neg(times(rad, e[i]));
        for (int j = 0; j < 3; ++j) ys[j].v[2 + i] = times(rad, e[i]);
    }
    require(lt(dot(x.v + 2, c, 3), r(0, 1)) && gt(N, r(5329, 10000)) && lt(N, r(9409, 10000)), "x residual");
    unsigned allowed = 63u;
    for (int i = 0; i < 3; ++i) {
        require(gt(dot(ys[i].v + 2, c, 3), r(7, 10)), "forced height at frozen antipode");
        for (int j = 0; j < 3; ++j) if (j != i)
            require(gt(dot(ys[i].v, owner[i], 2), dot(ys[i].v, owner[j], 2)), "strict W owner");
        const I D2 = dist2(x, ys[i]);
        require(gt(D2, far), "far low edge");
        if (argc == 1 || i != 2) allowed &= ~(1u << i);
    }
    for (int j = 0; j < 3; ++j) for (int s = -1; s <= 1; s += 2) {
        Pt tip = {0};
        for (int i = 0; i < 2; ++i) tip.v[i] = times(r(-1, 2), owner[j][i]);
        tip.v[2 + j] = times(r(s, 1), h);
        const I D2 = dist2(tip, x);
        if (j == 0 && s == 1) {
            const I z = dot(tip.v + 2, c, 3), p = root(sub(sq(h), sq(z)));
            require(gt(z, r(55, 100)) && lt(z, r(57, 100)) && gt(p, r(65, 100)), "residual positive tip in designated roll");
            require(gt(D2, far), "far positive tip");
            allowed &= ~(1u << 3);
        } else require(lt(D2, far), "all other tips short to x");
    }
    printf("Actual joint mask: %u (B1,B2 expected = 48)\n", allowed);
    require(allowed == 48u, "joint list must have exactly B1,B2");
    return 0;
}
