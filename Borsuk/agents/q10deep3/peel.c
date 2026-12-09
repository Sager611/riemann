/* Exact base-frame replay of the reviewed 249-point mesh. */
#define main mesh_replay_main
#include "../q10deep2/replay.c"
#undef main

static int bits(unsigned n) {
    int k = 0;
    for (; n; n >>= 1) k += (int)(n & 1u);
    return k;
}

static int frozen(int i) {
    const I *x = pts[i].v;
    if (i < 3) return i;
    int owner = 0;
    I L = times(x[0], pts[0].v[0]);
    for (int j = 1; j < 3; ++j) {
        const I w = plus(times(x[0], pts[j].v[0]), times(x[1], pts[j].v[1]));
        if (L.hi < w.lo) owner = j;
        if (w.lo > L.lo) L.lo = w.lo;
        if (w.hi > L.hi) L.hi = w.hi;
    }
    I m = x[2];
    for (int j = 1; j < 3; ++j) {
        const I proj = plus(times(x[2], pts[j].v[0]), times(x[3], pts[j].v[1]));
        if (proj.lo > m.lo) m.lo = proj.lo;
        if (proj.hi > m.hi) m.hi = proj.hi;
    }
    const I score = sub(plus(L, x[4]), m);
    const bool top = score.lo > r(8191, 20480).hi || x[4].lo >= r(7, 10).hi;
    if (top) {
        /* By the exact W coordinates: sites +v*a0, bridges -v*a0,
           positive tip -a0/2, pins ai/4. Resolve W ties to A1. */
        if (i == 3 || i >= Y0) return 1;
        if (i >= X0) return 0;
        require(i == 5 || i == 6, "unexpected fixed nonmesh point");
        require(owner == i - 4, "strict pin owner");
        return owner;
    }
    require(score.hi < r(8191, 20480).lo && x[4].hi < r(7, 10).lo, "strict below top/high");
    const I N = norm2(x, 5);
    require(N.lo > sq(r(73, 100)).hi, "outside central loan");
    if (N.hi >= sq(r(97, 100)).lo) require(x[4].hi < r(47, 100).lo, "outside patches by height");
    return -1;
}

int main(int argc, char **argv) {
    require(argc == 1 || (argc == 2 && strcmp(argv[1], "--mutate") == 0), "usage: peel [--mutate]");
    data(); geometry(); minimal();
    int F[SZ], order[SZ], col[SZ], count = 0, live = 0, slack = 6;
    bool active[SZ];
    unsigned allowed[SZ];
    for (int i = 0; i < SZ; ++i) {
        F[i] = col[i] = frozen(i);
        active[i] = F[i] == -1;
        if (active[i]) ++live;
    }
    if (argc == 2) F[6] = -1;  /* omit the genuine A2 deletion */
    require(!active[3] && !active[5] && !active[6] && active[4], "tip and pin status");
    int hist[7] = {0};
    for (int i = 0; i < SZ; ++i) {
        allowed[i] = 63u;
        if (!active[i]) continue;
        int deg = 0;
        for (int j = 0; j < SZ; ++j) if (edges[i][j]) {
            if (F[j] >= 0) allowed[i] &= ~(1u << F[j]);
            if (active[j]) ++deg;
        }
        ++hist[bits(allowed[i])];
        if (i != 4 && bits(allowed[i]) - deg < slack) slack = bits(allowed[i]) - deg;
    }
    require(allowed[4] == 56u && hist[3] == 1, "negative tip list must be exactly three B's");
    require(slack >= 1, "all nontips eligible before peeling");
    printf("Residual: %d; list sizes 3,4,5,6: %d,%d,%d,%d; nontip minimum list-degree=%d\n",
           live, hist[3], hist[4], hist[5], hist[6], slack);
    for (int k = 0; k < 3; ++k) {
        printf("Fixed A%d:", k);
        for (int i = 0; i < SZ; ++i) if (F[i] == k) printf(" %d", i);
        printf("; deletes A%d at:", k);
        for (int i = 0; i < SZ; ++i) if (active[i] && !(allowed[i] & (1u << k))) printf(" %d", i);
        putchar('\n');
    }
    for (int i = 0; i < SZ; ++i) if (active[i] && i != 4) order[count++] = i;
    order[count++] = 4;
    require(count == live, "order covers residual");
    for (int i = count - 1; i >= 0; --i) {
        const int x = order[i];
        unsigned mask = allowed[x];
        for (int j = 0; j < SZ; ++j) if (edges[x][j] && col[j] >= 0) mask &= ~(1u << col[j]);
        require(mask != 0u, "greedy reinsertion");
        for (int k = 0; k < 6; ++k) if (mask & (1u << k)) { col[x] = k; break; }
    }
    for (int i = 0; i < SZ; ++i) {
        require(col[i] >= 0 && (F[i] < 0 || F[i] == col[i]), "fixed-colour fidelity and coverage");
        for (int j = 0; j < i; ++j) if (edges[i][j]) require(col[i] != col[j], "actual extension");
    }
    printf("Empty degree kernel; %d greedy reinsertions verified.\n", count);
    return 0;
}
