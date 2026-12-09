/* Cross-pair replay for the three orthogonal axes in REVIEW_REQUEST2.md. */
#define main single_gadget_replay
#include "replay.c"
#undef main

static Pt copies[3][SZ];

static Pt placement(Pt x, int axis, int tag) {
    const I c = pts[tag].v[0], s = pts[tag].v[1];
    Pt y = x;
    y.v[0] = sub(times(c, x.v[0]), times(s, x.v[1]));
    y.v[1] = plus(times(s, x.v[0]), times(c, x.v[1]));
    for (int k = 0; k < 3; ++k) y.v[2 + (k + axis) % 3] = x.v[2 + k];
    return y;
}
static I dist2(Pt a, Pt b) {
    I diff[5];
    for (int k = 0; k < 5; ++k) diff[k] = sub(a.v[k], b.v[k]);
    return norm2(diff, 5);
}
int main(int argc, char **argv) {
    require(argc == 1 || (argc == 2 && strcmp(argv[1], "--mutate") == 0), "usage: copies [--mutate]");
    const bool mutate = argc == 2;
    data(); geometry();
    for (int axis = 0; axis < 3; ++axis) for (int j = 0; j < SZ; ++j)
        copies[axis][j] = placement(pts[j], axis, mutate && axis == 1 ? 0 : axis);
    const int64_t d = 3 * S - S / 65536;
    int comparisons = 0;
    int64_t worst = 0;
    for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j)
        for (int a = 3; a < SZ; ++a) for (int b = 3; b < SZ; ++b) {
            const I dsq = dist2(copies[i][a], copies[j][b]);
            if (mutate && dsq.lo > 3 * S) {
                fprintf(stderr, "Same-tag mutation: copies %d/%d pair %d/%d exceeds diameter: d² ≥ %lld/%lld\n",
                        i, j, a, b, (long long)dsq.lo, (long long)S);
                return 1;
            }
            if (!mutate && dsq.hi >= d) {
                fprintf(stderr, "copies %d/%d pair %d/%d not short at D_*\n", i, j, a, b);
                return 2;
            }
            if (dsq.hi > worst) worst = dsq.hi;
            ++comparisons;
        }
    if (mutate) { fprintf(stderr, "ERROR: no mutated diameter violation detected\n"); return 2; }
    require(comparisons == 3 * (SZ - 3) * (SZ - 3), "cross-pair coverage");
    printf("%d cross-copy pairs short at D_*; squared upper bound %lld/%lld\n", comparisons,
           (long long)worst, (long long)S);
    return 0;
}
