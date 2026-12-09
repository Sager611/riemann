/* Exact interval QA of the mixed-plane cycle in REVIEW_REQUEST3.md. */
#define main single_gadget_replay
#include "replay.c"
#undef main

enum { UNION_SIZE = 9 + 3 * (SZ - 5) };
static Pt all[UNION_SIZE];
static bool far_edge[UNION_SIZE][UNION_SIZE];

static Pt placement(Pt x, int normal, int axis) {
    const int lateral = 3 - normal - axis;
    Pt y = x;
    y.v[2 + normal] = x.v[1];
    y.v[1] = x.v[2];
    y.v[2 + lateral] = x.v[3];
    y.v[2 + axis] = x.v[4];
    return y;
}
static int index_in_union(int copy, int i) {
    if (i == 0) return 0;
    if (i <= 2) return 1 + 2 * copy + (i - 1);
    if (i <= 4) return 1 + 2 * ((copy + 1) % 3) + (i - 3);
    return 9 + (SZ - 5) * copy + (i - 5);
}
static I dist2(Pt a, Pt b) {
    I diff[5];
    for (int k = 0; k < 5; ++k) diff[k] = sub(a.v[k], b.v[k]);
    return norm2(diff, 5);
}
static int mutation(void) {
    /* Copies 0 and 1 now have the same carried contact plane and different axes. */
    for (int i = X0; i < SZ; ++i) for (int j = X0; j < SZ; ++j) {
        const I dsq = dist2(placement(pts[i], 0, 1), placement(pts[j], 0, 2));
        if (dsq.lo > 3 * S) {
            fprintf(stderr, "Repeated-plane mutation: cross pair %d/%d, d² ≥ %lld/%lld > 3\n",
                    i, j, (long long)dsq.lo, (long long)S);
            return 1;
        }
    }
    fputs("ERROR: repeated-plane mutation not detected\n", stderr);
    return 2;
}
int main(int argc, char **argv) {
    require(argc == 1 || (argc == 2 && strcmp(argv[1], "--mutate") == 0), "usage: mixed [--mutate]");
    data();
    if (argc == 2) return mutation();
    all[7] = pts[1]; all[8] = pts[2];
    for (int copy = 0; copy < 3; ++copy) for (int i = 0; i < SZ; ++i) {
        const int a = index_in_union(copy, i);
        all[a] = placement(pts[i], copy, (copy + 1) % 3);
        for (int j = 0; j < i; ++j) if (edges[i][j]) {
            const int b = index_in_union(copy, j);
            far_edge[a][b] = far_edge[b][a] = true;
        }
    }
    far_edge[7][0] = far_edge[8][0] = far_edge[8][7] = true;
    const int64_t d = 3 * S - S / 65536;
    int near = 0, far = 0;
    for (int i = 0; i < UNION_SIZE; ++i) for (int j = 0; j < i; ++j) {
        const I dsq = dist2(all[i], all[j]);
        const bool ok = far_edge[i][j] ? dsq.lo > d && dsq.lo <= 3 * S && dsq.hi >= 3 * S : dsq.hi < d;
        if (!ok) fprintf(stderr, "pair %d/%d expected edge=%d; bound [%lld,%lld]/%lld\n", i, j,
                         far_edge[i][j], (long long)dsq.lo, (long long)dsq.hi, (long long)S);
        require(ok, "mixed graph identity or separation");
        if (far_edge[i][j]) ++far; else ++near;
    }
    require(far == 780 && near == UNION_SIZE * (UNION_SIZE - 1) / 2 - far, "mixed graph counters");
    printf("Mixed cycle: %d points, %d unit identities, %d strict short-pair intervals\n", UNION_SIZE, far, near);
    return 0;
}
