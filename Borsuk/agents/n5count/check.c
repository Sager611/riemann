#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void require(bool ok, const char *what) {
    if (!ok) {
        fprintf(stderr, "FAIL: %s\n", what);
        exit(EXIT_FAILURE);
    }
}

static int bits(unsigned x) { return __builtin_popcount(x); }
static int sign(unsigned s, unsigned x) { return 1 - 2 * (bits(s & x) % 2); }

enum { N = 16, LABELS = 32 };
typedef struct { unsigned x[N]; bool edge[N][N]; } Graph;

static Graph make_graph(void) {
    Graph g = {0};
    int n = 0;
    for (unsigned x = 0; x < LABELS; ++x) {
        if (bits(x) % 2 != 0) continue;
        require(n < N, "mask capacity");
        g.x[n++] = x;
    }
    require(n == N, "even masks");
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            g.edge[i][j] = bits(g.x[i] ^ g.x[j]) == 4;
    return g;
}

static void check_graph(const Graph *g) {
    int edges = 0, nonedges = 0, alpha = 0;
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            int common = 0;
            for (int k = 0; k < N; ++k) common += g->edge[i][k] && g->edge[j][k];
            if (g->edge[i][j]) {
                ++edges;
                require(common == 0, "triangle-free");
            } else {
                ++nonedges;
                require(common == 2, "one square per nonedge");
            }
        }
    }
    for (unsigned set = 1; set < (1U << N); ++set) {
        const int size = bits(set);
        if (size <= alpha) continue;
        bool indep = true;
        for (int i = 0; i < N && indep; ++i)
            for (int j = i + 1; j < N; ++j)
                if ((set & (1U << i)) && (set & (1U << j)) && g->edge[i][j]) indep = false;
        if (indep) alpha = size;
    }
    require(edges == 40 && nonedges == 80 && alpha == 5, "counts");
    for (unsigned s = 0; s < LABELS; ++s) {
        if (bits(s) > 2) continue;
        const int eigen = bits(s) == 0 ? 5 : (bits(s) == 1 ? -3 : 1);
        for (unsigned t = 0; t < LABELS; ++t) {
            if (bits(t) > 2) continue;
            int dot = 0;
            for (int i = 0; i < N; ++i) dot += sign(s ^ t, g->x[i]);
            require(dot == (s == t ? N : 0), "character orthogonality");
        }
        for (int i = 0; i < N; ++i) {
            int sum = 0;
            for (int j = 0; j < N; ++j) if (g->edge[i][j]) sum += sign(s, g->x[j]);
            require(sum == eigen * sign(s, g->x[i]), "adjacency eigenvalue");
        }
    }
}

/* Unit simplex e_i / sqrt(2); midpoint squared gaps in eighths. */
static int gap(const int a[2], const int b[2]) {
    int sum = 0;
    for (int i = 0; i < 6; ++i) {
        const int diff = (a[0] == i) + (a[1] == i) - (b[0] == i) - (b[1] == i);
        sum += diff * diff;
    }
    return sum;
}

static void check_fixture(const int segs[4][2], int first, int second) {
    for (int i = 0; i < 4; ++i) {
        require(segs[i][0] != segs[i][1], "unit segment");
        for (int s = 0; s < 2; ++s) {
            require(segs[i][s] >= 0 && segs[i][s] < 6, "simplex vertex index");
            for (int t = 0; t < 2; ++t)
                require(segs[i][s] != segs[(i + 1) % 4][t], "unit cross edge");
        }
    }
    require(gap(segs[0], segs[2]) == first && gap(segs[1], segs[3]) == second && first + second == 4,
            "sharp square");
}

int main(int argc, char **argv) {
    Graph g = make_graph();
    if (argc == 2 && strcmp(argv[1], "--mutate") == 0) g.edge[0][1] = g.edge[1][0] = true;
    else require(argc == 1, "unexpected argument");
    check_graph(&g);
    const int repeated[4][2] = {{0, 1}, {2, 3}, {0, 1}, {4, 5}};
    const int shared[4][2] = {{0, 1}, {3, 4}, {0, 2}, {3, 5}};
    check_fixture(repeated, 0, 4);
    check_fixture(shared, 2, 2);
    puts("OK: 40 edges, 80 nonedges (40 squares), alpha 5, 16 characters, both sharp squares");
    return EXIT_SUCCESS;
}
