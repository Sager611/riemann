/* Exact menus at integer bearings; graph search uses an angular relaxation. */
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>

static const int n = 8;
static int a[8], owner[8], offsets[4], turn = 360, floor_deg = 60;

typedef struct {unsigned p, q;} Fan;
static Fan fans[3][24];
static int nf[3];

static int mod(int k) {
    return (k + turn) % turn;
}

static void options(void) {
    for (int g = 0; g < 3; ++g) {
        nf[g] = 0;
        for (int s = offsets[g]; s < offsets[g + 1]; ++s) {
            unsigned slots[3] = {0, 0, 0};
            for (int j = offsets[g]; j < offsets[g + 1]; ++j)
                slots[mod(a[j] - a[s]) / (turn / 3)] |= 1U << j;
            for (int p = 0; p < 3; ++p)
                for (int q = 0; q < 3; ++q) {
                    if (p == q) continue;
                    int j = 0;
                    while (j < nf[g] && (fans[g][j].p != slots[p] || fans[g][j].q != slots[q])) ++j;
                    if (j == nf[g]) fans[g][nf[g]++] = (Fan){slots[p], slots[q]};
                }
        }
        if (!nf[g]) fans[g][nf[g]++] = (Fan){0, 0};
    }
}

static uint64_t edge(int i, int j) { return UINT64_C(1) << (8*i+j); }

static uint64_t allowed(void) {
    uint64_t e = 0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            const int d = mod(a[j] - a[i]);
            if (owner[i] != owner[j] && d > floor_deg && d < turn - floor_deg)
                e |= edge(i,j);
        }
    return e;
}

static bool passes(uint64_t e) {
    unsigned reach[256] = {0};
    for (unsigned p = 1; p < 256; ++p) {
        const unsigned j = (unsigned)__builtin_ctz(p);
        reach[p] = reach[p & (p-1U)] | (unsigned)((e >> (8*j)) & UINT64_C(255));
    }
    for (int i = 0; i < nf[0]; ++i) {
        const Fan x = fans[0][i];
        for (int j = 0; j < nf[1]; ++j) {
            const Fan y = fans[1][j];
            if ((reach[x.p] & y.p) || (reach[x.q] & y.q)) continue;
            const unsigned p = reach[x.p | y.p], q = reach[x.q | y.q];
            for (int k = 0; k < nf[2]; ++k)
                if (!(p & fans[2][k].p) && !(q & fans[2][k].q)) return true;
        }
    }
    return false;
}

static uint64_t blocker(uint64_t e) {
    if (passes(e)) return 0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (e & edge(i,j))
                for (int k = j + 1; k < n; ++k)
                    if ((e & edge(i,k)) && (e & edge(j,k))) {
                        uint64_t b = blocker(e ^ edge(i,j));
                        if (b) return b;
                        b = blocker(e ^ edge(i,k));
                        return b ? b : blocker(e ^ edge(j,k));
                    }
    return e;
}

static void describe(uint64_t e) {
    for (int g = 0; g < 3; ++g) {
        fputs(" |", stdout);
        for (int i = offsets[g]; i < offsets[g+1]; ++i) printf(" %d", a[i]);
    }
    fputs(" | edges", stdout);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (e & edge(i,j)) printf(" %d%d", i, j);
    putchar('\n');
}

static unsigned seed = 823;
static unsigned rng(unsigned max) {
    seed ^= seed << 13;
    seed ^= seed >> 17;
    seed ^= seed << 5;
    return seed % max;
}

static void pilot(int three, int floor) {
    offsets[1] = three ? 2 : 0;
    offsets[2] = 4;
    offsets[3] = 8;
    floor_deg = floor;
    for (int g = 0; g < 3; ++g)
        for (int i = offsets[g]; i < offsets[g+1]; ++i) owner[i] = g;
    for (int k = 0; k < 2000; ++k) {
        for (int g = 0; g < 3; ++g) {
            const int phase = (int)rng(360);
            for (int i = offsets[g]; i < offsets[g+1]; ++i)
                a[i] = (k % 2) ? (int)rng(360) : mod(phase + (i - offsets[g]) * 360 / (offsets[g+1] - offsets[g]) + (int)rng(41) - 20);
        }
        options();
        uint64_t e = blocker(allowed());
        if (!e) continue;
        for (int i = 0; i < n; ++i)
            for (int j = i+1; j < n; ++j)
                if ((e & edge(i,j)) && !passes(e ^ edge(i,j))) e ^= edge(i,j);
        printf("%s floor %d, draw %d:", three ? "(2,2,4)" : "(0,4,4)", floor, k+1);
        describe(e);
        return;
    }
    printf("%s floor %d, no blocked cell in pilot\n", three ? "(2,2,4)" : "(0,4,4)", floor);
}

int main(void) {
    for (int f = 60; f <= 85; f += 5) {
        pilot(0, f);
        pilot(1, f);
    }
    return 0;
}
