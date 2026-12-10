/* Exact angular cover for eight vertices: find a blocking cube or a pure fan. */
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

/* Eight ordered residual ranks within each 60-degree bin. */
enum { N = 8, TURN = 48, SLOT = 16, BIN = 8 };
static int at[N], bin[N], owner[N], offset[4];
static uint64_t boxes, coarse, leaves, splits, visited, refinements;
static bool omit_cubes;

typedef struct { unsigned p, q; } Fan;
typedef struct { Fan f[24]; int count; uint16_t good[16]; } Menu;
static Menu four[TURN][TURN][TURN];

static unsigned bit(int i) { return 1U << i; }
static int circle(int k) { return (k + TURN) % TURN; }
static uint64_t arc(int i, int j) { return UINT64_C(1) << (N*i+j); }
static uint64_t edge(int i, int j) { return i < j ? arc(i,j) : arc(j,i); }
static unsigned row(uint64_t bits, int i) { return (unsigned)((bits >> (N*i)) & UINT64_C(255)); }

/* p,q are the bitmasks of the two reserve classes. The rest contacts. */
static void make_menu(Menu *m, const int *t, int count) {
    *m = (Menu){0};
    for (int s = 0; s < count; ++s) {
        unsigned mask[3] = {0, 0, 0};
        for (int j = 0; j < count; ++j) mask[circle(t[j]-t[s])/SLOT] |= bit(j);
        for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) {
            if (p == q) continue;
            int k = 0;
            while (k < m->count && (m->f[k].p != mask[p] || m->f[k].q != mask[q])) ++k;
            if (k == m->count) m->f[m->count++] = (Fan){mask[p],mask[q]};
        }
    }
    for (int i = 0; i < m->count; ++i) {
        const Fan f = m->f[i];
        for (unsigned p = 0; p < 16; ++p) if (!(p & f.p))
            for (unsigned q = 0; q < 16; ++q) if (!(q & f.q)) m->good[p] |= (uint16_t)bit((int)q);
    }
}

static const Menu *menu4(int i) {
    Menu *m = &four[at[i+1]-at[i]][at[i+2]-at[i]][at[i+3]-at[i]];
    if (!m->count) make_menu(m,at+i,4);
    return m;
}

static bool valid(const Menu *m, unsigned p, unsigned q) { return (m->good[p] & bit((int)q)) != 0; }
static unsigned into_last(uint64_t e, int i) { return row(e,i) >> 4; }

static bool passes(uint64_t e) {
    const Menu *c = menu4(4);
    if (!offset[1]) {
        const Menu *b = menu4(0);
        unsigned reach[16] = {0};
        for (unsigned p = 1; p < 16; ++p) reach[p] = into_last(e,__builtin_ctz(p)) | reach[p & (p-1U)];
        for (int k = 0; k < b->count; ++k)
            if (valid(c,reach[b->f[k].p],reach[b->f[k].q])) return true;
        return false;
    }
    unsigned reach[4];
    for (int i = 0; i < 4; ++i) reach[i] = into_last(e,i);
    for (int i = 0; i < 2; ++i) for (int j = 2; j < 4; ++j)
        if (at[0] != at[1] && at[2] != at[3] &&
            (valid(c,reach[i],reach[j]) || (!(e & arc(i,j)) && valid(c,reach[i] | reach[j],0)))) return true;
    Menu a,b;
    make_menu(&a,at,2);
    make_menu(&b,at+2,2);
    const unsigned ar[4] = {0,reach[0],reach[1],reach[0] | reach[1]};
    const unsigned br[4] = {0,reach[2],reach[3],reach[2] | reach[3]};
    const unsigned ab0 = (row(e,0)>>2)&3U, ab1 = (row(e,1)>>2)&3U;
    const unsigned ab[4] = {0,ab0,ab1,ab0 | ab1};
    for (int i = 0; i < a.count; ++i) for (int j = 0; j < b.count; ++j) {
        const Fan x = a.f[i], y = b.f[j];
        if ((ab[x.p] & y.p) || (ab[x.q] & y.q)) continue;
        if (valid(c,ar[x.p] | br[y.p],ar[x.q] | br[y.q])) return true;
    }
    return false;
}

static uint64_t allowed(bool coarse_box) {
    uint64_t e = 0;
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) {
        if (owner[i] == owner[j]) continue;
        const int d = circle(at[j]-at[i]);
        if (coarse_box ? bin[i] != bin[j] : (d > BIN && d < TURN-BIN)) e |= arc(i,j);
    }
    return e;
}

/* A legal counterexample avoids each cut, so it omits some edge of that cut. */
static uint64_t blocked(uint64_t e, const uint64_t *cuts, int count) {
    ++visited;
    if (passes(e)) return 0;
    for (int i = 0; i < count; ++i) if ((e & cuts[i]) == cuts[i]) {
        for (uint64_t c = cuts[i]; c; c &= c-1) {
            const uint64_t b = blocked(e ^ (c & (0-c)),cuts,count);
            if (b) return b;
        }
        return 0;
    }
    return e;
}

/* le,lt: transitive closure of weak comparisons and paths with a strict step. */
typedef struct { uint64_t le, lt; } Order;
#define DIAGONAL UINT64_C(0x8040201008040201)

static bool insert(Order *o, int i, int j, bool strict) {
    const uint64_t le = o->le, lt = o->lt;
    const unsigned succ = row(le,j), hard = row(lt,j);
    for (int pred = 0; pred < N; ++pred) if (le & arc(pred,i)) {
        o->le |= (uint64_t)succ << (N*pred);
        o->lt |= (uint64_t)((strict || (lt & arc(pred,i))) ? succ : hard) << (N*pred);
    }
    return !(o->lt & DIAGONAL);
}

static int catalog(uint64_t e, uint64_t *cuts) {
    int count = 0;
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) for (int k = j+1; k < N; ++k) {
        const uint64_t t = arc(i,j)|arc(i,k)|arc(j,k);
        if ((e & t) == t) cuts[count++] = t;
    }
    if (omit_cubes) return count;
    for (unsigned mask = 1; mask < bit(N); mask += 2) if (__builtin_popcount(mask) == 4) {
        int left[4], right[4], k = 0, l = 0;
        for (int i = 0; i < N; ++i) if (mask & bit(i)) left[k++] = i; else right[l++] = i;
        uint64_t all = 0;
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) all |= edge(left[i],right[j]);
        if (__builtin_popcountll(e & all) < 12) continue;
        for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) if (b != a)
            for (int c = 0; c < 4; ++c) if (c != a && c != b) {
                const int p[4] = {a,b,c,6-a-b-c};
                uint64_t matching = 0;
                for (int j = 0; j < 4; ++j) matching |= edge(left[j],right[p[j]]);
                const uint64_t cube = all ^ matching;
                if ((e & cube) == cube && !passes(cube)) cuts[count++] = cube;
            }
    }
    return count;
}

static bool complete(Order o) {
    for (int i = 0; i < N; ++i) {
        int rank = 0;
        for (int j = 0; j < N; ++j) rank += (o.lt & arc(j,i)) != 0;
        at[i] = BIN*bin[i]+rank;
    }
    ++leaves;
    const uint64_t e = allowed(false);
    if (passes(e)) return true;
    ++refinements;
    uint64_t cuts[56+35*24];
    const int count = catalog(e,cuts);
    uint64_t bad = blocked(e,cuts,count);
    if (!bad) return true;
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j)
        if ((bad & arc(i,j)) && !passes(bad ^ arc(i,j))) bad ^= arc(i,j);
    fputs("angles (units 7.5 degrees):", stdout);
    for (int g = 0; g < 3; ++g) {
        fputs(" |", stdout);
        for (int i = offset[g]; i < offset[g+1]; ++i) printf(" %d",at[i]);
    }
    fputs(" | edges",stdout);
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) if (bad & arc(i,j)) printf(" %d%d",i,j);
    putchar('\n');
    return false;
}

static bool signs(Order o, const int *x, const int *y, int pairs) {
    while (pairs) {
        const int i = *x++, j = *y++;
        --pairs;
        const uint64_t f = arc(i,j), r = arc(j,i);
        if ((o.lt & (f|r)) || (o.le & (f|r)) == (f|r)) continue;
        ++splits;
        Order t = o;
        if (insert(&t,i,j,false) && insert(&t,j,i,false) && !signs(t,x,y,pairs)) return false;
        if (!(o.le & r)) {
            t = o;
            if (insert(&t,i,j,true) && !signs(t,x,y,pairs)) return false;
        }
        if (!(o.le & f)) {
            t = o;
            if (insert(&t,j,i,true) && !signs(t,x,y,pairs)) return false;
        }
        return true;
    }
    return complete(o);
}

static bool box(void) {
    ++boxes;
    for (int i = 0; i < N; ++i) at[i] = BIN*bin[i];
    /* Grid-line fans at formal left endpoints work throughout these bins. */
    if (passes(allowed(true))) { ++coarse; return true; }
    Order o = {DIAGONAL,0};
    int x[28], y[28], count = 0;
    for (int delta = 0; delta < 6; ++delta) {
        for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) {
            if (bin[j]-bin[i] != delta && bin[i]-bin[j] != delta) continue;
            if (owner[i] == owner[j] && delta == 0 && !insert(&o,i,j,false)) return false;
            if (owner[i] == owner[j] ? delta%2 == 0 : (delta == 1 || delta == 5)) {
                x[count] = i;
                y[count++] = j;
            }
        }
    }
    return signs(o,x,y,count);
}

static bool cover(int i) {
    if (i == N) return box();
    const int low = owner[i] == owner[i-1] ? bin[i-1] : 0;
    for (bin[i] = low; bin[i] < 6; ++bin[i]) if (!cover(i+1)) return false;
    return true;
}

static bool run(bool three) {
    offset[1] = three ? 2 : 0;
    offset[2] = 4;
    offset[3] = N;
    for (int g = 0; g < 3; ++g) for (int i = offset[g]; i < offset[g+1]; ++i) owner[i] = g;
    boxes = coarse = leaves = splits = visited = refinements = 0;
    const bool success = cover(1);
    printf("%s %s: boxes=%" PRIu64 " coarse=%" PRIu64 " leaves=%" PRIu64 " splits=%" PRIu64
           " refinements=%" PRIu64 " graph calls=%" PRIu64 "\n",
           three ? "(2,2,4)" : "(0,4,4)",success ? "OK" : "FAIL",boxes,coarse,leaves,splits,refinements,visited);
    return success;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1],"--mutate") == 0) omit_cubes = true;
    else if (argc != 1) return 2;
    const bool two = run(false), three = run(true);
    return two && three ? 0 : 1;
}
