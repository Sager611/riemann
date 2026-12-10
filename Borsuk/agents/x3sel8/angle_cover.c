/* Angular cell certificate: exact half-open fans, including all weak orders. */
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

/* Eight ranks per 60-degree bin. Only comparisons in multiples of 60 matter. */
enum { N = 8, TURN = 48, SLOT = 16, BIN = 8 };
static int at[N], bin[N], owner[N], offset[4], floor_angle = BIN;
static uint64_t boxes, coarse, leaves, splits, tri_calls, complete_failures, fine_leaves;
static bool use_geometry = true, upper_band = false, no_cube = false;

typedef struct { unsigned p, q; } Fan;
typedef struct { Fan f[24]; int count; uint16_t good[16]; } Menu;
static Menu four[TURN][TURN][TURN];

static unsigned bit(int i) { return 1U << i; }
static int circle(int n) { return (n + TURN) % TURN; }
static uint64_t arc(int i, int j) { return UINT64_C(1) << (N*i+j); }
static unsigned row(uint64_t bits, int i) { return (unsigned)((bits >> (N*i)) & UINT64_C(255)); }

static void make_menu(Menu *m, const int *t, int count) {
    *m = (Menu){0};
    for (int s = 0; s < count; ++s) {
        unsigned mask[3] = {0, 0, 0};
        for (int j = 0; j < count; ++j) mask[circle(t[j] - t[s]) / SLOT] |= bit(j);
        for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) {
            if (p == q) continue;
            int k = 0;
            while (k < m->count && (m->f[k].p != mask[p] || m->f[k].q != mask[q])) ++k;
            if (k == m->count) m->f[m->count++] = (Fan){mask[p], mask[q]};
        }
    }
    for (int i = 0; i < m->count; ++i) {
        Fan f = m->f[i];
        for (unsigned p = 0; p < 16; ++p) if (!(p & f.p))
            for (unsigned q = 0; q < 16; ++q) if (!(q & f.q)) m->good[p] |= (uint16_t)(1U << q);
    }
}

static const Menu *menu4(int i) {
    const int u = at[i+1]-at[i], v = at[i+2]-at[i], w = at[i+3]-at[i];
    Menu *m = &four[u][v][w];
    if (!m->count) make_menu(m, at+i, 4);
    return m;
}

static bool valid(const Menu *m, unsigned p, unsigned q) { return ((m->good[p] >> q) & 1) != 0; }
static unsigned into_last(uint64_t e, int i) { return row(e, i) >> 4; }

static bool passes(uint64_t e) {
    const Menu *c = menu4(4);
    if (offset[1] == 0) {
        const Menu *b = menu4(0);
        unsigned reach[16] = {0};
        for (unsigned p = 1; p < 16; ++p)
            reach[p] = into_last(e, __builtin_ctz(p)) | reach[p & (p-1U)];
        for (int k = 0; k < b->count; ++k)
            if (valid(c, reach[b->f[k].p], reach[b->f[k].q])) return true;
        return false;
    }
    unsigned reach[4];
    for (int i = 0; i < 4; ++i) reach[i] = into_last(e, i);
    /* Quick submenus: one pole in each two-point owner, choosing labels freely. */
    for (int i = 0; i < 2; ++i) for (int j = 2; j < 4; ++j)
        if (at[0] != at[1] && at[2] != at[3] &&
            (valid(c, reach[i], reach[j]) ||
             (!(e & arc(i,j)) && valid(c, reach[i] | reach[j], 0)))) return true;
    /* Full menu, needed for a conclusive rejection. */
    Menu a, b;
    make_menu(&a, at, 2);
    make_menu(&b, at+2, 2);
    const unsigned ar[4] = {0, reach[0], reach[1], reach[0] | reach[1]};
    const unsigned br[4] = {0, reach[2], reach[3], reach[2] | reach[3]};
    const unsigned ab0 = (row(e, 0) >> 2) & 3U, ab1 = (row(e, 1) >> 2) & 3U;
    const unsigned ab[4] = {0, ab0, ab1, ab0 | ab1};
    for (int i = 0; i < a.count; ++i) for (int j = 0; j < b.count; ++j) {
        Fan x = a.f[i], y = b.f[j];
        if ((ab[x.p] & y.p) || (ab[x.q] & y.q)) continue;
        if (valid(c, ar[x.p] | br[y.p], ar[x.q] | br[y.q])) return true;
    }
    return false;
}

static uint64_t allowed(bool coarse_box) {
    uint64_t e = 0;
    for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) {
        if (owner[i] == owner[j]) continue;
        const int d = circle(at[j] - at[i]);
        if (coarse_box ? (floor_angle == 0 || bin[i] != bin[j]) :
            (d > floor_angle && d < TURN-floor_angle)) e |= arc(i,j);
    }
    return e;
}

/* A failed supergraph can only be repaired by edge removal. A triangle-free
   subgraph omits at least one edge of any triangle. Recurse over all three. */
static uint64_t blocked(uint64_t e, const uint64_t *cuts, int count) {
    ++tri_calls;
    if (passes(e)) return 0;
    for (int i = 0; i < count; ++i) if ((e & cuts[i]) == cuts[i]) {
        for (uint64_t c = cuts[i]; c; c &= c-1) {
            const uint64_t b = blocked(e ^ (c & (0-c)), cuts, count);
            if (b) return b;
        }
        return 0;
    }
    return e;
}

/* le,lt: reflexive/transitively closed weak order, with marked strict paths. */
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

static void print_core(uint64_t e) {
    fputs("angular relaxation blocker; angles in eighths of 60 degrees:", stdout);
    for (int g = 0; g < 3; ++g) {
        fputs(" |", stdout);
        for (int i = offset[g]; i < offset[g+1]; ++i) printf(" %d", at[i]);
    }
    fputs(" | edges", stdout);
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j)
        if (e & arc(i,j)) printf(" %d%d", i,j);
    putchar('\n');
}

/* Integer shortest-path refinement of real difference comparisons. */
enum { UNIT = 16, V = 9, FULL = 360*UNIT };
typedef struct { int d[V][V]; } Bounds;
typedef struct { int x, y, deg; bool ge; } Guard;
typedef struct { uint64_t edges; int count; Guard g[4]; } Cut;
typedef struct { int x, y, value; bool active; } Split;
static Cut pending[12000];

static bool bound(Bounds *b, int x, int y, int k) {
    if (b->d[y][x] + k < 0) return false;
    if (b->d[x][y] <= k) return true;
    const Bounds old = *b;
    for (int i = 0; i < V; ++i) for (int j = 0; j < V; ++j) {
        const int w = old.d[i][x] + k + old.d[y][j];
        if (w < b->d[i][j]) b->d[i][j] = w;
    }
    return true;
}

static int minor(int x) {
    if (x < 0) x = -x;
    return x > FULL/2 ? FULL-x : x;
}

/* Return -1 impossible, 1 forced, or 0 with a step where the guard changes. */
static int compare(const Bounds *b, Guard g, Split *s) {
    const int raw = 60*UNIT*(bin[g.y]-bin[g.x]);
    const int lo = raw - b->d[g.y][g.x], hi = raw+b->d[g.x][g.y];
    const int a = minor(lo), z = minor(hi), threshold = g.deg*UNIT;
    int low = a < z ? a : z, high = a > z ? a : z;
    if (lo <= 0 && hi >= 0) low = 0;
    if ((lo <= -FULL/2 && hi >= -FULL/2) || (lo <= FULL/2 && hi >= FULL/2)) high = FULL/2;
    if (g.ge ? low >= threshold : high <= threshold) return 1;
    if (g.ge ? high < threshold : low > threshold) return -1;
    for (int j = -1; j <= 1; ++j) {
        const int q = FULL*j - threshold - (g.ge ? 0 : 1);
        const int r = FULL*j + threshold - (g.ge ? 1 : 0);
        if (lo <= q && q < hi) { *s = (Split){g.x,g.y,q-raw,true}; break; }
        if (lo <= r && r < hi) { *s = (Split){g.x,g.y,r-raw,true}; break; }
    }
    return 0;
}

static uint64_t between(int x, int y) { return x < y ? arc(x,y) : arc(y,x); }

static int cube_cuts(uint64_t e) {
    int m = 0;
    for (unsigned mask = 1; mask < bit(N); mask += 2) if (__builtin_popcount(mask) == 4) {
        int left[4], right[4], k = 0, l = 0;
        for (int i = 0; i < N; ++i) if (mask & bit(i)) left[k++] = i; else right[l++] = i;
        uint64_t all = 0;
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) all |= between(left[i],right[j]);
        if (__builtin_popcountll(e & all) < 12) continue;
        for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) if (b != a)
            for (int c = 0; c < 4; ++c) if (c != a && c != b) {
                const int p[4] = {a,b,c,6-a-b-c};
                uint64_t matching = 0;
                for (int j = 0; j < 4; ++j) matching |= between(left[j],right[p[j]]);
                const uint64_t cube = all ^ matching;
                if ((e & cube) == cube && !passes(cube)) pending[m++] = (Cut){.edges=cube};
            }
    }
    return m;
}

static int catalog(uint64_t e) {
    int m = no_cube ? cube_cuts(e) : 0;
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) for (int k = j+1; k < N; ++k) {
        const uint64_t tri = arc(i,j)|arc(i,k)|arc(j,k);
        if ((e & tri) == tri) pending[m++] = (Cut){.edges=tri};
    }
    if (!use_geometry) return m;
    static const int gaps[][2] = {{61,89},{63,87},{66,85},{68,83},{69,82},{71,80},{73,78},{74,77},{75,76}};
    static const int up_gaps[][2] = {{78,89},{80,87},{82,86},{84,85}};
    const int moderate = upper_band ? 95 : 97;
    if (upper_band) for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) if (e & arc(i,j))
        pending[m++] = (Cut){arc(i,j),1,{{i,j,76,false}}};
    static const int chord[][4] = {
        {80,80,120,120},{75,85,120,135},{75,88,135,150},{72,88,135,135},
        {70,70,100,100},{75,75,90,135},{65,80,90,130},{85,85,150,150},
        {80,88,150,150},{85,88,150,155},{84,88,145,155},{82,82,135,135},
        {65,75,100,110},{65,72,105,105},{71,76,90,124},{72,80,105,120},{73,85,110,140}
    };
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) if (e & arc(i,j))
        for (int k = i; k < N; ++k) for (int l = k+1; l < N; ++l) if ((k != i || l > j) && (e & arc(k,l))) {
            const uint64_t pair = arc(i,j)|arc(k,l);
            if (owner[i] != owner[k] || owner[j] != owner[l]) {
                if (upper_band) for (unsigned s = 0; s < sizeof(up_gaps)/sizeof(up_gaps[0]); ++s) for (int f = 0; f < 2; ++f)
                    pending[m++] = (Cut){pair,2,{{i,j,up_gaps[s][f],false},{k,l,up_gaps[s][1-f],false}}};
                for (unsigned s = 0; s < sizeof(gaps)/sizeof(gaps[0]); ++s) for (int f = 0; f < 2; ++f)
                    pending[m++] = (Cut){pair,2,{{i,j,gaps[s][f],false},{k,l,gaps[s][1-f],false}}};
                if (i == k || i == l || j == k || j == l)
                    pending[m++] = (Cut){pair,2,{{i,j,moderate,false},{k,l,moderate,false}}};
            } else if (i != k && j != l) {
                const int m_angle = upper_band ? 90 : 75;
                pending[m++] = (Cut){pair,3,{{i,j,m_angle,false},{k,l,m_angle,false},{i,l,150,true}}};
                pending[m++] = (Cut){pair,3,{{i,j,m_angle,false},{k,l,m_angle,false},{k,j,150,true}}};
                for (unsigned s = 0; s < sizeof(chord)/sizeof(chord[0]); ++s) for (int f = 0; f < 2; ++f)
                    for (int h = 0; h < 2; ++h) pending[m++] = (Cut){pair,4,{{i,j,chord[s][f],false},{k,l,chord[s][1-f],false},{i,l,chord[s][2+h],true},{k,j,chord[s][3-h],true}}};
            }
        }
    return m;
}

static int test_cut(const Bounds *b, const Cut *c, Split *s) {
    int state = 1;
    for (int j = 0; j < c->count; ++j) {
        const int result = compare(b,c->g[j],s);
        if (result < 0) return -1;
        if (!result) state = 0;
    }
    return state;
}

static bool refine_bounds(uint64_t e, Bounds b, int n) {
    ++fine_leaves;
    uint64_t cuts[280];
    int count = 0;
    for (int i = 0; i < n; ++i) {
        Split where = {0};
        const Cut *c = &pending[i];
        if (test_cut(&b,c,&where) == 1) {
            bool known = false;
            for (int j = 0; j < count; ++j) known |= cuts[j] == c->edges;
            if (!known) cuts[count++] = c->edges;
        }
    }
    uint64_t bad = blocked(e,cuts,count);
    if (!bad) return true;
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j)
        if ((bad & arc(i,j)) && !passes(bad ^ arc(i,j))) bad ^= arc(i,j);
    for (int i = 0; i < n; ++i) if ((bad & pending[i].edges) == pending[i].edges) {
        Split s = {0};
        if (test_cut(&b,&pending[i],&s) != 0 || !s.active) continue;
        Bounds left = b;
        if (bound(&left,s.x,s.y,s.value) && !refine_bounds(e,left,n)) return false;
        return !bound(&b,s.y,s.x,-s.value-1) || refine_bounds(e,b,n);
    }
    fputs("fine bearings (degrees / 16):", stdout);
    for (int i = 0; i < N; ++i) printf(" %d", 60*UNIT*bin[i] + b.d[N][i]);
    putchar('\n');
    print_core(bad);
    return false;
}

static bool refine(Order o, uint64_t e) {
    Bounds b;
    for (int i = 0; i < V; ++i) for (int j = 0; j < V; ++j)
        b.d[i][j] = i == j || j == N ? 0 : 60*UNIT-1;
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j)
        if ((o.le & arc(i,j)) && !bound(&b,j,i,(o.lt & arc(i,j)) ? -1 : 0)) return false;
    return refine_bounds(e,b,catalog(e));
}

static bool complete(Order o) {
    for (int i = 0; i < N; ++i) {
        int rank = 0;
        for (int j = 0; j < N; ++j) rank += (o.lt & arc(j,i)) != 0;
        at[i] = BIN * bin[i] + rank;
    }
    ++leaves;
    const uint64_t e = allowed(false);
    if (passes(e)) return true;
    ++complete_failures;
    return refine(o,e);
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
    /* At these formal left endpoints all available starts are 60-degree grid
       starts. Their memberships are constant across the half-open bins. */
    if (passes(allowed(true))) { ++coarse; return true; }
    Order o = {DIAGONAL, 0};
    int x[28], y[28], count = 0;
    for (int delta = 0; delta < 6; ++delta) {
        for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) {
            if (bin[j] - bin[i] != delta && bin[i] - bin[j] != delta) continue;
            if (owner[i] == owner[j] && delta == 0 && !insert(&o,i,j,false)) return false;
            if (owner[i] == owner[j] ? delta % 2 == 0 : (delta == 1 || delta == 5 || (floor_angle == 0 && delta == 0))) {
                x[count] = i;
                y[count++] = j;
            }
        }
    }
    return signs(o,x,y,count);
}

static bool cover(int i) {
    if (i == N) return box();
    const int lo = owner[i] == owner[i-1] ? bin[i-1] : 0;
    for (bin[i] = lo; bin[i] < 6; ++bin[i]) if (!cover(i+1)) return false;
    return true;
}

static bool run(bool three) {
    offset[1] = three ? 2 : 0;
    offset[2] = 4;
    offset[3] = N;
    for (int g = 0; g < 3; ++g) for (int i = offset[g]; i < offset[g+1]; ++i) owner[i] = g;
    boxes = coarse = leaves = splits = tri_calls = complete_failures = fine_leaves = 0;
    const bool success = cover(1);
    printf("%s %s: boxes=%" PRIu64 " coarse=%" PRIu64 " leaves=%" PRIu64 " splits=%" PRIu64
           " maximal-failures=%" PRIu64 " fine=%" PRIu64 " cut-search=%" PRIu64 "\n",
           three ? "(2,2,4)" : "(0,4,4)", success ? "OK" : "FAIL",
           boxes, coarse, leaves, splits, complete_failures, fine_leaves, tri_calls);
    return success;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--three") == 0) return run(true) ? 0 : 1;
    if (argc == 2 && strcmp(argv[1], "--upper") == 0) upper_band = true;
    else if (argc == 2 && strcmp(argv[1], "--no-cube") == 0) { no_cube = true; use_geometry = false; }
    else if (argc == 2 && strcmp(argv[1], "--relaxed") == 0) use_geometry = false;
    else if (argc == 2 && strcmp(argv[1], "--mutate-floor") == 0) { floor_angle = 0; use_geometry = false; }
    else if (argc != 1) return 2;
    const bool two = run(false), three = run(true);
    return two && three ? 0 : 1;
}
