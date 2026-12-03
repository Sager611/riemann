
# exact lists on C15* (beta = 1/4 and beta = 0.29) and on the 435-point blocker, exterior frozen (Voronoi), T^2 = 0.998001
import sys, itertools
from fractions import Fraction as F
sys.argv = ['x', 'c15', '1/16', '998001/1000000']
src = open('Borsuk/agents/open3b/ple_exact.py').read()
pre = src.split("SET, B2, T2 = sys.argv[1], F(sys.argv[2]), F(sys.argv[3])")[0]
exec(pre)
def build_c15():
    S3 = Q3(0, 1); R = Q3(0, F(1, 3)); h = F(1, 2)
    UW = [(Q3(0), Q3(1)), (Q3(0, -h), Q3(-h)), (Q3(0, h), Q3(-h))]; UP = [(Q3(1), Q3(0)), (Q3(-h), Q3(0, h)), (Q3(-h), Q3(0, -h))]
    Pc = [[R * u[0], R * u[1], Q3(0), Q3(0)] for u in UW]
    Tp = [[Q3(0), Q3(0), R * e[0], R * e[1]] for e in UP]
    Cr = [[S3 * h * Pc[v][0], S3 * h * Pc[v][1], -R * h * UP[k][0], -R * h * UP[k][1]] for v in range(3) for k in range(3)]
    return Pc + Tp + Cr, [f'p{v}' for v in range(3)] + [f'pole{k}' for k in range(3)] + [f'crown(cell {v}, opp. pole {k})' for v in range(3) for k in range(3)]
def load435():
    X = []
    for line in open('Borsuk/agents/open3/cex_points.txt'):
        t = line.split('#')[0].split()
        if len(t) == 8: X.append([Q3(F(t[2 * i]), F(t[2 * i + 1])) for i in range(4)])
    return X, [f'x{i}' for i in range(len(X))]
def lists(X, names, B2, T2):
    Pc = X[:3]
    def vor(x):
        dd = [x[0] * x[0] - 2 * x[0] * p[0] + p[0] * p[0] + x[1] * x[1] - 2 * x[1] * p[1] + p[1] * p[1] for p in Pc]
        best = 0
        for k in (1, 2):
            if (dd[k] - dd[best]).sign() < 0: best = k
        return best
    n = len(X); b2 = [x[2] * x[2] + x[3] * x[3] for x in X]
    patch = [i for i in range(3, n) if (b2[i] - B2).sign() > 0]; ext = [i for i in range(n) if i not in patch]
    col = {i: (i if i < 3 else vor(X[i])) for i in ext}
    far = lambda i, j: (d2(X[i], X[j]) - T2).sign() >= 0
    out = []
    for i in patch:
        forb = sorted({(col[z], names[z]) for z in ext if far(i, z)})
        out.append((names[i], sorted(set(range(5)) - {c for c, _ in forb}), forb))
    return ext, patch, out, col
T2 = F(998001, 1000000)
X, names = build_c15()
for B2s in ('1/16', '841/10000'):
    ext, patch, out, col = lists(X, names, F(B2s), T2)
    print(f'C15*, beta^2 = {B2s}: exterior {[names[i] for i in ext]} (frozen colours {[col[i] for i in ext]})')
    for nm, L, forb in out: print(f'   {nm:28s} list {L}   forbidden by {forb}')
X, names = load435()
b2s = [x[2] * x[2] + x[3] * x[3] for x in X[3:]]
bm = b2s[0]
for v in b2s[1:]:
    if (v - bm).sign() > 0: bm = v
print('435 blocker: max |b|^2 =', float(bm), '= %s + %s*sqrt3 (exact); <= 1/16:' % (bm.a, bm.b), (bm - F(1, 16)).sign() <= 0)
for B2s in ('1/16', '0'):
    ext, patch, out, col = lists(X, names, F(B2s), T2)
    from collections import Counter
    if not out: print(f'435 blocker, beta^2 = {B2s}: patch EMPTY; exterior colour classes', dict(Counter(col.values())))
    else:
        hist = Counter(len(L) for _, L, _ in out); pat = Counter(tuple(c for c, _ in sorted(set((c, 0) for c, _ in forb))) for _, _, forb in out)
        print(f'435 blocker, beta^2 = {B2s}: patch {len(out)} points; list sizes {dict(hist)}; forbidden-colour patterns {dict(pat)}')
