r"""ple_exact.py - exact patch LIST extension test (review 1113 START 1) in Q(sqrt3) arithmetic, r = 1/3.
Exterior E = contacts and non-contacts with |b|^2 <= B2; frozen colouring = W-Voronoi part (exact comparisons, ties -> smallest index).
Patch P = non-contacts with |b|^2 > B2.  Lists: L(x) = {0..4} minus the colours of exterior points z with |x - z|^2 >= T2 (conservative:
this also covers the convention '> T').  Checks: exterior colouring proper (no same-colour exterior pair with |x - z|^2 >= T2); then
SAT for an L-colouring of the patch graph (edges |x - y|^2 >= T2), and, if UNSAT, prints a small obstruction (minimal unsat core
via deletion).  Inputs: 'c15' (C15*, crown_exact.py coordinates) or a file in open3/cex_points.txt format (a1 b1 ... a4 b4 per line,
first three lines the contacts).  Usage: ple_exact.py SET B2 T2   (B2, T2 rationals, e.g. 1/16 998001/1000000)"""
import sys, itertools
from fractions import Fraction as F
from pysat.solvers import Cadical153
class Q3:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = F(a); s.b = F(b)
    def __add__(s, o): o = q(o); return Q3(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = q(o); return Q3(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return q(o) - s
    def __neg__(s): return Q3(-s.a, -s.b)
    def __mul__(s, o): o = q(o); return Q3(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0: return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0: return -1
        d = a * a - 3 * b * b
        if a > 0: return 1 if d > 0 else -1
        return 1 if d < 0 else -1
    def __float__(s): return float(s.a) + float(s.b) * 3 ** 0.5
def q(x): return x if isinstance(x, Q3) else Q3(x)
def d2(x, y):
    s = Q3(0)
    for a, b in zip(x, y): s = s + (a - b) * (a - b)
    return s
SET, B2, T2 = sys.argv[1], F(sys.argv[2]), F(sys.argv[3])
if SET == 'c15':
    S3 = Q3(0, 1); R = Q3(0, F(1, 3)); h = F(1, 2)
    UW = [(Q3(0), Q3(1)), (Q3(0, -h), Q3(-h)), (Q3(0, h), Q3(-h))]; UP = [(Q3(1), Q3(0)), (Q3(-h), Q3(0, h)), (Q3(-h), Q3(0, -h))]
    Pc = [[R * u[0], R * u[1], Q3(0), Q3(0)] for u in UW]
    Tp = [[Q3(0), Q3(0), R * e[0], R * e[1]] for e in UP]
    Cr = [[S3 * h * Pc[v][0], S3 * h * Pc[v][1], -R * h * UP[k][0], -R * h * UP[k][1]] for v in range(3) for k in range(3)]
    X = Pc + Tp + Cr; names = [f'p{v}' for v in range(3)] + [f'pole{k}' for k in range(3)] + [f'crown{v}{k}' for v in range(3) for k in range(3)]
else:
    X = []
    for line in open(SET):
        t = line.split('#')[0].split()
        if len(t) == 8: X.append([Q3(F(t[2 * i]), F(t[2 * i + 1])) for i in range(4)])
    names = [f'x{i}' for i in range(len(X))]
n = len(X); third = Q3(F(1, 3)); one = Q3(1)
if any((d2(x, [0, 0, 0, 0]) - third).sign() > 0 for x in X) or any((d2(x, y) - one).sign() > 0 for x, y in itertools.combinations(X, 2)):
    raise SystemExit('not admissible')
Pc = X[:3]
def vor(x):
    dd = [x[0] * x[0] - 2 * x[0] * p[0] + p[0] * p[0] + x[1] * x[1] - 2 * x[1] * p[1] + p[1] * p[1] for p in Pc]
    best = 0
    for k in (1, 2):
        if (dd[k] - dd[best]).sign() < 0: best = k
    return best
b2 = [x[2] * x[2] + x[3] * x[3] for x in X]
patch = [i for i in range(3, n) if (b2[i] - B2).sign() > 0]; ext = [i for i in range(n) if i not in patch]
col = {i: (i if i < 3 else vor(X[i])) for i in ext}
far = lambda i, j: (d2(X[i], X[j]) - T2).sign() >= 0
bad_ext = [(i, j) for i, j in itertools.combinations(ext, 2) if col[i] == col[j] and far(i, j)]
L = {i: set(range(5)) - {col[z] for z in ext if far(i, z)} for i in patch}
E = [(i, j) for i, j in itertools.combinations(patch, 2) if far(i, j)]
print(f'{SET}: n {n}, B2 {B2}, T2 {T2}: exterior {len(ext)} (improper pairs {len(bad_ext)}), patch {len(patch)}, patch edges {len(E)}, '
      f'list sizes {sorted([len(L[i]) for i in patch])}')
def solve(S):
    s = Cadical153(); v = lambda i, c: 5 * i + c + 1
    for i in S:
        s.add_clause([v(i, c) for c in sorted(L[i])] or [v(i, 0), -v(i, 0)][:1] and [v(i, 0)] if L[i] else [1, -1][:0] or [v(i, 0)])
    for i in S:
        if not L[i]: s.delete(); return False
        for c in range(5):
            if c not in L[i]: s.add_clause([-v(i, c)])
    for i, j in E:
        if i in S and j in S:
            for c in range(5): s.add_clause([-v(i, c), -v(j, c)])
    ok = s.solve(); s.delete(); return ok
ok = solve(set(patch))
print('  exterior colouring proper:', not bad_ext, '| patch list-colourable:', ok)
if not ok:
    core = set(patch)
    for i in list(patch):
        if not solve(core - {i}): core -= {i}
    print('  minimal obstruction:', [(names[i], sorted(L[i])) for i in sorted(core)], 'edges', [(names[i], names[j]) for i, j in E if i in core and j in core])
    print('  forbidding exterior neighbours:', {names[i]: sorted({(names[z], col[z]) for z in ext if far(i, z)}) for i in sorted(core)})
