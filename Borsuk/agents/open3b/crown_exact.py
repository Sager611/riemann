"""crown_exact.py - exact verification (Q(sqrt3) arithmetic) of the two-triangle set and the crown set C15* (agent open3b).
Crux convention: contacts p_k = R(cos th_k, sin th_k, 0, 0), th = 90, 210, 330 deg, R = 1/sqrt3; Pi = (x3, x4).
Two-triangle: t_k = (0, 0, R cos 120k, R sin 120k).  Crowns: c(v, k) = ((sqrt3/2) p_v^W, -(R/2) e^{i 120 k}) (opposite to t_k).
Checks (exact): admissibility (|x|^2 <= 1/3, |x - p_v| <= 1, all pairs <= 1); full list of exact squared distances;
diameter graph; claims (A) two-triangle beta5 >= sqrt(2/3); (B) in every proper 5-colouring of the diameter graph of C15*
some contact's class misses one of its own crowns; (C) at threshold T^2 = (4 + sqrt3)/6 every 5-colouring in which the nine
crowns are coloured by their b-quarter (any rotation, half-open quarters) is improper.  (B) and (C) are also re-checked
exhaustively by SAT (pysat, CaDiCaL) for completeness."""
import itertools
from fractions import Fraction as F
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
    def __eq__(s, o): o = q(o); return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0: return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0: return -1
        d = a * a - 3 * b * b
        if a > 0: return 1 if d > 0 else -1
        return 1 if d < 0 else -1
    def __repr__(s): return f'{s.a}+{s.b}*s3'
    def __float__(s): return float(s.a) + float(s.b) * 3 ** 0.5
def q(x): return x if isinstance(x, Q3) else Q3(x)
S3 = Q3(0, 1); R = Q3(0, F(1, 3))            # R = 1/sqrt3 = sqrt3/3
half = F(1, 2)
# unit vectors at 90, 210, 330 deg and at 0, 120, 240 deg (exact)
U_W = [(Q3(0), Q3(1)), (Q3(0, -half), Q3(-half)), (Q3(0, half), Q3(-half))]
U_P = [(Q3(1), Q3(0)), (Q3(-half), Q3(0, half)), (Q3(-half), Q3(0, -half))]
P = [[R * u[0], R * u[1], Q3(0), Q3(0)] for u in U_W]
T = [[Q3(0), Q3(0), R * e[0], R * e[1]] for e in U_P]
C = {}
for v in range(3):
    for k in range(3):
        C[(v, k)] = [S3 * half * P[v][0], S3 * half * P[v][1], -R * half * U_P[k][0], -R * half * U_P[k][1]]
def d2(x, y):
    s = Q3(0)
    for a, b in zip(x, y): s = s + (a - b) * (a - b)
    return s
def n2(x):
    s = Q3(0)
    for a in x: s = s + a * a
    return s
names = [('p', v) for v in range(3)] + [('t', k) for k in range(3)] + [('c', v, k) for v in range(3) for k in range(3)]
pts = P + T + [C[(v, k)] for v in range(3) for k in range(3)]
third = Q3(F(1, 3)); one = Q3(1)
assert all((n2(x) - third).sign() <= 0 for x in pts), 'ball'
assert all((d2(x, y) - one).sign() <= 0 for x in pts for y in pts), 'diameter'
print('C15* admissible: all |x|^2 <= 1/3, all pairwise |x - y|^2 <= 1 (exact).  |x|^2 values:', sorted(set(repr(n2(x)) for x in pts)))
vals = {}
for i, j in itertools.combinations(range(15), 2):
    vals.setdefault(repr(d2(pts[i], pts[j])), []).append((names[i], names[j]))
for k in sorted(vals, key=lambda r: float(eval(r.replace('s3', '3**0.5')))):
    print(f'  |x-y|^2 = {k}  ({len(vals[k])} pairs)  e.g. {vals[k][0]}')
E = [(i, j) for i, j in itertools.combinations(range(15), 2) if d2(pts[i], pts[j]) == one]
print('diameter graph: %d edges' % len(E))
# (A) two-triangle: contacts and t's: cross distance^2 = 2/3
assert all(d2(P[v], T[k]) == Q3(F(2, 3)) for v in range(3) for k in range(3))
print('(A) two-triangle: 6 points, both triangles have side 1, all 9 cross distances sqrt(2/3)  =>  beta5 >= sqrt(2/3) (pigeonhole).')
# (B) SAT: proper 5-colouring of the exact diameter graph with every crown in its contact's class
from pysat.solvers import Cadical153
def sat(edges, fixeq=(), quarters=None):
    s = Cadical153(); v = lambda i, c: 5 * i + c + 1
    for i in range(15): s.add_clause([v(i, c) for c in range(5)])
    for i, j in edges:
        for c in range(5): s.add_clause([-v(i, c), -v(j, c)])
    for i, j in fixeq:                       # i and j same colour
        for c in range(5): s.add_clause([-v(i, c), v(j, c)]); s.add_clause([v(i, c), -v(j, c)])
    if quarters:
        for i, c in quarters: s.add_clause([v(i, c)])
    ok = s.solve(); s.delete(); return ok
idx = {n: i for i, n in enumerate(names)}
same = [(idx[('p', v)], idx[('c', v, k)]) for v in range(3) for k in range(3)]
print('(B) proper 5-colouring of G(C15*) exists:', sat(E), '; with every crown in its own contact class:', sat(E, same))
# (C) threshold T^2 = (4 + sqrt3)/6: T-far graph; crowns coloured by b-quarter, all rotations
T2 = Q3(F(2, 3), F(1, 6))
ET = [(i, j) for i, j in itertools.combinations(range(15), 2) if (d2(pts[i], pts[j]) - T2).sign() >= 0]
print('T^2 = (4+sqrt3)/6 ~ %.4f (T ~ %.4f): T-far graph has %d edges' % (float(T2), float(T2) ** 0.5, len(ET)))
# crown b-directions: c(v,k) has direction 120k + 180; quarter index depends on rotation alpha only through floor((dir - alpha)/90)
import math
dirs = {k: (120 * k + 180) % 360 for k in range(3)}
crit = sorted(set([d % 90 for d in dirs.values()]))
alphas = [a + 0.5 for a in range(0, 90)] + [float(d) for d in crit]   # representatives of every combinatorial type (exact angles are integers)
allfail = True
for al in alphas:
    qs = []
    for v in range(3):
        for k in range(3):
            qs.append((idx[('c', v, k)], int(((dirs[k] - al) % 360) // 90)))
    if sat(ET, quarters=qs): allfail = False; print('   rotation', al, 'admits a quarter colouring!')
print('(C) quarter-coloured crowns: improper for every rotation:', allfail)

