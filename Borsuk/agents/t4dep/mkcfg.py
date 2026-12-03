"""mkcfg.py (agent t4dep): exact rational four-contact configuration near a target (squared edges q01..q23): contacts on the sphere
|x|² = r_rat (r_rat = |p0|², p0 rationalised; the others by exact stereographic re-projection from p0), circumcentre 0 inside
(exact barycentric weights > 0), all squared edges <= 1 (exact).  Writes 4 lines 'x y z' (exact rationals) for tilecegar (CFGQ).
Usage: mkcfg.py q01,q02,q03,q12,q13,q23 OUT"""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4dlib import tet

q = [float(v) for v in sys.argv[1].split(',')]
X, r, lam = tet(q)
D = 2 ** 30
p0 = [Fr(int(round(v * D)), D) for v in X[0]]
rr = sum(v * v for v in p0)
P = [p0]
for a in range(1, 4):
    d = [Fr(int(round((X[a][i] - X[0][i]) * D)), D) for i in range(3)]
    t = -2 * sum(x * y for x, y in zip(p0, d)) / sum(y * y for y in d)
    P.append([x + t * y for x, y in zip(p0, d)])
assert all(sum(v * v for v in p) == rr for p in P)
e2 = {(a, b): sum((x - y) ** 2 for x, y in zip(P[a], P[b])) for a in range(4) for b in range(a + 1, 4)}
assert all(v <= 1 for v in e2.values()), ('edge > 1', {k: float(v) for k, v in e2.items()})
# exact weights: sum w_a P_a = 0, sum w_a = 1
M = [[P[a][i] for a in range(4)] for i in range(3)] + [[Fr(1)] * 4]
rhs = [Fr(0), Fr(0), Fr(0), Fr(1)]
A = [row[:] + [b] for row, b in zip(M, rhs)]
for c in range(4):
    pr = next(i for i in range(c, 4) if A[i][c] != 0); A[c], A[pr] = A[pr], A[c]
    inv = 1 / A[c][c]; A[c] = [x * inv for x in A[c]]
    for i in range(4):
        if i != c and A[i][c] != 0:
            f = A[i][c]; A[i] = [x - f * y for x, y in zip(A[i], A[c])]
w = [A[i][4] for i in range(4)]
assert all(v > 0 for v in w), ('circumcentre not inside', [float(v) for v in w])
open(sys.argv[2], 'w').write('\n'.join(' '.join(str(v) for v in p) for p in P) + '\n')
print('r', float(rr), 'edges2', ' '.join('%.6f' % float(e2[k]) for k in sorted(e2)), 'w', ' '.join('%.4f' % float(v) for v in w))
