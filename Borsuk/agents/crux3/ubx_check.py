#!/usr/bin/env python3
"""ubx_check.py (agent crux3): independent exact check of ub_exact/*_E1exact.json (ub4x.py output) and *_E0999.json (exactify.py):
contacts on |q|^2 = R2, unique positive weights for 0 (Cramer on the three varying coordinates + sum), other points strictly inside,
all pairwise distances <= 1 (Fractions), listed unit pairs exactly 1; counts all exact unit pairs.  Usage: ubx_check.py FILE..."""
import json, sys, itertools
from fractions import Fraction as Fr
def det(M):
    M = [r[:] for r in M]; s = Fr(1); m = len(M)
    for c in range(m):
        p = next((r for r in range(c, m) if M[r][c] != 0), None)
        if p is None: return Fr(0)
        if p != c: M[c], M[p] = M[p], M[c]; s = -s
        s *= M[c][c]
        for r in range(c + 1, m):
            f = M[r][c] / M[c][c]; M[r] = [M[r][k] - f * M[c][k] for k in range(m)]
    return s
for fn in sys.argv[1:]:
    J = json.load(open(fn)); R2 = Fr(J['R2']); assert Fr(3, 10) <= R2 < Fr(369, 1000), 'R2 outside the Open4 row'; P = [[Fr(c) for c in x] for x in J['points']]; Q = [[Fr(c) for c in q] for q in J['contacts']]
    assert P[:4] == Q and all(sum(c * c for c in q) == R2 for q in Q)
    var = [k for k in range(4) if len(set(q[k] for q in Q)) > 1]; assert len(var) == 3 and all(q[k] == 0 for q in Q for k in range(4) if k not in var)
    A = [[Q[i][k] for i in range(4)] for k in var] + [[Fr(1)] * 4]; b = [Fr(0)] * 3 + [Fr(1)]; D0 = det(A); assert D0 != 0
    lam = [det([[b[r] if c == i else A[r][c] for c in range(4)] for r in range(4)]) / D0 for i in range(4)]; assert all(l > 0 for l in lam)
    assert all(sum(c * c for c in x) < R2 for x in P[4:])
    d2 = lambda x, y: sum((s - t) ** 2 for s, t in zip(x, y)); n = len(P); units = 0
    for i, j in itertools.combinations(range(n), 2):
        d = d2(P[i], P[j]); assert d <= 1, (fn, i, j)
        units += d == 1
    listed = J.get('unit_pairs', [])
    assert all(d2(P[i], P[j]) == 1 for i, j in listed)
    print(json.dumps({'file': fn.split('/')[-1], 'n': n, 'exact_unit_pairs': units, 'listed_ok': len(listed), 'weights': [round(float(l), 4) for l in lam], 'EXACT_OK': True}), flush=True)
