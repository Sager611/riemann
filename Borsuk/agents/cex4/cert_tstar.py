#!/usr/bin/env python3
"""cex4: EXACT certificate for a lower bound t(X) >= T on a finite admissible crux set (margin-aware adversary).
Input: float set X.npy (contacts first, crux convention p, q, r at 90/210/330 deg in (x1, x2), R^2 = 1/3).
Exactification: non-contact points are shrunk towards 0 by LAM = 1 - 1e-9 and rounded to the grid 1e-12 (rationals);
contacts are exact in Q(sqrt3): p = (0, sqrt3/3, 0, 0), q = (-1/2, -sqrt3/6, 0, 0), r = (1/2, -sqrt3/6, 0, 0).
Exact checks (integers; a + b sqrt3 signs): |x|^2 <= 1/3 for all points, |x - y|^2 <= 1 for all pairs (admissible); then the
graph G_T of pairs with |x - y|^2 >= T2 (T2 = rational just below the float critical value) is NOT 5-colourable, by an
exhaustive backtracking search (independent of SAT) and, if kissat/drat-trim exist, by a DRAT proof.
Usage: cert_tstar.py X.npy OUT.json [T2]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess, os, numpy as np
from fractions import Fraction as F
X = np.load(sys.argv[1]); OUT = sys.argv[2]; n = len(X)
R2 = F(1, 3); LAM = 1 - 1e-9; G = 10 ** 12
ang = np.radians([90, 210, 330]); CT = np.c_[np.sqrt(1 / 3) * np.cos(ang), np.sqrt(1 / 3) * np.sin(ang)]
assert np.allclose(X[:3, :2], CT) and np.allclose(X[:3, 2:], 0)
# exact contacts: coordinates as (a, b) meaning a + b sqrt3
CTX = [[(F(0), F(0)), (F(0), F(1, 3)), (F(0), F(0)), (F(0), F(0))],
       [(F(-1, 2), F(0)), (F(0), F(-1, 6)), (F(0), F(0)), (F(0), F(0))],
       [(F(1, 2), F(0)), (F(0), F(-1, 6)), (F(0), F(0)), (F(0), F(0))]]
PTS = CTX + [[(F(int(round(LAM * x * G)), G), F(0)) for x in row] for row in X[3:]]
def sgn(a, b):                      # sign of a + b sqrt3 (Fractions)
    if b == 0: return (a > 0) - (a < 0)
    if a == 0: return (b > 0) - (b < 0)
    if a > 0 and b > 0: return 1
    if a < 0 and b < 0: return -1
    t = a * a - 3 * b * b
    return (1 if a > 0 else -1) * ((t > 0) - (t < 0))
def sq(u, v):                       # |u - v|^2 as (a, b)
    A = F(0); B = F(0)
    for (ua, ub), (va, vb) in zip(u, v):
        da, db = ua - va, ub - vb; A += da * da + 3 * db * db; B += 2 * da * db
    return A, B
Z = [(F(0), F(0))] * 4
ok = all(sgn(*(lambda a, b: (a - R2, b))(*sq(P, Z))) <= 0 for P in PTS)
D2 = {}
for i in range(n):
    for j in range(i + 1, n):
        a, b = sq(PTS[i], PTS[j]); ok &= sgn(a - 1, b) <= 0; D2[(i, j)] = (a, b)
# threshold
fl = np.array([[float(D2[(min(i, j), max(i, j))][0]) + float(D2[(min(i, j), max(i, j))][1]) * 3 ** .5 if i != j else 0 for j in range(n)] for i in range(n)])
def colourable(A, k=5):
    order = sorted(range(n), key=lambda v: -sum(A[v])); col = [-1] * n
    for v in range(3): pass
    def bt(i):
        if i == n: return True
        v = order[i]
        for c in range(k):
            if all(col[u] != c for u in range(n) if A[v][u]):
                col[v] = c
                if bt(i + 1): return True
        col[v] = -1; return False
    return bt(0)
def sat_colourable(v):
    from pysat.solvers import Cadical153
    S = Cadical153(); var = lambda u, c: u * 5 + c + 1
    for u in range(n): S.add_clause([var(u, c) for c in range(5)])
    for i in range(n):
        for j in range(i + 1, n):
            if fl[i][j] >= v - 1e-15:
                for c in range(5): S.add_clause([-var(i, c), -var(j, c)])
    r = S.solve(); S.delete(); return r
if len(sys.argv) > 3: T2 = F(sys.argv[3])
else:
    vals = sorted(set(np.round(fl[np.triu_indices(n, 1)], 15)), reverse=True); T2 = None
    lo, hi = 0, len(vals) - 1                  # find first index whose prefix graph is not 5-colourable
    if sat_colourable(vals[hi]): raise SystemExit('5-colourable at every threshold')
    while hi - lo > 1:
        m = (lo + hi) // 2
        if sat_colourable(vals[m]): lo = m
        else: hi = m
    T2 = F(vals[hi] - 1e-12).limit_denominator(10 ** 15)
A = [[False] * n for _ in range(n)]; E = []
for (i, j), (a, b) in D2.items():
    if sgn(a - T2, b) >= 0: A[i][j] = A[j][i] = True; E.append((i, j))
nc = (not colourable(A)) if n <= 22 else 'skipped (N > 22)'
res = {'N': n, 'admissible_exact': bool(ok), 'T2': str(T2), 'T': float(T2) ** 0.5, 'edges': len(E), 'not_5_colourable_backtrack': nc}
# DRAT
KS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
if os.path.exists(KS) and os.path.exists(DT):
    var = lambda v, c: v * 5 + c + 1; cl = [[var(v, c) for c in range(5)] for v in range(n)]
    cl += [[-var(u, c), -var(v, c)] for (u, v) in E for c in range(5)]
    cnf = OUT.replace('.json', '.cnf'); open(cnf, 'w').write('p cnf %d %d\n' % (5 * n, len(cl)) + ''.join(' '.join(map(str, c)) + ' 0\n' for c in cl))
    rk = subprocess.run([KS, '-q', cnf, cnf + '.drat', '--no-binary'], capture_output=True, text=True).returncode
    dt = subprocess.run([DT, cnf, cnf + '.drat'], capture_output=True, text=True).stdout
    res['kissat_rc'] = rk; res['drat_trim'] = 's VERIFIED' in dt
res['points'] = [[[str(a), str(b)] for (a, b) in P] for P in PTS]; res['edges_list'] = E
json.dump(res, open(OUT, 'w'))
print(json.dumps({k: v for k, v in res.items() if k not in ('points', 'edges_list')}))
