#!/usr/bin/env python3
"""cert4u_check.py (agent crux3): independent re-check of a cert4u.py JSON: Fractions from the stored strings; contacts on the sphere
|q|^2 = 1/3 with positive weights (Cramer's rule on the 4x4 system in the three varying coordinates + sum), the remaining coordinate of
every contact equal to 0 (so 0 lies in their affine hull), every other point strictly inside the ball, all distances <= 1, far edges
recomputed, new CNF (var = a + n*c + 1, no symmetry breaking), kissat + drat-trim.  Usage: cert4u_check.py CERT.json OUTPREFIX"""
import json, sys, subprocess, itertools
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); OUT = sys.argv[2]
KIS = 'Borsuk/.scratch/tools/kissat/build/kissat'; DT = 'Borsuk/.scratch/tools/drat-trim/drat-trim'
P = [[Fr(c) for c in x] for x in J['points']]; Q = [[Fr(c) for c in q] for q in J['contacts']]; n = len(P); T = Fr(J['T'])
assert P[:4] == Q and all(sum(c * c for c in q) == Fr(1, 3) for q in Q)
var = [k for k in range(4) if len(set(q[k] for q in Q)) > 1]; fixed = [k for k in range(4) if k not in var]
assert len(var) == 3 and all(q[k] == 0 for q in Q for k in fixed)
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
A = [[Q[i][k] for i in range(4)] for k in var] + [[Fr(1)] * 4]; b = [Fr(0), Fr(0), Fr(0), Fr(1)]
D0 = det(A); assert D0 != 0
lam = [det([[b[r] if c == i else A[r][c] for c in range(4)] for r in range(4)]) / D0 for i in range(4)]
assert all(l > 0 for l in lam)
assert all(sum(c * c for c in x) < Fr(1, 3) for x in P[4:])
d2 = lambda x, y: sum((s - t) ** 2 for s, t in zip(x, y))
SL = Fr(J.get('slack', '0')); NOC = J.get('nocontact_graph', False)
E = []
for i in range(n):
    for j in range(i + 1, n):
        d = d2(P[i], P[j]); assert d <= 1
        if i < 4 <= j and SL > 0: assert d <= (1 - SL) ** 2
        if NOC and i < 4: continue
        if SL > 0 and j < 4: continue
        if d >= ((T + SL) ** 2 if (SL > 0 and i < 4) else T * T): E.append((i, j))
v = lambda a, c: a + n * c + 1
cl = [[v(a, c) for c in range(5)] for a in range(n)] + [[-v(a, c), -v(b2, c)] for a, b2 in E for c in range(5)]
with open(OUT + '.cnf', 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(cl)))
    for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
rk = subprocess.run([KIS, '-q', OUT + '.cnf', OUT + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, OUT + '.cnf', OUT + '.drat'], capture_output=True, text=True).stdout if rk == 20 else ''
print(json.dumps({'slack': str(SL), 'nocontact_graph': NOC, 'n': n, 'far_edges': len(E), 'edges_match': len(E) == J['far_edges'], 'weights': [float(l) for l in lam],
                  'kissat_rc': rk, 'drat_trim': 's VERIFIED' if 's VERIFIED' in dt else dt[-200:], 'CERTIFIED': rk == 20 and 's VERIFIED' in dt}), flush=True)
