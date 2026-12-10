#!/usr/bin/env python3
"""cert4u_check.py (agent crux3): independent re-check of a cert4u.py JSON: Fractions from the stored strings; contacts on the sphere
|q|^2 = R2 (from the cert, else from its 'conf' body:...:p/q, else 1/3; checked in [3/10, 369/1000)) with positive weights (Cramer's rule on the 4x4 system in the three varying coordinates + sum), the remaining coordinate of
every contact equal to 0 (so 0 lies in their affine hull), every other point strictly inside the ball, all distances <= 1, far edges
recomputed, new CNF (var = a + n*c + 1, no symmetry breaking), kissat + drat-trim.  Usage: cert4u_check.py CERT.json OUTPREFIX"""
import os as _paths_os
from shutil import which as _paths_which
import json, sys, subprocess, itertools
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); OUT = sys.argv[2]
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
P = [[Fr(c) for c in x] for x in J['points']]; Q = [[Fr(c) for c in q] for q in J['contacts']]; n = len(P); T = Fr(J['T'])
R2 = Fr(J['R2']) if 'R2' in J else (Fr(J['conf'].split(':')[-1]) if str(J.get('conf', '')).startswith('body:') else Fr(1, 3))
assert Fr(3, 10) <= R2 < Fr(369, 1000), 'R2 outside the Open4 row'
assert P[:4] == Q and all(sum(c * c for c in q) == R2 for q in Q)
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
assert all(sum(c * c for c in x) < R2 for x in P[4:])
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
if '--symbreak' in sys.argv:     # own greedy clique (independent of the certificate's); colours 0..k-1 on a k-clique is WLOG
    adj = [set() for _ in range(n)]
    for a, b2 in E: adj[a].add(b2); adj[b2].add(a)
    best = []
    for s0 in sorted(range(n), key=lambda i: (-len(adj[i]), i))[:300]:
        C = [s0]
        for w in sorted(adj[s0], key=lambda i: (-len(adj[i]), i)):
            if all(w in adj[x] for x in C): C.append(w)
            if len(C) == 5: break
        if len(C) > len(best): best = C
        if len(best) >= 4: break
    assert all(b2 in adj[a] for a in best for b2 in best if a != b2)
    cl += [[v(a, k)] for k, a in enumerate(best)]
with open(OUT + '.cnf', 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(cl)))
    for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
rk = subprocess.run([KIS, '-q', OUT + '.cnf', OUT + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, OUT + '.cnf', OUT + '.drat'], capture_output=True, text=True).stdout if rk == 20 else ''
print(json.dumps({'R2': str(R2), 'symbreak': '--symbreak' in sys.argv, 'slack': str(SL), 'nocontact_graph': NOC, 'n': n, 'far_edges': len(E), 'edges_match': len(E) == J['far_edges'], 'weights': [float(l) for l in lam],
                  'kissat_rc': rk, 'drat_trim': 's VERIFIED' if 's VERIFIED' in dt else dt[-200:], 'CERTIFIED': rk == 20 and 's VERIFIED' in dt}), flush=True)
