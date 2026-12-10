#!/usr/bin/env python3
"""cert4_check.py (agent crux3): independent re-check of a cert4.py JSON. Fractions for membership and distances, edges recomputed
by a plain double loop, a NEW CNF with different variable numbering (var = a + n*c + 1) and its own 5-clique (found by brute force
among the highest-degree vertices), kissat + drat-trim again.  Usage: cert4_check.py CERT.json OUTPREFIX [KISSAT DRATTRIM]"""
import os as _paths_os
from shutil import which as _paths_which
import json, sys, itertools, subprocess
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); OUT = sys.argv[2]
KIS = sys.argv[3] if len(sys.argv) > 3 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[4] if len(sys.argv) > 4 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
Dn = J['Dn']; T = Fr(J['T']); MODE = J['mode']
P = [[Fr(c, Dn) for c in x] for x in J['points']]; n = len(P)
q = [[Fr(s[0], 3), Fr(s[1], 3), Fr(s[2], 3), Fr(0)] for s in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]]
d2 = lambda x, y: sum((a - b) ** 2 for a, b in zip(x, y))
for x in P:
    assert sum(c * c for c in x) <= Fr(1, 3) and all(d2(x, c) <= 1 for c in q) and x[3] <= Fr(1, 2)
assert len(set(map(tuple, P))) == n
E = []
for a in range(n):
    for b in range(a + 1, n):
        d = d2(P[a], P[b])
        if d >= T * T and (MODE == 'far' or d <= 1): E.append((a, b))
adj = [set() for _ in range(n)]
for a, b in E: adj[a].add(b); adj[b].add(a)
top = sorted(range(n), key=lambda i: -len(adj[i]))[:60]; clique = None
for a in top:
    nb = [b for b in top if b in adj[a] and b > a]
    for c in itertools.combinations(nb, 4):
        if all(y in adj[x] for x, y in itertools.combinations(c, 2)): clique = (a,) + c; break
    if clique: break
v = lambda a, c: a + n * c + 1
cl = [[v(a, c) for c in range(5)] for a in range(n)] + [[-v(a, c), -v(b, c)] for a, b in E for c in range(5)]
if clique: cl += [[v(a, k)] for k, a in enumerate(clique)]
with open(OUT + '.cnf', 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(cl)))
    for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
rk = subprocess.run([KIS, '-q', OUT + '.cnf', OUT + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, OUT + '.cnf', OUT + '.drat'], capture_output=True, text=True).stdout if rk == 20 else ''
ok = rk == 20 and 's VERIFIED' in dt
print(json.dumps({'mode': MODE, 'T': J['T'], 'n': n, 'edges': len(E), 'edges_match': len(E) == J['edges'], 'clique': clique,
                  'kissat_rc': rk, 'drat_trim': 's VERIFIED' if 's VERIFIED' in dt else dt[-200:], 'CERTIFIED': ok}), flush=True)
