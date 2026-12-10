#!/usr/bin/env python3
"""cert3u_check.py (agent crux3): independent re-check of cert3u.py JSON. Contacts p_k are handled as exact elements a + b*sqrt3 of Q(sqrt3)
(coordinates), distances computed componentwise in Q(sqrt3); signs decided by comparing squares (independent code path); new CNF numbering
(var = a + n*c + 1); kissat + drat-trim.  Usage: cert3u_check.py CERT.json OUTPREFIX"""
import os as _paths_os
from shutil import which as _paths_which
import json, sys, subprocess
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); OUT = sys.argv[2]; T = Fr(J['T'])
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
class Q3:
    def __init__(s, a, b=0): s.a, s.b = Fr(a), Fr(b)
    def __add__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a + o.a, s.b + o.b)
    def __sub__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a - o.a, s.b - o.b)
    def __mul__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    def sign(s):
        if s.b == 0: return (s.a > 0) - (s.a < 0)
        if s.a == 0: return (s.b > 0) - (s.b < 0)
        if (s.a > 0) == (s.b > 0): return 1 if s.a > 0 else -1
        bigger_a = s.a * s.a > 3 * s.b * s.b        # |a| vs |b| sqrt3
        return (1 if s.a > 0 else -1) if bigger_a else (1 if s.b > 0 else -1)
r3 = Fr(1, 3)
P = [[Q3(0, r3), Q3(0), Q3(0), Q3(0)], [Q3(0, -r3 / 2), Q3(Fr(1, 2)), Q3(0), Q3(0)], [Q3(0, -r3 / 2), Q3(Fr(-1, 2)), Q3(0), Q3(0)]]
assert all((sum((c * c for c in p), Q3(0)) - Q3(r3)).sign() == 0 for p in P)
assert (P[0][0] + P[1][0] + P[2][0]).sign() == 0 and (P[0][1] + P[1][1] + P[2][1]).sign() == 0
Z = [[Q3(Fr(c)) for c in z] for z in J['Z']]; pts = P + Z; n = len(pts)
d2 = lambda x, y: sum(((a - b) * (a - b) for a, b in zip(x, y)), Q3(0))
assert all((sum((c * c for c in z), Q3(0)) - Q3(r3)).sign() < 0 for z in Z)
E = []
for i in range(n):
    for j in range(i + 1, n):
        d = d2(pts[i], pts[j]); assert (d - Q3(1)).sign() <= 0
        if (d - Q3(T * T)).sign() >= 0: E.append((i, j))
v = lambda a, c: a + n * c + 1
cl = [[v(a, c) for c in range(5)] for a in range(n)] + [[-v(a, c), -v(b, c)] for a, b in E for c in range(5)]
with open(OUT + '.cnf', 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(cl)))
    for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
rk = subprocess.run([KIS, '-q', OUT + '.cnf', OUT + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, OUT + '.cnf', OUT + '.drat'], capture_output=True, text=True).stdout if rk == 20 else ''
print(json.dumps({'n': n, 'far_edges': len(E), 'edges_match': len(E) == J['far_edges'], 'kissat_rc': rk,
                  'drat_trim': 's VERIFIED' if 's VERIFIED' in dt else dt[-200:], 'CERTIFIED': rk == 20 and 's VERIFIED' in dt}), flush=True)
