#!/usr/bin/env python3
"""cex4: independent re-check of a cert_tstar.py certificate (JSON only): exact admissibility with integer arithmetic
(a + b sqrt3 coordinates), the contacts = exact unit triangle centred at 0, edges = pairs with |x - y|^2 >= T2 recomputed here,
fresh CNF, kissat + drat-trim.  Usage: tstar_check.py CERT.json"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import sys, json, subprocess
from fractions import Fraction as F
from math import gcd
J = json.load(open(sys.argv[1])); T2 = F(J['T2'])
P = [[(F(a), F(b)) for a, b in row] for row in J['points']]; n = len(P)
def sgn(a, b):
    if a >= 0 and b >= 0: return 1 if (a > 0 or b > 0) else 0
    if a <= 0 and b <= 0: return -1
    t = a * a - 3 * b * b
    return ((t > 0) - (t < 0)) if a > 0 else ((t < 0) - (t > 0))
def sq(u, v):
    A = F(0); B = F(0)
    for (ua, ub), (va, vb) in zip(u, v):
        da, db = ua - va, ub - vb; A += da * da + 3 * db * db; B += 2 * da * db
    return A, B
ok = True
s3 = (F(0), F(1, 3)); m6 = (F(0), F(-1, 6))
ok &= P[0] == [(F(0), F(0)), s3, (F(0), F(0)), (F(0), F(0))]
ok &= P[1] == [(F(-1, 2), F(0)), m6, (F(0), F(0)), (F(0), F(0))] and P[2] == [(F(1, 2), F(0)), m6, (F(0), F(0)), (F(0), F(0))]
Z = [(F(0), F(0))] * 4
for x in P: a, b = sq(x, Z); ok &= sgn(a - F(1, 3), b) <= 0
E = []
for i in range(n):
    for j in range(i + 1, n):
        a, b = sq(P[i], P[j]); ok &= sgn(a - 1, b) <= 0
        if sgn(a - T2, b) >= 0: E.append((i, j))
for k in range(3):
    for l in range(k + 1, 3): ok &= sq(P[k], P[l]) == (F(1), F(0))
var = lambda v, c: v * 5 + c + 1
cl = [[var(v, c) for c in range(5)] for v in range(n)] + [[-var(u, c), -var(v, c)] for (u, v) in E for c in range(5)]
cnf = (_paths_os.path.join(_paths_tmp(), 'tstar_check.cnf')); open(cnf, 'w').write('p cnf %d %d\n' % (5 * n, len(cl)) + ''.join(' '.join(map(str, c)) + ' 0\n' for c in cl))
KS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
rk = subprocess.run([KS, '-q', cnf, cnf + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = 's VERIFIED' in subprocess.run([DT, cnf, cnf + '.drat'], capture_output=True, text=True).stdout
print(json.dumps({'N': n, 'admissible_exact': bool(ok), 'T': float(T2) ** 0.5, 'edges': len(E), 'same_edges_as_cert': sorted(map(tuple, J['edges_list'])) == E,
                  'kissat_unsat': rk == 20, 'drat_verified': dt}))
if ok and rk == 20 and dt: print('CERTIFIED: t(X) >= sqrt(%s) = %.9f' % (T2, float(T2) ** 0.5))
