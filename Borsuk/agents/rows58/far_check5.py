#!/usr/bin/env python3
"""rows58: independent re-check of a far certificate JSON (far_cert5.py): exact admissibility with integer arithmetic
(contacts in Q(sqrt3): (0, sqrt3/3, 0..), (-1/2, -sqrt3/6, 0..), (1/2, -sqrt3/6, 0..); points rational), every pair at squared
distance <= 1 and every point in B(0, sqrt(1/3)) (so with the contacts the set has diameter 1 and smallest ball B(0, sqrt(1/3)));
far edges = pairs with exact squared distance >= T2, recomputed; fresh CNF with the contact triangle fixed to colours 0, 1, 2
(valid: contacts pairwise at distance 1 >= sqrt(T2)); kissat + drat-trim.  Usage: far_check5.py CERT.json"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess
from fractions import Fraction as F
from math import lcm
J = json.load(open(sys.argv[1])); T2 = F(J['T2']); K = int(J['K']); D = int(J['D'])
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
def q3(s):
    a, b = s.split('+'); return F(a), F(b.replace('*sqrt3', ''))
PC = [[q3(c) for c in p] for p in J['contacts']]
Z = (F(0), F(0))
if PC != [[Z, (F(0), F(1, 3))] + [Z] * (D - 2), [(F(-1, 2), F(0)), (F(0), F(-1, 6))] + [Z] * (D - 2),
              [(F(1, 2), F(0)), (F(0), F(-1, 6))] + [Z] * (D - 2)]:
    print('FAIL contacts'); sys.exit(2)
if not (0 < T2 <= 1): print('FAIL T2'); sys.exit(2)
def sgn(a, b):
    if b == 0: return (a > 0) - (a < 0)
    if a >= 0 and b >= 0: return 1
    if a <= 0 and b <= 0: return -1
    t = a * a - 3 * b * b
    return (1 if a > 0 else -1) * ((t > 0) - (t < 0))
X = [[F(v) for v in p] for p in J['points']]
if not all(len(x) == D for x in X): print('FAIL dimension'); sys.exit(2)
R2 = F(1, 3); bad = 0
for x in X:
    if sum(v * v for v in x) > R2: bad += 1
N = 3 + len(X); E = [(0, 1), (0, 2), (1, 2)]
for k in range(3):
    for j, x in enumerate(X):
        a = sum(v * v for v in x) + R2 - 2 * sum(v * c[0] for v, c in zip(x, PC[k])); b = -2 * sum(v * c[1] for v, c in zip(x, PC[k]))
        if sgn(a - 1, b) > 0: bad += 1
        if sgn(a - T2, b) >= 0: E.append((k, 3 + j))
XI = []
for x in X:
    dd = lcm(*[v.denominator for v in x]); XI.append(([int(v * dd) for v in x], dd))
for i in range(len(X)):
    U, du = XI[i]
    for j in range(i + 1, len(X)):
        V, dv = XI[j]; num = sum((a * dv - b * du) ** 2 for a, b in zip(U, V)); den = (du * dv) ** 2
        if num > den: bad += 1
        if num * T2.denominator >= T2.numerator * den: E.append((3 + i, 3 + j))
print(json.dumps({'N': N, 'admissibility_violations': bad, 'far_edges': len(E), 'T': float(T2) ** 0.5}), flush=True)
if bad: print('NOT ADMISSIBLE'); sys.exit(2)
v = lambda i, c: K * i + c + 1; cnf = sys.argv[1].replace('.json', '_check.cnf'); drat = cnf.replace('.cnf', '.drat')
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (K * N, N + K * len(E) + 3))
    for i in range(N): f.write(' '.join(str(v(i, c)) for c in range(K)) + ' 0\n')
    for a, b in E:
        for c in range(K): f.write('-%d -%d 0\n' % (v(a, c), v(b, c)))
    for c in range(3): f.write('%d 0\n' % v(c, c))
rk = subprocess.run([KIS, '-q', cnf, drat, '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, drat], capture_output=True, text=True).stdout
verdict = [l for l in dt.splitlines() if l.startswith('s ')]
print(json.dumps({'kissat_rc': rk, 'drat_trim': verdict}))
if rk == 20 and verdict == ['s VERIFIED']:
    print('CERTIFIED: every %d-colouring of this admissible %d-point set (R^%d, r = 1/3) has a monochromatic pair at distance >= %.9f' % (K, N, D, float(T2) ** 0.5))
else:
    print('NOT CERTIFIED'); sys.exit(1)
