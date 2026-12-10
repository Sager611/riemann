#!/usr/bin/env python3
"""cex4: independent exact check of a band certificate JSON (band_cert.py) on crux's shared instance.
Checks: contacts = (sqrt3/3,0,0,0), (-sqrt3/6,1/2,0,0), (-sqrt3/6,-1/2,0,0) (Q(sqrt3)); every point exactly in
B(0, sqrt(1/3)) cap_k B(p_k, 1) [cap {|x3| <= 1/2, x4 <= 1/2} if frame = fr]; band edges = all pairs (incl. contacts) with exact
squared distance in [T2, 1]; CNF; kissat + DRAT + drat-trim.  Usage: band_check.py CERT.json [KISSAT DRATTRIM]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess
from fractions import Fraction as Fr
from math import lcm
J = json.load(open(sys.argv[1])); T2 = Fr(J['T2']); FRAME = J['frame']
KIS = sys.argv[2] if len(sys.argv) > 2 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[3] if len(sys.argv) > 3 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
def q3(s): a, b = s.split('+'); return Fr(a), Fr(b.replace('*sqrt3', ''))
PC = [[q3(c) for c in p] for p in J['contacts']]
assert PC == [[(0, Fr(1, 3)), (0, 0), (0, 0), (0, 0)], [(0, Fr(-1, 6)), (Fr(1, 2), 0), (0, 0), (0, 0)], [(0, Fr(-1, 6)), (Fr(-1, 2), 0), (0, 0), (0, 0)]]
def sgn(a, b):
    if b == 0: return (a > 0) - (a < 0)
    if a >= 0 and b >= 0: return 1
    if a <= 0 and b <= 0: return -1
    d = a * a - 3 * b * b
    return ((d > 0) - (d < 0)) * (1 if a > 0 else -1)
R2 = Fr(1, 3)
def d2c(x, k):
    a = sum(v * v for v in x) + R2 - 2 * sum(v * c[0] for v, c in zip(x, PC[k])); b = -2 * sum(v * c[1] for v, c in zip(x, PC[k])); return a, b
X = [[Fr(v) for v in p] for p in J['points']]
for x in X:
    assert sum(v * v for v in x) <= R2
    if FRAME == 'fr': assert abs(x[2]) <= Fr(1, 2) and x[3] <= Fr(1, 2)
    for k in range(3): a, b = d2c(x, k); assert sgn(a - 1, b) <= 0
nc = len(J['core_contacts']); N = nc + len(X); E = []
for i in range(nc):
    for j in range(i + 1, nc): E.append((i, j))                     # contact pairs: distance exactly 1
for i, k in enumerate(J['core_contacts']):
    for j, x in enumerate(X):
        a, b = d2c(x, k)
        if sgn(a - T2, b) >= 0 and sgn(a - 1, b) <= 0: E.append((i, nc + j))
XI = []
for x in X: dd = lcm(*[v.denominator for v in x]); XI.append(([int(v * dd) for v in x], dd))
for i in range(len(X)):
    U, du = XI[i]
    for j in range(i + 1, len(X)):
        V, dv = XI[j]; num = sum((a * dv - b * du) ** 2 for a, b in zip(U, V)); den = (du * dv) ** 2
        if num * T2.denominator >= T2.numerator * den and num <= den: E.append((nc + i, nc + j))
print(json.dumps({'N': N, 'band_edges': len(E), 'T': float(T2) ** 0.5}), flush=True)
v = lambda i, c: 5 * i + c + 1; cnf = sys.argv[1].replace('.json', '_check.cnf'); drat = cnf.replace('.cnf', '.drat')
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (5 * N, N + 5 * len(E)))
    for i in range(N): f.write(' '.join(str(v(i, c)) for c in range(5)) + ' 0\n')
    for a, b in E:
        for c in range(5): f.write('-%d -%d 0\n' % (v(a, c), v(b, c)))
rk = subprocess.run([KIS, '-q', cnf, drat, '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, drat], capture_output=True, text=True).stdout
verdict = [l for l in dt.splitlines() if l.startswith('s ')]
print(json.dumps({'kissat_rc': rk, 'drat_trim': verdict}))
assert rk == 20 and verdict == ['s VERIFIED']
print('CERTIFIED: the band graph G[%.9f, 1] of these %d points of the crux body is not 5-colourable' % (float(T2) ** 0.5, N))
