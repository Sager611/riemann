#!/usr/bin/env python3
"""rows58: independent exact check of a band certificate JSON (band_cert5.py) at the three-contact endpoint in R^D.
Re-reads the JSON only. Checks: contacts = (sqrt3/3, 0, 0..), (-sqrt3/6, 1/2, 0..), (-sqrt3/6, -1/2, 0..) exactly (Q(sqrt3));
every point exactly in B(0, sqrt(1/3)) cap_k B(p_k, 1) and in the frame (F: x_j <= 1/2 for j >= 3; F2: |x_j| <= 1/2 for
3 <= j < D, x_D <= 1/2); band edges recomputed = all pairs (contacts included) with exact squared distance in [T2, 1];
fresh CNF with the contact triangle fixed to colours 0, 1, 2 (valid by colour symmetry: the contacts are pairwise at distance 1);
kissat + DRAT + drat-trim.  Usage: band_check5.py CERT.json [KISSAT DRATTRIM]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess
from fractions import Fraction as Fr
from math import lcm
J = json.load(open(sys.argv[1])); T2 = Fr(J['T2']); FRAME = J['frame']; K = int(J['K']); D = int(J['D'])
KIS = sys.argv[2] if len(sys.argv) > 2 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[3] if len(sys.argv) > 3 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
def q3(s):
    a, b = s.split('+'); return Fr(a), Fr(b.replace('*sqrt3', ''))
PC = [[q3(c) for c in p] for p in J['contacts']]
Z = (Fr(0), Fr(0))
ok = PC == [[(Fr(0), Fr(1, 3)), Z] + [Z] * (D - 2), [(Fr(0), Fr(-1, 6)), (Fr(1, 2), Fr(0))] + [Z] * (D - 2),
            [(Fr(0), Fr(-1, 6)), (Fr(-1, 2), Fr(0))] + [Z] * (D - 2)]
if not ok: print('FAIL contacts'); sys.exit(2)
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
bad = 0
for x in X:
    if len(x) != D: bad += 1; continue
    if sum(v * v for v in x) > R2: bad += 1
    if FRAME == 'F' and not all(x[j] <= Fr(1, 2) for j in range(2, D)): bad += 1
    if FRAME == 'F2' and not (all(abs(x[j]) <= Fr(1, 2) for j in range(2, D - 1)) and x[D - 1] <= Fr(1, 2)): bad += 1
    for k in range(3):
        a, b = d2c(x, k)
        if sgn(a - 1, b) > 0: bad += 1
if bad: print('FAIL membership', bad); sys.exit(2)
cc = J['core_contacts']
if cc != [0, 1, 2]: print('FAIL: expected all three contacts'); sys.exit(2)
N = 3 + len(X); E = [(0, 1), (0, 2), (1, 2)]
for k in range(3):
    for j, x in enumerate(X):
        a, b = d2c(x, k)
        if sgn(a - T2, b) >= 0 and sgn(a - 1, b) <= 0: E.append((k, 3 + j))
XI = []
for x in X:
    dd = lcm(*[v.denominator for v in x]); XI.append(([int(v * dd) for v in x], dd))
for i in range(len(X)):
    U, du = XI[i]
    for j in range(i + 1, len(X)):
        V, dv = XI[j]; num = sum((a * dv - b * du) ** 2 for a, b in zip(U, V)); den = (du * dv) ** 2
        if num * T2.denominator >= T2.numerator * den and num <= den: E.append((3 + i, 3 + j))
print(json.dumps({'N': N, 'band_edges': len(E), 'T': float(T2) ** 0.5, 'frame': FRAME, 'D': D, 'K': K}), flush=True)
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
    print('CERTIFIED: the band graph G[%.9f, 1] of these %d points of the endpoint body (frame %s, R^%d) is not %d-colourable' % (float(T2) ** 0.5, N, FRAME, D, K))
else:
    print('NOT CERTIFIED'); sys.exit(1)
