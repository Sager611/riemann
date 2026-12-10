#!/usr/bin/env python3
"""rows58: EXACT certificate t(X) >= sqrt(T2) for a finite admissible set at the three-contact endpoint in R^D (D = 5):
every K-colouring of X has a monochromatic pair at distance >= sqrt(T2).
Input X.npy: contacts first (angles 90/210/330 deg in the x1x2-plane, radius sqrt(1/3)); exactification: non-contacts shrunk by
LAM = 1 - 1e-9 and rounded to the grid 1e-12 (rationals); contacts exact in Q(sqrt3):
  p0 = (0, sqrt3/3, 0..), p1 = (-1/2, -sqrt3/6, 0..), p2 = (1/2, -sqrt3/6, 0..).
Exact checks: |x|^2 <= 1/3, all pairwise |x - y|^2 <= 1 (admissible: X with the contacts has diameter 1 and smallest ball
B(0, sqrt(1/3))), far edges |x - y|^2 >= T2.  Core by CaDiCaL assumptions (contacts fixed to colours 0, 1, 2: valid by colour
symmetry); kissat + DRAT + drat-trim on the core CNF.  Usage: far_cert5.py X.npy T2 OUT [K] [CORE_ROUNDS]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess, time, numpy as np
from fractions import Fraction as F
from math import lcm
from pysat.solvers import Cadical153
X = np.load(sys.argv[1]); T2 = F(sys.argv[2]); OUT = sys.argv[3]; K = int(sys.argv[4]) if len(sys.argv) > 4 else 6
ROUNDS = int(sys.argv[5]) if len(sys.argv) > 5 else 4
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
n, D = X.shape; LAM = 1 - 1e-9; G = 10 ** 12; R2 = F(1, 3)
ang = np.radians([90, 210, 330]); CT = np.c_[np.sqrt(1 / 3) * np.cos(ang), np.sqrt(1 / 3) * np.sin(ang)]
assert np.allclose(X[:3, :2], CT, atol=1e-12) and np.allclose(X[:3, 2:], 0, atol=1e-12), 'contacts'
Z = (F(0), F(0))
CTX = [[Z, (F(0), F(1, 3))] + [Z] * (D - 2), [(F(-1, 2), F(0)), (F(0), F(-1, 6))] + [Z] * (D - 2), [(F(1, 2), F(0)), (F(0), F(-1, 6))] + [Z] * (D - 2)]
def sgn(a, b):
    if b == 0: return (a > 0) - (a < 0)
    if a >= 0 and b >= 0: return 1
    if a <= 0 and b <= 0: return -1
    t = a * a - 3 * b * b
    return (1 if a > 0 else -1) * ((t > 0) - (t < 0))
PI = [[int(round(LAM * v * G)) for v in row] for row in X[3:]]       # integer numerators over G
m = len(PI)
t0 = time.time()
# exact admissibility
bad = 0
for p in PI:
    if F(sum(v * v for v in p), G * G) > R2: bad += 1
for p in PI:
    x = [F(v, G) for v in p]
    for k in range(3):
        a = sum(v * v for v in x) + R2 - 2 * sum(v * c[0] for v, c in zip(x, CTX[k])); b = -2 * sum(v * c[1] for v, c in zip(x, CTX[k]))
        if sgn(a - 1, b) > 0: bad += 1
A = np.array(PI, dtype=object)
E = [(0, 1), (0, 2), (1, 2)]
for k in range(3):
    for j, p in enumerate(PI):
        x = [F(v, G) for v in p]
        a = sum(v * v for v in x) + R2 - 2 * sum(v * c[0] for v, c in zip(x, CTX[k])); b = -2 * sum(v * c[1] for v, c in zip(x, CTX[k]))
        if sgn(a - T2, b) >= 0: E.append((k, 3 + j))
G2 = G * G; Tn, Td = T2.numerator, T2.denominator
for i in range(m):
    pi = PI[i]
    for j in range(i + 1, m):
        pj = PI[j]; s = 0
        for a_, b_ in zip(pi, pj): s += (a_ - b_) * (a_ - b_)
        if s > G2: bad += 1
        if s * Td >= Tn * G2: E.append((3 + i, 3 + j))
print(json.dumps({'N': n, 'admissible_violations': bad, 'far_edges': len(E), 'sec': round(time.time() - t0, 1)}), flush=True)
if bad: sys.exit(2)
v = lambda i, c: i * K + c + 1; sel = lambda i: n * K + i + 1
s = Cadical153()
for i in range(n): s.add_clause([-sel(i)] + [v(i, c) for c in range(K)])
for a, b in E:
    for c in range(K): s.add_clause([-v(a, c), -v(b, c)])
for c in range(3): s.add_clause([v(c, c)])
core = list(range(n)); assm = [sel(i) for i in core]
for it in range(ROUNDS):
    if s.solve(assumptions=assm): print('SAT: X is K-colourable at T2', T2); sys.exit(1)
    core = sorted(set(abs(l) - n * K - 1 for l in s.get_core()) | {0, 1, 2}); assm = [sel(i) for i in core]
    print(json.dumps({'core_round': it, 'core': len(core), 'sec': round(time.time() - t0, 1)}), flush=True)
s.delete()
idx = {o: q for q, o in enumerate(core)}; fk = [(idx[a], idx[b]) for a, b in E if a in idx and b in idx]
cnf = OUT + '.cnf'
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (len(core) * K, len(core) + len(fk) * K + 3))
    for i in range(len(core)): f.write(' '.join(str(v(i, c)) for c in range(K)) + ' 0\n')
    for a, b in fk:
        for c in range(K): f.write('-%d -%d 0\n' % (v(a, c), v(b, c)))
    for c in range(3): f.write('%d 0\n' % v(c, c))
rk = subprocess.run([KIS, '-q', cnf, OUT + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, OUT + '.drat'], capture_output=True, text=True).stdout
verdict = [l for l in dt.splitlines() if l.startswith('s ')]
cs = lambda ab: '%s+%s*sqrt3' % (ab[0], ab[1])
res = {'instance': 'three-contact endpoint R^%d, r = 1/3, contacts (0,sqrt3/3), (-1/2,-sqrt3/6), (1/2,-sqrt3/6)' % D, 'K': K, 'D': D,
       'T2': str(T2), 'T': float(T2) ** 0.5, 'N_all': n, 'N_core': len(core), 'far_edges_core': len(fk), 'kissat_rc': rk, 'drat_trim': verdict,
       'contacts': [[cs(c) for c in p] for p in CTX], 'points': [['%d/%d' % (vv, G) for vv in PI[i - 3]] for i in core if i >= 3]}
json.dump(res, open(OUT + '.json', 'w'))
print(json.dumps({k: v for k, v in res.items() if k not in ('contacts', 'points')}), flush=True)
