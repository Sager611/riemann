#!/usr/bin/env python3
"""cex4: exact certificate that the BAND graph of a finite P in crux's shared instance is not 5-colourable.
Instance (crux/PAIR.md): R^2 = 1/3, contacts p1 = (sqrt3/3, 0, 0, 0), p2 = (-sqrt3/6, 1/2, 0, 0), p3 = (-sqrt3/6, -1/2, 0, 0)
(exact in Q(sqrt3)), body Omega_3^fr = B(0, R) cap_k B(p_k, 1) cap {|x3| <= 1/2, x4 <= 1/2} (FRAME=fr) or without the frame (FRAME=none).
Edges: pairs at exact distance in [sqrt(T2), 1].  Not 5-colourable => every cover of the body by 5 closed classes has a class
containing a pair at distance in [sqrt(T2), 1] (Lemma B fails for every eps >= 1 - sqrt(T2)).
Points: the CEGAR set (first 3 rows = contacts, floats), non-contacts rounded to 1e-12 and shrunk toward 0 until exactly inside.
Usage: band_cert.py S.npy T2 OUT FRAME [KISSAT DRATTRIM]   (T2 a fraction)"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess, numpy as np
from fractions import Fraction as Fr
from math import lcm
from pysat.solvers import Cadical153
S = np.load(sys.argv[1]); T2 = Fr(sys.argv[2]); out = sys.argv[3]; FRAME = sys.argv[4]
KIS = sys.argv[5] if len(sys.argv) > 5 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[6] if len(sys.argv) > 6 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
# Q(sqrt3) numbers as (a, b) = a + b sqrt3
def sgn(a, b):
    if b == 0: return (a > 0) - (a < 0)
    if a >= 0 and b >= 0: return 1
    if a <= 0 and b <= 0: return -1
    d = a * a - 3 * b * b
    return ((d > 0) - (d < 0)) * (1 if a > 0 else -1)
PC = [((Fr(0), Fr(1, 3)), (Fr(0), Fr(0)), (Fr(0), Fr(0)), (Fr(0), Fr(0))),
      ((Fr(0), Fr(-1, 6)), (Fr(1, 2), Fr(0)), (Fr(0), Fr(0)), (Fr(0), Fr(0))),
      ((Fr(0), Fr(-1, 6)), (Fr(-1, 2), Fr(0)), (Fr(0), Fr(0)), (Fr(0), Fr(0)))]
R2 = Fr(1, 3)
def d2c(x, k):                       # |x - p_k|^2 = |x|^2 - 2<x, p_k> + 1/3, returned as (a, b)
    a = sum(v * v for v in x) + R2 - 2 * sum(v * c[0] for v, c in zip(x, PC[k])); b = -2 * sum(v * c[1] for v, c in zip(x, PC[k])); return a, b
def inside(x):
    if sum(v * v for v in x) > R2: return False
    if FRAME == 'fr' and (abs(x[2]) > Fr(1, 2) or x[3] > Fr(1, 2)): return False
    return all(sgn(*(lambda ab: (ab[0] - 1, ab[1]))(d2c(x, k))) <= 0 for k in range(3))
Pf = np.array([[float(a) + float(b) * 3 ** 0.5 for a, b in p] for p in PC]); assert np.allclose(S[:3], Pf, atol=1e-12), 'contacts'
pts = []
for s in S[3:]:
    q = [Fr(round(v * 10 ** 12), 10 ** 12) for v in s]; f = Fr(1)
    while not inside([f * v for v in q]):
        f -= Fr(1, 10 ** 12); assert f > 1 - Fr(1, 10 ** 6)
    pts.append([f * v for v in q])
N = 3 + len(pts); Xf = np.vstack([Pf, np.array([[float(v) for v in p] for p in pts], float)])
n2 = (Xf * Xf).sum(1); D = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * Xf @ Xf.T, 0)); iu = np.triu_indices(N, 1); d = D[iu]; del D
cand = np.flatnonzero((d >= float(T2) ** 0.5 - 1e-7) & (d <= 1 + 1e-7)); E = []
def integral(p): dd = lcm(*[v.denominator for v in p]); return [int(v * dd) for v in p], dd
PI = [integral(p) for p in pts]
for c in cand.tolist():
    i, j = int(iu[0][c]), int(iu[1][c])
    if i < 3 and j < 3: E.append((i, j)); continue                  # contact pairs: exactly 1
    if i < 3:
        a, b = d2c(pts[j - 3], i)
        if sgn(a - T2, b) >= 0 and sgn(a - 1, b) <= 0: E.append((i, j))
        continue
    (U, du), (V, dv) = PI[i - 3], PI[j - 3]; num = sum((x * dv - y * du) ** 2 for x, y in zip(U, V)); den = (du * dv) ** 2
    if num * T2.denominator >= T2.numerator * den and num <= den: E.append((i, j))
print(json.dumps({'N': N, 'band_candidates': len(cand), 'exact_band_edges': len(E)}), flush=True)
K = 5; v = lambda i, c: i * K + c + 1; sel = lambda i: N * K + i + 1
s = Cadical153()
for i in range(N): s.add_clause([-sel(i)] + [v(i, c) for c in range(K)])
for a, b in E:
    for c in range(K): s.add_clause([-v(a, c), -v(b, c)])
assm = [sel(i) for i in range(N)]
for it in range(3):
    if s.solve(assumptions=assm): print('SAT: band graph 5-colourable at T2', T2); sys.exit(1)
    core = sorted(set(abs(l) - N * K - 1 for l in s.get_core())); assm = [sel(i) for i in core]; print('core size', len(core), flush=True)
s.delete(); idx = {o: n for n, o in enumerate(core)}; fk = [(idx[a], idx[b]) for a, b in E if a in idx and b in idx]
cnf = out + '.cnf'
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (len(core) * K, len(core) + len(fk) * K))
    for i in range(len(core)): f.write(' '.join(str(v(i, c)) for c in range(K)) + ' 0\n')
    for a, b in fk:
        for c in range(K): f.write('-%d -%d 0\n' % (v(a, c), v(b, c)))
rk = subprocess.run([KIS, '-q', cnf, out + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, out + '.drat'], capture_output=True, text=True).stdout
verdict = [l for l in dt.splitlines() if l.startswith('s ')]
cs = lambda ab: '%s+%s*sqrt3' % (ab[0], ab[1])
res = {'instance': 'crux PAIR.md (Q(sqrt3) contacts, R^2 = 1/3)', 'frame': FRAME, 'T2': str(T2), 'T': float(T2) ** 0.5, 'band': '[sqrt(T2), 1]',
       'N_all': N, 'N_core': len(core), 'band_edges_core': len(fk), 'kissat_rc': rk, 'drat_trim': verdict,
       'contacts': [[cs(c) for c in p] for p in PC], 'core_contacts': [i for i in core if i < 3],
       'points': [[str(x) for x in pts[i - 3]] for i in core if i >= 3]}
json.dump(res, open(out + '.json', 'w'))
print(json.dumps({k: v for k, v in res.items() if k not in ('contacts', 'points')}))
