#!/usr/bin/env python3
"""rows58: EXACT certificate that the BAND graph of a finite P in the n-dim three-contact endpoint body is not K-colourable.
Body (r = 1/3): contacts p1 = (sqrt3/3, 0, 0..), p2 = (-sqrt3/6, 1/2, 0..), p3 = (-sqrt3/6, -1/2, 0..) (exact in Q(sqrt3)),
Omega_3 = B(0, sqrt(1/3)) cap_k B(p_k, 1), intersected with the frame:
  F : x_j <= 1/2 for all Pi coordinates j = 3..D (one-sided)
  F2: |x_j| <= 1/2 for j = 3..D-1 and x_D <= 1/2
  none: no frame.
Edges: pairs (incl. contacts) at exact squared distance in [T2, 1]. Not K-colourable => every cover of the body by K classes has
a class containing a pair at distance in [sqrt(T2), 1]: no contacts-only rule (on this body) has margin < sqrt(T2).
Points: non-contacts rounded to the grid 1e-12 and shrunk toward 0 until exactly inside (exact rational checks).
Usage: band_cert5.py S.npy T2 OUT FRAME K [KISSAT DRATTRIM]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess, numpy as np
from fractions import Fraction as Fr
from math import lcm
from pysat.solvers import Cadical153
S = np.load(sys.argv[1]); T2 = Fr(sys.argv[2]); out = sys.argv[3]; FRAME = sys.argv[4]; K = int(sys.argv[5])
KIS = sys.argv[6] if len(sys.argv) > 6 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[7] if len(sys.argv) > 7 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
D = S.shape[1]
def sgn(a, b):
    if b == 0: return (a > 0) - (a < 0)
    if a >= 0 and b >= 0: return 1
    if a <= 0 and b <= 0: return -1
    d = a * a - 3 * b * b
    return ((d > 0) - (d < 0)) * (1 if a > 0 else -1)
Z = (Fr(0), Fr(0))
PC = [[(Fr(0), Fr(1, 3)), Z] + [Z] * (D - 2), [(Fr(0), Fr(-1, 6)), (Fr(1, 2), Fr(0))] + [Z] * (D - 2),
      [(Fr(0), Fr(-1, 6)), (Fr(-1, 2), Fr(0))] + [Z] * (D - 2)]
R2 = Fr(1, 3)
def d2c(x, k):
    a = sum(v * v for v in x) + R2 - 2 * sum(v * c[0] for v, c in zip(x, PC[k])); b = -2 * sum(v * c[1] for v, c in zip(x, PC[k])); return a, b
def in_frame(x):
    if FRAME == 'F': return all(x[j] <= Fr(1, 2) for j in range(2, D))
    if FRAME == 'F2': return all(abs(x[j]) <= Fr(1, 2) for j in range(2, D - 1)) and x[D - 1] <= Fr(1, 2)
    return True
def inside(x):
    if sum(v * v for v in x) > R2: return False
    if not in_frame(x): return False
    return all(sgn(d2c(x, k)[0] - 1, d2c(x, k)[1]) <= 0 for k in range(3))
Pf = np.array([[float(a) + float(b) * 3 ** 0.5 for a, b in p] for p in PC]); assert np.allclose(S[:3], Pf, atol=1e-12), 'contacts'
pts = []
for s in S[3:]:
    q = [Fr(round(v * 10 ** 12), 10 ** 12) for v in s]; f = Fr(1)
    while not inside([f * v for v in q]):
        f -= Fr(1, 10 ** 12); assert f > 1 - Fr(1, 10 ** 6)
    pts.append([f * v for v in q])
N = 3 + len(pts); Xf = np.vstack([Pf, np.array([[float(v) for v in p] for p in pts], float)])
n2 = (Xf * Xf).sum(1); Dm = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * Xf @ Xf.T, 0)); iu = np.triu_indices(N, 1); d = Dm[iu]; del Dm
cand = np.flatnonzero((d >= float(T2) ** 0.5 - 1e-7) & (d <= 1 + 1e-7)); E = []
def integral(p): dd = lcm(*[v.denominator for v in p]); return [int(v * dd) for v in p], dd
PI = [integral(p) for p in pts]
for c in cand.tolist():
    i, j = int(iu[0][c]), int(iu[1][c])
    if i < 3 and j < 3: E.append((i, j)); continue
    if i < 3:
        a, b = d2c(pts[j - 3], i)
        if sgn(a - T2, b) >= 0 and sgn(a - 1, b) <= 0: E.append((i, j))
        continue
    (U, du), (V, dv) = PI[i - 3], PI[j - 3]; num = sum((x * dv - y * du) ** 2 for x, y in zip(U, V)); den = (du * dv) ** 2
    if num * T2.denominator >= T2.numerator * den and num <= den: E.append((i, j))
print(json.dumps({'N': N, 'D': D, 'K': K, 'frame': FRAME, 'band_candidates': len(cand), 'exact_band_edges': len(E)}), flush=True)
v = lambda i, c: i * K + c + 1
core = list(range(N)); idx = {o: n for n, o in enumerate(core)}; fk = [(idx[a], idx[b]) for a, b in E]
# symmetry breaking: a clique containing the contacts (greedy), its vertices get colours 0, 1, 2, ... (valid: colour permutation)
adj = [set() for _ in range(N)]
for a, b in fk: adj[a].add(b); adj[b].add(a)
clique = [0, 1, 2]
assert all(b in adj[a] for a in clique for b in clique if a != b), 'contacts not a band triangle'
cands = sorted(set(range(N)) - set(clique), key=lambda u: -len(adj[u]))
for u in cands:
    if len(clique) >= K: break
    if all(u in adj[w] for w in clique): clique.append(u)
print(json.dumps({'symmetry_clique': clique}), flush=True)
cnf = out + '.cnf'
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (N * K, N + len(fk) * K + len(clique)))
    for i in range(N): f.write(' '.join(str(v(i, c)) for c in range(K)) + ' 0\n')
    for a, b in fk:
        for c in range(K): f.write('-%d -%d 0\n' % (v(a, c), v(b, c)))
    for c, u in enumerate(clique): f.write('%d 0\n' % v(u, c))
rk = subprocess.run([KIS, '-q', cnf, out + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, out + '.drat'], capture_output=True, text=True).stdout
verdict = [l for l in dt.splitlines() if l.startswith('s ')]
cs = lambda ab: '%s+%s*sqrt3' % (ab[0], ab[1])
if rk == 10: print('SAT (kissat): band graph K-colourable'); sys.exit(1)
res = {'instance': 'three-contact endpoint, R^2 = 1/3, contacts in Q(sqrt3)', 'D': D, 'K': K, 'frame': FRAME, 'T2': str(T2), 'T': float(T2) ** 0.5,
       'band': '[sqrt(T2), 1]', 'N_all': N, 'N_core': len(core), 'band_edges_core': len(fk), 'symmetry_clique': clique, 'kissat_rc': rk, 'drat_trim': verdict,
       'contacts': [[cs(c) for c in p] for p in PC], 'core_contacts': [i for i in core if i < 3],
       'points': [[str(x) for x in pts[i - 3]] for i in core if i >= 3]}
json.dump(res, open(out + '.json', 'w'))
print(json.dumps({k: v for k, v in res.items() if k not in ('contacts', 'points')}))
