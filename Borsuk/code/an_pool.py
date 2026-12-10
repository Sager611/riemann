#!/usr/bin/env python3
"""A_n barycentric pools around the regular unit simplex in R^n (node Q4/Q6, n = 8 lead from simplex_cells.py).
Points m in Z^(n+1) with sum m = d (barycentric lambda = m/d); simplex vertices d*e_i; squared distance |m - m'|^2 / (2 d^2)
(unit edge).  Pool = all m with |m - d e_i|^2 <= 2 d^2 for every i (compatible with the whole simplex) and every entry >= LO.
Whole-pool test: the graph of pairs at squared distance exactly 2 d^2 (diameter 1); if it is K-colourable (K = n + 1), no subset
of the pool (with diameter 1) is a counterexample.  Prints pool size, orbit types, edges, and the SAT result (kissat 600 s).
Usage: an_pool.py n d [LO] [SAVE.npy]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, itertools, json, subprocess, tempfile, os, numpy as np
n, d = int(sys.argv[1]), int(sys.argv[2]); LO = int(sys.argv[3]) if len(sys.argv) > 3 else -d
N = n + 1; K = n + 1; S2 = 2 * d * d
pats = []
def rec(prefix, remaining, slots, maxv):
    if slots == 0:
        if remaining == 0: pats.append(tuple(prefix))
        return
    lo = max(LO, remaining - maxv * (slots - 1)) if False else LO
    for v in range(min(maxv, remaining - LO * (slots - 1)), LO - 1, -1):
        if v * slots < remaining and v < maxv: pass
        rec(prefix + [v], remaining - v, slots - 1, v)
rec([], d, N, d)
good = []
for p in pats:
    q = sum(v * v for v in p)
    if q <= d * d + 2 * d * min(p): good.append(p)
pts = set()
for p in good:
    for perm in set(itertools.permutations(p)): pts.add(perm)
P = np.array(sorted(pts), dtype=np.int64)
print(json.dumps({'n': n, 'd': d, 'orbit_types': len(good), 'points': len(P)}), flush=True)
nr = (P * P).sum(1); G = P @ P.T; D = nr[:, None] + nr[None, :] - 2 * G
iu = np.triu_indices(len(P), 1); E = np.argwhere(np.triu(D == S2, 1))
print(json.dumps({'edges': int(len(E)), 'max_deg': int(np.bincount(E.ravel(), minlength=len(P)).max())}), flush=True)
if len(sys.argv) > 4: np.save(sys.argv[4], P.astype(float))
fd, fn = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
M = len(P)
with open(fn, 'w') as f:
    f.write('p cnf %d %d' % (M * K, M + len(E) * K) + chr(10))
    for v in range(M): f.write(' '.join(str(v * K + c + 1) for c in range(K)) + ' 0' + chr(10))
    for a, b in E.tolist():
        for c in range(K): f.write('-%d -%d 0' % (a * K + c + 1, b * K + c + 1) + chr(10))
r = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '250', '600', (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True); os.remove(fn)
print(json.dumps({'n': n, 'd': d, 'K': K, 'kissat_rc': r.returncode, 'result': {10: 'COLOURABLE', 20: 'NOT K-COLOURABLE (lenses needed)'}.get(r.returncode, 'TIME/ERR')}))
types = sorted(good, key=lambda p: sum(v*v for v in p))
print('orbit types (sorted by norm):', types[:40])
