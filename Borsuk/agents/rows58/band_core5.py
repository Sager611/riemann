#!/usr/bin/env python3
"""rows58: minimal UNSAT core of a band set (band [t, 1] edges, K colours) and a description of its points in the
W + Pi frame (W = x1x2 plane of the contacts, Pi = remaining coordinates).  Usage: band_core5.py S.npy t K OUT.npy"""
import sys, json, numpy as np
from pysat.solvers import Cadical153
S = np.load(sys.argv[1]); t = float(sys.argv[2]); K = int(sys.argv[3]); HI = 1 - 1e-9
N, D = S.shape
n2 = (S * S).sum(1); Dm = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * S @ S.T, 0)); iu = np.triu_indices(N, 1); d = Dm[iu]
band = ((d >= t) & (d <= HI)) | ((np.abs(d - 1) <= 1e-9) & (iu[0] < 3) & (iu[1] < 3))
U, V = iu[0][band], iu[1][band]; v = lambda i, c: i * K + c + 1; sel = lambda i: N * K + i + 1
s = Cadical153()
for i in range(N): s.add_clause([-sel(i)] + [v(i, c) for c in range(K)])
for a, b in zip(U.tolist(), V.tolist()):
    for c in range(K): s.add_clause([-v(a, c), -v(b, c)])
assm = [sel(i) for i in range(N)]
core = list(range(N))
for it in range(8):
    if s.solve(assumptions=assm): print('SAT'); sys.exit(0)
    core = sorted(set(abs(l) - N * K - 1 for l in s.get_core())); assm = [sel(i) for i in core]
cur = list(core)
import time
t0 = time.time()
if len(sys.argv) > 5:
    for i in list(cur):
        if time.time() - t0 > float(sys.argv[5]): break
        trial = [j for j in cur if j != i]
        s2 = Cadical153(bootstrap_with=[])
        if not s.solve_limited(assumptions=[sel(j) for j in trial]) if False else not s.solve(assumptions=[sel(j) for j in trial]): cur = trial
np.save(sys.argv[4], np.array(cur))
C = S[cur]; w = C[:, :2]; b = C[:, 2:]
P = S[:3]
sub = np.isin(U, cur) & np.isin(V, cur)
print(json.dumps({'N': N, 'core': len(core), 'minimal_core': len(cur), 'edges_in_core': int(sub.sum()), 'contacts_in_core': [i for i in cur if i < 3],
                  'on_sphere': int((np.abs(n2[cur] - 1 / 3) < 1e-6).sum())}))
ang0 = np.degrees(np.arctan2(P[0, 1], P[0, 0]))
for i, j in enumerate(cur):
    dc = np.sqrt(((P - S[j]) ** 2).sum(1))
    bn = np.linalg.norm(b[i])
    print('%4d |w| %.3f wang %6.1f |b| %.3f bdir %s |x|^2 %.4f dcont %s deg %d' % (j, np.linalg.norm(w[i]), (np.degrees(np.arctan2(w[i, 1], w[i, 0])) - ang0) % 360, bn,
          np.round(b[i] / max(bn, 1e-12), 2).tolist(), n2[j], np.round(dc, 3).tolist(), int(((U == j) & np.isin(V, cur)).sum() + ((V == j) & np.isin(U, cur)).sum())))
