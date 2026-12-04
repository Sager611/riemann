#!/usr/bin/env python3
"""rows58: structure of a far-CEGAR set at the endpoint: for points, the contact-distance pattern (which contacts are >= t away),
W-sector, |w|, |b|; a K-colouring at t slightly above beta and its classes.  Usage: far_struct.py X.npy t K"""
import sys, json, numpy as np
from pysat.solvers import Cadical153
X = np.load(sys.argv[1]); t = float(sys.argv[2]); K = int(sys.argv[3]); n, D = X.shape
P = X[:3]; w = X[:, :2]; b = X[:, 2:]; nw = np.linalg.norm(w, axis=1); nb = np.linalg.norm(b, axis=1)
dc = np.sqrt(((X[:, None, :] - P[None]) ** 2).sum(-1))
far = dc >= t
pat = [''.join('1' if f else '0' for f in row) for row in far]
from collections import Counter
print(json.dumps({'N': n, 'far_from_contacts_pattern': dict(Counter(pat))}))
n2 = (X * X).sum(1); Dm = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * X @ X.T, 0)); iu = np.triu_indices(n, 1)
m = Dm[iu] >= t; E = list(zip(iu[0][m].tolist(), iu[1][m].tolist()))
s = Cadical153(); v = lambda i, c: i * K + c + 1
for i in range(n): s.add_clause([v(i, c) for c in range(K)])
for i, j in E:
    for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
for i in range(3): s.add_clause([v(i, i)])
if not s.solve(): print('UNSAT at', t); sys.exit(0)
mm = set(l for l in s.get_model() if l > 0); col = np.array([next(c for c in range(K) if v(i, c) in mm) for i in range(n)])
for k in range(K):
    idx = np.flatnonzero(col == k)
    pc = Counter(pat[i] for i in idx)
    print(json.dumps({'class': k, 'size': len(idx), 'patterns': dict(pc), 'nb_range': [round(float(nb[idx].min()), 3), round(float(nb[idx].max()), 3)],
                      'nw_range': [round(float(nw[idx].min()), 3), round(float(nw[idx].max()), 3)], 'diam': round(float(Dm[np.ix_(idx, idx)].max()), 4)}))
# radial distribution
print(json.dumps({'|x|^2 quantiles': np.round(np.quantile(n2, [0, 0.1, 0.5, 0.9, 1]), 4).tolist(), '|b| quantiles': np.round(np.quantile(nb, [0, 0.1, 0.5, 0.9, 1]), 3).tolist()}))
