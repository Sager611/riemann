#!/usr/bin/env python3
"""efreew38.py (agent ub38): X-free Haar union bound on Omega' = Omega cap B(w_i, 1) for witness points w_i (numerical diameters).
Usage: efreew38.py MODE r NROT 'w1;w2;...' (each w = comma-separated 4 coordinates)"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, V5
from geo38 import reg_tet, short_vertex
from bodydiam38 import diam
mode, r, NROT, W = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
P = reg_tet(r) if mode == 'reg' else short_vertex(r)
Ws = [np.array([float(c) for c in w.split(',')]) for w in W.split(';') if w]
balls = [(np.zeros(4), r)] + [(p, 1.0) for p in P] + [(w, 1.0) for w in Ws]
X0 = np.vstack([P] + Ws); D = np.sqrt(((X0[:, None] - X0[None]) ** 2).sum(-1)); print('witness+contact max dist %.4f, min |w|^2 slack %.4f' % (D.max(), r - max((w ** 2).sum() for w in Ws)))
rng = np.random.default_rng(31); Qs = haar(NROT, rng)
cnt = np.zeros(NROT); dm = []
for q in range(NROT):
    A = V5 @ Qs[q].T
    for k in range(5):
        hs = [(A[j] - A[k], 0.0) for j in range(5) if j != k]
        d = diam(balls, hs, rng, ns=25, polish=4)[0]; dm.append(d)
        if d >= 1 - 1e-9: cnt[q] += 1
print('mode %s r %.4f witnesses %d: E_free(Omega cap witness balls) ~ %.3f, P(all cells < 1) %.3f, cell diam quantiles %s' % (
    mode, r, len(Ws), cnt.mean(), (cnt == 0).mean(), np.round(np.quantile(dm, [0.5, 0.9, 0.99]), 4)), flush=True)

