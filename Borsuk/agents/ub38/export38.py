#!/usr/bin/env python3
"""export38.py (agent ub38): write a polar-star set (.npy from onesided38b: x1..x4, owner) as JSON for crux3's measureE.py
(points_float, contacts first) and check admissibility in floats (diameter, contacts on the sphere, weights).
Usage: export38.py IN.npy r OUT.json"""
import sys, json, numpy as np
Z = np.load(sys.argv[1]); r = float(sys.argv[2]); X = Z[:, :4]; own = Z[:, 4].astype(int); nc = int((own < 0).sum())
D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0))
P = X[:nc]; lam = np.linalg.lstsq(np.vstack([P.T, np.ones(nc)]), np.r_[np.zeros(4), 1], rcond=None)[0]
print('points %d contacts %d max dist %.15f max |x|^2 - r %.2e contact |p|^2 - r %.2e weights %s' % (len(X), nc, D.max(), ((X ** 2).sum(1) - r).max(),
      np.abs((P ** 2).sum(1) - r).max(), np.round(lam, 4)))
near = np.sum(np.triu(np.abs(D - 1) <= 1e-9, 1)); print('pairs within 1e-9 of 1: %d (hub-partner pairs %d)' % (near, int((own >= 0).sum())))
json.dump({'config': 'polar stars (ub38 onesided38b)', 'R2': str(r), 'points_float': X.tolist(), 'contacts': P.tolist()}, open(sys.argv[3], 'w'))

