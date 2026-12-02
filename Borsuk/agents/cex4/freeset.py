#!/usr/bin/env python3
"""Free set of a spherical X (unit vectors after normalising, diametral angle theta = max angle):
F = {u in S^3 : <u, x> >= t for all x}, t = cos theta.  Theorem V (sph): if max_u min_x <u,x> > t, 5 colours.
Here: multistart maximisation of min_x <u,x>; report the maximum value vs t and the distinct maximisers (not in X),
with their active sets (points at angle theta).  Usage: freeset.py FILE.npy NSTART SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
X = np.load(sys.argv[1]); NS, seed = int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
X = X - 0  # assume centred at the circumcentre (ssd sets are on the unit sphere)
nr = np.linalg.norm(X, axis=1); print('radius spread', nr.min(), nr.max())
U = X / nr[:, None]; G = U @ U.T; t = G.min(); print('t = cos theta =', t, 'theta =', np.degrees(np.arccos(t)))
best = []
for s in range(NS):
    u0 = rng.normal(size=4); u0 /= np.linalg.norm(u0)
    res = minimize(lambda z: -z[4], np.r_[u0, (U @ u0).min()], method='SLSQP',
                   constraints=[{'type': 'ineq', 'fun': lambda z: U @ z[:4] - z[4]}, {'type': 'eq', 'fun': lambda z: z[:4] @ z[:4] - 1}],
                   options={'maxiter': 500, 'ftol': 1e-14})
    u = res.x[:4] / np.linalg.norm(res.x[:4]); val = (U @ u).min()
    best.append((val, u))
vals = np.array([b[0] for b in best]); print('max of min<u,x>:', vals.max(), ' minus t:', vals.max() - t)
cands = [u for v, u in best if v > t - 1e-9]
distinct = []
for u in cands:
    if min((np.linalg.norm(u - w) for w in distinct), default=9) > 1e-5: distinct.append(u)
for u in distinct:
    act = np.flatnonzero(np.abs(U @ u - t) < 1e-7); inX = np.min(np.linalg.norm(U - u, axis=1)) < 1e-6
    print(json.dumps({'in_X': bool(inX), 'active': act.tolist(), 'val_minus_t': float((U @ u).min() - t)}))
