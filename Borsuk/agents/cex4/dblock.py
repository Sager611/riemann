#!/usr/bin/env python3
"""cex4: can one quarter boundary (angle 0) be blocked from both sides for TRI2 (labelling p = contact 0, q = contact 1)?
Find y1, y2 in N(p), z1, z2 in N(q) with edges y1~z1 (phi_y1 in (0,90), phi_z1 in (90,180)) and y2~z2 (phi_y2 in (-90,0),
phi_z2 in (180,270)), all other pairs <= 1.  Maximise the minimal angular margin m.  Usage: dblock.py STARTS SEED [DMAX]"""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed = int(sys.argv[1]), int(sys.argv[2]); DMAX = float(sys.argv[3]) if len(sys.argv) > 3 else 0.33
NUMIN = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-9      # minimal |nu|^2 (non-degenerate b-direction)
rng = np.random.default_rng(seed)
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
def coords(k, t, d, ph):
    i, j = [m for m in range(3) if m != k]
    mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
    bb = np.sqrt(max(nu2, 0) / 2); return np.r_[mu @ P2, bb * np.cos(ph), bb * np.sin(ph)], nu2
K = [0, 0, 1, 1]                                   # y1, y2 in N(p=0); z1, z2 in N(q=1)
W = [(0, 90), (-90, 0), (90, 180), (180, 270)]       # angle windows (deg) for y1, y2, z1, z2
def pts(v): return [coords(K[i], v[3 * i], v[3 * i + 1], v[3 * i + 2]) for i in range(4)]
def eqs(v):
    Q = pts(v); return np.array([((Q[0][0] - Q[2][0]) ** 2).sum() - 1, ((Q[1][0] - Q[3][0]) ** 2).sum() - 1])
def ineqs(v):
    Q = pts(v); m = v[-1]; out = [Q[i][1] - NUMIN for i in range(4)]
    for (a, b) in ((0, 3), (1, 2), (0, 1), (2, 3)): out.append(1 - ((Q[a][0] - Q[b][0]) ** 2).sum())
    for i in range(4):
        ph = np.degrees(v[3 * i + 2]); out += [ph - W[i][0] - m, W[i][1] - ph - m]
    return np.array(out)
best = (-1, None)
for s in range(NS):
    v0 = []
    for i in range(4): v0 += [rng.uniform(0, 1), rng.uniform(0, DMAX) * rng.choice([0, 0.1, 1]), np.radians(rng.uniform(*W[i]))]
    v0 = np.array(v0 + [0.0])
    bnds = [(0, 1), (0, DMAX), (None, None)] * 4 + [(None, None)]
    res = minimize(lambda v: -v[-1], v0, method='SLSQP', bounds=bnds, constraints=[{'type': 'eq', 'fun': eqs}, {'type': 'ineq', 'fun': ineqs}], options={'maxiter': 500, 'ftol': 1e-12})
    if np.abs(eqs(res.x)).max() < 1e-9 and ineqs(res.x).min() > -1e-9 and res.x[-1] > best[0]: best = (res.x[-1], res.x.copy())
print(json.dumps({'numin': NUMIN, 'starts': NS, 'best_margin_deg': None if best[1] is None else round(float(best[0]), 4),
                  'params': None if best[1] is None else np.round(best[1][:-1], 4).tolist()}))
