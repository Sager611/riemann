#!/usr/bin/env python3
"""cex4: can all 12 TRI2 quarter pairs (j, j') of ONE labelling (p = contact 0, q = contact 1) be blocked at ONE rotation
(quarters [0,90), [90,180), ... )?  Points y_jj' in N(p) with b-angle in Q_j, z_jj' in N(q) in Q_j', y_jj' ~ z_jj'; all
pairs <= 1.  Maximise the angular margin.  Usage: block12.py STARTS SEED [NUMIN] [SUBSET]  (SUBSET: e.g. 01,12,23,30 = only these)"""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed = int(sys.argv[1]), int(sys.argv[2]); NUMIN = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-3
pairs = [(j, jj) for j in range(4) for jj in range(4) if j != jj]
if len(sys.argv) > 4: pairs = [(int(s[0]), int(s[1])) for s in sys.argv[4].split(',')]
rng = np.random.default_rng(seed)
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
def coords(k, t, d, ph):
    i, j = [m for m in range(3) if m != k]
    mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
    bb = np.sqrt(max(nu2, 0) / 2); return np.r_[mu @ P2, bb * np.cos(ph), bb * np.sin(ph)], nu2
M = len(pairs)
def unpack(v):
    V = v[:-1].reshape(2 * M, 3); out = []
    for e, (j, jj) in enumerate(pairs):
        out.append(coords(0, *V[2 * e])); out.append(coords(1, *V[2 * e + 1]))
    return V, out
def eqs(v):
    V, Q = unpack(v); return np.array([((Q[2 * e][0] - Q[2 * e + 1][0]) ** 2).sum() - 1 for e in range(M)])
def ineqs(v):
    V, Q = unpack(v); mg = v[-1]; X = np.array([q[0] for q in Q]); out = [q[1] - NUMIN for q in Q]
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); iu = np.triu_indices(len(X), 1); out += list(1 + 1e-12 - D2[iu])
    for e, (j, jj) in enumerate(pairs):
        for idx, qq in ((2 * e, j), (2 * e + 1, jj)):
            ph = np.degrees(V[idx][2]); out += [ph - 90 * qq - mg, 90 * qq + 90 - ph - mg]
    return np.array(out)
best = (-99, None)
for s in range(NS):
    v0 = []
    for e, (j, jj) in enumerate(pairs):
        for qq in (j, jj): v0 += [rng.uniform(0, 1), rng.choice([0.0, rng.uniform(0, 0.05), rng.uniform(0, 0.2)]), np.radians(rng.uniform(90 * qq + 5, 90 * qq + 85))]
    v0 = np.array(v0 + [0.0]); bnds = [(0, 1), (0, 0.3), (None, None)] * (2 * M) + [(None, 45)]
    res = minimize(lambda v: -v[-1], v0, method='SLSQP', bounds=bnds, constraints=[{'type': 'eq', 'fun': eqs}, {'type': 'ineq', 'fun': ineqs}], options={'maxiter': 600, 'ftol': 1e-12})
    ok = np.abs(eqs(res.x)).max() < 1e-9 and ineqs(res.x).min() > -1e-9
    if ok and res.x[-1] > best[0]: best = (float(res.x[-1]), res.x.copy())
print(json.dumps({'pairs': ['%d%d' % p for p in pairs], 'numin': NUMIN, 'starts': NS, 'best_margin': None if best[1] is None else round(best[0], 3)}))
if best[1] is not None: np.save('Borsuk/agents/cex4/out/block12_best_%s.npy' % '_'.join('%d%d' % p for p in pairs), best[1])
