#!/usr/bin/env python3
"""cex4: can the CANONICAL TRI2 choice be blocked at one rotation?  p = contact 0 with quarter Q0 = [0, 90) (the gap of its
shallow shadow: only DEEP neighbours of p, E >= sqrt2, lie in Q0).  Need edges from deep y in N(p) cap Q0 to z_j in N(q) cap Q_j
and to x_j in N(r) cap Q_j for every j = 1, 2, 3 (q = contact 1, r = contact 2); all pairs <= 1.  Maximise the angular margin.
NY = number of deep points (edges assigned round robin).  Usage: canon_block.py STARTS SEED NY [QONLY]  (QONLY: only q's three)"""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed, NY = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); QONLY = len(sys.argv) > 4
rng = np.random.default_rng(seed)
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
def coords(k, t, d, ph):
    i, j = [m for m in range(3) if m != k]
    mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
    bb = np.sqrt(max(nu2, 0) / 2); A = mu + d
    return np.r_[mu @ P2, bb * np.cos(ph), bb * np.sin(ph)], nu2, A
targets = [(1, j) for j in (1, 2, 3)] + ([] if QONLY else [(2, j) for j in (1, 2, 3)])
# points: NY deep y's (contact 0, quarter 0), then one point per target
K = [0] * NY + [c for c, j in targets]; Q = [0] * NY + [j for c, j in targets]; npt = len(K)
edges = [((0 if c == 1 else NY - 1) if NY <= 2 else e % NY, NY + e) for e, (c, j) in enumerate(targets)]
def unpack(v):
    V = v[:-1].reshape(npt, 3); return V, [coords(K[i], *V[i]) for i in range(npt)]
def eqs(v):
    V, C = unpack(v); return np.array([((C[a][0] - C[b][0]) ** 2).sum() - 1 for a, b in edges])
def ineqs(v):
    V, C = unpack(v); mg = v[-1]; X = np.array([c[0] for c in C]); out = [c[1] - 1e-8 for c in C]
    for i in range(NY):                                     # deep: E = A^q A^r / |b|^2 >= sqrt2  <=>  A^q A^r - sqrt2 |b|^2 >= 0
        A = C[i][2]; b2 = C[i][1] / 2; out.append(A[1] * A[2] - np.sqrt(2) * b2)
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); iu = np.triu_indices(npt, 1); out += list(1 + 1e-12 - D2[iu])
    for i in range(npt):
        ph = np.degrees(V[i][2]); out += [ph - 90 * Q[i] - mg, 90 * Q[i] + 90 - ph - mg]
    return np.array(out)
best = (-99, None)
for s in range(NS):
    v0 = []
    for i in range(npt):
        d0 = rng.uniform(0, 0.15) if i < NY else rng.choice([0.0, rng.uniform(0, 0.05), rng.uniform(0, 0.2)])
        v0 += [rng.uniform(0.02, 0.98), d0, np.radians(rng.uniform(90 * Q[i] + 5, 90 * Q[i] + 85))]
    v0 = np.array(v0 + [0.0]); bnds = [(0, 1), (0, 0.33), (None, None)] * npt + [(None, 45)]
    res = minimize(lambda v: -v[-1], v0, method='SLSQP', bounds=bnds, constraints=[{'type': 'eq', 'fun': eqs}, {'type': 'ineq', 'fun': ineqs}], options={'maxiter': 800, 'ftol': 1e-12})
    if np.abs(eqs(res.x)).max() < 1e-9 and ineqs(res.x).min() > -1e-9 and res.x[-1] > best[0]: best = (float(res.x[-1]), res.x.copy())
out = {'NY': NY, 'targets': len(targets), 'starts': NS, 'best_margin': None if best[1] is None else round(best[0], 3)}
if best[1] is not None:
    V, C = unpack(best[1]); out['deep'] = [[round(float(x), 4) for x in V[i]] + [round(float(C[i][2][1] * C[i][2][2] / (C[i][1] / 2)), 2)] for i in range(NY)]
print(json.dumps(out))
