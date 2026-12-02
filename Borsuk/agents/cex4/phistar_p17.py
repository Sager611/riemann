#!/usr/bin/env python3
"""cex4: phi*_4 of induced subgraphs of Paley(17) (max over maps to S^3 of the minimum edge angle; SLSQP multistart).
Usage: phistar_p17.py SUBSET(all|nbhd|nbhd+k) STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
QR = {1, 2, 4, 8, 9, 13, 15, 16}
which, NS, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
if which == 'all': Vs = list(range(17))
elif which == 'nbhd': Vs = [0] + sorted(QR)
elif which.startswith('nbhd+'): Vs = [0] + sorted(QR) + sorted(set(range(1, 17)) - QR)[:int(which[5:])]
elif which == 'open': Vs = sorted(QR)
E = [(i, j) for i in range(len(Vs)) for j in range(i + 1, len(Vs)) if (Vs[i] - Vs[j]) % 17 in QR]; Ei = np.array(E); N = len(Vs); d = 4
def ce(z): V = z[:-1].reshape(N, d); return z[-1] - (V[Ei[:, 0]] * V[Ei[:, 1]]).sum(1)
def cn(z): V = z[:-1].reshape(N, d); return (V * V).sum(1) - 1
best = 9
for s in range(NS):
    V0 = rng.normal(size=(N, d)); V0 /= np.linalg.norm(V0, axis=1)[:, None]
    z0 = np.r_[V0.ravel(), (V0[Ei[:, 0]] * V0[Ei[:, 1]]).sum(1).max()]
    res = minimize(lambda z: z[-1], z0, jac=lambda z: np.r_[np.zeros(N * d), 1.0], method='SLSQP',
                   constraints=[{'type': 'ineq', 'fun': ce}, {'type': 'eq', 'fun': cn}], options={'maxiter': 3000, 'ftol': 1e-13})
    V = res.x[:-1].reshape(N, d); V /= np.linalg.norm(V, axis=1)[:, None]; t = (V[Ei[:, 0]] * V[Ei[:, 1]]).sum(1).max()
    best = min(best, t)
print(json.dumps({'subgraph': which, 'N': N, 'E': len(E), 'starts': NS, 'best_max_edge_cos': round(float(best), 5), 'phi4_lower': round(float(np.degrees(np.arccos(best))), 3)}))
