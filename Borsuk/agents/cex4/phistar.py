#!/usr/bin/env python3
"""phi*_d(H): max over maps V(H) -> S^{d-1} of the minimum angle over edges (rank-d vector colouring).
Any diameter-1 realisation of H in R^d with squared circumradius r has phi*_d(H) >= arccos(1 - 1/(2r)) (B6 vectors are
unit vectors in R^d).  So phi*_4(H) < 107.58 deg excludes H from r <= 0.384, < 109.47 from r <= 3/8, < 120 from r <= 1/3.
SLSQP: minimise t s.t. <v_x, v_y> <= t on E, |v_x|^2 = 1; multistart.  Usage: phistar.py GRAPH d STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/cex4')
from gfam import build
spec, d, NS, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
N, E = build(spec); E = sorted(set(tuple(sorted(e)) for e in E)); Ei = np.array(E)
rng = np.random.default_rng(seed)
def cons_e(z):
    V = z[:-1].reshape(N, d); return z[-1] - (V[Ei[:, 0]] * V[Ei[:, 1]]).sum(1)
def jac_e(z):
    V = z[:-1].reshape(N, d); J = np.zeros((len(E), N * d + 1))
    for k, (a, b) in enumerate(E):
        J[k, a * d:(a + 1) * d] = -V[b]; J[k, b * d:(b + 1) * d] = -V[a]
    J[:, -1] = 1; return J
def cons_n(z):
    V = z[:-1].reshape(N, d); return (V * V).sum(1) - 1
def jac_n(z):
    V = z[:-1].reshape(N, d); J = np.zeros((N, N * d + 1))
    for i in range(N): J[i, i * d:(i + 1) * d] = 2 * V[i]
    return J
best = (9, None)
for s in range(NS):
    V0 = rng.normal(size=(N, d)); V0 /= np.linalg.norm(V0, axis=1)[:, None]
    z0 = np.r_[V0.ravel(), (V0[Ei[:, 0]] * V0[Ei[:, 1]]).sum(1).max()]
    res = minimize(lambda z: z[-1], z0, jac=lambda z: np.r_[np.zeros(N * d), 1.0], method='SLSQP',
                   constraints=[{'type': 'ineq', 'fun': cons_e, 'jac': jac_e}, {'type': 'eq', 'fun': cons_n, 'jac': jac_n}],
                   options={'maxiter': 2000, 'ftol': 1e-13})
    V = res.x[:-1].reshape(N, d); V /= np.linalg.norm(V, axis=1)[:, None]
    t = (V[Ei[:, 0]] * V[Ei[:, 1]]).sum(1).max()
    if t < best[0]: best = (t, V)
t = best[0]; phi = np.degrees(np.arccos(np.clip(t, -1, 1))); rmin = 1 / (2 * (1 - t)) if t < 0 else None
print(json.dumps({'graph': spec, 'N': N, 'E': len(E), 'd': d, 'starts': NS, 'phi_star_deg': round(float(phi), 4), 'chi_v_d': round(float(1 - 1 / t), 4) if t < 0 else None, 'r_min': round(rmin, 5) if rmin else None}))
np.save('Borsuk/agents/cex4/out/phi_%s_d%d.npy' % (''.join(ch if ch.isalnum() else '_' for ch in spec)[:40], d), best[1])
