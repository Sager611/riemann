"""Spherical contact cells (brief idea 1): P = 5 points of S^3 with pairwise <p_i,p_j> >= t and 0 in int conv P
(barycentric weights lam >= LMIN).  Cell C_i = {x in S^3 : <x,p_i> >= <x,p_j> all j}, Omega_P = {x : <x,p_j> >= t all j}.
Adversary: maximise the angle between x, y in C_1 cap Omega_P jointly over (P, x, y) (multistart SLSQP).  If the
maximum is < theta, every finite X of diametral angle theta containing such a P splits by the 5 cells.
Usage: sphcells.py THETA NSTART SEED LMIN"""
import sys, json, numpy as np
from scipy.optimize import minimize
th, NS, seed, LMIN = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
t = np.cos(np.radians(th)); rng = np.random.default_rng(seed)
E = np.eye(5) - 1/5; U, s_, Vt = np.linalg.svd(E); B0 = U[:, :4] * s_[:4]; B0 /= np.linalg.norm(B0, axis=1)[:, None]
iu = np.triu_indices(5, 1)
def unpack(z): return z[:20].reshape(5, 4), z[20:25], z[25:29], z[29:33]
cons = [
 {'type': 'eq', 'fun': lambda z: np.sum(unpack(z)[0] ** 2, 1) - 1},
 {'type': 'eq', 'fun': lambda z: unpack(z)[1] @ unpack(z)[0]},
 {'type': 'eq', 'fun': lambda z: np.sum(unpack(z)[1]) - 1},
 {'type': 'ineq', 'fun': lambda z: unpack(z)[1] - LMIN},
 {'type': 'ineq', 'fun': lambda z: (unpack(z)[0] @ unpack(z)[0].T)[iu] - t},
 {'type': 'eq', 'fun': lambda z: np.array([unpack(z)[2] @ unpack(z)[2] - 1, unpack(z)[3] @ unpack(z)[3] - 1])},
 {'type': 'ineq', 'fun': lambda z: np.r_[unpack(z)[0] @ unpack(z)[2] - t, unpack(z)[0] @ unpack(z)[3] - t]},
 {'type': 'ineq', 'fun': lambda z: np.r_[(unpack(z)[0][0] - unpack(z)[0][1:]) @ unpack(z)[2], (unpack(z)[0][0] - unpack(z)[0][1:]) @ unpack(z)[3]]},
]
best = (-2, None)
for st in range(NS):
    Q, _r = np.linalg.qr(rng.normal(size=(4, 4))); P = B0 @ Q.T + rng.uniform(0, 0.6) * rng.normal(size=(5, 4)); P /= np.linalg.norm(P, axis=1)[:, None]
    lam = np.full(5, 0.2); x = P[0] + 0.5 * rng.normal(size=4); y = P[0] + 0.5 * rng.normal(size=4)
    x /= np.linalg.norm(x); y /= np.linalg.norm(y)
    z0 = np.r_[P.ravel(), lam, x, y]
    res = minimize(lambda z: unpack(z)[2] @ unpack(z)[3], z0, constraints=cons, method='SLSQP', options={'maxiter': 2000, 'ftol': 1e-14})
    z = res.x; viol = max(max(np.max(np.abs(c['fun'](z))) if c['type'] == 'eq' else max(0, -np.min(c['fun'](z))) for c in cons), 0)
    ang = np.degrees(np.arccos(np.clip(unpack(z)[2] @ unpack(z)[3], -1, 1)))
    if viol < 1e-8 and ang > best[0]: best = (ang, z.copy())
P, lam, x, y = unpack(best[1])
G = P @ P.T
print(json.dumps({'theta': th, 'LMIN': LMIN, 'worst_cell_angle': round(float(best[0]), 4), 'margin': round(float(th - best[0]), 4),
  'lam': [round(float(v), 4) for v in lam], 'P_angles': sorted([round(float(np.degrees(np.arccos(np.clip(G[i, j], -1, 1)))), 2) for i, j in zip(*iu)])}))
np.save('Borsuk/agents/sph/out/sphcells_%g_%g_%d.npy' % (th, LMIN, seed), best[1])
