r"""tf_geom.py - smallest patch threshold beta at which a patch point can be forbidden for m contact colours (r = 1/3): minimise beta
over x (|b_x| >= beta) and near points z_k (|b| <= beta, W-Voronoi part k, k = 0..m-1) with |x - z_k| >= T, all in Omega_3, pairwise
<= 1.  SLSQP multistart.  Usage: tf_geom.py T m NSTART SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
T, M, NST, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); T2 = T * T
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]
def cons(z):
    x = z[:4]; Z = z[4:4 + 4 * M].reshape(M, 4); be = z[-1]; out = []
    for p in [x] + list(Z):
        out += [R * R - p @ p] + list(1 - ((p[None] - P) ** 2).sum(1))
    out.append(x[2:] @ x[2:] - be * be); out.append(be)
    for k in range(M):
        zk = Z[k]; out.append(be * be - zk[2:] @ zk[2:]); out.append(((x - zk) ** 2).sum() - T2)
        dW = ((zk[:2][None] - P[:, :2]) ** 2).sum(1); out += [dW[l] - dW[k] for l in range(3) if l != k]
        for l in range(k + 1, M): out.append(1 - ((zk - Z[l]) ** 2).sum())
    return np.array(out)
best = (9, None)
for s in range(NST):
    x0 = np.r_[rng.normal(scale=0.1, size=2), rng.normal(size=2)]; x0[2:] *= 0.45 / np.linalg.norm(x0[2:])
    Z0 = [np.r_[P[k][:2] * rng.uniform(0.3, 1.0), -x0[2:] * rng.uniform(0.2, 0.7)] for k in range(M)]
    z0 = np.r_[x0, np.concatenate(Z0), 0.4]
    r = minimize(lambda z: z[-1], z0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 800, 'ftol': 1e-13})
    if cons(r.x).min() > -1e-9 and r.x[-1] < best[0]: best = (r.x[-1], r.x)
x = best[1]
print(f'T {T} m {M}: smallest beta {best[0]:.5f}; x u={np.round(x[:2], 4)} |b|={np.linalg.norm(x[2:4]):.4f}; near points:',
      [(np.round(x[4 + 4 * k:6 + 4 * k], 3).tolist(), round(float(np.linalg.norm(x[6 + 4 * k:8 + 4 * k])), 4)) for k in range(M)], flush=True)
