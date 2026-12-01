"""Lemma K'' test: for X on S^3 with min inner product t (lift u = (s x, c), s^2 = 1/(1-t), c^2 = -t/(1-t)), look for 4
orthonormal vectors a_1..a_4 in R^5 with <a_i, u> >= 0 for all lifted u (a 4-frame in the dual cone S*); if found,
chi(G) <= 5 by generalised Lemma K.  Maximise the margin s = min_{i,u} <a_i,u> by SLSQP with restarts.
Usage: kframe.py FILES..."""
import sys, json, numpy as np
from scipy.optimize import minimize
def lift(X):
    G = X @ X.T; np.fill_diagonal(G, 2); t = G.min()
    s = np.sqrt(1 / (1 - t)); c = np.sqrt(-t / (1 - t))
    return np.hstack([s * X, np.full((len(X), 1), c)]), t
def best_frame(U, restarts=12, seed=0):
    rng = np.random.default_rng(seed); best = -9
    for r in range(restarts):
        Q, _ = np.linalg.qr(rng.normal(size=(5, 5))); z0 = np.r_[Q[:, :4].T.ravel(), -1.0]
        cons = [{'type': 'eq', 'fun': lambda z: (z[:20].reshape(4, 5) @ z[:20].reshape(4, 5).T - np.eye(4))[np.triu_indices(4)]},
                {'type': 'ineq', 'fun': lambda z: (z[:20].reshape(4, 5) @ U.T).ravel() - z[20]}]
        res = minimize(lambda z: -z[20], z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
        z = res.x; A = z[:20].reshape(4, 5)
        if np.max(np.abs(A @ A.T - np.eye(4))) < 1e-6: best = max(best, float((A @ U.T).min()))
    return best
rows = []
for f in sys.argv[1:]:
    X = np.load(f); X = X / np.linalg.norm(X, axis=1)[:, None]
    keep = []
    for k in range(len(X)):
        if all(X[k] @ X[j] < 1 - 1e-9 for j in keep): keep.append(k)
    X = X[keep]; U, t = lift(X)
    m = best_frame(U)
    print(json.dumps({'f': f.split('/')[-1], 'n': len(X), 'theta': round(float(np.degrees(np.arccos(t))), 3), 'frame_margin': round(m, 6)}), flush=True)
