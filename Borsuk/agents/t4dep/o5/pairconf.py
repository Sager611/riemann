"""pairconf.py (agent t4dep): five-contact configurations with prescribed CLOSE contact pairs, to test SEP-1c's clustering radius
delta = 1/2 from both sides: contacts on S(0, sqrt r) with |p_i - p_j| = d for each (i, j, d) in PAIRS, all other contact distances
<= 0.99, maximising the smallest barycentric weight (SLSQP multistart from perturbed regular simplices).
Usage: pairconf.py r OUT.json i:j:d [i:j:d ...]"""
import sys, json
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); OUT = sys.argv[2]; R = np.sqrt(r); rng = np.random.default_rng(3)
PAIRS = [(int(a), int(b), float(c)) for a, b, c in (s.split(':') for s in sys.argv[3:])]; fixed = {(i, j) for i, j, _ in PAIRS}
def lam(z):
    P = z[:20].reshape(5, 4); return np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0])
def eq(z):
    P = z[:20].reshape(5, 4); return np.r_[(P ** 2).sum(1) - r, [((P[i] - P[j]) ** 2).sum() - d * d for i, j, d in PAIRS]]
def ineq(z):
    P = z[:20].reshape(5, 4); t = z[20]
    return np.r_[lam(z) - t, [0.99 ** 2 - ((P[i] - P[j]) ** 2).sum() for i in range(5) for j in range(i + 1, 5) if (i, j) not in fixed]]
E = np.eye(5) - 0.2; U, S, _ = np.linalg.svd(E); V = U[:, :4] * S[:4]; V /= np.linalg.norm(V, axis=1, keepdims=True)
best = None
for st in range(40):
    P0 = R * V + 0.15 * rng.normal(size=(5, 4)); P0 = R * P0 / np.linalg.norm(P0, axis=1, keepdims=True)
    try:
        res = minimize(lambda z: -z[20], np.r_[P0.ravel(), 0.0], method='SLSQP', constraints=[{'type': 'eq', 'fun': eq}, {'type': 'ineq', 'fun': ineq}], options={'maxiter': 500})
    except np.linalg.LinAlgError: continue
    if np.abs(eq(res.x)).max() < 1e-9 and ineq(res.x).min() > -1e-9 and (best is None or res.x[20] > best[20]): best = res.x
P = best[:20].reshape(5, 4); P = R * P / np.linalg.norm(P, axis=1, keepdims=True)
D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)); L = np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0])
print('r %.4f weights %s contact distances %s' % (r, np.round(L, 3), np.round(D[np.triu_indices(5, 1)], 3)))
assert L.min() > 0 and D.max() <= 1
json.dump({'P': P.tolist(), 'r': r, 'lam': L.tolist(), 'dmin': float(D[np.triu_indices(5, 1)].min())}, open(OUT, 'w'))
