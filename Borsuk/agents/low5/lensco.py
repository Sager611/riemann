"""lensco.py — can an admissible set occupy all ten lens circles S(p_a,1) ∩ S(p_b,1) ∩ Ω5 at once? (agent low5; NUMERICAL)
Minimise τ s.t. ten points x_ab ∈ Ω5 with |x_ab − p_a|, |x_ab − p_b| ≥ 1 − τ and all mutual distances ≤ 1 (SLSQP, restarts).
τ* = 0: all ten lenses can be occupied exactly (no occupancy case split helps); τ* > 0: deep joint occupancy is impossible.
Usage: lensco.py CONF.json [restarts=30] [subset: comma list of lens indices, default all]"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
J = json.load(open(sys.argv[1])); P = np.array(J['P'], float); r = float(J['r']); NR = int(sys.argv[2]) if len(sys.argv) > 2 else 30
L = list(itertools.combinations(range(5), 2))
if len(sys.argv) > 3: L = [L[int(i)] for i in sys.argv[3].split(',')]
m = len(L); rng = np.random.default_rng(1)
def unpack(z): return z[:4 * m].reshape(m, 4), z[-1]
def cons(z):
    X, t = unpack(z); out = []
    for i, (a, b) in enumerate(L):
        x = X[i]; out += [r - x @ x] + list(1 - ((x - P) ** 2).sum(1)) + [((x - P[a]) ** 2).sum() - (1 - t) ** 2, ((x - P[b]) ** 2).sum() - (1 - t) ** 2]
    for i in range(m):
        for j in range(i + 1, m): out.append(1 - ((X[i] - X[j]) ** 2).sum())
    return np.array(out)
best = (9, None)
for k in range(NR):
    X0 = []
    for (a, b) in L:
        w = -(P[a] + P[b]); w /= np.linalg.norm(w); X0.append(w * np.sqrt(r) * rng.uniform(0.8, 1.0) + rng.normal(scale=0.05, size=4))
    z0 = np.r_[np.array(X0).ravel(), 0.3]
    res = minimize(lambda z: z[-1], z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 500, 'ftol': 1e-12})
    if cons(res.x).min() > -1e-8 and res.x[-1] < best[0]: best = (res.x[-1], res.x)
print(json.dumps({'conf': sys.argv[1], 'r': r, 'lenses': m, 'tau_star': round(float(best[0]), 6) if best[1] is not None else None}))
