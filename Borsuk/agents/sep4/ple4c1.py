"""ple4c1.py (agent sep4): C1 vs C2 compatibility for PLE4: at beta = beta0(r) + DB (beta0 = sqrt(r - T^2/4): polar caps independent),
the maximal admissible same-cell distance in the frozen slab |t| <= beta (want < T).  numerical (SLSQP multi-start).
Usage: ple4c1.py T DB CONF.json ..."""
import sys, json, os
import numpy as np
from scipy.optimize import minimize
T = float(sys.argv[1]); DB = float(sys.argv[2]); rng = np.random.default_rng(19)
for f in sys.argv[3:]:
    J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r']); N = np.linalg.svd(P)[2][3]
    beta = np.sqrt(max(r - T * T / 4, 0)) + DB
    omega = lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]
    c1 = {}
    for a in range(4):
        cell = lambda x: np.array([x @ P[a] - x @ P[b] for b in range(4) if b != a])
        def cons(w):
            x, y = w[:4], w[4:]
            return np.r_[omega(x), omega(y), 1 - (x - y) @ (x - y), beta - abs(x @ N), beta - abs(y @ N), cell(x), cell(y)]
        mx = 0.0
        for s in range(30):
            res = minimize(lambda w: -((w[:4] - w[4:]) ** 2).sum(), rng.normal(size=8) * 0.3, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 600, 'ftol': 1e-12})
            if cons(res.x).min() >= -1e-9:
                mx = max(mx, float(np.sqrt(((res.x[:4] - res.x[4:]) ** 2).sum())))
        c1[a] = round(mx, 4)
    print(json.dumps({'conf': os.path.basename(f)[:-5], 'r': round(r, 4), 'beta': round(float(beta), 4), 'max_same_cell': c1, 'C1': bool(max(c1.values()) < T)}), flush=True)
