"""ple4c1w.py (agent sep4): C1 for PLE4 with POWER cells c(x) = argmax_a <x, p_a> + w_a on the slab |t| <= beta (beta = beta0 + DB):
F(w) = max over cells of the largest admissible (<= 1) same-cell distance (SLSQP multi-start, contacts must stay in their own cells).
Outer Nelder-Mead over (w_1, w_2, w_3) (w_0 = 0).  numerical.  Usage: ple4c1w.py T DB NSTART CONF.json ..."""
import sys, json, os
import numpy as np
from scipy.optimize import minimize
T = float(sys.argv[1]); DB = float(sys.argv[2]); NST = int(sys.argv[3])
for f in sys.argv[4:]:
    J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r']); N = np.linalg.svd(P)[2][3]
    beta = np.sqrt(max(r - T * T / 4, 0)) + DB
    omega = lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]
    starts = np.random.default_rng(47).normal(size=(NST, 8)) * 0.3

    def F(wv, detail=False):
        wf = np.r_[0.0, wv]
        if any(int(np.argmax(P[a] @ P.T + wf)) != a for a in range(4)):
            return 2.0
        res_c = []
        for a in range(4):
            cell = lambda x: np.array([x @ P[a] + wf[a] - x @ P[b] - wf[b] for b in range(4) if b != a])
            def cons(w):
                x, y = w[:4], w[4:]
                return np.r_[omega(x), omega(y), 1 - (x - y) @ (x - y), beta - abs(x @ N), beta - abs(y @ N), cell(x), cell(y)]
            mx = 0.0
            for s in range(NST):
                res = minimize(lambda w: -((w[:4] - w[4:]) ** 2).sum(), starts[s], method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 400, 'ftol': 1e-11})
                if cons(res.x).min() >= -1e-9:
                    mx = max(mx, float(np.sqrt(((res.x[:4] - res.x[4:]) ** 2).sum())))
            res_c.append(mx)
        return res_c if detail else max(res_c)

    f0 = F(np.zeros(3))
    best = (f0, np.zeros(3))
    for sc in (0.03, 0.08):
        res = minimize(F, best[1], method='Nelder-Mead', options={'initial_simplex': np.vstack([best[1], best[1] + sc * np.eye(3)]), 'maxfev': 45, 'xatol': 1e-4, 'fatol': 1e-5})
        if res.fun < best[0]:
            best = (float(res.fun), res.x)
    det = F(best[1], True)
    print(json.dumps({'conf': os.path.basename(f)[:-5], 'r': round(r, 4), 'beta': round(float(beta), 4), 'plain': round(f0, 4), 'power': round(best[0], 4),
                      'per_cell': [round(t, 4) for t in det], 'w': [0.0] + [round(float(t), 5) for t in best[1]], 'C1': bool(best[0] < T)}), flush=True)
