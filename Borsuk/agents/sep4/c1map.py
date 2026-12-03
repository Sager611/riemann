"""c1map.py (agent sep4): PLE4 condition C1 (nearest-contact cells, beta = beta0 + 1e-4, T = 0.99) on random perturbations of the
regular configuration: contacts p_a = sqrt r * normalize(v_a + sigma g_a) (g_a Gaussian), kept if 0 is inside with weights > 0 and
all contact distances <= 1.  Reports per configuration: max |lambda_a - 1/4|, min contact distance, C1 value (max admissible same-cell
distance, SLSQP multi-start).  numerical.  Usage: c1map.py R SIGMA COUNT SEED"""
import sys, json
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); SIG = float(sys.argv[2]); CNT = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4])); T = 0.99
V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
beta = np.sqrt(r - T * T / 4) + 1e-4
starts = np.random.default_rng(5).normal(size=(12, 8)) * 0.3
done = 0
while done < CNT:
    Z = V + SIG * rng.normal(size=(4, 3)); Z /= np.linalg.norm(Z, axis=1)[:, None]
    P = np.hstack([Z * np.sqrt(r), np.zeros((4, 1))])
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2))
    A = np.vstack([P.T, np.ones(4)]); b = np.zeros(5); b[-1] = 1; lam = np.linalg.lstsq(A, b, rcond=None)[0]
    if D.max() > 1 or (lam <= 0).any() or not np.allclose(A @ lam, b):
        continue
    N = np.array([0, 0, 0, 1.0])
    omega = lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]
    worst = 0.0
    for a in range(4):
        cell = lambda x: np.array([x @ P[a] - x @ P[bb] for bb in range(4) if bb != a])
        def cons(w):
            x, y = w[:4], w[4:]
            return np.r_[omega(x), omega(y), 1 - (x - y) @ (x - y), beta - abs(x @ N), beta - abs(y @ N), cell(x), cell(y)]
        for s in range(len(starts)):
            res = minimize(lambda w: -((w[:4] - w[4:]) ** 2).sum(), starts[s], method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 400})
            if cons(res.x).min() >= -1e-9:
                worst = max(worst, float(np.sqrt(((res.x[:4] - res.x[4:]) ** 2).sum())))
    print(json.dumps({'r': r, 'sigma': SIG, 'dlam': round(float(np.abs(lam - 0.25).max()), 4), 'dmin': round(float(D[np.triu_indices(4, 1)].min()), 4),
                      'dmax': round(float(D.max()), 4), 'C1': round(worst, 4)}), flush=True)
    done += 1
