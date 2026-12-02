import numpy as np
from scipy.optimize import minimize
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(8); Q = np.c_[T, np.zeros(4)]; r = 3 / 8; C = -0.18
def part(x): return np.r_[r - x @ x, 1 - ((Q - x) ** 2).sum(1), x[3] - C, [(Q[0] - Q[j]) @ x for j in range(1, 4)]]
for u in (np.array([0, 1, 1, 1.0]), np.array([0.01, 0.99, 1, 0.99])):
    u = u / np.linalg.norm(u); vals = []
    for sgn in (1, -1):
        best = -9
        for s in range(40):
            x0 = np.random.default_rng(s).normal(size=4) * 0.2
            res = minimize(lambda x: -sgn * (u @ x), x0, constraints=[{'type': 'ineq', 'fun': part}], method='SLSQP', options={'maxiter': 500, 'ftol': 1e-14})
            if part(res.x).min() > -1e-9: best = max(best, sgn * (u @ res.x))
        vals.append(best)
    print('u', np.round(u, 3), 'h(u)', round(vals[0], 6), 'h(-u)', round(vals[1], 6), 'width', round(vals[0] + vals[1], 6))
