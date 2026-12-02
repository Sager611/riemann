"""Minimax over shared multipliers at the 11 vertices for given cube-surface points v (direction c = T v, T as in p7vert)."""
import sys, math, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/p7cert')
from p7c import E_of_s, cell_data_s, support, Gval
r0 = float(sys.argv[1]); vs = [np.array([float(t) for t in a.split(',')]) for a in sys.argv[2:]]
dmax = (2 - 5 * r0) / (3 * r0 - 1)
V = [np.zeros(10)] + [dmax * np.eye(10)[k] for k in range(10)]
data = [cell_data_s(s) for s in V]
Eb = E_of_s(np.full(10, dmax / 11)); L = np.linalg.cholesky(Eb); T = np.linalg.inv(L).T
def psi_all(d, m):
    out = []
    for (E, M, eps, lam, r) in data:
        g = Gval(d, m[:4], m[4:8], E, eps) + Gval(-d, m[8:12], m[12:16], E, eps)
        out.append((g - math.sqrt(d @ E @ d)) / math.sqrt(d @ E @ d))
    return np.array(out)
for v in vs:
    d = T @ v
    phis = []; ms = []
    for (E, M, eps, lam, r) in data:
        a1, n1, t1, _ = support(M, lam, r, d, tfinal=1e9); a2, n2, t2, _ = support(M, lam, r, -d, tfinal=1e9)
        phis.append((d @ a1 - d @ a2 - math.sqrt(d @ E @ d)) / math.sqrt(d @ E @ d)); ms.append(np.r_[n1, t1, n2, t2])
    singles = [np.max(psi_all(d, m)) for m in ms]
    k = int(np.argmin(singles)); z0 = np.r_[np.log(np.maximum(ms[k], 1e-14)), singles[k]]
    cons = [{'type': 'ineq', 'fun': lambda z: z[-1] - psi_all(d, np.exp(z[:16]))}]
    res = minimize(lambda z: z[-1], z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
    mm = np.max(psi_all(d, np.exp(res.x[:16])))
    print('v', v, 'true Phi/||d|| per vertex', np.round(phis, 4))
    print('   best single-vertex multipliers: worst', round(min(singles), 5), 'from vertex', k, '; minimax over shared multipliers', round(min(mm, min(singles)), 5))
