"""Cross-check: direct primal diameter of power cells at a vertex configuration vs powvert's dual per-vertex value.
Usage: powcheck.py R0 BETA K CIRC   (K = -1: s = 0; else s = dmax e_K).  Numerical."""
import sys, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/p7cert')
from powvert import Emat, Vtx, vmm, PR
r0, beta, K, circ = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4] == '1'
dmax = (2 - 5*r0) / (3*r0 - 1); s = np.zeros(10)
if K >= 0: s[K] = dmax
E = Emat(s); L = np.linalg.cholesky(E); P = np.vstack([np.zeros(4), L])     # p_0 = 0, p_j = row j-1 of L
eps = np.diag(E); c = np.linalg.solve(E, eps/2); o = c @ L; r = c @ E @ c
D = np.zeros(5)
for k,(a,b) in enumerate(PR): D[a] += s[k]; D[b] += s[k]
w = beta * D
print('r(s) =', round(r, 6), 'weights', np.round(w, 4), 'check |p-o|^2', np.round(((P - o)**2).sum(1), 6))
rng = np.random.default_rng(1)
for a in range(5):
    def cons(z):
        out = []
        for x in (z[:4], z[4:]):
            pw = ((x - P)**2).sum(1) - w
            out += list(pw - pw[a])            # cell a: pw[a] <= pw[b]
            out += list(1 - ((x - P)**2).sum(1))
            if circ: out.append(r - ((x - o)**2).sum())
        return np.array(out)
    best = 0
    for t in range(60):
        z0 = np.r_[P[a] + 0.3*rng.normal(size=4), P[a] + 0.3*rng.normal(size=4)]
        res = minimize(lambda z: -((z[:4] - z[4:])**2).sum(), z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 400})
        if res.success and cons(res.x).min() > -1e-8: best = max(best, np.sqrt(-res.fun))
    print('cell', a, 'primal diameter', round(best, 5))
V = Vtx(s, beta, circ); E0 = Emat(np.zeros(10)); bestd = 0
for t in range(400):
    d = rng.normal(size=4); d /= np.sqrt(d @ V.E @ d); val = vmm([V], d)[0]
    bestd = max(bestd, val + 1)
print('dual (cell 0) max_d (h(d)+h(-d))/|d|_E =', round(bestd, 5))
