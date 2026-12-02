"""powadv.py — adversary for configuration-dependent power diagrams (agent low5). NUMERICAL.
Outer: random hill climb over five-contact configurations at fixed r with dist(o, ∂Δ) >= d0. Inner: best power weights (Nelder-Mead,
warm start). Maximises V(P) = min_w max_cell diam(Omega5 ∩ cell). V > 1 => ExPow fails at P (then certify with powcert5.py).
Usage: powadv.py r d0 steps seed  -> one JSON line"""
import numpy as np, sys, json, time, math
sys.path.insert(0, '.')
from geom5 import simplex_dirs, bary0, power_cells
from fd import cells_diam2
from frontier import dist_boundary, feasible, project
from scipy.optimize import minimize
r = float(sys.argv[1]); d0 = float(sys.argv[2]); steps = int(sys.argv[3]); seed = int(sys.argv[4])
import frontier
if len(sys.argv) > 5: frontier.REGION = sys.argv[5]
rng = np.random.default_rng(seed); R = math.sqrt(r); U = simplex_dirs(); t0 = time.time()
def best_power(P, w0, fev=160):
    dirs = [[] for _ in range(5)]
    def F(z):
        w = np.r_[0.0, z]; k = 3; U0 = np.zeros((5, k, 4))
        for i in range(5):
            for j, u in enumerate(dirs[i][-k:]): U0[i, j] = u
        wd, xp, xm = cells_diam2(P, r, power_cells(P, w), U0, nstart=5, iters=15, seed=5)
        wd = np.where(wd < 0, 0, wd)
        for i in range(5):
            v = xp[i] - xm[i]; nv = np.linalg.norm(v)
            if nv > 0.85: dirs[i].append(v / nv)
        return float(wd.max())
    z0 = w0[1:] - w0[0]
    res = minimize(F, z0, method='Nelder-Mead', options={'maxfev': fev, 'initial_simplex': np.vstack([z0, z0 + 0.03 * np.eye(4)])})
    return res.fun, np.r_[0.0, res.x]
M = rng.normal(size=(4, 4)); Qr, _ = np.linalg.qr(M); P = R * U @ Qr.T
for _ in range(3000):
    Pn = project(P + 0.05 * rng.normal(size=P.shape), R)
    if feasible(Pn, r, d0) and dist_boundary(Pn) < dist_boundary(P): P = Pn
    if rng.uniform() < 0.02: break
v, w = best_power(P, np.zeros(5)); best = (v, P.copy(), w); sig = 0.03
for s in range(steps):
    Pn = project(best[1] + sig * rng.normal(size=P.shape), R)
    if not feasible(Pn, r, d0): sig = max(sig * 0.95, 2e-3); continue
    vn, wn = best_power(Pn, best[2])
    if vn > best[0]: best = (vn, Pn, wn); sig = min(sig * 1.2, 0.05)
    else: sig = max(sig * 0.95, 2e-3)
vf, wf = best_power(best[1], best[2], fev=500)
P = best[1]
print(json.dumps({'r': r, 'd0': d0, 'seed': seed, 'V': round(vf, 5), 'V_search': round(best[0], 5), 'd': round(dist_boundary(P), 5),
                  'lam': np.round(bary0(P), 5).tolist(), 'w': np.round(wf, 5).tolist(), 'sec': round(time.time() - t0, 1), 'P': np.round(P, 10).tolist()}), flush=True)
