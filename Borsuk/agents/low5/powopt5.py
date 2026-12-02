"""powopt5.py — best power diagram of the contacts (4 free weights) for one configuration (agent low5). NUMERICAL.
Usage: powopt5.py CONF.json [restarts=6] [maxfev=400]   CONF.json: {"r":..., "P":...}"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from geom5 import power_cells, bary0
from fd import cells_diam2
from scipy.optimize import minimize
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']
RS = int(sys.argv[2]) if len(sys.argv) > 2 else 6; MF = int(sys.argv[3]) if len(sys.argv) > 3 else 400
dirs = [[] for _ in range(5)]
def F(w4, final=False):
    w = np.r_[0.0, w4]; k = 4; U0 = np.zeros((5, k, 4))
    for i in range(5):
        for j, u in enumerate(dirs[i][-k:]): U0[i, j] = u
    wd, xp, xm = cells_diam2(P, r, power_cells(P, w), U0, nstart=(32 if final else 6), iters=(40 if final else 18), seed=(23 if final else 5))
    wd = np.where(wd < 0, 0, wd)
    for i in range(5):
        v = xp[i] - xm[i]; nv = np.linalg.norm(v)
        if nv > 0.85: dirs[i].append(v / nv)
    return float(wd.max()) if not final else (float(wd.max()), wd)
Q = ((P[:, None] - P[None]) ** 2).sum(2); S = 1 - Q; np.fill_diagonal(S, 0); D = S.sum(1)
rng = np.random.default_rng(1); t0 = time.time()
starts = [np.zeros(4)] + [(b * D - b * D[0])[1:] for b in (0.15, 0.25, 0.35)] + [rng.normal(scale=0.03, size=4) for _ in range(RS)]
best = (9, None)
for z0 in starts:
    res = minimize(F, z0, method='Nelder-Mead', options={'maxfev': MF, 'xatol': 1e-6, 'fatol': 1e-7, 'initial_simplex': np.vstack([z0, z0 + 0.02 * np.eye(4)])})
    res = minimize(F, res.x, method='Nelder-Mead', options={'maxfev': MF // 2, 'xatol': 1e-7, 'fatol': 1e-8, 'initial_simplex': np.vstack([res.x, res.x + 0.005 * np.eye(4)])})
    v, wd = F(res.x, final=True)
    if v < best[0]: best = (v, res.x, wd)
    print(json.dumps({'start': np.round(z0, 4).tolist(), 'search': round(res.fun, 5), 'recheck': round(v, 5)}), flush=True)
print(json.dumps({'conf': sys.argv[1], 'r': r, 'best': round(best[0], 5), 'w': np.round(np.r_[0, best[1]], 6).tolist(), 'cells': np.round(best[2], 5).tolist(), 'sec': round(time.time() - t0, 1)}))
