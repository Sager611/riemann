r"""abs_core.py - minimal UNREALISABLE sub-configuration of an abstract residual obstruction (outer-body relaxation -> geometric lemma).
Abstract points (phi, cell); required edges = all pairs allowed by the relaxation (cross-cell: b-angle distance > 90; same-cell: >= 119.7);
realisation = points in Omega_3 (r = 1/3) with the given closed cells, |b| > 1/4, every required edge at distance >= T, all pairs <= 1.
Greedy deletion: drop a point if the rest stays unrealisable (best SLSQP slack over NST starts < 0).  Output: the minimal pattern.
Usage: abs_core.py NST SEED 'phi:cell,...'"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NST, SEED = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(SEED)
pts0 = [(float(a.split(':')[0]), int(a.split(':')[1])) for a in sys.argv[3].split(',')]
R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = 0.998001; B2 = 1 / 16; SAME = 119.7
def req(pts):
    E = []
    for i, j in itertools.combinations(range(len(pts)), 2):
        d = abs(pts[i][0] - pts[j][0]) % 360; d = min(d, 360 - d)
        if (pts[i][1] != pts[j][1] and d > 90) or (pts[i][1] == pts[j][1] and d >= SAME): E.append((i, j))
    return E
def best_slack(pts):
    n = len(pts); E = set(req(pts))
    def cons(v):
        X = v[:-1].reshape(n, 4); t = v[-1]; out = []
        for i in range(n):
            x = X[i]; out += [R * R - x @ x - t] + list(1 - ((x[None] - P) ** 2).sum(1) - t) + [x[2:] @ x[2:] - B2 - t]
            d = ((x[:2][None] - P[:, :2]) ** 2).sum(1); k = pts[i][1]; out += [d[j] - d[k] - t for j in range(3) if j != k]
        for i, j in itertools.combinations(range(n), 2):
            dd = ((X[i] - X[j]) ** 2).sum(); out.append(1 - dd - t)
            if (i, j) in E: out.append(dd - T2 - t)
        return np.array(out)
    best = -9
    for s in range(NST):
        X0 = []
        for ph, k in pts:
            a = np.radians(ph + rng.normal(scale=5)); rb = rng.uniform(0.3, 0.55)
            X0.append(np.r_[P[k][:2] * rng.uniform(0.05, 0.5), rb * np.cos(a), rb * np.sin(a)])
        r = minimize(lambda v: -v[-1], np.r_[np.concatenate(X0), -0.1], constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 1500, 'ftol': 1e-12})
        if cons(r.x).min() > -1e-8: best = max(best, r.x[-1])
    return best
cur = list(pts0); s0 = best_slack(cur); print(f'start: {len(cur)} points, best slack {s0:.5f}', flush=True)
if s0 > 0: raise SystemExit('realisable')
for p in list(pts0):
    trial = [q for q in cur if q != p]
    if len(trial) < 2: continue
    s = best_slack(trial)
    if s < 0: cur = trial; print(f'  drop {p}: still unrealisable (slack {s:.5f}), {len(cur)} left', flush=True)
    else: print(f'  keep {p}: without it realisable (slack {s:.5f})', flush=True)
print('MINIMAL UNREALISABLE PATTERN:', sorted(cur), 'required edges', [(cur[i], cur[j]) for i, j in req(cur)], 'best slack', round(best_slack(cur), 5), flush=True)
