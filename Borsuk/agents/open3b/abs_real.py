r"""abs_real.py - try to realise an abstract V2 obstruction in Omega_3 (r = 1/3): points with prescribed W-Voronoi cells, every
REQUIRED edge at distance >= T, every pair (and contacts) within 1, b-angles free (only used to define the abstract graph).
SLSQP multistart maximising the common slack.  Usage: abs_real.py T NSTART SEED 'phi:cell,phi:cell,...'"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
T, NST, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
pts = [(float(a.split(':')[0]), int(a.split(':')[1])) for a in sys.argv[4].split(',')]
SAME = 119.7; R = 1 / np.sqrt(3); P = c3b.P[:3]; rng = np.random.default_rng(SEED); n = len(pts)
E = []
for i, j in itertools.combinations(range(n), 2):
    d = abs(pts[i][0] - pts[j][0]) % 360; d = min(d, 360 - d)
    if (pts[i][1] != pts[j][1] and d > 90) or (pts[i][1] == pts[j][1] and d >= SAME): E.append((i, j))
Eset = set(E)
def cons(v):
    X = v[:-1].reshape(n, 4); t = v[-1]; out = []
    for i in range(n):
        x = X[i]; out += [R * R - x @ x - t] + list(1 - ((x[None] - P) ** 2).sum(1) - t)
        d = ((x[:2][None] - P[:, :2]) ** 2).sum(1); k = pts[i][1]
        out += [d[j] - d[k] - t for j in range(3) if j != k]
    for i, j in itertools.combinations(range(n), 2):
        dd = ((X[i] - X[j]) ** 2).sum(); out.append(1 - dd - t)
        if (i, j) in Eset: out.append(dd - T * T - t)
    return np.array(out)
best = (-9, None)
for s in range(NST):
    X0 = []
    for ph, k in pts:
        a = np.radians(ph + rng.normal(scale=5)); rb = rng.uniform(0.35, 0.55)
        X0.append(np.r_[P[k][:2] * rng.uniform(0.05, 0.5), rb * np.cos(a), rb * np.sin(a)])
    v0 = np.r_[np.concatenate(X0), -0.1]
    r = minimize(lambda v: -v[-1], v0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 1500, 'ftol': 1e-12})
    c = cons(r.x).min()
    val = r.x[-1] if c > -1e-8 else -9
    if val > best[0]: best = (val, r.x)
    print(f'start {s}: slack {val:.6f} (constraint min {c:.2e})', flush=True)
print(f'BEST slack {best[0]:.6f}: ' + ('REALISED (all required edges >= T, all pairs <= 1)' if best[0] > 0 else 'not realised'), flush=True)
if best[0] > 0: np.save('Borsuk/agents/open3b/out/abs_real_best.npy', np.vstack([P, best[1][:-1].reshape(n, 4)]))
import os
if os.environ.get('DIAG'):
    X = best[1][:-1].reshape(n, 4); t = best[1][-1]
    print('points (phi_req, cell): |u|, |b|, b-angle')
    for i in range(n): print('  ', pts[i], np.round(np.linalg.norm(X[i, :2]), 3), np.round(np.linalg.norm(X[i, 2:]), 3), np.round(np.degrees(np.arctan2(X[i, 3], X[i, 2])) % 360, 1))
    viol = []
    for i, j in E:
        dd = ((X[i] - X[j]) ** 2).sum(); viol.append((dd - T * T, i, j))
    viol.sort()
    print('most violated required edges (dist^2 - T^2):', [(round(v, 4), pts[i], pts[j]) for v, i, j in viol[:8]])
    near1 = sorted([(1 - ((X[i] - X[j]) ** 2).sum(), pts[i], pts[j]) for i, j in itertools.combinations(range(n), 2)])[:6]
    print('tightest diameter pairs (1 - dist^2):', [(round(a, 4), b, c) for a, b, c in near1])
