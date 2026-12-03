r"""tri_geom.py - G_T-triangles of patch points at r = 1/3 (T = 0.999, |b| > beta): smallest possible b-angle difference within a
triangle (SLSQP multistart), optionally with prescribed closed cells.  A triangle = three points of Omega_3 pairwise at distance in
[T, 1].  Usage: tri_geom.py NSTART SEED beta [c1 c2 c3]"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NST, SEED, BETA = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); cells = [int(c) for c in sys.argv[4:7]] if len(sys.argv) > 6 else None
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = 0.998001
def ang(a, b): return np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))
def cons(v):
    X = v.reshape(3, 4); out = []
    for i in range(3):
        x = X[i]; out += [R * R - x @ x] + list(1 - ((x[None] - P) ** 2).sum(1)) + [x[2:] @ x[2:] - BETA ** 2]
        if cells:
            d = ((x[:2][None] - P[:, :2]) ** 2).sum(1); k = cells[i]; out += [d[j] - d[k] for j in range(3) if j != k]
    for i in range(3):
        for j in range(i + 1, 3):
            dd = ((X[i] - X[j]) ** 2).sum(); out += [dd - T2, 1 - dd]
    return np.array(out)
best = (9, None)
for s in range(NST):
    psi = rng.uniform(0, 2 * np.pi); e = np.linalg.qr(rng.normal(size=(4, 2)))[0]
    X0 = np.array([R * 0.999 * (np.cos(psi + 2 * np.pi * i / 3) * e[:, 0] + np.sin(psi + 2 * np.pi * i / 3) * e[:, 1]) for i in range(3)])
    f = lambda v: ang(v[2:4], v[6:8])          # the angle between points 0 and 1 (minimise)
    r = minimize(f, X0.ravel(), constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 800, 'ftol': 1e-13})
    if cons(r.x).min() > -1e-9 and f(r.x) < best[0]: best = (f(r.x), r.x)
X = best[1].reshape(3, 4) if best[1] is not None else None
if X is None: print('no triangle found'); raise SystemExit
bs = X[:, 2:]; angs = [np.degrees(ang(bs[i], bs[j])) for i, j in ((0, 1), (0, 2), (1, 2))]
print(f'beta {BETA} cells {cells}: smallest b-angle difference in a patch triangle {np.degrees(best[0]):.3f} deg; triangle b-angle differences {np.round(angs, 2)}; '
      f'|b| {np.round(np.linalg.norm(bs, axis=1), 3)}; |u| {np.round(np.linalg.norm(X[:, :2], axis=1), 3)}', flush=True)
