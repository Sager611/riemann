r"""vor_geom_row.py - (U1) on the row: max |x - y| over x, y in Omega_3(r) (ball radius sqrt r, within 1 of the three contacts) in the
same Voronoi part of the W-projection (nearest contact in W; part of contact 0), with |b| <= beta.  Contacts: first three points of a
row set (or an equilateral triangle of circumradius sqrt r).  SLSQP multistart (NUMERICAL).  Usage: vor_geom_row.py NSTART beta files|eq:r"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import xlib
NST = int(sys.argv[1]); BETA = float(sys.argv[2]); rng = np.random.default_rng(2)
for f in sys.argv[3:]:
    if f.startswith('eq:'):
        r = float(f[3:]); R0 = np.sqrt(r); P = np.array([[R0 * np.cos(np.radians(a)), R0 * np.sin(np.radians(a)), 0, 0] for a in (90, 210, 330)])
    else:
        X = xlib.load(f); P = X[:3]; R0 = np.linalg.norm(P, axis=1).max()
    Wb = np.linalg.qr(P[:2].T)[0]; Pb = np.linalg.svd(np.eye(4) - Wb @ Wb.T)[0][:, :2]
    def om(x): return np.r_[R0 * R0 - x @ x, 1 - ((x[None] - P) ** 2).sum(1)]
    def part0(x):
        xw = Wb @ (Wb.T @ x); d = ((xw[None] - P) ** 2).sum(1); return np.r_[d[1] - d[0], d[2] - d[0]]
    def bb(x): return Pb.T @ x
    import os
    if os.environ.get('MODE') == 'U2':
        best = (0, None)
        for s_ in range(NST):
            z0 = rng.uniform(-R0, R0, 8) * 0.7
            cs = [{'type': 'ineq', 'fun': lambda z: np.r_[om(z[:4]), om(z[4:]), bb(z[:4]) @ bb(z[:4]) - BETA ** 2, bb(z[4:]) @ bb(z[4:]) - BETA ** 2, bb(z[:4]) @ bb(z[4:])]}]
            rr = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, constraints=cs, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
            if rr.success and cs[0]['fun'](rr.x).min() > -1e-10 and np.sqrt(-rr.fun) > best[0]: best = (np.sqrt(-rr.fun), rr.x)
        print(f'{f.split("/")[-1]}: r {R0 * R0:.4f}: U2 max distance, |b| >= {BETA}, angle <= 90: {best[0]:.5f}', flush=True); continue
    best = (0, None)
    for s in range(NST):
        z0 = rng.uniform(-R0, R0, 8) * 0.7
        cs = [{'type': 'ineq', 'fun': lambda z: np.r_[om(z[:4]), om(z[4:]), part0(z[:4]), part0(z[4:]), BETA ** 2 - bb(z[:4]) @ bb(z[:4]), BETA ** 2 - bb(z[4:]) @ bb(z[4:])]}]
        rr = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, constraints=cs, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
        if rr.success and cs[0]['fun'](rr.x).min() > -1e-10 and np.sqrt(-rr.fun) > best[0]: best = (np.sqrt(-rr.fun), rr.x)
    print(f'{f.split("/")[-1]}: r {R0 * R0:.4f}, contact sides {np.round([np.linalg.norm(P[i] - P[j]) for i, j in ((0, 1), (0, 2), (1, 2))], 4).tolist()}: max same-part distance with |b| <= {BETA}: {best[0]:.5f}', flush=True)
