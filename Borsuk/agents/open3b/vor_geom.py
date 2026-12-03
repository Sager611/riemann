r"""vor_geom.py - (U1) max |x - y| over x, y in Omega_3 in the SAME Voronoi part (largest barycentric coordinate mu_k, k = 0) with
|b(x)|, |b(y)| <= beta (SLSQP multistart, NUMERICAL); (U5) max depth delta and bulge excess E of points with |b| >= beta that are
T-far from a contact.  Usage: vor_geom.py NSTART betas T"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NST = int(sys.argv[1]); BETAS = [float(v) for v in sys.argv[2].split(',')]; T = float(sys.argv[3])
R = 1 / np.sqrt(3); P = c3b.P[:3]; rng = np.random.default_rng(1)
A = np.vstack([P.T[:2], np.ones(3)])
def mu(x): return np.linalg.solve(A, np.r_[x[:2], 1.0])
def om(x): return np.r_[R * R - x @ x, 1 - ((x[None] - P) ** 2).sum(1)]
def part0(x): m = mu(x); return np.r_[m[0] - m[1], m[0] - m[2]]
for beta in BETAS:
    best = (0, None)
    for s in range(NST):
        z0 = np.r_[rng.uniform(-0.4, 0.4, 4), rng.uniform(-0.4, 0.4, 4)]
        cs = [{'type': 'ineq', 'fun': lambda z: np.r_[om(z[:4]), om(z[4:]), part0(z[:4]), part0(z[4:]), beta ** 2 - z[2:4] @ z[2:4], beta ** 2 - z[6:8] @ z[6:8]]}]
        r = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, constraints=cs, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
        if r.success and cs[0]['fun'](r.x).min() > -1e-10 and np.sqrt(-r.fun) > best[0]: best = (np.sqrt(-r.fun), r.x)
    x, y = best[1][:4], best[1][4:]
    # U5: max depth of a point with |b| >= beta, |x - p0| >= T
    bd = (0, None)
    for s in range(NST):
        z0 = rng.uniform(-0.4, 0.4, 4)
        cs = [{'type': 'ineq', 'fun': lambda z: np.r_[om(z), z[2:] @ z[2:] - beta ** 2, ((z - P[0]) ** 2).sum() - T * T]}]
        r = minimize(lambda z: z @ z, z0, constraints=cs, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
        if r.success and cs[0]['fun'](r.x).min() > -1e-10:
            d = 1 / 3 - r.x @ r.x
            if d > bd[0]: bd = (d, r.x)
    E = 1 + 3 * bd[0] * (1 + bd[0]) / beta ** 2 if bd[1] is not None else float('nan')
    print(f'beta {beta}: (U1) max same-part distance {best[0]:.5f} (|b| {np.linalg.norm(x[2:]):.3f}, {np.linalg.norm(y[2:]):.3f}; mu {np.round(mu(x), 3).tolist()}, {np.round(mu(y), 3).tolist()}) '
          f'| (U5) max depth of a T-far point with |b| >= beta: {bd[0]:.4f}, E bound {E:.3f}', flush=True)
