r"""rq_geom.py - robust Lemma Q (open3b, PATCH.md): max |x - y| over x, y in Omega_3 with |b(x)|, |b(y)| >= beta and <b(x), b(y)> >= 0
(i.e. both in one closed quarter of the b-plane Pi).  If the max is < T, every closed quarter of the 'far' points F_beta is a class of
diameter < T.  Coordinates: W = (x1, x2) contact plane, Pi = (x3, x4).  SLSQP multistart (NUMERICAL).  Usage: rq_geom.py NSTART betas"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NST = int(sys.argv[1]); BETAS = [float(t) for t in sys.argv[2].split(',')]; R = 1 / np.sqrt(3); P = c3b.P[:3]; rng = np.random.default_rng(5)
def om(x): return np.r_[R * R - x @ x, 1 - ((x[None] - P) ** 2).sum(1)]
def rnd(beta):
    while True:
        x = rng.uniform(-R, R, 4)
        if np.all(om(x) >= 0) and np.linalg.norm(x[2:]) >= beta: return x
for beta in BETAS:
    best = (0, None)
    for s in range(NST):
        z0 = np.r_[rnd(beta), rnd(beta)]
        cs = [{'type': 'ineq', 'fun': lambda z: om(z[:4])}, {'type': 'ineq', 'fun': lambda z: om(z[4:])},
              {'type': 'ineq', 'fun': lambda z: np.r_[z[2:4] @ z[2:4] - beta * beta, z[6:8] @ z[6:8] - beta * beta, z[2:4] @ z[6:8]]}]
        r = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, constraints=cs, method='SLSQP', options={'maxiter': 600, 'ftol': 1e-13})
        if r.success and min(np.min(c['fun'](r.x)) for c in cs) > -1e-10 and np.sqrt(-r.fun) > best[0]: best = (np.sqrt(-r.fun), r.x)
    x, y = best[1][:4], best[1][4:]
    print(f'beta {beta}: max |x - y| = {best[0]:.5f}; at x = {np.round(x, 4).tolist()} (|b| {np.linalg.norm(x[2:]):.3f}), y = {np.round(y, 4).tolist()} (|b| {np.linalg.norm(y[2:]):.3f}), <b,b\'> {x[2:] @ y[2:]:.4f}', flush=True)
