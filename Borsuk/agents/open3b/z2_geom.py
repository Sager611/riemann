r"""z2_geom.py - geometry of the forced patch Z2_k(T) = Omega_3 ∩ {|x - p_j| >= T, |x - p_l| >= T} (open3b, PATCH.md).
(a) max |x - y| over x, y in Z2_k(T) ∪ {p_k}  (independence of the canonical class);  (b) T1: max over y in Omega_3 and c_k in Z2_k(T)
of min_k |y - c_k| subject to all pairwise distances <= 1 (a point T-far from Z2-points of all three contacts exists iff >= T).
SLSQP multistart in R^4 (NUMERICAL).  Usage: z2_geom.py NSTART"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NST = int(sys.argv[1]); R = 1 / np.sqrt(3); P = c3b.P[:3]; rng = np.random.default_rng(3)
def cons_omega(x):            # >= 0 inside Omega_3
    return np.r_[R * R - x @ x, 1 - ((x[None] - P) ** 2).sum(1)]
def z2cons(x, k, T):          # x in Z2_k(T)
    j, l = [m for m in range(3) if m != k]
    return np.r_[cons_omega(x), ((x - P[j]) ** 2).sum() - T * T, ((x - P[l]) ** 2).sum() - T * T]
def rnd():
    while True:
        x = rng.uniform(-R, R, 4)
        if np.all(cons_omega(x) >= 0): return x
TS = [float(t) for t in sys.argv[2].split(',')] if len(sys.argv) > 2 else (0.93, 0.9354, 0.94, 0.95, 0.97, 0.99)
for T in TS:
    best = 0
    for s in range(NST):
        z0 = np.r_[P[0] + 0.1 * rng.normal(size=4), P[0] + 0.1 * rng.normal(size=4)]
        f = lambda z: -((z[:4] - z[4:]) ** 2).sum()
        cs = [{'type': 'ineq', 'fun': lambda z: z2cons(z[:4], 0, T)}, {'type': 'ineq', 'fun': lambda z: z2cons(z[4:], 0, T)},
              {'type': 'ineq', 'fun': lambda z: 1 - ((z[:4] - z[4:]) ** 2).sum()}]
        r = minimize(f, z0, constraints=cs, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
        if r.success and min(np.min(c['fun'](r.x)) for c in cs) > -1e-9: best = max(best, np.sqrt(-r.fun))
    # (b) one point T-far from Z2 points of all three contacts
    bestb = 0
    for s in range(NST):
        z0 = np.concatenate([rnd()] + [P[k] + 0.05 * rng.normal(size=4) for k in range(3)])
        pts = lambda z: z.reshape(4, 4)
        def g(z):
            Q = pts(z); return np.r_[[((Q[0] - Q[k + 1]) ** 2).sum() for k in range(3)]]
        cs = [{'type': 'ineq', 'fun': lambda z: cons_omega(pts(z)[0])}] + \
             [{'type': 'ineq', 'fun': (lambda k: lambda z: z2cons(pts(z)[k + 1], k, T))(k)} for k in range(3)] + \
             [{'type': 'ineq', 'fun': lambda z: np.r_[[1 - ((pts(z)[a] - pts(z)[b]) ** 2).sum() for a in range(4) for b in range(a + 1, 4)]]}]
        zz = np.r_[z0, 0.0]
        f = lambda zz: -zz[-1]
        cs2 = [{'type': 'ineq', 'fun': (lambda c: lambda zz: c['fun'](zz[:-1]))(c)} for c in cs] + [{'type': 'ineq', 'fun': lambda zz: g(zz[:-1]) - zz[-1]}]
        zz[-1] = g(z0).min()
        r = minimize(f, zz, constraints=cs2, method='SLSQP', options={'maxiter': 800, 'ftol': 1e-12})
        if r.success and min(np.min(c['fun'](r.x)) for c in cs2) > -1e-9: bestb = max(bestb, np.sqrt(max(r.x[-1], 0)))
    print(f'T {T}: (a) max dist in Z2_k ∪ p_k = {best:.4f} ({"independent" if best < T else "NOT independent"});  '
          f'(b) max over configurations of min_k |y - c_k| = {bestb:.4f} ({"a point can be T-far from Z2 of all 3 contacts" if bestb >= T else "no point is T-far from Z2 of all 3"})', flush=True)
