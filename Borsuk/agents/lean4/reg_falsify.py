"""Falsification run for Lemma REG: maximise |x-y|^2 and Phi over cell ∩ balls (c-coordinates) with SLSQP, many starts."""
import numpy as np
from scipy.optimize import minimize
G = np.full((4, 4), 0.5) + 0.5 * np.eye(4)
def cons_point(off):
    cs = []
    for j in range(4):
        cs.append({'type': 'ineq', 'fun': lambda z, j=j: 0.5 - (G @ z[off:off+4])[j]})          # cell a_j >= 0
        cs.append({'type': 'ineq', 'fun': lambda z, j=j: 2 * (G @ z[off:off+4])[j] - z[off:off+4] @ G @ z[off:off+4]})  # ball v_j
    cs.append({'type': 'ineq', 'fun': lambda z: 1 - z[off:off+4] @ G @ z[off:off+4]})       # ball v_0
    return cs
rng = np.random.default_rng(3)
best = 0; bestz = None
cons = cons_point(0) + cons_point(4)
for _ in range(300):
    z0 = rng.uniform(-0.3, 0.6, 8)
    r = minimize(lambda z: -((z[:4]-z[4:]) @ G @ (z[:4]-z[4:])), z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
    if r.success and all(c['fun'](r.x) > -1e-9 for c in cons) and -r.fun > best:
        best = -r.fun; bestz = r.x
print('max |x-y|^2 found', best, ' 3-sqrt5 =', 3 - np.sqrt(5), ' bound 41/50 =', 41/50)
print('argmax c =', np.round(bestz[:4], 6), ' d =', np.round(bestz[4:], 6))
Phi = lambda c: c @ c - c.sum()**2 / 4 + 1.25 * (c.sum() - 0.44)**2
bp = 0
for _ in range(300):
    z0 = rng.uniform(-0.3, 0.6, 4)
    r = minimize(lambda z: -Phi(z), z0, constraints=cons_point(0), method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
    if r.success and all(c['fun'](r.x) > -1e-9 for c in cons_point(0)): bp = max(bp, -r.fun)
print('max Phi found', bp, ' bound 41/100')

