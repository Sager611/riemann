#!/usr/bin/env python3
"""jung8: extended band region R(sigma) = P_1 ∩ W ∩ {-sigma <= s <= (2/3) mu_1} (Delta+-cell of v_1 extended below H by
a slab of depth sigma, including deep points).  Max |x-y| over R x R.  Usage: bandext.py starts seed sigma1 ..."""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed = int(sys.argv[1]), int(sys.argv[2]); sigs = [float(a) for a in sys.argv[3:]]; rng = np.random.default_rng(seed)
def W(m, s): return 1 + 2 * m - m @ m - 2 * s * s
def cell1(m): return m[0] - m[1:]
for sig in sigs:
    def g(z):
        m1, s1, m2, s2 = z[:8], z[8], z[9:17], z[17]
        return np.r_[W(m1, s1), W(m2, s2), cell1(m1), cell1(m2), s1 + sig, s2 + sig, (2/3) * m1[0] - s1, (2/3) * m2[0] - s2]
    cons = [{'type': 'eq', 'fun': lambda z: np.r_[z[:8].sum() - 1, z[9:17].sum() - 1]}, {'type': 'ineq', 'fun': g}]
    best = (0, None)
    for st in range(NS):
        def rp():
            m = rng.dirichlet(np.ones(8) * rng.uniform(0.3, 3)); m[0] += rng.uniform(0, 0.5); m /= m.sum()
            i = np.argmax(m); m[[0, i]] = m[[i, 0]]; return m
        m1, m2 = rp(), rp()
        z0 = np.r_[m1, rng.uniform(-sig, (2/3) * m1[0]), m2, rng.uniform(-sig, (2/3) * m2[0])]
        r = minimize(lambda z: -(((z[:8] - z[9:17]) ** 2).sum() / 2 + (z[8] - z[17]) ** 2), z0, constraints=cons,
                     method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
        z = r.x
        if np.min(g(z)) >= -1e-9 and -r.fun > best[0]: best = (-r.fun, z)
    v, z = best
    print(json.dumps({'sigma': sig, 'max_dist': round(float(np.sqrt(v)), 6), 's': [round(float(z[8]), 4), round(float(z[17]), 4)],
                      'mu_x': np.round(z[:8], 3).tolist(), 'mu_y': np.round(z[9:17], 3).tolist()}), flush=True)
