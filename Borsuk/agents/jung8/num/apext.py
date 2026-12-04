#!/usr/bin/env python3
"""jung8: apex a_t = g + t e on the axis.  Omega_t = W ∩ B(a_t, 1).  Voronoi cells of V ∪ {a_t}.  For each t: max |x-y|
over the apex cell and over the cell of v_1 (multistart SLSQP).  Coordinates (mu, s); |x - a_t|^2 = |mu - 1/8|^2/2 + (s-t)^2;
|x - v_j|^2 = (|mu|^2 - 2 mu_j + 1)/2 + s^2.  Usage: apext.py starts seed t1 t2 ..."""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed = int(sys.argv[1]), int(sys.argv[2]); ts = [float(a) for a in sys.argv[3:]]
rng = np.random.default_rng(seed)
def dv(m, s): return (m @ m - 2 * m + 1) / 2 + s * s          # vector over j
def da(m, s, t): return ((m - 0.125) ** 2).sum() / 2 + (s - t) ** 2
def run(t, cell):
    def pc(off):
        def f(z):
            m, s = z[off:off + 8], z[off + 8]
            c = [1 - dv(m, s), [1 - da(m, s, t)]]
            if cell == 'apex': c.append(dv(m, s) - da(m, s, t))
            else:
                d = dv(m, s); c.append(d[1:] - d[0]); c.append([da(m, s, t) - d[0]])
            return np.concatenate([np.atleast_1d(np.asarray(x, float)) for x in c])
        return f
    cons = [{'type': 'eq', 'fun': lambda z: np.r_[z[:8].sum() - 1, z[9:17].sum() - 1]},
            {'type': 'ineq', 'fun': pc(0)}, {'type': 'ineq', 'fun': pc(9)}]
    best = (0, None)
    for st in range(NS):
        def rp():
            m = rng.dirichlet(np.ones(8) * rng.uniform(0.3, 3)); 
            if cell != 'apex': m[0] += rng.uniform(0, 0.6); m /= m.sum(); i = np.argmax(m); m[[0, i]] = m[[i, 0]]
            return m
        z0 = np.r_[rp(), rng.uniform(-0.7, 0.7), rp(), rng.uniform(-0.7, 0.7)]
        r = minimize(lambda z: -(((z[:8] - z[9:17]) ** 2).sum() / 2 + (z[8] - z[17]) ** 2), z0, constraints=cons,
                     method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
        z = r.x
        if all(np.min(c['fun'](z)) >= -1e-9 for c in cons if c['type'] == 'ineq') and -r.fun > best[0]: best = (-r.fun, z)
    v, z = best
    return {'t': t, 'cell': cell, 'max_dist': round(float(np.sqrt(v)), 5), 's_x': round(float(z[8]), 4), 's_y': round(float(z[17]), 4),
            'mu_x': np.round(z[:8], 3).tolist(), 'mu_y': np.round(z[9:17], 3).tolist()}
for t in ts:
    for cell in ('apex', 'v1'): print(json.dumps(run(t, cell)), flush=True)
