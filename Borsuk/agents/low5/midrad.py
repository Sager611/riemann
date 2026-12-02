"""midrad.py — far-pair midpoint radius of Omega5 (agent low5). NUMERICAL. rho_mid(P) = max{|(x+y)/2| : x, y in Omega5, |x-y| >= 1}.
If rho_mid < 1/sqrt(20) = 0.2236, central simplex cones with apex o and ANY rotation split every K with these contacts (Lemma A).
Usage: midrad.py r nconf seed"""
import numpy as np, sys, json
sys.path.insert(0, '.')
from geom5 import regular_config
from bulkmap import sample_configs, dist_boundary
from scipy.optimize import minimize
r = float(sys.argv[1]); NC = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
def rho_mid(P, nstart=40):
    best = 0
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[r - z[:4] @ z[:4], r - z[4:] @ z[4:], 1 - ((z[:4] - P) ** 2).sum(1), 1 - ((z[4:] - P) ** 2).sum(1), ((z[:4] - z[4:]) ** 2).sum() - 1]}]
    for s in range(nstart):
        u = rng.normal(size=4); u /= np.linalg.norm(u); v = rng.normal(size=4); v -= (v @ u) * u; v /= np.linalg.norm(v)
        z0 = np.r_[0.15 * u + 0.5 * v, 0.15 * u - 0.5 * v]
        res = minimize(lambda z: -((z[:4] + z[4:]) ** 2).sum() / 4, z0, method='SLSQP', constraints=cons, options={'maxiter': 300, 'ftol': 1e-13})
        if min(cons[0]['fun'](res.x)) > -1e-9: best = max(best, np.sqrt(-res.fun))
    return best
out = {'r': r, 'generic_bound': float(np.sqrt(r - 0.25)), 'regular': round(rho_mid(regular_config(r)), 5)}
vals = []
for P in sample_configs(r, NC, rng):
    vals.append((round(rho_mid(P), 5), round(dist_boundary(P)[0], 4)))
out['random_max'] = max(v[0] for v in vals) if vals else None; out['random'] = sorted(vals)[-5:]
print(json.dumps(out), flush=True)
