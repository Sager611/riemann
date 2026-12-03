"""slabc1.py (agent sep4): C1 test for a four-contact PLE ('frozen slab'): the slab S_beta = {x in Omega4 : |t| <= beta} (t = coordinate
along N, the normal of the contact 3-space V) coloured by the nearest contact (Voronoi in V).  C1 holds at level T iff no two points of
one cell are at distance in [T, 1].  We maximise |x - y| over x, y in one cell of S_beta with |x - y| <= 1 (SLSQP multi-start; numerical).
Usage: slabc1.py BETA CONF.json ..."""
import sys, json, os
import numpy as np
from scipy.optimize import minimize
BETA = float(sys.argv[1]); rng = np.random.default_rng(5)
for f in sys.argv[2:]:
    J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r'])
    Q, _ = np.linalg.qr(P.T)                   # columns span V (3 dims) -> complete to get N
    full = np.linalg.svd(P)[2]; N = full[3]   # null direction of the contacts = N
    best = {}
    for a in range(4):
        def cons(w):
            x, y = w[:4], w[4:]
            out = [r - x @ x, r - y @ y, 1 - (x - y) @ (x - y), BETA - abs(x @ N), BETA - abs(y @ N)]
            out += list(1 - ((x - P) ** 2).sum(1)) + list(1 - ((y - P) ** 2).sum(1))
            out += [(x @ P[a]) - (x @ P[b]) for b in range(4) if b != a] + [(y @ P[a]) - (y @ P[b]) for b in range(4) if b != a]
            return np.array(out)
        mx = 0.0
        for s in range(40):
            w0 = rng.normal(size=8) * 0.3
            res = minimize(lambda w: -((w[:4] - w[4:]) ** 2).sum(), w0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 600, 'ftol': 1e-12})
            if cons(res.x).min() >= -1e-9:
                mx = max(mx, float(np.sqrt(((res.x[:4] - res.x[4:]) ** 2).sum())))
        best[a] = round(mx, 5)
    print(json.dumps({'conf': os.path.basename(f)[:-5], 'r': round(r, 4), 'beta': BETA, 'max_cell_dist': best, 'C1_at_0.99': max(best.values()) < 0.99}), flush=True)
