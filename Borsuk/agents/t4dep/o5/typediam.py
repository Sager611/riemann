"""typediam.py (agent t4dep): numerical DIAMETER of the far-contact type regions Omega_F = {x in Omega5 : |x - p_a| >= T for a in F}
(F = set of contacts the point is near-diametral to), for |F| = 1..4, by multistart SLSQP on pairs (a LOWER bound of the true diameter).
If diam(Omega_F) < T, points of type ⊇ F are pairwise NOT near-diametral (an independent set of G_T).  Usage: typediam.py T NAME [NAME ...]"""
import sys, os, itertools
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
T = float(sys.argv[1]); names = sys.argv[2:]; rng = np.random.default_rng(1)
import json
def confs():
    for nm in names:
        if nm.endswith('.json'):
            J = json.load(open(nm)); yield {'name': os.path.basename(nm), 'Xf': np.array(J['P'], float), 'rf': float(J['r'])}
    for B in blockers.load_all():
        if B['name'] in names: yield B
for B in confs():
    P = B['Xf'][:5]; r = B['rf']; R = np.sqrt(r); out = {}
    for k in (1, 2, 3, 4):
        for F in itertools.combinations(range(5), k):
            def cons(z):
                x, y = z[:4], z[4:]; c = [r - x @ x, r - y @ y, 1 - ((x - P) ** 2).sum(1), 1 - ((y - P) ** 2).sum(1)]
                c += [np.array([((x - P[a]) ** 2).sum() - T * T for a in F]), np.array([((y - P[a]) ** 2).sum() - T * T for a in F])]
                c.append(np.array([1 - ((x - y) ** 2).sum()]))   # the pair itself must be compatible (<= 1)
                return np.concatenate([np.atleast_1d(v) for v in c])
            best = -1
            for st in range(12):
                z0 = rng.normal(size=8); z0[:4] *= R / np.linalg.norm(z0[:4]); z0[4:] *= R / np.linalg.norm(z0[4:])
                res = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 400})
                if cons(res.x).min() > -1e-8: best = max(best, np.sqrt(-res.fun))
            out[F] = best
    Dc = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)); dmin = Dc[np.triu_indices(5, 1)].min()
    big3 = [(F, round(float(v), 4), round(float(min(Dc[a, b] for a, b in itertools.combinations(F, 2))), 4)) for F, v in out.items() if len(F) == 3 and v >= T]
    print(B['name'], 'r %.4f T %.2f min contact distance %.4f; |F|=3 regions with diam >= T (F, diam, min contact dist within F): %s' % (B['rf'], T, dmin, big3))
    for k in (1, 2, 3, 4):
        vals = {F: v for F, v in out.items() if len(F) == k}
        feas = [v for v in vals.values() if v >= 0]
        print('   |F|=%d: regions nonempty %d/%d; diameter max %.4f min %.4f; # with diam >= T: %d' % (k, len(feas), len(vals), max(feas, default=-1), min(feas, default=-1), sum(v >= T for v in feas)))
