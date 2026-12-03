"""bipcheck.py (agent t4dep): Lemma-candidate BIP(F): every near-diametral pair inside a 3-far type region Omega_F crosses the hyperplane
span(p_F) (sides s = <x, e> > 0 / < 0, e the unit normal of span(p_F) in R^4); then G_T restricted to Omega_F is bipartite, so no odd
near-diametral cycle of same-list points exists.  Numerics: for each F with |F| = 3, the max distance of a pair x, y in Omega_F (all pairs
<= 1) on the SAME side (both s >= 0, or both s <= 0), and overall; multistart SLSQP (lower bounds).  Usage: bipcheck.py T NAME|conf.json ..."""
import sys, os, json, itertools
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
T = float(sys.argv[1]); names = sys.argv[2:]; rng = np.random.default_rng(4)
def confs():
    for nm in names:
        if nm.endswith('.json'):
            J = json.load(open(nm)); yield os.path.basename(nm), np.array(J['P'], float), float(J['r'])
    for B in blockers.load_all():
        if B['name'] in names: yield B['name'], B['Xf'][:5], B['rf']
for nm, P, r in confs():
    R = np.sqrt(r); res_all = []
    for F in itertools.combinations(range(5), 3):
        e = np.linalg.svd(P[list(F)])[2][-1]
        def run(sgn):
            best = -1
            for st in range(10):
                z0 = rng.normal(size=8); z0[:4] *= R / np.linalg.norm(z0[:4]); z0[4:] *= R / np.linalg.norm(z0[4:])
                def cons(z):
                    x, y = z[:4], z[4:]; c = [r - x @ x, r - y @ y, 1 - ((x - P) ** 2).sum(1), 1 - ((y - P) ** 2).sum(1),
                                              ((x - P[list(F)]) ** 2).sum(1) - T * T, ((y - P[list(F)]) ** 2).sum(1) - T * T, [1 - ((x - y) ** 2).sum()]]
                    if sgn: c += [[sgn * (x @ e)], [sgn * (y @ e)]]
                    return np.concatenate([np.atleast_1d(np.asarray(a, float)) for a in c])
                res = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 300})
                if cons(res.x).min() > -1e-8: best = max(best, float(np.sqrt(-res.fun)))
            return best
        tot = run(0)
        if tot < T: continue
        same = max(run(1), run(-1)); res_all.append((F, round(tot, 4), round(same, 4)))
    print('%-24s r %.4f  3-far regions with a far pair: (F, max pair, max SAME-SIDE pair): %s  => BIP %s' % (nm, r, res_all, all(s < T for _, _, s in res_all)), flush=True)
