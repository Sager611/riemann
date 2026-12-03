"""w2check.py (agent t4dep): numerical sanity check of Lemma W2 (a near-diametral pair inside the type region Omega_F forces
Lambda_F <= g(r,T) = sqrt(r(r - T^2/4)) / ((T^2 - 2r)/2 + sqrt(r(r - T^2/4)))): for every configuration and |F| = 2, 3, compute the
numerical diameter of Omega_F (multistart SLSQP, a lower bound) and report violations (diam >= T while Lambda_F > g) and coverage.
Usage: w2check.py T NAME|conf.json ..."""
import sys, os, json, itertools
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
T = float(sys.argv[1]); names = sys.argv[2:]; rng = np.random.default_rng(5)
def confs():
    for nm in names:
        if nm.endswith('.json'):
            J = json.load(open(nm)); yield os.path.basename(nm), np.array(J['P'], float), float(J['r'])
    for B in blockers.load_all():
        if B['name'] in names: yield B['name'], B['Xf'][:5], B['rf']
tot = viol = cert = 0
for nm, P, r in confs():
    lam = np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0]); R = np.sqrt(r)
    g = np.sqrt(r * (r - T * T / 4)) / ((T * T - 2 * r) / 2 + np.sqrt(r * (r - T * T / 4)))
    for k in (2, 3):
        for F in itertools.combinations(range(5), k):
            LF = lam[list(F)].sum()
            def cons(z):
                x, y = z[:4], z[4:]; c = [r - x @ x, r - y @ y, 1 - ((x - P) ** 2).sum(1), 1 - ((y - P) ** 2).sum(1)]
                c += [np.array([((x - P[a]) ** 2).sum() - T * T for a in F]), np.array([((y - P[a]) ** 2).sum() - T * T for a in F])]
                c.append(np.array([1 - ((x - y) ** 2).sum()]))
                return np.concatenate([np.atleast_1d(v) for v in c])
            best = -1
            for st in range(10):
                z0 = rng.normal(size=8); z0[:4] *= R / np.linalg.norm(z0[:4]); z0[4:] *= R / np.linalg.norm(z0[4:])
                res = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 400})
                if cons(res.x).min() > -1e-8: best = max(best, np.sqrt(-res.fun))
            tot += 1; cert += LF > g
            if best >= T and LF > g: viol += 1; print('VIOLATION', nm, F, LF, g, best)
    print('%-22s r %.4f g %.4f  triples with Lambda_F > g (W2 => independent): %d/10' % (nm, r, g, sum(lam[list(F)].sum() > g for F in itertools.combinations(range(5), 3))), flush=True)
print('checked %d type regions; W2 certifies independence of %d; numerical violations: %d' % (tot, cert, viol))
