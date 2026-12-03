"""wcheck.py (agent t4dep): numerical sanity check and sharpness of Lemmas W' and W2' on type regions
Omega_F = {x : |x|^2 <= r, |x - p_a| <= 1 for all a, |x - p_b| >= T for b in F}, q_F = sum_{b in F} lam_b p_b, Lambda_F = sum_{b in F} lam_b:
  W'  : Omega_F nonempty                      =>  Lambda_F (T^2 - 2r) <= 2 sqrt(r) |q_F|
  W2' : Omega_F has a pair at distance >= T   =>  Lambda_F (T^2 - 2r) <= 2 sqrt(r - T^2/4) |q_F|
Numerics: multistart SLSQP (feasibility of Omega_F; max distance of a pair).  Usage: wcheck.py T NAME|conf.json ..."""
import sys, os, json, itertools
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
T = float(sys.argv[1]); names = sys.argv[2:]; rng = np.random.default_rng(9)
def confs():
    for nm in names:
        if nm.endswith('.json'):
            J = json.load(open(nm)); yield os.path.basename(nm), np.array(J['P'], float), float(J['r'])
    for B in blockers.load_all():
        if B['name'] in names: yield B['name'], B['Xf'][:5], B['rf']
S = {'W_empty': 0, 'num_nonempty': 0, 'W_viol': 0, 'W2_indep': 0, 'num_far': 0, 'W2_viol': 0, 'n': 0}
for nm, P, r in confs():
    lam = np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0]); R = np.sqrt(r); row = []
    for k in (1, 2, 3, 4):
        for F in itertools.combinations(range(5), k):
            LF = lam[list(F)].sum(); q = np.linalg.norm(lam[list(F)] @ P[list(F)])
            Wempty = LF * (T * T - 2 * r) > 2 * R * q; W2ind = LF * (T * T - 2 * r) > 2 * np.sqrt(r - T * T / 4) * q
            def cons(z):
                x, y = z[:4], z[4:]; c = [r - x @ x, r - y @ y, 1 - ((x - P) ** 2).sum(1), 1 - ((y - P) ** 2).sum(1)]
                c += [np.array([((x - P[a]) ** 2).sum() - T * T for a in F]), np.array([((y - P[a]) ** 2).sum() - T * T for a in F])]
                c.append(np.array([1 - ((x - y) ** 2).sum()]))
                return np.concatenate([np.atleast_1d(v) for v in c])
            best = -1
            for st in range(8):
                z0 = rng.normal(size=8); z0[:4] *= R / np.linalg.norm(z0[:4]); z0[4:] *= R / np.linalg.norm(z0[4:])
                res = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 300})
                if cons(res.x).min() > -1e-8: best = max(best, np.sqrt(-res.fun))
            nonempty = best >= 0; farpair = best >= T
            S['n'] += 1; S['W_empty'] += Wempty; S['num_nonempty'] += nonempty; S['W_viol'] += Wempty and nonempty
            S['W2_indep'] += W2ind; S['num_far'] += farpair; S['W2_viol'] += W2ind and farpair
            if (Wempty and nonempty) or (W2ind and farpair): print('VIOLATION', nm, F, LF, q, best)
            row.append((k, nonempty, Wempty, farpair, W2ind))
    msg = ' '.join('|F|=%d: nonempty %d (W\' proves empty %d), far pair %d (W2\' proves none %d);' % (k, sum(1 for t in row if t[0] == k and t[1]), sum(1 for t in row if t[0] == k and t[2]),
                   sum(1 for t in row if t[0] == k and t[3]), sum(1 for t in row if t[0] == k and t[4])) for k in (1, 2, 3, 4))
    ne2 = [t for t in row if t[0] >= 2 and t[1]]
    print('%-20s r %.4f %s  [|F|>=2: nonempty %d, of which W2\' proves far-pair-free %d, numerical far pair %d]' % (nm, r, msg, len(ne2), sum(1 for t in ne2 if t[4]), sum(1 for t in ne2 if t[3])), flush=True)
print(json.dumps({k: int(v) for k, v in S.items()}))
