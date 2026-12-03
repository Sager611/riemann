"""struct4.py (agent sep4): numerical structure of SEP4 lists on Open4 configurations (numerical; SLSQP multi-start).
Per configuration: weights; heavy contacts (lambda_a >= 1 - 2r/T^2, the only ones that can carry 2-lists {4, a});
for every set F of far contacts (|F| = 2, 3): is X_F = {x in Omega4 : |x - p_b| >= T for b in F} non-empty, and its diameter
(max |x - y| over X_F, multi-start) -- diam X_F < T means points with the same far set F are pairwise non-adjacent in G_T.
Usage: struct4.py T CONF.json ..."""
import sys, json, itertools, os
import numpy as np
from scipy.optimize import minimize
T = float(sys.argv[1]); rng = np.random.default_rng(3)
for f in sys.argv[2:]:
    J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r']); lam = np.array(J['weights'])
    heavy = [a for a in range(4) if lam[a] >= 1 - 2 * r / T ** 2]
    out = {'conf': os.path.basename(f)[:-5], 'r': round(r, 4), 'w': np.round(lam, 3).tolist(), 'heavy': heavy}
    for k in (2, 3):
        for F in itertools.combinations(range(4), k):
            def cons_of(z):
                return np.concatenate([((z - P[list(F)]) ** 2).sum(1) - T * T, 1 - ((z - P) ** 2).sum(1), [r - z @ z]])
            # feasibility + diameter: maximise |x - y|^2 over x, y in X_F
            best = -1.0
            for s in range(12):
                z0 = rng.normal(size=8) * 0.4
                cons = [{'type': 'ineq', 'fun': lambda w: cons_of(w[:4])}, {'type': 'ineq', 'fun': lambda w: cons_of(w[4:])}]
                res = minimize(lambda w: -((w[:4] - w[4:]) ** 2).sum(), z0, method='SLSQP', constraints=cons, options={'maxiter': 500})
                w = res.x
                if min(cons_of(w[:4]).min(), cons_of(w[4:]).min()) >= -1e-7:
                    best = max(best, float(np.sqrt(((w[:4] - w[4:]) ** 2).sum())))
            out['diam_' + ''.join(map(str, F))] = round(best, 4) if best >= 0 else 'empty?'
    print(json.dumps(out), flush=True)
