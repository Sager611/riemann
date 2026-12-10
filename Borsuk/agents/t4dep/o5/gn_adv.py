"""gn_adv.py (agent t4dep): targeted adversary against the GREEDY rule GN (contacts precoloured; points processed by decreasing |x|; each
takes the free colour of its nearest allowed contact).  GN gets stuck at x if x's earlier (outer) near-diametral neighbours already use
every colour of L(x).  Search: x near-diametral exactly to the contacts in F; one outer neighbour y_c per colour c in L = [5] - F with
nearest contact c; all points pairwise <= 1, in Omega5.  Feasible => explicit set (contacts + x + y's) on which GN is stuck
(SEP-1 itself may still colour it: the check is reported).  NUMERICAL (SLSQP).  Usage: gn_adv.py NAME T NSTART"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, os, itertools, json
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
from sep import analyse
NAME, T, NST = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
B = next(b for b in blockers.load_all() if b['name'] == NAME); P = B['Xf'][:5]; r = B['rf']; R = np.sqrt(r); rng = np.random.default_rng(1)
dl = 1e-4
for k in range(0, 4):
    found = None
    for F in itertools.combinations(range(5), k):
        Lc = [c for c in range(5) if c not in F]; m = len(Lc)
        def cons(z):
            x = z[:4]; Y = z[4:].reshape(m, 4); out = [r - x @ x - 1e-9, r - (Y ** 2).sum(1) - 1e-9]
            out.append(1 - ((x - P) ** 2).sum(1)); out.append((1 - ((Y[:, None] - P[None]) ** 2).sum(2)).ravel())
            out.append(np.array([((x - P[a]) ** 2).sum() - T * T for a in F] + [T * T - dl - ((x - P[a]) ** 2).sum() for a in Lc]))
            dxy = ((Y - x) ** 2).sum(1); out.append(dxy - T * T); out.append(1 - dxy)
            out.append(np.sqrt((Y ** 2).sum(1)) - np.sqrt(x @ x) - dl)
            for i, c in enumerate(Lc):
                dc = ((Y[i] - P) ** 2).sum(1); out.append(np.array([dc[a] - dc[c] - dl for a in range(5) if a != c]))
            if m > 1:
                iu = np.triu_indices(m, 1); out.append(1 - ((Y[iu[0]] - Y[iu[1]]) ** 2).sum(1))
            return np.concatenate([np.atleast_1d(o) for o in out])
        for st in range(NST):
            x0 = rng.normal(size=4); x0 *= R * 0.9 / np.linalg.norm(x0)
            Y0 = np.array([-x0 * rng.uniform(0.9, 1.1) + rng.normal(scale=0.15, size=4) for _ in range(m)])
            z0 = np.r_[x0, Y0.ravel()]
            res = minimize(lambda z: 0.0, z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 500})
            if cons(res.x).min() > -1e-9:
                found = (F, res.x); break
        if found: break
    if found:
        F, z = found; Xs = np.vstack([P, z[:4], z[4:].reshape(-1, 4)]); rec = analyse('gn_cex', Xs, T)
        print(json.dumps({'conf': NAME, 'r': round(r, 5), 'F': list(F), 'GN_stuck_set_points': len(Xs), 'SEP1_ok_on_it': rec['SEP1_ok']}), flush=True)
        np.save((_paths_os.path.join(_paths_tmp(), 'gn_cex_%s_%d.npy')) % (NAME.replace('/', '_'), k), Xs)
    else:
        print(json.dumps({'conf': NAME, 'r': round(r, 5), '|F|': k, 'GN_stuck_pattern': 'not found'}), flush=True)
