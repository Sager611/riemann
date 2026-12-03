"""tmpl.py (agent t4dep): realise a LIST-CRITICAL TEMPLATE geometrically: graph H on non-contact points, each with a prescribed far-contact
set F_v (its SEP-1 list is [5] - F_v exactly), H's edges near-diametral (>= T), every pair <= 1, all in Omega5.  Template K24: u, v with
lists {a,b}, {c,d}; w's with lists {a,c},{a,d},{b,c},{b,d}; edges u-w, v-w (the classic non-2-choosable K_{2,4}).  If realised, SEP-1
fails on contacts + these 6 points.  SLSQP multistart over the 5! relabellings.  Usage: tmpl.py NAME T NSTART"""
import sys, os, itertools, json
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
from sep import analyse
NAME, T, NST = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
B = next(b for b in blockers.load_all() if b['name'] == NAME); P = B['Xf'][:5]; r = B['rf']; R = np.sqrt(r); rng = np.random.default_rng(2)
dl = 1e-4; found = None
for perm in itertools.permutations(range(5)):
    a, b, c, d, e = perm
    if a > b or c > d or a > c: continue      # symmetry of the template
    lists = [{a, b}, {c, d}, {a, c}, {a, d}, {b, c}, {b, d}]; Fs = [set(range(5)) - Lv for Lv in lists]
    edges = [(0, k) for k in range(2, 6)] + [(1, k) for k in range(2, 6)]
    def cons(z):
        X = z.reshape(6, 4); out = [r - 1e-9 - (X ** 2).sum(1), (1 - ((X[:, None] - P[None]) ** 2).sum(2)).ravel()]
        for i in range(6):
            dd = ((X[i] - P) ** 2).sum(1)
            out.append(np.array([dd[q] - T * T for q in Fs[i]] + [T * T - dl - dd[q] for q in lists[i]]))
        D2 = ((X[:, None] - X[None]) ** 2).sum(2); iu = np.triu_indices(6, 1); out.append(1 - D2[iu])
        out.append(np.array([D2[i, j] - T * T for i, j in edges]))
        return np.concatenate(out)
    for st in range(NST):
        X0 = rng.normal(size=(6, 4)); X0 *= R * 0.97 / np.linalg.norm(X0, axis=1, keepdims=True)
        res = minimize(lambda z: 0.0, X0.ravel(), method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 600})
        if cons(res.x).min() > -1e-9: found = (perm, res.x.reshape(6, 4)); break
    if found: break
if found:
    Xs = np.vstack([P, found[1]]); rec = analyse('K24', Xs, T); os.environ['SC_MERGE'] = '0.5'; rec2 = analyse('K24', Xs, T)
    print(json.dumps({'conf': NAME, 'T': T, 'K24_realised': True, 'perm': found[0], 'SEP1_ok': rec['SEP1_ok'], 'SEP1c_ok': rec2['SEP1_ok']}))
else:
    print(json.dumps({'conf': NAME, 'T': T, 'K24_realised': False}))
