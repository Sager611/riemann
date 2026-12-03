"""ple4d.py (agent sep4): condition D of PLE4 (and D+ with env PLUS=1: the dead point is also at distance >= T from a north-cap
point u, t(u) > beta, i.e. it has lost the free colour too).  Condition D of PLE4: a 'dead' cap point y (|t_y| > beta) sees frozen slab points of all four cells at distance
in [T, 1] (z_a in cell a, |t(z_a)| <= beta, all pairwise <= 1, all in Omega4).  D holds iff every such y has |t_y| > 1/2 (then dead
points of opposite caps are > 1 apart and never coexist).  We MINIMISE |t_y| (= -t_y with y in the south cap) over such 5-point
configurations; D holds iff the minimum is > 1/2.  numerical (SLSQP multi-start).
Usage: ple4d.py T DB NSTART CONF.json ...   (beta = beta0 + DB, beta0 = sqrt(r - T^2/4))"""
import sys, json, os
import numpy as np
from scipy.optimize import minimize
T = float(sys.argv[1]); DB = float(sys.argv[2]); NS = int(sys.argv[3]); rng = np.random.default_rng(31)
for f in sys.argv[4:]:
    J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r']); N = np.linalg.svd(P)[2][3]
    beta = np.sqrt(max(r - T * T / 4, 0)) + DB
    omega = lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]
    cell = lambda x, a: np.array([x @ P[a] - x @ P[b] for b in range(4) if b != a])
    PLUS = os.environ.get('PLUS', '0') == '1'
    def cons(w):
        y = w[:4]; Z = w[4:20].reshape(4, 4)
        out = [omega(y), [-beta - y @ N]]
        if PLUS:
            u = w[20:24]
            out += [omega(u), [u @ N - beta], [((y - u) ** 2).sum() - T * T, 1 - ((y - u) ** 2).sum()]]
            out += [[1 - ((u - Z[a]) ** 2).sum()] for a in range(4)]
        for a in range(4):
            out += [omega(Z[a]), [beta - abs(Z[a] @ N)], cell(Z[a], a), [((y - Z[a]) ** 2).sum() - T * T, 1 - ((y - Z[a]) ** 2).sum()]]
            for b in range(a):
                out.append([1 - ((Z[a] - Z[b]) ** 2).sum()])
        return np.concatenate([np.atleast_1d(np.array(o, float)) for o in out])
    best = 9.0; wit = None; nfeas = 0
    for s in range(NS):
        w0 = rng.normal(size=24) * 0.3; w0[:4] = -abs(w0[:4])
        res = minimize(lambda w: w[:4] @ N, w0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 1500, 'ftol': 1e-12})
        if cons(res.x).min() >= -1e-8:
            nfeas += 1
            v = float(-(res.x[:4] @ N))
            if v < best:
                best = v; wit = res.x
    out = {'plus': PLUS, 'conf': os.path.basename(f)[:-5], 'r': round(r, 4), 'T': T, 'beta': round(float(beta), 4), 'feasible_starts': nfeas,
           'min_dead_depth': round(best, 5) if wit is not None else None, 'D': bool(wit is None or best > 0.5)}
    if wit is not None:
        out['witness'] = [round(float(t), 4) for t in wit]
    print(json.dumps(out), flush=True)
