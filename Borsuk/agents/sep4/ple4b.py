"""ple4b.py (agent sep4): rule PLE4'(beta): frozen exterior = slab S = {|t| <= beta} coloured by nearest contact (0..3) + north cap
P+ = {t > beta} coloured 4 (independent when beta > beta0 = sqrt(r - T^2/4)); patch = south cap P- (independent), each y in P- takes any
colour not used by a frozen point at distance >= T.  PLE4' fails on X only if some y in P- sees, at distance in [T, 1], frozen points
of all five colours: z_0..z_3 in S (z_a in cell a) and u in P+.  C3+: maximise min(|y - u|, |y - z_a|) over admissible such 6-point
configurations (all pairwise <= 1, all in Omega4); C3+ holds iff the max is < T.  numerical (SLSQP multi-start).
Usage: ple4b.py T DB NSTART CONF.json ...  (beta = beta0 + DB)"""
import sys, json, os
import numpy as np
from scipy.optimize import minimize
T = float(sys.argv[1]); DB = float(sys.argv[2]); NS = int(sys.argv[3]); rng = np.random.default_rng(29)
for f in sys.argv[4:]:
    J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r']); N = np.linalg.svd(P)[2][3]
    beta = np.sqrt(max(r - T * T / 4, 0)) + DB
    omega = lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]
    cell = lambda x, a: np.array([x @ P[a] - x @ P[b] for b in range(4) if b != a])
    def cons(w):
        y, u = w[:4], w[4:8]; Z = w[8:24].reshape(4, 4); s = w[24]
        pts = [y, u] + list(Z)
        out = [omega(p) for p in pts]
        out.append([-beta - y @ N, u @ N - beta, ((y - u) ** 2).sum() - s])
        for a in range(4):
            out += [[beta - abs(Z[a] @ N)], cell(Z[a], a), [((y - Z[a]) ** 2).sum() - s]]
        for i in range(6):
            for j in range(i):
                out.append([1 - ((pts[i] - pts[j]) ** 2).sum()])
        return np.concatenate([np.atleast_1d(np.array(o, float)) for o in out])
    best = 0.0; wit = None
    for s in range(NS):
        w0 = np.r_[rng.normal(size=24) * 0.3, 0.5]
        res = minimize(lambda w: -w[24], w0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 1500, 'ftol': 1e-12})
        if cons(res.x).min() >= -1e-8 and res.x[24] > best:
            best = float(res.x[24]); wit = res.x
    out = {'conf': os.path.basename(f)[:-5], 'r': round(r, 4), 'T': T, 'beta': round(float(beta), 4), 'C3plus_max_min_dist': round(float(np.sqrt(max(best, 0))), 5),
           'C3plus': bool(np.sqrt(max(best, 0)) < T)}
    if wit is not None:
        out['witness_t'] = [round(float(wit[k * 4:(k + 1) * 4] @ N), 3) for k in range(6)]
    print(json.dumps(out), flush=True)
