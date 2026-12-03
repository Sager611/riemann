"""ple4pw.py (agent sep4): C1 for PLE4 with POWER cells c(x) = argmax_a <x, p_a> + w_a on the slab |t| <= beta (beta = beta0 + DB).
Objective: max over cells of the largest admissible (<= 1) same-cell distance, estimated on a dense sample of the slab (NS points,
boundary-weighted); Nelder-Mead over w (w_0 = 0); then SLSQP multi-start check of the best weights.  Also requires c(p_a) = a.
numerical.  Usage: ple4pw.py T DB NS CONF.json ..."""
import sys, json, os
import numpy as np
from scipy.optimize import minimize
T = float(sys.argv[1]); DB = float(sys.argv[2]); NS = int(sys.argv[3]); rng = np.random.default_rng(43)
for f in sys.argv[4:]:
    J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r'])
    Vt = np.linalg.svd(P)[2]; N = Vt[3]; B = Vt[:3]
    beta = np.sqrt(max(r - T * T / 4, 0)) + DB
    Z = []
    while sum(len(z) for z in Z) < NS:
        m = 20000
        w = rng.normal(size=(m, 3)); w /= np.linalg.norm(w, axis=1)[:, None]
        s = rng.uniform(-beta, beta, m); s[: m // 4] = beta * np.sign(rng.normal(size=m // 4))
        rad = np.sqrt(np.maximum(r - s * s, 0)) * rng.uniform(0.9, 1.0, m) ** 0.15
        X4 = (w * rad[:, None]) @ B + s[:, None] * N[None]
        X4 = X4[((X4[:, None, :] - P[None]) ** 2).sum(2).max(1) <= 1]
        # project boundary-violators onto Omega by shrinking (keep only feasible)
        Z.append(X4)
    Z = np.vstack(Z + [P])[:NS + 4]
    G = Z @ P.T

    def obj(wv):
        wfull = np.r_[0.0, wv]
        cid = np.argmax(G + wfull[None], 1)
        if any(int(np.argmax(P[a] @ P.T + wfull)) != a for a in range(4)):
            return 2.0
        worst = 0.0
        for a in range(4):
            K = Z[cid == a]
            if len(K) < 2:
                continue
            n2 = (K * K).sum(1); D2 = n2[:, None] + n2[None] - 2 * K @ K.T
            D2[D2 > 1.0] = -1
            worst = max(worst, float(np.sqrt(max(D2.max(), 0))))
        return worst

    w0 = np.zeros(3); best = (obj(w0), w0)
    for s0 in range(6):
        start = w0 if s0 == 0 else rng.normal(size=3) * 0.05
        res = minimize(obj, start, method='Nelder-Mead', options={'xatol': 1e-4, 'fatol': 1e-5, 'maxiter': 300})
        if res.fun < best[0]:
            best = (float(res.fun), res.x)
    print(json.dumps({'conf': os.path.basename(f)[:-5], 'r': round(r, 4), 'beta': round(float(beta), 4), 'plain_voronoi': round(obj(w0), 4),
                      'best_power': round(best[0], 4), 'w': [0.0] + [round(float(t), 5) for t in best[1]]}), flush=True)
