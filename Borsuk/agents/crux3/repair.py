#!/usr/bin/env python3
"""repair.py (agent crux3): targeted UM adversary.  Given a band-UNSAT core S (finite S in Omega4 whose band graph [T0, 1] is not
5-colourable; S has over-unit pairs, so it is not admissible), try to MOVE the points so that the set becomes admissible
(all pairs <= 1, inside Omega4, contacts added) while every original band edge keeps distance >= T.  Success = an admissible crux4
set whose far graph at T contains the 6-chromatic core graph => T* >= T (exact-able).  Penalty method, L-BFGS-B, analytic gradient.
Usage: repair.py CORE.npy T0 T1,T2,... OUTPREFIX [ITERS]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
S0 = np.load(sys.argv[1])[:, :4]; T0 = float(sys.argv[2]); Ts = [float(t) for t in sys.argv[3].split(',')]; OUT = sys.argv[4]
ITERS = int(sys.argv[5]) if len(sys.argv) > 5 else 20000
Q = np.c_[np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / 3, np.zeros(4)]; r = 1 / 3
n = len(S0); nn = (S0 * S0).sum(1); D2 = nn[:, None] + nn[None] - 2 * S0 @ S0.T
iu = np.triu_indices(n, 1); band = (D2[iu] >= T0 * T0) & (D2[iu] <= 1.0)
EA, EB = iu[0][band], iu[1][band]; PA, PB = iu[0], iu[1]
print(json.dumps({'n': n, 'band_edges': int(band.sum()), 'over_unit': int((D2[iu] > 1).sum())}), flush=True)
def f(w, T, marg):
    X = w.reshape(n, 4); g = np.zeros_like(X); val = 0.0
    d = X[PA] - X[PB]; d2 = (d * d).sum(1); ex = np.maximum(d2 - (1 - marg) ** 2, 0)          # all pairs <= 1 - marg
    val += (ex ** 2).sum(); gg = (4 * ex)[:, None] * d; np.add.at(g, PA, gg); np.add.at(g, PB, -gg)
    d = X[EA] - X[EB]; d2 = (d * d).sum(1); sh = np.maximum((T + marg) ** 2 - d2, 0)           # band edges >= T + marg
    val += (sh ** 2).sum(); gg = (-4 * sh)[:, None] * d; np.add.at(g, EA, gg); np.add.at(g, EB, -gg)
    n2 = (X * X).sum(1); ex = np.maximum(n2 - (r - marg), 0); val += (ex ** 2).sum(); g += (4 * ex)[:, None] * X   # |x|^2 <= r
    for q in Q:
        d = X - q; d2 = (d * d).sum(1); ex = np.maximum(d2 - (1 - marg) ** 2, 0); val += (ex ** 2).sum(); g += (4 * ex)[:, None] * d
    ex = np.maximum(X[:, 3] - (0.5 - marg), 0); val += (ex ** 2).sum(); g[:, 3] += 2 * ex
    return val * 1e6, g.ravel() * 1e6
res_all = []
X = S0.copy()
for T in Ts:
    t0 = time.time()
    res = minimize(f, X.ravel(), args=(T, 2e-6), jac=True, method='L-BFGS-B', options={'maxiter': ITERS, 'maxfun': 2 * ITERS, 'ftol': 1e-30, 'gtol': 1e-14})
    Y = res.x.reshape(n, 4); A = np.vstack([Q, Y]); nn2 = (A * A).sum(1); DD = nn2[:, None] + nn2[None] - 2 * A @ A.T
    maxd = float(np.sqrt(DD.max())); mind_band = float(np.sqrt(((Y[EA] - Y[EB]) ** 2).sum(1).min()))
    inside = float(max((Y * Y).sum(1).max() - r, max(((Y - q) ** 2).sum(1).max() - 1 for q in Q), Y[:, 3].max() - 0.5))
    ok = maxd <= 1.0 and mind_band >= T and inside <= 0
    out = {'T': T, 'penalty': float(res.fun), 'maxdist': maxd, 'min_band_edge': mind_band, 'inside_violation': inside, 'admissible_and_edges_kept': ok,
           'moved_max': float(np.abs(Y - S0).max()), 'sec': round(time.time() - t0, 1)}
    print(json.dumps(out), flush=True); res_all.append(out)
    if ok: np.save('%s_T%s.npy' % (OUT, T), Y); X = Y
json.dump(res_all, open(OUT + '.json', 'w'))
