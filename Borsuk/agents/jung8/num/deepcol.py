#!/usr/bin/env python3
r"""jung8: for deep-bottom points y in E(sig) = W \ B(a+,1) ∩ {s <= -sig}, compute M_c(y) = max_{x in Q_c} |x-y|,
Q_0 = top apex cell ∩ Omega(Delta+) = {s >= (2/3) max mu, |x-a+| <= 1, x in W},  Q_j = C_j^+ ∩ Omega(Delta+) (= P_j ∩ {s <= (2/3) mu_j}
∩ B(a+,1) ∩ W).  Report min_c M_c(y) statistics and the argmin colour pattern.  Usage: deepcol.py npts starts seed sig"""
import sys, json, numpy as np
from scipy.optimize import minimize
NP, NS, seed, sig = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); rng = np.random.default_rng(seed)
def W(m, s): return 1 + 2 * m - m @ m - 2 * s * s
def dap(m, s): return (m @ m + 2 * s * s - 3 * s + 1) / 2
def sample_y():
    while True:
        m = rng.dirichlet(np.ones(8) * rng.uniform(0.2, 3)) + rng.normal(size=8) * rng.uniform(0, 0.15); m += (1 - m.sum()) / 8
        s = -rng.uniform(sig, 0.75)
        if np.min(W(m, s)) >= 0 and dap(m, s) > 1: return m, s
def Mc(ym, ys, c):
    def g(z):
        m, s = z[:8], z[8]
        out = list(W(m, s)) + [1 - dap(m, s)]
        if c == 0: out += list(s - (2 / 3) * m)
        else: out += list(m[c - 1] - np.delete(m, c - 1)) + [(2 / 3) * m[c - 1] - s]
        return np.array(out)
    best = 0
    for st in range(NS):
        m0 = rng.dirichlet(np.ones(8) * rng.uniform(0.3, 3))
        if c > 0: m0[c - 1] += rng.uniform(0, 0.5); m0 /= m0.sum(); k = np.argmax(m0); m0[[c - 1, k]] = m0[[k, c - 1]]
        s0 = rng.uniform(0, 0.75) if c == 0 else rng.uniform(-0.25, 0.4)
        r = minimize(lambda z: -(((z[:8] - ym) ** 2).sum() / 2 + (z[8] - ys) ** 2), np.r_[m0, s0],
                     constraints=[{'type': 'ineq', 'fun': g}, {'type': 'eq', 'fun': lambda z: np.atleast_1d(z[:8].sum() - 1)}],
                     method='SLSQP', options={'maxiter': 2000, 'ftol': 1e-14})
        if np.min(g(r.x)) >= -1e-9 and abs(r.x[:8].sum() - 1) < 1e-9: best = max(best, -r.fun)
    return np.sqrt(best)
res = []
for i in range(NP):
    ym, ys = sample_y()
    M = [Mc(ym, ys, c) for c in range(9)]
    res.append((min(M), int(np.argmin(M)), round(float(ys), 3), [round(float(x), 3) for x in M]))
res.sort(key=lambda r: -r[0])
print(json.dumps({'sigma': sig, 'npts': NP, 'worst_min_c_M': res[0][0], 'frac_min_lt_1': sum(r[0] < 1 for r in res) / NP}))
for r in res[:6]: print(json.dumps({'minM': round(float(r[0]), 4), 'argmin': r[1], 's_y': r[2], 'M': r[3]}))
