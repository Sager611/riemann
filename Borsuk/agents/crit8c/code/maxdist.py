#!/usr/bin/env python3
"""Virtual-edge length of H3a (agent crit8c): for an edge e = uw, realisations of H - e as a diameter subgraph of R^d
(edges of H - e unit, all pairs <= 1, coincidences allowed) and the largest achievable |x_u - x_w|^2 =: mu2(e).
H is realisable iff some realisation of H - e has mu2 = 1.  Method: continuation in a target T: minimise
P_T = sum_{E-e}(s-1)^2 + sum_{non-edges and uw} max(s-1,0)^2 + max(T - s_uw, 0)^2, T = 0 -> 1 (warm starts) plus random
restarts at each T.  Reports, per T, the best P_T.  Usage: maxdist.py GRAPH.jsonl d u w STARTS SEED"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = [tuple(e) for e in rec['edges']]
d, u, w, starts, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
assert (min(u, w), max(u, w)) in set(E)
Ee = np.array([e for e in E if e != (min(u, w), max(u, w))]); Es = set(E)
NE = np.array([(a, b) for a in range(N) for b in range(a + 1, N) if (a, b) not in Es] + [(min(u, w), max(u, w))])
rng = np.random.default_rng(seed)
def make(T):
    def f(z):
        X = z.reshape(N, d); g = np.zeros_like(X)
        D = X[Ee[:, 0]] - X[Ee[:, 1]]; s = np.einsum('ij,ij->i', D, D); r = s - 1.0; val = r @ r
        G = (4 * r)[:, None] * D; np.add.at(g, Ee[:, 0], G); np.add.at(g, Ee[:, 1], -G)
        D2 = X[NE[:, 0]] - X[NE[:, 1]]; s2 = np.einsum('ij,ij->i', D2, D2); r2 = np.maximum(s2 - 1.0, 0); val += r2 @ r2
        G2 = (4 * r2)[:, None] * D2; np.add.at(g, NE[:, 0], G2); np.add.at(g, NE[:, 1], -G2)
        du = X[u] - X[w]; su = du @ du; r3 = max(T - su, 0.0); val += r3 * r3
        g[u] += -4 * r3 * du; g[w] += 4 * r3 * du
        return float(val), g.ravel()
    return f
opts = {'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-24, 'gtol': 1e-15}
Ts = [0.05 * k for k in range(1, 21)]
best_by_T = {}; t0 = time.time()
for st in range(starts):
    z = rng.normal(size=N * d) * 0.33
    for T in Ts:
        r = minimize(make(T), z, jac=True, method='L-BFGS-B', options=opts); z = r.x
        best_by_T[T] = min(best_by_T.get(T, np.inf), float(r.fun))
out = {'edge': [u, w], 'd': d, 'starts': starts, 'sec': round(time.time() - t0, 1),
       'best_P_by_T': {('%.2f' % T): float('%.3e' % best_by_T[T]) for T in Ts}}
feas = [T for T in Ts if best_by_T[T] < 1e-14]
out['max_T_feasible'] = max(feas) if feas else 0.0
print(json.dumps(out))
