#!/usr/bin/env python3
"""Is |x_u - x_w| forced to 0 in diameter-1 realisations of H - e (e = uw) in R^d?  Cold starts at fixed target T:
minimise P_T = sum_{E-e}(s-1)^2 + sum_{non-edges, uw} max(s-1,0)^2 + max(T - s_uw, 0)^2 [+ SEP repulsion on non-edges].
P_T = T^2 exactly <=> the best configuration has x_u = x_w.  Usage: forced.py GRAPH.jsonl d u w T STARTS SEED [SEP]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = [tuple(e) for e in rec['edges']]
d, u, w, T, starts, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
SEP = float(sys.argv[8]) if len(sys.argv) > 8 else 0.0
e0 = (min(u, w), max(u, w)); Es = set(E); assert e0 in Es
Ee = np.array([e for e in E if e != e0]); NE = np.array([(a, b) for a in range(N) for b in range(a + 1, N) if (a, b) not in Es] + [e0])
NEs = np.array([(a, b) for a in range(N) for b in range(a + 1, N) if (a, b) not in Es and (a, b) != e0])
def f(z):
    X = z.reshape(N, d); g = np.zeros_like(X)
    D = X[Ee[:, 0]] - X[Ee[:, 1]]; s = np.einsum('ij,ij->i', D, D); r = s - 1.0; val = r @ r
    G = (4 * r)[:, None] * D; np.add.at(g, Ee[:, 0], G); np.add.at(g, Ee[:, 1], -G)
    D2 = X[NE[:, 0]] - X[NE[:, 1]]; s2 = np.einsum('ij,ij->i', D2, D2); r2 = np.maximum(s2 - 1.0, 0); val += r2 @ r2
    G2 = (4 * r2)[:, None] * D2; np.add.at(g, NE[:, 0], G2); np.add.at(g, NE[:, 1], -G2)
    if SEP > 0:
        D3 = X[NEs[:, 0]] - X[NEs[:, 1]]; s3 = np.einsum('ij,ij->i', D3, D3); r4 = np.maximum(SEP * SEP - s3, 0); val += r4 @ r4
        G3 = (-4 * r4)[:, None] * D3; np.add.at(g, NEs[:, 0], G3); np.add.at(g, NEs[:, 1], -G3)
    du = X[u] - X[w]; su = du @ du; r3 = max(T - su, 0.0); val += r3 * r3
    g[u] += -4 * r3 * du; g[w] += 4 * r3 * du
    return float(val), g.ravel()
rng = np.random.default_rng(seed); vals = []; suw = []; t0 = time.time()
for st in range(starts):
    r = minimize(f, rng.normal(size=N * d) * 0.33, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-24, 'gtol': 1e-15})
    X = r.x.reshape(N, d); vals.append(float(r.fun)); suw.append(float(((X[u] - X[w]) ** 2).sum()))
vals = np.array(vals); suw = np.array(suw); i = int(np.argmin(vals))
print(json.dumps({'edge': [u, w], 'T': T, 'sep': SEP, 'starts': starts, 'best': float(vals[i]), 'suw_at_best': float(suw[i]),
                  'frac_suw_zero': float(np.mean(suw < 1e-10)), 'max_suw_among_P<T^2+1e-9': float(max([s for v, s in zip(vals, suw) if v < T * T + 1e-9] + [0])),
                  'n_below_T2': int(np.sum(vals < T * T - 1e-12)), 'sec': round(time.time() - t0, 1)}))
