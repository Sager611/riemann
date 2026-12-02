#!/usr/bin/env python3
"""simplex8 audit: numerical sanity check of Lemma V+ (theta(G-bar) <= 1/(1-2r) for diameter graphs, any configuration).
Configurations: integer points of Z^k inside a ball around a non-lattice centre (exact diameter graph), scaled to diameter 1.
Prints N, edges, r, bound 1/(1-2r), theta(G-bar) (SDP), Jung bound d+1."""
import sys, json, itertools, numpy as np, cvxpy as cp
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
def theta_bar(N, E):
    Z = cp.Variable((N, N), PSD=True)
    adj = np.zeros((N, N), bool)
    for a, b in E: adj[a, b] = adj[b, a] = True
    cons = [cp.trace(Z) == 1]
    for i in range(N):
        for j in range(i + 1, N):
            if not adj[i, j]: cons.append(Z[i, j] == 0)      # zeros on edges of G-bar = non-edges of G
    prob = cp.Problem(cp.Maximize(cp.sum(Z)), cons); prob.solve(solver=cp.CLARABEL)
    return prob.value
def min_ball(P):
    c = cp.Variable(P.shape[1]); t = cp.Variable()
    prob = cp.Problem(cp.Minimize(t), [cp.sum_squares(P[i] - c) <= t for i in range(len(P))]); prob.solve(solver=cp.CLARABEL)
    return t.value
out = []
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 12):
    k = int(rng.integers(2, 5)); R2 = float(rng.uniform(1.5, 4.5 if k < 4 else 3.2)); c0 = rng.uniform(-0.5, 0.5, size=k)
    rngs = [range(int(np.floor(c0[i] - np.sqrt(R2))) - 1, int(np.ceil(c0[i] + np.sqrt(R2))) + 2) for i in range(k)]
    P = np.array([p for p in itertools.product(*rngs) if np.sum((np.array(p) - c0) ** 2) <= R2], dtype=np.int64)
    if len(P) < 4 or len(P) > 45: continue
    D2 = ((P[:, None] - P[None]) ** 2).sum(-1); M = D2.max()
    E = [(i, j) for i in range(len(P)) for j in range(i + 1, len(P)) if D2[i, j] == M]
    r = min_ball(P.astype(float)) / M
    th = theta_bar(len(P), E)
    # sphericity: are all edge endpoints on the min-ball sphere?
    out.append({'k': k, 'N': len(P), 'edges': len(E), 'r': round(r, 5), 'bound': round(1 / (1 - 2 * r), 5), 'theta': round(th, 5), 'ok': bool(th <= 1 / (1 - 2 * r) + 1e-6), 'jung': k + 1})
    print(json.dumps(out[-1]), flush=True)
print('ALL OK' if all(o['ok'] for o in out) else 'VIOLATION')
