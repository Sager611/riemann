#!/usr/bin/env python3
"""Log-det rank heuristic for the Gram realisation of a graph (agent crit8c): iterate G_{t+1} = argmin <(G_t + delta I)^{-1}, G>
over the convex set {G >= 0, G 1 = 0, D_uv = 1 on edges, D_uv <= 1 otherwise}; report the eigenvalue tail beyond r.
Usage: logdet_rank.py GRAPH.jsonl r STARTS SEED [delta] [ITERS]"""
import sys, json, numpy as np, cvxpy as cp
fn, r, starts, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
delta = float(sys.argv[5]) if len(sys.argv) > 5 else 0.05; ITERS = int(sys.argv[6]) if len(sys.argv) > 6 else 30
rec = json.loads(open(fn).readline()); n = rec['nv']; E = [tuple(e) for e in rec['edges']]; Es = set(E)
NE = [(a, b) for a in range(n) for b in range(a + 1, n) if (a, b) not in Es]
G = cp.Variable((n, n), symmetric=True); W = cp.Parameter((n, n), symmetric=True); dg = cp.diag(G)
ea = np.array([e[0] for e in E]); eb = np.array([e[1] for e in E]); na = np.array([e[0] for e in NE]); nb = np.array([e[1] for e in NE])
cons = [G >> 0, cp.sum(G, axis=1) == 0, dg[ea] + dg[eb] - 2 * cp.hstack([G[a, b] for a, b in E]) == 1,
        dg[na] + dg[nb] - 2 * cp.hstack([G[a, b] for a, b in NE]) <= 1]
prob = cp.Problem(cp.Minimize(cp.trace(W @ G)), cons)
rng = np.random.default_rng(seed); best = np.inf
for s in range(starts):
    A = rng.normal(size=(n, n)); Wv = A @ A.T / n + np.eye(n)
    for it in range(ITERS):
        W.value = (Wv + Wv.T) / 2
        prob.solve(solver=cp.CLARABEL)
        w, V = np.linalg.eigh(G.value); Wv = V @ np.diag(1.0 / (np.maximum(w, 0) + delta)) @ V.T
    w = np.sort(np.linalg.eigvalsh(G.value))[::-1]; tau = float(np.sum(np.maximum(w[r:], 0))); best = min(best, tau)
    print(json.dumps({'start': s, 'tau': tau, 'eig': [round(float(x), 4) for x in w[:r + 3]], 'rank1e-6': int(np.sum(w > 1e-6))}), flush=True)
print(json.dumps({'best_tau': best}))
