#!/usr/bin/env python3
"""Rank-<=r Gram realisation search for a graph (agent crit8c; review 1113 START 3).
Gram G (centred, G 1 = 0) of points x_u: G >= 0, |x_u - x_v|^2 = G_uu + G_vv - 2 G_uv = 1 on edges, <= 1 on non-edges
(no cosphericity imposed, coincidences allowed).  Rank <= r is sought by the convex-concave procedure on the tail
tau(G) = sum_{i>r} lambda_i(G) (concave): each step solves the SDP  min <I - P, G>  over the feasible set, P = projector on the
top-r eigenvectors of the previous G.  tau = 0 <=> rank <= r <=> a realisation in R^r.
Usage: ccp_rank.py GRAPH.jsonl r STARTS SEED [ITERS] [init: rand|file.npy]   prints per-start final tau, lambda_{r+1}"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, time, numpy as np, cvxpy as cp
fn, r, starts, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
ITERS = int(sys.argv[5]) if len(sys.argv) > 5 else 60
init = sys.argv[6] if len(sys.argv) > 6 else 'rand'
rec = json.loads(open(fn).readline()); n = rec['nv']; E = [tuple(e) for e in rec['edges']]; Es = set(E)
NE = [(a, b) for a in range(n) for b in range(a + 1, n) if (a, b) not in Es]
G = cp.Variable((n, n), symmetric=True); Pm = cp.Parameter((n, n), symmetric=True)
dist = lambda a, b: G[a, a] + G[b, b] - 2 * G[a, b]
ea = np.array([e[0] for e in E]); eb = np.array([e[1] for e in E]); na = np.array([e[0] for e in NE]); nb = np.array([e[1] for e in NE])
dg = cp.diag(G)
cons = [G >> 0, cp.sum(G, axis=1) == 0,
        dg[ea] + dg[eb] - 2 * cp.hstack([G[a, b] for a, b in E]) == 1,
        dg[na] + dg[nb] - 2 * cp.hstack([G[a, b] for a, b in NE]) <= 1]
prob = cp.Problem(cp.Minimize(cp.trace(G) - cp.trace(Pm @ G)), cons)
rng = np.random.default_rng(seed); t0 = time.time(); res = []
for s in range(starts):
    if init == 'rand':
        Q = np.linalg.qr(rng.normal(size=(n, r)))[0]
    else:
        X = np.load(init); X = X - X.mean(0); X = X + 0.05 * rng.normal(size=X.shape)
        Q = np.linalg.svd(X, full_matrices=False)[0][:, :r]
    P = Q @ Q.T; hist = []
    for it in range(ITERS):
        Pm.value = (P + P.T) / 2
        try:
            prob.solve(solver=cp.CLARABEL)
        except Exception as ex:
            prob.solve(solver=cp.SCS, eps=1e-8, max_iters=100000)
        if G.value is None: break
        w, V = np.linalg.eigh(G.value); w = w[::-1]; V = V[:, ::-1]
        tau = float(np.sum(np.maximum(w[r:], 0))); hist.append(tau)
        P = V[:, :r] @ V[:, :r].T
        if tau < 1e-9 or (it > 5 and abs(hist[-2] - tau) < 1e-10): break
    res.append((tau, float(w[r]), it + 1))
    print(json.dumps({'start': s, 'tau': tau, 'lam_r+1': float(w[r]), 'top': [round(float(x), 4) for x in w[:r + 2]], 'iters': it + 1, 'sec': round(time.time() - t0, 1)}), flush=True)
    if tau < 1e-9:
        np.save((_paths_os.path.join(_paths_tmp(), 'ccp_rank_sol.npy')), G.value); print('RANK <= %d SOLUTION FOUND' % r); break
print(json.dumps({'best_tau': min(x[0] for x in res), 'starts': len(res)}))
