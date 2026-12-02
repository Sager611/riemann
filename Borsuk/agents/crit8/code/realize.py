#!/usr/bin/env python3
"""Numerical realisability test: is graph H a diameter subgraph in R^d (unit edges, other pairs <= 1)?
Penalty = sum_edges (s-1)^2 + sum_nonedges max(s - 1 + MARGIN, 0)^2 (+ SEP repulsion if SEP>0), s = squared distance.
Usage: realize.py GRAPH d STARTS SEED [MARGIN] [SEP]
GRAPH: lex:n:m (C_n[K_m]), circ:N:s1,s2,... (Cay(Z_N, +-S)), lexg:FILE (edge list json)."""
import sys, json, numpy as np
from scipy.optimize import minimize

def graph(spec):
    t = spec.split(':')
    if t[0] == 'lex':
        n, m = int(t[1]), int(t[2]); N = n * m
        A = np.zeros((N, N), bool)
        for i in range(n):
            for a in range(m):
                for j in range(n):
                    for b in range(m):
                        u, v = i * m + a, j * m + b
                        if u == v: continue
                        if i == j or (i - j) % n in (1, n - 1): A[u, v] = True
        return A
    if t[0] == 'circ':
        N = int(t[1]); S = {int(s) % N for s in t[2].split(',')}; S |= {(-s) % N for s in S}
        A = np.zeros((N, N), bool)
        for u in range(N):
            for v in range(N):
                if u != v and (v - u) % N in S: A[u, v] = True
        return A
    if t[0] == 'json':
        E = json.load(open(t[1])); N = 1 + max(max(e) for e in E)
        A = np.zeros((N, N), bool)
        for a, b in E: A[a, b] = A[b, a] = True
        return A
    raise ValueError(spec)

def main():
    spec, d, starts, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    MARGIN = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
    SEP = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
    A = graph(spec); N = A.shape[0]
    iu = np.triu_indices(N, 1)
    Eu = A[iu]
    rng = np.random.default_rng(seed)
    def f(z):
        X = z.reshape(N, d)
        G = X @ X.T; n2 = np.diag(G)
        S = n2[:, None] + n2[None, :] - 2 * G
        R = np.zeros((N, N))
        R[A] = S[A] - 1.0
        nonA = ~A; np.fill_diagonal(nonA, False)
        V = np.maximum(S - 1.0 + MARGIN, 0.0)
        R[nonA] = V[nonA]
        if SEP > 0:
            W = np.maximum(SEP * SEP - S, 0.0); np.fill_diagonal(W, 0.0)
        else:
            W = np.zeros((N, N))
        val = 0.5 * (np.sum(R * R) + np.sum(W * W))   # each unordered pair counted twice -> 0.5
        # gradient: d/dX of sum_{u,v} R_uv^2 /2 ... dS_uv/dx_u = 2(x_u - x_v)
        C = R - W
        grad = 4 * (C.sum(1)[:, None] * X - C @ X)
        return val, grad.ravel()
    best = (np.inf, None)
    vals = []
    for s in range(starts):
        X0 = rng.normal(size=(N, d)); X0 /= np.sqrt(2.0 * d)
        r = minimize(f, X0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-16, 'gtol': 1e-12})
        vals.append(r.fun)
        if r.fun < best[0]: best = (r.fun, r.x.reshape(N, d))
    vals = np.array(vals)
    X = best[1]; G = X @ X.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
    off = ~np.eye(N, dtype=bool)
    print(json.dumps({'graph': spec, 'd': d, 'starts': starts, 'seed': seed, 'margin': MARGIN, 'sep': SEP,
                      'best': float(best[0]), 'quantiles': [float(np.quantile(vals, q)) for q in (0, 0.1, 0.5, 0.9)],
                      'edge_dev_max': float(np.max(np.abs(S[A] - 1))), 'nonedge_max': float(np.max(S[(~A) & off])),
                      'min_sep2': float(np.min(S[off]))}))
    np.save('best_%s_d%d_s%d.npy' % (spec.replace(':', '_').replace(',', '-').replace('/', '_'), d, seed), X)

if __name__ == '__main__':
    main()
