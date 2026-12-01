#!/usr/bin/env python3
"""Realisability of circulant candidates G = Cay(Z_N, ±S) as diameter subgraphs in R^d (edges at distance 1, all pairs <= 1).
(a) Cyclic-orbit realisations, exact search: x_t = (sqrt(w_j) e^{2 pi i k_j t/N})_j [+ sqrt(w0) (-1)^t if N even], at most
    floor(d/2) complex frequencies (+1 real sign coordinate if d odd and N even).  |x_t - x_0|^2 = f(t) =
    sum_j 2 w_j (1 - cos(2 pi k_j t/N)) [+ 4 w0 [t odd]]; need f = 1 on S, f <= 1 elsewhere: LP feasibility in w >= 0 for
    every frequency set.  (b) General realisations: penalty minimisation P = sum_E (s-1)^2 + sum_nonE max(0, s-1)^2, L-BFGS.
Usage: circ_realize.py d IN.jsonl STARTS SEED OUT.jsonl [maxlines]"""
import sys, json, itertools, numpy as np
from scipy.optimize import linprog, minimize
d, IN, NS, seed, OUT = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
maxl = int(sys.argv[6]) if len(sys.argv) > 6 else 10 ** 9
rng = np.random.default_rng(seed)
def cyclic_lp(N, S):
    Sset = set(S) | {N - s for s in S}; H = N // 2; ts = np.arange(1, N)
    ncx = d // 2; sign_ok = (d % 2 == 1) and (N % 2 == 0)
    for K in itertools.combinations(range(1, H + 1), ncx):
        cols = [2 * (1 - np.cos(2 * np.pi * k * ts / N)) for k in K]
        if sign_ok: cols.append(4.0 * (ts % 2 == 1))
        A = np.array(cols).T                      # rows t
        eq = np.array([t in Sset for t in ts])
        r = linprog(np.zeros(A.shape[1]), A_ub=A[~eq], b_ub=np.ones((~eq).sum()), A_eq=A[eq], b_eq=np.ones(eq.sum()),
                    bounds=[(0, None)] * A.shape[1], method='highs')
        if r.status == 0:
            f = A @ r.x
            if np.all(f[eq] > 1 - 1e-9) and np.all(f[~eq] < 1 + 1e-9): return {'K': list(K), 'w': [float(x) for x in r.x]}
    return None
def penalty_realise(N, S):
    Sset = set(S) | {N - s for s in S}
    P = np.array([(i, j) for i in range(N) for j in range(i + 1, N)]); isE = np.array([((j - i) % N) in Sset for i, j in P])
    def f(z):
        X = z.reshape(N, d); D = X[P[:, 0]] - X[P[:, 1]]; s = (D * D).sum(1) - 1
        r = np.where(isE, s, np.maximum(s, 0)); val = (r * r).sum()
        G = (4 * r)[:, None] * D; g = np.zeros_like(X); np.add.at(g, P[:, 0], G); np.add.at(g, P[:, 1], -G)
        return val, g.ravel()
    best = np.inf
    for st in range(NS):
        z0 = rng.normal(size=N * d) * rng.uniform(0.2, 0.5)
        r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-14, 'ftol': 1e-16})
        best = min(best, r.fun)
        if best < 1e-14: break
    return best
out = open(OUT, 'a')
for li, line in enumerate(open(IN)):
    if li >= maxl: break
    rec = json.loads(line)
    if not rec.get('ok_v', True): continue
    N, S = rec['N'], rec['S']
    rec['d'] = d; rec['cyclic'] = cyclic_lp(N, S); rec['min_penalty'] = float(penalty_realise(N, S)); rec['starts'] = NS
    out.write(json.dumps(rec) + '\n'); out.flush()
    print(json.dumps({'N': N, 'S': S, 'cyclic': rec['cyclic'] is not None, 'min_penalty': rec['min_penalty']}))
