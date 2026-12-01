#!/usr/bin/env python3
"""cex4 graph-first realisability (Route 2): can H be a diameter subgraph in R^d (H-edges at distance exactly 1, all
other pairs <= 1)?  Penalty P = sum_E (d^2-1)^2 + sum_nonE max(0, d^2-1)^2, L-BFGS from random starts (scale annealing).
Graphs: PALEY:q (q = 1 mod 4 prime), PALEYDEL:q (Paley minus vertex 0), FILE:path (edge list 'i j' per line, 0-based),
G6:string.  Prints min penalty, edge-length range, max non-edge, and the chromatic number check of H (SAT, K = 5).
Usage: gf2.py GRAPH d STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize


def paley(q):
    QR = {(x * x) % q for x in range(1, q)}
    E = [(i, j) for i in range(q) for j in range(i + 1, q) if (j - i) % q in QR]
    return q, E


def from_g6(s):
    b = [ord(c) - 63 for c in s]; n = b[0]; bits = []
    for v in b[1:]:
        bits += [(v >> (5 - k)) & 1 for k in range(6)]
    E = []; t = 0
    for j in range(1, n):
        for i in range(j):
            if bits[t]: E.append((i, j))
            t += 1
    return n, E


def load(spec):
    t = spec.split(':', 1)
    if t[0] == 'PALEY': return paley(int(t[1]))
    if t[0] == 'PALEYDEL':
        q, E = paley(int(t[1])); E = [(i - 1, j - 1) for i, j in E if i > 0]; return q - 1, E
    if t[0] == 'G6': return from_g6(t[1])
    if t[0] == 'FILE':
        E = [tuple(int(x) for x in l.split()) for l in open(t[1]) if l.strip()]
        return max(max(e) for e in E) + 1, E
    raise ValueError(spec)


def penalty_fn(N, E, d):
    Es = set(E); NE = [(i, j) for i in range(N) for j in range(i + 1, N) if (i, j) not in Es]
    Ei = np.array(E); Ni = np.array(NE) if NE else np.zeros((0, 2), int)
    def f(z):
        X = z.reshape(N, d); g = np.zeros_like(X); val = 0.0
        D = X[Ei[:, 0]] - X[Ei[:, 1]]; s = (D * D).sum(1) - 1; val += (s * s).sum()
        G = (4 * s)[:, None] * D; np.add.at(g, Ei[:, 0], G); np.add.at(g, Ei[:, 1], -G)
        if len(Ni):
            D2 = X[Ni[:, 0]] - X[Ni[:, 1]]; s2 = np.maximum((D2 * D2).sum(1) - 1, 0); val += (s2 * s2).sum()
            G2 = (4 * s2)[:, None] * D2; np.add.at(g, Ni[:, 0], G2); np.add.at(g, Ni[:, 1], -G2)
        return val, g.ravel()
    return f, NE


def chi_le(N, E, K):
    from pysat.solvers import Cadical153
    s = Cadical153(); v = lambda i, c: i * K + c + 1
    for i in range(N): s.add_clause([v(i, c) for c in range(K)])
    for (i, j) in E:
        for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
    r = s.solve(); s.delete(); return r


def main():
    spec, d, NS, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rng = np.random.default_rng(seed); N, E = load(spec)
    f, NE = penalty_fn(N, E, d)
    best = (np.inf, None); vals = []
    for s_ in range(NS):
        z0 = rng.normal(size=N * d) * rng.uniform(0.2, 0.6)
        res = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'gtol': 1e-15, 'ftol': 1e-18})
        vals.append(res.fun)
        if res.fun < best[0]: best = (res.fun, res.x)
    X = best[1].reshape(N, d); Dm = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
    ed = np.array([Dm[i, j] for i, j in E]); ne = np.array([Dm[i, j] for i, j in NE]) if NE else np.zeros(1)
    vals = np.sort(vals)
    out = {'graph': spec, 'N': N, 'E': len(E), 'd': d, 'starts': NS, 'min_penalty': float(best[0]), 'q10': float(vals[len(vals) // 10]),
           'edge_len': [round(float(ed.min()), 5), round(float(ed.max()), 5)], 'max_nonedge': round(float(ne.max()), 5),
           'chi_le5': chi_le(N, E, 5)}
    print(json.dumps(out))
    np.save('Borsuk/agents/cex4/out/gf2_%s_d%d.npy' % (spec.replace(':', '_').replace('/', '_')[:40], d), X)


if __name__ == '__main__':
    main()
