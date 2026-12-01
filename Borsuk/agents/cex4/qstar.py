#!/usr/bin/env python3
"""q*(H): sup over maps f: V(H) -> R^d of min_{uv in E(H)} |f(u)-f(v)| / max_{all pairs} |f(u)-f(v)|.
For chi(H) >= 6 (d = 4), q* = 1 would be a Borsuk counterexample; any value q gives a diameter-1 set with beta_5 >= q
(its far graph at threshold q contains a homomorphic image of H).  SLSQP: maximise s, |f(u)-f(v)|^2 >= s on E,
|f(u)-f(v)|^2 <= 1 on all pairs; multistart.  Graph specs as in gf2.py plus K:n, JOIN_C5C5, MYC_K5, HAJ6.
Usage: qstar.py GRAPH d STARTS SEED"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/cex4')
from gf2 import load as load0, chi_le

def load(spec):
    t = spec.split(':')
    if t[0] == 'K':
        n = int(t[1]); return n, [(i, j) for i in range(n) for j in range(i + 1, n)]
    if spec == 'JOIN_C5C5':
        E = [(i, (i + 1) % 5) for i in range(5)] + [(5 + i, 5 + (i + 1) % 5) for i in range(5)] + [(i, 5 + j) for i in range(5) for j in range(5)]
        return 10, [tuple(sorted(e)) for e in E]
    if spec == 'MYC_K5':
        E0 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
        E = E0 + [(u, 5 + v) for u, v in E0] + [(v, 5 + u) for u, v in E0] + [(5 + u, 10) for u in range(5)]
        return 11, E
    if spec == 'HAJ6':
        k = 6; E1 = [(i, j) for i in range(k) for j in range(i + 1, k)]
        E2 = [(a + k - 1, b + k - 1) for a, b in E1]
        E = [e for e in E1 if e != (0, k - 1)] + [e for e in E2 if e != (k - 1, k)] + [(0, k)]
        return 2 * k - 1, E
    return load0(spec)

def qstar(N, E, d, NS, rng):
    iu = np.triu_indices(N, 1); Ei = np.array(E)
    def unpack(z): return z[:N * d].reshape(N, d), z[-1]
    def c_edges(z):
        X, s = unpack(z); D = X[Ei[:, 0]] - X[Ei[:, 1]]; return (D * D).sum(1) - s
    def c_diam(z):
        X, s = unpack(z); D = X[iu[0]] - X[iu[1]]; return 1 - (D * D).sum(1)
    def jac_edges(z):
        X, s = unpack(z); J = np.zeros((len(E), N * d + 1)); D = X[Ei[:, 0]] - X[Ei[:, 1]]
        for k, (u, v) in enumerate(E):
            J[k, u * d:(u + 1) * d] = 2 * D[k]; J[k, v * d:(v + 1) * d] = -2 * D[k]
        J[:, -1] = -1; return J
    def jac_diam(z):
        X, s = unpack(z); P = len(iu[0]); J = np.zeros((P, N * d + 1)); D = X[iu[0]] - X[iu[1]]
        for k in range(P):
            u, v = iu[0][k], iu[1][k]; J[k, u * d:(u + 1) * d] = -2 * D[k]; J[k, v * d:(v + 1) * d] = 2 * D[k]
        return J
    cons = [{'type': 'ineq', 'fun': c_edges, 'jac': jac_edges}, {'type': 'ineq', 'fun': c_diam, 'jac': jac_diam}]
    best = (-1, None)
    for st in range(NS):
        X0 = rng.normal(size=(N, d)); X0 -= X0.mean(0)
        Dm = np.sqrt(((X0[:, None] - X0[None]) ** 2).sum(-1)); X0 /= Dm.max()
        z0 = np.r_[X0.ravel(), 0.0]
        res = minimize(lambda z: -z[-1], z0, jac=lambda z: np.r_[np.zeros(N * d), -1.0], constraints=cons, method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-12})
        z = res.x; X, s = unpack(z)
        D2 = ((X[:, None] - X[None]) ** 2).sum(-1); mx = D2[iu].max(); me = min(D2[u, v] for u, v in E)
        q = np.sqrt(me / mx)
        if q > best[0]: best = (q, X / np.sqrt(mx))
    return best

if __name__ == '__main__':
    spec, d, NS, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    N, E = load(spec); rng = np.random.default_rng(seed)
    q, X = qstar(N, E, d, NS, rng)
    chi = next(k for k in range(1, 12) if chi_le(N, E, k))
    print(json.dumps({'graph': spec, 'N': N, 'E': len(E), 'chi': chi, 'd': d, 'starts': NS, 'qstar': round(float(q), 6)}))
    np.save('Borsuk/agents/cex4/out/q_%s_d%d.npy' % (spec.replace(':', '_').replace('/', '_')[:40], d), X)
