#!/usr/bin/env python3
"""simplex8: R^9, check the partner of a 6-5 path point: x on P(U={0,2,3,4,5}, a=1, B={6,7,8,9}) at parameter v;
argmax_{y in cell 0} |x-y|^2 should lie on P({0} ∪ B, a=1, U\\{0}) = P({0,6,7,8,9}, 1, {2,3,4,5})."""
import math, json, numpy as np, itertools
from scipy.optimize import minimize, brentq
N = 10
cons = [{'type': 'eq', 'fun': lambda z: z.sum() - 1.0}, {'type': 'ineq', 'fun': lambda z: z[0] - z[1:]},
        {'type': 'ineq', 'fun': lambda z: 1 + 2 * z - z @ z}, {'type': 'ineq', 'fun': lambda z: np.atleast_1d(1 - z @ z)}]
def point(nu, nw, v):
    def g(w):
        u = (1 - v + nw * w) / nu
        return nu * u * u + v * v + nw * w * w - 1 + 2 * w
    w = brentq(g, 0, 0.6); return (1 - v + nw * w) / nu, w
SR = {}
for kk in range(1, N):
    a = (N - kk) ** 2 / kk + (N - kk); b = 2 * (N - kk) / kk + 2; c = 1 / kk - 1
    r = (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a); SR[kk] = ((1 + (N - kk) * r) / kk, r)
def tl(S, kk): s, r = SR[kk]; l = np.full(N, -r); l[list(S)] = s; return l
cands = [tl((0,) + rest, kk) for kk in range(2, N) for rest in itertools.combinations(range(1, N), kk - 1)]
for v in (0.25, 0.1, -0.0106, -0.1):
    u, w = point(5, 4, v)
    x = np.array([u, v, u, u, u, u, -w, -w, -w, -w])
    vals = sorted(((x - c) @ (x - c), i) for i, c in enumerate(cands))[::-1][:6]
    best = -1; arg = None
    for _, i in vals:
        r = minimize(lambda y: -((x - y) @ (x - y)), cands[i], constraints=cons, method='SLSQP', options={'maxiter': 800, 'ftol': 1e-15})
        if -r.fun > best and r.x[0] >= r.x.max() - 1e-9: best = -r.fun; arg = r.x
    print(json.dumps({'v': v, 'x': np.round(x, 4).tolist(), 'F': round(best, 5), 'argmax y': np.round(arg, 4).tolist()}))
