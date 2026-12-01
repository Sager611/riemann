#!/usr/bin/env python3
"""simplex8: R^9, F along the path from the 5-level point {0,1,2,3,4} to the 4-level point {0,2,3,4}:
x(v): coords {0,2,3,4} = u, coord 1 = v, coords {5..9} = -w, on the outer boundary (4u+v-5w = 1, 4u^2+v^2+5w^2 = 1-2w).
F(x) = max_{y in cell C_0} |x-y|^2 (multistart).  Also the same for a 6-level -> 7-level path."""
import math, json, numpy as np, itertools
from scipy.optimize import minimize, brentq
N = 10
cons = [{'type': 'eq', 'fun': lambda z: z.sum() - 1.0}, {'type': 'ineq', 'fun': lambda z: z[0] - z[1:]},
        {'type': 'ineq', 'fun': lambda z: 1 + 2 * z - z @ z}, {'type': 'ineq', 'fun': lambda z: np.atleast_1d(1 - z @ z)}]
SR = {}
for kk in range(1, N):
    a = (N - kk) ** 2 / kk + (N - kk); b = 2 * (N - kk) / kk + 2; c = 1 / kk - 1
    r = (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a); SR[kk] = ((1 + (N - kk) * r) / kk, r)
def tl(S, kk): s, r = SR[kk]; l = np.full(N, -r); l[list(S)] = s; return l
cands = [tl((0,) + rest, kk) for kk in range(2, N) for rest in itertools.combinations(range(1, N), kk - 1)]
def F(x):
    vals = sorted(((x - c) @ (x - c), i) for i, c in enumerate(cands))[::-1][:8]
    best = -1; arg = None
    for v, i in vals:
        r = minimize(lambda y: -((x - y) @ (x - y)), cands[i], constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-14})
        y = r.x
        if y[0] >= y.max() - 1e-9 and y @ y <= 1 + 2 * min(0, y.min()) + 1e-9 and -r.fun > best: best = -r.fun; arg = y
    return best, arg
def point(nu, nv, nw, v):
    # nu coords = u (incl. 0), one coord = v, nw coords = -w ; solve nu*u + v - nw*w = 1, nu u^2 + v^2 + nw w^2 = 1 - 2w
    def g(w):
        u = (1 - v + nw * w) / nu
        return nu * u * u + v * v + nw * w * w - 1 + 2 * w
    w = brentq(g, 0, 0.6); u = (1 - v + nw * w) / nu
    return u, w
out = []
for v in np.linspace(0.3464, -0.112, 13):
    u, w = point(4, 1, 5, v)
    if v < -w - 1e-9: break
    x = np.array([u, v, u, u, u, -w, -w, -w, -w, -w])
    f, y = F(x)
    out.append((round(v, 4), round(u, 4), round(-w, 4), round(f, 4)))
print('5-level -> 4-level path (v, u, -w, F):'); [print(o) for o in out]
out = []
for v in np.linspace(0.2887, -0.2244, 13):   # 6-level {0..5} -> lower coord 1 ... towards 5-level {0,2,3,4,5}
    u, w = point(5, 1, 4, v)
    if v < -w - 1e-9: break
    x = np.array([u, v, u, u, u, u, -w, -w, -w, -w])
    f, y = F(x)
    out.append((round(v, 4), round(u, 4), round(-w, 4), round(f, 4)))
print('6-level -> 5-level path (v, u, -w, F):'); [print(o) for o in out]
