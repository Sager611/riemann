#!/usr/bin/env python3
"""simplex8: n = 9 cell C_0 ∩ Omega_9.  F(x) = max_{y in cell} |x-y|^2 (barycentric |.|^2; unit distance <-> 2).
F is convex.  Evaluate F at the critical two-level points and along segments between them; sample the bad set {F >= 2}.
Usage: bad9.py"""
import numpy as np, json, itertools
from scipy.optimize import minimize
N = 10; rng = np.random.default_rng(3)
def feasible(l): return l[0] >= l.max() - 1e-10 and l @ l <= 1 + 2 * min(0, l.min()) + 1e-10 and abs(l.sum() - 1) < 1e-9
cons = [{'type': 'eq', 'fun': lambda z: z.sum() - 1.0}, {'type': 'ineq', 'fun': lambda z: z[0] - z[1:]},
        {'type': 'ineq', 'fun': lambda z: 1 + 2 * z - z @ z}, {'type': 'ineq', 'fun': lambda z: np.atleast_1d(1 - z @ z)}]
def two_level(S, k):
    s, r = SR[k]; l = np.full(N, -r); l[list(S)] = s; return l
import math
SR = {}
for k in range(1, N):
    a = (N - k) ** 2 / k + (N - k); b = 2 * (N - k) / k + 2; c = 1 / k - 1
    r = (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a); SR[k] = ((1 + (N - k) * r) / k, r)
cands = []
for k in range(2, N):
    for rest in itertools.combinations(range(1, N), k - 1):
        cands.append(two_level((0,) + rest, k))
def F(x, starts=40):
    best = -1; arg = None
    inits = cands + [None] * starts
    # quick: evaluate at all two-level candidates, then polish top few
    vals = [((x - c) @ (x - c), c) for c in cands]
    vals.sort(key=lambda t: -t[0])
    for v, c in vals[:6]:
        r = minimize(lambda y: -((x - y) @ (x - y)), c, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
        if feasible(r.x) and -r.fun > best: best = -r.fun; arg = r.x
    return best, arg
out = {}
for k in (4, 5, 6, 7):
    S = (0,) + tuple(range(1, k)); x = two_level(S, k)
    v, y = F(x)
    out[k] = (round(v, 5), np.round(y, 4).tolist())
print(json.dumps({'F at two-level points (k: value, argmax)': out}))
# segments from x_S (k=6) toward the cell axis point and toward other critical points
x6 = two_level((0, 1, 2, 3, 4, 5), 6); x5 = two_level((0, 6, 7, 8, 9), 5)
axis = np.full(N, 0.1)
for name, (p, q) in {'x6->center': (x6, axis), 'x5->center': (x5, axis), 'x6->x5(partner)': (x6, x5),
                     'x6->x6b(share 3)': (x6, two_level((0, 1, 2, 6, 7, 8), 6))}.items():
    prof = []
    for tt in np.linspace(0, 1, 11):
        z = (1 - tt) * p + tt * q
        if not feasible(z): prof.append(None); continue
        prof.append(round(F(z)[0], 4))
    print(name, prof)
