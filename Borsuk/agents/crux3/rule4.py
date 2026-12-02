#!/usr/bin/env python3
"""rule4.py (agent crux3): evaluate piecewise-polyhedral 5-class rules on a four-contact outer body.
Frame (from the instance): e1 = hinge q1->q2, e2 = towards the wing midpoint, e3 = wing q4->q3, e4 = up; X = frame coords.
Rule 'split': B = {x4 <= C};  W3 = {x4 >= C, x3 >= to} u {x4 >= C, x3 >= 0, x2 >= k2, |x1| <= tm};  W4 mirror (x3 <= 0);
  H1 = {x4 >= C, x1 <= 0, |x3| <= to} cap not(x2 >= k2, x1 >= -tm)  (two convex pieces); H2 mirror (x1 >= 0).
Each class is a union of convex pieces (linear inequalities a.X <= b) inside Omega = B(0,R) cap_i B(q_i,1) cap {x4 <= ZT}.
Usage: rule4.py INST.json NS C to k2 tm [opt]"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NS = int(sys.argv[2]); ZT = 0.5
P = np.array(inst['centers']); r = inst['r']; rng = np.random.default_rng(0)
D = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2)); deg = np.sum(np.abs(D - 1) < 1e-6, 1)
hinge = [i for i in range(4) if deg[i] == 3]; wing = [i for i in range(4) if deg[i] < 3]; Q = P[hinge + wing]
e1 = (Q[1] - Q[0]) / np.linalg.norm(Q[1] - Q[0]); e3 = Q[2] - Q[3]; e3 -= (e3 @ e1) * e1; e3 /= np.linalg.norm(e3)
e4 = np.array([0, 0, 0, 1.0]); e2 = (Q[2] + Q[3]) / 2 - (Q[0] + Q[1]) / 2; e2 -= (e2 @ e1) * e1 + (e2 @ e3) * e3; e2 /= np.linalg.norm(e2)
F = np.vstack([e1, e2, e3, e4]); QF = Q @ F.T      # contacts in frame coordinates (rows)
def omega(v): return np.r_[r - v @ v, 1 - np.sum((QF - v) ** 2, 1), ZT - v[3]]
def pieces(p):
    C, to, k2, tm = p
    I = np.eye(4)
    def h(a, b): return (np.asarray(a, float), float(b))   # a.X <= b
    up = h(-I[3], -C)
    B = [[h(I[3], C)]]
    W3 = [[up, h(-I[2], -to)], [up, h(-I[2], 0), h(-I[1], -k2), h(I[0], tm), h(-I[0], tm)]]
    W4 = [[up, h(I[2], -to)], [up, h(I[2], 0), h(-I[1], -k2), h(I[0], tm), h(-I[0], tm)]]
    H1 = [[up, h(I[0], -tm), h(I[2], to), h(-I[2], to)], [up, h(I[0], 0), h(I[1], k2), h(I[2], to), h(-I[2], to)]]
    H2 = [[up, h(-I[0], -tm), h(I[2], to), h(-I[2], to)], [up, h(-I[0], 0), h(I[1], k2), h(I[2], to), h(-I[2], to)]]
    return {'B': B, 'W3': W3, 'W4': W4, 'H1': H1, 'H2': H2}
def pdiam(pa, pb, ns):
    def con(z):
        x, y = z[:4], z[4:]
        return np.r_[omega(x), omega(y), [b - a @ x for a, b in pa], [b - a @ y for a, b in pb]]
    best, bz = 0.0, None
    for _ in range(ns):
        z0 = rng.normal(size=8) * 0.3
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=[{'type': 'ineq', 'fun': con}], method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
        if np.min(con(res.x)) > -1e-9 and -res.fun > best: best, bz = -res.fun, res.x
    return np.sqrt(best), bz
def evaluate(p, ns=NS, verbose=False):
    out = {}
    for name, pcs in pieces(p).items():
        dm = 0.0; arg = None
        for i, j in itertools.combinations_with_replacement(range(len(pcs)), 2):
            d, bz = pdiam(pcs[i], pcs[j], ns)
            if d > dm: dm, arg = d, bz
        out[name] = dm
        if verbose and arg is not None: print('  ', name, round(dm, 5), np.round(arg[:4], 3).tolist(), np.round(arg[4:], 3).tolist())
    return max(out.values()), out
p0 = [float(v) for v in sys.argv[3:7]]
m, out = evaluate(p0, verbose=True)
print(json.dumps({'p': p0, 'max': round(m, 5), 'cells': {k: round(v, 5) for k, v in out.items()}}), flush=True)
if sys.argv[-1] == 'opt':
    res = minimize(lambda p: evaluate(p, ns=max(6, NS // 2))[0], p0, method='Nelder-Mead', options={'maxfev': 120, 'xatol': 2e-3, 'fatol': 2e-4})
    m, out = evaluate(res.x, verbose=True)
    print(json.dumps({'opt_p': np.round(res.x, 4).tolist(), 'max': round(m, 5), 'cells': {k: round(v, 5) for k, v in out.items()}}), flush=True)
