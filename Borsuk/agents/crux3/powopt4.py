#!/usr/bin/env python3
"""powopt4.py (agent crux3): best power-diagram 5-partition of a four-contact outer body (contacts + frame z <= ZT).
Sites: q_i (weights w_i: hinge contacts wh, wing contacts 0) and s5 = (sig*e2 - S*e4) (weight W), where the frame
e1 = hinge direction, e2 = towards the wing midpoint, e3 = wing direction, e4 = up.  Cell diameters by multistart SLSQP.
Usage: powopt4.py INST.json NS [wh S W sig] [opt]"""
import sys, json, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NS = int(sys.argv[2]); ZT = 0.5
P = np.array(inst['centers']); r = inst['r']; rng = np.random.default_rng(0)
D = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2)); deg = np.sum(np.abs(D - 1) < 1e-6, 1)
hinge = [i for i in range(4) if deg[i] == 3]; wing = [i for i in range(4) if deg[i] < 3]
order = (hinge + wing) if len(hinge) == 2 else [0, 1, 2, 3]
Q = P[order]
e1 = (Q[1] - Q[0]) / np.linalg.norm(Q[1] - Q[0]); e3 = Q[2] - Q[3]; e3 -= (e3 @ e1) * e1; e3 /= np.linalg.norm(e3)
e4 = np.array([0, 0, 0, 1.0]); e2 = (Q[2] + Q[3]) / 2 - (Q[0] + Q[1]) / 2; e2 -= (e2 @ e1) * e1 + (e2 @ e3) * e3; e2 /= np.linalg.norm(e2)
def sites(p):
    wh, S, W, sig = p[:4]; hh, hw = (p[4], p[5]) if len(p) > 5 else (0.0, 0.0)
    Sx = np.vstack([Q + np.outer([hh, hh, hw, hw], e4), sig * e2 - S * e4]); w = np.array([wh, wh, 0, 0, W]); return Sx, w
def omega(v): return np.r_[r - v @ v, 1 - np.sum((Q - v) ** 2, 1), ZT - v[3]]
def cell_cons(v, k, Sx, w):
    return np.array([2 * (Sx[k] - Sx[j]) @ v - Sx[k] @ Sx[k] + Sx[j] @ Sx[j] + w[k] - w[j] for j in range(5) if j != k])
def cell_diam(k, Sx, w, ns):
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[omega(z[:4]), omega(z[4:]), cell_cons(z[:4], k, Sx, w), cell_cons(z[4:], k, Sx, w)]}]
    best, bz = 0.0, None
    for _ in range(ns):
        z0 = rng.normal(size=8) * 0.35
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 400, 'ftol': 1e-12})
        if np.min(cons[0]['fun'](res.x)) > -1e-9 and -res.fun > best: best, bz = -res.fun, res.x
    return np.sqrt(best), bz
def evaluate(p, ns=NS, verbose=False):
    Sx, w = sites(p); vals = []
    for k in range(5):
        d, bz = cell_diam(k, Sx, w, ns); vals.append(d)
        if verbose and bz is not None:
            F = np.vstack([e1, e2, e3, e4]); print('  cell', k, round(d, 5), np.round(bz[:4] @ F.T, 3).tolist(), np.round(bz[4:] @ F.T, 3).tolist())
    return max(vals), vals
NP = int(__import__('os').environ.get('NP', '4'))
p0 = [float(v) for v in sys.argv[3:3 + NP]]
m, vals = evaluate(p0, verbose=True)
print(json.dumps({'p': p0, 'max': round(m, 5), 'cells': [round(v, 5) for v in vals]}), flush=True)
if sys.argv[-1] == 'opt':
    from scipy.optimize import minimize as mn
    res = mn(lambda p: evaluate(p, ns=max(8, NS // 3))[0], p0, method='Nelder-Mead', options={'maxfev': int(__import__('os').environ.get('MAXFEV', '160')), 'xatol': 1e-3, 'fatol': 1e-4})
    m, vals = evaluate(res.x, verbose=True)
    print(json.dumps({'opt_p': np.round(res.x, 4).tolist(), 'max': round(m, 5), 'cells': [round(v, 5) for v in vals]}), flush=True)
