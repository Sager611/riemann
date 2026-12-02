#!/usr/bin/env python3
"""cex4: TRI2 blocking patterns in the deformed polar model.  y in N(p) -> (g, a): g = nu/A^r (direction = b-direction), a = delta/A^r;
z in N(q) -> (c, b): c = -nu/A^r (direction = b-direction + 180), b = delta/A^r.  Cross condition (crux I2): g.c <= 1 - 3ab,
equality iff edge.  Pattern = list of TRI2 choices (j, j') to block at rotation 0; an edge blocking (j, j') has arg g in Q_j and
arg c in Q_{j'+2}.  Maximise the angular margin (SLSQP, many starts); report feasibility.  Then lift: A from |g| and a.
Usage: polar_model.py PATTERN STARTS SEED [AMAX]   (PATTERN like 01,32,12,03)"""
import sys, json, numpy as np
from scipy.optimize import minimize
pat = [(int(s[0]), int(s[1])) for s in sys.argv[1].split(',')]; NS, seed = int(sys.argv[2]), int(sys.argv[3]); AMAX = float(sys.argv[4]) if len(sys.argv) > 4 else 0.3
rng = np.random.default_rng(seed); m = len(pat)
win_g = [90 * j for j, jj in pat]; win_c = [90 * ((jj + 2) % 4) for j, jj in pat]
def unpack(v):
    G = v[:2 * m].reshape(m, 2); C = v[2 * m:4 * m].reshape(m, 2); a = v[4 * m:5 * m]; b = v[5 * m:6 * m]; return G, C, a, b
def ang(V): return np.degrees(np.arctan2(V[:, 1], V[:, 0]))
def rel(x, lo): return (x - lo) % 360
def cons_eq(v):
    G, C, a, b = unpack(v); return (G * C).sum(1) - (1 - 3 * a * b)
def cons_in(v):
    G, C, a, b = unpack(v); mg = v[-1]; M = G @ C.T; B = 1 - 3 * np.outer(a, b)
    out = list((B - M)[~np.eye(m, dtype=bool)])
    rg = rel(ang(G), np.array(win_g)); rc = rel(ang(C), np.array(win_c))
    out += list(rg - mg) + list(90 - mg - rg) + list(rc - mg) + list(90 - mg - rc)
    out += list(np.linalg.norm(G, axis=1) - 1e-3) + list(np.linalg.norm(C, axis=1) - 1e-3)
    return np.array(out)
best = (-99, None)
for s in range(NS):
    G0 = np.array([[np.cos(np.radians(w + rng.uniform(10, 80))), np.sin(np.radians(w + rng.uniform(10, 80)))] for w in win_g]) * rng.uniform(0.3, 3, (m, 1))
    C0 = np.array([[np.cos(np.radians(w + rng.uniform(10, 80))), np.sin(np.radians(w + rng.uniform(10, 80)))] for w in win_c]) * rng.uniform(0.3, 3, (m, 1))
    v0 = np.r_[G0.ravel(), C0.ravel(), rng.uniform(0, AMAX, m) * rng.integers(0, 2, m), rng.uniform(0, AMAX, m) * rng.integers(0, 2, m), 0.0]
    bnds = [(None, None)] * (4 * m) + [(0, AMAX)] * (2 * m) + [(None, 45)]
    res = minimize(lambda v: -v[-1], v0, method='SLSQP', bounds=bnds, constraints=[{'type': 'eq', 'fun': cons_eq}, {'type': 'ineq', 'fun': cons_in}], options={'maxiter': 500, 'ftol': 1e-12})
    if np.abs(cons_eq(res.x)).max() < 1e-9 and cons_in(res.x).min() > -1e-9 and res.x[-1] > best[0]: best = (float(res.x[-1]), res.x.copy())
out = {'pattern': sys.argv[1], 'starts': NS, 'best_margin': None if best[1] is None else round(best[0], 3)}
if best[1] is not None:
    G, C, a, b = unpack(best[1]); out['g'] = np.round(G, 4).tolist(); out['c'] = np.round(C, 4).tolist(); out['a'] = np.round(a, 4).tolist(); out['b'] = np.round(b, 4).tolist()
print(json.dumps(out))
