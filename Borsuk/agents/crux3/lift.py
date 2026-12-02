#!/usr/bin/env python3
"""lift.py (agent crux3): push an admissible 6-chromatic far-graph obstruction to a larger threshold.  Input: Y.npy (contacts first, as
from dcegar.py; admissible: all distances <= 1, inside B(0, R) and the contact balls) whose far graph at t0 is not 5-colourable.
(1) vertex core: iterated CaDiCaL cores under assumptions (subset of Y, contacts kept); (2) keep the far edges E of the core at t0 and
maximise t subject to: edges of E >= t, ALL pairs <= 1 - 1e-9, non-contact points inside B(0, R - 1e-9) and the contact balls
(contacts fixed) — bisection on t with an L-BFGS penalty solve per step; (3) save the best feasible set (its far graph at t contains E,
hence is not 5-colourable).  Usage: lift.py Y.npy BODY.json t0 OUTPREFIX [ITERS]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
Y = np.load(sys.argv[1])[:, :4]; B = json.load(open(sys.argv[2])); t0 = float(sys.argv[3]); OUT = sys.argv[4]
ITERS = int(sys.argv[5]) if len(sys.argv) > 5 else 3000
P = np.array(B['P'], float); r = float(B['r']); T0 = time.time()
import os
SLACK = float(os.environ.get('SLACK', '1e-9')); NOCONTACT = os.environ.get('NOCONTACT', '0') == '1'
ic = [int(np.argmin(np.linalg.norm(Y - p, axis=1))) for p in P]; assert all(np.linalg.norm(Y[i] - P[k]) < 1e-9 for k, i in enumerate(ic))
n = len(Y); nn = (Y * Y).sum(1); D2 = nn[:, None] + nn[None] - 2 * Y @ Y.T
E = [(a, b) for a in range(n) for b in range(a + 1, n) if D2[a, b] >= t0 * t0 and not (NOCONTACT and (a in ic or b in ic))]
def core(V):
    V = sorted(V); idx = {v: k for k, v in enumerate(V)}; m = len(V); s = Cadical153()
    col = lambda k, c: 5 * k + c + 1; sel = lambda k: 5 * m + k + 1
    for k in range(m): s.add_clause([-sel(k)] + [col(k, c) for c in range(5)])
    for a, b in E:
        if a in idx and b in idx:
            for c in range(5): s.add_clause([-col(idx[a], c), -col(idx[b], c)])
    ok = s.solve(assumptions=[sel(k) for k in range(m)]); C = None if ok else [V[l - 5 * m - 1] for l in s.get_core()]; s.delete(); return C
V = list(range(n)); hist = [n]
while True:
    C = core(V); assert C is not None, 'not UNSAT at t0'
    if len(C) >= len(V): break
    V = C; hist.append(len(V))
V = sorted(set(V) | set(ic)); Vi = {v: k for k, v in enumerate(V)}
X0 = Y[V]; m = len(V); EC = np.array([(Vi[a], Vi[b]) for a, b in E if a in Vi and b in Vi]); EA, EB = EC[:, 0], EC[:, 1]
fixed = np.zeros(m, bool); fixed[[Vi[i] for i in ic]] = True; free = ~fixed
cedge = fixed[EA] | fixed[EB]                       # edges touching a contact must be >= t + SLACK (robust under contact moves)
cc = fixed[EA] & fixed[EB]; EA, EB, cedge = EA[~cc], EB[~cc], cedge[~cc]   # contact-contact edges: dropped (checked separately)
iu = np.triu_indices(m, 1); PA_all, PB_all = iu
def active_pairs(X, thr=0.97):
    nn = (X * X).sum(1); DD = nn[:, None] + nn[None] - 2 * X @ X.T; msk = (DD[iu] > thr * thr) & ~(fixed[PA_all] & fixed[PB_all])
    return PA_all[msk], PB_all[msk]
PA, PB = active_pairs(X0)

print(json.dumps({'slack': SLACK, 'nocontact': NOCONTACT, 'n': n, 'core_hist': hist, 'core_with_contacts': m, 'core_edges': len(EC), 'sec': round(time.time() - T0, 1)}), flush=True)
def pen(w, t):
    X = X0.copy(); X[free] = w.reshape(-1, 4); g = np.zeros_like(X); val = 0.0
    d = X[PA] - X[PB]; d2 = (d * d).sum(1); ex = np.maximum(d2 - (1 - 1e-9), 0); val += (ex ** 2).sum()
    gg = (4 * ex)[:, None] * d; np.add.at(g, PA, gg); np.add.at(g, PB, -gg)
    d = X[EA] - X[EB]; d2 = (d * d).sum(1); tt = np.where(cedge, (t + SLACK) ** 2, t * t); sh = np.maximum(tt - d2, 0); val += (sh ** 2).sum()
    gg = (-4 * sh)[:, None] * d; np.add.at(g, EA, gg); np.add.at(g, EB, -gg)
    n2 = (X * X).sum(1); ex = np.maximum(n2 - (r - 1e-9), 0) * free; val += (ex ** 2).sum(); g += (4 * ex)[:, None] * X
    for q in P:
        d = X - q; d2 = (d * d).sum(1); ex = np.maximum(d2 - (1 - SLACK) ** 2, 0) * free; val += (ex ** 2).sum(); g += (4 * ex)[:, None] * d
    return val * 1e8, (g[free] * 1e8).ravel()
def feasible(X, t):
    nn = (X * X).sum(1); DD = nn[:, None] + nn[None] - 2 * X @ X.T; DD[np.ix_(fixed, fixed)] = 0   # contact pairs are given
    de = ((X[EA] - X[EB]) ** 2).sum(1)
    return DD.max() <= 1 and (de >= np.where(cedge, (t + SLACK) ** 2, t * t)).all() and (nn[free] < r).all() and \
        all((((X - q) ** 2).sum(1)[free] <= (1 - SLACK) ** 2).all() for q in P)
best_t, best_X = None, X0.copy(); Xc = X0.copy()
lo, hi = t0 - 0.06, min(1.0, t0 + 0.05)
for tstart in (t0 - 0.0005, t0 - 0.002, t0 - 0.01):       # find a feasible start just below t0 (exact feasibility may need a tiny loss)
    res = minimize(pen, Xc[free].ravel(), args=(tstart,), jac=True, method='L-BFGS-B', options={'maxiter': ITERS, 'ftol': 1e-30, 'gtol': 1e-16})
    X = X0.copy(); X[free] = res.x.reshape(-1, 4)
    if feasible(X, tstart): lo, best_t, best_X, Xc = tstart, tstart, X.copy(), X.copy(); break
print(json.dumps({'start_t': best_t, 'sec': round(time.time() - T0, 1)}), flush=True)
for it in range(12):
    t = (lo + hi) / 2; w = Xc[free].ravel()
    for rep in range(4):                         # active set: pairs currently > 0.97; re-solve if a non-active pair exceeds 1
        PA, PB = active_pairs(np.vstack([X0[fixed], w.reshape(-1, 4)]) if False else (lambda Z: (Z.__setitem__(free, w.reshape(-1, 4)) or Z))(X0.copy()))
        res = minimize(pen, w, args=(t,), jac=True, method='L-BFGS-B', options={'maxiter': ITERS, 'ftol': 1e-30, 'gtol': 1e-16})
        w = res.x; X = X0.copy(); X[free] = w.reshape(-1, 4)
        nnX = (X * X).sum(1); DX = nnX[:, None] + nnX[None] - 2 * X @ X.T; DX[np.ix_(fixed, fixed)] = 0
        if DX.max() <= 1: break
    ok = feasible(X, t)
    print(json.dumps({'t': round(t, 6), 'penalty': float(res.fun), 'feasible': bool(ok), 'sec': round(time.time() - T0, 1)}), flush=True)
    if ok: lo, best_t, best_X, Xc = t, t, X.copy(), X.copy()
    else: hi = t
np.save(OUT + '_lift.npy', best_X); print(json.dumps({'best_t': best_t, 'points': m, 'contacts_in_graph': not NOCONTACT}), flush=True)
