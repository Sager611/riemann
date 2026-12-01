#!/usr/bin/env python3
"""crux_adv5.py - adversary for type-5 (five contacts) configurations near the type-4 degeneration (agent crux).

Contacts p_1..p_5 (|p_i|^2 = r, pairwise <= 1, weights lam >= LMIN, sum lam p = 0); p_5 is the light contact
(lam_5 <= LAM5MAX, lam_5 <= lam_i).  n = unit normal of aff(p_1..p_4), signed by SIDE: SIDE = +1 puts p_5 below
(<p_5, n> < <p_1, n>), SIDE = -1 above.  Frame: t = h_K(n) <= 1/2 (short side up), witnesses a+ = a, a- = a - n.
All listed points lie in B(0, sqrt r), in the slab t - 1 <= <x, n> <= t, pairwise <= 1 (except x, y).
Rules (env RULE):
  cap:C      part 5 = {<x, n> <= C}; parts i = {<x, n> >= C} cap Voronoi sector of p_i projected to n^perp (i = 1..4).
  pow:ALPHA  power cells of the 5 contacts with weights ALPHA * lam_i (P7).
Usage: crux_adv5.py R NSTART SEED PART SIDE LAM5MAX [LMIN]"""
import sys, os, json, numpy as np
from scipy.optimize import minimize
r, NS, seed, PART, SIDE, LAM5MAX = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
LMIN = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-4
RULE = os.environ.get('RULE', 'cap:-0.2'); R = np.sqrt(r); rng = np.random.default_rng(seed)
iu = np.triu_indices(5, 1)

def unpack(z): return z[:20].reshape(5, 4), z[20:25], z[25:29], z[29:33], z[33:37]

def normal(P):
    A = P[1:4] - P[0]
    # unit normal of aff(p1..p4): null vector of the 3x4 matrix A
    _, _, Vt = np.linalg.svd(A)
    n = Vt[-1]
    s = (P[4] - P[0]) @ n
    return n * (-np.sign(s) * SIDE if s != 0 else 1.0)

def part_cons(v, P, lam, n, k):
    kind, *par = RULE.split(':'); par = [float(q) for q in par]
    if kind == 'cap':
        C = par[0] + P[0] @ n   # level relative to the hyperplane of the four heavy contacts
        if k == 5: return np.array([C - v @ n])
        Pt = P[:4] - np.outer(P[:4] @ n, n); i = k - 1
        return np.r_[v @ n - C, [(Pt[i] - Pt[j]) @ v for j in range(4) if j != i]]
    if kind == 'pow':
        al = par[0]; i = k - 1
        return np.array([(P[i] - P[j]) @ v - al * (lam[j] - lam[i]) / 2 for j in range(5) if j != i])
    raise ValueError(RULE)

def eqf(z):
    P, lam, a, x, y = unpack(z)
    return np.r_[np.sum(P ** 2, 1) - r, lam @ P, np.sum(lam) - 1]

def ineqf(z):
    P, lam, a, x, y = unpack(z); n = normal(P); am = a - n; t = a @ n
    D = np.sum((P[:, None] - P[None]) ** 2, 2)[iu]
    out = [lam - LMIN, [LAM5MAX - lam[4]], lam[:4] - lam[4], 1 - D, [r - a @ a, r - am @ am, 0.5 - t],
           1 - np.sum((P - a) ** 2, 1), 1 - np.sum((P - am) ** 2, 1), t - P @ n, P @ n - t + 1]
    for v in (x, y):
        out += [[r - v @ v], 1 - np.sum((P - v) ** 2, 1), [1 - np.sum((v - a) ** 2), 1 - np.sum((v - am) ** 2)],
                [t - v @ n, v @ n - t + 1], part_cons(v, P, lam, n, PART)]
    return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])

cons = [{'type': 'eq', 'fun': eqf}, {'type': 'ineq', 'fun': ineqf}]
T0 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)

def start():
    hmin = np.sqrt(max(r - 3 / 8, 0)) * 1.0001
    for _ in range(20000):
        Q, _ = np.linalg.qr(rng.normal(size=(4, 4)))
        h = rng.uniform(hmin, max(hmin + 0.02, 0.25)); rho = np.sqrt(max(r - h * h, 1e-9))
        P = np.zeros((5, 4))
        X3 = T0 + rng.uniform(0, 0.25) * rng.uniform() * rng.normal(size=(4, 3)); X3 /= np.linalg.norm(X3, axis=1)[:, None]
        P[:4, :3] = rho * X3; P[:4, 3] = h * SIDE
        u = rng.normal(size=3); u /= np.linalg.norm(u); dep = rng.uniform(0.2, 1.0) * R
        P[4] = np.r_[np.sqrt(max(r - dep * dep, 0)) * u, -SIDE * dep]
        P = P @ Q.T
        if np.max(np.sum((P[:, None] - P[None]) ** 2, 2)) > 1: continue
        A = np.vstack([P.T, np.ones(5)]); lam = np.linalg.solve(A, np.r_[0, 0, 0, 0, 1.0])
        if np.any(lam < LMIN) or lam[4] > LAM5MAX or np.any(lam[:4] < lam[4]): continue
        n = normal(P); hs = P @ n
        lo = max(1 - R, hs.max()); hi = min(0.5, 1 + hs.min())
        if lo > hi: continue
        t = rng.uniform(lo, hi); w = rng.normal(size=4); w -= (w @ n) * n
        amax = np.sqrt(max(r - max(t, 1 - t) ** 2, 0)); w *= amax * rng.uniform() / max(np.linalg.norm(w), 1e-12)
        a = w + t * n; am = a - n
        if np.max(np.sum((P - a) ** 2, 1)) > 1 or np.max(np.sum((P - am) ** 2, 1)) > 1: continue
        V = rng.uniform(-R, R, (20000, 4))
        ok = (np.sum(V ** 2, 1) <= r) & np.all(np.sum((V[:, None] - P[None]) ** 2, 2) <= 1, 1) & (np.sum((V - a) ** 2, 1) <= 1) & (np.sum((V - am) ** 2, 1) <= 1)
        ok &= (V @ n <= t) & (V @ n >= t - 1)
        idx = np.flatnonzero(ok)[:3000]
        idx = idx[np.array([np.all(part_cons(V[i], P, lam, n, PART) >= 0) for i in idx], bool)] if len(idx) else idx
        if len(idx) < 2: continue
        i, j = rng.choice(idx, 2, replace=False)
        return np.r_[P.ravel(), lam, a, V[i], V[j]]
    raise RuntimeError('no start')

best = (-1, None)
for st in range(NS):
    try: z0 = start()
    except RuntimeError: continue
    res = minimize(lambda z: -np.sum((unpack(z)[3] - unpack(z)[4]) ** 2), z0, constraints=cons, method='SLSQP',
                   options={'maxiter': 800, 'ftol': 1e-12})
    z = res.x
    try: viol = max(np.max(np.abs(eqf(z))), max(0, -np.min(ineqf(z))))
    except Exception: continue
    val = np.sqrt(max(-res.fun, 0))
    if viol < 1e-8 and val > best[0]: best = (val, z.copy())
if best[1] is None:
    print(json.dumps({'type': 't5', 'r': r, 'rule': RULE, 'part': PART, 'side': SIDE, 'lam5max': LAM5MAX, 'best': None})); sys.exit()
P, lam, a, x, y = unpack(best[1]); n = normal(P)
ed = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2))[iu]
allp = {'p%d' % (i + 1): P[i] for i in range(5)}; allp.update({'a+': a, 'a-': a - n, 'x': x, 'y': y})
act = [k1 + '-' + k2 for k1 in allp for k2 in allp if k1 < k2 and abs(np.linalg.norm(allp[k1] - allp[k2]) - 1) < 1e-6]
print(json.dumps({'type': 't5', 'r': r, 'rule': RULE, 'part': PART, 'side': SIDE, 'lam5max': LAM5MAX, 'best': round(float(best[0]), 6),
                  'lam': [round(float(v), 4) for v in lam], 'edges': [round(float(v), 4) for v in sorted(ed)], 't': round(float(a @ n), 4),
                  'p5n': round(float(P[4] @ n), 4), 'unit_pairs': act}))
OUT = os.environ.get('OUTDIR', 'Borsuk/agents/crux/out'); os.makedirs(OUT, exist_ok=True)
json.dump({'type': 't5', 'r': r, 'rule': RULE, 'part': PART, 'side': SIDE, 'z': best[1].tolist(), 'val': float(best[0])},
          open('%s/adv5_%s_%s_p%d_s%d_l%s_%d.json' % (OUT, r, RULE.replace(':', '_'), PART, SIDE, LAM5MAX, seed), 'w'))
