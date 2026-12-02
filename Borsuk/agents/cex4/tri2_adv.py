#!/usr/bin/env python3
"""cex4: optimisation adversary against crux's TRI2 at the crux (m = 3, r = 1/3).  Model: X = contacts + neighbours of
contacts; a neighbour of contact k is (k, t, d, phi): mu_k = -d, the other two (1+d)(1-t), (1+d)t, |nu|^2 = 1 - 2d - |mu|^2,
b = nu/sqrt2 at angle phi (crux x3_adversary.nbr).  Loop: find an unblocked TRI2 choice (labelling, rotation, quarter pair);
block it with a cross edge y ~ z (y in N(p) in p's quarter, z in N(q) in q's quarter) found by SLSQP over the new point(s)
(and, if needed, all points with designated edges kept): equality |y - z| = 1, all other pairs <= 1 - MARGIN.
Usage: tri2_adv.py ROUNDS SEED OUT [MARGIN] [ONEPAIR]   (ONEPAIR: only the labellings (0, 1), (1, 0))"""
import sys, json, itertools, time, numpy as np
from scipy.optimize import minimize
ROUNDS, seed, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; MARGIN = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-7
ONEPAIR = len(sys.argv) > 5
rng = np.random.default_rng(seed)
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
DMAX = 0.2
def coords(k, t, d, ph):
    i, j = [m for m in range(3) if m != k]
    mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
    bb = np.sqrt(max(nu2, 0) / 2); return np.r_[mu @ P2, bb * np.cos(ph), bb * np.sin(ph)], nu2
class Cfg:
    def __init__(s): s.pts = []; s.edges = set()          # pts: list of [k, t, d, phi]
    def X(s): return np.vstack([P] + [coords(*p)[0][None] for p in s.pts]) if s.pts else P.copy()
def adj(X, tol=1e-9):
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); A = np.abs(D2 - 1) < tol; np.fill_diagonal(A, False); return A, D2
def tri2_choice(X, A):
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); pa = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360; n = len(X)
    crit = sorted(set([(v + e) % 360 for v in pa[nb > 1e-12] for e in (1e-6, -1e-6)] + [0.0]))
    for p_, q_ in ([(0, 1), (1, 0)] if ONEPAIR else itertools.permutations(range(3), 2)):
        r_ = 3 - p_ - q_
        for al in crit:
            quarter = np.where(nb > 1e-12, ((pa - al) % 360 // 90).astype(int), -1)
            for jq in (1, 2, 3):
                col = np.where(quarter >= 0, quarter, -1); col[p_] = 0; col[q_] = jq; col[r_] = 4
                for k, jj in ((p_, 0), (q_, jq)):
                    for y in np.flatnonzero(A[k]):
                        if y > 2 and quarter[y] == jj: col[y] = 4
                free = [c for c in range(4) if c not in (0, jq)][0]; col[(quarter < 0) & (np.arange(n) > 2)] = free
                if not np.any(A & (col[:, None] == col[None])): return p_, q_, al, jq
    return None
def block(cfg, ch, tries=60):
    p_, q_, al, jq = ch; X = cfg.X(); A, D2 = adj(X); n = len(X)
    arc_p = (np.radians(al), np.radians(al + 90)); arc_q = (np.radians(al + 90 * jq), np.radians(al + 90 * jq + 90))
    b = X[:, 2:]; pa = np.arctan2(b[:, 1], b[:, 0]) % (2 * np.pi)
    def inarc(ph, arc): return ((ph - arc[0]) % (2 * np.pi)) < (arc[1] - arc[0])
    movedp = [i for i in np.flatnonzero(A[p_]) if i > 2 and inarc(pa[i], arc_p)]
    movedq = [i for i in np.flatnonzero(A[q_]) if i > 2 and inarc(pa[i], arc_q)]
    for attempt in range(tries):
        mode = rng.choice(['new2', 'useY', 'useZ']) if (movedp or movedq) else 'new2'
        if mode == 'useY' and not movedp: mode = 'new2'
        if mode == 'useZ' and not movedq: mode = 'new2'
        newk = [q_] if mode == 'useY' else [p_] if mode == 'useZ' else [p_, q_]
        arcs = [arc_q] if mode == 'useY' else [arc_p] if mode == 'useZ' else [arc_p, arc_q]
        fixed = X[rng.choice(movedp)] if mode == 'useY' else X[rng.choice(movedq)] if mode == 'useZ' else None
        m = len(newk)
        z0 = []
        for k, arc in zip(newk, arcs):
            z0 += [rng.uniform(0.02, 0.98), rng.choice([0.0, rng.uniform(0, 0.03), rng.uniform(0, DMAX)]), rng.uniform(arc[0] + 0.05, arc[1] - 0.05)]
        z0 = np.array(z0)
        def pts(z): return [coords(newk[i], z[3 * i], z[3 * i + 1], z[3 * i + 2]) for i in range(m)]
        def eq(z):
            Q = pts(z)
            if m == 1: return np.array([((Q[0][0] - fixed) ** 2).sum() - 1])
            return np.array([((Q[0][0] - Q[1][0]) ** 2).sum() - 1])
        def ineq(z):
            Q = pts(z); out = []
            for i in range(m):
                c, nu2 = Q[i]; out.append(nu2 - 1e-6)
                dd = ((X[3:] - c) ** 2).sum(1)
                if m == 1: dd = dd[np.abs(((X[3:] - fixed) ** 2).sum(1)) > 1e-18]          # skip the partner itself
                out.extend((1 - MARGIN - dd).tolist())
                a0, a1 = arcs[i]; ph = z[3 * i + 2]; out += [ph - a0 - 1e-4, a1 - 1e-4 - ph]
            return np.array(out)
        bnds = []
        for i in range(m): bnds += [(0, 1), (0, DMAX), (None, None)]
        res = minimize(lambda z: 0.0, z0, method='SLSQP', bounds=bnds, constraints=[{'type': 'eq', 'fun': eq}, {'type': 'ineq', 'fun': ineq}], options={'maxiter': 300, 'ftol': 1e-14})
        if res.success and np.abs(eq(res.x)).max() < 1e-12 and ineq(res.x).min() > -1e-12:
            for i in range(m): cfg.pts.append([newk[i], res.x[3 * i], res.x[3 * i + 1], res.x[3 * i + 2] % (2 * np.pi)])
            return True
    return False
cfg = Cfg(); t0 = time.time(); stuck = 0; log = open(OUT + '.log', 'w')
for rd in range(ROUNDS):
    X = cfg.X(); A, D2 = adj(X)
    if D2.max() > 1 + 1e-9: print('diameter violated', D2.max()); break
    ch = tri2_choice(X, A)
    if ch is None:
        print(json.dumps({'event': 'NO TRI2 CHOICE', 'round': rd, 'n': len(X), 'edges': int(A.sum() // 2)}), flush=True); break
    ok = block(cfg, ch)
    if not ok: stuck += 1
    if rd % 10 == 0:
        msg = {'round': rd, 'n': len(X), 'edges': int(A.sum() // 2), 'stuck': stuck, 'choice': [int(ch[0]), int(ch[1]), round(float(ch[2]), 2), int(ch[3])], 'sec': round(time.time() - t0, 1)}
        print(json.dumps(msg), flush=True); log.write(json.dumps(msg) + '\n')
np.save(OUT + '_X.npy', cfg.X()); json.dump(cfg.pts, open(OUT + '_pts.json', 'w'))
X = cfg.X(); A, D2 = adj(X); print(json.dumps({'end': True, 'n': len(X), 'edges': int(A.sum() // 2), 'tri2_choice': tri2_choice(X, A) is not None, 'maxD': float(np.sqrt(D2.max()))}))
