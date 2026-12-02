#!/usr/bin/env python3
"""tri_rule_test.py - numerical adversary for X-dependent quarter rules at the crux WITH bulge points (agent crux).
X: contacts p0, p1, p2 (unit triangle, r = 1/3) + exact contact neighbours (spherical and bulge: mu_k = -delta) + exact mates
(|x - y| = 1) + random points, all in Omega_3, diam <= 1.  Rules tried (all labellings, rotations at critical angles):
  TRI   : Tri120 (D_p misses Q1; colour 5 = {r} + N(q) in Q3);
  TRI2  : p -> Q1, q -> Q3, colour 5 = {r} + (N(p) in Q1) + (N(q) in Q3)  [needs no cross edge];
plus planar points (b = 0) by first free colour.  Counts sets where no rule works and why (Reuleaux pair inside a quarter, or
cross edge).  Usage: tri_rule_test.py NSETS NPTS SEED"""
import sys, numpy as np
NS, NP, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed); ADV = int(sys.argv[4]) if len(sys.argv) > 4 else 0; SEEDF = sys.argv[5] if len(sys.argv) > 5 else None
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
def inside(x, tol=1e-12): return x @ x <= 1 / 3 + tol and np.all(np.sum((P - x) ** 2, 1) <= 1 + tol)
def neighbour(k):
    i, j = [m for m in range(3) if m != k]
    for _ in range(100):
        t = rng.uniform(0, 1) if ADV != 3 else (rng.uniform(0.003, 0.12) if rng.uniform() < 0.5 else rng.uniform(0.88, 0.997)); d = rng.choice([0.0, rng.uniform(0, 0.03), rng.uniform(0, 0.15)])
        mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
        if nu2 < 0: continue
        if rng.uniform() < 0.15: nu2 = 0.0 if d > 0 and abs(1 - 2 * d - mu @ mu) >= 0 and False else nu2
        a = mu @ P2; bb = np.sqrt(nu2 / 2); ps = rng.uniform(0, 2 * np.pi)
        x = np.r_[a, bb * np.cos(ps), bb * np.sin(ps)]
        if inside(x, 1e-9): return x
    return None
def nbr_param(k, t, d, ps):
    i, j = [m for m in range(3) if m != k]
    mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
    if nu2 < 0: return None
    a = mu @ P2; bb = np.sqrt(nu2 / 2)
    return np.r_[a, bb * np.cos(ps), bb * np.sin(ps)]
def cross_mate(y, l):   # neighbour z of contact l with |y - z| = 1
    for _ in range(100):
        t = rng.uniform(0, 1); d = rng.choice([0.0, rng.uniform(0, 0.03), rng.uniform(0, 0.15)])
        z0 = nbr_param(l, t, d, 0.0)
        if z0 is None: continue
        a = z0[:2]; rb = np.linalg.norm(z0[2:]); by = y[2:]; nby = np.linalg.norm(by)
        need = 1 - np.sum((y[:2] - a) ** 2)   # |b_y - b_z|^2
        if rb < 1e-9 or nby < 1e-9: continue
        c = (nby ** 2 + rb ** 2 - need) / (2 * nby * rb)   # cos of angle between b_y and b_z
        if abs(c) > 1: continue
        th = np.arctan2(by[1], by[0]) + rng.choice([-1, 1]) * np.arccos(c)
        z = np.r_[a, rb * np.cos(th), rb * np.sin(th)]
        if inside(z, 1e-9) and abs(np.sum((z - y) ** 2) - 1) < 1e-9: return z
    return None
def mate(x):
    for _ in range(200):
        u = rng.normal(size=4); u /= np.linalg.norm(u); y = x + u
        if inside(y, 1e-12): return y
    return None
def randpt():
    for _ in range(1000):
        y = rng.uniform(-R, R, 4)
        if inside(y): return y
def colour_ok(X, A, col): return not np.any(A & (col[:, None] == col[None]))
stats = {'sets': 0, 'tri': 0, 'tri2': 0, 'none': 0, 'n': []}
fails = []
ALLSETS = []
for it in range(NS):
    X = [p for p in P]
    if SEEDF:
        S0 = np.load(SEEDF); X = [x for x in S0[:3]]
        for k in range(3):   # minimal dense subset of the neighbours of contact k (random greedy)
            Nk = [i for i in range(3, len(S0)) if abs(np.sum((S0[i] - P[k]) ** 2) - 1) < 1e-9 and np.linalg.norm(S0[i, 2:]) > 1e-9]
            Nk = list(rng.permutation(Nk)); chosen = []
            for i in Nk:
                angs = np.sort([np.degrees(np.arctan2(S0[j, 3], S0[j, 2])) % 360 for j in chosen + [i]])
                chosen.append(i)
                if len(angs) >= 4 and np.max(np.diff(np.r_[angs, angs[0] + 360])) <= 90: break
            for i in chosen:
                if all(np.sum((S0[i] - x) ** 2) <= 1 + 1e-12 for x in X): X.append(S0[i])
    while len(X) < NP:
        r_ = rng.uniform()
        if ADV and r_ < (0.5 if ADV == 1 else 0.85) and len(X) > 3:
            y = X[rng.integers(3, len(X))]; ks = [k for k in range(3) if abs(np.sum((y - P[k]) ** 2) - 1) < 1e-9]
            z = cross_mate(y, rng.choice([l for l in range(3) if l not in ks])) if ks else neighbour(rng.integers(3))
        else:
            z = neighbour(rng.integers(3)) if r_ < 0.45 + 0.4 * ADV else (mate(X[rng.integers(len(X))]) if r_ < 0.85 + 0.1 * ADV else randpt())
        if z is None: continue
        if all(np.sum((z - x) ** 2) <= 1 + 1e-12 for x in X): X.append(z)
    X = np.array(X); n = len(X); stats['sets'] += 1; stats['n'].append(n)
    import os
    if os.environ.get('SAVEALL'): ALLSETS.append(X)
    D2 = np.sum((X[:, None] - X[None]) ** 2, 2); A = np.abs(D2 - 1) < 1e-9; np.fill_diagonal(A, False)
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); pa = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    crit = sorted(set([(v + e) % 360 for v in pa[nb > 1e-12] for e in (1e-6, -1e-6, 45.0)] + [0.0]))
    found = None
    for p_ in range(3):
        for q_ in range(3):
            if q_ == p_: continue
            r_ = 3 - p_ - q_
            for al in crit:
                quarter = np.where(nb > 1e-12, ((pa - al) % 360 // 90).astype(int), -1)
                for rule, jq in (('tri', 2), ('tri2', 2), ('tri2', 1), ('tri2', 3)):
                    col = np.where(quarter >= 0, quarter, -1)
                    col[p_] = 0; col[q_] = jq; col[r_] = 4
                    Nq = [y for y in np.flatnonzero(A[q_]) if y > 2 and quarter[y] == jq]
                    Np = [y for y in np.flatnonzero(A[p_]) if y > 2 and quarter[y] == 0]
                    if rule == 'tri' and Np: continue
                    for y in Nq: col[y] = 4
                    if rule == 'tri2':
                        for y in Np: col[y] = 4
                    # planar non-contacts: first colour not used by neighbours
                    for x in range(3, n):
                        if quarter[x] < 0:
                            used = set(col[np.flatnonzero(A[x])].tolist()); col[x] = next((c for c in range(5) if c not in used), 0)
                    if colour_ok(X, A, col): found = rule; break
                if found: break
            if found: break
        if found: break
    dense = 0
    for k in range(3):
        Nk = [y for y in np.flatnonzero(A[k]) if y > 2 and nb[y] > 1e-12]
        d_ = np.sort(pa[Nk]) if Nk else np.array([])
        g = 360.0 if len(d_) == 0 else np.max(np.diff(np.r_[d_, d_[0] + 360]))
        dense += g <= 90
    stats.setdefault('dense3', 0); stats['dense3'] += dense == 3
    cr = sum(1 for k in range(3) for l in range(k + 1, 3) for y in np.flatnonzero(A[k]) for z in np.flatnonzero(A[l]) if y > 2 and z > 2 and A[y, z])
    stats.setdefault('cross', 0); stats['cross'] += cr
    Wm = np.array([np.linalg.solve(np.vstack([P2.T, np.ones(3)]), np.r_[x[:2], 1.0]) for x in X])   # barycentrics mu
    reu = [(i, j) for i in range(3, n) for j in range(i + 1, n) if A[i, j] and Wm[i] @ Wm[j] < 0]
    stats.setdefault('reuleaux', 0); stats['reuleaux'] += len(reu)
    stats.setdefault('reu_sets', 0); stats['reu_sets'] += len(reu) > 0
    planar = [i for i in range(3, n) if nb[i] < 1e-12]
    stats.setdefault('planar', 0); stats['planar'] += len(planar)
    # TRI3: all three contacts join distinct quarters, class 5 = union of their in-quarter neighbours (no contact in class 5)
    tri3 = False
    import itertools
    for al in crit:
        quarter = np.where(nb > 1e-12, ((pa - al) % 360 // 90).astype(int), -1)
        for js in itertools.permutations(range(4), 3):
            col = np.where(quarter >= 0, quarter, -1)
            for k in range(3):
                col[k] = js[k]
                for y in np.flatnonzero(A[k]):
                    if y > 2 and quarter[y] == js[k]: col[y] = 4
            free = [c for c in range(4) if c not in js][0]
            for x in range(3, n):
                if quarter[x] < 0: col[x] = free
            if colour_ok(X, A, col): tri3 = True; break
        if tri3: break
    stats.setdefault('tri3', 0); stats['tri3'] += tri3
    if found: stats[found] += 1
    else: stats['none'] += 1; fails.append(X)
print({k: (v if k != 'n' else (min(v), max(v))) for k, v in stats.items()})
import os
if os.environ.get('SAVEALL'): np.save(os.environ['SAVEALL'], np.array(ALLSETS, dtype=object), allow_pickle=True)
if fails: np.save('Borsuk/agents/crux/out/tri_fail_%d.npy' % seed, np.array(fails[0]))
