#!/usr/bin/env python3
"""x3_adversary.py - CEGAR-style adversary against Lemma X3 / TRI3 and TRI2 at the crux (agent crux).
Loop: find a valid TRI3 choice (rotation, injective contact->quarter map, class 5 = moved neighbours); then try to add a point
that blocks it (a neighbour of contact v' in its quarter adjacent to a moved neighbour of v, or a new moved neighbour first),
keeping X admissible (diam <= 1, exact edges).  Stops when no TRI3 choice exists (then tests TRI2 and full 5-colourability).
Usage: x3_adversary.py ROUNDS SEED [START.npy]"""
import sys, itertools, numpy as np
ROUNDS, seed = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed)
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
def inside(x, tol=1e-12): return x @ x <= 1 / 3 + tol and np.all(np.sum((P - x) ** 2, 1) <= 1 + tol)
def nbr(k, t, d, ps):
    i, j = [m for m in range(3) if m != k]
    mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
    if nu2 < 0: return None
    bb = np.sqrt(nu2 / 2); return np.r_[mu @ P2, bb * np.cos(ps), bb * np.sin(ps)]
def nbr_adjacent(k, y, want_arc, tries=3000):   # neighbour z of contact k with |z - y| = 1 and b-direction in want_arc
    for _ in range(tries):
        t = rng.uniform(0, 1) if rng.uniform() < 0.6 else rng.choice([rng.uniform(0, 0.1), rng.uniform(0.9, 1)])
        d = rng.choice([0.0, rng.uniform(0, 0.02), rng.uniform(0, 0.15)])
        z0 = nbr(k, t, d, 0.0)
        if z0 is None: continue
        a = z0[:2]; rb = np.linalg.norm(z0[2:]); by = y[2:]; nby = np.linalg.norm(by)
        need = 1 - np.sum((y[:2] - a) ** 2)
        if rb < 1e-9 or nby < 1e-9: continue
        c = (nby ** 2 + rb ** 2 - need) / (2 * nby * rb)
        if abs(c) > 1: continue
        for sg in (1, -1):
            th = np.arctan2(by[1], by[0]) + sg * np.arccos(c)
            if not (want_arc[0] <= (np.degrees(th) - want_arc[0]) % 360 + want_arc[0] < want_arc[1]): continue
            z = np.r_[a, rb * np.cos(th), rb * np.sin(th)]
            if inside(z, 1e-9) and abs(np.sum((z - y) ** 2) - 1) < 1e-9: return z
    return None
def nbr_in_arc(k, arc, tries=200):
    for _ in range(tries):
        t = rng.uniform(0, 1); d = rng.choice([0.0, rng.uniform(0, 0.02), rng.uniform(0, 0.15)])
        z = nbr(k, t, d, np.radians(rng.uniform(arc[0], arc[1])))
        if z is not None and inside(z, 1e-9): return z
    return None
def graph(X):
    D2 = np.sum((X[:, None] - X[None]) ** 2, 2); A = np.abs(D2 - 1) < 1e-9; np.fill_diagonal(A, False); return A, D2
def dirs(X):
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); return np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360, nb
def tri3_choices(X, A):
    pa, nb = dirs(X); n = len(X)
    crit = sorted(set([(v + e) % 360 for v in pa[nb > 1e-12] for e in (1e-6, -1e-6)] + [0.0, 45.0]))
    for al in crit:
        quarter = np.where(nb > 1e-12, ((pa - al) % 360 // 90).astype(int), -1)
        for js in itertools.permutations(range(4), 3):
            col = np.where(quarter >= 0, quarter, -1); moved = {}
            for k in range(3):
                col[k] = js[k]; moved[k] = [y for y in np.flatnonzero(A[k]) if y > 2 and quarter[y] == js[k]]
                for y in moved[k]: col[y] = 4
            free = [c for c in range(4) if c not in js][0]
            col[(quarter < 0) & (np.arange(n) > 2)] = free
            if not np.any(A & (col[:, None] == col[None])): return al, js, moved
    return None
def tri2_choice(X, A):
    pa, nb = dirs(X); n = len(X)
    crit = sorted(set([(v + e) % 360 for v in pa[nb > 1e-12] for e in (1e-6, -1e-6)] + [0.0]))
    for p_, q_ in itertools.permutations(range(3), 2):
        r_ = 3 - p_ - q_
        for al in crit:
            quarter = np.where(nb > 1e-12, ((pa - al) % 360 // 90).astype(int), -1)
            for jq in (1, 2, 3):
                col = np.where(quarter >= 0, quarter, -1); col[p_] = 0; col[q_] = jq; col[r_] = 4; moved = {p_: [], q_: [], r_: []}
                for k, jj in ((p_, 0), (q_, jq)):
                    for y in np.flatnonzero(A[k]):
                        if y > 2 and quarter[y] == jj: col[y] = 4; moved[k].append(y)
                free = [c for c in range(4) if c not in (0, jq)][0]; col[(quarter < 0) & (np.arange(n) > 2)] = free
                if not np.any(A & (col[:, None] == col[None])):
                    js = [0, 0, 0]; js[p_] = 0; js[q_] = jq; js[r_] = -1
                    return al, js, moved, (p_, q_)
    return None
def tri2_ok(X, A):
    pa, nb = dirs(X); n = len(X)
    crit = sorted(set([(v + e) % 360 for v in pa[nb > 1e-12] for e in (1e-6, -1e-6)] + [0.0]))
    for p_, q_ in itertools.permutations(range(3), 2):
        r_ = 3 - p_ - q_
        for al in crit:
            quarter = np.where(nb > 1e-12, ((pa - al) % 360 // 90).astype(int), -1)
            for jq in (1, 2, 3):
                col = np.where(quarter >= 0, quarter, -1); col[p_] = 0; col[q_] = jq; col[r_] = 4
                for k, jj in ((p_, 0), (q_, jq)):
                    for y in np.flatnonzero(A[k]):
                        if y > 2 and quarter[y] == jj: col[y] = 4
                free = [c for c in range(4) if c not in (0, jq)][0]; col[(quarter < 0) & (np.arange(n) > 2)] = free
                if not np.any(A & (col[:, None] == col[None])): return True
    return False
X = np.load(sys.argv[3]) if len(sys.argv) > 3 else P.copy()
if len(X) <= 3:
    for k in range(3):
        for a0 in (0, 90, 180, 270):
            z = nbr_in_arc(k, (a0 + 5, a0 + 85))
            if z is not None and all(np.sum((z - x) ** 2) <= 1 + 1e-12 for x in X): X = np.vstack([X, z])
log = []
for rd in range(ROUNDS):
    A, D2 = graph(X)
    import os
    if os.environ.get('TARGET') == 'tri2':
        ch = tri2_choice(X, A)
        if ch is None:
            print('NO TRI2 CHOICE at round', rd, 'n', len(X)); np.save('Borsuk/agents/crux/out/x3_tri2cex_%d.npy' % seed, X); break
        al, js, moved, pq = ch; pairs = [pq]
    else:
        ch = tri3_choices(X, A)
        if ch is None:
            print('NO TRI3 CHOICE at round', rd, 'n', len(X), 'TRI2', tri2_ok(X, A)); np.save('Borsuk/agents/crux/out/x3_cex_%d.npy' % seed, X); break
        al, js, moved = ch; pairs = None
    added = False
    for _ in range(150):
        v, v2 = (rng.choice(3, 2, replace=False) if pairs is None else (pairs[0] if rng.uniform() < 0.5 else pairs[0][::-1]))
        arc2 = ((al + 90 * js[v2]) % 360, (al + 90 * js[v2]) % 360 + 90)
        if moved[v] and rng.uniform() < 0.7: y = X[rng.choice(moved[v])]
        else:
            arc = ((al + 90 * js[v]) % 360, (al + 90 * js[v]) % 360 + 90); y = nbr_in_arc(v, arc)
            if y is None or not all(np.sum((y - x) ** 2) <= 1 + 1e-12 for x in X): continue
        z = nbr_adjacent(v2, y, arc2)
        if z is None: continue
        cand = [z] if any(np.allclose(y, x) for x in X) else [y, z]
        if all(np.sum((c - x) ** 2) <= 1 + 1e-12 for c in cand for x in X) and (len(cand) == 1 or np.sum((cand[0] - cand[1]) ** 2) <= 1 + 1e-9):
            X = np.vstack([X] + [c[None] for c in cand]); added = True; break
    if not added: log.append(rd)
    if rd % 25 == 0: print('round', rd, 'n', len(X), 'edges', int(A.sum() / 2), 'stuck rounds', len(log), flush=True)
else:
    A, D2 = graph(X); print('END rounds', ROUNDS, 'n', len(X), 'edges', int(A.sum() / 2), 'TRI3 ok', tri3_choices(X, A) is not None, 'TRI2', tri2_ok(X, A))
np.save('Borsuk/agents/crux/out/x3_last_%d.npy' % seed, X)
