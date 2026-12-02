"""Numerical check of Lemma 4* (theta > 120 deg, special points on the back arc of the great circle through an edge).
Builds random sets, inserts points of X on the back arc of some edge (when admissible), colours by Lemma 4* and verifies.
Usage: lemma4star_check.py THETA N SEEDS"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import greedy, edges, nrm
from edgeplane import frame, check
th, N, S = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
t = np.cos(np.radians(th)); h0 = np.cos(np.radians(th) / 2); rng = np.random.default_rng(11)
st = {'theta': th, 'sets': 0, 'with_special': 0, 'tests': 0, 'proper': 0, 'improper': 0}
def colour(X, nb, q, p):
    m = nrm(X[p] + X[q]); e1, e2 = frame(X[p], X[q]); n = len(X)
    pi = np.stack([X @ e1, X @ e2], 1); r = np.linalg.norm(pi, axis=1)
    ang = np.degrees(np.arctan2(pi[:, 1], pi[:, 0])) % 360
    Dq = sorted(ang[y] for y in nb[q] if y != p and r[y] > 1e-9)
    if Dq:
        d = np.diff(np.r_[Dq, Dq[0] + 360]); k = int(np.argmax(d)); gap, start = d[k], Dq[k]
    else: gap, start = 360.0, 0.0
    if gap <= 90 + 1e-7: return None, 0
    phi0 = (start + (gap - 90) / 2) % 360
    col = -np.ones(n, int); col[X @ m > h0 + 1e-9] = 4; col[p] = 4; col[q] = 0; nsp = 0
    for x in range(n):
        if col[x] >= 0: continue
        if r[x] < 1e-9:
            nsp += 1
            col[x] = 1 if q in nb[x] else 0          # p' must avoid q's colour 0
        else: col[x] = int(((ang[x] - phi0) % 360) // 90)
    return col, nsp
for s in range(S):
    X, _ = greedy(th, N, s); E = edges(X, t)
    if not E: continue
    st['sets'] += 1
    i, j = E[int(rng.integers(len(E)))]
    # back arc of the edge (i, j): points on the great circle of span(X[i], X[j]) near -m
    m = nrm(X[i] + X[j]); w = X[i] - (X[i] @ m) * m; w = nrm(w)
    added = 0
    for eta in np.radians(np.linspace(-(1.5 * th - 180), 1.5 * th - 180, 7)):
        z = np.cos(np.pi + eta) * m + np.sin(np.pi + eta) * w
        if np.all(X @ z >= t - 1e-12) and np.all(X @ z <= 1 - 1e-6):
            X = np.vstack([X, z]); added += 1
    E = edges(X, t); nb = {a: [] for a in range(len(X))}
    for a, b in E: nb[a].append(b); nb[b].append(a)
    if added: st['with_special'] += 1
    for (q, p) in ((i, j), (j, i)):
        col, nsp = colour(X, nb, q, p)
        if col is None: continue
        st['tests'] += 1
        if check(col, E): st['improper'] += 1
        else: st['proper'] += 1
print(json.dumps(st))
