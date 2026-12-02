#!/usr/bin/env python3
"""s120_test.py - numerical sanity test of Theorem S120 (Lemma D3 + Tri120 colouring) on random spherical sets with many exact
adjacencies (unit sphere, adjacency <x,y> = -1/2).  Usage: s120_test.py NSETS SEED"""
import sys, numpy as np
NS, seed = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed)
ang = np.radians([90, 210, 330]); C = np.c_[np.cos(ang), np.sin(ang), np.zeros(3), np.zeros(3)]   # p, q, r
def partner(k):   # random neighbour of contact k: W-part on the opposite side, Pi-part random direction
    i, j = [m for m in range(3) if m != k]; t = rng.uniform(0.001, 0.999) if rng.uniform() < 0.7 else rng.choice([rng.uniform(0, 0.05), rng.uniform(0.95, 1)])
    yw = (1 - t) * C[i] + t * C[j]; rad = np.sqrt(max(1 - yw @ yw, 0)); a = rng.uniform(0, 2 * np.pi)
    return yw + rad * np.array([0, 0, np.cos(a), np.sin(a)])
def mate(y):   # random z with <y, z> = -1/2 exactly
    u = rng.normal(size=4); u -= (u @ y) * y; u /= np.linalg.norm(u); return -0.5 * y + np.sqrt(0.75) * u
bad_total = 0; d3_fail = 0; sizes = []
for it in range(NS):
    X = [c for c in C]
    for _ in range(3000):
        r_ = rng.uniform()
        z = partner(rng.integers(3)) if r_ < 0.5 else (mate(X[rng.integers(len(X))]) if r_ < 0.9 else (lambda v: v / np.linalg.norm(v))(rng.normal(size=4)))
        if all(z @ x >= -0.5 - 1e-12 for x in X): X.append(z)
    X = np.array(X); n = len(X); sizes.append(n)
    G = X @ X.T; A = np.abs(G + 0.5) < 1e-9; np.fill_diagonal(A, False)
    pi = X[:, 2:]; pa = np.degrees(np.arctan2(pi[:, 1], pi[:, 0])) % 360
    gaps = []
    for k in range(3):
        Nk = [y for y in np.flatnonzero(A[k]) if y > 2]
        d = np.sort(pa[Nk]) if Nk else np.array([])
        g = 360.0 if len(d) == 0 else max(np.max(np.diff(np.r_[d, d[0] + 360])), 0)
        gaps.append((g, k, d))
    g, k, d = max(gaps, key=lambda z: z[0])
    if g <= 90: d3_fail += 1; continue
    # rotation: quarter Q1 = [alpha, alpha + 90) inside the largest gap of D_k
    if len(d) == 0: alpha = 0.0
    else:
        dd = np.r_[d, d[0] + 360]; i0 = int(np.argmax(np.diff(dd))); alpha = (dd[i0] + (dd[i0 + 1] - dd[i0] - 90) / 2) % 360
    quarter = (((pa - alpha) % 360) // 90).astype(int)   # 0..3; Q1 = quarter 0
    p_, q_, r_ = k, (k + 1) % 3, (k + 2) % 3
    col = quarter.copy(); col[p_] = 0; col[q_] = 2; col[r_] = 4
    for y in np.flatnonzero(A[q_]):
        if y > 2 and quarter[y] == 2: col[y] = 4
    for x in range(3, n):
        if np.linalg.norm(pi[x]) < 1e-12: col[x] = 0
    bad = int(sum(A[i, j] and col[i] == col[j] for i in range(n) for j in range(i + 1, n)))
    bad_total += bad
print('sets', NS, 'sizes', min(sizes), max(sizes), 'edges~', int(A.sum() / 2), 'D3 failures', d3_fail, 'monochromatic edges', bad_total)
