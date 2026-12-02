#!/usr/bin/env python3
"""cex4: symmetric TRI2 adversary.  Seeds = neighbours of contact 0 given as (t, d, phi) (crux nbr parametrisation, contacts at
90/210/330 deg in the x1x2-plane); the set X = contacts + C3 (contact rotation, b fixed) x C_n (b rotation by 360/n) orbit of the
seeds (+ optional b-reflection).  Checks: diameter (max distance), edges, and crux's TRI2 (all labellings, rotations, quarter
pairs) via tri2_choice.  Usage: sym_tri2.py SEEDS_JSON n [reflect]"""
import sys, json, itertools, numpy as np
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
def coords(k, t, d, ph):
    i, j = [m for m in range(3) if m != k]
    mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
    bb = np.sqrt(max(nu2, 0) / 2); return np.r_[mu @ P2, bb * np.cos(ph), bb * np.sin(ph)]
def build(seeds, n, reflect):
    pts = [P]
    for (t, d, ph) in seeds:
        for c in range(3):                       # C3 image of (0, t, d, phi): (1, 1 - t, d, phi), (2, t, d, phi)
            tc = 1 - t if c == 1 else t
            for m in range(n):
                for sg in ((1, -1) if reflect else (1,)):
                    pts.append(coords(c, tc, d, sg * ph + 2 * np.pi * m / n)[None])
    X = np.vstack(pts); return X
def adj(X, tol=1e-9):
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); A = np.abs(D2 - 1) < tol; np.fill_diagonal(A, False); return A, D2
def tri2_choice(X, A):
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); pa = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360; n = len(X)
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
                if not np.any(A & (col[:, None] == col[None])): return p_, q_, al, jq
    return None
if __name__ == '__main__':
    seeds = json.load(open(sys.argv[1])) if not sys.argv[1].startswith('[') else json.loads(sys.argv[1])
    n = int(sys.argv[2]); reflect = len(sys.argv) > 3 and sys.argv[3] == 'reflect'
    X = build(seeds, n, reflect); A, D2 = adj(X)
    print(json.dumps({'N': len(X), 'maxdist': round(float(np.sqrt(D2.max())), 9), 'edges': int(A.sum() // 2), 'tri2_choice': tri2_choice(X, A)}))
