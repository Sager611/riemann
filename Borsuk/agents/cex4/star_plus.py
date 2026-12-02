#!/usr/bin/env python3
"""cex4: does adding interior points to the contact star raise E_1 above E_1(X_0) = q*(120) + s*(120) ≈ 0.4037?
X' = X_0 ∪ Y, Y = {y = a(s) p^ + s w^ : 0 < s <= SMAX, w^ ⊥ p^ unit}, a(s) solving a^2 + s^2 + a/sqrt3 + s = 2/3 — the boundary of the
region of points within distance 1 of all of X_0 (= {p} ∪ Sigma_p); each y has the unique partner x(y) = R(-p^/2 - (sqrt3/2) w^) ∈ Sigma_p
at distance exactly 1.  Y lies in that region, near p (|y - y'| small), so X' is admissible (diam 1, circumradius R, contacts kept).
Per Haar fan: bad cells = cell of p^ if it reaches 120° from p^ (exact NNLS-type test), cell of -p^ if it holds an antipodal pair of
Sigma_p (exact slab test), plus cells holding a sampled pair (y, x(y)).  Usage: star_plus.py NFAN NPAIR SMAX SEED"""
import sys, itertools, numpy as np
NF, NPR, SMAX, SEED = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(SEED)
R = 1 / np.sqrt(3); s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))])
p = np.array([0, 1.0, 0, 0])
W = rng.normal(size=(NPR, 4)); W -= (W @ p)[:, None] * p; W /= np.linalg.norm(W, axis=1, keepdims=True)
s = SMAX * np.sqrt(rng.uniform(size=NPR))           # area-ish weighting
a = (-1 / np.sqrt(3) + np.sqrt(1 / 3 - 4 * (s * s + s - 2 / 3))) / 2
Y = a[:, None] * p + s[:, None] * W; Xp = R * (-0.5 * p - np.sqrt(3) / 2 * W)
dd = np.linalg.norm(Y - Xp, axis=1); print('pair lengths', dd.min(), dd.max(), ' |y| range', np.linalg.norm(Y, axis=1).min(), np.linalg.norm(Y, axis=1).max())
SUBS = [S for k in range(1, 5) for S in itertools.combinations(range(4), k)]
def proj_norm(G, a_):
    best = 0.0
    for S in SUBS:
        GS = G[list(S)]; al = np.linalg.solve(GS @ GS.T, GS @ a_)
        if (al < -1e-12).any(): continue
        pr = al @ GS; res = a_ - pr; oth = [j for j in range(4) if j not in S]
        if oth and (G[oth] @ res > 1e-12).any(): continue
        best = max(best, np.linalg.norm(pr))
    return best
TRI = list(itertools.combinations(range(4), 3)); SG = list(itertools.product((1, -1), repeat=3))
def slab_max(Wr, c):
    t = Wr @ c; best = 0.0
    for tri in TRI:
        d = [j for j in range(4) if j not in tri][0]; M = np.vstack([Wr[list(tri)], c[None]])
        for sg in SG:
            try: e = np.linalg.solve(M, np.r_[np.array(sg) * t[list(tri)], 0])
            except np.linalg.LinAlgError: continue
            if abs(e @ Wr[d]) <= t[d] * (1 + 1e-9) + 1e-12: best = max(best, np.linalg.norm(e))
    return best
E0 = E1 = 0; gainA = 0
for f in range(NF):
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); Q = Qh * np.sign(np.diag(Rh)); U = V5 @ Q.T
    kp = int(np.argmax(U @ p)); kc = int(np.argmax(U @ -p)); bad = set()
    if proj_norm(-np.delete(U, kp, 0), -p) >= 0.5: bad.add(kp)
    Wr = U[kc] - np.delete(U, kc, 0)
    if slab_max(Wr, -p) >= np.sqrt(3): bad.add(kc)
    E0 += len(bad)
    cy = np.argmax(Y @ U.T, 1); cx = np.argmax(Xp @ U.T, 1); new = set(cy[cy == cx].tolist()) - bad
    E1 += len(bad) + len(new)
print('NF %d  NPAIR %d  SMAX %.3f   E_1(X_0) = %.4f +- %.4f   E_1(X_0 ∪ Y) = %.4f   gain %.4f +- %.4f' % (NF, NPR, SMAX, E0 / NF, np.sqrt(E0 / NF / NF), E1 / NF, (E1 - E0) / NF, np.sqrt(max(E1 - E0, 1) / NF / NF)))
