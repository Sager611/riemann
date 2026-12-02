"""jf_cegar.py - CEGAR adversary for the join rule JF (open3b).
JF(T, psi0): non-far points (join angle psi < psi0) are FIXED to the contact class of their W-sector (classes 0,1,2 = p,q,r);
far points take ANY of the 5 classes (SAT).  Colouring valid iff no pair at distance >= T in one class.
mode 'free': far points free;  mode 'sector': far points may use class 3 only if b-angle in [alpha, alpha+W4], class 4 only
in [alpha+W4, alpha+W4+W5] (alpha tried on a grid), contact classes always allowed.
Adversary: add admissible points (|z| <= R, |z - x| <= 1 for x in X, inside Omega_3) that kill the current colouring.
Usage: jf_cegar.py T psi0 MAXPTS SEED mode"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from pysat.solvers import Cadical153
T, psi0, MAXPTS, seed, mode = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(seed); CEN = np.array([90.0, 210.0, 330.0]); W4 = W5 = 90.0
def feat(Z):
    a = Z[:, :2]; b = Z[:, 2:]; na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
    psi = np.degrees(np.arctan2(nb, na)); om = np.degrees(np.arctan2(a[:, 1], a[:, 0])); be = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    ws = np.argmin(np.abs(((om[:, None] - CEN[None]) + 180) % 360 - 180), 1)
    return psi, ws, be
def allowed(X, alpha):
    psi, ws, be = feat(X); n = len(X); L = np.zeros((n, 5), bool)
    for i in range(n):
        if i < 3: L[i, i] = True; continue
        if psi[i] < psi0: L[i, ws[i]] = True
        else:
            L[i, :3] = True
            if mode == 'free': L[i, 3:] = True
            else:
                rel = (be[i] - alpha) % 360
                L[i, 3] = rel <= W4; L[i, 4] = (rel >= W4) and (rel <= W4 + W5)
    return L
def solve(X, alphas):
    D2 = c3b.dist2(X); E = np.argwhere(np.triu(D2 >= T * T - 1e-12, 1))
    for alpha in alphas:
        L = allowed(X, alpha); s = Cadical153(); v = lambda i, c: 5 * int(i) + c + 1
        for i in range(len(X)):
            s.add_clause([v(i, c) for c in range(5) if L[i, c]])
            for c in range(5):
                if not L[i, c]: s.add_clause([-v(i, c)])
        for i, j in E:
            for c in range(5): s.add_clause([-v(i, c), -v(j, c)])
        ok = s.solve()
        if ok:
            m = set(l for l in s.get_model() if l > 0); col = np.array([next(c for c in range(5) if v(i, c) in m) for i in range(len(X))])
            s.delete(); return alpha, col
        s.delete()
    return None, None
def cands(X, n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    r = c3b.R * np.where(rng.uniform(size=n) < 0.4, 1.0, rng.uniform(0, 1, n) ** 0.25)
    Z = d * r[:, None]
    m = n; xi = rng.integers(len(X), size=m); u = rng.normal(size=(m, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    Z = np.vstack([Z, X[xi] + u * rng.uniform(T, 1.0, size=(m, 1))])
    ok = (np.sum(Z * Z, 1) <= 1 / 3 + 1e-12) & np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)
    return Z[ok]
X = c3b.P.copy()
alphas = np.arange(0, 360, 15.0) if mode != 'free' else [0.0]
stall = 0
while len(X) < MAXPTS:
    alpha, col = solve(X, alphas)
    if col is None:
        print(f'UNSAT n={len(X)} at T={T}', flush=True); break
    Z = cands(X, 30000)
    if len(Z) == 0: print('no candidates'); break
    D = np.sqrt(c3b.dist2(Z, X)); Lz = allowed(np.vstack([c3b.P, Z]), alpha)[3:]
    blocked = np.zeros((len(Z), 5), bool)
    for c in range(5):
        I = np.flatnonzero(col == c)
        if len(I): blocked[:, c] = np.max(D[:, I], 1) >= T
    free = np.sum(Lz & ~blocked, 1)
    kill = np.flatnonzero(free == 0)
    if len(kill) == 0:
        stall += 1
        # add the most constrained candidate anyway (grow the set)
        k = int(np.argmin(free + 0.001 * rng.uniform(size=len(free))))
        if stall > 400: print(f'STALL n={len(X)} alpha={alpha}', flush=True); break
    else:
        stall = 0; k = int(kill[np.argmax(np.sum(D[kill] >= T, 1))])
    X = np.vstack([X, Z[k]])
    if len(X) % 25 == 0: print(f'n={len(X)} alpha={alpha} kills={len(kill)} stall={stall}', flush=True)
np.save(f'Borsuk/agents/open3b/out/jf_{mode}_{T}_{psi0:.0f}_s{seed}.npy', X)
print('final n', len(X), 'admissible', c3b.admissible(X, 1e-9))

