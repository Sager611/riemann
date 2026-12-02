#!/usr/bin/env python3
"""cex4: crux beta_5 maximiser (margin-aware adversary for open3b).
t(X) := min over 5-colourings of the max monochromatic distance = beta_5(X) (diam X = 1 because of the contacts).
Admissible X: contacts p, q, r (unit triangle, crux convention: 90/210/330 deg in (x1, x2)) in X, X in B(0, R), R^2 = 1/3,
all pairs <= 1.  Method (after Riemann/Deep/Gale/NOTE.md): critical squared threshold s* = largest s with G(>= s) not
5-colourable (SAT + binary search over sorted distances; contacts get colours 0, 1, 2), minimal UNSAT core (edge selectors,
deletion shortest-first), conservative SLP on the points (maximise s: core edges >= s, all pairs <= 1, ball, contacts fixed),
interior refinement (convex combinations: admissible exactly) then prune to core + contacts; accept improvements only.
Usage: crux_beta.py OUT SEED SECONDS [INIT.npy | rand:N]
Env CONTACTS=file.npy: other three-contact configurations (3 x 4 array, W-plane triangle centred at 0, acute, sides <= 1);
the ball radius is then |contact| (r = |contact|^2 < 1/3 allowed).
Writes OUT.jsonl (progress) and OUT_best.npy (best set, contacts first)."""
import os
import sys, json, time, numpy as np
from pysat.solvers import Cadical153
from scipy.optimize import linprog
OUT, SEED, SECS = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
INIT = sys.argv[4] if len(sys.argv) > 4 else 'rand:120'
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); K = 5; LOW = 0.55
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
if os.environ.get('CONTACTS'):
    CT = np.load(os.environ['CONTACTS']); R2 = float((CT[0] ** 2).sum()); R = np.sqrt(R2)
    assert np.allclose((CT * CT).sum(1), R2) and np.allclose(CT[:, 2:], 0) and np.allclose(CT.sum(0) @ np.zeros(4), 0)
T0 = time.time(); logf = open(OUT + '.jsonl', 'a')
def log(**kw): kw['sec'] = round(time.time() - T0, 1); logf.write(json.dumps(kw) + '\n'); logf.flush()
def d2mat(X): n2 = (X * X).sum(1); return np.maximum(n2[:, None] + n2[None] - 2 * X @ X.T, 0)
def admissible(X, tol=1e-12):
    return np.allclose(X[:3], CT) and (X * X).sum(1).max() <= R2 + tol and d2mat(X).max() <= 1 + tol
def rand_set(N):
    Y = [c for c in CT]
    while len(Y) < N:
        c = rng.normal(size=4); c *= R * rng.uniform() ** 0.25 / np.linalg.norm(c)
        if all(((c - y) ** 2).sum() <= 1 for y in Y): Y.append(c)
    return np.array(Y)
def critical(X, want_core=True):
    """largest s with G(>= s) not K-colourable; minimal core (edge list).  Returns (s, core) or (None, None)."""
    n = len(X); D = d2mat(X); iu = np.triu_indices(n, 1); dv = D[iu]
    sel = np.flatnonzero(dv >= LOW); order = sel[np.argsort(-dv[sel])]
    E = [(int(iu[0][k]), int(iu[1][k])) for k in order]; W = dv[order]
    S = Cadical153(); var = lambda v, c: v * K + c + 1; top = n * K
    for v in range(n): S.add_clause([var(v, c) for c in range(K)])
    for v in range(3):
        if D[0, 1] >= LOW and D[0, 2] >= LOW and D[1, 2] >= LOW: S.add_clause([var(v, v)])
    sl = []
    for (u, v) in E:
        top += 1; sl.append(top)
        for c in range(K): S.add_clause([-top, -var(u, c), -var(v, c)])
    if S.solve(assumptions=sl): S.delete(); return None, None
    lo, hi = 0, len(E)            # prefix hi UNSAT, prefix lo SAT
    while hi - lo > 1:
        m = (lo + hi) // 2
        if S.solve(assumptions=sl[:m]): lo = m
        else: hi = m
    while hi < len(E) and W[hi] == W[hi - 1]: hi += 1          # ties
    s = float(W[hi - 1])
    if not want_core: S.delete(); return s, None
    S.solve(assumptions=sl[:hi]); core = set(S.get_core() or sl[:hi])
    idx = {l: k for k, l in enumerate(sl)}
    cur = sorted(core, key=lambda l: W[idx[l]])                    # shortest first
    i = 0
    while i < len(cur):
        trial = cur[:i] + cur[i + 1:]
        if not S.solve(assumptions=trial):
            c2 = set(S.get_core() or trial); cur = [l for l in trial if l in c2]
        else: i += 1
    S.delete()
    return s, [E[idx[l]] for l in cur]
def slp(X, core, r):
    """one conservative LP step; returns new X and the guaranteed s (or None)."""
    n = len(X); mov = np.arange(3, n); m = len(mov); col = {v: k for k, v in enumerate(mov)}
    nv = 4 * m + 1; A, b = [], []
    def row(): return np.zeros(nv)
    for (i, j) in core:                                     # -(d2 + 2 p.(di - dj)) + s <= 0
        p = X[i] - X[j]; a = row(); a[-1] = 1
        if i in col: a[4 * col[i]:4 * col[i] + 4] -= 2 * p
        if j in col: a[4 * col[j]:4 * col[j] + 4] += 2 * p
        A.append(a); b.append(p @ p)
    D = d2mat(X); lim = (1 - 5 * r) ** 2
    ii, jj = np.nonzero(np.triu(D >= lim, 1))
    for i, j in zip(ii, jj):                                # d2 + 2 p.(di - dj) + 16 r^2 <= 1
        if i < 3 and j < 3: continue
        p = X[i] - X[j]; a = row()
        if i in col: a[4 * col[i]:4 * col[i] + 4] += 2 * p
        if j in col: a[4 * col[j]:4 * col[j] + 4] -= 2 * p
        A.append(a); b.append(1 - p @ p - 16 * r * r)
    nn = (X * X).sum(1)
    for v in mov:                                           # |x|^2 + 2 x.d + 4 r^2 <= 1/3
        if nn[v] >= (R - 3 * r) ** 2:
            a = row(); a[4 * col[v]:4 * col[v] + 4] = 2 * X[v]; A.append(a); b.append(R2 - nn[v] - 4 * r * r)
    c = np.zeros(nv); c[-1] = -1
    bounds = [(-r, r)] * (4 * m) + [(0, 1)]
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(b), bounds=bounds, method='highs')
    if res.status != 0: return None, None
    Xn = X.copy(); Xn[mov] += res.x[:-1].reshape(m, 4)
    return Xn, float(res.x[-1])
def polish(X, s, core, iters=40):
    r = 0.01
    for _ in range(iters):
        Xn, sl_ = slp(X, core, r)
        if Xn is None or not admissible(Xn) or sl_ <= s + 1e-12:
            r *= 0.3
            if r < 1e-7: break
            continue
        s2, core2 = critical(Xn)
        if s2 is None or s2 <= s + 1e-13: r *= 0.3; continue
        hit = np.abs(Xn - X).max() >= 0.99 * r
        X, s, core = Xn, s2, core2
        if hit: r = min(r * 2, 0.05)
    return X, s, core
def prune(X, core):
    keep = sorted(set(range(3)) | {v for e in core for v in e}); return X[keep], [(keep.index(i), keep.index(j)) for i, j in core]
def refine(X, k, rho):
    n = len(X); D = np.sqrt(d2mat(X)); add = []
    for _ in range(k):
        i = rng.integers(3, n) if n > 3 else 0
        nb = np.flatnonzero((D[i] < rho) & (np.arange(n) != i))
        if len(nb) == 0: continue
        if rng.uniform() < 0.6 or len(nb) < 2:
            j = rng.choice(nb); t = rng.uniform(0.3, 0.7); add.append(t * X[i] + (1 - t) * X[j])
        else:
            j, l = rng.choice(nb, 2, replace=False); w = rng.dirichlet([1, 1, 1]); add.append(w[0] * X[i] + w[1] * X[j] + w[2] * X[l])
    return np.vstack([X] + [np.array(add)]) if add else X
def grow(X, k):
    Y = [x for x in X]; tries = 0
    while k > 0 and tries < 20000:
        tries += 1; c = rng.normal(size=4); c *= R * rng.uniform() ** 0.25 / np.linalg.norm(c)
        if (((np.array(Y) - c) ** 2).sum(1) <= 1).all(): Y.append(c); k -= 1
    return np.array(Y)
X = np.load(INIT) if INIT.endswith('.npy') else rand_set(int(INIT.split(':')[1]))
assert admissible(X), 'initial set not admissible'
s, core = critical(X)
while s is None: X = grow(X, 40); s, core = critical(X)
X, core = prune(X, core); X, s, core = polish(X, s, core)
best = (s, X.copy()); log(it=0, move='init', N=len(X), t=s ** 0.5, core=len(core))
np.save(OUT + '_best.npy', best[1])
it = 0
while time.time() - T0 < SECS:
    it += 1; mv = rng.choice(['refine', 'refine', 'grow', 'jitter'])
    if mv == 'refine': Y = refine(best[1], int(rng.integers(40, 160)), float(rng.choice([0.03, 0.05, 0.08, 0.12])))
    elif mv == 'grow': Y = grow(best[1], int(rng.integers(5, 40)))
    else:
        Y = best[1].copy(); Y[3:] += rng.normal(scale=float(rng.choice([1e-3, 3e-3, 1e-2])), size=Y[3:].shape)
        nrm = np.sqrt((Y[3:] ** 2).sum(1)); Y[3:] *= np.minimum(1, (R - 1e-9) / nrm)[:, None]
        if not admissible(Y): continue
    s2, core2 = critical(Y)
    if s2 is None: continue
    Y, s2, core2 = polish(Y, s2, core2, iters=25)
    Yp, cp = prune(Y, core2); s3, core3 = critical(Yp)
    if s3 is not None and s3 >= s2 - 1e-13: Y, s2, core2 = Yp, s3, core3
    if s2 > best[0] + 1e-12:
        best = (s2, Y.copy()); np.save(OUT + '_best.npy', Y)
        log(it=it, move=str(mv), N=len(Y), t=s2 ** 0.5, core=len(core2))
log(it=it, move='end', N=len(best[1]), t=best[0] ** 0.5)
