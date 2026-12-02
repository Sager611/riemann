#!/usr/bin/env python3
"""atlas_cegar.py — CEGAR test of a FINITE FAN ATLAS rule (agent low5; NUMERICAL): the configuration fixes M central simplex fans
(diverse local optima for the outer body Omega5, contact-determined); the set-dependent rule uses whichever atlas fan splits K.
Attacker (as fan_cegar5): add admissible points (|z|^2 <= r - 1e-9, |z - x| <= 1 for all x in X) creating a long (>= T) same-cell
pair for the atlas fans still below T. BLOCKED when every atlas fan has a same-cell pair >= T on X: the atlas rule fails at T on the
admissible set X (exactifiable: finite check per fan). Usage: atlas_cegar.py CONF.json T M ROUNDS SEED OUT [EXTRA.npy]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
sys.path.insert(0, '.')
from fd import cells_diam2
from geom5 import fan_cells
J = json.load(open(sys.argv[1])); T, M, ROUNDS, seed, OUT = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
P = np.array(J['P'], float); r = float(J['r']); R2 = r - 1e-9
rng = np.random.default_rng(seed); T0 = time.time(); TLOW = 0.6
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def mat(p): A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
def cells(Y, p): return np.argmax((Y - p[6:10]) @ (V5 @ mat(p).T).T, 1)
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
def omega_val(p, strong=False):
    w, _, _ = cells_diam2(P, r, fan_cells(V5 @ mat(p).T, p[6:10]), None, nstart=(24 if strong else 4), iters=(30 if strong else 14), seed=3)
    return float(np.where(w < 0, 0, w).max())
# ---- atlas: M diverse good fans for Omega5 (both components of O(4) via a reflection of V5 is not available in this
# parametrisation: expm(skew) is SO(4); the reflected component is reached by p with a sign flip of V5 -> handled by FLIP)
cand = []
for _ in range(max(1500, 40 * M)):
    p = np.r_[rng.normal(size=6) * 2, np.zeros(4)]; cand.append((omega_val(p), p))
cand.sort(key=lambda t: t[0]); atlas = []
for v0, p0 in cand:
    if len(atlas) >= M: break
    if any(np.linalg.norm(mat(p0) - mat(q)) < 0.45 for _, q in atlas): continue
    res = minimize(omega_val, p0, method='Nelder-Mead', options={'maxfev': 400, 'initial_simplex': np.vstack([p0, p0 + 0.05 * np.eye(10)])})
    q = res.x if res.fun < v0 else p0
    if any(np.linalg.norm(mat(q) - mat(a)) < 0.3 for _, a in atlas): continue
    atlas.append((omega_val(q, strong=True), q))
atlas.sort(key=lambda t: t[0])
log = open(OUT + '.jsonl', 'a')
log.write(json.dumps({'atlas_omega_values': [round(v, 4) for v, _ in atlas], 'M': len(atlas), 'sec': round(time.time() - T0)}) + '\n'); log.flush()
X = P.copy()
if len(sys.argv) > 7: X = np.vstack([X, np.load(sys.argv[7])])
def values(X):
    D = np.sqrt(d2(X, X)); I, Jj = np.nonzero(np.triu(D >= TLOW, 1)); DP = D[I, Jj]; out = []
    for _, p in atlas:
        cl = cells(X, p); same = cl[I] == cl[Jj]; out.append((float(DP[same].max()) if same.any() else 0.0, p))
    out.sort(key=lambda t: t[0]); return out
def score(Z, X, elite, best):
    DZ = np.sqrt(d2(Z, X)); s = np.zeros(len(Z))
    for wv, p in elite:
        if wv >= T: continue
        clX = cells(X, p); clZ = cells(Z, p); wgt = 1.0 + 3.0 * (wv <= best + 1e-9)
        for k in range(5):
            I = np.flatnonzero(clX == k); Jz = np.flatnonzero(clZ == k)
            if len(I) and len(Jz): m = DZ[np.ix_(Jz, I)].max(1); s[Jz] += wgt * ((m >= T) + 0.01 * m)
    return s
def admissible_pts(Z, X): return Z[((Z * Z).sum(1) <= R2) & (d2(Z, X) <= 1 + 1e-12).all(1)]
res = 'ROUNDS'
for rnd in range(ROUNDS):
    vals = values(X); best = vals[0][0]
    log.write(json.dumps({'rnd': rnd, 'n': len(X), 'best_atlas_fan': round(best, 5), 'below_T': int(sum(v < T for v, _ in vals)), 'sec': round(time.time() - T0)}) + '\n'); log.flush()
    np.save(OUT + '_X.npy', X)
    if best >= T: res = 'BLOCKED'; break
    n = 4000; d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    rr = np.sqrt(R2) * np.where(rng.uniform(size=n) < 0.5, 1.0, rng.uniform(0, 1, n) ** 0.25); Z1 = d * rr[:, None]
    xi = rng.integers(len(X), size=n); u = rng.normal(size=(n, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    Z2 = X[xi] + u * rng.uniform(T, 1.0, size=(n, 1))
    Z3 = X[rng.integers(0, len(X), size=n // 2)] + rng.normal(scale=0.03, size=(n // 2, 4))
    Z = admissible_pts(np.vstack([Z1, Z2, Z3]), X)
    if len(Z) == 0: res = 'NO CANDIDATES'; break
    sc = score(Z, X, vals, best); k = int(np.argmax(sc)); z, sz = Z[k], sc[k]
    for step in (0.05, 0.02, 0.01, 0.005):
        for _ in range(40):
            z2 = admissible_pts((z + rng.normal(scale=step, size=4))[None], X)
            if len(z2):
                s2 = score(z2, X, vals, best)[0]
                if s2 > sz: z, sz = z2[0], s2
    X = np.vstack([X, z])
log.write(json.dumps({'end': res, 'n': len(X), 'best_atlas_fan': round(float(values(X)[0][0]), 5), 'T': T, 'M': len(atlas)}) + '\n')
