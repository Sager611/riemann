#!/usr/bin/env python3
"""cex4: CEGAR adversary for open3b's Lemma CF (simplex fans; cells argmax <x - c, Q v_i>).  Defender: global fan search
(random fans + Nelder-Mead from the best, warm-started with the elite).  Attacker: add the admissible point that creates a
long (>= T) same-cell pair for the most elite fans (candidates: ball/sphere samples, shells of radius [T, 1] around points,
perturbations), refined by hill climbing.  Stops with BLOCKED when the best fan found is >= T.
Usage: fan_cegar.py START.npy T ROUNDS SEED OUT"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
start, T, ROUNDS, seed, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(seed); R2 = 1 / 3; T0 = time.time()
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])   # closed-form regular simplex (machine independent)
iu = np.triu_indices(4, 1)
def mat(p): A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
def cells(Y, p): return np.argmax((Y - p[6:10]) @ (V5 @ mat(p).T).T, 1)
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
def worst(X, D, p):
    cl = cells(X, p); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
def defend(X, elite, nr, nnm):
    D = np.sqrt(d2(X, X))
    cand = [np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.15] for _ in range(nr)] + [e for _, e in elite]
    vals = np.array([worst(X, D, p) for p in cand]); order = np.argsort(vals); pool = []
    for k in order[:nnm]:
        res = minimize(lambda p: worst(X, D, p), cand[k], method='Nelder-Mead', options={'maxiter': 1500})
        pool.append((res.fun, res.x) if res.fun < vals[k] else (vals[k], cand[k]))
    pool += [(vals[k], cand[k]) for k in order[nnm:nnm + 40]]
    pool.sort(key=lambda t: t[0]); return pool[:30]
def score(Z, X, elite, best):
    DZ = np.sqrt(d2(Z, X)); s = np.zeros(len(Z))
    for wv, p in elite:
        if wv >= T: continue
        clX = cells(X, p); clZ = cells(Z, p); wgt = 1.0 + 3.0 * (wv <= best + 1e-9)
        for k in range(5):
            I = np.flatnonzero(clX == k); J = np.flatnonzero(clZ == k)
            if len(I) and len(J): m = DZ[np.ix_(J, I)].max(1); s[J] += wgt * ((m >= T) + 0.01 * m)
    return s
def admissible_pts(Z, X): return Z[((Z * Z).sum(1) <= R2 + 1e-12) & (d2(Z, X) <= 1 + 1e-12).all(1)]
X = np.load(start); elite = []; log = open(OUT + '.jsonl', 'a')
for rnd in range(ROUNDS):
    elite = defend(X, elite, 3000, 12); best = elite[0][0]
    log.write(json.dumps({'rnd': rnd, 'n': len(X), 'best_fan': round(float(best), 5), 'elite_below_T': int(sum(v < T for v, _ in elite)), 'sec': round(time.time() - T0)}) + '\n'); log.flush()
    np.save(OUT + '_X.npy', X)
    if best >= T:
        elite = defend(X, elite, 30000, 60); best = elite[0][0]
        log.write(json.dumps({'confirm': True, 'n': len(X), 'best_fan': round(float(best), 5)}) + '\n'); log.flush()
        if best >= T: log.write(json.dumps({'BLOCKED': True, 'n': len(X), 'best_fan': float(best)}) + '\n'); break
    n = 4000; d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    r = np.sqrt(R2) * np.where(rng.uniform(size=n) < 0.5, 1.0, rng.uniform(0, 1, n) ** 0.25); Z1 = d * r[:, None]
    xi = rng.integers(len(X), size=n); u = rng.normal(size=(n, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    Z2 = X[xi] + u * rng.uniform(T, 1.0, size=(n, 1))
    Z3 = X[rng.integers(3, len(X), size=n // 2)] + rng.normal(scale=0.03, size=(n // 2, 4))
    Z = admissible_pts(np.vstack([Z1, Z2, Z3]), X)
    if len(Z) == 0: log.write(json.dumps({'stop': 'no admissible candidates', 'n': len(X)}) + '\n'); break
    sc = score(Z, X, elite, best); k = int(np.argmax(sc)); z, sz = Z[k], sc[k]
    for step in (0.05, 0.02, 0.01, 0.005):
        for _ in range(40):
            z2 = admissible_pts((z + rng.normal(scale=step, size=4))[None], X)
            if len(z2):
                s2 = score(z2, X, elite, best)[0]
                if s2 > sz: z, sz = z2[0], s2
    X = np.vstack([X, z])
log.write(json.dumps({'end': True, 'n': len(X), 'best_fan': round(float(elite[0][0]), 5)}) + '\n')
