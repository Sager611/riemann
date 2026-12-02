"""fan_adv2.py - stronger adversary for simplex fans (open3b): global fan search each round (random + Nelder-Mead from the best,
warm-started with the previous elite), candidates scored against the elite fans.  Usage: fan_adv2.py START.npy T ROUNDS SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from scipy.linalg import expm
start, T, ROUNDS, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def mat(p):
    A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
def cells(X, p): return np.argmax((X - p[6:10]) @ (V5 @ mat(p).T).T, 1)
def worst(X, D, p):
    cl = cells(X, p); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
X = np.load(start) if start != 'none' else c3b.P.copy()
elite = []
for rnd in range(ROUNDS):
    D = np.sqrt(c3b.dist2(X))
    cand = [np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.2] for _ in range(1500)] + [e for _, e in elite]
    vals = np.array([worst(X, D, p) for p in cand]); order = np.argsort(vals)
    pool = []
    for k in order[:8]:
        res = minimize(lambda p: worst(X, D, p), cand[k], method='Nelder-Mead', options={'maxiter': 1500})
        pool.append((res.fun, res.x) if res.fun < vals[k] else (vals[k], cand[k]))
    pool += [(vals[k], cand[k]) for k in order[8:40]]
    pool.sort(key=lambda t: t[0]); elite = pool[:30]
    best = elite[0][0]
    if rnd % 5 == 0: print(f'round {rnd} n={len(X)} best fan {best:.4f} elite<T {sum(1 for v, _ in elite if v < T)}', flush=True)
    if best >= T: print(f'BLOCKED n={len(X)} best {best:.4f}', flush=True); break
    n = 3000; d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    r = c3b.R * np.where(rng.uniform(size=n) < 0.5, 1.0, rng.uniform(0, 1, n) ** 0.25); Z = d * r[:, None]
    xi = rng.integers(len(X), size=n); u = rng.normal(size=(n, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    Z = np.vstack([Z, X[xi] + u * rng.uniform(T, 1.0, size=(n, 1))])
    Z = Z[(np.sum(Z * Z, 1) <= 1 / 3 + 1e-12) & np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)]
    if len(Z) == 0: print('no candidates'); break
    DZ = np.sqrt(c3b.dist2(Z, X)); score = np.zeros(len(Z))
    for wv, p in elite:
        if wv >= T: continue
        clX = cells(X, p); clZ = cells(Z, p); wgt = 1.0 + 3.0 * (wv == best)
        for k in range(5):
            I = np.flatnonzero(clX == k); J = np.flatnonzero(clZ == k)
            if len(I) and len(J): m = DZ[np.ix_(J, I)].max(1); score[J] += wgt * ((m >= T) + 0.01 * m)
    X = np.vstack([X, Z[int(np.argmax(score))]])
np.save(f'Borsuk/agents/open3b/out/fanadv2_{T}_s{seed}.npy', X)
print('final n', len(X), 'best fan', elite[0][0], 'admissible', c3b.admissible(X, 1e-9))

