"""fan_adv.py - adversary for simplex fans (apex c, rotation Q) at the crux (open3b).
Game: X admissible.  Pool of fans; each round (1) locally optimise the best fans on X (Nelder-Mead), (2) if the best fan has
worst monochromatic distance >= T: BLOCKED (numerical), stop; (3) else add an admissible point z maximising the number of
pool fans pushed to >= T (tie: sum of worst distances).  Usage: fan_adv.py T NPOOL ROUNDS SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from scipy.linalg import expm
T, NPOOL, ROUNDS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
E = np.eye(5) - 0.2; U, S, Vt = np.linalg.svd(E); V5 = U[:, :4] * S[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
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
def cands(X, n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    r = c3b.R * np.where(rng.uniform(size=n) < 0.4, 1.0, rng.uniform(0, 1, n) ** 0.25)
    Z = d * r[:, None]; xi = rng.integers(len(X), size=n); u = rng.normal(size=(n, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    Z = np.vstack([Z, X[xi] + u * rng.uniform(T, 1.0, size=(n, 1))])
    ok = (np.sum(Z * Z, 1) <= 1 / 3 + 1e-12) & np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)
    return Z[ok]
X = c3b.P.copy()
pool = [np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.15] for _ in range(NPOOL)]
for rnd in range(ROUNDS):
    D = np.sqrt(c3b.dist2(X))
    vals = np.array([worst(X, D, p) for p in pool])
    order = np.argsort(vals)
    for k in order[:6]:
        res = minimize(lambda p: worst(X, D, p), pool[k], method='Nelder-Mead', options={'maxiter': 800})
        if res.fun < vals[k]: pool[k] = res.x; vals[k] = res.fun
    best = vals.min()
    if rnd % 5 == 0: print(f'round {rnd} n={len(X)} best fan {best:.4f} good fans {int(np.sum(vals < T))}/{len(pool)}', flush=True)
    if best >= T:
        print(f'BLOCKED (numerical) at round {rnd}, n={len(X)}, best fan {best:.4f}', flush=True); break
    good = [pool[k] for k in np.flatnonzero(vals < T)]
    Z = cands(X, 4000)
    if len(Z) == 0: print('no candidates'); break
    DZ = np.sqrt(c3b.dist2(Z, X))
    score = np.zeros(len(Z))
    for p in good[:200]:
        clX = cells(X, p); clZ = cells(Z, p)
        for k in range(5):
            I = np.flatnonzero(clX == k); J = np.flatnonzero(clZ == k)
            if len(I) and len(J):
                m = DZ[np.ix_(J, I)].max(1); score[J] += (m >= T) + 0.001 * m
    X = np.vstack([X, Z[int(np.argmax(score))]])
np.save(f'Borsuk/agents/open3b/out/fanadv_{T}_s{seed}.npy', X)
D = np.sqrt(c3b.dist2(X)); vals = np.array([worst(X, D, p) for p in pool])
print('final n', len(X), 'best fan', vals.min(), 'admissible', c3b.admissible(X, 1e-9))

