"""measure_adv.py - adversary against the MEASURE of good central simplex fans (apex 0, Haar rotation) at threshold T (open3b).
Objective: minimise P_good(X) = fraction of a fixed sample of NROT rotations whose fan has no same-cell pair at distance >= T.
Each step adds the admissible point blocking the most currently-good rotations; candidates are targeted: for a sampled good
rotation q and point x in X, z = point of x's q-cell at distance in [T, 1] from x (plus random admissible points).
Usage: measure_adv.py T NROT STEPS SEED [START.npy]"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
T, NROT, STEPS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, haar(NROT)).astype(np.float32)      # (NROT, 5, 4): Q_n v_k
def cells(Y): return np.argmax(np.einsum('pd,nkd->pnk', Y.astype(np.float32), DIRS), 2).astype(np.int8)   # (p, NROT)
X = np.load(sys.argv[5]) if len(sys.argv) > 5 else c3b.P.copy()
CX = cells(X)
def good_mask(X, CX):
    D2 = c3b.dist2(X); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1)); g = np.ones(NROT, bool)
    for s in range(0, len(I), 2000):
        g &= ~np.any(CX[I[s:s + 2000]] == CX[J[s:s + 2000]], 0)
    return g
good = good_mask(X, CX)
print(f'start n={len(X)} P_good={good.mean():.4f}', flush=True)
R = c3b.R
for step in range(STEPS):
    G = np.flatnonzero(good)
    if len(G) == 0: print('ALL sampled rotations blocked', flush=True); break
    cand = []
    # targeted candidates
    for _ in range(60):
        q = G[rng.integers(len(G))]; i = rng.integers(len(X)); x = X[i]; k = CX[i, q]
        u = rng.normal(size=(200, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
        Z = x + u * rng.uniform(T, 1.0, size=(200, 1))
        Z = Z[np.argmax(Z @ DIRS[q].T, 1) == k]
        cand.append(Z)
    d = rng.normal(size=(1500, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    cand.append(d * R * np.where(rng.uniform(size=1500) < 0.6, 1.0, rng.uniform(0.75, 1, 1500))[:, None])
    Z = np.vstack(cand)
    Z = Z[(np.sum(Z * Z, 1) <= 1 / 3 + 1e-12) & np.all(c3b.dist2(Z, c3b.P) <= 1 + 1e-12, 1)]
    Z = Z[np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)]
    if len(Z) == 0: print('no candidates', flush=True); continue
    if len(Z) > 2500: Z = Z[rng.choice(len(Z), 2500, replace=False)]
    CZ = cells(Z)[:, G]                                   # (m, |G|)
    far = c3b.dist2(Z, X) >= T * T - 1e-12                # (m, n)
    CXG = CX[:, G]
    gain = np.zeros(len(Z))
    for a in range(len(Z)):
        F = np.flatnonzero(far[a])
        if len(F): gain[a] = np.count_nonzero(np.any(CXG[F] == CZ[a][None, :], 0))
    b = int(np.argmax(gain))
    if gain[b] == 0:
        if step % 10 == 0: print(f'step {step} n={len(X)} no gain; P_good={good.mean():.4f}', flush=True)
        continue
    X = np.vstack([X, Z[b]]); CX = np.vstack([CX, cells(Z[b:b + 1])])
    good = good_mask(X, CX)
    if step % 10 == 0: print(f'step {step} n={len(X)} gain {int(gain[b])} P_good={good.mean():.4f}', flush=True)
np.save(f'Borsuk/agents/open3b/out/madv_{T}_s{seed}.npy', X)
print('final n', len(X), 'P_good(sample)', good.mean(), 'admissible', c3b.admissible(X, 1e-9), flush=True)

