"""ffam_adv.py - adversary against a FIXED finite family of central simplex fans (N random rotations) at threshold T (open3b).
Greedy: add admissible z maximising the number of newly blocked fans.  Usage: ffam_adv.py N T NADD SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.linalg import expm
N, T, NADD, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def mat(p):
    A = np.zeros((4, 4)); A[iu] = p; A = A - A.T; return expm(A)
# random rotations (Haar-ish via QR)
Qs = []
for _ in range(N):
    M = rng.normal(size=(4, 4)); Qm, Rm = np.linalg.qr(M); Qm = Qm @ np.diag(np.sign(np.diag(Rm)));
    if np.linalg.det(Qm) < 0: Qm[:, 0] *= -1
    Qs.append(Qm)
DIRS = np.stack([V5 @ Q.T for Q in Qs])        # (N, 5, 4)
X = c3b.P.copy()
def cellsX(Y): return np.argmax(np.einsum('nd,fkd->fnk', Y, DIRS), 2)   # (N, n)
blocked = np.zeros(N, bool)
for step in range(NADD):
    CX = cellsX(X)
    n = 4000; d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    r = c3b.R * np.where(rng.uniform(size=n) < 0.5, 1.0, rng.uniform(0, 1, n) ** 0.25); Z = d * r[:, None]
    xi = rng.integers(len(X), size=n); u = rng.normal(size=(n, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    Z = np.vstack([Z, X[xi] + u * rng.uniform(T, 1.0, size=(n, 1))])
    Z = Z[(np.sum(Z * Z, 1) <= 1 / 3 + 1e-12) & np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)]
    if len(Z) == 0: print('no candidates'); break
    CZ = cellsX(Z); far = np.sqrt(c3b.dist2(Z, X)) >= T        # (m, n)
    # newly blocked: fan f unblocked and exists x in X with same cell as z and far
    gain = np.zeros(len(Z))
    for f in np.flatnonzero(~blocked):
        same = CZ[f][:, None] == CX[f][None, :]
        gain += np.any(same & far, 1)
    k = int(np.argmax(gain)); X = np.vstack([X, Z[k]])
    # recompute blocked exactly
    CX = cellsX(X); D = np.sqrt(c3b.dist2(X)) >= T
    for f in np.flatnonzero(~blocked):
        same = CX[f][:, None] == CX[f][None, :]
        if np.any(same & D): blocked[f] = True
    if step % 10 == 0: print(f'step {step} n={len(X)} blocked {blocked.sum()}/{N} gain {gain[k]:.0f}', flush=True)
    if blocked.all(): print(f'ALL BLOCKED at n={len(X)}', flush=True); break
np.save(f'Borsuk/agents/open3b/out/ffam_{N}_{T}_s{seed}.npy', X)
print('final', len(X), 'blocked', blocked.sum(), '/', N)

