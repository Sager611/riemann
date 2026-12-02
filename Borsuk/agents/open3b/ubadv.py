"""ubadv.py - adversary against the UNION-BOUND lemma UB (open3b): maximise E_Q[#cells of the central fan Q containing a pair of X at
distance >= T] (Haar Q).  UB says this expectation is < 1 for every admissible X (=> some fan is good: crux at r = 1/3 by a measure
argument).  Greedy targeted candidates (point placed in a not-yet-bad cell of a sampled rotation, at distance >= T from a point of
that cell).  Usage: ubadv.py T NROT STEPS SEED [START.npy]"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
T, NROT, STEPS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed); R = c3b.R; t0 = time.time()
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M_ = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M_); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, haar(NROT)).astype(np.float32); FRESH = np.einsum('kd,ned->nke', V5, haar(4000)).astype(np.float32)
def cells(Y, DS): return np.argmax(np.einsum('pd,nkd->pnk', Y.astype(np.float32), DS), 2).astype(np.int8)   # (p, n)
def badcells(X, DS):
    C = cells(X, DS); D2 = c3b.dist2(X); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1))
    bad = np.zeros((len(DS), 5), bool)
    for a, b in zip(I, J):
        same = C[a] == C[b]; idx = np.flatnonzero(same); bad[idx, C[a][idx]] = True
    return bad
X = np.load(sys.argv[5]) if len(sys.argv) > 5 else c3b.P.copy()
bad = badcells(X, DIRS); CX = cells(X, DIRS)
print(f'start n={len(X)} E[#bad cells]={bad.sum(1).mean():.4f}', flush=True)
for step in range(STEPS):
    cand = []
    for _ in range(80):
        q = rng.integers(NROT); free = np.flatnonzero(~bad[q])
        if len(free) == 0: continue
        k = free[rng.integers(len(free))]; inn = np.flatnonzero(CX[:, q] == k)
        if len(inn) == 0: continue
        Z = rng.normal(size=(600, 4)); Z /= np.linalg.norm(Z, axis=1, keepdims=True); Z *= rng.uniform(0.53, R, (600, 1))
        Z = Z[np.argmax(Z @ DIRS[q].T, 1) == k]
        if len(Z) == 0: continue
        Z = Z[np.any(c3b.dist2(Z, X[inn]) >= T * T - 1e-12, 1)]; cand.append(Z)
    if not cand: break
    Z = np.vstack(cand)
    Z = Z[(np.sum(Z * Z, 1) <= R * R) & np.all(c3b.dist2(Z, c3b.P) <= 1, 1)]
    Z = Z[np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)]
    if len(Z) == 0: continue
    if len(Z) > 1500: Z = Z[rng.choice(len(Z), 1500, replace=False)]
    CZ = cells(Z, DIRS); far = c3b.dist2(Z, X) >= T * T - 1e-12
    gain = np.zeros(len(Z))
    for a in range(len(Z)):
        F = np.flatnonzero(far[a])
        if len(F) == 0: continue
        hit = np.any(CX[F] == CZ[a][None, :], 0)                       # rotations where z shares a cell with a far point
        gain[a] = np.count_nonzero(hit & ~bad[np.arange(NROT), CZ[a]])
    b = int(np.argmax(gain))
    if gain[b] == 0: continue
    X = np.vstack([X, Z[b]]); CX = np.vstack([CX, CZ[b][None, :]]); bad = badcells(X, DIRS)
    if step % 20 == 0: print(f'step {step} n={len(X)} E[#bad cells]={bad.sum(1).mean():.4f} P_good={np.mean(bad.sum(1) == 0):.4f}  {time.time()-t0:.0f}s', flush=True)
bf = badcells(X, FRESH)
print(f'final n={len(X)} E[#bad cells] train {bad.sum(1).mean():.4f} fresh {bf.sum(1).mean():.4f}; P_good fresh {np.mean(bf.sum(1) == 0):.4f}; admissible {c3b.admissible(X, 1e-9)}', flush=True)
np.save(f'Borsuk/agents/open3b/out/ubadv_T{T}_s{seed}.npy', X)


