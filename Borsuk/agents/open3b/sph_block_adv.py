"""sph_block_adv.py - sanity check of cegar_sph UNSAT: greedy + local-search adversary trying to build a REAL spherical admissible
set blocking every fan of a saved family at threshold T (open3b).  Usage: sph_block_adv.py FANS.npy T STEPS SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
F = np.load(sys.argv[1]); T = float(sys.argv[2]); STEPS = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
thT = 2 * np.arcsin(T / (2 * c3b.R)); cT = np.cos(thT); Ph = c3b.P / c3b.R
X = Ph.copy()
def cells(Y): return np.argmax(np.einsum('pd,fkd->fpk', Y, F), 2)     # (nf, p)
def blocked(X):
    C = cells(X); G = X @ X.T; far = G <= cT + 1e-12; np.fill_diagonal(far, False)
    return np.array([np.any(far & (C[f][:, None] == C[f][None, :])) for f in range(len(F))])
bl = blocked(X)
for step in range(STEPS):
    if bl.all(): print('ALL FANS BLOCKED by a real spherical set of', len(X), 'points  => BUG in the certificate'); break
    Z = rng.normal(size=(20000, 4)); Z /= np.linalg.norm(Z, axis=1, keepdims=True)
    # targeted: partners of existing points at angle in [thT, 120]
    i = rng.integers(len(X), size=20000); u = rng.normal(size=(20000, 4)); u -= np.sum(u * X[i], 1)[:, None] * X[i]; u /= np.linalg.norm(u, axis=1, keepdims=True)
    th = rng.uniform(thT, np.radians(120), 20000); Z2 = np.cos(th)[:, None] * X[i] + np.sin(th)[:, None] * u
    Z = np.vstack([Z, Z2]); Z = Z[np.all(Z @ X.T >= -0.5 - 1e-12, 1)]
    if len(Z) == 0: continue
    CZ = cells(Z); CX = cells(X); far = (Z @ X.T) <= cT + 1e-12
    gain = np.zeros(len(Z))
    for f in np.flatnonzero(~bl):
        gain += np.any(far & (CZ[f][:, None] == CX[f][None, :]), 1)
    k = int(np.argmax(gain))
    if gain[k] > 0: X = np.vstack([X, Z[k]]); bl = blocked(X)
    if step % 20 == 0: print('step', step, 'n', len(X), 'blocked', int(bl.sum()), '/', len(F), flush=True)
print('final n', len(X), 'blocked', int(bl.sum()), '/', len(F), 'diam ok', bool(np.all(X @ X.T >= -0.5 - 1e-9)))

