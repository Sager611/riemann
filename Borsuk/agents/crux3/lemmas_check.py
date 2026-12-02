#!/usr/bin/env python3
"""lemmas_check.py (agent crux3): numerical sanity checks of lemmas.md L1, L2 (identity, F formula, equality cases)."""
import numpy as np
rng = np.random.default_rng(7)
E5 = np.eye(5) - 1 / 5; U_, s_, _ = np.linalg.svd(E5); U = U_[:, :4] * s_[:4]; U /= np.linalg.norm(U, axis=1)[:, None]
G = U @ U.T; assert np.allclose(np.diag(G), 1) and np.allclose(G[~np.eye(5, dtype=bool)], -0.25)
assert np.allclose(U.T @ U, 1.25 * np.eye(4))                       # frame identity
def incone(z, i=0): return np.all(U[i] @ z >= U @ z - 1e-12)
worst = 1e9; n = 0
for _ in range(200000):
    x, y = rng.normal(size=4), rng.normal(size=4)
    if not (incone(x) and incone(y)): continue
    n += 1
    lhs = 5 / 3 * (x @ x + y @ y) - np.sum((x - y) ** 2)
    al = U[0] @ x - U[1:] @ x; be = U[0] @ y - U[1:] @ y; A, B = al.sum(), be.sum()
    F = np.sum((al + be) ** 2) - (A + B) ** 2 / 5 + al @ be - A * B / 5
    assert abs(lhs - 8 / 15 * F) < 1e-9 * (1 + abs(lhs))
    s5 = 5 * np.sum((x + y) ** 2) - np.sum((x - y) ** 2); assert abs(s5 - 6 * lhs) < 1e-9 * (1 + abs(s5))
    worst = min(worst, lhs / (x @ x + y @ y))
d = lambda j, k: -(U[j] + U[k]) / np.linalg.norm(U[j] + U[k])
for (j, k, l, m) in [(1, 2, 3, 4), (1, 3, 2, 4), (1, 4, 2, 3)]:
    x, y = d(j, k), d(l, m)
    assert incone(x) and incone(y)
    assert abs(np.sum((x - y) ** 2) - 10 / 3) < 1e-12 and abs(x @ y + 2 / 3) < 1e-12
print('L2 identity and F formula: OK on', n, 'random cone pairs; min (lhs/(|x|^2+|y|^2)) =', round(worst, 6))
print('Petersen pairs: |x-y|^2 = 10/3, <x,y> = -2/3 in cone 1: OK')
# L1: random diameter-1 configurations: check |m - m'|^2 <= (1 - |<v,v'>|)/2 on unit pairs of random sets is vacuous; check
# the algebraic core: |d|^2 <= <d, v' - v> whenever |x'-y| <= 1, |x-y'| <= 1, |v| = |v'| = 1.
bad = 0
for _ in range(200000):
    v = rng.normal(size=4); v /= np.linalg.norm(v); vp = rng.normal(size=4); vp /= np.linalg.norm(vp)
    dd = rng.normal(size=4) * rng.uniform(0, 1.5)
    if np.sum((dd + v) ** 2) <= 1 and np.sum((-dd + vp) ** 2) <= 1:
        if dd @ dd > dd @ (vp - v) + 1e-12: bad += 1
print('L1 core inequality violations:', bad)
