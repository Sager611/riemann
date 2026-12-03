"""anacex.py (agent sep4): analyse a PLE4 / SEP4 counterexample saved by sep4_cegar.py (OUT_cex.npy = U[X], contacts first).
Prints per point: t (along N), |x|^2, slab/cap, cell, SEP4 list, PLE4 list (frozen slab), far neighbours; checks SEP4-1 and
unrestricted 5-colourability at T, and PLE4 cap structure (dead points, components).  numerical (float)."""
import sys, json, itertools
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import sep4lib as S
X = np.load(sys.argv[1]); T = float(sys.argv[2]); beta = float(sys.argv[3]); m = 4
P = X[:4]; r = float((P[0] ** 2).sum()); N = np.linalg.svd(P)[2][3]
n = len(X); D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(2), 0)); far = D >= T - 1e-12; np.fill_diagonal(far, False)
print('n', n, 'r', r, 'diam', D.max(), 'beta', beta, 'max|x|^2 - r (non-contacts)', ((X[4:] ** 2).sum(1) - r).max())
t = X @ N; cell = np.argmax(X @ P.T, 1)
Ls, _, _ = S.sep4_lists(X, m, T, 0.0)
slab = [u for u in range(m, n) if abs(t[u]) <= beta]; cap = [u for u in range(m, n) if abs(t[u]) > beta]
Lp = {}
for u in cap:
    Lp[u] = [c for c in range(5) if not any(far[u, z] and cell[z] == c for z in list(range(m)) + slab)]
for u in range(m, n):
    kind = 'slab' if u in slab else ('cap+' if t[u] > 0 else 'cap-')
    print(u, kind, 't %.4f' % t[u], '|x|^2 %.4f' % (X[u] @ X[u]), 'cell', cell[u], 'SEP4 list', Ls[u], 'PLE4 list', Lp.get(u, [int(cell[u])]), 'far:', [int(v) for v in np.nonzero(far[u])[0]])
I, J = np.nonzero(np.triu(far, 1))
E = [(int(a), int(b)) for a, b in zip(I, J) if a >= m and b >= m]
print('SEP4-1 colourable:', S.list_colour(list(range(m, n)), E, Ls) is not None)
Lall = [list(range(5)) for _ in range(n)]; Eall = [(int(a), int(b)) for a, b in zip(I, J)]
print('5-colourable (unrestricted):', S.list_colour(list(range(n)), Eall, Lall) is not None)
Lple = [Lp.get(u, [int(cell[u])]) for u in range(n)]
print('PLE4 colourable:', S.list_colour(list(range(m, n)), E, Lple) is not None)
slab_bad = [(a, b) for a, b in E if a in slab and b in slab and cell[a] == cell[b]]
print('slab same-cell far pairs (C1 violations):', slab_bad)
dead = [u for u in cap if Lp[u] == [4] or not Lp[u]]
print('dead cap points (list subset of {4}):', dead, ' cap-cap edges:', [(a, b) for a, b in E if a in cap and b in cap])
