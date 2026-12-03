import numpy as np, sys, json, subprocess
sys.path.insert(0, '.')
from kkm_block import load, frame, solve
P, r = load(sys.argv[1]); kind = sys.argv[2]; V = frame(P, kind)
tau, b, X = solve(P, r, V, np.random.default_rng(1), 16)
print('tau', tau, 'b', np.round(b, 5))
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2))
print('|x|^2 - r: max', ((X ** 2).sum(1) - r).max(), ' min', ((X ** 2).sum(1) - r).min())
print('max |x - p_a|^2 - 1:', (((X[:, None] - P[None]) ** 2).sum(2) - 1).max())
print('max pairwise dist', D.max(), ' pair dists', [round(D[k, k + 5], 6) for k in range(5)])
S = X @ V.T + b
for k in range(10):
    s = k % 5; print('pt', k, 'cell', s, 'score gap (own - max other)', round(S[k, s] - np.max(np.delete(S[k], s)), 7), '|x|^2', round(X[k] @ X[k], 5), 'd to contacts', np.round(np.sqrt(((X[k] - P) ** 2).sum(1)), 4))
print('min distinct-point distance', np.min(D[np.triu_indices(10, 1)]))
np.save('tmp/kkm_sol.npy', np.vstack([X, b[None, :4] * 0]))
