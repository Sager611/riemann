import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import nrm
from edgeplane import frame
X = nrm(np.load(sys.argv[1])); G = X @ X.T; np.set_printoptions(precision=4, suppress=True, linewidth=150)
np.fill_diagonal(G, 2); t = G.min(); print('n', len(X), 'theta', np.degrees(np.arccos(t)))
np.fill_diagonal(G, 1); print(G)
E = [(i, j) for i, j in zip(*np.nonzero(np.triu(G <= t + 1e-7, 1)))]
i, j = E[0]; e1, e2 = frame(X[i], X[j]); pi = np.stack([X @ e1, X @ e2], 1)
print('edge', i, j, 'pi norms', np.linalg.norm(pi, axis=1))
