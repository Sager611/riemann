import sys, numpy as np, itertools
sys.path.insert(0, 'Borsuk/agents/crux'); sys.path.insert(0, 'Borsuk/agents/open3')
from xcex import build
from crux_geo import graph, tri2_ok
n, th1, th1p, th2, th2p, rho1, ratio = 16, 12, 12, 25, 25, 10, 1.10
X, meta = build(n, th1, th1p, th2, th2p, rho1, ratio)
D2 = np.sum((X[:, None] - X[None]) ** 2, 2); np.fill_diagonal(D2, 0)
E = np.abs(D2 - 1) < 1e-9
ne = D2[~E & ~np.eye(len(X), dtype=bool)]
print('largest non-edge d^2:', ne.max(), ' gap to 1:', 1 - ne.max())
print('edge d^2 range:', D2[E].min() - 1, D2[E].max() - 1)
# ball margin of non-contact points
nrm = np.sum(X ** 2, 1); print('min depth delta (non-contacts):', (1/3 - nrm[3:]).min())
# colour with simple DSatur
A = E.copy(); N = len(X)
col = -np.ones(N, int)
deg = A.sum(1)
for _ in range(N):
    unc = np.flatnonzero(col < 0)
    sat = [len(set(col[A[v]]) - {-1}) for v in unc]
    v = unc[np.lexsort((-deg[unc], -np.array(sat)))[0]]
    used = set(col[A[v]]) - {-1}
    c = min(set(range(10)) - used); col[v] = c
print('DSatur colours:', col.max() + 1)
print('monochromatic edges:', int(np.sum(A & (col[:, None] == col[None]))) // 2)
