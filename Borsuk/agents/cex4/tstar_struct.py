import numpy as np, sys
from pysat.solvers import Cadical153
X = np.load(sys.argv[1]); n = len(X)
n2 = (X*X).sum(1); D = np.sqrt(np.maximum(n2[:,None]+n2[None]-2*X@X.T, 0))
iu = np.triu_indices(n, 1); dv = np.sort(D[iu])[::-1]
def colour(t):
    S = Cadical153(); var = lambda v, c: int(v)*5+int(c)+1
    for v in range(n): S.add_clause([var(v,c) for c in range(5)])
    for v in range(3): S.add_clause([var(v, v)])
    for i, j in zip(*iu):
        if D[i,j] >= t:
            for c in range(5): S.add_clause([-var(i,c), -var(j,c)])
    if not S.solve(): return None
    m = S.get_model(); return np.array([next(c for c in range(5) if m[v*5+c] > 0) for v in range(n)])
# critical t
lo, hi = 0.85, 1.0
for _ in range(40):
    mid = (lo+hi)/2
    if colour(mid) is None: lo = mid
    else: hi = mid
print('critical t ~', lo)
col = colour(hi + 1e-12)
R = np.sqrt(1/3)
dc = D[:3].T   # distances to contacts
for c in range(5):
    idx = np.flatnonzero(col == c)
    sub = D[np.ix_(idx, idx)]
    print('class', c, 'size', len(idx), 'diam %.4f' % sub.max())
    for i in idx:
        w = X[i,:2]; b = X[i,2:]
        print('   %2d  W(r=%.3f, %5.1f)  b(r=%.3f, %5.1f)  |x|^2-1/3=%+.4f  d(p,q,r)=(%.3f %.3f %.3f)' % (i, np.linalg.norm(w), np.degrees(np.arctan2(w[1],w[0]))%360, np.linalg.norm(b), np.degrees(np.arctan2(b[1],b[0]))%360, n2[i]-1/3, *dc[i]))
