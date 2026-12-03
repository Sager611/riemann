"""hullcover.py (agent t4dep): NUMERICAL pilot -- do the convex hulls of the colour classes of a sampled colouring cover the outer body?
Usage: hullcover.py INST.json COL.npy [c3]   (c3: expand by the C3 rotations as crux3/col_c3.py)"""
import sys, json, numpy as np
from scipy.spatial import ConvexHull
inst = json.load(open(sys.argv[1])); A = np.load(sys.argv[2]); X0, c0 = A[:, :4], A[:, 4].astype(int)
P = np.array(inst['centers']); r = inst['r']; R = np.sqrt(r)
if len(sys.argv) > 3 and sys.argv[3] == 'c3':
    Qm = P[:, :3].T; perms = [(0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2)]; Xs, cs = [], []
    for pi in perms:
        Am = Qm[:, list(pi)] @ np.linalg.pinv(Qm); g = np.eye(4); g[:3, :3] = Am; sig = [0] + [1 + pi[i] for i in range(4)]
        Xs.append(X0 @ g.T); cs.append(np.array([sig[c] for c in c0]))
    X = np.vstack(Xs); c = np.concatenate(cs)
else: X, c = X0, c0
print('points', len(X), 'r', r)
hulls = []
for k in range(5):
    Z = X[c == k]; H = ConvexHull(Z); V = Z[H.vertices]
    d = 0.0
    for i0 in range(0, len(V), 500):
        W = V[i0:i0 + 500]; d = max(d, np.sqrt(max(((W[:, None, :] - V[None]) ** 2).sum(2).max(), 0)))
    nf = len(H.equations); hulls.append(np.ascontiguousarray(H.equations)); del H; print('class', k, 'n', len(Z), 'hull vertices', len(V), 'facets', nf, 'diam %.4f' % d, flush=True)
rng = np.random.default_rng(0)
def in_omega(Y):
    ok = np.sum(Y ** 2, 1) <= r
    for p in P: ok &= np.sum((Y - p) ** 2, 1) <= 1
    return ok & (Y[:, 3] <= 0.5)
def covered(Y, tol=0.0):
    cov = np.zeros(len(Y), bool)
    for i0 in range(0, len(Y), 100):
        Yc = Y[i0:i0 + 100]; cc = np.zeros(len(Yc), bool)
        for Eq in hulls: cc |= np.all(Yc @ Eq[:, :4].T + Eq[:, 4] <= tol, axis=1)
        cov[i0:i0 + 100] = cc
    return cov
# interior samples (uniform in the ball, filtered)
Y = rng.uniform(-R, R, size=(150000, 4)); Y = Y[in_omega(Y)][:60000]
cv = covered(Y); print('interior samples', len(Y), 'uncovered fraction %.5f' % (1 - cv.mean()))
# boundary-ish samples: radial projection to the boundary of Omega
D = rng.normal(size=(60000, 4)); D /= np.linalg.norm(D, axis=1, keepdims=True); s = np.full(len(D), R)
for p in P:
    dp = D @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
pos = D[:, 3] > 1e-12; s[pos] = np.minimum(s[pos], 0.5 / D[pos, 3])
B = D * s[:, None] * (1 - 1e-9)
cb = covered(B); print('boundary samples', len(B), 'uncovered fraction %.5f' % (1 - cb.mean()))
for t in (1e-3, 3e-3, 1e-2):
    print('  with facet slack %.3f: interior %.5f boundary %.5f' % (t, 1 - covered(Y, t).mean(), 1 - covered(B, t).mean()))
