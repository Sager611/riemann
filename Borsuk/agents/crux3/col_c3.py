import sys, json, itertools, numpy as np
inst = json.load(open(sys.argv[1])); A = np.load(sys.argv[2]); X0, c0 = A[:, :4], A[:, 4].astype(int)
P = np.array(inst['centers']); r = inst['r']; R = np.sqrt(r)
Qm = P[:, :3].T
perms = [(0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2)]
Xs, cs = [], []
for pi in perms:
    Am = Qm[:, list(pi)] @ np.linalg.pinv(Qm); g = np.eye(4); g[:3, :3] = Am
    sig = [0] + [1 + pi[i] for i in range(4)]
    Xs.append(X0 @ g.T); cs.append(np.array([sig[c] for c in c0]))
X = np.vstack(Xs); c = np.concatenate(cs)
y = X[:, :3]; z = X[:, 3]; nx = np.linalg.norm(X, axis=1)
Qh = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True)
proj = y @ Qh.T; cell = np.argmax(proj, 1); srt = np.sort(proj, 1); depth = srt[:, -1] - srt[:, -2]
print('orbit-closed points', len(X), 'colours: 0 = invariant class, 1 = class of special contact q0, 2/3/4 = classes of q1/q2/q3')
# check: max distance within each class
for k in range(5):
    m = c == k; Z = X[m]
    G = Z @ Z.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
    print('class', k, 'n', m.sum(), 'diam(sample) %.4f' % np.sqrt(D2.max()), 'z [%.2f, %.2f] mean %.2f' % (z[m].min(), z[m].max(), z[m].mean()),
          'cells', np.bincount(cell[m], minlength=4).tolist(), 'near-sphere frac %.2f' % np.mean(nx[m] > 0.95 * R))
zb = np.linspace(-R, 0.5, 12)
print('z-bin counts per class')
for i in range(len(zb) - 1):
    m = (z >= zb[i]) & (z < zb[i + 1]); print('%6.2f..%5.2f' % (zb[i], zb[i + 1]), np.bincount(c[m], minlength=5).tolist())
for nm, sel in (('upper z>0.1', z > 0.1), ('middle -0.2<z<0.1', (z > -0.2) & (z < 0.1)), ('lower z<-0.2', z < -0.2)):
    Mx = np.zeros((5, 4), int)
    for a, b in zip(c[sel], cell[sel]): Mx[a, b] += 1
    print(nm, '(rows class 0..4, cols Voronoi cell q0..q3)'); print(Mx)
m = (depth < 0.06) & (nx > 0.93 * R)
print('wall points near sphere by (edge, z-band): class counts')
for e in itertools.combinations(range(4), 2):
    for lo, hi in ((-0.6, -0.15), (-0.15, 0.15), (0.15, 0.5)):
        sel = m & (np.sort(np.argsort(proj, 1)[:, -2:], 1) == np.array(e)).all(1) & (z >= lo) & (z < hi)
        if sel.sum(): print('  edge', e, 'z[%.2f,%.2f)' % (lo, hi), np.bincount(c[sel], minlength=5).tolist())
