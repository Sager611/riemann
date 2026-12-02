import sys, json, numpy as np
inst = json.load(open(sys.argv[1])); A = np.load(sys.argv[2]); Z, zc = A[:, :4], A[:, 4].astype(int)
P = np.array(inst['centers']); r = inst['r']
D = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2)); deg = np.sum(np.abs(D - 1) < 1e-6, 1)
hinge = [i for i in range(4) if deg[i] == 3]; wing = [i for i in range(4) if deg[i] < 3]
order = hinge + wing
near = np.argmin(np.sum((Z[:, None, :3] - P[None, order, :3]) ** 2, 2), 1)
bot = int(np.argmin([Z[zc == c, 3].mean() for c in range(5)]))
print('bottom class', bot)
for k in range(4):
    m = near == k
    b = m & (zc == bot); o = m & (zc != bot)
    print('cell q%d: bottom-class x4 max %.3f (n %d); other classes x4 min %.3f (n %d); other classes in cell: %s' % (
        k + 1, Z[b, 3].max() if b.any() else np.nan, b.sum(), Z[o, 3].min() if o.any() else np.nan, o.sum(),
        np.bincount(zc[o], minlength=5).tolist()))
# radial structure: |x| for bottom class points with x4 > -0.2
m = (zc == bot) & (Z[:, 3] > -0.2)
print('bottom-class points with x4 > -0.2:', m.sum(), ' |x| range', np.round([np.linalg.norm(Z[m], axis=1).min(), np.linalg.norm(Z[m], axis=1).max()], 3) if m.any() else None)
# contacts' classes
for k, i in enumerate(order):
    j = np.argmin(np.sum((Z - P[i]) ** 2, 1)); print('nearest sample to q%d at dist %.3f has class %d' % (k + 1, np.linalg.norm(Z[j] - P[i]), zc[j]))
