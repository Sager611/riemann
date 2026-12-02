import sys, json, numpy as np
inst = json.load(open(sys.argv[1])); A = np.load(sys.argv[2]); Z, zc = A[:, :4], A[:, 4].astype(int)
P = np.array(inst['centers']); r = inst['r']; R = np.sqrt(r)
Qh = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True)
y = Z[:, :3]; z = Z[:, 3]; nx = np.linalg.norm(Z, axis=1)
proj = y @ Qh.T                      # <y, qhat_i>
cell = np.argmax(proj, 1)
srt = np.sort(proj, 1); depth = srt[:, -1] - srt[:, -2]
print('r', r, 'N', len(Z))
for c in range(5):
    m = zc == c
    print('class', c, 'n', m.sum(), 'z [%.2f, %.2f]' % (z[m].min(), z[m].max()), 'cells', np.bincount(cell[m], minlength=4).tolist(),
          'mean z %.2f' % z[m].mean(), 'frac |x|>0.95R %.2f' % np.mean(nx[m] > 0.95 * R))
# height profile per class: for z bins, class distribution
zb = np.linspace(-R, 0.5, 12)
print('z-bin: counts per class')
for i in range(len(zb) - 1):
    m = (z >= zb[i]) & (z < zb[i + 1])
    print('%6.2f..%5.2f' % (zb[i], zb[i + 1]), np.bincount(zc[m], minlength=5).tolist())
# for each class, majority Voronoi cell above z > -0.1
print('upper region (z > -0.1): class vs cell')
m = z > -0.1
M = np.zeros((5, 4), int)
for c, k in zip(zc[m], cell[m]): M[c, k] += 1
print(M)
print('lower region (z < -0.3): class vs cell')
m = z < -0.3
M = np.zeros((5, 4), int)
for c, k in zip(zc[m], cell[m]): M[c, k] += 1
print(M)
# edge-midpoint directions: points with two largest proj nearly equal (depth small) and near sphere, mid heights
m = (depth < 0.05) & (nx > 0.93 * R) & (z > -0.35) & (z < -0.1)
print('edge-rim points', m.sum(), 'classes', np.bincount(zc[m], minlength=5).tolist())
# which pair (edge) and class
pairs = {}
for idx in np.where(m)[0]:
    o = np.argsort(proj[idx])[-2:]; key = tuple(sorted(o.tolist()))
    pairs.setdefault(key, []).append(int(zc[idx]))
for k, v in sorted(pairs.items()): print('  edge', k, 'classes', np.bincount(v, minlength=5).tolist())
