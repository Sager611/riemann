import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
X = np.load('Borsuk/agents/cex4/aws/dc_0.97_s6_Y.npy')
t, col = c3b.max_margin(X, 0.7, 1.0, 10)
print('t*', t)
a = X[:, :2]; b = X[:, 2:]; na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
psi = np.degrees(np.arctan2(nb, na)); om = np.degrees(np.arctan2(a[:, 1], a[:, 0])) % 360; be = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
A = c3b.Acoords(X)
# table: for far points (psi>=40): bin by beta (30 deg) and omega (60 deg) -> class histogram
far = psi >= 40
print('n far', far.sum(), 'n nonfar', (~far).sum())
for c in range(5):
    I = np.flatnonzero((col == c) & far)
    print('class', c, 'far count', len(I))
    if len(I):
        H = np.zeros((12, 6), int)
        for i in I: H[int(be[i] // 30), int(om[i] // 60)] += 1
        print('   beta-bin rows (0..330 step 30) x omega-bin cols (0..300 step 60)')
        for k in range(12): print('   ', k * 30, H[k])
# nonfar: class by omega sector
for c in range(5):
    I = np.flatnonzero((col == c) & ~far)
    if len(I): print('nonfar class', c, 'omega hist (step 30):', np.histogram(om[I], bins=12, range=(0, 360))[0])
# which far points are near contacts? distances
D = np.sqrt(c3b.dist2(X, c3b.P))
print('far pts min dist to contacts', np.round(np.percentile(D[far].min(1), [0, 25, 50, 75, 100]), 3))
print('far pts |b| percentiles', np.round(np.percentile(nb[far], [0, 25, 50, 75, 100]), 3), ' |a|', np.round(np.percentile(na[far], [0, 25, 50, 75, 100]), 3))

