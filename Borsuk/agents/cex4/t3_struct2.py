import numpy as np, sys
S = np.load(sys.argv[1]); col = np.load(sys.argv[2]); r = 1/3; R = np.sqrt(r)
P = S[:3]; a = S[:, :2]; b = S[:, 2:]
nb = np.linalg.norm(b, axis=1); psi = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
rad2 = (S * S).sum(1); dP = np.sqrt(((S[:, None, :] - P[None]) ** 2).sum(-1))
onS = rad2 > r - 1e-6
pocket = [(np.abs(dP[:, k] - 1) < 1e-6) for k in range(3)]
print('N', len(S), 'contacts colours', col[:3].tolist(), 'on sphere', int(onS.sum()), 'on S(p_k,1):', [int(p.sum()) for p in pocket])
for k in range(3):
    I = np.flatnonzero(pocket[k]); print(' pocket face', k, 'colours', np.bincount(col[I], minlength=5).tolist(), '(contact colour %d)' % col[k])
core = nb > 0.5
print('core |b|>0.5:', int(core.sum()))
for c in range(5):
    I = np.flatnonzero(core & (col == c))
    h = np.histogram(psi[I], bins=24, range=(0, 360))[0]
    print(' colour', c, 'n', len(I), 'psi 15deg bins:', ''.join('#' if x > 0 else '.' for x in h), h.sum())
# near contacts: |a - p_k| < 0.25
for k in range(3):
    I = np.flatnonzero(np.linalg.norm(a - P[k, :2], axis=1) ** 2 + nb ** 2 < 0.25 ** 2)
    print(' near contact', k, 'n', len(I), 'colours', np.bincount(col[I], minlength=5).tolist())
# class diameters
for c in range(5):
    I = np.flatnonzero(col == c); X = S[I]; n2 = (X * X).sum(1); D2 = n2[:, None] + n2[None] - 2 * X @ X.T
    print(' class', c, 'n', len(I), 'diam %.5f' % np.sqrt(max(D2.max(), 0)))
