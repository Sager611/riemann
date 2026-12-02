import numpy as np, sys, json
S = np.load(sys.argv[1]); col = np.load(sys.argv[2]); t = float(sys.argv[3])
r = 1/3; R = np.sqrt(r)
a = S[:, :2]; b = S[:, 2:]
na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
angA = np.degrees(np.arctan2(a[:, 1], a[:, 0])) % 360; angB = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
rad = np.linalg.norm(S, axis=1)
D = np.sqrt(((S[:, None] - S[None]) ** 2).sum(-1))
print('N', len(S), 'on sphere (|x|^2 > r - 1e-6):', int((rad**2 > r - 1e-6).sum()))
for k in range(5):
    I = np.flatnonzero(col == k)
    dk = D[np.ix_(I, I)].max() if len(I) > 1 else 0
    print('class', k, 'n', len(I), 'diam %.5f' % dk,
          '| |a| %.3f-%.3f' % (na[I].min(), na[I].max()), '| |b| %.3f-%.3f' % (nb[I].min(), nb[I].max()))
    # angular ranges: histogram of angA (for |a| > 0.1) and angB (for |b| > 0.1)
    hA = np.histogram(angA[I][na[I] > 0.15], bins=12, range=(0, 360))[0]
    hB = np.histogram(angB[I][nb[I] > 0.15], bins=12, range=(0, 360))[0]
    print('   angA hist (30deg bins):', hA.tolist()); print('   angB hist (30deg bins):', hB.tolist())
print('contacts colours:', col[:3].tolist(), 'poles colours:', col[3:7].tolist())
