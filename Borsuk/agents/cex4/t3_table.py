import numpy as np, sys
S = np.load(sys.argv[1]); col = np.load(sys.argv[2]); r = 1/3; R = np.sqrt(r)
P = S[:3]; a = S[:, :2]; b = S[:, 2:]
na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
psi = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
U = P[:, :2] / np.linalg.norm(P[:, :2], axis=1, keepdims=True)
sect = np.argmax(a @ U.T, axis=1)
nbins = 12
def table(mask, title):
    print(title)
    for k in range(3):
        row = []
        for j in range(nbins):
            I = np.flatnonzero(mask & (sect == k) & (psi >= j * 360 / nbins) & (psi < (j + 1) * 360 / nbins))
            if len(I) == 0: row.append('  .  '); continue
            h = np.bincount(col[I], minlength=5); m = h.argmax(); row.append('%d:%3d%%' % (m, round(100 * h[m] / len(I))) if len(I) >= 3 else '  ?  ')
        print('  a-sector %d (contact colour %d): ' % (k, col[k]) + ' '.join(row))
print('psi bins of %d deg' % (360 // nbins))
table((na > 0.15) & (nb > 0.15), 'points with |a| > 0.15, |b| > 0.15 (dominant class: share)')
table((na <= 0.15) & (nb > 0.15), 'core points |a| <= 0.15')
table((nb <= 0.15), 'near the contact plane |b| <= 0.15')
