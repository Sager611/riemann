import sys, json, numpy as np
inst = json.load(open(sys.argv[1])); A = np.load(sys.argv[2]); Z, zc = A[:, :4], A[:, 4].astype(int)
P = np.array(inst['centers'])
D = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2)); deg = np.sum(np.abs(D - 1) < 1e-6, 1)
hinge = [i for i in range(4) if deg[i] == 3]; wing = [i for i in range(4) if deg[i] < 3]
Q = P[hinge + wing]
e1 = (Q[1] - Q[0]) / np.linalg.norm(Q[1] - Q[0]); e3 = Q[2] - Q[3]; e3 -= (e3 @ e1) * e1; e3 /= np.linalg.norm(e3)
e4 = np.array([0, 0, 0, 1.0]); e2 = (Q[2] + Q[3]) / 2 - (Q[0] + Q[1]) / 2; e2 -= (e2 @ e1) * e1 + (e2 @ e3) * e3; e2 /= np.linalg.norm(e2)
X = Z @ np.vstack([e1, e2, e3, e4]).T
# classes: identify by majority location
bot = int(np.argmin([X[zc == c, 3].mean() for c in range(5)]))
names = {}
for c in range(5):
    if c == bot: names[c] = 'BOT'; continue
    m = zc == c; mx1 = X[m, 0].mean(); mx3 = X[m, 2].mean()
    names[c] = ('H-' if abs(mx1) > abs(mx3) else 'W-') + ('neg' if (mx1 if abs(mx1) > abs(mx3) else mx3) < 0 else 'pos')
print('classes', names)
# grid in (x1, x3) bins; for each bin: max x4 of BOT points, min x4 of non-BOT points, and majority non-BOT class
b1 = np.linspace(-0.6, 0.6, 7); b3 = np.linspace(-0.6, 0.6, 7)
print('rows x1 bins, cols x3 bins; entry = BOTmax/OTHERmin (majority other class)')
for i in range(6):
    row = []
    for j in range(6):
        m = (X[:, 0] >= b1[i]) & (X[:, 0] < b1[i + 1]) & (X[:, 2] >= b3[j]) & (X[:, 2] < b3[j + 1])
        bm = m & (zc == bot); om = m & (zc != bot)
        s = ('%5.2f' % X[bm, 3].max() if bm.any() else '  -  ') + '/' + ('%5.2f' % X[om, 3].min() if om.any() else '  -  ')
        if om.any(): s += '(' + names[int(np.bincount(zc[om], minlength=5).argmax())] + ')'
        row.append(s.ljust(22))
    print('x1 %5.2f..%5.2f: ' % (b1[i], b1[i + 1]) + ' '.join(row))
