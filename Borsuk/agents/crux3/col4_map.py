import sys, json, numpy as np
inst = json.load(open(sys.argv[1])); A = np.load(sys.argv[2]); Z, zc = A[:, :4], A[:, 4].astype(int)
P = np.array(inst['centers'])
D = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2)); deg = np.sum(np.abs(D - 1) < 1e-6, 1)
hinge = [i for i in range(4) if deg[i] == 3]; wing = [i for i in range(4) if deg[i] < 3]; Q = P[hinge + wing]
e1 = (Q[1] - Q[0]) / np.linalg.norm(Q[1] - Q[0]); e3 = Q[2] - Q[3]; e3 -= (e3 @ e1) * e1; e3 /= np.linalg.norm(e3)
e4 = np.array([0, 0, 0, 1.0]); e2 = (Q[2] + Q[3]) / 2 - (Q[0] + Q[1]) / 2; e2 -= (e2 @ e1) * e1 + (e2 @ e3) * e3; e2 /= np.linalg.norm(e2)
X = Z @ np.vstack([e1, e2, e3, e4]).T
bot = int(np.argmin([X[zc == c, 3].mean() for c in range(5)]))
lab = {}
for c in range(5):
    if c == bot: lab[c] = 'B'; continue
    m = zc == c; mx1 = X[m, 0].mean(); mx3 = X[m, 2].mean()
    lab[c] = ('1' if mx1 < 0 else '2') if abs(mx1) > abs(mx3) else ('4' if mx3 < 0 else '3')
print('legend: 1/2 = hinge q1/q2 class, 3/4 = wing q3/q4 class, B = bottom class; rows x4 (top first), cols x3')
x3b = np.linspace(-0.6, 0.6, 25); x4b = np.linspace(-0.6, 0.5, 23)
for name, sel in (('x1<-0.15 (q1 side)', X[:, 0] < -0.15), ('|x1|<=0.15', np.abs(X[:, 0]) <= 0.15), ('x1>0.15 (q2 side)', X[:, 0] > 0.15)):
    for sub, s2 in (('x2<0 (hinge side)', X[:, 1] < 0), ('x2>=0 (wing side)', X[:, 1] >= 0)):
        print('==', name, sub)
        for i in range(len(x4b) - 2, -1, -1):
            row = ''
            for j in range(len(x3b) - 1):
                m = sel & s2 & (X[:, 3] >= x4b[i]) & (X[:, 3] < x4b[i + 1]) & (X[:, 2] >= x3b[j]) & (X[:, 2] < x3b[j + 1])
                if not m.any(): row += ' '; continue
                cnt = np.bincount(zc[m], minlength=5); c = int(cnt.argmax())
                row += lab[c] if cnt[c] >= 0.75 * m.sum() else lab[c].lower() if lab[c] == 'B' else '*'
            print('%6.2f |%s|' % (x4b[i], row))
