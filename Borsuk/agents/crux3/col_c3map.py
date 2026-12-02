import sys, json, numpy as np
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
Qh = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True)
a0 = Qh[0]                                   # special axis
u1 = Qh[1] - (Qh[1] @ a0) * a0; u1 /= np.linalg.norm(u1); u2 = np.cross(a0, u1)
y = X[:, :3]; z = X[:, 3]
rho = y @ a0; phi = np.degrees(np.arctan2(y @ u2, y @ u1)) % 360
for j in range(1, 4):
    print('contact q%d at phi = %.1f' % (j, np.degrees(np.arctan2(Qh[j] @ u2, Qh[j] @ u1)) % 360))
lab = {0: 'B', 1: 'T', 2: 'a', 3: 'b', 4: 'c'}
# which sector letter dominates near each contact
for j in range(1, 4):
    m = (np.abs(z) < 0.15) & (np.linalg.norm(y - P[j, :3], axis=1) < 0.25)
    print('near q%d classes' % j, np.bincount(c[m], minlength=5).tolist())
pb = np.linspace(0, 360, 37); zb = np.linspace(-0.56, 0.5, 23)
for nm, sel in (('rho < -0.15 (away from q0)', rho < -0.15), ('-0.15 <= rho < 0.15', (rho >= -0.15) & (rho < 0.15)), ('rho >= 0.15 (towards q0)', rho >= 0.15)):
    print('==', nm, ' rows z (top first), cols phi 0..360 step 10; B bottom, T top(q0 class), a/b/c sectors, * mixed')
    for i in range(len(zb) - 2, -1, -1):
        row = ''
        for k in range(len(pb) - 1):
            m = sel & (z >= zb[i]) & (z < zb[i + 1]) & (phi >= pb[k]) & (phi < pb[k + 1])
            if not m.any(): row += ' '; continue
            cnt = np.bincount(c[m], minlength=5); cc = int(cnt.argmax())
            row += lab[cc] if cnt[cc] >= 0.7 * m.sum() else '*'
        print('%6.2f |%s|' % (zb[i], row))
