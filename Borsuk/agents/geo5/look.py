import json, sys
import numpy as np
sys.path.insert(0, '.')
from realise import unpack
files = sys.argv[2:]; target = float(sys.argv[1])
R = []
for f in files:
    for l in open(f):
        r = json.loads(l)
        if r['best_t'] is not None and abs(r['best_t'] - target) < 1e-4: R.append(r)
rec = R[0]; k = rec['k']; P, lam, r, X, t = unpack(np.array(rec['z']), k)
print('t', t, 'r', r, 'lam', np.round(lam, 4))
common = set(range(5))
for f in rec['F']: common &= set(f)
common = sorted(common); print('common far core', common, 'F', rec['F'], 'edges', rec['edges'])
Q, _ = np.linalg.qr(P[common].T, mode='complete') if common else (np.eye(4), None)
B = Q[:, len(common):]          # basis of the orthogonal complement of span(p_common)
ang = lambda v: np.degrees(np.arctan2(v[1], v[0])) if len(v) == 2 else None
for a in range(5):
    u = P[a] @ B; print('contact', a, 'proj', np.round(u, 4), '|u| %.4f' % np.linalg.norm(u), 'angle', None if len(u) != 2 else round(ang(u), 1))
for i in range(k):
    u = X[i] @ B; w = X[i] - B @ u
    print('pt', i, 'F', rec['F'][i], '|x|2 %.4f' % (X[i] ** 2).sum(), 'proj |u| %.4f' % np.linalg.norm(u), 'angle', None if len(u) != 2 else round(ang(u), 1), '|w| %.4f' % np.linalg.norm(w))
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); print('point distances', np.round(D, 3))
DP = np.sqrt(((X[:, None] - P[None]) ** 2).sum(2)); print('point-contact', np.round(DP, 3))
print('contact distances', np.round(np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)), 3))

