import json, sys
import numpy as np
sys.path.insert(0, '.')
from realise import unpack
fn, idx = sys.argv[1], int(sys.argv[2])
R = [json.loads(l) for l in open(fn)]
rec = [r for r in R if r['idx'] == idx][0]
k = rec['k']; z = np.array(rec['z']); P, lam, r, X, t = unpack(z, k)
T2 = 0.99 ** 2
print('r', r, 'lam', np.round(lam, 4), 't', t)
DPP = ((P[:, None] - P[None]) ** 2).sum(2); print('contact d2', np.round(DPP[np.triu_indices(5, 1)], 4))
print('|x|2', np.round((X ** 2).sum(1), 4))
DP = ((X[:, None] - P[None]) ** 2).sum(2); print('x-p d2', np.round(DP, 4))
D = ((X[:, None] - X[None]) ** 2).sum(2); print('x-x d2', np.round(D, 4))

