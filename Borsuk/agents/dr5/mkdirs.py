import numpy as np, sys
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
KI = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return KI[(min(i, j), max(i, j))]
d = np.load('Borsuk/agents/dr5/out/canon.npz'); C = d['C']
# canon: heavy 0,1,2 (increasing lam), 3 = lightest, 4 = second lightest.  sorted: 0 = lightest, 1 = 2nd, 2,3,4 heavies increasing.
newidx = {3: 0, 4: 1, 0: 2, 1: 3, 2: 4}
S = np.zeros_like(C)
for k, (a, b) in enumerate(PR): S[:, kk(newidx[a], newidx[b])] = C[:, k]
np.save('Borsuk/agents/dr5/out/sorted_samples.npy', S)
X = S - S.mean(0); U, sv, Vt = np.linalg.svd(X, full_matrices=False)
D = [np.eye(10)[k] for k in range(10)] + [-np.eye(10)[k] for k in range(10)] + [v for v in Vt] + [-v for v in Vt] + [np.ones(10)]
np.save('Borsuk/agents/dr5/out/dirs1.npy', np.array(D))
print(len(D), 'sample max per dir:', np.round(np.array([ (S @ v).max() for v in D]), 4).tolist())

