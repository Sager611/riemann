import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
K = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return K[(min(i, j), max(i, j))]
R = np.vstack([np.load(f)['R'] for f in sys.argv[1:]])
r = R[:, 0]; S = R[:, 1:11]; L = R[:, 11:16]
C = []; CL = []
for i in range(len(S)):
    o = np.argsort(L[i])   # lightest first
    # canonical: light pair -> 3,4 (3 = lighter), heavies 0,1,2 by increasing lam
    perm = [o[2], o[3], o[4], o[0], o[1]]   # new index q gets old index perm[q]
    t = np.array([S[i, kk(perm[a], perm[b])] for a, b in PR]); C.append(t); CL.append(L[i][perm])
C = np.array(C); CL = np.array(CL)
names = ['%d%d' % pr for pr in PR]
print('canonical s ranges (min, q05, med, q95, max):')
for k in range(10): print(names[k], np.round(np.quantile(C[:, k], [0, .05, .5, .95, 1]), 3))
print('lam canon ranges:')
for a in range(5): print(a, np.round(np.quantile(CL[:, a], [0, .05, .5, .95, 1]), 3))
hh = C[:, [0, 1, 4]].sum(1); hl = C[:, [2, 3, 5, 6, 7, 8]].sum(1)
print('sum heavy-heavy', np.round(np.quantile(hh, [0, .5, 1]), 3), 'sum heavy-light', np.round(np.quantile(hl, [0, .5, 1]), 3), 's34', np.round(np.quantile(C[:, 9], [0, .5, 1]), 3))
print('corr s34 vs hl', np.corrcoef(C[:, 9], hl)[0, 1], ' s34 vs hh', np.corrcoef(C[:, 9], hh)[0, 1])
np.savez('Borsuk/agents/dr5/out/canon.npz', C=C, CL=CL, r=r)
# PCA
X = C - C.mean(0); U, sv, Vt = np.linalg.svd(X, full_matrices=False)
print('PCA sv', np.round(sv / np.sqrt(len(C)), 4))
print('PC1', np.round(Vt[0], 3)); print('PC2', np.round(Vt[1], 3))

