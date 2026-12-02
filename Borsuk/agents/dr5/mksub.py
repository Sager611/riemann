import numpy as np
d = np.load('Borsuk/agents/dr5/out/canon.npz'); C = d['C']
rng = np.random.default_rng(0)
# stratify by s34 deciles and pick extremes of PCA scores
idx = set()
q = np.quantile(C[:, 9], np.linspace(0, 1, 13))
for i in range(12):
    m = np.flatnonzero((C[:, 9] >= q[i]) & (C[:, 9] <= q[i + 1]))
    idx.update(rng.choice(m, min(12, len(m)), replace=False).tolist())
X = C - C.mean(0); U, sv, Vt = np.linalg.svd(X, full_matrices=False); S = X @ Vt.T
for k in range(10):
    idx.update(np.argsort(S[:, k])[:5].tolist()); idx.update(np.argsort(S[:, k])[-5:].tolist())
idx = sorted(idx); print(len(idx))
np.savez('Borsuk/agents/dr5/out/canon_sub.npz', C=C[idx], CL=d['CL'][idx], r=d['r'][idx], idx=np.array(idx))

