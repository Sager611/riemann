import sys, numpy as np
d = np.load('Borsuk/agents/dr5/out/canon.npz'); C, CL, r = d['C'], d['CL'], d['r']
X = np.c_[np.ones(len(C)), CL[:, :4], r]
names = ['01','02','03','04','12','13','14','23','24','34']
print('n', len(C))
for k in range(10):
    coef, res, *_ = np.linalg.lstsq(X, C[:, k], rcond=None)
    pred = X @ coef; resid = C[:, k] - pred
    # quadratic features
    Xq = np.c_[X, CL[:, :4]**2, CL[:, 0:1]*CL[:, 1:4], CL[:, 1:2]*CL[:, 2:4], CL[:, 2:3]*CL[:, 3:4]]
    cq, *_ = np.linalg.lstsq(Xq, C[:, k], rcond=None); rq = C[:, k] - Xq @ cq
    print(names[k], 'std %.4f  lin-resid %.4f  quad-resid %.4f' % (C[:, k].std(), resid.std(), rq.std()))
# nearest-neighbour in lambda: spread of s among samples with lambda within 0.005
from itertools import combinations
idx = np.random.default_rng(0).choice(len(C), 200, replace=False)
spreads = []
for i in idx:
    dl = np.max(np.abs(CL - CL[i]), 1); nb = np.flatnonzero((dl < 0.004) & (np.abs(r - r[i]) < 0.0005))
    if len(nb) >= 5: spreads.append(C[nb].max(0) - C[nb].min(0))
spreads = np.array(spreads); print('neighbourhoods', len(spreads)); print('median spread of s within lambda-ball 0.004:', np.round(np.median(spreads, 0), 4)); print('max spread', np.round(spreads.max(0), 4))

