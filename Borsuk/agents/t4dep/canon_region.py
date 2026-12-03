import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/t4dep')
from t4dlib import tet
rng = np.random.default_rng(0)
r1 = float(sys.argv[1]); D1 = (3 - 8 * r1) / (4 * r1 - 1); D0 = 1653 / 16384
keep = []
for it in range(200000):
    sv = rng.dirichlet(np.ones(7))[:6] * D1          # uniform in simplex
    if sv[5] < sv[:5].max(): continue
    if sv.sum() <= D0: continue
    try:
        X, r, lam = tet(1 - sv)
    except Exception: continue
    if not (np.all(lam > 0) and r1 <= r < 0.369): continue
    keep.append(np.r_[sv, r, lam])
K = np.array(keep); print('kept', len(K), 'of', it + 1, 'D1', D1)
np.set_printoptions(precision=4, suppress=True, linewidth=150)
print('s min', K[:, :6].min(0)); print('s max', K[:, :6].max(0)); print('sum s range', K[:, :6].sum(1).min(), K[:, :6].sum(1).max())
print('r range', K[:, 6].min(), K[:, 6].max(), 'min weight', K[:, 7:].min())
# how far from the e_23 axis: sum of other coords
oth = K[:, :5].sum(1); print('sum others: min/median/max', oth.min(), np.median(oth), oth.max())
print('s23 min/median/max', K[:, 5].min(), np.median(K[:, 5]), K[:, 5].max())
np.save('Borsuk/agents/t4dep/out/canon_samples_%s.npy' % sys.argv[1], K)
