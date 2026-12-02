"""Rebase a band-A tree pickle onto Q''_j (agent dr5), v2.  (1) sum s >= D'' (env DR5_DNUM; D'' = 813717991675/2^40 <= 205/277, the
constant of lean4's P7Pow_3795): only the right side of the row -sum s <= -D changes.  (2) Bounds box = qbuild v2 bounds (dyadic outer bounds
of the exact decimal slice and of s_k <= 23/25), so that every configuration of the cover's decimal slice lies in it.  (3) y-box = hull of the
old y-box and a fresh float OBBT over the rows and the new bounds, widened by 1e-9 and rounded outward to 2^-30 (tree_check.py re-verifies
the y-box and every leaf).  Usage: DR5_DNUM=813717991675 tree_rebase.py IN.pkl AGG.npz OUT.pkl"""
import sys, pickle, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
from boxlib import PR
d = pickle.load(open(sys.argv[1], 'rb')); T0, T1 = d['slice']
G = np.load(sys.argv[2]); QD = qbuild.build(str(T0) if T0 != 0 else '0', str(T1), G)
A, b = np.array(d['Q']['A'], float), np.array(d['Q']['b'], float)
assert np.array_equal(QD['A'], A), 'facet rows differ'
k = int(np.flatnonzero(np.all(A[:, :10] == -1, axis=1) & (A[:, 10] == 0))[0])
assert set(np.flatnonzero(QD['b'] != b).tolist()) <= {k}, 'rows other than -sum s changed'
assert QD['b'][k] == -qbuild.D_NUM / 2.0 ** qbuild.D_EXP
B_old = [tuple(map(float, t)) for t in d['Q']['bounds']]; B_new = [tuple(map(float, t)) for t in QD['bounds']]
assert all(ln <= lo and hn >= ho for (lo, ho), (ln, hn) in zip(B_old, B_new)), 'new bounds must contain the old ones'
V = np.array([np.asarray(v, float) for v in d['Q']['psd']]); ia = np.array([a for a, b_ in PR]); ib = np.array([b_ for a, b_ in PR])
R = np.zeros((len(V), 11)); R[:, :10] = -V[:, ia] * V[:, ib]; R[:, 10] = -V.sum(1) ** 2; rb = -(V[:, ia] * V[:, ib]).sum(1)
AA = np.vstack([A, R]); bb = np.r_[QD['b'], rb]
lo = np.array(d['Q']['ylo'], float).copy(); hi = np.array(d['Q']['yhi'], float).copy()
for j in range(11):
    for sg in (1, -1):
        g = np.zeros(11); g[j] = sg; res = linprog(-g, A_ub=AA, b_ub=bb, bounds=B_new, method='highs'); assert res.status == 0, res.message
        v = -res.fun
        if sg == 1: hi[j] = max(hi[j], np.ceil((v + 1e-9) * 2**30) / 2**30)
        else: lo[j] = min(lo[j], np.floor((-v - 1e-9) * 2**30) / 2**30)
lo = np.maximum(lo, [t[0] for t in B_new]); hi = np.minimum(hi, [t[1] for t in B_new])
Q = dict(d['Q']); Q['b'] = QD['b'].copy(); Q['bounds'] = QD['bounds']; Q['ylo'] = lo; Q['yhi'] = hi
d2 = dict(d); d2['Q'] = Q; d2['rebased'] = {'from': sys.argv[1], 'D_NUM': qbuild.D_NUM, 'D_EXP': qbuild.D_EXP, 'v': 2}
pickle.dump(d2, open(sys.argv[3], 'wb'))
print('rebased v2', sys.argv[1], 'row', k, 'D_NUM', qbuild.D_NUM, 'ybox change max %.3g' % max(np.max(np.abs(lo - np.array(d['Q']['ylo'], float))), np.max(np.abs(hi - np.array(d['Q']['yhi'], float)))))
