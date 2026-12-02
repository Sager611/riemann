"""Rebase a band-A tree pickle onto Q''_j = Q_j with sum s >= D'' (env DR5_DNUM; D'' = 813717991675/2^40 <= 205/277, the constant of
lean4's P7Pow_3795).  Only the right side of the row -sum s <= -D changes; the stored y-box is widened outward by 2^-30 inside the bounds
(tree_check.py re-verifies the box and every leaf on Q''_j).  Usage: DR5_DNUM=813717991675 tree_rebase.py IN.pkl AGG.npz OUT.pkl"""
import sys, pickle, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
d = pickle.load(open(sys.argv[1], 'rb')); T0, T1 = d['slice']
G = np.load(sys.argv[2]); QD = qbuild.build(str(T0) if T0 != 0 else '0', str(T1), G)
A, b = np.array(d['Q']['A'], float), np.array(d['Q']['b'], float)
assert np.array_equal(QD['A'], A), 'facet rows differ'
k = int(np.flatnonzero(np.all(A[:, :10] == -1, axis=1) & (A[:, 10] == 0))[0])
diff = np.flatnonzero(QD['b'] != b)
assert set(diff.tolist()) <= {k}, ('rows other than -sum s changed', diff)
assert QD['b'][k] == -qbuild.D_NUM / 2.0 ** qbuild.D_EXP
B0 = [tuple(map(float, t)) for t in d['Q']['bounds']]
assert [tuple(map(float, t)) for t in QD['bounds']] == B0, 'bounds differ'
lo = np.floor(np.asarray(d['Q']['ylo'], float) * 2**30) / 2**30 - 2.0**-30
hi = np.ceil(np.asarray(d['Q']['yhi'], float) * 2**30) / 2**30 + 2.0**-30
lo = np.maximum(lo, [t[0] for t in B0]); hi = np.minimum(hi, [t[1] for t in B0])
Q = dict(d['Q']); Q['b'] = QD['b'].copy(); Q['ylo'] = lo; Q['yhi'] = hi
d2 = dict(d); d2['Q'] = Q; d2['rebased'] = {'from': sys.argv[1], 'D_NUM': qbuild.D_NUM, 'D_EXP': qbuild.D_EXP}
pickle.dump(d2, open(sys.argv[3], 'wb'))
print('rebased', sys.argv[1], 'row', k, 'b', -QD['b'][k], 'D_NUM', qbuild.D_NUM)
