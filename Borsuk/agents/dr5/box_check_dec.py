"""box_check_dec: the y-box claim of a tree with the slice bounds widened to the exact decimal slice endpoints (agent dr5).
tree_check.py verifies y-box ⊇ Q_j with Q_j's float bounds (s_01 in [float(T0), float(T1)], s_k <= float(0.92)); the cover lemma uses the
exact decimals T0, T1 (cover_check2/3: Fr(T0s)).  Here B0' = bounds with s_01 in [min(T0, float T0), max(T1, float T1)] and s_k in
[0, max(23/25, float 0.92)], so every configuration of the decimal slice that satisfies the rows lies in the y-box, where the leaf claims
hold (they use only the rows and the y-box).  Usage: [DR5_DNUM=..] box_check_dec.py TREE.pkl T0s T1s ;  prints BOXDEC OK or raises."""
import sys, pickle, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
sys.path.insert(0, 'Borsuk/agents/dr5')
from boxlib import PR
d = pickle.load(open(sys.argv[1], 'rb')); T0d, T1d = Fr(sys.argv[2]), Fr(sys.argv[3])
assert (float(T0d), float(T1d)) == tuple(map(float, d['slice'])), 'slice mismatch'
A_f = np.array(d['Q']['A'], float); b_f = np.array(d['Q']['b'], float)
ROWS = [[Fr(t) for t in r] for r in A_f]; RHS = [Fr(t) for t in b_f]
for v in d['Q']['psd']:
    v = [Fr(t) for t in np.asarray(v, float)]; row = [Fr(0)] * 11
    for k, (a, b) in enumerate(PR): row[k] = -v[a] * v[b]
    row[10] = -sum(v) ** 2; ROWS.append(row); RHS.append(-sum(v[a] * v[b] for a, b in PR))
ROWS_f = np.array([[float(t) for t in r] for r in ROWS]); RHS_f = np.array([float(t) for t in RHS])
B0 = [(Fr(lo), Fr(hi)) for lo, hi in d['Q']['bounds']]
B1 = list(B0); B1[0] = (min(B0[0][0], T0d), max(B0[0][1], T1d))
for k in range(1, 10): B1[k] = (min(B0[k][0], Fr(0)), max(B0[k][1], Fr(23, 25)))
CB = [(Fr(float(lo)), Fr(float(hi))) for lo, hi in zip(d['Q']['ylo'], d['Q']['yhi'])]
def bound(c, box):
    bf = [(float(lo), float(hi)) for lo, hi in box]
    res = linprog(-np.array([float(t) for t in c]), A_ub=ROWS_f, b_ub=RHS_f, bounds=bf, method='highs')
    assert res.status == 0, res.message
    y = -res.ineqlin.marginals; bnd = Fr(0); e = list(c)
    for i in np.flatnonzero(y > 1e-14):
        yi = Fr(float(y[i])); bnd += yi * RHS[i]
        for k in range(11):
            if ROWS[i][k] != 0: e[k] -= yi * ROWS[i][k]
    for k in range(11): lo, hi = box[k]; bnd += max(e[k] * lo, e[k] * hi)
    return bnd
worst = None
for k in range(11):
    c = [Fr(0)] * 11; c[k] = Fr(1); ub = bound(c, B1)
    c[k] = Fr(-1); lb = -bound(c, B1)
    assert lb >= CB[k][0] and ub <= CB[k][1], ('box claim fails on the widened bounds', k, float(lb - CB[k][0]), float(CB[k][1] - ub))
    m = min(lb - CB[k][0], CB[k][1] - ub); worst = m if worst is None or m < worst else worst
print('BOXDEC OK', sys.argv[1], 'slice', sys.argv[2], sys.argv[3], 'min margin %.3g' % float(worst))
