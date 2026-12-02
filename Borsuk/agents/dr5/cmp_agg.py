"""Compare two cover aggregates (agent dr5): does Q_j change?  Usage: DR5_BAND=X cmp_agg.py OLDPRE NEWPRE  (files out/<PRE>_<T0>_<T1>.npz)"""
import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
same = 0
for sl in SL:
    a, b = sl.split(); Go = np.load('Borsuk/agents/dr5/out/%s_%s_%s.npz' % (sys.argv[1], a, b)); Gn = np.load('Borsuk/agents/dr5/out/%s_%s_%s.npz' % (sys.argv[2], a, b))
    Qo = qbuild.build(a, b, Go); Qn = qbuild.build(a, b, Gn)
    eq = np.array_equal(Qo['A'], Qn['A']) and np.array_equal(Qo['b'], Qn['b']) and Qo['bounds'] == Qn['bounds']
    same += eq; db = Qn['b'] - Qo['b']
    print('%-10s Q_j %s  max rhs increase %.3g (row %d)  rho %s -> %s  nfeas %d -> %d' % (sl, 'same' if eq else 'CHANGED', db.max(), int(db.argmax()), Qo['bounds'][10][1], Qn['bounds'][10][1], int(Go['nfeas']), int(Gn['nfeas'])))
print('slices with identical Q_j:', same, '/ 15')
