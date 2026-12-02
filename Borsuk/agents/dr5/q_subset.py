"""Check Q_old ⊆ Q_new for every slice, syntactically: same facet rows A, b_new >= b_old, bounds_new ⊇ bounds_old (agent dr5).
Then cover results verified against Q_old remain valid for Q_new.  Usage: DR5_BAND=X q_subset.py OLDPRE NEWPRE"""
import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
ok = True
for sl in SL:
    a, b = sl.split()
    Qo = qbuild.build(a, b, np.load('Borsuk/agents/dr5/out/%s_%s_%s.npz' % (sys.argv[1], a, b)))
    Qn = qbuild.build(a, b, np.load('Borsuk/agents/dr5/out/%s_%s_%s.npz' % (sys.argv[2], a, b)))
    s = np.array_equal(Qo['A'], Qn['A']) and bool(np.all(Qn['b'] >= Qo['b'])) and all(ln <= lo and hn >= ho for (lo, ho), (ln, hn) in zip(Qo['bounds'], Qn['bounds']))
    ok &= s; print(sl, 'Q_old ⊆ Q_new' if s else 'NOT A SUBSET', 'max rhs increase %.3g' % (Qn['b'] - Qo['b']).max(), 'rho', Qo['bounds'][10][1], '->', Qn['bounds'][10][1])
print('ALL SUBSET' if ok else 'SOME SLICE NOT A SUBSET')
