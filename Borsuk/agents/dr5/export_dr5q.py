"""export_dr5q: write DR5Q.txt (LEAN_IFACE.md §5) for band A, D'' variant (agent dr5).  Usage: DR5_DNUM=813717991675 export_dr5q.py OUT.txt"""
import sys, json, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
import os
BAND = os.environ.get('DR5_BAND', 'A'); PRE = os.environ.get('DR5_AGGPRE', 'agg' if BAND == 'A' else 'agg' + BAND)
rules = json.load(open('Borsuk/agents/dr5/' + ('rules_v1.json' if BAND == 'A' else 'rules_%s.json' % BAND)))
C, _ = qbuild.int_dirs(); out = ['DR5Q 1', 'DNUM %d %d' % (qbuild.D_NUM, qbuild.D_EXP), 'NDIR %d' % len(C)]
out += ['DIR ' + ' '.join(str(int(v)) for v in c) for c in C]
out.append('NSLICE %d' % len(SL))
def I(x, e):
    v = Fr(float(x)) * 2**e; assert v.denominator == 1, (x, e); return str(v.numerator)
for j, sl in enumerate(SL):
    a, b = sl.split(); QD = qbuild.build(a, b, np.load('Borsuk/agents/dr5/out/%s_%s_%s.npz' % (PRE, a, b))); t0, t1 = Fr(a), Fr(b)
    assert np.array_equal(QD['A'][:len(C), :10], C) and np.all(QD['A'][len(C)] == np.r_[-np.ones(10), 0]) and QD['b'][len(C)] == -qbuild.D_NUM / 2.0**qbuild.D_EXP
    out.append('SLICE %d %d %d %d %d' % (j, t0.numerator, t0.denominator, t1.numerator, t1.denominator))
    out.append('BETA ' + ' '.join(I(v, 24) for v in QD['b'][:len(C)]))
    out.append('BOUNDS ' + ' '.join(I(v, 30) for lo, hi in QD['bounds'] for v in (lo, hi)))
    x = rules[sl]; out.append('RULE ' + ' '.join(I(v, 12) for v in x))
out.append('END')
open(sys.argv[1], 'w').write('\n'.join(out) + '\n'); print('wrote', sys.argv[1], len(out), 'lines')
