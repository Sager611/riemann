import sys
sys.path.insert(0, 'Borsuk/agents/dr5')
import numpy as np, qbuild
from fractions import Fraction as Fr
for a, b in [('0', '0.26'), ('0.26', '0.3'), ('0.78', '0.92')]:
    Q = qbuild.build(a, b, np.load('Borsuk/agents/dr5/out/agg_%s_%s.npz' % (a, b))); lo, hi = Q['bounds'][0]
    print(a, b, lo, hi, Fr(lo) <= min(Fr(a), Fr(float(a))), Fr(hi) >= max(Fr(b), Fr(float(b))), Q['bounds'][1], Fr(Q['bounds'][1][1]) >= Fr(23, 25), Q['bounds'][10])
