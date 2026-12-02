import sys, pickle, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from fractions import Fraction as Fr
boxes = pickle.load(open('Borsuk/agents/dr5/out/boxes_exact_128.pkl', 'rb'))
blo, bhi = boxes[493]; print('box', [float(x) for x in blo], [float(x) for x in bhi])
from cover_check2 import ExactRelax, NV, PR, kk, H2, SMAX, R0, R1
T0, T1 = Fr('0.5'), Fr('0.54')
lb = [Fr(0)] * 10 + [R0] + list(blo); ub = [SMAX] * 10 + [R1] + list(bhi); lb[0] = max(lb[0], T0); ub[0] = min(ub[0], T1)
for k, (a, b) in enumerate(PR): ub[k] = min(ub[k], max(Fr(0), 1 - H2 / min(ub[11 + a], ub[11 + b]) ** 2))
print('lb', [float(x) for x in lb]); print('ub', [float(x) for x in ub])
X = ExactRelax(lb, ub); c = [0] * NV; c[0] = 1
res = X.lp(c); print('status', res.status, res.message)

