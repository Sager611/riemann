import json, sys, numpy as np
from fractions import Fraction as F
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
J = json.load(open('Borsuk/agents/p7cert/powfals_DR.json'))
P = np.array([[float(F(t)) for t in p] for p in J['contacts']])
s = np.array([1 - np.sum((P[a] - P[b])**2) for a, b in PR])
D = np.zeros(5)
for k, (a, b) in enumerate(PR): D[a] += s[k]; D[b] += s[k]
W = 0.25 * D
print(1, 0, 20); print(' '.join('%.12f' % v for v in s), ' '.join('%.12f' % v for v in W))

