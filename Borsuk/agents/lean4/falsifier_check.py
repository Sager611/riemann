"""Exact re-check of p7cert's falsifier (falsifier_points.json) for the Lean formalisation of not P7Cell(3807/10000)."""
import json
from fractions import Fraction as F
d = json.load(open('Borsuk/agents/p7cert/falsifier_points.json'))
r = F(d['r']); P = [[F(t) for t in p] for p in d['contacts']]; x = [F(t) for t in d['x']]; y = [F(t) for t in d['y']]
lam = [F(t) for t in d['lam']]
sq = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v))
O = [F(0)] * 4
print('r', r, '|p|^2 == r:', [sq(p, O) == r for p in P])
print('edges <= 1:', all(sq(P[a], P[b]) <= 1 for a in range(5) for b in range(5)), 'max edge^2', float(max(sq(P[a], P[b]) for a in range(5) for b in range(5))))
print('lam > 0:', all(l > 0 for l in lam), 'sum lam', sum(lam), 'sum == 1', sum(lam) == 1)
print('sum lam p == 0:', [sum(lam[a] * P[a][k] for a in range(5)) == 0 for k in range(4)])
for name, z in (('x', x), ('y', y)):
    dz = [sq(z, p) for p in P]
    print(name, 'cell of p_0:', all(dz[0] <= t for t in dz), 'all <= 1:', all(t <= 1 for t in dz), [float(t) for t in dz])
print('|x-y|^2 =', sq(x, y), '== 1:', sq(x, y) == 1)
print('max digits', max(len(str(t.numerator)) + len(str(t.denominator)) for t in lam + sum(P, []) + x + y))

