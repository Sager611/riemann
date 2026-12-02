"""exactdiam5.py — exact diameter of an exactify5-format set (agent low5; CERTIFIED arithmetic): max |x - y|^2 over all pairs as an exact
Fraction (contacts exact rationals, points integers / SCALE), the attaining pair, and the diameter-1 normalisation (scale by 1/D about o):
r' = r / D^2 and a lower bound for the colouring threshold t / D. Usage: exactdiam5.py SET.json [t_num/t_den]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
from decimal import Decimal, getcontext, ROUND_FLOOR
getcontext().prec = 40
J = json.load(open(sys.argv[1])); S = int(J['SCALE']); r = Fr(J['R']); P = [[Fr(x) for x in p] for p in J['contacts']]
Y = np.array(J['points'], dtype=np.int64); n = len(Y)
best = (Fr(-1), None)
for a in range(5):
    for b in range(a + 1, 5):
        d2 = sum((P[a][i] - P[b][i]) ** 2 for i in range(4))
        if d2 > best[0]: best = (d2, ('contact', a, 'contact', b))
    for j in range(n):
        d2 = sum((Fr(int(Y[j][i]), S) - P[a][i]) ** 2 for i in range(4))
        if d2 > best[0]: best = (d2, ('contact', a, 'point', j))
mx, arg = -1, None
for i in range(n - 1):
    d = ((Y[i + 1:] - Y[i]) ** 2).sum(1); k = int(np.argmax(d))
    if int(d[k]) > mx: mx, arg = int(d[k]), (i, i + 1 + k)
dpp = Fr(mx, S * S)
if dpp > best[0]: best = (dpp, ('point', arg[0], 'point', arg[1]))
D2, pair = best
assert D2 <= 1
dec = lambda q: Decimal(q.numerator) / Decimal(q.denominator)
out = {'set': sys.argv[1], 'r': str(r), 'D2': str(D2), 'D2_decimal': str(dec(D2))[:22], 'unit_pair_exists': D2 == 1, 'pair': pair,
       'r_normalised': str(r / D2), 'r_normalised_decimal': str(dec(r / D2))[:22]}
if len(sys.argv) > 2:
    t = Fr(sys.argv[2]); tD = dec(t * t / D2).sqrt()            # t / D, exact up to 40 digits; floor to 8 decimals
    out['t'] = str(t); out['t_over_D_floor8'] = str(tD.quantize(Decimal('1e-8'), rounding=ROUND_FLOOR))
print(json.dumps(out))
