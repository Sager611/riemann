"""verify5.py — independent exact verifier for falsify5.py outputs (agent low5). Usage: verify5.py F.json [...]"""
import sys, json
from fractions import Fraction as Fr
def F(s): return Fr(s)
for fn in sys.argv[1:]:
    J = json.load(open(fn)); R = F(J['R']); rule = J['rule']; c = J['cell'] - 1
    P = [[F(t) for t in p] for p in J['contacts']]; x = [F(t) for t in J['x']]; y = [F(t) for t in J['y']]
    X = P + [x, y]
    d2 = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v))
    ok = True
    ok &= all(sum(t * t for t in p) == R for p in P)
    ok &= all(d2(X[i], X[j]) <= 1 for i in range(7) for j in range(i + 1, 7))
    ok &= d2(x, y) == 1
    ok &= sum(t * t for t in x) < R and sum(t * t for t in y) < R
    ok &= Fr(3, 10) <= R <= Fr(3, 8)
    # weights of the centre: solve sum lam_a p_a = 0, sum lam = 1 by Cramer-free elimination
    M = [[P[a][i] for a in range(5)] + [Fr(0)] for i in range(4)] + [[Fr(1)] * 5 + [Fr(1)]]
    for col in range(5):
        piv = next(i for i in range(col, 5) if M[i][col] != 0); M[col], M[piv] = M[piv], M[col]
        for i in range(5):
            if i != col and M[i][col] != 0:
                f = M[i][col] / M[col][col]; M[i] = [M[i][j] - f * M[col][j] for j in range(6)]
    lam = [M[i][5] / M[i][i] for i in range(5)]
    ok &= all(l > 0 for l in lam) and sum(lam) == 1
    ok &= all(sum(lam[a] * P[a][i] for a in range(5)) == 0 for i in range(4))
    if rule == 'cc': w = [Fr(0)] * 5
    else:
        beta = Fr(rule.split(':')[1]); w = [beta * sum(1 - d2(P[a], P[b]) for b in range(5) if b != a) for a in range(5)]
    for v in (x, y):
        pw = [d2(v, P[a]) - w[a] for a in range(5)]
        ok &= all(pw[c] < pw[j] for j in range(5) if j != c)
    print(fn, 'VERIFIED' if ok else 'FAILED', 'R =', float(R), 'rule', rule, 'cell', c + 1, 'lam_min', float(min(lam)))
