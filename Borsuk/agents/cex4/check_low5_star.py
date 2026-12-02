#!/usr/bin/env python3
"""cex4: independent exact re-check of low5's E_1 adversaries (exact unit pairs; low5/exact/star*.json), written without reading
low5's scripts.  Exact (Python big integers): contacts on |p|^2 = R, lambda > 0, points strictly inside, ALL pairwise squared
distances <= 1, listed unit pairs exactly 1 (and no other pair exactly 1 apart besides contact pairs).  Numerical: E_1 = expected
number of closed cells of a Haar central simplex fan holding a pair at distance exactly 1.  Usage: check_low5_star.py FILE NFAN SEED"""
import sys, json, numpy as np
from fractions import Fraction as Fr
f, NF, SEED = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); D = json.load(open(f)); R = Fr(D['R'])
pts = [[Fr(t) for t in p] for p in D['contacts']] + [[Fr(t) for t in p] for p in D['points']]
nC = len(D['contacts']); n = len(pts)
def common(p):
    den = 1
    for t in p: den = den * t.denominator // np.gcd(den, t.denominator) if False else den * t.denominator // __import__('math').gcd(den, t.denominator)
    return [int(t * den) for t in p], den
CP = [common(p) for p in pts]
ok = all(sum(t * t for t in pts[a]) == R for a in range(nC)); print('contacts on sphere:', ok)
inside = all(sum(t * t for t in pts[a]) < R for a in range(nC, n)); print('points strictly inside:', inside); ok &= inside
unit = set(); over = 0; near = 0.0
for a in range(n):
    na, da = CP[a]
    for b in range(a + 1, n):
        nb, db = CP[b]; num = sum((x * db - y * da) ** 2 for x, y in zip(na, nb)); den = (da * db) ** 2
        if num > den: over += 1
        elif num == den: unit.add((a, b))
        else: near = max(near, num / den)
listed = set(tuple(sorted(p)) for p in D['unit_pairs'])
print('pairs > 1:', over, ' exact unit pairs found:', len(unit), ' listed:', len(listed), ' listed ⊆ found:', listed <= unit,
      ' extra unit pairs (not listed):', sorted(unit - listed)[:10], ' max non-unit dist^2: %.10f' % near)
ok &= over == 0 and listed <= unit
# lambda > 0
import itertools
M = [[pts[a][i] for a in range(nC)] + [Fr(0)] for i in range(4)] + [[Fr(1)] * nC + [Fr(1)]]
for c in range(nC):
    piv = next(r for r in range(c, nC) if M[r][c] != 0); M[c], M[piv] = M[piv], M[c]
    for r in range(nC):
        if r != c and M[r][c] != 0:
            fac = M[r][c] / M[c][c]; M[r] = [M[r][j] - fac * M[c][j] for j in range(nC + 1)]
lam = [M[i][nC] / M[i][i] for i in range(nC)]; print('lambda > 0:', min(lam) > 0, [round(float(l), 4) for l in lam]); ok &= min(lam) > 0
print('EXACT:', 'VERIFIED' if ok else 'FAILED', ' r =', float(R), ' points', n)
X = np.array([[float(t) for t in p] for p in pts]); U = np.array(sorted(unit)); rng = np.random.default_rng(SEED)
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))]); tot = 0; good = 0
for _ in range(NF):
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); Q = Qh * np.sign(np.diag(Rh)); c = np.argmax(X @ (V5 @ Q.T).T, 1)
    m = c[U[:, 0]] == c[U[:, 1]]; k = len(np.unique(c[U[:, 0]][m])); tot += k; good += k == 0
print('E_1 %.4f +- %.4f  P(good) %.3f  (%d fans)' % (tot / NF, np.sqrt(tot / NF / NF), good / NF, NF))
