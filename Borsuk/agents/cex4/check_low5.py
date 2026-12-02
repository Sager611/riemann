#!/usr/bin/env python3
"""cex4: independent re-check of low5's exact five-contact adversary sets (Borsuk/agents/low5/exact/*.json, format in its README),
written without reading low5's verifier.  Exact part (Python integers / Fractions): contacts on |p|^2 = R, pairwise <= 1, o = sum
lambda_a p_a with all lambda_a > 0 (exact linear solve); points strictly inside the ball; all point-point (int64, exact) and
point-contact (Fractions) squared distances <= 1.  Numerical part: E_T = expected number of closed cells of a Haar central simplex
fan (closed-form simplex, QR with sign fix) holding a pair at distance >= T.  Usage: check_low5.py FILE NFAN SEED [T ...]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
f, NF, SEED = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); Ts = [float(t) for t in sys.argv[4:]] or [0.999, 0.99]
D = json.load(open(f)); R = Fr(D['R']); S = int(D['SCALE'])
P = [[Fr(t) for t in p] for p in D['contacts']]; Yi = np.array(D['points'], dtype=np.int64)
ok = True
for p in P:
    if sum(t * t for t in p) != R: ok = False; print('contact not on sphere')
for a in range(5):
    for b in range(a + 1, 5):
        if sum((P[a][i] - P[b][i]) ** 2 for i in range(4)) > 1: ok = False; print('contact pair > 1', a, b)
# lambda: sum lambda_a p_a = 0, sum lambda_a = 1  (5x5 exact Gauss)
M = [[P[a][i] for a in range(5)] + [Fr(0)] for i in range(4)] + [[Fr(1)] * 5 + [Fr(1)]]
for c in range(5):
    piv = next(r for r in range(c, 5) if M[r][c] != 0); M[c], M[piv] = M[piv], M[c]
    for r in range(5):
        if r != c and M[r][c] != 0:
            fac = M[r][c] / M[c][c]; M[r] = [M[r][j] - fac * M[c][j] for j in range(6)]
lam = [M[i][5] / M[i][i] for i in range(5)]
if min(lam) <= 0: ok = False
print('lambda', [float(l) for l in lam], 'all > 0:', min(lam) > 0)
# points strictly inside: |y|^2 < R  <=>  sum y_i^2 * den < num * S^2
n2 = [sum(int(v) * int(v) for v in row) for row in Yi]
inside = all(m * R.denominator < R.numerator * S * S for m in n2); ok &= inside; print('points', len(Yi), 'strictly inside ball:', inside)
# point-point exact (int64: |diff| < 2^30 so squares sum < 2^62)
assert np.abs(Yi).max() < 2 ** 29
worst = 0
for s in range(0, len(Yi), 200):
    Dd = ((Yi[s:s + 200, None, :] - Yi[None, :, :]) ** 2).sum(2); worst = max(worst, int(Dd.max()))
pp = worst <= S * S; ok &= pp; print('max point-point dist^2 * S^2 =', worst, '<= S^2 =', S * S, ':', pp, ' (max dist %.12f)' % np.sqrt(worst / S / S))
# point-contact exact
pc = 0
for row in D['points']:
    y = [Fr(int(v), S) for v in row]
    for p in P:
        d2 = sum((y[i] - p[i]) ** 2 for i in range(4))
        if d2 > 1: ok = False
        pc = max(pc, d2)
print('max point-contact dist^2 =', float(pc), '<= 1:', pc <= 1)
print('EXACT ADMISSIBILITY:', 'VERIFIED' if ok else 'FAILED', ' r =', float(R))
# numerical E_T
X = np.vstack([np.array([[float(t) for t in p] for p in P]), Yi / S]); rng = np.random.default_rng(SEED)
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
G = X @ X.T; nn = np.diag(G).copy(); D2 = nn[:, None] + nn[None] - 2 * G
for T in Ts:
    I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1)); tot = 0; good = 0
    for _ in range(NF):
        Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); Q = Qh * np.sign(np.diag(Rh)); c = np.argmax(X @ (V5 @ Q.T).T, 1)
        m = c[I] == c[J]; k = len(np.unique(c[I][m])); tot += k; good += k == 0
    print('T %.4f far pairs %d  E_T %.4f +- %.4f  P(good) %.3f' % (T, len(I), tot / NF, np.sqrt(tot / NF / NF), good / NF))
