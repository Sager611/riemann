#!/usr/bin/env python3
"""Sanity checks for Theorem C (theorem_C.md).  Numerical/interval; the proof itself is by hand.
1. sin(pi/14) > 2/15 in interval arithmetic; the bound chain (1/9)/(5/6) = 2/15 in exact rationals.
2. Lemma Z identity on random data.
3. Block bound: random eps >= 0 on a K8 (two blocks) with sum <= 1/18: ||G_i^{-1/2} C G_j^{-1/2}|| <= 2/15.
4. Family C_n[K_m] in R^{2m}: table of (k, m) where sqrt(m) sigma/(1 - (1+sqrt m) sigma) < sin(pi/(2n)), sigma = 1/(2(2m+1)),
   and m > k (Lemma K), m >= k + 1 (counterexample candidate)."""
import json, numpy as np
from fractions import Fraction as F
from mpmath import iv, mpf
iv.prec = 120
out = {}
s14 = iv.sin(iv.pi / 14)
out['sin(pi/14) interval'] = str(s14); out['sin(pi/14) > 2/15'] = bool(s14.a > mpf(2) / 15)
out['bound exact'] = str(F(1, 9) / F(5, 6))
rng = np.random.default_rng(0)
# 2. Lemma Z
d = 8; x = rng.normal(size=(12, d)); o = rng.normal(size=d); R2 = 0.4
eps = R2 - np.sum((x - o) ** 2, 1)
z = np.hstack([np.sqrt(2) * (x - o), np.full((12, 1), np.sqrt(1 - 2 * R2))])
lhs = z @ z.T; D2 = np.sum((x[:, None] - x[None]) ** 2, 2)
out['LemmaZ max err'] = float(np.max(np.abs(lhs - (1 - D2 - eps[:, None] - eps[None, :]))))
# 3. block bound
worst = 0.0
for t in range(200000):
    e = rng.exponential(size=8) * (rng.random(8) < rng.random())
    if e.sum() == 0: continue
    e = e / e.sum() * (1 / 18) * rng.random() ** 0.2
    a, b = e[:4], e[4:]; one = np.ones(4)
    Gi = np.eye(4) - np.outer(a, one) - np.outer(one, a); Gj = np.eye(4) - np.outer(b, one) - np.outer(one, b)
    C = -(np.outer(a, one) + np.outer(one, b))
    wi, vi = np.linalg.eigh(Gi); wj, vj = np.linalg.eigh(Gj)
    Hi = vi @ np.diag(wi ** -0.5) @ vi.T; Hj = vj @ np.diag(wj ** -0.5) @ vj.T
    worst = max(worst, np.linalg.norm(Hi @ C @ Hj, 2))
out['block bound worst (random, 2e5 samples)'] = worst; out['<= 2/15'] = bool(worst <= 2 / 15)
# 4. family table
rows = []
for k in range(1, 13):
    n = 2 * k + 1; thr = iv.sin(iv.pi / (2 * n))
    ok_m = []
    for m in range(k + 1, 60):
        sig = mpf(1) / (2 * (2 * m + 1)); sm = iv.sqrt(m)
        beta = sm * sig / (1 - (1 + sm) * sig)
        if beta.b < thr.a: ok_m.append(m)
    rows.append({'n': n, 'k': k, 'threshold': float(thr.a), 'excluded m in [k+1,59]': (ok_m[0], ok_m[-1], len(ok_m)) if ok_m else None, 'all m>=k+1 up to 59': len(ok_m) == 59 - k})
out['family C_n[K_m] in R^{2m}'] = rows
print(json.dumps(out, indent=1, default=str))
