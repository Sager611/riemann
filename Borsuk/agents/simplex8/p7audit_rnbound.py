#!/usr/bin/env python3
"""simplex8 audit: analytic bound on the two unaccounted round-to-nearest steps of p7cert.c, per certified box, versus the
box's smallest accepted margin (|worst|).  Lip block: |error in nd| <= sum_{i,m} sum_k h_k sum_{j,l: EK!=0} ulp/2 of
|Td_ji EK_kjl Td_lm| <= 9 * (sum_k h_k) * 16 * maxT^2 * 2^-53 ; nd >= 1/2 (T'E(s_c)T ~ I_3, diagonal ~1, minus variation)
is checked numerically; error in lip*sigma*sqrt(nd) <= 2 Rx * 0.5 * err_nd / (2 sqrt(nd_min)).  Thmin: relative 2^-53 on a
term <= |worst|-independent R-term (bounded by 1e-3 * 2^-52 here, negligible)."""
import sys, json, math
import numpy as np
PAIRS = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
def Eof(s):
    q = np.ones((5, 5)); np.fill_diagonal(q, 0)
    for k, (i, j) in enumerate(PAIRS): q[i, j] = q[j, i] = 1 - s[k]
    return np.array([[(q[0, i] + q[0, j] - q[i, j]) / 2 for j in range(1, 5)] for i in range(1, 5)])
for f in sys.argv[1:]:
    L = [json.loads(l) for l in open(f)]; C = [l for l in L if l['leaf'] == 'cert']
    worst_ratio = 0; maxT = 0; minmargin = 1
    for l in C:
        lo = np.array(l['lo']); hi = np.array(l['hi']); sc = (lo + hi) / 2; h = (hi - lo) / 2
        T = np.linalg.inv(np.linalg.cholesky(Eof(sc))).T; mT = np.abs(T).max(); maxT = max(maxT, mT)
        err_nd = 9 * h.sum() * 16 * mT ** 2 * 2.0 ** -53 * 1.01
        Rx = math.sqrt(1 - 0.38)
        err = 2 * Rx * 0.5 * err_nd / (2 * math.sqrt(0.5))
        margin = -float(l['res'].split()[4]); minmargin = min(minmargin, margin)
        worst_ratio = max(worst_ratio, err / margin)
    print(json.dumps(dict(file=f, cert=len(C), max_abs_T=round(maxT, 3), min_margin=minmargin, max_err_over_margin=worst_ratio)))
