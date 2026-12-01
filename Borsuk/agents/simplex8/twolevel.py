#!/usr/bin/env python3
"""simplex8: two-level outer-boundary points x_S (lam = s_k on S, -r_k off S, |S| = k) in dimension n (N = n+1 coords).
Prints s_k, r_k and |x_S - x_T| for all (k, l, m = |S cap T|), marking > 1 (incompatible) and = 1."""
import sys, math, json
n = int(sys.argv[1]); N = n + 1
sr = {}
for k in range(1, N):
    # s = (1 + (N-k) r)/k ; k s^2 + (N-k) r^2 = 1 - 2r
    a = (N - k) ** 2 / k + (N - k); b = 2 * (N - k) / k + 2; c = 1 / k - 1
    r = (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a); s = (1 + (N - k) * r) / k
    sr[k] = (s, r)
print('k: s_k, r_k ->', {k: (round(v[0], 4), round(v[1], 4)) for k, v in sr.items()})
rows = []
for k in range(2, N):
    for l in range(k, N):
        for m in range(max(0, k + l - N), min(k, l) + 1):
            sk, rk = sr[k]; sl, rl = sr[l]
            D2 = m * (sk - sl) ** 2 + (k - m) * (sk + rl) ** 2 + (l - m) * (rk + sl) ** 2 + (N - k - l + m) * (rk - rl) ** 2
            dist = math.sqrt(D2 / 2)
            if dist > 0.97: rows.append((k, l, m, round(dist, 4)))
print('pairs (k,l,m,dist) with dist > 0.97 (m >= 1 means a common cell exists):')
for r in rows: print(r, 'INCOMPATIBLE' if r[3] > 1 + 1e-12 else ('UNIT' if abs(r[3] - 1) < 1e-9 else ''))
