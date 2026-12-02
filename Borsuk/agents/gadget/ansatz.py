#!/usr/bin/env python3
"""ansatz.py — symmetric 3-cover gadget in R^8: E = unit K_6 (centred simplex in U = R^5), C = regular pentagram on a
latitude circle of the S^2 link (centre g_C = (0,0,h), h^2 = Hh = (5 + 6 sqrt5)/60, radius^2 r2 = (5 - sqrt5)/10),
w_i = a_i + mu * g_C (adjacent to all of C), a_i with simplex coordinates t^i (t_l = <a_i, e_l>):
  t^1 = (k,k,x,x,y,y), t^2 = (y,y,k,k,x,x), t^3 = (x,x,y,y,k,k),  k = mu*Hh - 1/12 (E-contact value), x + y = -k,
  x^2 + y^2 = N_a/4 - k^2, N_a = R2 + Hh (2 mu - mu^2)   (R2 = 5/12).
Constraints: x, y >= k (strict: non-contacts), |w_i - w_j|^2 = 4[(k-y)^2 + (x-k)^2 + (y-x)^2] < 1.
Scans mu, prints feasible range and the best (smallest) max |w_i w_j|."""
import math, json
s5 = math.sqrt(5)
Hh = (5 + 6 * s5) / 60; R2 = 5 / 12
best = None; feas = []
for i in range(1, 40001):
    mu = -2 + 4 * i / 40000
    k = mu * Hh - 1 / 12
    Na = R2 + Hh * (2 * mu - mu * mu)
    D = Na / 2 - 3 * k * k
    if D < 0 or Na < 0: continue
    sq = math.sqrt(D)
    for sgn in (1, -1):
        x = (-k + sgn * sq) / 2; y = -k - x
        if x <= k + 1e-9 or y <= k + 1e-9: continue
        wd = 4 * ((k - y) ** 2 + (x - k) ** 2 + (y - x) ** 2)
        if wd < 1:
            feas.append((mu, x, y, wd))
            if best is None or wd < best[3]: best = (mu, x, y, wd, k)
print(json.dumps({'feasible samples': len(feas), 'mu range': [min(f[0] for f in feas), max(f[0] for f in feas)] if feas else None,
                  'best (mu, x, y, |ww|^2, kappa)': best}))
