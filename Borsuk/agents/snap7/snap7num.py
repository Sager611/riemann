#!/usr/bin/env python3
"""snap7: numerics for Lemma SNAP(n) in R^7 (rows m = 3..8). Numerical (floats + mpmath roots); exact bounds in snap7cert.py.
eps*(r, d) = (d + R - R')/(R + t), R = sqrt r, R' = sqrt(r - d^2), t = d + sqrt(1 - r + d^2).
X_m(r) = 1 - eps*(r, R/(m-1)): margin of row m-1 needed for the COMPLETE reduction of row m at radius r.
delta0(T, r): root of eps*(r, d) = 1 - T (degenerate part {d < delta0} of row m splits given row m-1 margin T)."""
import math
from mpmath import mp, mpf, sqrt, findroot
mp.dps = 30
r0 = (5 - math.sqrt(15)) / 4          # r0(7), LOW
top = lambda m: (m - 1) / (2 * m)
def eps(r, d):
    r, d = mpf(r), mpf(d); R = sqrt(r); Rp = sqrt(r - d * d); t = d + sqrt(1 - r + d * d)
    return (d + R - Rp) / (R + t)
def window(r, d):
    e = eps(r, d); lo = r - d * d; return lo, lo / (1 - e) ** 2
def delta0(T, r, cap):
    f = lambda d: eps(r, d) - (1 - T)
    if f(cap) <= 0: return mpf(cap)
    a, b = mpf(0), mpf(cap)
    for _ in range(200):
        c = (a + b) / 2
        if f(c) > 0: b = c
        else: a = c
    return a
grid = lambda a, b, N: [a + (b - a) * i / N for i in range(N + 1)]
print("r0(7) = %.6f" % r0)
print("\n# Complete reduction of row m to row m-1: X_m(r) = 1 - eps*(r, R/(m-1)); window of J at d = R/(m-1)")
for m in range(4, 9):
    rs = grid(r0, top(m), 400); X = [1 - eps(r, math.sqrt(r) / (m - 1)) for r in rs]
    mono = all(X[i] >= X[i + 1] for i in range(len(X) - 1))
    lo, hi = window(top(m), math.sqrt(top(m)) / (m - 1))
    print("m=%d  r in [%.4f, %.4f]: X_m(r0) = %.5f  X_m(top) = %.5f  min = %.5f  decreasing in r: %s  | top window r_J in [%.5f, %.5f] (top(m-1) = %.5f)" % (
        m, r0, top(m), X[0], X[-1], min(X), mono, lo, min(hi, top(m - 1)), top(m - 1)))
print("\n# ratio eps*/d as d -> 0 (= 1/(R + sqrt(1-r))) and eps*/d at d = R/(m-1)")
for r in [r0, 0.3, 1/3, 3/8, 2/5, 5/12, 3/7, 7/16]:
    R = math.sqrt(r); print("r=%.4f  lim eps/d = %.4f" % (r, 1 / (R + math.sqrt(1 - r))))
print("\n# delta0(T) per row: uniform over r in [r_lo, top(m)] (min over r), capped by R/(m-1); weight cutoff w0 = delta0/(R + delta0)")
for m in range(4, 9):
    for rlo in [r0, 0.30, 1/3]:
        if rlo >= top(m): continue
        rs = grid(rlo, top(m), 120)
        for T in [0.85, 0.90, 0.95, 0.97, 0.99]:
            vals = [(delta0(T, r, math.sqrt(r) / (m - 1)), r) for r in rs]
            dmin, rarg = min(vals); full = all(v >= math.sqrt(r) / (m - 1) - 1e-15 for v, r in vals)
            w = min(float(v) / (math.sqrt(r) + float(v)) for v, r in vals)
            print("m=%d r>=%.4f T=%.2f: delta0 = %.5f (at r=%.4f)%s  w0 = %.5f" % (m, rlo, T, float(dmin), rarg, "  [COMPLETE]" if full else "", w))
print("\n# Compounded chain at the row tops (regular simplices): row 8 -> 7 -> ... -> 3")
P = 1.0
for m in range(8, 3, -1):
    x = float(1 - eps(top(m), math.sqrt(top(m)) / (m - 1))); P *= x
    print("m=%d: X_m(top) = %.5f   product down to row %d: %.5f" % (m, x, m - 1, P))
print("\n# eps* monotonicity: increasing in d, decreasing in r (grid check)")
bad = 0
for r in grid(r0, 7/16, 60):
    ds = grid(0, math.sqrt(r) / 3, 60); e = [eps(r, d) for d in ds]
    bad += sum(e[i] > e[i + 1] for i in range(len(e) - 1))
for d in grid(0, 0.18, 40):
    rs = grid(max(r0, 1/4 + d * d + 1e-9), 7/16, 60); e = [eps(r, d) for r in rs]
    bad += sum(e[i] < e[i + 1] for i in range(len(e) - 1))
print("violations:", bad)
