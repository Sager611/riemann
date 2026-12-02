import math
def eps(r, d):
    R = math.sqrt(r); Rp = math.sqrt(r - d * d); t = d + math.sqrt(1 - r + d * d); return (d + R - Rp) / (R + t)
T = 0.9027929687492343
for r in (0.3, 1/3, 0.35, 0.3556, 0.375):
    lo, hi = 0.0, math.sqrt(r) / 4 + 0.05
    for _ in range(80):
        m = (lo + hi) / 2
        if eps(r, m) < 1 - T: lo = m
        else: hi = m
    print(f"r={r:.4f}  boundary covered at best: d < {lo:.4f}   max d = sqrt(r)/4 = {math.sqrt(r)/4:.4f}   needed for complete: 1-eps*(r, sqrt(r)/4) = {1-eps(r, math.sqrt(r)/4):.4f}   15r/16 = {15*r/16:.4f}")
