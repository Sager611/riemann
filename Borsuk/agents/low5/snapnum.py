import math
for r in (0.3, 1/3, 0.35, 0.375):
    R = math.sqrt(r)
    out = []
    for d in (0.001, 0.01, 0.03, 0.05, 0.1):
        Rp = math.sqrt(r - d*d); t = d + math.sqrt(1 - r + d*d)
        eps = (d + R - Rp) / (R + t)
        chk = abs(d - eps*t) + (1 - eps)*R - Rp
        out.append((d, round(eps, 5), round(eps/d, 4), f"{chk:.1e}"))
    print(round(r,4), round(1/(R+math.sqrt(1-r)),4), out)
# delta0 for T0
for T0 in (0.9, 0.95, 0.97, 0.99):
    for r in (0.3, 1/3, 0.375):
        R = math.sqrt(r); lo, hi = 0.0, math.sqrt(r - 0.25)
        for _ in range(60):
            d = (lo+hi)/2; Rp = math.sqrt(r-d*d); t = d + math.sqrt(1-r+d*d); eps = (d+R-Rp)/(R+t)
            if eps < 1 - T0: lo = d
            else: hi = d
        print('T0', T0, 'r', round(r,4), 'delta0', round(lo,4))
