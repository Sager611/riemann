
from mpmath import mp, mpf, sqrt
mp.dps = 30
top = lambda m: mpf(m - 1) / (2 * m)
def eps(r, d):
    R = sqrt(r); Rp = sqrt(r - d * d); t = d + sqrt(1 - r + d * d); return (d + R - Rp) / (R + t)
print("X_{m->k}(top) = 1 - eps*(top(m), sqrt(top(m) - top(k)))")
for m in range(4, 9):
    row = []
    for k in range(3, m):
        d = sqrt(top(m) - top(k)); row.append("k=%d: %.6f" % (k, float(1 - eps(top(m), d))))
    print("m=%d  " % m + "  ".join(row))
print("sqrt(2/3) =", sqrt(mpf(2)/3))
print("X_{5->3}(top) - sqrt(2/3) =", 1 - eps(top(5), sqrt(top(5) - top(3))) - sqrt(mpf(2)/3))
