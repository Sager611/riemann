"""Theorem L's own constants at larger delta (agent capture2): point evaluations of chords4/layer_bound.py's quantities()
on a grid of feasible (a, b, c) give LOWER bounds of the method's sups eps, rho1 and an UPPER bound of its inf mlow, hence a lower
bound of the value of Theorem L's bound 30 eps g(rho1/s0)/(g1 F(rho0)) if the method used exact sups. Point boxes, interval arithmetic."""
import math
import sys
sys.path.insert(0, "../chords4")
from iv import I
from layer_bound import quantities

S0 = math.sqrt(1 / 20)


def F(r):
    return r + math.sin(2 * r) / 2 - (math.cos(r) / math.sin(r)) ** 2 * (r - math.sin(2 * r) / 2)


for num in [42, 50, 60, 70, 80, 90, 101]:
    delta = I.exact(num, 10000)
    K = 4 * num / 10000
    n = 60
    eps_lo, rho_lo, mlow_hi = 0.0, 0.0, 1.0
    for i in range(n + 1):
        for j in range(n + 1 - i):
            for k in range(n + 1 - i - j):
                a, b, c = K * i / n, K * j / n, K * k / n
                q = quantities(((a, a), (b, b), (c, c)), delta)
                if not isinstance(q, dict) or q["slack"].lo < 0:
                    continue
                eps_lo = max(eps_lo, q["eps"].lo)
                rho_lo = max(rho_lo, q["rho1"].lo)
                mlow_hi = min(mlow_hi, q["mlow"].hi)
    g1 = math.sqrt(max(mlow_hi ** 2 - eps_lo ** 2, 0))
    rho0 = math.atan(g1 / (0.5 + eps_lo))
    x = rho_lo / S0
    cap = (1 - math.sqrt(1 - x * x)) / 2 if x < 1 else float("nan")
    val = 30 * eps_lo * cap / (g1 * F(rho0)) if x < 1 else float("inf")
    print(f"delta={num/10000:.4f} r={0.3+num/10000:.4f}: eps>={eps_lo:.5f} ({eps_lo/(num/10000):.2f} delta) rho1>={rho_lo:.5f} (rho1/s0>={x:.3f}) "
          f"mlow<={mlow_hi:.5f} g1<={g1:.5f} cap>={cap:.4f}  Theorem-L value >= {val:.3f}", flush=True)

