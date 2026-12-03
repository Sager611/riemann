#!/usr/bin/env python3
"""crit5: T-interval on which a lock-everything certificate stays valid: G_T(Y) (edges d > T) is the same graph for all T with
T^2 in [d_i^2, d_{i+1}^2), d_i^2 = largest squared pair distance of Y that is <= T^2, d_{i+1}^2 = smallest one > T^2 (exact).
Usage: tinterval.py full.json kpeel_out.json"""
import json, sys, math
from fractions import Fraction as F
D = json.load(open(sys.argv[1])); C = json.load(open(sys.argv[2]))
P = [[F(t) for t in p] for p in D["points"]]; Y = C["indices"]; T2 = F(C["T"]) ** 2
d2 = sorted({sum((P[x][k] - P[y][k]) ** 2 for k in range(4)) for i, x in enumerate(Y) for y in Y[i + 1:]})
lo = max(x for x in d2 if x <= T2); hi = min(x for x in d2 if x > T2)
print("T =", C["T"], " valid for T^2 in [%.9f, %.9f)  i.e. T in [%.6f, %.6f) (decimals approximate)" % (float(lo), float(hi), math.sqrt(float(lo)), math.sqrt(float(hi))))
if "--exact" in sys.argv:
    print("  exact: T^2 in [", lo, ",", hi, ")")
    # rational lower bound for sqrt(hi): largest k/10^6 with (k/10^6)^2 < hi
    k = int(math.isqrt(int(hi * 10 ** 12)))
    while F(k + 1, 10 ** 6) ** 2 < hi:
        k += 1
    while F(k, 10 ** 6) ** 2 >= hi:
        k -= 1
    print("  rational: T < %d/10^6 implies T^2 < hi (checked exactly: (%d/10^6)^2 < hi)" % (k, k))
