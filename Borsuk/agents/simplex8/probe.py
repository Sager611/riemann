import numpy as np, sys, json
A = lambda t: (10 - 2 * t - 8 * t * t) / 9
def N(t, d): return min(np.sqrt(2 * (A(t) - 2 * d)), 8 * t * d / (t + d))
def Phi2(t, d, tp, dp):
    n, npr = N(t, d), N(tp, dp)
    return 18 * (min(tp * n, d * npr) + min(t * npr, dp * n)) + 2 - 16 * t * tp - 2 * t - 2 * tp - 18 * (d + dp)
dvec = np.array([1, -2/3, -1, 2/3])
for eps in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3]:
    p = 0.25 + eps * dvec; m = 0.25 - eps * dvec
    print(eps, Phi2(*p), Phi2(*m))
# random directions near the degenerate one
rng = np.random.default_rng(0); worst = -1
for _ in range(200000):
    d = dvec + rng.normal(size=4) * 0.3
    eps = 10 ** rng.uniform(-4, -1)
    v = Phi2(*(0.25 + eps * d)) / eps ** 2
    if v > worst: worst = v; arg = (d.tolist(), eps)
print('max Phi2/eps^2 near degenerate dir', worst, arg)
