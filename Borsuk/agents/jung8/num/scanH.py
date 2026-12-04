#!/usr/bin/env python3
"""jung8: float scan of the pointwise reduction bound Phi_H (cert_H.py) to locate where it is >= 0.  Usage: scanH.py tau N seed"""
import sys, json, numpy as np
tau, NS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
def A(t): return (10 - 2 * t - 8 * t * t) / 9
def phi(t, h, u, v, p):
    if h < (1 - t) / 9 - 1e-15 or 2 * h > A(t) or p < (1 - u) / 9 or p > (1 - u) / 9 + tau or v < -p / 7 or 2 * v > A(u): return None
    W = min(np.sqrt(2 * (A(t) - 2 * h)), max(min(k * t, (8 - k) * h) for k in range(1, 8)))
    W2 = min(np.sqrt(2 * (A(u) - 2 * v)), max(min(k * u, p + (7 - k) * max(v, 0)) for k in range(1, 8)))
    X = min(u * W, h * W2) + min(t * W2, max(v, p) * W)
    return 18 * X + 2 - 16 * t * u - 2 * (t + u) - 18 * (h + v)
best = []
for i in range(NS):
    t, u = rng.uniform(0, 1, 2)
    h = rng.uniform((1 - t) / 9, max((1 - t) / 9, A(t) / 2))
    p = rng.uniform((1 - u) / 9, (1 - u) / 9 + tau)
    v = rng.uniform(-p / 7, A(u) / 2)
    f = phi(t, h, u, v, p)
    if f is not None: best.append((f, t, h, u, v, p))
best.sort(reverse=True)
# local refine top 20 by coordinate search
def refine(z):
    z = list(z[1:]); f0 = phi(*z); step = 0.02
    while step > 1e-7:
        imp = False
        for i in range(5):
            for s in (step, -step):
                zz = list(z); zz[i] += s; f = phi(*zz)
                if f is not None and f > f0: z, f0, imp = zz, f, True
        if not imp: step /= 2
    return f0, z
out = [refine(b) for b in best[:20]]
out.sort(key=lambda r: -r[0])
for f, z in out[:5]: print(json.dumps({'phi': round(f, 6), 't,h,u,v,p': [round(x, 5) for x in z]}))
