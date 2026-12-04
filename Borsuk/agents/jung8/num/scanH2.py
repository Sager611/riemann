#!/usr/bin/env python3
"""jung8: float scan of the improved pointwise bound for Lemma H cross pairs:
|lam-mu|^2 - 2 <= (8/9)(t-u)^2 + min(Qx + Qy + 2X, (sqrt Qx + sqrt Qy)^2) - 2,
Qx = A(t) - 2h, Qy = min(A(u) - 2v, B2(u,v,p)), B2 = p^2 + max{|w|^2 : w in [-v,u]^7, sum w = p}.
Usage: scanH2.py tau N seed"""
import sys, json, numpy as np
tau, NS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
def A(t): return (10 - 2 * t - 8 * t * t) / 9
def B2(u, v, p):
    lo, hi = -v, u
    if lo > hi + 1e-15: return None
    best = None
    for k in range(7):                      # k coords at hi, 6-k at lo, one free c
        c = p - k * hi - (6 - k) * lo
        if lo - 1e-12 <= c <= hi + 1e-12:
            val = k * hi * hi + (6 - k) * lo * lo + c * c
            best = val if best is None else max(best, val)
    return None if best is None else p * p + best
def bound(t, h, u, v, p):
    if h < (1 - t) / 9 - 1e-15 or 2 * h > A(t) or p < (1 - u) / 9 or p > (1 - u) / 9 + tau or v < -p / 7 or 2 * v > A(u): return None
    b2 = B2(u, v, p)
    if b2 is None: return None
    Qx = A(t) - 2 * h; Qy = min(A(u) - 2 * v, b2)
    W = min(np.sqrt(2 * Qx), max(min(k * t, (8 - k) * h) for k in range(1, 8)))
    W2 = min(np.sqrt(2 * (A(u) - 2 * v)), max(min(k * u, p + (7 - k) * max(v, 0)) for k in range(1, 8)))
    X = min(u * W, h * W2) + min(t * W2, max(v, p) * W)
    return (8 / 9) * (t - u) ** 2 + min(Qx + Qy + 2 * X, (np.sqrt(Qx) + np.sqrt(Qy)) ** 2) - 2
best = []
for i in range(NS):
    t, u = rng.uniform(0, 1, 2)
    h = rng.uniform((1 - t) / 9, max((1 - t) / 9, A(t) / 2))
    p = rng.uniform((1 - u) / 9, (1 - u) / 9 + tau)
    v = rng.uniform(-p / 7, A(u) / 2)
    f = bound(t, h, u, v, p)
    if f is not None: best.append((f, t, h, u, v, p))
best.sort(reverse=True)
def refine(z):
    z = list(z[1:]); f0 = bound(*z); step = 0.02
    while step > 1e-8:
        imp = False
        for i in range(5):
            for s in (step, -step):
                zz = list(z); zz[i] += s; f = bound(*zz)
                if f is not None and f > f0: z, f0, imp = zz, f, True
        if not imp: step /= 2
    return f0, z
# also start from the critical neighbourhood
starts = best[:30] + [(0, 0.25, 0.25, 0.25, 0.25, min(0.25, 1/12 + tau))]
out = [refine(b) for b in starts]
out.sort(key=lambda r: -r[0])
for f, z in out[:6]: print(json.dumps({'bound': round(f, 6), 't,h,u,v,p': [round(x, 5) for x in z]}))
