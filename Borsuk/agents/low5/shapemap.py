"""shapemap.py — which five-contact shapes SNAP removes for a given PROVED four-contact margin (agent low5).
Corollary SNAP5: F = nearest facet T_m, d = dist(o, ∂Δ) = min_m λ_m h_m; K splits if ε*(r, d) < 1 − 𝒯(r − d²), 𝒯(ρ) = sup of t(J) over
diameter-1 sets J with a 3-/4-contact representation and r_J ≥ ρ. For ρ > 1/3 only 4-contact sets exist, so a PROVED four-contact
margin η₄ valid for all r_J ≥ ρ₀ (e.g. T4: ρ₀ = 0.369) removes every five-contact shape with r − d² ≥ ρ₀ and ε*(r, d) < η₄.
Prints (A) the needed margin ε*(r, d) on a grid, (B) the removal cutoff d < δ(η, r) for given margins. Exact arithmetic not needed:
ε* is increasing in d (checked on the grid) and the cutoffs are reported rounded DOWN to 1e-4 after a bisection with a safety check."""
import math, sys, json
def eps(r, d):
    R = math.sqrt(r); Rp = math.sqrt(r - d * d); t = d + math.sqrt(1 - r + d * d); return (d + R - Rp) / (R + t)
def cutoff(r, eta, rho0):
    # largest d with eps(r, d) < eta and r - d^2 >= rho0 (eps increasing in d)
    dmax = min(math.sqrt(r) / 4, math.sqrt(max(r - rho0, 0)))
    if dmax <= 0 or eps(r, 1e-12) >= eta: return 0.0
    lo, hi = 0.0, dmax
    if eps(r, hi) < eta: return math.floor(hi * 1e4) / 1e4
    for _ in range(80):
        mid = (lo + hi) / 2
        if eps(r, mid) < eta: lo = mid
        else: hi = mid
    c = math.floor(lo * 1e4) / 1e4; assert eps(r, c) < eta; return c
rs = [0.30, 0.31, 0.32, 1 / 3, 0.345, 0.36, 0.369, 0.37, 77 / 208, 0.3727, 0.375]
ds = [0.005, 0.01, 0.02, 0.03, 0.0412, 0.05, 0.07, 0.10, 0.12]
print('(A) needed four-contact margin η = ε*(r, d) [and the radius r − d² from which it must hold]')
print('| r \\ d | ' + ' | '.join(str(d) for d in ds) + ' | d_max = √r/4 |'); print('|' + '---|' * (len(ds) + 2))
for r in rs:
    row = []
    for d in ds:
        row.append(f'{eps(r, d):.4f} [{r - d * d:.4f}]' if d <= math.sqrt(r) / 4 else '—')
    print(f'| {r:.4f} | ' + ' | '.join(row) + f' | {math.sqrt(r) / 4:.4f} (ε* {eps(r, math.sqrt(r) / 4):.4f}) |')
# monotonicity check
for r in rs:
    prev = -1
    for k in range(1, 2001):
        d = k * (math.sqrt(r) / 4) / 2000; e = eps(r, d); assert e > prev; prev = e
etas = [float(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [0.002, 0.004, 0.008, 0.0156, 0.03, 0.05]
rho0 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.369
print(f'\n(B) removed shapes: d < δ(η, r) [requires r − d² ≥ ρ₀ = {rho0}]')
print('| r \\ η | ' + ' | '.join(str(e) for e in etas) + ' |'); print('|' + '---|' * (len(etas) + 1))
for r in rs:
    print(f'| {r:.4f} | ' + ' | '.join(f'{cutoff(r, e, rho0):.4f}' for e in etas) + ' |')
