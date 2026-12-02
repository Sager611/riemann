import math
def eps(r, d):
    R = math.sqrt(r); Rp = math.sqrt(r - d * d); t = d + math.sqrt(1 - r + d * d); return (d + R - Rp) / (R + t)
print('five contacts: d <= R lam_min/(1-lam_min) <= R/4')
worst = 0
for r in [0.3, 0.31, 1/3, 0.35, 0.375, 0.3795, 0.39, 0.4]:
    R = math.sqrt(r); e = eps(r, R / 4); worst = max(worst, e)
    print(f"  r={r:.4f} R/4={R/4:.5f} eps*={e:.5f} T0<{1-e:.5f} rho=r-d^2={r - R*R/16:.5f}")
print('  max eps* over r in [0.3,0.4]:', max(eps(0.3 + 0.1 * k / 1000, math.sqrt(0.3 + 0.1 * k / 1000) / 4) for k in range(1001)))
print('four contacts (tetrahedron in a 3-space, o its circumcentre): d <= R lam_min/(1-lam_min) <= R/3')
for r in [0.3, 1/3, 0.35, 0.369, 0.375]:
    R = math.sqrt(r); e = eps(r, R / 3)
    print(f"  r={r:.4f} R/3={R/3:.5f} eps*={e:.5f} T0<{1-e:.5f} rho={r - R*R/9:.5f}")
print('naive/proposed ratio (R+sqrt(1-r))/(1-R):', [round((math.sqrt(r) + math.sqrt(1 - r)) / (1 - math.sqrt(r)), 3) for r in (0.3, 1/3, 0.375)])
for T0 in (0.9, 0.95, 0.97, 0.99):
    lo, hi = 0.0, 0.2
    for _ in range(80):
        d = (lo + hi) / 2
        if eps(0.3, d) < 1 - T0: lo = d
        else: hi = d
    print('uniform delta0 (root at r = 0.3) for T0 =', T0, ':', round(lo, 5))
