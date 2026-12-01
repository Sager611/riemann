import numpy as np
J = np.diag([1., 1., -1.])
ip = lambda u, v: u @ J @ v
best = None; cnt = 0
rng = np.random.default_rng(0)
for t in range(200000):
    a, b, lam = rng.uniform(-4, 4, 3)
    v0 = np.array([1., 0, 0]); v1 = np.array([0, np.cosh(a), np.sinh(a)]); v4 = np.array([0, np.cosh(b), np.sinh(b)])
    v2 = np.array([np.sqrt(1 + lam * lam), lam * np.sinh(a), lam * np.cosh(a)])
    # v3 orthogonal to v2, v4 (Lorentz): solve J v3 orthogonal (Euclid) to J v2? ip(v3, v2) = v3 . (J v2) = 0
    c = np.cross(J @ v2, J @ v4); n2 = ip(c, c)
    if n2 <= 1e-12: continue
    v3 = c / np.sqrt(n2)
    for s in (1, -1):
        w = s * v3; vals = [ip(w, v0), ip(w, v1), ip(v2, v4), ip(v1, v4), ip(v2, v0)]
        m = min(vals)
        if best is None or m > best[0]: best = (m, a, b, lam, s, vals)
        if m >= 0: cnt += 1
print('best min non-orth inner product', best[0], 'params', best[1:5], 'vals', np.round(best[5], 4), 'feasible count', cnt)
