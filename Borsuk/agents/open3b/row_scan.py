r"""row_scan.py - window of the patch threshold beta on the row (PATCH.md §8): for r and contact triangles inscribed in the circle of
radius sqrt r (central angles A, B, C = 360 - A - B, all <= 2 asin(1/(2 sqrt r)) and < 180), compute on a W-grid
 U1(beta) = max over u, v in one Voronoi part of |u - v|^2 + (min(beta, s(u)) + min(beta, s(v)))^2,
 U2(beta) = max over u, v with s >= beta of |u - v|^2 + s(u)^2 + s(v)^2,
and the window [beta2, beta1] with U2(beta2) = T^2 = U1(beta1) (bisection; grid -> slight underestimates).  Usage: row_scan.py T NGRID"""
import sys
import numpy as np
T, NG = float(sys.argv[1]), int(sys.argv[2]); T2 = T * T
def setup(r, A, B):
    rho = np.sqrt(r); ang = np.radians([90, 90 + A, 90 + A + B])
    P = rho * np.c_[np.cos(ang), np.sin(ang)]
    g = np.linspace(-rho, rho, NG); U = np.array(np.meshgrid(g, g)).reshape(2, -1).T
    s2 = np.minimum(r - (U ** 2).sum(1), np.min(1 - ((U[:, None] - P[None]) ** 2).sum(-1), 1))
    keep = s2 >= 0; U, s = U[keep], np.sqrt(s2[keep])
    part = np.argmin(((U[:, None] - P[None]) ** 2).sum(-1), 1)
    return U, s, part
def U1(U, s, part, beta):
    a = np.minimum(beta, s); best = 0
    for k in range(3):
        m = part == k; V = U[m]; av = a[m]
        if len(V) == 0: continue
        D = ((V[:, None] - V[None]) ** 2).sum(-1) + (av[:, None] + av[None]) ** 2
        best = max(best, D.max())
    return best
def U2(U, s, beta):
    m = s >= beta
    if m.sum() == 0: return 0
    V = U[m]; sv = s[m]
    return (((V[:, None] - V[None]) ** 2).sum(-1) + sv[:, None] ** 2 + sv[None] ** 2).max()
def bis(f, lo, hi, increasing):
    for _ in range(14):
        mid = (lo + hi) / 2
        if (f(mid) < T2) == increasing: lo = mid
        else: hi = mid
    return (lo + hi) / 2
worst = (9, None)
for r in (0.3015, 0.305, 0.31, 0.315, 0.32, 0.325, 0.33, 0.3333):
    thmax = np.degrees(2 * np.arcsin(min(1, 1 / (2 * np.sqrt(r)))))
    lo_ang = max(360 - 2 * thmax, 0)
    for A in np.linspace(max(lo_ang, 360 - 2 * min(thmax, 179.9)), min(thmax, 179.9), 6):
        for B in np.linspace(max(lo_ang, 360 - A - min(thmax, 179.9)), min(thmax, 179.9, 360 - A - lo_ang), 6):
            C = 360 - A - B
            if not (C <= thmax + 1e-9 and C < 180 and A < 180 and B < 180 and C >= lo_ang - 1e-9): continue
            U, s, part = setup(r, A, B)
            b1 = bis(lambda be: U1(U, s, part, be), 0.2, 0.577, True)        # largest beta with U1 < T^2
            b2 = bis(lambda be: U2(U, s, be), 0.2, 0.577, False)             # smallest beta with U2 < T^2
            if b1 - b2 < worst[0]: worst = (b1 - b2, (r, round(A, 2), round(B, 2), round(C, 2), round(b2, 4), round(b1, 4)))
    print(f'r {r}: worst window so far {worst}', flush=True)
print('WORST window (beta1 - beta2, (r, A, B, C, beta2, beta1)):', worst)
